import { bitsForScore, buildScoring, FIMO_DEFAULT_BACKGROUND, minimumSignificantScore, pvalueForScore } from "./fimo-scoring.js";

const BASES = "ACGT";
const BASE_INDEX = new Map([...BASES].map((base, index) => [base, index]));
const COMPLEMENT = new Map([["A", "T"], ["C", "G"], ["G", "C"], ["T", "A"]]);

export const MAX_SEQUENCES = 10_000;
export const MAX_BASES = 1_000_000;

export function parseMeme(text) {
  const lines = text.split(/\r?\n/);
  const motifs = [];
  let background = null;

  for (let i = 0; i < lines.length; i += 1) {
    const line = lines[i].trim();
    if (line === "Background letter frequencies") {
      const values = lines[i + 1]?.trim().match(/([ACGT])\s+([0-9.eE+-]+)/g) ?? [];
      if (values.length === 4) {
        background = [0, 0, 0, 0];
        for (const entry of values) {
          const [, base, value] = entry.match(/([ACGT])\s+([0-9.eE+-]+)/);
          background[BASE_INDEX.get(base)] = Number(value);
        }
      }
    }

    const motifMatch = line.match(/^MOTIF\s+(\S+)(?:\s+(.+))?$/);
    if (!motifMatch) continue;

    const motifId = motifMatch[1];
    const name = motifMatch[2] ?? motifId;
    let matrixLine = i + 1;
    while (matrixLine < lines.length && !lines[matrixLine].includes("letter-probability matrix:")) matrixLine += 1;
    if (matrixLine === lines.length) throw new Error(`Motif ${motifId} has no probability matrix.`);

    const width = Number(lines[matrixLine].match(/\bw=\s*(\d+)/)?.[1]);
    if (!Number.isInteger(width) || width < 1) throw new Error(`Motif ${motifId} has an invalid matrix width.`);

    const matrix = [];
    for (let row = 0; row < width; row += 1) {
      const values = lines[matrixLine + 1 + row]?.trim().split(/\s+/).map(Number);
      if (!values || values.length !== 4 || values.some((value) => !Number.isFinite(value) || value < 0)) {
        throw new Error(`Motif ${motifId} has an invalid probability row ${row + 1}.`);
      }
      const sum = values.reduce((total, value) => total + value, 0);
      if (sum < 0.98 || sum > 1.02) throw new Error(`Motif ${motifId} probability row ${row + 1} does not sum to 1.`);
      matrix.push(values);
    }
    const nsites = Number(lines[matrixLine].match(/\bnsites=\s*([0-9.eE+-]+)/)?.[1]);
    motifs.push({ id: motifId, name, matrix, nsites: Number.isFinite(nsites) ? nsites : 0 });
    i = matrixLine + width;
  }

  if (motifs.length === 0) throw new Error("No MEME-format motifs were found in the collection.");
  const frequencies = background ?? [0.25, 0.25, 0.25, 0.25];
  if (frequencies.some((value) => !Number.isFinite(value) || value <= 0) ||
      Math.abs(frequencies.reduce((total, value) => total + value, 0) - 1) > 0.02) {
    throw new Error("The motif collection has invalid background frequencies.");
  }
  return { motifs, background: frequencies };
}

export function parseSequences(input) {
  const text = input.trim();
  if (!text) throw new Error("Enter at least one DNA sequence in FASTA or raw format.");

  const records = [];
  if (text.startsWith(">")) {
    let current = null;
    for (const line of text.split(/\r?\n/)) {
      const trimmed = line.trim();
      if (!trimmed) continue;
      if (trimmed.startsWith(">")) {
        if (current) records.push(current);
        const description = trimmed.slice(1).trim();
        if (!description) throw new Error("Each FASTA header needs a sequence name.");
        current = { name: description.split(/\s+/)[0], sequence: "" };
      } else {
        if (!current) throw new Error("Sequence data appears before the first FASTA header.");
        current.sequence += trimmed.replace(/\s+/g, "").toUpperCase();
      }
    }
    if (current) records.push(current);
  } else {
    records.push({ name: "Sequence 1", sequence: text.replace(/\s+/g, "").toUpperCase() });
  }

  if (records.some(({ sequence }) => !sequence)) throw new Error("Every FASTA record must contain a sequence.");
  for (const { name, sequence } of records) {
    const invalid = [...sequence].find((base) => !BASE_INDEX.has(base));
    if (invalid) throw new Error(`Sequence "${name}" contains "${invalid}". Only A, C, G, and T are supported.`);
  }
  if (records.length > MAX_SEQUENCES || records.reduce((total, record) => total + record.sequence.length, 0) > MAX_BASES) {
    throw new Error("For this preview, scan at most 10,000 sequences and 1,000,000 bases at a time.");
  }
  return records;
}

export const DEFAULT_P_VALUE_THRESHOLD = 1e-4;

export function groupDistinctSites(hits, sequenceLength) {
  const groups = new Array(hits.length);
  if (!hits.length) return { count: 0, groups };
  const covered = new Uint32Array(sequenceLength);
  const additionalSites = new Map();
  const orderedHits = hits.map((hit, index) => ({ hit, index })).sort((a, b) =>
    a.hit.pValue - b.hit.pValue || b.hit.score - a.hit.score || a.hit.start - b.hit.start ||
    a.hit.end - b.hit.end || a.hit.motifId.localeCompare(b.hit.motifId) || a.hit.strand.localeCompare(b.hit.strand));
  const representatives = [];
  let count = 0;
  for (const { hit, index } of orderedHits) {
    const width = hit.end - hit.start + 1;
    const candidates = new Set();
    for (let position = hit.start - 1; position < hit.end; position += 1) {
      if (covered[position]) candidates.add(covered[position]);
      for (const site of additionalSites.get(position) ?? []) candidates.add(site);
    }
    let site = 0;
    let largestOverlap = 0;
    for (const candidate of candidates) {
      const representative = representatives[candidate - 1];
      const overlap = Math.min(hit.end, representative.end) - Math.max(hit.start, representative.start) + 1;
      const representativeWidth = representative.end - representative.start + 1;
      if (overlap * 4 < width * 3 || overlap * 4 < representativeWidth * 3) continue;
      if (overlap > largestOverlap || (overlap === largestOverlap && candidate < site)) {
        site = candidate;
        largestOverlap = overlap;
      }
    }
    if (!site) {
      count += 1;
      representatives.push(hit);
      groups[index] = { site: count, counted: true };
      for (let position = hit.start - 1; position < hit.end; position += 1) {
        if (!covered[position]) covered[position] = count;
        else {
          if (!additionalSites.has(position)) additionalSites.set(position, []);
          additionalSites.get(position).push(count);
        }
      }
    } else {
      groups[index] = { site, counted: false };
    }
  }
  return { count, groups };
}

function reverseComplement(sequence) {
  let result = "";
  for (let i = sequence.length - 1; i >= 0; i -= 1) result += COMPLEMENT.get(sequence[i]);
  return result;
}

function scanStrand(encoded, sequence, matrix, strand, minScore, motif, scoring, sequenceIndex, consensus, emit) {
  const { width } = scoring;
  for (let start = 0; start <= encoded.length - width; start += 1) {
    let sum = 0;
    for (let offset = 0; offset < width; offset += 1) {
      sum += matrix[offset * 4 + encoded[start + offset]];
    }
    if (sum < minScore) continue;
    const pValue = pvalueForScore(scoring, sum);
    if (!(pValue <= emit.threshold)) continue;
    const site = sequence.slice(start, start + width);
    emit.add(sequenceIndex, {
      sequenceIndex,
      motifId: motif.id,
      motifName: motif.name,
      start: start + 1,
      end: start + width,
      strand,
      score: bitsForScore(scoring, sum),
      pValue,
      matchedSequence: strand === "+" ? site : reverseComplement(site),
      consensus,
    });
  }
}

export function scanSequences(records, collection, pThreshold = DEFAULT_P_VALUE_THRESHOLD, maxHits = 100_000) {
  if (!(pThreshold > 0 && pThreshold <= 1)) throw new Error("The p-value threshold must be greater than 0 and at most 1.");
  const sequences = records.map(({ name, sequence }, index) => ({
    name,
    sequence,
    index,
    hits: [],
    totalSignificance: 0,
    bestSignificance: 0,
  }));
  const encoded = sequences.map(({ sequence }) => Uint8Array.from(sequence, (base) => BASE_INDEX.get(base)));

  let hitCount = 0;
  const emit = {
    threshold: pThreshold,
    add(sequenceIndex, hit) {
      if (hitCount >= maxHits) {
        throw new Error(`This scan exceeded ${maxHits.toLocaleString()} matching sites. Use a stricter p-value threshold or shorter sequences.`);
      }
      sequences[sequenceIndex].hits.push(hit);
      hitCount += 1;
    },
  };

  for (const motif of collection.motifs) {
    const scoring = buildScoring(motif, FIMO_DEFAULT_BACKGROUND);
    const minScore = minimumSignificantScore(scoring, pThreshold);
    if (minScore === null) continue;
    const consensus = consensusFromMatrix(motif.matrix);
    for (let index = 0; index < sequences.length; index += 1) {
      const { sequence } = sequences[index];
      scanStrand(encoded[index], sequence, scoring.forward, "+", minScore, motif, scoring, index, consensus, emit);
      scanStrand(encoded[index], sequence, scoring.reverse, "-", minScore, motif, scoring, index, consensus, emit);
    }
  }

  for (const record of sequences) {
    record.hits.sort((a, b) => a.start - b.start || a.pValue - b.pValue || a.motifId.localeCompare(b.motifId));
    const distinctSites = groupDistinctSites(record.hits, record.sequence.length);
    record.distinctSiteCount = distinctSites.count;
    record.hits.forEach((hit, index) => { hit.distinctSite = distinctSites.groups[index]; });
    for (const hit of record.hits) {
      const significance = -Math.log10(hit.pValue);
      if (hit.distinctSite.counted) record.totalSignificance += significance;
      if (significance > record.bestSignificance) record.bestSignificance = significance;
    }
  }
  return sequences;
}

export const RANKING_CRITERIA = {
  fewest: (a, b) => a.hits.length - b.hits.length,
  most: (a, b) => b.hits.length - a.hits.length,
  "fewest-distinct": (a, b) => a.distinctSiteCount - b.distinctSiteCount,
  "most-distinct": (a, b) => b.distinctSiteCount - a.distinctSiteCount,
  "lowest-total": (a, b) => a.totalSignificance - b.totalSignificance,
  "highest-total": (a, b) => b.totalSignificance - a.totalSignificance,
  "weakest-best": (a, b) => a.bestSignificance - b.bestSignificance,
  "strongest-best": (a, b) => b.bestSignificance - a.bestSignificance,
};

export function rankSequences(sequences, criterion) {
  const compare = RANKING_CRITERIA[criterion];
  if (!compare) throw new Error(`Unknown sequence ranking: ${criterion}`);
  return [...sequences].sort((a, b) => compare(a, b) || a.name.localeCompare(b.name) || a.index - b.index);
}

const IUPAC = { A: "A", C: "C", G: "G", T: "T", AC: "M", AG: "R", AT: "W", CG: "S", CT: "Y", GT: "K", ACG: "V", ACT: "H", AGT: "D", CGT: "B", ACGT: "N" };

export function consensusFromMatrix(matrix) {
  return matrix.map((column) => {
    let bases = [...BASES].filter((_, index) => column[index] >= 0.3);
    if (!bases.length) bases = [BASES[column.indexOf(Math.max(...column))]];
    return IUPAC[bases.join("")];
  }).join("");
}