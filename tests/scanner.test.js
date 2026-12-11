import test from "node:test";
import assert from "node:assert/strict";
import { buildScoring, FIMO_DEFAULT_BACKGROUND } from "../src/fimo-scoring.js";
import { groupDistinctSites, parseMeme, parseSequences, rankSequences, scanSequences } from "../src/scanner.js";

const meme = `MEME version 4
ALPHABET= ACGT
strands: + -
Background letter frequencies
A 0.25 C 0.25 G 0.25 T 0.25

MOTIF exact ExactMatch
letter-probability matrix: alength= 4 w= 4 nsites= 10 E= 0
1 0 0 0
0 1 0 0
0 0 1 0
0 0 0 1
`;

const nonPalindromicMeme = `MEME version 4
ALPHABET= ACGT
Background letter frequencies
A 0.25 C 0.25 G 0.25 T 0.25
MOTIF test NonPalindromic
letter-probability matrix: alength= 4 w= 4 nsites= 10 E= 0
1 0 0 0
1 0 0 0
0 1 0 0
0 1 0 0
`;

test("parses MEME motifs and collection background", () => {
  const collection = parseMeme(meme);
  assert.equal(collection.motifs.length, 1);
  assert.equal(collection.motifs[0].id, "exact");
  assert.equal(collection.motifs[0].name, "ExactMatch");
  assert.deepEqual(collection.background, [0.25, 0.25, 0.25, 0.25]);
});

test("rejects malformed MEME matrices", () => {
  assert.throws(() => parseMeme(meme.replace("1 0 0 0", "1 0 0")), /invalid probability row/);
});

test("parses multi-record FASTA and raw DNA", () => {
  assert.deepEqual(parseSequences(">first description\nACGT\n>second\nTGCA"), [
    { name: "first", sequence: "ACGT" },
    { name: "second", sequence: "TGCA" },
  ]);
  assert.deepEqual(parseSequences("ac gt"), [{ name: "Sequence 1", sequence: "ACGT" }]);
});

test("rejects unsupported and empty sequences", () => {
  assert.throws(() => parseSequences(">empty\n>next\nACGT"), /must contain a sequence/);
  assert.throws(() => parseSequences("ACGN"), /Only A, C, G, and T are supported/);
});

test("accepts up to 10,000 sequences and 1,000,000 bases per scan", () => {
  const record = ">sequence\nA\n";
  assert.equal(parseSequences(record.repeat(10_000)).length, 10_000);
  assert.throws(() => parseSequences(record.repeat(10_001)), /at most 10,000 sequences and 1,000,000 bases/);
  assert.equal(parseSequences(`>sequence\n${"A".repeat(100)}\n`.repeat(10_000)).length, 10_000);
  assert.equal(parseSequences("A".repeat(1_000_000))[0].sequence.length, 1_000_000);
  assert.throws(() => parseSequences("A".repeat(1_000_001)), /at most 10,000 sequences and 1,000,000 bases/);
});

test("guards against scans that would generate too many hits", () => {
  const collection = parseMeme(meme);
  assert.throws(
    () => scanSequences([{ name: "many", sequence: "ACGT".repeat(10) }], collection, 1, 5),
    /exceeded 5 matching sites/,
  );
});

test("scans both strands with 1-based inclusive coordinates", () => {
  const collection = parseMeme(nonPalindromicMeme);
  const results = scanSequences([{ name: "test", sequence: "TTTAACCGGTTAAA" }], collection, 0.02);
  const strong = results[0].hits.filter((hit) => hit.pValue < 0.02);
  assert.deepEqual(strong.map(({ start, end, strand }) => ({ start, end, strand })), [
    { start: 4, end: 7, strand: "+" },
    { start: 8, end: 11, strand: "-" },
  ]);
});

test("p-value tables are proper survival functions", () => {
  const scoring = buildScoring(parseMeme(meme).motifs[0], FIMO_DEFAULT_BACKGROUND);
  assert.equal(scoring.pvalues[0], 1);
  for (let k = 1; k < scoring.pvalues.length; k += 1) assert.ok(scoring.pvalues[k] <= scoring.pvalues[k - 1] + 1e-12);
  assert.ok(scoring.pvalues.at(-1) > 0 && scoring.pvalues.at(-1) < 1e-2);
});

test("ranks sequence records by hit count and significance", () => {
  const records = [
    { name: "many", index: 0, hits: [{}, {}], totalSignificance: 10, bestSignificance: 6 },
    { name: "few", index: 1, hits: [{}], totalSignificance: 3, bestSignificance: 3 },
  ];
  assert.deepEqual(rankSequences(records, "fewest").map(({ name }) => name), ["few", "many"]);
  assert.deepEqual(rankSequences(records, "highest-total").map(({ name }) => name), ["many", "few"]);
  assert.deepEqual(rankSequences(records, "weakest-best").map(({ name }) => name), ["few", "many"]);
  assert.throws(() => rankSequences(records, "nope"), /Unknown sequence ranking/);
});

test("counts distinct sites with an inclusive 80% uncovered threshold on either strand", () => {
  const hit = (start, end, pValue, strand = "+") => ({ start, end, pValue, strand, score: 1, motifId: "M" });
  const hits = [
    hit(1, 10, 0.001), hit(1, 10, 0.002, "-"),
    hit(9, 18, 0.003, "-"), hit(16, 25, 0.004),
    hit(27, 30, 0.005),
  ];
  const grouped = groupDistinctSites(hits, 30);
  assert.equal(grouped.count, 3);
  assert.deepEqual(grouped.groups, [
    { site: 1, counted: true }, { site: 1, counted: false },
    { site: 2, counted: true }, { site: 2, counted: false }, { site: 3, counted: true },
  ]);
  assert.equal(groupDistinctSites([...hits].reverse(), 30).count, 3);
  assert.equal(groupDistinctSites([], 30).count, 0);
});

test("counts overlap against the union of previously counted sites", () => {
  const hits = [
    { start: 1, end: 2, pValue: 0.001, score: 1, motifId: "A", strand: "+" },
    { start: 9, end: 10, pValue: 0.002, score: 1, motifId: "B", strand: "-" },
    { start: 1, end: 10, pValue: 0.003, score: 1, motifId: "C", strand: "+" },
  ];
  const grouped = groupDistinctSites(hits, 10);
  assert.equal(grouped.count, 2);
  assert.deepEqual(grouped.groups[2], { site: 1, counted: false });
});

test("groups overlapping hits with the counted site sharing the most bases", () => {
  const hit = (start, end, pValue) => ({ start, end, pValue, score: 1, motifId: "M", strand: "+" });
  const grouped = groupDistinctSites([hit(1, 10, 0.001), hit(9, 18, 0.002), hit(9, 11, 0.003)], 18);
  assert.equal(grouped.count, 2);
  assert.deepEqual(grouped.groups[2], { site: 2, counted: false });
});

test("uses p-value then score to choose counted sites and ranks by their count", () => {
  const hits = [
    { start: 1, end: 10, pValue: 0.001, score: 5, motifId: "A", strand: "+" },
    { start: 1, end: 4, pValue: 0.001, score: 10, motifId: "B", strand: "-" },
    { start: 7, end: 10, pValue: 0.002, score: 1, motifId: "C", strand: "+" },
  ];
  assert.equal(groupDistinctSites(hits, 10).count, 2);
  assert.equal(groupDistinctSites(hits.map((hit) => hit.motifId === "A" ? { ...hit, pValue: 0.0001 } : hit), 10).count, 1);
  const records = [
    { name: "many hits", index: 0, hits, distinctSiteCount: 2 },
    { name: "more sites", index: 1, hits: [], distinctSiteCount: 3 },
  ];
  assert.deepEqual(rankSequences(records, "most-distinct").map(({ name }) => name), ["more sites", "many hits"]);
  const scanned = scanSequences([{ name: "test", sequence: "TTTAACCGGTTAAA" }], parseMeme(nonPalindromicMeme), 0.02);
  assert.equal(scanned[0].distinctSiteCount, groupDistinctSites(scanned[0].hits, scanned[0].sequence.length).count);
});
