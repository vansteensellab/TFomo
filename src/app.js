import { MAX_BASES, MAX_SEQUENCES, rankSequences } from "./scanner.js";

const motifUrl = new URL("../motifDB/JASPAR2026_CORE_vertebrates_non-redundant_pfms_meme.txt", import.meta.url).href;
const input = document.querySelector("#sequence-input");
const fileInput = document.querySelector("#sequence-file");
const scanButton = document.querySelector("#scan-button");
const pThreshold = document.querySelector("#p-threshold");
const errorMessage = document.querySelector("#input-error");
const resultsSection = document.querySelector("#results-section");
const sequenceList = document.querySelector("#sequence-list");
const sequenceDetail = document.querySelector("#sequence-detail");
const allHitsTable = document.querySelector("#hits-table");
const tableNote = document.querySelector("#table-note");
const allHitsCount = document.querySelector("#all-hits-count");
const summaryStrip = document.querySelector("#summary-strip");
const thresholdValue = document.querySelector("#threshold-value");
const rankSelect = document.querySelector("#rank-by");
const distinctRankingNote = document.querySelector("#distinct-ranking-note");
const worker = new Worker(new URL("./scan-worker.js", import.meta.url), { type: "module" });
let latestResults = null;
let selectedIndex = null;

function formatThreshold() {
  return `1e-${Number(pThreshold.value)}`;
}

function updateThreshold() {
  const value = formatThreshold();
  thresholdValue.value = value;
  pThreshold.setAttribute("aria-valuetext", value);
}

function setError(message = "") {
  errorMessage.textContent = message;
  errorMessage.hidden = !message;
}

function escapeHtml(value) {
  return String(value).replace(/[&<>"']/g, (character) => ({
    "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;",
  })[character]);
}

function formatPValue(p) {
  return p.toExponential(2);
}

function formatScore(score) {
  return score.toFixed(2);
}

function isDistinctRanking() {
  return rankSelect.value === "fewest-distinct" || rankSelect.value === "most-distinct";
}

function showsDistinctSites() {
  return isDistinctRanking() || rankSelect.value === "lowest-total" || rankSelect.value === "highest-total";
}

function renderDetail(record) {
  if (!record) {
    sequenceDetail.innerHTML = '<div class="empty-detail"><span>↙</span><p>Select a sequence to inspect its highest-scoring motif hits.</p></div>';
    return;
  }
  const bestHits = [...record.hits].sort((a, b) => a.pValue - b.pValue || b.score - a.score);
  const showDistinct = showsDistinctSites();
  sequenceDetail.innerHTML = `
    <div class="detail-title"><div><h3>${escapeHtml(record.name)}</h3></div><span class="hit-pill">${record.hits.length} hits</span></div>
    ${showDistinct && bestHits.length ? '<p class="site-legend">Same site number and color = hits overlapping the counted representative by at least 75% of each hit. Colors repeat after eight sites.</p>' : ""}
    ${bestHits.length ? `<div class="track" role="region" aria-label="Motif hit locations along the sequence" tabindex="0"></div>
    <div class="top-hit-table"><div class="list-heading"><h4>Top motif hits</h4><span>By p-value</span></div>
    <div class="table-wrap" role="region" aria-label="Motif hits" tabindex="0"><table><thead><tr>${showDistinct ? "<th>Site</th>" : ""}<th>Motif ID</th><th>TF</th><th>Consensus</th><th>Position</th><th>Strand</th><th>Score</th><th>p-value</th></tr></thead><tbody></tbody></table></div></div>`
      : '<div class="no-hits">No sites passed this p-value threshold.</div>'}`;
  const track = sequenceDetail.querySelector(".track");
  if (track) {
    const tableWrap = sequenceDetail.querySelector(".table-wrap");
    const tbody = tableWrap.querySelector("tbody");
    const trackRowHeight = 60;
    const tableRowHeight = 36;
    let activeIndex = null;
    let trackRange = "";
    let tableRange = "";
    const range = (container, rowHeight, minHeight) => {
      const start = Math.max(0, Math.floor(container.scrollTop / rowHeight) - 5);
      const end = Math.min(bestHits.length, Math.ceil((container.scrollTop + Math.max(container.clientHeight, minHeight)) / rowHeight) + 5);
      return [start, end];
    };
    const renderTrack = (force = false) => {
      const [start, end] = range(track, trackRowHeight, 380);
      if (!force && trackRange === `${start}:${end}`) return;
      trackRange = `${start}:${end}`;
      const bars = bestHits.slice(start, end).map((hit, offset) => {
        const index = start + offset;
        const seq = record.sequence;
        const color = showDistinct ? (hit.distinctSite.site - 1) % 8 : index % 8;
        const siteLabel = showDistinct ? `Site ${hit.distinctSite.site} (${hit.distinctSite.counted ? "counted" : "overlap"})` : "";
        return `<div class="track-row ${index === activeIndex ? "active" : ""}" data-hit-index="${index}">
          <div class="track-head"><span class="track-label">${escapeHtml(hit.motifName)}</span>
          <span class="track-position">${hit.start}–${hit.end} (${hit.strand})</span>${showDistinct ? `<span class="site-status">${siteLabel}</span>` : ""}</div>
          <div class="dna-line" title="${escapeHtml(hit.motifName)}: ${hit.start}–${hit.end}">${escapeHtml(seq.slice(0, hit.start - 1))}<mark class="dna-hit color-${color}">${escapeHtml(seq.slice(hit.start - 1, hit.end))}</mark>${escapeHtml(seq.slice(hit.end))}</div>
        </div>`;
      }).join("");
      track.innerHTML = `<div aria-hidden="true" style="height:${start * trackRowHeight}px"></div>${bars}<div aria-hidden="true" style="height:${(bestHits.length - end) * trackRowHeight}px"></div>`;
      track.classList.toggle("has-focus", activeIndex !== null);
    };
    const renderHitTable = (force = false) => {
      const [start, end] = range(tableWrap, tableRowHeight, 420);
      if (!force && tableRange === `${start}:${end}`) return;
      tableRange = `${start}:${end}`;
      const rows = bestHits.slice(start, end).map((hit, offset) => {
        const index = start + offset;
        const site = showDistinct ? `<td><span class="dna-hit site-badge color-${(hit.distinctSite.site - 1) % 8}">Site ${hit.distinctSite.site}</span> ${hit.distinctSite.counted ? "counted" : "overlap"}</td>` : "";
        return `<tr class="hit-row ${index === activeIndex ? "active" : ""}" data-hit-index="${index}">${site}<td>${escapeHtml(hit.motifId)}</td><td>${escapeHtml(hit.motifName)}</td><td class="consensus">${escapeHtml(hit.consensus)}</td><td>${hit.start}–${hit.end}</td><td>${hit.strand}</td><td>${formatScore(hit.score)}</td><td>${formatPValue(hit.pValue)}</td></tr>`;
      }).join("");
      const columns = showDistinct ? 8 : 7;
      tbody.innerHTML = `<tr class="hit-spacer" aria-hidden="true"><td colspan="${columns}" style="height:${start * tableRowHeight}px"></td></tr>${rows}<tr class="hit-spacer" aria-hidden="true"><td colspan="${columns}" style="height:${(bestHits.length - end) * tableRowHeight}px"></td></tr>`;
    };
    track.addEventListener("scroll", () => renderTrack());
    tableWrap.addEventListener("scroll", () => renderHitTable());
    tbody.addEventListener("click", (event) => {
      const row = event.target.closest("tr.hit-row");
      if (!row) return;
      const index = Number(row.dataset.hitIndex);
      activeIndex = activeIndex === index ? null : index;
      if (activeIndex !== null) track.scrollTop = index * trackRowHeight;
      renderTrack(true);
      renderHitTable(true);
    });
    renderTrack();
    renderHitTable();
  }
}




function renderResults(result) {
  latestResults = result;
  resultsSection.hidden = false;
  const totalSequences = result.ranked.length;
  const records = result.ranked;
  if (!records.some((record) => record.index === selectedIndex)) selectedIndex = records[0]?.index ?? null;

  summaryStrip.innerHTML = `
    <div><strong>${totalSequences}</strong><span>sequences scanned</span></div>
    <div><strong>${result.motifCount.toLocaleString()}</strong><span>motifs searched</span></div>
    <div><strong>${result.hitCount.toLocaleString()}</strong><span>sites above threshold</span></div>
    <div><strong>${formatThreshold()}</strong><span>p-value threshold</span></div>`;

  const sequenceScrollTop = sequenceList.scrollTop;
  const showDistinct = isDistinctRanking();
  sequenceList.innerHTML = records.map((record, position) => `
    <button class="sequence-item ${record.index === selectedIndex ? "selected" : ""}" type="button" data-sequence-index="${record.index}">
      <span class="rank-number">${String(position + 1).padStart(2, "0")}</span>
      <span class="sequence-item-name">${escapeHtml(record.name)}<small>${record.sequence.length.toLocaleString()} bp</small></span>
      <span class="sequence-item-score">${showDistinct ? record.distinctSiteCount : record.hits.length}<small>${showDistinct ? "distinct sites" : "hits"}</small></span>
    </button>`).join("");
  sequenceList.scrollTop = sequenceScrollTop;
  sequenceList.querySelectorAll("[data-sequence-index]").forEach((button) => {
    button.addEventListener("click", () => {
      selectedIndex = Number(button.dataset.sequenceIndex);
      sequenceList.querySelector(".selected")?.classList.remove("selected");
      button.classList.add("selected");
      renderDetail(records.find((record) => record.index === selectedIndex));
    });
  });
  renderDetail(records.find((record) => record.index === selectedIndex));

  const allHits = result.ranked.flatMap((record) => record.hits.map((hit) => ({ ...hit, sequenceName: record.name })))
    .sort((a, b) => a.sequenceIndex - b.sequenceIndex || a.start - b.start || b.score - a.score);
  allHitsCount.textContent = `${allHits.length.toLocaleString()} sites`;
  const visibleHits = allHits.slice(0, 1000);
  allHitsTable.innerHTML = visibleHits.map((hit) => `
    <tr><td>${escapeHtml(hit.sequenceName)}</td><td>${escapeHtml(hit.motifId)}</td><td>${escapeHtml(hit.motifName)}</td><td class="consensus">${escapeHtml(hit.consensus)}</td><td>${hit.start}</td><td>${hit.end}</td><td>${hit.strand}</td><td>${formatScore(hit.score)}</td><td>${formatPValue(hit.pValue)}</td></tr>`).join("");
  tableNote.textContent = allHits.length > visibleHits.length
    ? `Showing the first ${visibleHits.length.toLocaleString()} sites here. Download the CSV for all ${allHits.length.toLocaleString()} sites.`
    : allHits.length ? "All matching sites are shown above." : "No sites passed this p-value threshold.";
}

function makeCsv() {
  if (!latestResults) return;
  const fields = ["sequence", "motif_id", "transcription_factor", "consensus", "start", "end", "strand", "score", "p_value"];
const rows = latestResults.ranked.flatMap((record) => record.hits.map((hit) => [
  record.name, hit.motifId, hit.motifName, hit.consensus, hit.start, hit.end, hit.strand, formatScore(hit.score), hit.pValue.toPrecision(3),
]));
  const csvEscape = (value) => `"${String(value).replaceAll('"', '""')}"`;
  const csv = [fields, ...rows].map((row) => row.map(csvEscape).join(",")).join("\r\n");
  const url = URL.createObjectURL(new Blob([csv], { type: "text/csv;charset=utf-8" }));
  const link = document.createElement("a");
  link.href = url;
  link.download = "tfomo-hits.csv";
  link.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

document.querySelector("#clear-input").addEventListener("click", () => {
  input.value = "";
  input.focus();
  setError();
});

document.querySelector("#upload-input").addEventListener("click", () => {
  fileInput.click();
});

fileInput.addEventListener("change", async () => {
  const [file] = fileInput.files ?? [];
  if (!file) return;
  try {
    input.value = await file.text();
    setError();
  } catch (error) {
    setError(`Could not read the selected file: ${error instanceof Error ? error.message : String(error)}`);
  } finally {
    fileInput.value = "";
  }
});

document.querySelector("#generate-sequences").addEventListener("click", () => {
  const count = Number(document.querySelector("#random-count").value);
  const length = Number(document.querySelector("#random-length").value);
  const gc = Number(document.querySelector("#random-gc").value);
  if (!Number.isInteger(count) || count < 1 || count > MAX_SEQUENCES ||
      !Number.isInteger(length) || length < 1 || length > 10_000 ||
      !Number.isFinite(gc) || gc < 0 || gc > 100 ||       count * length > MAX_BASES) {
    setError("Choose 1–10,000 sequences, a length of 1–10,000, and keep the total at or below 1,000,000 bases.");
    return;
  }
  const gcCount = Math.round(length * gc / 100);
  const bases = [..."G".repeat(Math.floor(gcCount / 2)), ..."C".repeat(gcCount - Math.floor(gcCount / 2)),
    ..."A".repeat(Math.floor((length - gcCount) / 2)), ..."T".repeat(length - gcCount - Math.floor((length - gcCount) / 2))];
  const records = Array.from({ length: count }, (_, index) => {
    const shuffled = [...bases];
    for (let i = shuffled.length - 1; i > 0; i -= 1) {
      const j = Math.floor(Math.random() * (i + 1));
      [shuffled[i], shuffled[j]] = [shuffled[j], shuffled[i]];
    }
    return `>random_${String(index + 1).padStart(3, "0")} GC=${gc}%\n${shuffled.join("")}`;
  });
  input.value = records.join("\n");
  setError();
});

pThreshold.addEventListener("input", updateThreshold);
updateThreshold();

scanButton.addEventListener("click", () => {
  setError();
  scanButton.disabled = true;
  scanButton.classList.add("loading");
  scanButton.innerHTML = '<span class="spinner" aria-hidden="true"></span> Scanning…';
  worker.postMessage({
    input: input.value,
    pValueThreshold: 10 ** -Number(pThreshold.value),
    ranking: rankSelect.value,
    motifUrl,
  });
});

function updateRankingNote() {
  distinctRankingNote.hidden = !showsDistinctSites();
}

rankSelect.addEventListener("change", () => {
  updateRankingNote();
  if (!latestResults) return;
  latestResults.ranked = rankSequences(latestResults.ranked, rankSelect.value);
  selectedIndex = null;
  renderResults(latestResults);
});
updateRankingNote();

document.querySelector("#download-csv").addEventListener("click", makeCsv);

worker.addEventListener("message", ({ data }) => {
  scanButton.disabled = false;
  scanButton.classList.remove("loading");
  scanButton.innerHTML = '<span aria-hidden="true">↗</span> Scan sequences';
  if (data.type === "error") {
    setError(data.message);
    return;
  }
  setError();
  data.ranked = rankSequences(data.ranked, rankSelect.value);
  renderResults(data);
});

worker.addEventListener("error", (event) => {
  scanButton.disabled = false;
  scanButton.classList.remove("loading");
  scanButton.innerHTML = '<span aria-hidden="true">↗</span> Scan sequences';
  setError(`The scan worker failed: ${event.message}`);
});

fetch(motifUrl).then((response) => {
  if (!response.ok) throw new Error(`HTTP ${response.status}`);
  return response.text();
}).then((text) => {
  const count = (text.match(/^MOTIF /gm) ?? []).length;
  document.querySelector("#motif-status").textContent = `Loaded JASPAR (${count.toLocaleString()} motifs)`;
  scanButton.disabled = false;
}).catch((error) => {
  document.querySelector("#motif-status").textContent = "Motif collection unavailable";
  setError(`Could not load the motif collection at ${motifUrl}: ${error.message}. Start a local web server from the project folder and reload.`);
});
