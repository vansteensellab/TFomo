import test from "node:test";
import assert from "node:assert/strict";

test("renders all ranked sequences and scrolls through linked motif hits", async () => {
  class Element {
    constructor() {
      this.listeners = {};
      this.dataset = {};
      this.scrollTop = 0;
      this.clientHeight = 380;
      this.value = "4";
      this.classList = { add() {}, remove() {}, toggle() {} };
    }

    addEventListener(type, listener) { this.listeners[type] = listener; }
    setAttribute() {}
    set innerHTML(value) { this.html = value; }
    get innerHTML() { return this.html ?? ""; }
    querySelector(selector) { return this.children?.[selector] ?? null; }
    querySelectorAll(selector) {
      if (selector !== "[data-sequence-index]") return [];
      return [...this.innerHTML.matchAll(/data-sequence-index="(\d+)"/g)].map((match) => {
        const element = new Element();
        element.dataset.sequenceIndex = match[1];
        return element;
      });
    }
  }

  const elements = new Map();
  const get = (selector) => {
    if (!elements.has(selector)) elements.set(selector, new Element());
    return elements.get(selector);
  };
  const track = new Element();
  const table = new Element();
  const tbody = new Element();
  get("#rank-by").value = "most";
  get("#sequence-detail").children = { ".track": track, ".table-wrap": table };
  table.children = { tbody };
  let worker;
  globalThis.document = { querySelector: get };
  globalThis.Worker = class {
    constructor() { this.listeners = {}; worker = this; }
    addEventListener(type, listener) { this.listeners[type] = listener; }
  };
  globalThis.fetch = async () => ({ ok: true, text: async () => "" });
  await import("../src/app.js");

  const hits = Array.from({ length: 120 }, (_, index) => ({
    motifId: `M${index}`, motifName: `TF${index}`, consensus: "A", start: 1, end: 1,
    strand: "+", score: 1, pValue: (index + 1) / 100000, sequenceIndex: 0,
  }));
  const ranked = Array.from({ length: 12 }, (_, index) => ({
    index, name: `Sequence ${index}`, sequence: "ACGT", hits: index === 0 ? hits : [],
    distinctSiteCount: index === 11 ? 2 : index === 0 ? 1 : 0,
  }));
  worker.listeners.message({ data: { ranked, motifCount: 1, hitCount: hits.length } });
  assert.equal((get("#sequence-list").innerHTML.match(/data-sequence-index=/g) ?? []).length, 12);
  assert.match(track.innerHTML, /TF10/);
  assert.match(tbody.innerHTML, /M10/);

  table.scrollTop = 119 * 36;
  table.listeners.scroll();
  assert.match(tbody.innerHTML, /M119/);
  track.scrollTop = 119 * 60;
  track.listeners.scroll();
  assert.match(track.innerHTML, /TF119/);
  tbody.listeners.click({ target: { closest: () => ({ dataset: { hitIndex: "119" } }) } });
  assert.match(track.innerHTML, /track-row active" data-hit-index="119"/);
  assert.match(tbody.innerHTML, /hit-row active" data-hit-index="119"/);

  get("#rank-by").value = "most-distinct";
  get("#rank-by").listeners.change();
  assert.match(get("#sequence-list").innerHTML, /data-sequence-index="11"[\s\S]*?2<small>distinct sites<\/small>/);
  assert.equal(get("#distinct-ranking-note").hidden, false);
  get("#rank-by").value = "fewest-distinct";
  get("#rank-by").listeners.change();
  assert.match(get("#sequence-list").innerHTML, /data-sequence-index="1"[\s\S]*?0<small>distinct sites<\/small>/);
  assert.equal(get("#distinct-ranking-note").hidden, false);
  get("#rank-by").value = "most";
  get("#rank-by").listeners.change();
  assert.match(get("#sequence-list").innerHTML, /120<small>hits<\/small>/);
  assert.equal(get("#distinct-ranking-note").hidden, true);

  const groupedHits = hits.slice(0, 3).map((hit, index) => ({
    ...hit, distinctSite: { site: index < 2 ? 1 : 2, counted: index !== 1 },
  }));
  get("#rank-by").value = "most-distinct";
  track.scrollTop = 0;
  table.scrollTop = 0;
  worker.listeners.message({ data: {
    ranked: [{ index: 0, name: "Grouped", sequence: "ACGT", hits: groupedHits, distinctSiteCount: 2 }],
    motifCount: 1, hitCount: 3,
  } });
  assert.match(track.innerHTML, /Site 1 \(counted\)[\s\S]*?dna-hit color-0/);
  assert.match(track.innerHTML, /Site 1 \(overlap\)[\s\S]*?dna-hit color-0/);
  assert.match(track.innerHTML, /Site 2 \(counted\)[\s\S]*?dna-hit color-1/);
  assert.match(tbody.innerHTML, /color-0">Site 1<\/span> counted/);
  assert.match(tbody.innerHTML, /color-0">Site 1<\/span> overlap/);
  assert.match(tbody.innerHTML, /colspan="8"/);
  get("#rank-by").value = "fewest-distinct";
  get("#rank-by").listeners.change();
  assert.equal(get("#distinct-ranking-note").hidden, false);
  assert.match(get("#sequence-list").innerHTML, /2<small>distinct sites<\/small>/);
  assert.match(track.innerHTML, /Site 1 \(counted\)[\s\S]*?dna-hit color-0/);
  assert.match(tbody.innerHTML, /color-0">Site 1<\/span> overlap/);
  assert.match(tbody.innerHTML, /colspan="8"/);
  for (const criterion of ["lowest-total", "highest-total"]) {
    get("#rank-by").value = criterion;
    get("#rank-by").listeners.change();
    assert.equal(get("#distinct-ranking-note").hidden, false);
    assert.match(get("#sequence-list").innerHTML, /3<small>hits<\/small>/);
    assert.match(track.innerHTML, /Site 1 \(counted\)[\s\S]*?dna-hit color-0/);
    assert.match(track.innerHTML, /Site 1 \(overlap\)[\s\S]*?dna-hit color-0/);
    assert.match(track.innerHTML, /Site 2 \(counted\)[\s\S]*?dna-hit color-1/);
    assert.match(tbody.innerHTML, /color-0">Site 1<\/span> overlap/);
    assert.match(tbody.innerHTML, /colspan="8"/);
  }
  get("#rank-by").value = "most";
  get("#rank-by").listeners.change();
  assert.doesNotMatch(track.innerHTML, /site-status/);
  assert.match(track.innerHTML, /TF1[\s\S]*?dna-hit color-1/);
  assert.match(tbody.innerHTML, /colspan="7"/);
});
