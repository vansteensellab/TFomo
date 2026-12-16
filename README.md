<img width="1236" height="462" alt="logo2" src="https://github.com/user-attachments/assets/197fed37-71e1-40d2-83ae-c97a9c1e2671" />


TFomo helps you explore transcription factor binding sites (TFBS) in DNA. It scans sequences against a motif collection to find candidate transcription factors that may bind, then makes it easy to compare sequences by their predicted motif hits. It is designed for quick, private exploration: sequence input stays in your browser, and scanning runs in a Web Worker so the page remains responsive.

## Two ways to use TFomo

1. **Scan a sequence of interest.** Paste or upload one or more FASTA records (or a raw DNA sequence) to find candidate TF binding sites. Explore hits by sequence and export the results as CSV.
2. **Compare random sequences.** Generate DNA sequences with a chosen length and GC content, scan them, and rank them to identify sequences with the fewest or most TFBS hits. This is useful for designing control sequences or sequences with a certain amount of transcription factor binding density.

TFBS matches are computational predictions, not evidence that a factor binds in a cell. Biological context, chromatin accessibility, motif redundancy, and experimental validation all matter.


## Current prototype

- Reads the supplied MEME-format JASPAR motif collection.
- Accepts pasted or uploaded FASTA and raw DNA sequences (up to 10,000 records and 1,000,000 total bases per scan).
- Scans both strands with FIMO 5.1 scoring: NRDB background (complement-averaged), motif pseudocount 0.1, integer-scaled log-odds and an exact dynamic-programming p-value table per motif ([src/fimo-scoring.js](src/fimo-scoring.js)).
- Filters sites by p-value (1e-3 to 1e-6, default 1e-4); ranks sequences by fewest or most hits or distinct binding sites, summed −log10 p, or strongest single hit.
- For distinct binding sites, hits are considered by ascending p-value (higher score breaks ties). A hit shares a site with a previously counted hit when their overlap covers at least 75% of each hit, regardless of strand; otherwise it counts as a new site. Remaining ties are resolved by position, motif ID, and strand. This measures distinct locations, not the number of different transcription factors; all hits remain available for inspection and CSV export.
- Total significance sums −log10 p only for counted distinct-site representatives.
- In distinct-site and total-significance modes, counted hits and their matching hits share a site number and color; colors repeat after eight sites. A hit matching multiple counted sites is grouped with the one sharing the most bases (ties go to the earlier counted site).
- Generates random sequences at a requested length and GC percentage.
- Shows all ranked sequences and their hits in scrollable views; exports all hits to CSV. The matching-sites table shows up to 1,000 sites.
- Limits a scan to 100,000 reported sites; use a stricter p-value or shorter input if that limit is reached.

Scores and p-values are validated against FIMO 5.1.0 (`npm test` compares all 1,737 hits at p ≤ 1e-3 on fixture sequences; regenerate with `node scripts/make-fimo-fixtures.mjs`, which needs `fimo` on the PATH). p-values are not corrected for multiple testing and no q-values are computed. Cite Grant, Bailey & Noble, *Bioinformatics* 2011, when using FIMO-derived statistics.

The bundled motif file is `motifDB/JASPAR2026_CORE_vertebrates_non-redundant_pfms_meme.txt`. Confirm its release provenance, attribution, and redistribution terms before publishing the collection or deploying the app publicly.
