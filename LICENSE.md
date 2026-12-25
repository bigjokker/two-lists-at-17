# Licenses and provenance

Copyright (c) 2026 bigjokker for the original material in this package.

- **Programs** (every `*.py` file: `reader/`, `run/`, and the programs inside `kernels/`): MIT License, see
  [LICENSES/MIT.txt](LICENSES/MIT.txt).
- **Paper, documentation, data and verification artifacts** (`paper/`, `README.md`, `VERIFY.md`, `SOURCES.md`,
  `LICENSE.md`, `CITATION.cff`, `SHA256SUMS`, `data/`, `run/plan.json`, and the text, JSON, TSV and archive files inside
  `kernels/`): Creative Commons Attribution 4.0 International, see [LICENSES/CC-BY-4.0.txt](LICENSES/CC-BY-4.0.txt).
- The archives inside `kernels/` (`*.zip`) are part of the retained modules and carry the same licenses: programs MIT,
  everything else CC BY 4.0.

## Reused material and dependencies

- The nine folders `M1_census` through `M9_lemma_m_star` under `kernels/` are byte-identical copies of the modules of an earlier internal edition of this work by the
  same author (24 December 2026); `SOURCES.md` lists them with their digests. No third-party code or text is included; the
  modules contain no license headers of their own. The additional census and chart checks are covered by the same terms.
- The computational modules use NumPy, python-flint and SymPy (versions in `VERIFY.md`); the reader and the run wrapper use
  only the Python standard library. None of these packages is shipped here.

## AI assistance and review status

The author used AI assistance in the research, proofs, programming, testing and writing of all material in this package.
The review was internal. There is no independent human referee report.
