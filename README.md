# Brain Cell-Type eQTL Coloc/TWAS Prioritization (Paper 3)

## Introduction

This independent research repository plans and tracks gene prioritization for AD/PD GWAS loci
using cell-type-resolved colocalization and TWAS with PsychENCODE single-cell eQTLs. It provides
data-free coloc utilities for transparent review and extension.

This is **Paper 3** of the GWAS × brain cell-type series (4 papers). **It builds on Paper 1**
(`gwas-brain-celltype-heritability`), whose enrichment atlas defines the prioritized cell types
and loci taken forward to gene-level analysis. See
[docs/INTRODUCTION.md](docs/INTRODUCTION.md) for an introduction for new readers.

## Extended introduction

Series context, scientific background, method rationale (coloc vs. TWAS vs. SMR), and the full
reference list live in [docs/EXTENDED_INTRODUCTION.md](docs/EXTENDED_INTRODUCTION.md).

## Materials and methods

Full methods scope, design decisions D1–D6 with rationale, the parametric-vs-non-parametric
decision guide, and hygiene rules (genome builds, ancestry, checksums, seeds, no data in git)
are documented in [docs/METHODS.md](docs/METHODS.md). Planned work, mapped to open issues:

| Planned work | Expected outcome | Issue |
|---|---|---|
| Acquire PsychENCODE/brainSCOPE cell-type eQTLs (>1.4M sc-eQTLs) | Versioned eQTL inputs per cell type. | [#4](https://github.com/hwilner/brain-celltype-eqtl-coloc-prioritization/issues/4) |
| Colocalization (coloc) per locus × cell type | Posterior probabilities of shared causal variants. | [#5](https://github.com/hwilner/brain-celltype-eqtl-coloc-prioritization/issues/5) |
| TWAS with cell-type references | Gene-level association per prioritized cell type. | [#5](https://github.com/hwilner/brain-celltype-eqtl-coloc-prioritization/issues/5) |
| Locus-to-gene (L2G) integration | Ranked candidate gene table per locus with cell-type attribution. | [#3](https://github.com/hwilner/brain-celltype-eqtl-coloc-prioritization/issues/3) |

## Results

**Current status:** planning stage; no real-data analysis has been run.

Pre-registered, captioned paper-style tables and planned figures for the results package are in
[docs/RESULTS.md](docs/RESULTS.md); each is linked to the GitHub issue that authorizes its
computation (grid design #10; coloc posterior table #13; TWAS table #12; Paper-1 concordance #11;
L2G ranked table with druggability #8/#7; figures #17; re-run #15). The one completed result to
date is synthetic-data validation of the coloc/TWAS utilities (docs/RESULTS.md Table 6):
59/59 tests pass on `main`.

## What is included

| Path | Contents |
|---|---|
| `src/` | In-memory coloc/TWAS utilities (`coloc.py`: H0–H4 posteriors; `twas.py`: deterministic ridge weights, prediction, burden-style association test). |
| `tests/` | Synthetic spike-in tests with planted ground truth (no real data touched). |
| `docs/` | Introduction, extended introduction, methods scope, pre-registered results skeleton, contribution guidance. |

## Use and validation

```bash
python -m pip install "numpy>=1.24" "pytest>=7.0"
python -m pytest -q
```

The suite is unittest-compatible (`python -m unittest discover -s tests -v` gives the same 59
tests) and runs in about a second on synthetic data only. It collects from any working
directory, not only from the repository root.

Continuous integration (`.github/workflows/ci.yml`) runs the suite on Python 3.10, 3.11 and
3.12, runs it once more from outside the repository root, builds the declared package, and
checks that the test count quoted in this file and in `docs/RESULTS.md` still matches the
number of tests pytest collects (`tools/check_test_count.py`).

## Keywords

GWAS, eQTL, colocalization, TWAS, PsychENCODE, cell-type, Alzheimer's disease, Parkinson's disease, reproducible research.

## Documentation

- [Introduction for new readers](docs/INTRODUCTION.md)
- [Extended introduction](docs/EXTENDED_INTRODUCTION.md)
- [Methods](docs/METHODS.md)
- [Results (pre-registered skeleton)](docs/RESULTS.md)
