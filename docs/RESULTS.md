# Results — Cell-Type eQTL Coloc/TWAS Prioritization

**Status:** planning stage; no real-data analysis has been run. This file pre-registers the
results-package structure: every table and figure below is a captioned, paper-style placeholder
whose columns, granularity, and inclusion rule are fixed now, and each is linked to the GitHub
issue that authorizes its computation. Cells are filled only when the linked issue closes;
no entry may be filled from exploratory runs outside its authorizing issue.

Legend: `—` = pending (authorizing issue open).

## Tables

**Table 1: Pre-registered coloc/TWAS grid design.** One row per trait; the locus set and final
cell-type panel are fixed by the pre-registration task before any run. Window rule, evidence
thresholds, and the TWAS confirmation rule are already fixed in `docs/METHODS.md` (D1–D3) and
recorded here. *Authorized by issue
[#10](https://github.com/hwilner/brain-celltype-eqtl-coloc-prioritization/issues/10).*

| Trait | Locus set (source) | Locus window | eQTL reference / cell-type panel | Coloc inclusion rule | TWAS confirmation rule |
|---|---|---|---|---|---|
| AD | — (prioritized loci from `gwas-brain-celltype-heritability`; list fixed by #10) | lead variant ± LD-informed window, credible set retained (METHODS D1) | — (Option B open sc-eQTL catalog, ~28 cell types, is primary unless the PsychENCODE DUA resolves; METHODS D3) | PP4 ≥ 0.8, must survive p12 ×10/÷10 and LD-panel sensitivity grid (METHODS D2, D4) | TWAS significant after FDR within trait × cell type (METHODS D2, D5) |
| PD | — (as above) | as above | as above | as above | as above |

**Table 2: Coloc posterior summary per locus × gene × cell type.** Full grid over the
pre-registered locus set; PP3/PP4 from `src/coloc.py`; the sensitivity column flags rows that
fail the prior × LD-panel grid (METHODS D4). *Authorized by issue
[#13](https://github.com/hwilner/brain-celltype-eqtl-coloc-prioritization/issues/13).*

| Trait | Locus (lead variant) | Cell type | Gene | n variants | PP3 | PP4 | Survives sensitivity grid |
|---|---|---|---|---|---|---|---|
| — | — | — | — | — | — | — | — |

**Table 3: TWAS association results per gene × cell type.** Burden-style summary-statistic TWAS
from `src/twas.py` with cell-type references; FDR within trait × cell type (METHODS D5); held-out
expression-model R² reported per gene as a model-quality gate. *Authorized by issue
[#12](https://github.com/hwilner/brain-celltype-eqtl-coloc-prioritization/issues/12).*

| Trait | Cell type | Gene | TWAS z | p | FDR q | Held-out R² |
|---|---|---|---|---|---|---|
| — | — | — | — | — | — | — |

**Table 4: Concordance of colocalizing cell types with heritability-enriched cell types.**
Hypergeometric overlap test on the shared taxonomy (METHODS D6); the background universe (all
genes/cell types testable in both resources) is stated in the filled version. *Authorized by
issue [#11](https://github.com/hwilner/brain-celltype-eqtl-coloc-prioritization/issues/11).*

| Trait | Colocalizing cell types (PP4 ≥ 0.8) | Heritability-enriched cell types | Overlap | Hypergeometric p | FDR q |
|---|---|---|---|---|---|
| AD | — | — | — | — | — |
| PD | — | — | — | — | — |

**Table 5: L2G ranked candidate genes with cell-type attribution and druggability.** Ranking rule
fixed and documented before integration; druggability from versioned DrugBank/LINCS dumps with
provenance recorded; source versions cited in the filled version. *Authorized by issues
[#8](https://github.com/hwilner/brain-celltype-eqtl-coloc-prioritization/issues/8) (ranking) and
[#7](https://github.com/hwilner/brain-celltype-eqtl-coloc-prioritization/issues/7) (druggability).*

| Trait | Locus | Rank | Gene | Attributed cell type | Coloc PP4 | TWAS FDR q | DrugBank overlap | LINCS overlap |
|---|---|---|---|---|---|---|---|---|
| — | — | — | — | — | — | — | — | — |

**Table 6: Synthetic-data validation summary (completed).** Data-free spike-in validation of the
coloc/TWAS utilities on simulated summary statistics with planted ground truth; no real GWAS or
eQTL data touched. Suite: `tests/test_coloc.py` + `tests/test_twas.py`, run with
`python -m pytest -q` (unittest-compatible). *Fulfils the acceptance criteria of closed issues
[#9](https://github.com/hwilner/brain-celltype-eqtl-coloc-prioritization/issues/9) (coloc) and
[#6](https://github.com/hwilner/brain-celltype-eqtl-coloc-prioritization/issues/6) (TWAS).*

**Table 6 verification record.** One row per executed re-run of the suite. Only the most recent
row describes the current state of `main`; earlier rows are the historical record of the
revisions they were run against.

| Date | Ref | Scope | Outcome | Environment | Notes |
|---|---|---|---|---|---|
| 2026-10-13 | `main` | full suite | 54/54 tests pass | Python 3.12 | Issues #9 and #6 accepted. |
| 2026-11-21 | `main` | full suite | 59/59 tests pass | Python 3.11 | Adds the LD positive-semi-definiteness check (issue #18), a null-calibration check driven through `twas_association` itself, the declared dependencies and pytest configuration (issue #19), and the CI workflow with a documented-test-count guard (issue #20). |

This record covers the software only. It says nothing about Tables 1-5, whose authorizing issues
are still open and whose cells therefore stay `—`.

| Component | Planted ground truth | Recovery criterion | Result |
|---|---|---|---|
| coloc posterior (H0–H4) | shared causal variant / two distinct variants / null / trait-1-only / trait-2-only loci | correct hypothesis dominant (PP ≥ 0.8; null PP0 > 0.95) | recovered in all five planted cases |
| coloc numerics | repeated calls; one-variant locus; prior scaling | deterministic; H3 = 0 for one-variant loci; stronger p12 raises PP4 | pass |
| TWAS weights | three planted causal variants in AR(1) LD | held-out R² ≥ 0.6; planted variants dominate weights (sign and magnitude order); bitwise-identical refits | pass |
| TWAS burden test | planted mediation (effect_scale ±10); 500-draw null | z > 5 and p ≤ 1e-6 for planted signal; null rejection fraction within [0.02, 0.10] at nominal 0.05 | pass |

## Figures (planned)

**Figure 1: Coloc grid heatmap.** PP4 across the pre-registered locus × cell-type grid per trait,
generated deterministically from the versioned posterior table (Table 2). *Authorized by issue
[#17](https://github.com/hwilner/brain-celltype-eqtl-coloc-prioritization/issues/17).*

**Figure 2: TWAS associations and L2G ranking summary.** Per-cell-type TWAS associations and the
ranked L2G table visualization, from versioned Tables 3 and 5. *Authorized by issue
[#17](https://github.com/hwilner/brain-celltype-eqtl-coloc-prioritization/issues/17).*

## Reproducibility

- Results-table generation scripts: issue [#14](https://github.com/hwilner/brain-celltype-eqtl-coloc-prioritization/issues/14).
- Figure scripts (regenerate deterministically from versioned inputs): issue [#17](https://github.com/hwilner/brain-celltype-eqtl-coloc-prioritization/issues/17).
- Clean-room re-run from the frozen input manifest: issue [#15](https://github.com/hwilner/brain-celltype-eqtl-coloc-prioritization/issues/15) — **deferred (needs environment/data)** until the first real results package exists.

## Notes

- All biological enrichment numbers referenced in docs (AD OPC/Vascular/Microglia, PD clusters)
  belong to the companion repository `gwas-brain-celltype-heritability`; this repo reports gene-level evidence only.
- No locus is claimed on any single method: headline claims require PP4 ≥ 0.8 plus TWAS FDR
  significance plus survival of the sensitivity grid (METHODS D2, D4).
