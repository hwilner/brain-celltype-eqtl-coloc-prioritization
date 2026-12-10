# Methods — Cell-Type eQTL Coloc/TWAS Prioritization

**Audience:** new contributors. This file states what is done, what is intended, every planned design decision with rationale, and the hygiene rules. References use the numbering of `docs/INTRODUCTION.md`.

## Done

Honest status: **this repository is at the scaffolding stage. No analysis has been run.**

- `src/` — data-free, in-memory coloc/TWAS utilities (posterior computation and association helpers operating on passed-in summary-statistic tables; no data files).
- `tests/` — synthetic-data tests for colocalization statistics (`python -m pytest -q` passes).
- `docs/` — this documentation set.
- Issue cards defining the planned work (linked below).

No GWAS, eQTL, or drug-database data have been ingested. All biological numbers quoted in docs (e.g., the AD OPC/Vascular/Microglia and PD cluster enrichments) belong to the companion repo `gwas-brain-celltype-heritability`.

## Intended

Planned pipeline, mapped to open issues:

| Step | Issue | Output |
|---|---|---|
| Acquire PsychENCODE cell-type eQTLs (handle DUA if needed) | [#4](https://github.com/hwilner/brain-celltype-eqtl-coloc-prioritization/issues/4) | Versioned per-cell-type eQTL summary statistics. |
| Implement coloc/TWAS utilities with synthetic tests | [#1](https://github.com/hwilner/brain-celltype-eqtl-coloc-prioritization/issues/1) | Validated coloc + TWAS engine (extends current `src/`). |
| Run coloc/TWAS grid on prioritized loci | [#5](https://github.com/hwilner/brain-celltype-eqtl-coloc-prioritization/issues/5) | PP4 per locus × gene × cell type; TWAS z per gene × cell type. |
| L2G integration + druggability annotation | [#3](https://github.com/hwilner/brain-celltype-eqtl-coloc-prioritization/issues/3) | Ranked locus × gene × cell-type table; DrugBank/ChEMBL flags. |
| Results package + manuscript outline | [#2](https://github.com/hwilner/brain-celltype-eqtl-coloc-prioritization/issues/2) | Frozen tables/figures. |

## Design decisions and rationale

### D1. Locus definition
Genome-wide significant AD [1]/PD [2] hits are clumped from the harmonized summary statistics of `gwas-brain-celltype-heritability`; each locus = lead variant ± LD-informed window, with the credible set retained for prior sensitivity. Rationale: identical harmonization to the companion heritability analysis keeps the concordance checks against it method-matched.

### D2. Evidence method: coloc vs. SMR vs. TWAS — assumptions and when each is valid — UNDECIDED as primary; all three planned
- **coloc [5].** *Assumptions:* at most one causal variant per trait per locus (single-causal-variant assumption); traits measured in overlapping ancestry; summary statistics well-calibrated. *Valid when:* the locus is simple (no allelic heterogeneity) and LD references match. *Failure mode:* heterogeneity inflates PP3 (two variants) and kills PP4 even for genuinely causal genes.
- **TWAS [6].** *Assumptions:* the expression prediction model (trained in the eQTL reference) transfers to GWAS participants; effect of the gene is mediated through expression in the assayed tissue/cell type. *Valid when:* prediction R² is adequate and the reference cell type matches the causal one. *Failure mode:* significant TWAS can reflect LD tagging of a nearby causal variant that acts on a *different* gene — TWAS alone cannot distinguish "same mountain" from "adjacent mountains"; hence pairing with coloc.
- **SMR (summary Mendelian randomization).** *Assumptions:* the eQTL variant is a valid instrument — it affects disease only through that gene's expression (no horizontal pleiotropy); the HEIDI test then screens for LD-driven disagreement. *Valid when:* a strong single instrument exists. *Failure mode:* HEIDI has limited power, so SMR can pass pleiotropic loci; and instrument strength is weak for low-heritability expression.

**Selection rule:** coloc PP4 is the primary statistic (directly answers the "same mountain" question; synthetic tests in Issue #1 target it). TWAS is the required independent confirmation — a locus-to-gene claim needs PP4 ≥ 0.8 **and** TWAS significant after FDR within trait × cell type. SMR+HEIDI is run as a sensitivity analysis at loci where coloc fails (PP3 high) to check for allelic heterogeneity rather than absence of effect. No locus is claimed on any single method.

### D3. eQTL dataset choice — UNDECIDED, both options kept
- **Option A: PsychENCODE single-cell eQTLs.** Largest brain-matched resource, deep cell-type resolution; may carry data-use-agreement friction (Issue #4 explicitly tracks this).
- **Option B: openly processed sc-eQTL catalog (>1.4M associations, ~28 cell types, ~388 donors).** Immediately usable, no DUA; slightly coarser cell-type labels.

**Selection rule:** start with B for pipeline development and primary grid (no access risk). If the DUA resolves before the freeze date set in Issue #5, rerun the grid with A and report concordance; if A adds cell types absent from B (e.g., finer microglial states matching the AD hits of `gwas-brain-celltype-heritability`), those types become the primary claims and B the replication. If the DUA does not resolve, B is primary and the limitation is stated.

### D4. Priors and LD sensitivity
Coloc priors (p1, p2, p12) default to the published standard; sensitivity runs vary p12 one order of magnitude each way and swap LD reference panels. Rationale: PP4 is prior-sensitive at moderate-evidence loci; claims that survive the prior grid are the ones we put in the headline table.

### D5. Multiple testing
FDR within trait × cell type for the grid; a stringent genome-wide threshold for primary claims; loci are tested for all genes in the credible region, so per-locus gene counts enter the FDR pool. Rationale: matches the pre-registered analysis plan in the issue cards and keeps reuse of this pipeline in later work trivially comparable.

### D6. Concordance with the heritability analysis
Colocalizing cell types are tested for overlap with the heritability-enriched types of `gwas-brain-celltype-heritability` (hypergeometric on the shared taxonomy). Rationale: mutual validation — agreement means two independent statistical designs implicate the same cells.

## Parametric vs. non-parametric decision guide

**Parametric tests** assume a specified null distribution (e.g., TWAS z ~ Normal; coloc's Bayesian model with explicit likelihoods). They are powerful when assumptions hold, silently wrong when not. **Non-parametric tests** (permutation, rank-based) assume almost nothing but cost power.

```mermaid
flowchart TD
    Q1{Null distribution known under<br/>stated assumptions?} -->|yes| Q2{Assumptions checkable<br/>and checked? LD match,<br/>single causal variant, R2}
    Q1 -->|no| NP[Non-parametric / permutation]
    Q2 -->|yes| P[Parametric / model-based<br/>coloc, TWAS, SMR]
    Q2 -->|no| NP
    P --> S[Sensitivity grid:<br/>priors, LD panel, method swap]
```

Concrete rules for this paper:

- **coloc and TWAS: model-based (parametric)** — but every PP4 ≥ 0.8 claim must pass the sensitivity grid (priors × LD panel) and a TWAS cross-check. Rule: no headline number from a single parameterization.
- **Overlap/concordance tests (coloc types vs. heritability-enriched types; druggability enrichment): parametric hypergeometric** with the background universe = all genes testable in both resources, always stated.
- **Cross-method agreement summaries across loci: non-parametric (sign test / permutation over locus labels)**, because the null distribution of "fraction of loci where coloc and TWAS agree" depends on LD structure we do not model. Rule: ≥10,000 permutations, fixed seed.
- **Disagreement rule:** if parametric and permutation answers conflict, the non-parametric result governs and the assumption failure is investigated before publication.

## Hygiene rules

- **Genome builds.** AD/PD summary statistics, eQTL catalogs, and LD references come in mixed GRCh37/GRCh38. **Mismatched builds break coloc catastrophically** (variant IDs and positions stop aligning). Record source build per file; lift with chain files; verify by variant-overlap percentage with the harmonized inputs of `gwas-brain-celltype-heritability` and spot-check landmark loci (APOE region for AD; SNCA region for PD).
- **Ancestry bias.** GWAS, eQTL donors, and LD panels are European-ancestry. eQTL effect sizes do not transfer cleanly across ancestries; this bounds portability and is stated wherever prioritized genes are reported.
- **Checksums.** SHA-256 for every downloaded file (eQTL catalog, GTEx/PsychENCODE comparators, DrugBank/ChEMBL dumps), committed under `data/checksums.md` when acquisition begins (Issue #4).
- **Seeds.** All stochastic steps (clumping tie-breaks, permutations, any TWAS cross-validation) take explicit seeds recorded in the run manifest.
- **No data in git.** Versioned pointers + checksums only.

## Validation plan before any real run

1. Synthetic coloc: planted shared-causal-variant loci must return PP4 ≥ 0.8; planted two-variant loci must return PP3 high (Issue #1 extends `tests/`).
2. Negative control: coloc grid against a non-brain trait should yield near-zero high-PP4 calls in brain cell types.
3. Build/liftover audit committed with the first real PP4 table.

## References

See `docs/INTRODUCTION.md` for the full list. Most load-bearing here: [1] AD GWAS, [2] PD GWAS, [5] coloc, [6] TWAS, [9] sc-linker, [11] human ABC Atlas, [12] S-LDSC.
