# Brain Cell-Type eQTL Coloc/TWAS Prioritization (Paper 3)

This independent research repository plans and tracks gene prioritization for AD/PD GWAS loci using cell-type-resolved colocalization and TWAS with PsychENCODE single-cell eQTLs. It provides data-free coloc utilities for transparent review and extension.

## Series position

This is **Paper 3** of the GWAS × brain cell-type series (4 papers). **It builds on Paper 1** (`gwas-brain-celltype-heritability`), whose enrichment atlas defines the prioritized cell types and loci taken forward to gene-level analysis.

## Research plan

| Planned work | Expected outcome |
|---|---|
| Acquire PsychENCODE/brainSCOPE cell-type eQTLs (>1.4M sc-eQTLs) | Versioned eQTL inputs per cell type. |
| Colocalization (coloc) per locus × cell type | Posterior probabilities of shared causal variants. |
| TWAS with cell-type references | Gene-level association per prioritized cell type. |
| Locus-to-gene (L2G) integration | Ranked candidate gene table per locus with cell-type attribution. |

**Current status:** planning stage; no analysis has been run.

## What is included

| Path | Contents |
|---|---|
| `src/` | In-memory coloc/TWAS utilities. |
| `tests/` | Synthetic tests for colocalization statistics. |
| `docs/` | Research status, methods scope, and contribution guidance. |

## Use and validation

```bash
python -m pytest -q
```

## Keywords

GWAS, eQTL, colocalization, TWAS, PsychENCODE, cell-type, Alzheimer's disease, Parkinson's disease, reproducible research.

## Documentation

- [Introduction for new readers](docs/INTRODUCTION.md)
