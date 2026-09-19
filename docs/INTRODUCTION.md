# Introduction — Paper 3: Cell-Type Coloc/TWAS Gene Prioritization

**Series note:** This is **Paper 3 of 4** in the GWAS × brain cell-type series. **It builds on Paper 1** (`gwas-brain-celltype-heritability`), which supplies the prioritized cell types and loci; Paper 2's concordance results inform cross-species interpretation of prioritized genes.

## Background

Heritability enrichment (Paper 1) localizes signal to cell types but not to genes. PsychENCODE Phase 2 / brainSCOPE provides >1.4M single-cell eQTLs across 28 brain cell types from 388 donors — enabling locus-to-gene mapping at cell-type resolution, which flagship consortium papers have not exhausted. Processed data are open; genotype-level data need a Synapse DUA (request early if needed).

## Research questions

1. Which genes colocalize with AD/PD GWAS loci in which specific cell types?
2. Do prioritized genes concentrate in the heritability-enriched cell types of Paper 1?
3. Which prioritized genes are druggable (DrugBank/LINCS overlap)?

## Data

| Resource | Scale | Access |
|---|---|---|
| PsychENCODE/brainSCOPE sc-eQTLs | >1.4M | Open (processed) / DUA (genotypes) |
| Paper 1 GWAS inputs | internal | This series |
| DrugBank/LINCS | reference | Open/licensed |

## Methods

coloc per locus × cell type, TWAS/FUSION-style with cell-type references, L2G integration, druggability annotation.

## Expected contributions

- A cell-type-attributed gene prioritization table for AD/PD loci.
- Reusable coloc pipeline applied in Paper 4.

## Scope and boundary

Planning, software, and synthetic tests live here. Prioritization is statistical evidence, not proof of causality; functional validation is outside scope.
