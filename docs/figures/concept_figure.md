# Concept Figure — Paper 3: Cell-Type eQTL Colocalization for Locus-to-Gene Prioritization

> **Note.** The rendered concept figure is [`01-concept-schematic.png`](01-concept-schematic.png) in this folder — a generated scientific illustration. This file keeps the Mermaid source of the same diagram so it remains editable and re-renderable.

**Caption:** Concept figure — the Paper 3 pipeline: harmonized AD/PD GWAS loci and a cell-type-resolved brain eQTL catalog are tested jointly by Bayesian colocalization (PP4: one shared causal variant) and TWAS; agreeing signals yield a locus × gene × cell-type prioritization table, annotated for druggability and cross-checked against Paper 1's enriched cell types.

```mermaid
flowchart LR
    A["GWAS risk loci<br/>Alzheimer's + Parkinson's<br/>(harmonized, Paper 1)"]
    B["Cell-type brain eQTL catalog<br/>~28 cell types, >1.4M associations"]
    C["Bayesian colocalization<br/>PP4: probability of one<br/>shared causal variant"]
    D["TWAS<br/>gene-expression association test"]
    E["Locus x Gene x Cell-type<br/>prioritization table"]
    F["Druggable-target shortlist<br/>(DrugBank / ChEMBL)"]
    G["Concordance check:<br/>Paper 1 heritability-enriched cell types"]
    A --> C
    B --> C
    A --> D
    B --> D
    C --> E
    D --> E
    E --> F
    E --> G
```
