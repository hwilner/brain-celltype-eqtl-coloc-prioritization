# Concept Figure — Paper 3: Cell-Type eQTL Colocalization for Locus-to-Gene Prioritization

> **Note:** A raster concept figure (`concept_figure.png`, 1536×1024, FigForge/NeurIPS flat-design style) was generated for this repository. Because the available GitHub tooling can only commit text content (verified: binary payloads are stored corrupted), the faithful figure is provided here as a Mermaid diagram that renders directly on GitHub. If `concept_figure.png` is later uploaded to this directory, it can be embedded as:
>
> `![Concept figure: GWAS risk loci and cell-type brain eQTLs feed Bayesian colocalization and TWAS, producing a locus-by-gene-by-cell-type prioritization table, a druggable-target shortlist, and a concordance check against Paper 1's heritability-enriched cell types.](figures/concept_figure.png)`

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
