# Extended Introduction — Paper 3: Cell-Type eQTL Colocalization for Locus-to-Gene Prioritization

**Builds on:** Paper 1 (`gwas-brain-celltype-heritability`), which supplies the prioritized cell types and loci — with **real results already in hand**: FinnGen R11 Alzheimer's (AD) heritability concentrated in OPCs (z = 5.73), vascular cells (z = 5.51), and microglia (z = 3.84); Parkinson's (PD) enriched in 11 cell clusters at FDR < 0.05 (top: CA4_197, p = 5.3e-13). **Informed by:** Paper 2's cross-species concordance. **Consumed by:** Paper 4 (`psych-gwas-celltype-extension`), which reuses this pipeline unchanged.

**Audience:** this document assumes zero biology background.

## The sixty-second version

A genome-wide association study (GWAS) is like a city-wide crime heat map: it tells you *which neighborhoods* trouble happens in, not *which house*. Each GWAS "locus" is a neighborhood — a stretch of DNA up to millions of letters long containing several genes. This paper's job is to go from neighborhoods to houses: for every AD and PD locus, name the specific gene whose activity the risk variant probably changes, and the specific brain cell type in which that change matters. Two tools do this — **colocalization** (do the disease signal and a gene-control signal share the same causal DNA letter?) and **TWAS** (does genetically predicted gene activity itself predict disease?) — applied, for the first time systematically for AD/PD, to cell-type-resolved gene-control maps.

## Neighborhoods, dials, and mountains

Three metaphors carry the whole paper:

**GWAS finds neighborhoods.** DNA spelling differences that raise disease risk are scattered across the genome. Because DNA is inherited in chunks, a GWAS usually can't tell which of several correlated spellings in a neighborhood is the culprit — this correlation structure is called *linkage disequilibrium* (LD). So a "hit" is a neighborhood, not an address [1,2].

**eQTLs find which gene's dial a variant turns.** Most risk spellings don't sit inside genes; they sit near the *dials* (regulatory DNA) that control how loudly a gene is expressed in a given cell type. An **eQTL** (expression quantitative trait locus) is a measured connection: "people with spelling G at this position have higher expression of gene X." Cell-type eQTL catalogs — from single-nucleus studies across hundreds of brain donors, now exceeding 1.4 million associations across ~28 brain cell types — tell us, per cell type, which dial controls which gene.

**Colocalization checks whether two peaks are the same mountain.** Stand far away and you see two peaks: the GWAS signal at a locus, and the eQTL signal for gene X. Are they one mountain seen twice, or two nearby mountains? Two independent signals can sit close together purely because of LD — the same chunk-inheritance blur that plagues GWAS. Colocalization [5] is the formal test: compare the full pattern of association strengths across the neighborhood under both stories, and compute the probability that one shared causal spelling drives both.

Why cell type is the crux: bulk-tissue eQTLs average across dozens of cell types. A dial that only works in microglia (~a few percent of cortical cells) is nearly invisible in bulk, and a bulk-level hit can't say which cell it acts in. This is exactly where the disease biology lives — Paper 1's real AD results point at microglia and other non-neuronal types. Cell-type eQTLs let us test "the AD signal and the microglial dial for gene X are the same mountain" directly, rather than hoping a cortical average shows it.

```mermaid
graph TD
    subgraph Locus[One GWAS locus = one neighborhood]
        V1[variant 1] --- V2[causal variant?] --- V3[variant 3]
    end
    V2 -->|turns dial of| G[gene X expression<br/>in microglia]
    G -->|changes risk of| D[Alzheimer's disease]
    H1[GWAS peak] -. same mountain? .- H2[cell-type eQTL peak]
    H1 --- Locus
    H2 --- Locus
```

## What Paper 1 gives us, and what's missing

Paper 1 answered *where*: its enrichment atlas says AD heritability piles up in OPC, vascular, and microglial gene programs, and PD heritability in 11 fine neuronal clusters. But enrichment is genome-wide and cell-type-level — it never names a gene at a locus. This paper answers *which gene*: at each significant AD/PD locus, which gene's cell-type-specific expression signal shares a causal variant with the disease signal. The two designs validate each other: a colocalized gene sitting in a Paper-1-enriched cell type is far more credible than either signal alone; and Paper 1's enrichments gain mechanistic teeth when they resolve into concrete locus-to-gene assignments [7,8,9,10].

## The pipeline

```mermaid
flowchart TD
    A[Harmonized AD/PD GWAS<br/>Paper 1 outputs] --> B[Clump into independent loci<br/>+ credible regions]
    C[Cell-type brain eQTL catalog<br/>>1.4M associations, ~28 cell types] --> D[coloc per locus x gene x cell type<br/>-> PP4]
    B --> D
    C --> E[TWAS with cell-type<br/>expression references]
    B --> E
    D --> F{Cross-method agreement?}
    E --> F
    F -->|coloc PP4 high AND TWAS significant| G[High-confidence locus-to-gene table]
    H[Paper 1 heritability-enriched cell types] --> I[Concordance check]
    G --> I
    I --> J[Druggability annotation<br/>DrugBank / ChEMBL] --> K[Ranked locus x gene x cell-type table]
```

## Key formulas in plain sentences

**1. Coloc posterior probability PP4 [5].** Coloc weighs five mutually exclusive stories per locus: no signal, GWAS-only, eQTL-only, two different causal variants, or one shared causal variant. PP4 is *"the probability, given the association patterns across the whole neighborhood, that the disease signal and the gene-expression signal are driven by the same single DNA letter"* — PP4 above ~0.8 is the usual bar for "same mountain." (Bayesian updating intuition: StatQuest, "Bayes' Theorem": https://www.youtube.com/watch?v=9wCnvr7Xw4E ; 3Blue1Brown, "Bayes theorem": https://www.3blue1brown.com/lessons/bayes-theorem)

**2. TWAS [6].** First learn, from reference donors, *"how much of gene X's expression in this cell type is predictable from nearby DNA spellings"* (a small prediction model); then in the GWAS data ask *"do people whose DNA predicts higher gene-X expression also have higher disease risk?"* — a significant answer nominates the gene without ever measuring expression in the GWAS participants. (Regression intuition: StatQuest, "Linear Regression": https://www.youtube.com/watch?v=nk2CQITm_eo ; Seeing Theory, "Regression": https://seeing-theory.brown.edu)

**3. Enrichment z-score (carried over from Paper 1 [12]).** *"Excess heritability in a gene set, divided by how much that excess would wobble by chance"* — reused here in the concordance check that asks whether colocalized genes land in Paper-1-enriched cell types more than expected.

## Where this paper sits in the series

```mermaid
flowchart LR
    P1[gwas-brain-celltype-heritability<br/>Paper 1: WHERE risk concentrates<br/>REAL: AD OPC/Vasc/Micro; PD 11 clusters] --> P3[brain-celltype-eqtl-coloc-prioritization<br/>Paper 3: THIS PAPER - WHICH GENE]
    P2[gwas-cross-species-celltype-mapping<br/>Paper 2: conserved in mouse?] --> P3
    P3 --> P4[psych-gwas-celltype-extension<br/>Paper 4: same pipeline on SCZ/BIP/MDD/ADHD]
```

## Prior work and the gap

Giambartolomei et al. built the coloc framework [5]; Gusev et al. built TWAS [6]. Large bulk brain eQTL efforts (GTEx, PsychENCODE) enabled bulk-level colocalization, and locus-specific follow-ups have implicated individual genes such as *TREM2* and *BIN1* in AD [1]. But the flagship AD/PD GWAS papers [1,2] predate cell-type eQTL catalogs, and nobody has run genome-wide, per-cell-type colocalization and TWAS for AD and PD conditioned on heritability-prioritized cell types — producing a locus × gene × cell-type prioritization table with cross-method consistency checks. That is this paper.

## What this could change

1. A locus × gene × cell-type table for AD and PD with a posterior evidence number per assignment — the difference between "somewhere in this neighborhood" and "this gene, in microglia, with PP4 = 0.9."
2. A count of how many loci gain a candidate gene only when cell-type (not bulk) eQTLs are used — measuring the resolution that single-cell references buy.
3. A druggable-target shortlist (overlap with DrugBank/ChEMBL) grounded in cell-type-specific genetic evidence — the shortest honest path from GWAS to a therapeutic hypothesis.
4. The pipeline, frozen, reused unchanged by Paper 4 on psychiatric GWAS.

## Scope and honesty box

- Colocalization is statistical evidence of a shared signal, **not proof of causality**. PP4 fails under allelic heterogeneity (two independent causal variants at one locus look like two mountains even when one drives both traits through different genes), and rare cell types remain donor- and coverage-limited in current eQTL catalogs.
- Functional validation (CRISPR, reporter assays) is out of scope.
- GWAS and eQTL references are European-ancestry, which bounds portability.

## References

References are shared with `docs/INTRODUCTION.md`; numbers match that file.

1. Bellenguez C, et al. *Nature Genetics* 54:412–436 (2022). doi:10.1038/s41588-022-01024-9
2. Nalls MA, et al. *The Lancet Neurology* 18:1091–1102 (2019). doi:10.1016/S1474-4422(19)30320-5
3. Trubetskoy V, et al. *Nature* 604:502–508 (2022). doi:10.1038/s41586-022-04434-5
4. Howard DM, et al. *Nature Neuroscience* 22:343–352 (2019). doi:10.1038/s41593-018-0326-7
5. Giambartolomei C, et al. *PLoS Genetics* 10:e1004383 (2014). doi:10.1371/journal.pgen.1004383
6. Gusev A, et al. *Nature Genetics* 48:245–252 (2016). doi:10.1038/ng.3506
7. Bryois J, et al. *Nature Genetics* 52:482–493 (2020). doi:10.1038/s41588-020-0610-9
8. Skene NG, et al. *Nature Genetics* 50:825–833 (2018). doi:10.1038/s41588-018-0129-5
9. Jagadeesh KA, et al. *Nature Genetics* 54:1479–1492 (2022). doi:10.1038/s41588-022-01187-9
10. Finucane HK, et al. *Nature Genetics* 50:621–629 (2018). doi:10.1038/s41588-018-0081-4
11. Siletti K, et al. *Science* 382:eadd7046 (2023). doi:10.1126/science.add7046
12. Finucane HK, et al. *Nature Genetics* 47:1228–1235 (2015). doi:10.1038/ng.3404
13. de Leeuw CA, et al. *PLoS Computational Biology* 11:e1004219 (2015). doi:10.1371/journal.pcbi.1004219
14. Roadmap Epigenomics Consortium. *Nature* 518:317–330 (2015). doi:10.1038/nature14248
