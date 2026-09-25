# Extended Introduction — Paper 3: Cell-Type eQTL Colocalization for Locus-to-Gene Prioritization

*A no-prerequisites walkthrough. Every technical idea is first shown on a tiny made-up example you can verify by hand.*

**Builds on:** Paper 1 (`gwas-brain-celltype-heritability`), which supplies the prioritized cell types and loci — with **real results already in hand**: FinnGen R11 Alzheimer's (AD) heritability concentrated in OPCs (z = 5.73), vascular cells (z = 5.51), and microglia (z = 3.84); Parkinson's (PD) enriched in 11 cell clusters at FDR < 0.05 (top: CA4_197, p = 5.3e-13). **Informed by:** Paper 2's cross-species concordance. **Consumed by:** Paper 4 (`psych-gwas-celltype-extension`), which reuses this pipeline unchanged.

![Concept figure: GWAS risk loci and cell-type brain eQTLs feed Bayesian colocalization and TWAS, producing a locus-by-gene-by-cell-type prioritization table.](figures/01-concept-schematic.png)

*Concept figure: the Paper 3 pipeline in one picture. (Mermaid-renderable version: [figures/concept_figure.md](figures/concept_figure.md).)*

![Data collection and measurement workflow: cell-type-resolved eQTL summary data from brain single-cell studies are paired with harmonized GWAS loci for colocalization analysis](figures/02-data-collection.png)

*Data workflow: Cell-type-resolved eQTL summary data from brain single-cell studies are paired with harmonized GWAS loci for colocalization analysis.*

## The sixty-second version

A genome-wide association study (GWAS) is like a city-wide crime heat map: it tells you *which neighborhoods* trouble happens in, not *which house*. Each GWAS "locus" is a neighborhood — a stretch of DNA containing several genes. This paper goes from neighborhoods to houses: for every AD and PD locus, name the specific gene whose activity the risk variant probably changes, and the specific brain cell type in which that change matters. Two tools do this — **colocalization** (do the disease signal and a gene-control signal share the same causal DNA letter?) and **TWAS** (does genetically predicted gene activity itself predict disease?) — applied systematically for AD/PD to cell-type-resolved gene-control maps.

## Ingredient 1: what a GWAS finds (a six-person example)

Here is the entire GWAS idea on six made-up people, one DNA position, one trait:

| Person | Genotype (copies of G) | Trait score |
|---|---|---|
| 1 | 0 | 50 |
| 2 | 0 | 52 |
| 3 | 1 | 55 |
| 4 | 1 | 57 |
| 5 | 2 | 61 |
| 6 | 2 | 63 |

Each extra G copy comes with a higher score (averages 51, 56, 62). That slope is an **association**; its size is the **effect size**, and the slope divided by how wobbly it is (with 6 people: very wobbly; with 500,000: solid) is the **z-score**. A GWAS repeats this at millions of positions [1,2].

## Ingredient 2: why a "hit" is a neighborhood, not a house — LD by toy example

DNA is inherited in chunks, not letter by letter. Imagine three positions on the same chunk, and four people:

| Person | Position 1 | Position 2 | Position 3 | Disease? |
|---|---|---|---|---|
| 1 | A | T | G | yes |
| 2 | A | T | G | yes |
| 3 | C | A | A | no |
| 4 | C | A | A | no |

All three positions perfectly "predict" disease — because the three spellings travel together as one inherited block. This traveling-together is **linkage disequilibrium (LD)**. Only position 2 might be the true culprit, but the data alone cannot tell which of the three it is. So every GWAS hit is a *neighborhood* of correlated spellings, often spanning several genes [1,2].

## Ingredient 3: eQTLs — measuring which dial a variant turns

Most risk spellings sit not inside genes but near the **dials** (regulatory DNA) controlling how loudly a gene is expressed in a given cell type. An **eQTL** (expression quantitative trait locus) is a measured dial connection, and you can build one from a table just like the GWAS one:

| Donor | Genotype at position P | Gene X activity in their microglia |
|---|---|---|
| 1 | 0 | 10 |
| 2 | 0 | 11 |
| 3 | 1 | 14 |
| 4 | 1 | 15 |
| 5 | 2 | 19 |
| 6 | 2 | 20 |

Same procedure, new trait: instead of "disease vs. not," the trait is "how loud is gene X in this cell type." The climb (10.5 → 14.5 → 19.5) says: *position P is a dial for gene X in microglia*. Cell-type eQTL catalogs — from single-nucleus studies across hundreds of brain donors, now exceeding 1.4 million associations across ~28 brain cell types — are millions of such measurements, one per variant × gene × cell type.

Why cell type is the crux: bulk-tissue eQTLs average across dozens of cell types. A dial that only works in microglia (a few percent of cortical cells) is diluted to invisibility in a bulk average, and a bulk hit can't say which cell it acts in. Paper 1's real AD results point at microglia and other non-neuronal types — exactly where bulk averages are weakest.

## Ingredient 4: colocalization — are two peaks the same mountain?

Now combine the ingredients. At one locus we have two "heat maps" over the same positions: the GWAS disease signal and the eQTL dial signal for gene X. Picture the z-scores across five positions:

| Position | GWAS z | eQTL z |
|---|---|---|
| 1 | 0.3 | 0.2 |
| 2 | 1.1 | 0.9 |
| 3 | **5.8** | **5.5** |
| 4 | 1.4 | 1.2 |
| 5 | 0.4 | 0.1 |

The two maps rise and fall *together*, peaking at the same position. That is what one shared causal spelling (blurred by LD onto its neighbors) looks like. The alternative — two different causal spellings — would show two mismatched peaks. **Colocalization** [5] formalizes this pattern-matching: it weighs five mutually exclusive stories per locus (no signal; GWAS-only; eQTL-only; two different causal variants; one shared causal variant) and returns the probability of each. **PP4** is *"the probability, given the association patterns across the whole neighborhood, that the disease signal and the gene-expression signal are driven by the same single DNA letter"* — PP4 above ~0.8 is the usual bar for "same mountain."

## Ingredient 5: TWAS — predicting the dial reading from DNA

**TWAS** [6] is a second, independent route to the same question, in two steps you already know:

1. From reference donors, learn a small prediction rule: *"how much of gene X's microglial expression is predictable from nearby DNA spellings?"* (Just the eQTL table above, fit as a rule.)
2. In the GWAS data, ask: *"do people whose DNA predicts higher gene-X expression also have higher disease risk?"*

A significant answer nominates the gene without ever measuring expression in the GWAS participants. Genes significant by **both** colocalization and TWAS are our high-confidence calls.

Two shorthand terms from Paper 1, reused here: **heritability** is the fraction of differences between people that lines up with DNA spelling differences overall; an **enrichment z-score** is "excess disease signal in a gene set, divided by how much that excess would wobble by chance" [12]. And **FDR**: testing thousands of locus × gene × cell-type combinations means some would pass by luck (flip 436 coins and one lands heads 8 times running); the FDR q-value caps the expected fraction of such false alarms in our hit lists.

## What Paper 1 gives us, and what's missing

Paper 1 answered *where*: AD heritability piles up in OPC, vascular, and microglial gene programs; PD heritability in 11 fine neuronal clusters. But enrichment is genome-wide and cell-type-level — it never names a gene at a locus. This paper answers *which gene*. The two designs validate each other: a colocalized gene in a Paper-1-enriched cell type is far more credible than either signal alone [7,8,9,10].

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

## Where this paper sits in the series

```mermaid
flowchart LR
    P1[gwas-brain-celltype-heritability<br/>Paper 1: WHERE risk concentrates<br/>REAL: AD OPC/Vasc/Micro; PD 11 clusters] --> P3[brain-celltype-eqtl-coloc-prioritization<br/>Paper 3: THIS PAPER - WHICH GENE]
    P2[gwas-cross-species-celltype-mapping<br/>Paper 2: conserved in mouse?] --> P3
    P3 --> P4[psych-gwas-celltype-extension<br/>Paper 4: same pipeline on SCZ/BIP/MDD/ADHD]
```

## Prior work and the gap

Giambartolomei et al. built the coloc framework [5]; Gusev et al. built TWAS [6]. Large bulk brain eQTL efforts (GTEx, PsychENCODE) enabled bulk-level colocalization, and locus-specific follow-ups have implicated genes such as *TREM2* and *BIN1* in AD [1]. But the flagship AD/PD GWAS papers [1,2] predate cell-type eQTL catalogs, and nobody has run genome-wide, per-cell-type colocalization and TWAS for AD and PD conditioned on heritability-prioritized cell types — producing a locus × gene × cell-type prioritization table with cross-method consistency checks. That is this paper.

## What this could change

1. A locus × gene × cell-type table for AD and PD with a posterior evidence number per assignment — the difference between "somewhere in this neighborhood" and "this gene, in microglia, with PP4 = 0.9."
2. A count of how many loci gain a candidate gene only when cell-type (not bulk) eQTLs are used — measuring what single-cell references buy.
3. A druggable-target shortlist (overlap with DrugBank/ChEMBL) grounded in cell-type-specific genetic evidence.
4. The pipeline, frozen, reused unchanged by Paper 4 on psychiatric GWAS.

## Learning links

- Bayes' theorem (the engine inside PP4): StatQuest: https://www.youtube.com/watch?v=9wCnvr7Xw4E ; 3Blue1Brown: https://www.3blue1brown.com/lessons/bayes-theorem
- Regression (the engine inside TWAS): StatQuest: https://www.youtube.com/watch?v=nk2CQITm_eo ; Seeing Theory: https://seeing-theory.brown.edu

## Scope and honesty box

- Colocalization is statistical evidence of a shared signal, **not proof of causality**. PP4 fails under allelic heterogeneity (two independent causal variants at one locus), and rare cell types remain donor- and coverage-limited in current eQTL catalogs.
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
