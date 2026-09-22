# Introduction — Paper 3: Cell-Type eQTL Colocalization for Locus-to-Gene Prioritization

**Series note:** This is **Paper 3 of 4** in the GWAS × brain cell-type series. **It builds on Paper 1** (`gwas-brain-celltype-heritability`), which supplies the prioritized cell types and loci; Paper 2's concordance results inform cross-species interpretation of prioritized genes.

![Concept figure: GWAS risk loci and cell-type brain eQTLs feed Bayesian colocalization and TWAS, producing a locus-by-gene-by-cell-type prioritization table, a druggable-target shortlist, and a concordance check against Paper 1's heritability-enriched cell types.](figures/concept_figure.png)

*Concept figure: the Paper 3 pipeline — per-locus colocalization and TWAS against cell-type eQTLs converge on a locus × gene × cell-type prioritization table. (Mermaid-renderable version: [figures/concept_figure.md](figures/concept_figure.md).)*

## Background

Genome-wide association studies have localized hundreds of risk loci for Alzheimer's disease (AD), Parkinson's disease (PD), and the major psychiatric disorders [1–4]. But a GWAS locus is not a gene. Because of linkage disequilibrium (LD) and because most associated variants are noncoding, a typical locus spans several genes, and neither proximity nor LD alone identifies the causal one. The two questions that must be answered for every locus are: *which gene?* and *in which cell type does it act?*

The dominant mechanistic hypothesis for noncoding risk is regulatory: causal variants alter the expression of a nearby gene in a specific cell type. This predicts that the GWAS association signal at a locus should colocalize with an expression quantitative trait locus (eQTL) for the effector gene — in the relevant cell type. Bayesian colocalization provides a formal test, estimating the posterior probability that GWAS and eQTL signals share a single causal variant rather than two distinct variants in LD [5]. Transcriptome-wide association studies (TWAS) extend the idea by predicting genetically regulated expression into the GWAS and testing association directly [6].

Until recently, brain eQTL resources were bulk-tissue. Bulk cortical eQTLs average over dozens of cell types, so a colocalization driven by a rare cell type (e.g., microglia, a few percent of cortical cells) is diluted or invisible, and a positive bulk colocalization cannot say *which* cell type mediates the effect. This matters most for exactly the diseases at stake: for AD, Paper 1 confirms and sharpens the known concentration of heritability in microglial and astrocyte programs [7,8], while for schizophrenia and depression the signal is neuronal but split across excitatory and inhibitory subtypes [9,10]. Cell-type-resolved eQTL maps change this picture. Single-nucleus eQTL studies across human brain donors now report expression-genetic effects resolved to major cell types — and increasingly to subtypes and glial states — at a scale where per-locus, per-cell-type colocalization against GWAS becomes feasible for the first time.

Paper 1 of this series answers the *where* question at the level of heritability: which cell types carry excess trait heritability, using S-LDSC, MAGMA, and sc-linker on the Allen Brain Cell Atlas whole-human-brain taxonomy (~3M nuclei, >3,000 types) [11,12–14]. But heritability enrichment is genome-wide and cell-type-level; it does not nominate individual genes at individual loci. This paper answers the *which gene* question. The two designs are complementary and mutually validating: a gene prioritized by cell-type colocalization is far more credible when it sits in a cell type independently implicated by heritability enrichment, and heritability enrichments gain mechanistic specificity when they resolve into concrete locus-to-gene assignments. Cell-type eQTL colocalization is the bridge between the two.

## Prior work and gap

Giambartolomei et al. established Bayesian colocalization for summary data [5]; Gusev et al. established the TWAS framework [6]. Large brain eQTL efforts (PsychENCODE, GTEx brain tissues) have enabled bulk colocalization, and consortium papers have noted cell-type composition as a confounder. In neurodegeneration, locus-specific follow-ups have implicated microglial genes such as *TREM2* and *BIN1* for AD [1], but systematic, cell-type-resolved colocalization across all AD/PD loci has not been performed. Single-cell eQTL resources with >1M associations across ~28 brain cell types now exist and are openly available in processed form, yet the flagship GWAS papers [1,2] predated them and did not exhaust this integration.

The gap: no study has run genome-wide colocalization and TWAS against cell-type brain eQTLs for AD and PD, conditioned on the heritability-prioritized cell types from Paper 1, to produce a locus × gene × cell-type prioritization table with cross-method consistency checks.

## Research questions

1. For each genome-wide significant AD and PD locus, which genes colocalize with cell-type eQTLs, and in which specific cell types?
2. Do colocalizing genes and their implicated cell types recapitulate (and sharpen) the heritability enrichments of Paper 1?
3. How many loci change their candidate-gene assignment when bulk eQTLs are replaced by cell-type eQTLs?
4. Which prioritized genes are druggable (overlap with pharmacological target databases), and which are supported cross-species (Paper 2)?

## Data

| Resource | Content | Scale | Access |
|---|---|---|---|
| Cell-type brain sc-eQTL catalog | eQTL summary statistics by cell type | >1.4M associations, ~28 cell types, ~388 donors | Open (processed) |
| Paper 1 outputs | Harmonized AD/PD GWAS, prioritized cell types | This series | Internal |
| AD GWAS (Bellenguez et al. 2022) [1] | Summary statistics | ~111k cases | Open (GWAS Catalog) |
| PD GWAS (Nalls et al. 2019) [2] | Summary statistics | ~33k cases + proxies | Open |
| Bulk brain eQTLs (GTEx/PsychENCODE) | Comparator | Hundreds of donors | Open |
| Drug-target databases (DrugBank/ChEMBL) | Druggability annotation | Reference | Open |

## Methods

For every AD/PD genome-wide significant locus (clumped from harmonized summary statistics), we run coloc-style Bayesian colocalization [5] against eQTL signals for all genes in the credible region, separately for each available cell type, reporting posterior probabilities PP4 (shared causal variant). Loci lacking cell-type colocalization are re-tested against bulk eQTLs to measure resolution gains. TWAS [6] with cell-type expression references provides an independent association test; genes significant by both colocalization and TWAS are high-confidence. Results are intersected with Paper 1's heritability-enriched cell types (concordance test) and annotated for druggability. Multiple testing uses FDR within trait × cell type with a stringent genome-wide threshold for primary claims. Sensitivity analyses vary colocalization priors and LD reference.

## Expected contributions

1. A locus × gene × cell-type prioritization table for AD and PD GWAS, with posterior evidence per assignment.
2. Quantification of how often cell-type eQTLs resolve loci that bulk eQTLs cannot.
3. A validated, reusable coloc/TWAS pipeline applied unchanged to psychiatric GWAS in Paper 4.
4. A druggable-target shortlist grounded in cell type-specific genetic evidence.

## Scope and boundary

Colocalization is statistical evidence of shared signal, not proof of causality; PP4 can fail under allelic heterogeneity, and eQTL catalogs remain donor- and coverage-limited for rare cell types. Functional validation (CRISPR, reporter assays) is out of scope. European-ancestry GWAS and eQTL references bound portability.

## References

1. Bellenguez C, Küçükali F, Jansen IE, et al. New insights into the genetic etiology of Alzheimer's disease and related dementias. *Nature Genetics* 54:412–436 (2022). doi:10.1038/s41588-022-01024-9
2. Nalls MA, Blauwendraat C, Vallerga CL, et al. Identification of novel risk loci, causal insights, and heritable risk for Parkinson's disease: a meta-analysis of genome-wide association studies. *The Lancet Neurology* 18:1091–1102 (2019). doi:10.1016/S1474-4422(19)30320-5
3. Trubetskoy V, Pardiñas AF, Qi T, et al. Mapping genomic loci implicates genes and synaptic biology in schizophrenia. *Nature* 604:502–508 (2022). doi:10.1038/s41586-022-04434-5
4. Howard DM, Adams MJ, Clarke TK, et al. Genome-wide meta-analysis of depression identifies 102 independent variants and highlights the importance of the prefrontal brain regions. *Nature Neuroscience* 22:343–352 (2019). doi:10.1038/s41593-018-0326-7
5. Giambartolomei C, Vukcevic D, Schadt EE, et al. Bayesian test for colocalisation between pairs of genetic association studies using summary statistics. *PLoS Genetics* 10:e1004383 (2014). doi:10.1371/journal.pgen.1004383
6. Gusev A, Ko A, Shi H, et al. Integrative approaches for large-scale transcriptome-wide association studies. *Nature Genetics* 48:245–252 (2016). doi:10.1038/ng.3506
7. Bryois J, Skene NG, Hansen TF, et al. Genetic identification of cell types underlying brain complex traits yields insights into the etiology of Parkinson's disease. *Nature Genetics* 52:482–493 (2020). doi:10.1038/s41588-020-0610-9
8. Skene NG, Bryois J, Bakken TE, et al. Genetic identification of brain cell types underlying schizophrenia. *Nature Genetics* 50:825–833 (2018). doi:10.1038/s41588-018-0129-5
9. Jagadeesh KA, Dey KK, Montoro DT, et al. Identifying disease-critical cell types and cellular processes by integrating single-cell RNA-sequencing and human genetics. *Nature Genetics* 54:1479–1492 (2022). doi:10.1038/s41588-022-01187-9
10. Finucane HK, Reshef YA, Anttila V, et al. Heritability enrichment of specifically expressed genes identifies disease-relevant tissues and cell types. *Nature Genetics* 50:621–629 (2018). doi:10.1038/s41588-018-0081-4
11. Siletti K, Hodge R, Mossi Albiach A, et al. Transcriptomic diversity of cell types across the adult human brain. *Science* 382:eadd7046 (2023). doi:10.1126/science.add7046
12. Finucane HK, Bulik-Sullivan B, Gusev A, et al. Partitioning heritability by functional annotation using genome-wide association summary statistics. *Nature Genetics* 47:1228–1235 (2015). doi:10.1038/ng.3404
13. de Leeuw CA, Mooij JM, Heskes T, Posthuma D. MAGMA: generalized gene-set analysis of GWAS data. *PLoS Computational Biology* 11:e1004219 (2015). doi:10.1371/journal.pcbi.1004219
14. Roadmap Epigenomics Consortium. Integrative analysis of 111 reference human epigenomes. *Nature* 518:317–330 (2015). doi:10.1038/nature14248
