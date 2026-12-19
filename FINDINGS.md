# Reanalysis of the RNA-seq in Kuchling et al., *Nature Communications* 2024

**Paper:** "Embryos assist morphogenesis of others through calcium and ATP signaling
mechanisms in collective teratogen resistance", Nat Commun 15, 525 (2024).
doi:[10.1038/s41467-023-44522-2](https://doi.org/10.1038/s41467-023-44522-2)
(PMID 38233424, PMC10794468)

**Data:** GSE245780 (stage 25) and GSE245781 (stage 35), SuperSeries GSE245782.
RSEM gene counts as deposited by the authors.

**Scope.** This covers only the RNA-seq part of the paper. The central phenotypic
claim — that embryos in larger groups resist thioridazine-induced death and
craniofacial defects better — rests on imaging and survival experiments that are
not in this dataset and is not assessed here. Nothing below bears on whether the
CEMA effect is real.

The design is a clean 2x2 at each stage: control or thioridazine, crossed with a
cohort of 100 ("small") or 300 ("large") embryos, three replicate pools each.

## 1. The pipeline reproduces

Following the Methods exactly (filter at 1.8 CPM in at least 3 samples, TMM, voom,
limma), with limma 3.x and edgeR 4.x:

| | paper | here |
|---|---|---|
| genes after filtering | 21,720 | 21,731 (stage 25), 25,536 (stage 35) |
| stage 25, control 300 vs 100 | none pass FDR | **0** |
| stage 25, thioridazine 300 vs 100 | none pass FDR | **0** |
| stage 35, control 300 vs 100 | 32 genes | **32 genes** |
| stage 35, thioridazine 300 vs 100 | 19 genes | **16 genes** |

The filtering count of 21,720 matches the stage-25 data. The same filter leaves
25,536 genes at stage 35, so the single figure quoted in the Methods appears to
describe one of the two series rather than both.

The control figure of 32 reproduces exactly. The thioridazine figure comes out at
16 rather than 19; three genes sit just the other side of the cutoff, which is
what small version differences in limma/edgeR normally produce.

## 2. The "distinct signatures" conclusion does not follow from the lists

The paper reports 32 genes in controls and 19 "unique" genes under thioridazine,
with no overlap, and concludes that "the presence of large numbers of conspecifics
modifies the transcriptional response to teratogen exposure" and that "distinct
transcriptional signatures exist for both conditions".

That compares two separately thresholded lists, which is not the same as showing
the two effects differ. Three results bear on it:

**The non-overlap is the expected outcome, not a finding.** For lists of 32 and 16
genes drawn from 25,536 tested, the expected overlap if the two were entirely
independent is 0.02 genes, and the chance of sharing even one gene is 2%. Observing
zero shared genes is what independence predicts; it carries essentially no
information about whether the underlying responses differ.

**The interaction test is almost entirely null.** The comparison the claim requires
is whether the 300-vs-100 effect differs between treatments. Testing it directly:

| | FDR < 0.05 | FDR < 0.1 |
|---|---|---|
| stage 25 | 0 of 21,731 | 0 |
| stage 35 | 5 of 25,536 | 11 |

Of the 32 control genes, 1 has a significant interaction. Of the 16 thioridazine
genes, 4 do. For the large majority of genes in both lists there is no evidence
that the group-size effect depends on treatment at all.

**Correlations among selected genes are not interpretable here.** Among the 32
control genes, the control and thioridazine fold changes correlate at r = -0.80,
which looks like a strong reversal. Permuting the group-size labels within each
treatment 200 times and repeating the entire selection gives |r| up to 0.78 in the
middle 95% of permutations from selection alone. The observed value sits just
outside that (p = 0.020), so it cannot carry the claim.

The same permutation gives a useful check on the headline list itself: 5 of 200
permutations produced 32 or more "significant" genes (p = 0.025). The control
group-size signal is real but marginal.

## 3. "No impact by stage 25" is confounded with power

The paper concludes that "by stage 25, the mechanisms implementing CEMA have not
had a significant impact on gene expression profiles", and contrasts this with the
changes seen at stage 35. The two stages are not equally powered:

| | genes tested | median library | BCV | smallest detected effect |
|---|---|---|---|---|
| stage 25 | 21,731 | 6.0M | **0.312** | none; best p = 7.4e-4 at log2FC 1.04 |
| stage 35 | 25,536 | 6.5M | **0.114** | log2FC 0.50 |

Biological variability is nearly three times higher at stage 25 at similar
sequencing depth. At stage 35 an effect of log2FC 0.50 was detectable; at stage 25
an effect twice that size did not reach significance. A null result at stage 25 is
therefore expected whether or not the effect is present, and does not establish
that the transcriptional response begins later.

## 4. The stage-35 genes move the other way at stage 25

Testing the gene sets rather than individual genes is much better powered, and
gives a result the paper's timing account does not predict. Of the 24 stage-35
control genes that were also tested at stage 25, only **2 move in the same
direction** at stage 25 (binomial p = 3.6e-5); the set is significantly shifted
against its stage-35 direction.

This is systematic, and strongest among the most significant genes:

| stage-35 genes by rank | same direction at stage 25 | r |
|---|---|---|
| top 24 | 2 of 18 (11%) | -0.61 |
| top 50 | 3 of 36 (8%) | -0.76 |
| top 100 | 12 of 78 (15%) | -0.71 |
| top 200 | 44 of 163 (27%) | -0.43 |
| top 1000 | 274 of 839 (33%) | -0.37 |
| top 2000 | 596 of 1679 (35%) | -0.27 |

Unlike the within-stage correlation in section 2, this is not a selection artifact:
genes were selected on the stage-35 experiment and measured in the stage-25
experiment, which is a separate set of samples, so selection alone predicts 50% and
r near 0.

What it means cannot be settled from these data. The two stages were run as
separate series, so stage is perfectly confounded with batch, and a compositional
or technical difference between the two runs would produce the same pattern. But
it is not consistent with the simple reading that a group-size program is absent at
stage 25 and switched on by stage 35: the same genes are responding at stage 25, in
the opposite direction.

## 5. What the 32 control genes look like

In rank order, the 32 genes are dominated by two coherent groups: ribosomal
proteins (rpl37.S, rpl38.L, rpl38.S, rps8.S, rps28p9.L) and liver/plasma proteins
(fga.S, fgb.S, kng1.S, hrg.L, ambp.L, apoc1.L, apoc2.L), plus hba3.L, selenop1.L,
atp5mg.L, dbi.S, edf1.L, fam118b.S, dan4l.L and 11 uncharacterised LOC genes.
30 of the 32 are up in the 300-embryo group.

This is consistent with the GO result the paper reports (translation, ribosome,
signaling receptor binding up). It is also what a small difference in developmental
progression or yolk/liver maturation between cohorts would look like, since these
are among the most stage-dependent transcripts in the frog embryo, and the shift is
almost entirely in one direction. The data cannot separate that from a
cohort-specific program, but the paper does not address the alternative.

## 6. Summary

| Claim | Status |
|---|---|
| Pipeline and gene counts | Reproduces |
| 32 genes, control 300 vs 100, stage 35 | Reproduces exactly |
| 19 genes, thioridazine 300 vs 100, stage 35 | 16 here; threshold-boundary difference |
| No significant genes at stage 25 | Reproduces, but confounded with ~3x higher variability |
| "Distinct transcriptional signatures" in the two conditions | **Not supported**: non-overlap is the chance expectation, and the interaction test is null for all but 5 genes |
| Group size affects gene expression without a stressor | Supported but marginal (permutation p = 0.025) |
| Transcriptional response absent at stage 25, present at stage 35 | **Not established**: power differs, and the stage-35 genes move oppositely at stage 25 |

## Not checked

- The GO/pathway over-representation results (clusterProfiler was not installed
  here). The paper draws no specific numerical claim from them that section 5 does
  not already address.
- Everything outside the RNA-seq: survival, craniofacial scoring, the calcium and
  ATP imaging, drug quantification, and the simulations. The CEMA effect itself
  stands or falls on those, not on this dataset.
