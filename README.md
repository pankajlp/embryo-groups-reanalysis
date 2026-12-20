# Reanalysis of the collective-teratogen-resistance RNA-seq (GSE245782)

An independent reanalysis of the RNA-seq in:

> Tung A., Sperry M.M., Clawson W., Pavuluri A., Bulatao S., Yue M., Martinez Flores R.,
> Pai V.P., McMillen P., Kuchling F., Levin M. "Embryos assist morphogenesis of others through calcium and ATP
> signaling mechanisms in collective teratogen resistance." *Nature Communications*
> 15, 525 (2024). doi:[10.1038/s41467-023-44522-2](https://doi.org/10.1038/s41467-023-44522-2)

Data: [GSE245780](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE245780)
(stage 25) and [GSE245781](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE245781)
(stage 35), using the RSEM counts the authors deposited.

**Results are in [FINDINGS.md](FINDINGS.md).**

This looks only at the RNA-seq. The paper's main claim — that embryos in larger
groups are better protected against a teratogen — rests on survival and
craniofacial experiments that are not in this dataset, and nothing here speaks to
whether that effect is real.

## What it found, briefly

- The published pipeline reproduces. The stage-35 control result (32 genes for
  300 vs 100 embryos) reproduces exactly; the thioridazine result comes out at 16
  genes rather than 19, a threshold-boundary difference.
- The conclusion that the two conditions have "distinct transcriptional
  signatures" does not follow from the two non-overlapping gene lists. For lists
  of this size, zero overlap is what independence predicts (expected overlap 0.02
  genes), and the interaction test — the comparison the claim needs — is
  significant for only 5 of 25,536 genes.
- The absence of significant genes at stage 25 is confounded with power:
  biological variability is about three times higher there at similar depth.
- The stage-35 group-size genes move in the *opposite* direction at stage 25
  (2 of 24 in the same direction), which the paper's timing account does not
  predict. Stage and batch are confounded in the deposited data, so the cause
  cannot be settled from these files.

## Reproducing

Needs R with `limma` and `edgeR`.

```bash
Rscript install_packages.R     # installs into ./Rlib, if you need them
./run_all.sh                   # downloads the data if absent, runs everything (~1 min)
```

Set `R_LIBS_USER=$PWD/Rlib` if you installed into the local library.

| script | what it does |
|---|---|
| `reproduce.R` | the paper's pipeline and its four contrasts, both stages |
| `distinct_signatures.R` | whether the two gene lists reflect genuinely different effects |
| `power_and_selection.R` | permutation test of the selection artifact; power at each stage |
| `cross_stage.R` | the stage-35 gene sets measured at stage 25 |
| `dev_axis.R` | whether the group-size signature is a developmental-progression artifact |

Outputs, including full per-gene tables, land in `out/`. `SHA256SUMS` records the
downloaded data files.

## Who did this

An independent reanalysis done in my own time. I am a data scientist by trade and
rerun published analyses from public data as a hobby. Corrections are welcome —
open an issue if something here is wrong.
