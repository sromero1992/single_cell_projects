# TimeSCape benchmarking

Downloads the public single-cell circadian datasets, runs TimeSCape on them,
and produces the external-validation evidence a method paper needs:
concordance with **real bulk**, an **empirical FDR** for the dual-criterion
call, and a **head-to-head vs the closest prior art** (Xu/Braun 2024).

This folder is self-contained. It sources the TimeSCape R package directly from
`../circadian_ident_stat_test/TimeSCape_R/R/` — no install of TimeSCape needed.

## Run order

```bash
Rscript 00_install_dependencies.R      # once
Rscript 01_download_datasets.R min     # or: (no arg) = all, or specific ids
Rscript 02_prepare_singlecell.R        # build standardized SCE objects
Rscript 03_prepare_bulk.R              # build matched bulk objects
Rscript 04_run_timescape.R             # TimeSCape on each sc dataset
Rscript 05_pseudobulk_baselines.R      # MetaCycle (JTK/LS/ARS) on pseudobulk
Rscript 05b_pseudobulk_timing.R        # runtime: TimeSCape vs pseudobulk(mean/PB20/PB50)+MetaCycle
Rscript 06_bulk_concordance.R          # sc calls vs real bulk  <-- key result
Rscript 07_permutation_fdr.R min       # empirical FDR (heavy; start small)
Rscript 08_braun_comparison.R          # vs harmonic-regression + subsampling
Rscript 09_summarize_and_figures.R     # master table + figures
```

`config.R` is the single control panel: paths, the dataset registry, and
analysis options (`OPT`). Edit it, not the individual scripts.

## Datasets

Accessions marked **verified** were confirmed from each paper's data-
availability section (Sep 2026); **check** ones are from the reference
compilation — confirm before a final run.

### Single-cell / single-nucleus time courses (known ZT)

| id | accession | organism / tissue | role | status |
|---|---|---|---|---|
| `drosophila_braun` | GSE157504 | Drosophila brain / clock neurons | exact set used by Xu/Braun 2024 — direct prior-art comparison | check |
| `scn_wen` | GSE117295 | mouse SCN | central-clock reference; pairs with SCN bulk | check |
| `aorta_tempo` | **GSE206583** | mouse aorta (SMC, fibro, macro, endo) | dataset Tempo was benchmarked on | verified |
| `dermis_duan` | GSE223109 | mouse skin / dermis | cell-type heterogeneity; matches skin bulk | check |
| `liver_droin` | **GSE145197** | mouse liver hepatocytes | first scRNA circadian; space × time | verified |
| `liver_multiome_tamu` | **GSE288579** | mouse liver snRNA + ATAC (~33k) | variability/bursting dataset | verified |
| `liver_veltri` | GSE292219 | mouse liver scRNA | additional liver option | check |

### Matched bulk / microarray

| id | accession | tissue | role | status |
|---|---|---|---|---|
| `scn_bulk` | GSE157077 | SCN | matched bulk for SCN concordance | check |
| `skin_microarray` | GSE38622 | skin | cross-platform skin reference | check |
| `skin_bulk` | GSE83855 | skin | matched bulk for dermis pseudobulk | check |
| `atlas_zhang` | GSE54650 | 12 organs, 2-h | standard bulk clock reference | check |

**Practical minimum** (`Rscript 01_download_datasets.R min`): `drosophila_braun`,
`scn_wen`, `liver_multiome_tamu`, `scn_bulk` — three organisms/tissues,
ground-truth ZT, the prior-art comparison, a variability dataset, and one bulk
pair for the FDR/concordance story.

## What is turnkey vs. what needs a per-dataset touch

**Turnkey** (format-independent, run as-is once objects exist): `04`–`09` —
TimeSCape, pseudobulk baselines, bulk concordance, empirical FDR, Braun
comparison, figures. These are the scientifically load-bearing parts.

**Needs your eyes after download** (`01`–`03`): GEO supplementary files come in
different shapes, and cell-type annotations are usually **not** shipped with the
counts. The generic loaders in `helpers/geo_utils.R` handle 10x-mtx, `.h5`, and
dense-matrix layouts and parse ZT from sample labels, so every dataset yields a
runnable **whole-tissue** object out of the box. To get the *subtype-resolved*
rhythms that are the whole point, fill in the clearly marked `CELL TYPE` block
in `02_prepare_singlecell.R` for each dataset — either map author annotations
(if the series ships a metadata csv) or run a standard Seurat cluster + label
pass. Each dataset's expected ZT hours and loader are pre-filled in `config.R`.

## The three claims this suite is built to support

1. **Concordance** — TimeSCape single-cell calls agree with real bulk rhythm
   calls at least as well as pseudobulk (`06`).
2. **Honest FDR** — the dual F-test + correlation criterion has a low, *reported*
   empirical FDR under a ZT-shuffle null (`07`). Note in the write-up: the two
   tests are a conservative conjunction of goodness-of-fit measures on the same
   data, not two independent lines of evidence — do not multiply their p-values.
3. **Resolution + parity vs prior art** — TimeSCape recovers subtype rhythms
   that pseudobulk flattens, at clock-gene recovery and phase accuracy on par
   with Xu/Braun 2024, in three languages with a GUI (`08`, `09`).

## Notes

- `helpers/harmonic_subsample.R` is a pragmatic re-implementation of the
  Braun approach for benchmarking, not the authors' exact code. If their
  implementation is available, drop it in behind the same `harmonic_*` API.
- GEO occasionally drops connections; `01` is resumable (re-run skips
  already-downloaded datasets; `overwrite = TRUE` forces).
- Everything writes under `data/`, `results/`, `figures/`, `logs/` inside this
  folder; nothing touches the rest of the project.
