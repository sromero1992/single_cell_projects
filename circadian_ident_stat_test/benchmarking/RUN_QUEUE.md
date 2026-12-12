# Benchmark run queue (aorta + fly: TimeSCape, meta2d, timing, scRITMO)

Absolute paths for device **senkku**. All R/Python steps run **from the
benchmarking folder** (the scripts use `getwd()` as their project root).

```
BENCH = C:\Users\selim\Escritorio\claude_coworks\timeScape_methods_paper\codes\benchmarking
SCRITMO = C:\Users\selim\Escritorio\claude_coworks\timeScape_methods_paper\codes\scRITMO
```

## 0. One-time: create the scRITMO conda env
```
cd /d C:\Users\selim\Escritorio\claude_coworks\timeScape_methods_paper\codes\scRITMO
conda env create -f scritmo-env.yml
conda activate scritmo-env
```

## 1. R steps  (base R with the benchmark deps already installed)
Either double-click / run `run_aorta_queue.bat`, or run these in order:
```
cd /d C:\Users\selim\Escritorio\claude_coworks\timeScape_methods_paper\codes\benchmarking
Rscript 02b_prepare_aorta.R                        REM aorta h5ad export -> aorta_tempo.rds
Rscript 04_run_timescape.R aorta_tempo             REM TimeSCape on aorta (also makes confident_calls scRITMO reads)
Rscript 05_pseudobulk_baselines.R aorta_tempo      REM meta2d/JTK/LS on aorta pseudobulk
Rscript 05b_pseudobulk_timing.R aorta_tempo drosophila_braun   REM runtime: TimeSCape vs pseudobulk+MetaCycle
Rscript export_sce_to_mtx.R drosophila_braun       REM fly SCE -> scexport for scRITMO
```

## 2. Python step  (inside the scRITMO env, still from the benchmarking folder)
```
conda activate scritmo-env
cd /d C:\Users\selim\Escritorio\claude_coworks\timeScape_methods_paper\codes\benchmarking
python 11_scritmo_comparison.py aorta_tempo drosophila_braun
```

## Outputs
- `results/aorta_tempo/timescape/`  TimeSCape calls
- `results/<id>/pseudobulk/`         meta2d baselines
- `results/<id>/timing/` + `results/timing_summary.csv` + `figures/*_runtime_comparison.png`
- `results/<id>/scritmo/`            scRITMO calls + `scritmo_vs_timescape_summary.csv`
