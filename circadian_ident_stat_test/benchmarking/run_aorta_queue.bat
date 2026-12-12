@echo off
REM === TimeSCape benchmark: aorta prep + runs + fly export (R steps) ===
cd /d C:\Users\selim\Escritorio\claude_coworks\timeScape_methods_paper\codes\benchmarking

echo ============ 1/5  02b_prepare_aorta.R  (build aorta_tempo.rds) ============
Rscript 02b_prepare_aorta.R || goto :err
echo ============ 2/5  04_run_timescape.R aorta_tempo ============
Rscript 04_run_timescape.R aorta_tempo || goto :err
echo ============ 3/5  05_pseudobulk_baselines.R aorta_tempo ============
Rscript 05_pseudobulk_baselines.R aorta_tempo || goto :err
echo ============ 4/5  05b_pseudobulk_timing.R aorta_tempo drosophila_braun ============
Rscript 05b_pseudobulk_timing.R aorta_tempo drosophila_braun || goto :err
echo ============ 5/5  export_sce_to_mtx.R drosophila_braun  (fly -> scexport) ============
Rscript export_sce_to_mtx.R drosophila_braun || goto :err

echo.
echo ============ R QUEUE COMPLETE ============
echo Next: activate the scRITMO env and run the Python step (see RUN_QUEUE.md).
goto :eof
:err
echo.
echo !! step failed with errorlevel %errorlevel% -- stopping. See messages above.
exit /b %errorlevel%
