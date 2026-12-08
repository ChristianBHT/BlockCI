# Runs one batch of the rerun of the main study: one R process per slot, all at the same
# time (6 by default; one thread per forest), and waits until they have all ended.
#
#   powershell -File inst/benchmarks/run_batch.ps1 -Batch 1
#   powershell -File inst/benchmarks/run_batch.ps1 -Batch 3 -Slots 4      # fewer processes
#
# Run from the project folder, after installing the current package (devtools::install()).
# Resumable: start the same batch again and the cells that are done are skipped. The
# batches are listed with:  Rscript inst/benchmarks/rerun_main_study.R plan
# Keep the computer from sleeping while a batch runs. Output of every process goes to
# simulation_results/rerun_main/logs/batch<k>_slot<j>.out (.err).
param(
  [Parameter(Mandatory = $true)][int]$Batch,
  [int]$Slots = 6,
  [string]$Set = "all",                 # batch plan: "all" or "rf_resid" (see batch_plan())
  [string]$Rscript = "C:\Program Files\R\R-4.5.1\bin\Rscript.exe"
)
$tag = if ($Set -eq "all") { "batch$Batch" } else { "${Set}_batch$Batch" }
if (-not (Test-Path "inst/benchmarks/rerun_main_study.R")) { throw "run this from the project folder (BlockCI)" }
$logs = "simulation_results/rerun_main/logs"
New-Item -ItemType Directory -Force $logs | Out-Null
$procs = foreach ($k in 1..$Slots) {
  Start-Process -FilePath $Rscript `
    -ArgumentList "inst/benchmarks/rerun_main_study.R", "batch=$Batch", "slot=$k", "slots=$Slots", "set=$Set" `
    -RedirectStandardOutput "$logs/${tag}_slot$k.out" -RedirectStandardError "$logs/${tag}_slot$k.err" `
    -WindowStyle Hidden -PassThru
}
Write-Host ("batch {0} (plan {1}): {2} processes started {3:HH:mm}" -f $Batch, $Set, $Slots, (Get-Date))
$procs | Wait-Process
Write-Host ("batch {0} ended {1:HH:mm}. Check the logs in {2} and run the batch again if cells failed." -f $Batch, (Get-Date), $logs)
