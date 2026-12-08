# Goodness-of-fit for distributions on metric spaces

Reproduction material for [*Goodness-of-fit for distributions on metric spaces*](https://arxiv.org/abs/2609.38158). The statistical implementation is maintained in [gofmetric](https://github.com/dieseor/gofmetric).

## Environment

Run the commands below from the repository root. The archived environment uses R 4.4.2. Restore the package versions in `renv.lock`, including rotasym 1.2.0 and gofmetric 1.0.0, with `Rscript -e 'renv::restore()'`. The shell launchers use Bash or POSIX sh, Python 3 handles the table checks, and STIX Two Math provides the labels used in the vMF figures. The production commands and the BHEP launcher were tested on macOS and use Unix-style parallelism. A local R source build also needs an R-compatible C++ toolchain.

The lockfile pins gofmetric to `d869b3817bf2aff3bfd8b28e7fc6e8d781f1c593`. Restoring it requires read access to the gofmetric repository while it is private. Record the replica commit, the gofmetric commit and `sessionInfo()` with each rerun. New production runs record the package commit when installation metadata provides it and fingerprints of the installed R and native code.

## Recover the published results

The CSV summaries for the simulations, timing comparison and four applications are in [paper/artifacts/tables](paper/artifacts/tables). The [artifact manifest](paper/artifacts/manifest.tsv) gives their sources and SHA-256 hashes. The [uniform–beta comets table](paper/artifacts/tables/comets_ub.csv) contains the validated December results. The timing batches contain 1,000 successful rows for each of the 16 designs and each method. To rebuild both summaries in a separate directory:

```sh
mkdir -p paper/rendered
python3 paper/summarize_table3.py fast paper/artifacts/table3/fast_batches paper/rendered/fast.csv
python3 paper/summarize_table3.py slow paper/artifacts/table3/slow_batches paper/rendered/slow.csv
python3 paper/check_tables.py /path/to/AoS/gof_metric_spaces_aos.tex
```

The last command checks the archived values against the manuscript TeX including the supplement. It does not write tables into the manuscript. To render the figures from archived inputs:

```sh
sh paper/rebuild_figures.sh paper/rendered
```

Figure 1 restores the two published PNG panels. The plotting data are in `paper/artifacts/s1/figure1_plot_input.rds`. The other figures use the six saved vMF RDS files, the solar CSVs, the two selected Risø samples and five compositional CSVs in `paper/artifacts`. The vMF bandwidth metadata are saved separately for each null.

## Regenerate results from the data and designs

| Procedure | Command and output |
| --- | --- |
| Section 6, scenarios S1–S8 | `CORES=8 bash paper/run_simulations.sh`. Pass scenario numbers such as `5 6` to select campaigns. Outputs and checkpoints are under `simulation_results/`. These are long campaigns. |
| Table 3, FAST and re-estimated | Use the two local commands below. Both read the same [seed manifest](paper/artifacts/table3/fast_seed_manifest.csv). Output CSVs are grouped into FAST and re-estimated batches and can be passed to the summary reader above. |
| Applications | `bash paper/run_real_data.sh`. The six steps write results and logs under a timestamped `real_data/reruns/` directory. The [distributed cycle-23 CSV](real_data/sunspots/output/sunspots_cycle23_s2_all.csv) comes from `rotasym`. The Risø steps use the selected samples in `paper/artifacts/wind`; repeating selection requires the original DTU Risø file `risoe_m_all.nc` in `real_data/wind/`. The comet source is the `comets` dataset in `sphunif`. Composition preparation uses the dataset registry and installed `compositions` data. The BHEP step also requires `mnt`. |
| Gaussian processes for the figures | `Rscript scripts/regenerate_paper_vmf_convergence_grid.R` regenerates the supplement's vMF process results. `scripts/gaussian_process_s1_visualization.R` contains the data-generating and plotting functions for Figure 1. Use the saved-input render above for the published panels. |

For a local Table 3 batch, pass the scenario, dimension, first replication and last replication. The example runs the first paired replication with one worker. The re-estimated batch can take substantially longer.

```sh
export SLURM_CPUS_PER_TASK=1
export PAPER_FAST_MATCHED_OUTPUT_DIR="simulation_results/paper_fast_matched_c3_$(date +%Y%m%d_%H%M%S)"
mkdir -p "$PAPER_FAST_MATCHED_OUTPUT_DIR"
Rscript scripts/run_paper_fast_matched_batch.R S1 2 1 1
Rscript scripts/run_paper_slow_reestimated_batch.R S1 2 1 1
```

The FAST CSV goes into `$PAPER_FAST_MATCHED_OUTPUT_DIR/fast_batches`. The re-estimated CSV goes into `simulation_results/paper_fast_vs_reestimated_n100_beta0/slow_batches`. To resume a batch, use the same output directory, arguments and package build. Timing measurements depend on the machine. The archived C3 submission script is a record of the original environment.

The archive contains the reported rates and settings for S1–S4, with raw batches unavailable for 27 campaigns identified in the provenance audit. Raw S5–S8 batches were verified in that audit. Where a historical package build cannot be identified, the archived results and their recorded configuration remain the reference. The archived Figure 1 PNGs retain editorial settings that cannot be reconstructed fully from the reduced RDS.

## Checks

From the repository root:

```sh
python3 -B paper/test_reproduction.py
Rscript -e 'source("paper/test_reproduction.R")'
# After rendering figures into paper/rendered:
python3 -B paper/test_reproduction.py --figures paper/rendered
```

These check archived hashes, paired seeds, the Table 3 reader, paper sample definitions, the S1 experiment design, Figure 1 covariance and checkpoint validation. For the manuscript and figure checks, use the commands in [Recover the published results](#recover-the-published-results). [Historical tests](scripts/legacy_testthat/README.md) remain archived. Statistical and numerical tests for package functionality run in gofmetric.
