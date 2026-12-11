# Reproduction guide

Run commands from the repository root.

## Table 3

To recover both summaries from the 1,000 successful rows per design and method:

```sh
mkdir -p paper/rendered
python3 paper/summarize_table3.py fast paper/artifacts/table3/fast_batches paper/rendered/fast.csv
python3 paper/summarize_table3.py slow paper/artifacts/table3/slow_batches paper/rendered/slow.csv
```

To regenerate the first paired replication for S1 in dimension 2:

```sh
export SLURM_CPUS_PER_TASK=1
export PAPER_FAST_MATCHED_OUTPUT_DIR="simulation_results/paper_fast_matched_c3_$(date +%Y%m%d_%H%M%S)"
export PAPER_SLOW_REESTIMATED_OUTPUT_DIR="$PAPER_FAST_MATCHED_OUTPUT_DIR"
mkdir -p "$PAPER_FAST_MATCHED_OUTPUT_DIR"
Rscript scripts/run_paper_fast_matched_batch.R S1 2 1 1
Rscript scripts/run_paper_slow_reestimated_batch.R S1 2 1 1
```

Both methods read the same [seed manifest](artifacts/table3/fast_seed_manifest.csv). FAST writes to `$PAPER_FAST_MATCHED_OUTPUT_DIR/fast_batches` and re-estimation to `$PAPER_SLOW_REESTIMATED_OUTPUT_DIR/slow_batches`. If the latter variable is unset, re-estimation uses `simulation_results/paper_fast_vs_reestimated_n100_beta0/slow_batches`. Timings depend on the machine. The SLURM script records the original C3 setup.

## Inputs and limits

- Section 6 campaigns are long. The launcher creates a fresh directory under `simulation_results/` by default. To resume, set `OUTPUT_ROOT` to the directory printed by the launcher and keep the same settings and gofmetric build. The archive records settings and rates for the 27 S1–S4 campaigns without raw batches. The provenance audit verified raw S5–S8 batches. Where the historical build is unknown, refer to the archived results and configuration.
- The six application steps write under a timestamped `real_data/reruns/` directory. The cycle-23 data come from `rotasym` and the comets from `sphunif`. Composition data come from `compositions` and BHEP also requires `mnt`. Risø uses two saved samples. Repeating their selection requires DTU's original `real_data/wind/risoe_m_all.nc`.
- The published Figure 1 PNGs retain editorial settings absent from the reduced [plotting input](artifacts/s1/figure1_plot_input.rds). The vMF convergence figures use six saved RDS files, with bandwidth metadata per null. Run `Rscript scripts/regenerate_paper_vmf_convergence_grid.R` to regenerate the underlying convergence results.

To render the solar panels from a new fit, use the directory produced by the solar runner:

```sh
Rscript -e 'source("real_data/sunspots/plots.R"); run_sunspot_parametric_hdr_bands(commandArgs(TRUE)[1], commandArgs(TRUE)[2])' path/to/solar/results paper/rendered/sunspots
```

## Checks

```sh
python3 -B paper/test_reproduction.py
Rscript -e 'source("paper/test_reproduction.R")'
python3 -B paper/test_reproduction.py --figures paper/rendered
python3 paper/check_tables.py /path/to/AoS/gof_metric_spaces_aos.tex
```

The manuscript check compares archived values against the TeX source including the supplement.
