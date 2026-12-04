#!/usr/bin/env bash
# Real-data GOF tables of the paper (sunspots, comets, wind, compositions),
# with the settings and seeds of the runs used in the paper. Those runs were
# made in several steps: the preparatory runs (2026-08-31), the sunspot run
# with Nderiv = 10000 (2026-09-08), steps 7-8 (2026-09-08 and 2026-09-16) and
# step 9 (2026-08-03, with 10 cores; the result does not depend on the cores).
# The wind step uses the samples in paper/artifacts/wind/, selected from
# risoe_m_all.nc of the DTU Risø archive.
set -euo pipefail

cd "$(dirname "$0")/.."

# Avoid hidden BLAS/OpenMP parallelism.
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1

RUN_TAG="paper_main_realdata_B1000_3cores_$(date +%Y%m%d_%H%M%S)"
OUT="real_data/reruns/${RUN_TAG}"
mkdir -p "$OUT"
Rscript scripts/gofmetric_revision.R "$OUT/gofmetric-package.rds"
mkdir -p "$OUT/logs"

run() {
  local label="$1"
  shift
  printf '\n===== %s =====\n' "$label"
  "$@" 2>&1 | tee "$OUT/logs/${label}.log"
}

# 1. Sunspots: cycle 23, joint time-space model.
run sunspots Rscript real_data/sunspots/run_sunspots_cycle23_joint_time_space_gof.R \
  --input_csv=real_data/sunspots/output/sunspots_cycle23_s2_all.csv \
  --statistics=ks,cvm \
  --start_date=1996-08-06 \
  --end_date=2008-11-28 \
  --B=1000 \
  --derivative_mc_size=10000 \
  --n_cores=3 \
  --observed_profile_n_cores=3 \
  --dequantization_seed=20260712 \
  --derivative_mc_seed=20260713 \
  --bootstrap_seed=20260714 \
  --time_quad_n=64 \
  --output_dir="$OUT/sunspots"

# 5. Risø wind: the two windows in the table.
export OUT_WIND="$OUT/wind"
run wind Rscript -e '
source("real_data/wind/run_risoe_mjj77_plot_and_ndj_screening_mu_hat.R")

out <- Sys.getenv("OUT_WIND")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

selected_df <- load_paper_wind_samples()
configs <- make_configs()

results <- run_case(
  selected_df, configs[[1L]],
  B = 1000L, n_cores = 3L, seed = 2026080320L
)
utils::write.csv(results, file.path(out, "wind_B1000_checkpoint.csv"), row.names = FALSE)

results <- rbind(
  results,
  run_case(
    selected_df, configs[[2L]],
    B = 1000L, n_cores = 3L, seed = 2026080404L
  )
)
utils::write.csv(results, file.path(out, "wind_B1000_checkpoint.csv"), row.names = FALSE)
utils::write.csv(
  make_summary(results),
  file.path(out, "wind_B1000_summary.csv"),
  row.names = FALSE
)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
'

# 6. Compositions: the eight datasets in the table. Their positions in the
# original list of 29 are kept so each dataset keeps its seed.
run compositions Rscript scripts/run_logistic_gaussian_paper_defaults_mc.R \
  --datasets=Activity31,ArcticLake,ClamEast,HouseholdExp,PogoJump,Sediments,WhiteCells_microscopic,Yatquat_panel \
  --B=1000 --derivative_mc_size=10000 --n_cores=3 --seed=20260803 \
  --output_dir="$OUT/compositions"

# 7. Comets: joint C2 and SC tests with Nderiv = 10000.
run comets_joint Rscript scripts/run_paper_comets_joint_score_mc.R \
  --B=1000 --n_cores=3 \
  --output_dir="$OUT/comets/joint"

# 8. Comets: published joint uniform-beta tests with direct re-estimation.
run comets_uniform_beta_joint Rscript scripts/run_comets_uniform_beta_joint_kernel.R \
  --B=1000 --n_cores=2 \
  --output_root="$OUT/comets/uniform_beta_joint"

# 9. Compositions: BHEP (Henze--Zirkler) column of the compositional table.
run compositions_bhep Rscript scripts/run_logistic_gaussian_hz_pvalues.R \
  --cores=3 --output_dir="$OUT/compositions_bhep"

printf '\nDone. Results in: %s\n' "$OUT"
