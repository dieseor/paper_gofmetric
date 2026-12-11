#!/usr/bin/env bash
# Monte Carlo campaigns behind the rejection-rate table of the paper, with the
# settings and seeds of the runs used in the paper.
# Run all of them, or only some scenarios:
#
#   bash paper/run_simulations.sh          # scenarios 1-8
#   bash paper/run_simulations.sh 5 6      # only scenarios 5 and 6
#
# CORES sets cores per campaign (default 8). Set OUTPUT_ROOT to resume.
# Results do not depend on the core count,
# because every replication has its own seed. The runners save checkpoints
# and resume an interrupted campaign. These runs were made on a cluster and
# take a long time. Rscript is called without --vanilla so that the renv
# library (the package versions in renv.lock) is used.
set -euo pipefail

cd "$(dirname "$0")/.."
CORES="${CORES:-8}"
SCENARIOS="${*:-1 2 3 4 5 6 7 8}"
if [[ -z "${OUTPUT_ROOT:-}" ]]; then
  mkdir -p simulation_results
  OUTPUT_ROOT=$(mktemp -d simulation_results/paper-XXXXXXXX)
fi
printf 'Results directory: %s\n' "$OUTPUT_ROOT"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1

campaign() {
  local scenario="$1" output_dir="$2" script="$3"
  shift 3
  case " $SCENARIOS " in *" $scenario "*) ;; *) return 0 ;; esac
  output_dir="$OUTPUT_ROOT/${output_dir#simulation_results/}"
  printf '\n===== scenario %s: %s =====\n' "$scenario" "$output_dir"
  mkdir -p "$output_dir"
  Rscript scripts/gofmetric_revision.R "$output_dir/gofmetric-package.rds"
  Rscript "$script" "$@" --cores="$CORES" --output_dir="$output_dir"
}


sample_sizes=(50,100,200,400 800)
betas=(0 0.5 1)
section6=simulation_results/section6_new_scenarios

# S1: restricted spiked normal.
for n in "${sample_sizes[@]}"; do
  suffix=
  if [[ "$n" = 800 ]]; then suffix=_cachetrue; fi
  for beta in "${betas[@]}"; do
    campaign 1 "simulation_results/restricted_spiked_normal_B1000/diagonal_100_d2_d5_n${n//,/_}_M1000_B1000_beta${beta/./p}_Nderiv10000$suffix" \
      scripts/sim_s1.R --mean_config=diagonal_100 --dimensions=2,5 --n_values="$n" \
      --beta_values="$beta" --M=1000 --B=1000 --lambda=2 --derivative_mc_size=10000 --seed=20260833
  done
done

# S2: normal versus multivariate t.
for d_nu in 2:3 5:6; do
  d=${d_nu%:*}
  nu=${d_nu#*:}
  for n in "${sample_sizes[@]}"; do
    for beta in "${betas[@]}"; do
      campaign 2 "$section6/final_normal_sigma_Id_t_d${d}_nu${nu}_n${n//,/_}_M1000_B1000_beta${beta/./p}_Nderiv10000" \
        scripts/sim_s2.R --dimensions="$d" --nu="$nu" --n_values="$n" --beta_values="$beta" \
        --M=1000 --B=1000 --derivative_mc_size=10000 --cache_corrections=auto --seed=20260728
    done
  done
done

# S3 and S4: logistic Gaussian versus Dirichlet and t, respectively.
for scenario in 3 4; do
  if [[ "$scenario" = 3 ]]; then
    prefix=lg_dirichlet15_mu_only_final
    model=dirichlet15
    options=(--derivative_mc_size=10000 --seed=20260904)
  else
    prefix=lg_t4_ar1_final
    model=t4
    options=(--nu=4 --t_standardized=true --t_ar1_rho=0.5 --derivative_mc_size=10000 --seed=20260903)
  fi
  for n in "${sample_sizes[@]}"; do
    for beta in "${betas[@]}"; do
      campaign "$scenario" "simulation_results/${prefix}_beta${beta/./p}_d2_d5_n${n//,/_}_M1000_B1000_Nderiv10000" \
        "scripts/sim_s$scenario.R" --scenario="$model" --d=2,5 --n="$n" --beta="$beta" \
        --M=1000 --B=1000 "${options[@]}"
    done
  done
done

# S5: fixed-kappa vMF versus orthogonal mixture.
for n in "${sample_sizes[@]}"; do
  power_seed=20260915
  if [[ "$n" = 800 ]]; then power_seed=20260916; fi
  campaign 5 "$section6/final_calibration_vmf_31_orthogonal_mu_only_kappa2_beta0_d2_5_n${n//,/_}_M1000_B1000" \
    scripts/sim_s5.R --kappa_values=2 --dimensions=2,5 --n_values="$n" \
    --beta_values=0 --M=1000 --B=1000 --seed=20260908
  campaign 5 "$section6/final_power_vmf_31_orthogonal_mu_only_kappa2_beta0p5_1_d2_5_n${n//,/_}_M1000_B1000" \
    scripts/sim_s5.R --kappa_values=2 --dimensions=2,5 --n_values="$n" \
    --beta_values=0.5,1 --M=1000 --B=1000 --seed="$power_seed"
done

# S6: vMF versus projected normal.
for n in "${sample_sizes[@]}"; do
  power_seed=20260913
  if [[ "$n" = 800 ]]; then power_seed=20260914; fi
  campaign 6 "$section6/final_calibration_vmf_32_mean_d_beta0_d2_5_n${n//,/_}_M1000_B1000" \
    scripts/sim_s6.R --scenario_type=projected_normal_mean_d --dimensions=2,5 --n_values="$n" \
    --beta_values=0 --M=1000 --B=1000 --seed=20260902
  campaign 6 "$section6/final_power_vmf_32_projected_normal_2sqrt_d_kappa2d_beta_half_d2_5_n${n//,/_}_M1000_B1000" \
    scripts/sim_s6.R --scenario_type=projected_normal_2sqrt_d_kappa_2d_beta_half --dimensions=2,5 --n_values="$n" \
    --beta_values=0.5,1 --M=1000 --B=1000 --seed="$power_seed"
done

# S7 and S8: HvMF radial and angular alternatives.
for scenario in 7 8; do
  if [[ "$scenario" = 7 ]]; then
    calibration=hvmf_1_mixture
    alternative=hvmf_1_radial_c_sqrt2
    power_prefix=final
  else
    calibration=hvmf_2_angular_sqrt_d_concentration
    alternative=$calibration
    power_prefix=final_power
  fi
  for n in "${sample_sizes[@]}"; do
    suffix="d2_5_n${n//,/_}_M1000_B1000_quadrature_F_integral_pmax0999"
    campaign "$scenario" "$section6/final_calibration_${calibration}_beta0_$suffix" \
      scripts/sim_hvmf.R --family=hvmf --scenarios="$calibration" --dimensions=2,5 --n_values="$n" \
      --beta_values=0 --M=1000 --B=1000 --derivative_method=quadrature --seed=20260830
    campaign "$scenario" "$section6/${power_prefix}_${alternative}_beta0p5_1_$suffix" \
      scripts/sim_hvmf.R --family=hvmf --scenarios="$alternative" --dimensions=2,5 --n_values="$n" \
      --beta_values=0.5,1 --M=1000 --B=1000 --derivative_method=quadrature --seed=20260830
  done
done

printf '\nDone.\n'
