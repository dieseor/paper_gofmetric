# Small checks of the data and settings used in the paper. Run from the repository root.
solar <- new.env()
sys.source("real_data/sunspots/run_sunspots_cycle23_joint_time_space_gof.R", solar)
run <- solar$run_sunspots_cycle23_joint_time_space_gof
args <- formals(run)
stopifnot(identical(as.list(args)[c("dequantization_seed", "derivative_mc_seed", "bootstrap_seed")],
                    list(dequantization_seed = 20260712L,
                             derivative_mc_seed = 20260713L, bootstrap_seed = 20260714L)))
prepare_solar <- get("prepare_sunspots_cycle23_joint_time_space_data", solar)
input <- prepare_solar(
  eval(args$input_csv), args$start_date, args$end_date, args$dequantization_seed
)
stopifnot(nrow(input) == 5373L, all(input$s > 0 & input$s < 1))

wind <- new.env()
sys.source("real_data/wind/run_risoe_mjj77_plot_and_ndj_screening_mu_hat.R", wind)
counts <- vapply(wind$make_configs(), function(config) {
  # Each window has its own date and quality exclusions.
  wind$build_case_data(wind$load_paper_wind_samples(), config)$n_valid
}, integer(1L))
stopifnot(identical(unname(counts), c(188L, 169L)))

source("real_data/logistic_gaussian/composition_data.R")
for (name in c("ArcticLake", "Sediments", "PogoJump", "WhiteCells_microscopic", "Yatquat_panel")) {
  x <- prepare_composition_dataset(name)$X_closed
  archived <- read.csv(file.path("paper", "artifacts", "simplex",
                                 paste0(tolower(name), ".csv")), check.names = FALSE)
  stopifnot(isTRUE(all.equal(unname(x), unname(as.matrix(archived)), tolerance = 1e-12)))
}
cat("Paper data and solar seed checks passed.\n")

runner <- new.env()
sys.source("scripts/run_logistic_gaussian_paper_defaults_mc.R", runner)
out <- tempfile("composition-checkpoint-")
dir.create(out)
tryCatch({
  manifest <- file.path(out, "run_manifest.rds")
  original <- list(created_at = "original manifest")
  saveRDS(original, manifest)
  saveRDS(list(B = 3L), file.path(out, "arcticlake_results.rds"))
  error <- tryCatch(runner$main(c(paste0("--output_dir=", out), "--datasets=ArcticLake",
                                 "--B=2", "--n_cores=1")), error = identity)
  stopifnot(inherits(error, "error"), grepl("Incompatible checkpoint", conditionMessage(error)),
            identical(readRDS(manifest), original))
}, finally = unlink(out, recursive = TRUE))
cat("Incompatible compositional checkpoint left the manifest intact.\n")

# Check the S1 design used by the paper launcher and the covariance used to
# regenerate Figure 1. Package distance profiles are covered by gofmetric.
s1 <- new.env()
sys.source("scripts/run_restricted_spiked_normal_covariance_alternatives.R", s1)
design <- s1$make_restricted_spiked_design(
  "diagonal_100", dimensions = c(2L, 5L), n_values = c(50L, 100L, 200L, 400L),
  beta_values = 0, M = 1000L
)
stopifnot(nrow(design) == 8000L, all(table(design$design_id) == 1000L))
for (d in c(2L, 5L)) {
  theta <- s1$restricted_spiked_mean_vector(d, "diagonal_100")
  q <- s1$restricted_spiked_second_direction(d, "diagonal_100")
  stopifnot(isTRUE(all.equal(theta, rep(1 / sqrt(d), d))),
            abs(sum(theta * q)) < 1e-14)
}

source("scripts/gaussian_process_s1_visualization.R")
centers <- as.matrix(generate_circle_grid(4L)[, c("x", "y")])
covariance <- cov_vmf(
  centers, c(0.3, 0.9, 1.5), mu = c(1, 0), kappa = 2,
  h0 = "simple", cov_method = "exact_s1_simple", n_cores = 1L, cdf_grid_size = 4097L
)
stopifnot(identical(dim(covariance), c(12L, 12L)), all(is.finite(covariance)),
          isTRUE(validate_covariance_matrix(covariance, stop_on_failure = FALSE)$valid))
cat("S1 design and Figure 1 covariance checks passed.\n")
