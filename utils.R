# Profile primitives used in the paper figures.
library(gofmetric)
`%||%` <- function(x, y) if (is.null(x)) y else x
theoretical_distance_profile_vmf <- gofmetric:::profile_vmf
theoretical_distance_profile_vmf_s1_chordal <- gofmetric:::profile_vmf_s1_chordal
vmf_profile_and_derivative_xi <- gofmetric:::vmf_profile_and_deriv_xi
build_vmf_s1_cdf <- gofmetric:::build_vmf_s1_cdf
circle_angle_from_point <- gofmetric:::circle_angle_from_point
s1_event_segments_chordal <- gofmetric:::s1_event_segments_chordal
vmf_s1_angle_density <- gofmetric:::vmf_s1_angle_density
vmf_s1_segments_probability <- gofmetric:::vmf_s1_segments_probability
wrap_angle_2pi <- gofmetric:::wrap_angle_2pi
dot_psi_xi <- gofmetric:::dot_psi_xi
psi_xi <- gofmetric:::psi_xi
sphere_distance_to_dot_threshold <- gofmetric:::sphere_distance_to_dot_threshold
jp_normalize_unit_matrix <- gofmetric:::jp_normalize_unit_matrix
jp_orthonormal_complement <- gofmetric:::jp_orthonormal_complement
uniform_beta_mixture_cdf_y <- gofmetric:::uniform_beta_mixture_cdf_y
uniform_beta_mixture_density_y <- gofmetric:::uniform_beta_mixture_density_y
uniform_beta_mixture_normalize_theta <- gofmetric:::normalize_uniform_beta_mixture_theta
small_circle_log_norm_constant <- gofmetric:::small_circle_log_norm_constant
rotational_logsumexp2 <- gofmetric:::rotational_logsumexp2
research_roots <- c(".", "..", "../..")
research_root <- research_roots[file.exists(file.path(
  research_roots, "scripts", "research_only_helpers.R"))][1L]
if (is.na(research_root)) stop("Could not locate research_only_helpers.R.")
source(file.path(research_root, "scripts", "research_only_helpers.R"),
       local = environment())
rm(research_roots, research_root)
