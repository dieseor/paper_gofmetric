# Data and transformations shared by the paper's compositional analyses.

`%||%` <- function(lhs, rhs) {
  if (is.null(lhs)) {
    rhs
  } else {
    lhs
  }
}

composition_registry <- list(
  Aar_oxides = list(
    data_entry = "Aar",
    object_name = "Aar",
    parts = c("SiO2", "TiO2", "Al2O3", "MnO", "MgO", "CaO", "Na2O", "K2O", "P2O5", "Fe2O3t")
  ),
  Activity10 = list(
    data_entry = "Activity10",
    object_name = "Activity10",
    parts = c("teac", "cons", "admi", "rese", "wake", "slee")
  ),
  Activity31 = list(
    data_entry = "Activity31",
    object_name = "Activity31",
    parts = c("teac", "cons", "admi", "rese", "wake", "slee")
  ),
  AnimalVegetation = list(
    data_entry = "AnimalVegetation",
    object_name = "AnimalVegetation",
    parts = c("disc", "spick", "din", "spin")
  ),
  ArcticLake = list(
    data_entry = "ArcticLake",
    object_name = "ArcticLake",
    parts = c("sand", "silt", "clay")
  ),
  Bayesite = list(
    data_entry = "Bayesite",
    object_name = "Bayesite",
    parts = c("A", "B", "C", "D")
  ),
  Boxite = list(
    data_entry = "Boxite",
    object_name = "Boxite",
    parts = c("A", "B", "C", "D", "E")
  ),
  ClamEast = list(
    data_entry = "ClamEast",
    object_name = "ClamEast",
    parts = c("dl", "dm", "ds", "ll", "lm", "ls")
  ),
  ClamWest = list(
    data_entry = "ClamWest",
    object_name = "ClamWest",
    parts = c("dl", "dm", "ds", "ll", "lm", "ls")
  ),
  Coxite = list(
    data_entry = "Coxite",
    object_name = "Coxite",
    parts = c("A", "B", "C", "D", "E")
  ),
  DiagnosticProb = list(
    data_entry = "DiagnosticProb",
    object_name = "DiagnosticProb",
    parts = c("A", "B", "C")
  ),
  Firework = list(
    data_entry = "Firework",
    object_name = "Firework",
    parts = c("a", "b", "c", "d", "e")
  ),
  Hongite = list(
    data_entry = "Hongite",
    object_name = "Hongite",
    parts = c("A", "B", "C", "D", "E")
  ),
  HouseholdExp = list(
    data_entry = "HouseholdExp",
    object_name = "HouseholdExp",
    parts = c("Housing", "Food", "Other", "Services")
  ),
  Hydrochem = list(
    data_entry = "Hydrochem",
    object_name = "Hydrochem",
    parts = c("H", "Na", "K", "Mg", "Ca", "Sr", "Ba", "NH4", "Cl", "NO3", "PO4", "SO4", "HCO3", "TOC")
  ),
  juraset = list(
    data_entry = "juraset",
    object_name = "juraset",
    parts = c("Cd", "Cu", "Pb", "Co", "Cr", "Ni", "Zn")
  ),
  Kongite = list(
    data_entry = "Kongite",
    object_name = "Kongite",
    parts = c("A", "B", "C", "D", "E")
  ),
  Metabolites = list(
    data_entry = "Metabolites",
    object_name = "Metabolites",
    parts = c("met1", "met2", "met3")
  ),
  PogoJump = list(
    data_entry = "PogoJump",
    object_name = "PogoJump",
    parts = c("yat", "yee", "sam")
  ),
  Sediments = list(
    data_entry = "Sediments",
    object_name = "Sediments",
    parts = c("sand", "silt", "clay")
  ),
  SerumProtein = list(
    data_entry = "SerumProtein",
    object_name = "SerumProtein",
    parts = c("a", "b", "c", "d")
  ),
  ShiftOperators = list(
    data_entry = "ShiftOperators",
    object_name = "ShiftOperators",
    parts = c("A", "B", "C", "D")
  ),
  SkyeAFM = list(
    data_entry = "SkyeAFM",
    object_name = "SkyeAFM",
    parts = c("A", "F", "M")
  ),
  Supervisor = list(
    data_entry = "Supervisor",
    object_name = "Supervisor",
    parts = c("C", "D", "E", "F")
  ),
  WhiteCells_microscopic = list(
    data_entry = "WhiteCells",
    object_name = "WhiteCells",
    parts = c("mG", "mL", "mM")
  ),
  WhiteCells_image = list(
    data_entry = "WhiteCells",
    object_name = "WhiteCells",
    parts = c("iG", "iL", "iM")
  ),
  Yatquat_preference = list(
    data_entry = "Yatquat",
    object_name = "Yatquat",
    parts = c("prFL", "prSK", "prST")
  ),
  Yatquat_panel = list(
    data_entry = "Yatquat",
    object_name = "Yatquat",
    parts = c("paFL", "paSK", "paST")
  )
)

make_skye_lavas_blocks <- function() {
  make_block <- function(sample_id, rock_type,
                         SiO2, Al2O3, Fe2O3, MgO, CaO,
                         Na2O, K2O, TiO2, P2O5, MnO) {
    data.frame(
      sample_id = as.character(sample_id),
      rock_type = as.character(rock_type),
      SiO2 = SiO2,
      Al2O3 = Al2O3,
      Fe2O3 = Fe2O3,
      MgO = MgO,
      CaO = CaO,
      Na2O = Na2O,
      K2O = K2O,
      TiO2 = TiO2,
      P2O5 = P2O5,
      MnO = MnO,
      stringsAsFactors = FALSE
    )
  }

  b1 <- make_block(
    sample_id = c(937, 976, 925, 974, 924, 950, 891, 928, 929, 290),
    rock_type = rep("Basalt", 10),
    SiO2 = c(46.31, 45.51, 45.19, 47.71, 45.68, 45.60, 46.80, 46.73, 46.83, 46.10),
    Al2O3 = c(14.18, 14.13, 13.51, 14.46, 14.02, 14.16, 14.57, 14.59, 14.90, 13.92),
    Fe2O3 = c(12.32, 12.84, 13.32, 11.49, 13.20, 13.58, 12.98, 12.00, 11.67, 12.73),
    MgO = c(12.74, 12.65, 12.27, 10.50, 11.52, 11.59, 10.99, 10.16, 9.86, 10.65),
    CaO = c(9.62, 9.41, 8.30, 9.86, 8.52, 8.88, 9.03, 9.06, 9.63, 9.87),
    Na2O = c(2.51, 2.47, 2.89, 2.48, 2.66, 2.70, 2.78, 2.53, 2.92, 2.66),
    K2O = c(0.34, 0.47, 0.37, 0.60, 0.47, 0.43, 0.40, 0.38, 0.44, 0.54),
    TiO2 = c(1.53, 1.66, 2.03, 1.30, 1.95, 1.93, 1.65, 1.60, 1.44, 1.82),
    P2O5 = c(0.16, 0.18, 0.22, 0.16, 0.22, 0.21, 0.19, 0.16, 0.17, 0.20),
    MnO = c(0.18, 0.19, 0.16, 0.18, 0.19, 0.19, 0.18, 0.17, 0.16, 0.19)
  )

  b2 <- make_block(
    sample_id = c(927, 921, 968, 977, 953, 952, 923, 289, 285, 922, 280, 926),
    rock_type = rep("Basalt", 12),
    SiO2 = c(45.39, 45.05, 45.38, 46.88, 47.09, 48.55, 46.14, 46.60, 46.67, 45.88, 45.28, 46.34),
    Al2O3 = c(14.48, 14.01, 15.11, 15.17, 14.80, 14.44, 14.77, 15.65, 15.79, 13.80, 15.64, 14.55),
    Fe2O3 = c(12.75, 13.94, 13.01, 12.33, 11.55, 10.94, 12.76, 11.79, 13.07, 13.10, 14.13, 13.65),
    MgO = c(10.55, 11.47, 10.28, 9.70, 9.09, 8.60, 9.85, 8.92, 9.57, 9.58, 10.13, 9.78),
    CaO = c(8.81, 9.04, 9.58, 9.90, 10.41, 9.77, 8.81, 10.78, 9.73, 8.73, 10.12, 9.11),
    Na2O = c(2.29, 2.70, 2.48, 2.61, 2.43, 2.52, 2.72, 2.30, 2.96, 2.96, 2.74, 2.84),
    K2O = c(0.48, 0.35, 0.45, 0.51, 0.55, 0.62, 0.53, 0.46, 0.48, 0.53, 0.25, 0.57),
    TiO2 = c(1.90, 2.15, 1.79, 1.42, 1.40, 1.24, 1.83, 1.42, 1.82, 1.99, 1.82, 1.90),
    P2O5 = c(0.21, 0.23, 0.20, 0.17, 0.18, 0.15, 0.20, 0.16, 0.24, 0.23, 0.19, 0.25),
    MnO = c(0.19, 0.20, 0.20, 0.19, 0.19, 0.18, 0.18, 0.22, 0.22, 0.17, 0.22, 0.22)
  )

  b3 <- make_block(
    sample_id = c(932, 279, 892, 949, 216, 282, 896, 276, 284, 967),
    rock_type = rep("Basalt", 10),
    SiO2 = c(44.89, 45.44, 48.01, 44.12, 44.72, 44.60, 47.05, 44.37, 46.54, 47.84),
    Al2O3 = c(16.04, 15.18, 15.59, 14.95, 16.15, 15.81, 15.28, 15.40, 16.05, 17.47),
    Fe2O3 = c(14.76, 14.54, 11.70, 14.81, 14.62, 14.41, 13.71, 14.98, 13.06, 12.97),
    MgO = c(9.97, 9.58, 7.63, 9.28, 8.42, 8.21, 7.79, 8.43, 6.98, 6.66),
    CaO = c(9.29, 8.88, 10.29, 9.31, 9.93, 9.70, 8.83, 9.61, 10.23, 10.70),
    Na2O = c(2.81, 3.35, 2.59, 2.78, 2.79, 2.80, 3.29, 2.83, 2.82, 2.83),
    K2O = c(0.22, 0.47, 0.62, 0.41, 0.35, 0.48, 0.70, 0.39, 0.61, 0.51),
    TiO2 = c(2.05, 2.14, 1.27, 2.63, 2.25, 2.30, 1.60, 2.58, 1.99, 1.25),
    P2O5 = c(0.20, 0.27, 0.17, 0.28, 0.26, 0.27, 0.26, 0.28, 0.29, 0.17),
    MnO = c(0.21, 0.20, 0.17, 0.23, 0.23, 0.23, 0.20, 0.24, 0.26, 0.26)
  )

  b_extra <- make_block(
    sample_id = 982,
    rock_type = "Basalt",
    SiO2 = 46.84,
    Al2O3 = 15.73,
    Fe2O3 = 11.68,
    MgO = 9.72,
    CaO = 12.63,
    Na2O = 1.78,
    K2O = 0.04,
    TiO2 = 1.11,
    P2O5 = 0.09,
    MnO = 0.23
  )

  list(
    b1 = b1,
    b2 = b2,
    b3 = b3,
    b_extra = b_extra
  )
}

make_skye_lavas_33_basalt_raw <- function() {
  blocks <- make_skye_lavas_blocks()
  output <- rbind(blocks$b1, blocks$b2, blocks$b3, blocks$b_extra)
  rownames(output) <- output$sample_id
  output
}

make_skye_lavas_aitchison_32_raw <- function() {
  blocks <- make_skye_lavas_blocks()
  output <- rbind(blocks$b1, blocks$b2, blocks$b3)
  rownames(output) <- output$sample_id
  output
}

logistic_gaussian_screening_dataset_registry <- function() {
  canonical_entries <- lapply(composition_registry, function(entry) {
    list(
      source_type = "compositions_data",
      candidate_names = entry$data_entry,
      candidate_packages = "compositions",
      compositional_columns = entry$parts,
      source_object = entry$object_name,
      strict_compositional_validation = TRUE,
      notes = "Canonical compositional-column selection from the compositions package."
    )
  })
  names(canonical_entries) <- names(composition_registry)

  c(
    canonical_entries,
    list(
      SkyeLavas = list(
        source_type = "local_constructed",
        constructor = make_skye_lavas_33_basalt_raw,
        compositional_columns = c("SiO2", "Al2O3", "Fe2O3", "MgO", "CaO", "Na2O", "K2O", "TiO2", "P2O5", "MnO"),
        notes = c(
          "Skye lavas dataset reconstructed from Thompson, Esson and Duncan (1972), Table 2.",
          "This version contains the 33 basalt specimens from the first three basalt blocks plus sample 982, and uses the 10 major oxides as compositional parts."
        )
      ),
      SkyeLavasAitchison32 = list(
        source_type = "local_constructed",
        constructor = make_skye_lavas_aitchison_32_raw,
        compositional_columns = c("SiO2", "Al2O3", "Fe2O3", "MgO", "CaO", "Na2O", "K2O", "TiO2", "P2O5", "MnO"),
        notes = c(
          "Aitchison's 32 basalt Skye lavas reconstructed from Thompson, Esson and Duncan (1972), Table 2.",
          "This version keeps only the first three basalt blocks and uses the 10 major oxides as compositional parts."
        )
      ),
      SkyeLavasComplete = list(
        source_type = "local_constructed",
        constructor = make_skye_lavas_33_basalt_raw,
        compositional_columns = c("SiO2", "Al2O3", "Fe2O3", "MgO", "CaO", "Na2O", "K2O", "TiO2", "P2O5", "MnO"),
        notes = c(
          "Alias of SkyeLavas: Skye lavas reconstructed from Thompson, Esson and Duncan (1972), Table 2.",
          "This alias currently points to the 33-basalt version, i.e. the first three basalt blocks plus sample 982."
        )
      ),
      arcticLake = list(
        source_type = "search_r_packages",
        candidate_names = c("arcticLake", "ArcticLake"),
        candidate_packages = c("robCompositions", "compositions"),
        compositional_columns = c("sand", "silt", "clay"),
        notes = c(
          "Arctic lake sediment ternary compositions (robCompositions/compositions).",
          "Depth metadata is excluded when present."
        )
      ),
      expenditures = list(
        source_type = "search_r_packages",
        candidate_names = "expenditures",
        candidate_packages = c("robCompositions", "Compositional"),
        compositional_columns = c("housing", "foodstuffs", "alcohol", "other", "services"),
        notes = c(
          "Synthetic household expenditure composition toy dataset.",
          "All five expenditure categories are treated compositionally."
        )
      ),
      expendituresEU = list(
        source_type = "search_r_packages",
        candidate_names = "expendituresEU",
        candidate_packages = c("robCompositions", "Compositional"),
        compositional_columns = c("Food", "Alcohol", "Clothing", "Housing", "Furnishings", "Health", "Transport", "Communications", "Recreation", "Education", "Restaurants", "Other"),
        notes = c(
          "EU expenditure compositions.",
          "All expenditure categories are treated compositionally."
        )
      ),
      coffee = list(
        source_type = "search_r_packages",
        candidate_names = "coffee",
        candidate_packages = c("robCompositions", "Compositional"),
        compositional_columns = c("acit", "metpyr", "furfu", "furfualc", "dimeth", "met5"),
        notes = c(
          "Coffee composition dataset from robCompositions.",
          "The factor `sort` is a coffee-type label and is excluded from the compositional analysis.",
          "The six volatile compounds are treated compositionally."
        )
      ),
      alcohol = list(
        source_type = "search_r_packages",
        candidate_names = "alcohol",
        candidate_packages = c("robCompositions", "Compositional"),
        compositional_columns = c("beer", "wine", "spirits", "other"),
        notes = c(
          "Alcohol consumption composition by beverage type.",
          "Metadata columns (`country`, `year`) are excluded from the compositional analysis."
        )
      ),
      ClamCombined = list(
        source_type = "combined_prepared",
        components = c("ClamEast", "ClamWest"),
        group_variable = "site",
        source_object = "ClamCombined",
        notes = c(
          "Combined East and West clam color-size compositions.",
          "A site label is retained for ilr diagnostics because the combined sample may be a mixture."
        )
      )
      )
    )
}

slugify_dataset_name <- function(name) {
  gsub("[^a-z0-9]+", "_", tolower(name))
}

make_not_found_data_prep <- function(name, notes = character(0), searched = character(0)) {
  list(
    dataset_name = name,
    X_raw = NULL,
    X_comp = matrix(numeric(0), nrow = 0L, ncol = 0L),
    X_closed = matrix(numeric(0), nrow = 0L, ncol = 0L),
    n = NA_integer_,
    D = NA_integer_,
    has_zeros = NA,
    has_missing = NA,
    n_missing_rows_removed = NA_integer_,
    min_entry = NA_real_,
    row_sums_before_closure = numeric(0),
    component_names = character(0),
    notes = c(notes, sprintf("Dataset was not found reproducibly. Searched: %s", paste(searched, collapse = ", "))),
    status = "not_found"
  )
}

load_named_dataset_from_package <- function(dataset_name, package) {
  if (!requireNamespace(package, quietly = TRUE)) {
    return(NULL)
  }
  env <- new.env(parent = emptyenv())
  loaded <- tryCatch(
    {
      utils::data(list = dataset_name, package = package, envir = env)
      TRUE
    },
    error = function(e) FALSE,
    warning = function(w) FALSE
  )
  if (!isTRUE(loaded) || !exists(dataset_name, envir = env, inherits = FALSE)) {
    return(NULL)
  }
  get(dataset_name, envir = env, inherits = FALSE)
}

load_first_available_dataset <- function(candidate_names, candidate_packages) {
  searched <- character(0)
  for (pkg in candidate_packages) {
    for (nm in candidate_names) {
      searched <- c(searched, sprintf("%s::%s", pkg, nm))
      obj <- load_named_dataset_from_package(nm, pkg)
      if (!is.null(obj)) {
        return(list(object = obj, name = nm, package = pkg, searched = searched))
      }
    }
  }
  list(object = NULL, name = NA_character_, package = NA_character_, searched = searched)
}

infer_numeric_compositional_columns <- function(x_raw_df,
                                                expected_D = NULL,
                                                excluded_name_patterns = c("depth", "total", "count", "id", "site", "group", "class", "type", "category", "sex", "age", "bmi")) {
  numeric_columns <- names(x_raw_df)[vapply(x_raw_df, is.numeric, logical(1))]
  if (length(numeric_columns) == 0L) {
    return(character(0))
  }

  keep <- rep(TRUE, length(numeric_columns))
  lower_names <- tolower(numeric_columns)
  for (pattern in excluded_name_patterns) {
    keep <- keep & !grepl(pattern, lower_names, fixed = TRUE)
  }
  candidate_columns <- numeric_columns[keep]

  if (!is.null(expected_D) && length(candidate_columns) >= expected_D) {
    return(candidate_columns[seq_len(expected_D)])
  }

  if (length(candidate_columns) >= 2L) {
    return(candidate_columns)
  }

  numeric_columns
}

apply_zero_replacement <- function(x, zero_replacement = NULL) {
  x <- as.matrix(x)
  if (is.null(zero_replacement) || !any(x == 0, na.rm = TRUE)) {
    return(list(x = x, n_zeros_replaced = 0L, zero_replacement = NA_real_))
  }
  if (!is.finite(zero_replacement) || zero_replacement <= 0) {
    stop("`zero_replacement` must be a positive finite number when zeros are present.")
  }
  n_zeros <- sum(x == 0, na.rm = TRUE)
  x[x == 0] <- zero_replacement
  list(x = x, n_zeros_replaced = n_zeros, zero_replacement = zero_replacement)
}

prepare_curated_metagenomic_placeholder <- function(name, spec) {
  notes <- c(
    spec$notes,
    "Automatic retrieval from curatedMetagenomicData is intentionally conservative in this utility file.",
    "If this row is marked not_found, implement or run the dataset-specific retrieval in the runner once the local Bioconductor objects are available."
  )
  make_not_found_data_prep(
    name = name,
    notes = notes,
    searched = c("curatedMetagenomicData", spec$study %||% NA_character_)
  )
}

close_composition_rows <- function(x) {
  row_sums <- rowSums(x)
  if (any(!is.finite(row_sums)) || any(row_sums <= 0)) {
    stop("Every compositional row must have strictly positive finite sum before closure.")
  }
  x / row_sums
}

coerce_ilr_matrix <- function(z) {
  z <- as.matrix(z)
  if (nrow(z) == 0L) {
    stop("The ilr matrix cannot be empty.")
  }
  if (is.null(dim(z)) || ncol(z) == 0L) {
    z <- matrix(as.numeric(z), ncol = 1L)
  }
  storage.mode(z) <- "double"
  z
}

ilr_basis_for_dimension <- function(D) {
  compositions::ilrBase(D = D)
}

ilr_transform_closed <- function(x_closed, V = NULL) {
  z <- compositions::ilr(compositions::acomp(x_closed), V = V)
  coerce_ilr_matrix(z)
}

inverse_ilr_to_closed <- function(z, V = NULL) {
  z <- coerce_ilr_matrix(z)
  x <- compositions::ilrInv(z, V = V)
  x <- as.matrix(compositions::acomp(x))
  x / rowSums(x)
}

safe_matrix_cov <- function(z) {
  sigma_hat <- stats::cov(z)
  sigma_hat <- as.matrix(sigma_hat)
  if (is.null(dim(sigma_hat))) {
    sigma_hat <- matrix(as.numeric(sigma_hat), nrow = 1L, ncol = 1L)
  }
  sigma_hat
}

fit_logistic_gaussian_plugin <- function(x_closed,
                                         ridge = 1e-8,
                                         eigen_tol = 1e-10) {
  x_closed <- as.matrix(x_closed)
  if (nrow(x_closed) < 2L) {
    stop("At least two observations are required to fit a Logistic Gaussian model.")
  }
  if (ncol(x_closed) < 2L) {
    stop("The simplex dimension must be at least 2.")
  }

  ilr_basis <- ilr_basis_for_dimension(ncol(x_closed))
  z <- ilr_transform_closed(x_closed, V = ilr_basis)
  mu_hat <- colMeans(z)
  sigma_raw <- safe_matrix_cov(z)
  sigma_raw <- 0.5 * (sigma_raw + t(sigma_raw))

  eigen_raw <- eigen(sigma_raw, symmetric = TRUE, only.values = TRUE)$values
  min_eigen_raw <- min(eigen_raw)
  ridge_added <- 0
  sigma_used <- sigma_raw

  if (!is.finite(min_eigen_raw)) {
    stop("The sample covariance has non-finite eigenvalues.")
  }

  if (min_eigen_raw <= eigen_tol) {
    ridge_added <- max(as.numeric(ridge), eigen_tol - min_eigen_raw + as.numeric(ridge))
    sigma_used <- sigma_raw + ridge_added * diag(ncol(sigma_raw))
  }

  eigen_used <- eigen(sigma_used, symmetric = TRUE, only.values = TRUE)$values
  positive_eigen <- eigen_used[eigen_used > eigen_tol]
  condition_number <- if (length(positive_eigen) == 0L) {
    Inf
  } else {
    max(positive_eigen) / min(positive_eigen)
  }

  list(
    mu_hat = mu_hat,
    Sigma_hat = sigma_used,
    Sigma_hat_raw = sigma_raw,
    ridge_added = ridge_added,
    eigenvalues_raw = eigen_raw,
    eigenvalues = eigen_used,
    condition_number = condition_number,
    ilr_basis = ilr_basis,
    Z = z
  )
}

prepare_composition_dataset <- function(name) {
  registry <- logistic_gaussian_screening_dataset_registry()
  spec <- registry[[name]]
  if (is.null(spec)) {
    stop(sprintf("Unsupported dataset: %s", name))
  }

  if (identical(spec$source_type, "combined_prepared")) {
    prepared_components <- lapply(spec$components, prepare_composition_dataset)
    if (any(vapply(prepared_components, function(x) identical(x$status %||% "ok", "not_found"), logical(1)))) {
      return(make_not_found_data_prep(
        name = name,
        notes = spec$notes,
        searched = spec$components
      ))
    }
    component_names <- lapply(prepared_components, function(x) x$component_names)
    if (length(unique(vapply(component_names, paste, character(1), collapse = "||"))) != 1L) {
      stop(sprintf("Cannot combine dataset %s because component names do not match.", name))
    }
    x_comp <- do.call(rbind, lapply(prepared_components, function(x) x$X_comp))
    group <- rep(spec$components, times = vapply(prepared_components, function(x) nrow(x$X_comp), integer(1)))
    x_raw_df <- as.data.frame(x_comp, stringsAsFactors = FALSE)
    x_raw_df[[spec$group_variable %||% "group"]] <- group
    x_closed <- close_composition_rows(x_comp)
    return(list(
      dataset_name = name,
      X_raw = x_raw_df,
      X_comp = x_comp,
      X_closed = x_closed,
      n = nrow(x_closed),
      D = ncol(x_closed),
      has_zeros = any(x_comp == 0),
      has_missing = FALSE,
      n_duplicate_rows = sum(duplicated(x_comp)),
      n_missing_rows_removed = 0L,
      min_entry = min(x_comp),
      row_sums_before_closure = rowSums(x_comp),
      component_names = colnames(x_comp),
      source_object = spec$source_object %||% name,
      group = group,
      group_variable = spec$group_variable %||% "group",
      notes = spec$notes,
      status = "ok"
    ))
  }

  if (identical(spec$source_type, "curated_metagenomic_data")) {
    return(prepare_curated_metagenomic_placeholder(name, spec))
  }

  if (identical(spec$source_type, "local_constructed")) {
    if (!is.function(spec$constructor)) {
      stop(sprintf("Dataset %s has source_type 'local_constructed' but no valid constructor.", name))
    }
    loaded <- list(
      object = spec$constructor(),
      package = "local",
      name = name,
      searched = name
    )
  } else if (identical(spec$source_type, "compositions_data")) {
    loaded <- load_first_available_dataset(
      candidate_names = spec$candidate_names,
      candidate_packages = spec$candidate_packages
    )
  } else if (identical(spec$source_type, "search_r_packages")) {
    loaded <- load_first_available_dataset(
      candidate_names = spec$candidate_names,
      candidate_packages = spec$candidate_packages
    )
  } else {
    stop(sprintf("Unsupported source_type for dataset %s: %s", name, spec$source_type))
  }

  if (is.null(loaded$object)) {
    return(make_not_found_data_prep(
      name = name,
      notes = spec$notes,
      searched = loaded$searched
    ))
  }

  x_raw <- loaded$object
  x_raw_df <- as.data.frame(x_raw, stringsAsFactors = FALSE)

  comp_columns <- spec$compositional_columns
  if (is.null(comp_columns)) {
    comp_columns <- infer_numeric_compositional_columns(
      x_raw_df,
      expected_D = spec$expected_D %||% NULL
    )
  }
  if (length(comp_columns) < 2L) {
    stop(sprintf("Dataset %s did not yield at least two compositional columns.", name))
  }

  if (is.numeric(comp_columns)) {
    x_comp_df <- x_raw_df[, comp_columns, drop = FALSE]
  } else {
    missing_columns <- setdiff(comp_columns, names(x_raw_df))
    if (length(missing_columns) > 0L) {
      stop(sprintf("Dataset %s is missing expected compositional columns: %s", name, paste(missing_columns, collapse = ", ")))
    }
    x_comp_df <- x_raw_df[, comp_columns, drop = FALSE]
  }

  x_comp_numeric <- data.matrix(x_comp_df)
  if (!is.matrix(x_comp_numeric) || nrow(x_comp_numeric) == 0L || ncol(x_comp_numeric) < 2L) {
    stop(sprintf("Dataset %s did not yield a valid compositional matrix.", name))
  }

  strict_validation <- isTRUE(spec$strict_compositional_validation)
  if (strict_validation && anyNA(x_comp_numeric)) {
    stop(sprintf("Canonical compositions dataset %s contains missing selected parts.", name))
  }
  if (strict_validation && any(is.infinite(x_comp_numeric))) {
    stop(sprintf("Canonical compositions dataset %s contains infinite selected parts.", name))
  }
  if (strict_validation && any(x_comp_numeric == 0)) {
    stop(sprintf("Canonical compositions dataset %s contains zero selected parts.", name))
  }
  if (strict_validation && any(x_comp_numeric < 0)) {
    stop(sprintf("Canonical compositions dataset %s contains negative selected parts.", name))
  }
  if (strict_validation && anyDuplicated(x_comp_numeric)) {
    stop(sprintf("Canonical compositions dataset %s contains duplicate rows after selecting its registered parts.", name))
  }

  has_missing <- anyNA(x_comp_numeric)
  n_missing_rows <- sum(!stats::complete.cases(x_comp_numeric))
  x_comp_complete <- x_comp_numeric[stats::complete.cases(x_comp_numeric), , drop = FALSE]

  if (nrow(x_comp_complete) == 0L) {
    stop(sprintf("Dataset %s has no complete compositional rows after removing missing values.", name))
  }

  has_negative <- any(x_comp_complete < 0)
  if (isTRUE(has_negative)) {
    stop(sprintf("Dataset %s contains negative compositional entries.", name))
  }

  n_duplicate_rows <- sum(duplicated(x_comp_complete))

  zero_info <- apply_zero_replacement(
    x = x_comp_complete,
    zero_replacement = spec$zero_replacement %||% NULL
  )
  x_comp_complete <- zero_info$x

  has_zeros <- any(x_comp_complete == 0)
  row_sums_before_closure <- rowSums(x_comp_complete)
  x_closed <- close_composition_rows(x_comp_complete)

  closure_error <- max(abs(rowSums(x_closed) - 1))
  closure_tolerance <- if (strict_validation) 1e-12 else 1e-10
  if (closure_error > closure_tolerance) {
    stop(sprintf("Closure failed numerically for dataset %s.", name))
  }

  notes <- c(
    spec$notes,
    sprintf("Loaded as %s::%s.", loaded$package, loaded$name)
  )
  if (has_missing) {
    notes <- c(
      notes,
      sprintf("Removed %d rows with missing compositional entries before closure.", n_missing_rows)
    )
  }
  if (zero_info$n_zeros_replaced > 0L) {
    notes <- c(
      notes,
      sprintf("Replaced %d zero entries by %g before closure.", zero_info$n_zeros_replaced, zero_info$zero_replacement)
    )
  }
  if (has_zeros) {
    notes <- c(
      notes,
      "Dataset still contains zeros after preprocessing, so the standard Logistic Gaussian fit is problematic."
    )
  }

  list(
    dataset_name = name,
    X_raw = x_raw_df,
    X_comp = x_comp_complete,
    X_closed = x_closed,
    n = nrow(x_closed),
    D = ncol(x_closed),
    has_zeros = has_zeros,
    has_missing = has_missing,
    n_duplicate_rows = n_duplicate_rows,
    n_missing_rows_removed = n_missing_rows,
    min_entry = min(x_comp_complete),
    row_sums_before_closure = row_sums_before_closure,
    component_names = colnames(x_comp_complete),
    source_object = spec$source_object %||% loaded$name,
    source_package = loaded$package,
    source_dataset_name = loaded$name,
    zero_replacement = zero_info$zero_replacement,
    n_zeros_replaced = zero_info$n_zeros_replaced,
    notes = notes,
    status = "ok"
  )
}

project_simplex_to_ternary <- function(x_closed) {
  x_closed <- as.matrix(x_closed)
  if (ncol(x_closed) != 3L) {
    stop("A ternary projection is only available for 3-part compositions.")
  }

  data.frame(
    x = x_closed[, 2] + 0.5 * x_closed[, 3],
    y = sqrt(3) * 0.5 * x_closed[, 3]
  )
}

paper_composition_datasets <- data.frame(
  dataset = c(
    "Aar_oxides", "ArcticLake", "Boxite", "ClamEast", "ClamWest",
    "HouseholdExp", "Metabolites", "Sediments", "SerumProtein", "SkyeAFM",
    "Activity10", "Activity31", "AnimalVegetation", "Bayesite", "Coxite",
    "DiagnosticProb", "Firework", "Hongite", "Hydrochem", "juraset",
    "Kongite", "PogoJump", "ShiftOperators", "Supervisor",
    "WhiteCells_microscopic", "WhiteCells_image", "Yatquat_preference",
    "Yatquat_panel", "SkyeLavas"
  ),
  source_dataset = c(
    "Aar_oxides", "ArcticLake", "Boxite", "ClamEast", "ClamWest",
    "HouseholdExp", "Metabolites", "Sediments", "SerumProtein", "SkyeAFM",
    "Activity10", "Activity31", "AnimalVegetation", "Bayesite", "Coxite",
    "DiagnosticProb", "Firework", "Hongite", "Hydrochem", "juraset",
    "Kongite", "PogoJump", "ShiftOperators", "Supervisor",
    "WhiteCells_microscopic", "WhiteCells_image", "Yatquat_preference",
    "Yatquat_panel", "SkyeLavasAitchison32"
  ),
  stringsAsFactors = FALSE
)
