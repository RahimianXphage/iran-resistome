###############################################################################
# Firth logistic regression for ARG–source associations
# FULL ELIGIBLE-ARG ANALYSIS
#
# Primary analysis:
#   ARG ~ Source + Species_pool + Year_centered
#
# Sensitivity analyses:
#   1. ARG ~ Source
#   2. ARG ~ Source + Year_centered
#
# Population:
#   Isolate genomes only
#   MAGs excluded
#
# ARG eligibility:
#   >= 5 positive genomes AND >= 5 negative genomes
#
# Main estimation:
#   Firth logistic regression using logistf
#
# Main coefficient inference:
#   Wald 95% CI
#
# Additional diagnostics:
#   - global penalized likelihood-ratio Source test
#   - source-cell sparsity
#   - numerical convergence
#   - rank deficiency
#   - non-finite estimates
#   - profile-likelihood diagnostics for primary model
#   - optimizer sensitivity for primary model
#   - BH/FDR correction
#
# Outputs:
#   CSV files
#   Excel workbook
#   SVG + PNG figures
#
# Tested conceptually against:
#   R 4.6.1
#   logistf 1.26.1
###############################################################################


############################
# 0. USER SETTINGS
############################

INPUT_FILE <- "D:/Projects/Iran native/Iran AMR/perfect merged excells/Result1/ARG_burden_analysis_results.xlsx"

# If INPUT_FILE does not exist, the script will ask you to select it.
OUTPUT_DIR <- "D:/Projects/Iran native/Iran AMR/perfect merged excells/Result1/Firth_ARG_Source_Full"

SHEET_NAME <- "Genome_level"

# Primary reference source
REFERENCE_SOURCE <- "Human infectious"

# Explicit species reference for the adjusted model.
# The script stops if this species is not retained after the pooling rule.
PREFERRED_SPECIES_REFERENCE <- "Acinetobacter baumannii"

# Species pooling rule
MIN_SPECIES_N <- 2

# ARG eligibility rule
MIN_ARG_POSITIVE <- 5
MIN_ARG_NEGATIVE <- 5

# Sparse-cell thresholds
SMALL_SOURCE_N <- 5
SMALL_EVENT_N <- 2
SMALL_NONEVENT_N <- 2

# Wide CI threshold
# If OR CI spans more than this factor, flag it.
WIDE_CI_FACTOR <- 100

# Center year
CENTER_YEAR <- TRUE

# Run profile-likelihood diagnostics for primary model
RUN_PROFILE_DIAGNOSTICS <- TRUE

# Run optimizer sensitivity on the primary model
RUN_OPTIMIZER_SENSITIVITY <- TRUE

# Number of top pairwise associations shown in forest plot
TOP_FOREST_N <- 30

# Figures
FIG_WIDTH <- 12
FIG_HEIGHT <- 8
FIG_DPI <- 300


############################
# 1. PACKAGE MANAGEMENT
############################

required_packages <- c(
  "readxl",
  "openxlsx",
  "logistf",
  "ggplot2",
  "dplyr",
  "tidyr",
  "stringr",
  "purrr"
)

install_if_missing <- function(pkgs) {

  missing <- pkgs[!vapply(
    pkgs,
    requireNamespace,
    FUN.VALUE = logical(1),
    quietly = TRUE
  )]

  if (length(missing) > 0) {

    message(
      "\nInstalling missing packages:\n",
      paste(missing, collapse = ", "),
      "\n"
    )

    install.packages(missing, repos = "https://cloud.r-project.org")
  }
}

install_if_missing(required_packages)

suppressPackageStartupMessages({

  library(readxl)
  library(openxlsx)
  library(logistf)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(purrr)

})


############################
# 2. PATH HANDLING
############################

if (!file.exists(INPUT_FILE)) {

  message(
    "\nInput file not found at:\n",
    INPUT_FILE,
    "\n\nPlease select the workbook manually.\n"
  )

  INPUT_FILE <- file.choose()
}

if (!dir.exists(OUTPUT_DIR)) {
  dir.create(
    OUTPUT_DIR,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

FIG_DIR <- file.path(
  OUTPUT_DIR,
  "Figures"
)

if (!dir.exists(FIG_DIR)) {
  dir.create(
    FIG_DIR,
    recursive = TRUE,
    showWarnings = FALSE
  )
}


############################
# 3. HELPER FUNCTIONS
############################

safe_numeric <- function(x) {

  if (is.numeric(x)) {
    return(x)
  }

  suppressWarnings(
    as.numeric(
      as.character(x)
    )
  )
}


clean_character <- function(x) {

  x <- as.character(x)

  x <- str_replace_all(
    x,
    "\\u00A0",
    " "
  )

  x <- str_trim(x)

  x[x %in% c(
    "",
    "NA",
    "N/A",
    "na",
    "n/a",
    "NULL",
    "null",
    "None",
    "none",
    "Unknown",
    "unknown",
    "Undefined",
    "undefined",
    "Missing",
    "missing",
    "NaN",
    "nan"
  )] <- NA_character_

  x
}


extract_species <- function(x) {

  x <- clean_character(x)

  vapply(
    x,
    function(z) {

      if (is.na(z)) {
        return(NA_character_)
      }

      tokens <- unlist(
        strsplit(
          str_squish(z),
          "\\s+"
        )
      )

      if (length(tokens) >= 2) {

        paste(
          tokens[1:2],
          collapse = " "
        )

      } else {

        NA_character_
      }

    },
    FUN.VALUE = character(1)
  )
}


clean_arg_token <- function(x) {

  x <- as.character(x)

  x <- str_replace_all(
    x,
    "[\\[\\]\\{\\}\\(\\)\"'`]",
    ""
  )

  x <- str_squish(x)

  x <- str_replace_all(
    x,
    "^[,;|]+|[,;|]+$",
    ""
  )

  x <- str_squish(x)

  ifelse(
    x %in% c(
      "",
      "NA",
      "N/A",
      "na",
      "n/a",
      "none",
      "None",
      "null",
      "NULL",
      "unknown",
      "Unknown",
      "undefined",
      "Undefined",
      "missing",
      "Missing",
      "nan",
      "NaN"
    ),
    NA_character_,
    x
  )
}


parse_arg_list <- function(x) {

  if (length(x) == 0 || is.na(x)) {
    return(character(0))
  }

  x <- as.character(x)

  if (!nzchar(str_squish(x))) {
    return(character(0))
  }

  # Standard separators encountered in the ARG lists.
  pieces <- unlist(
    strsplit(
      x,
      "[,;|]"
    )
  )

  pieces <- clean_arg_token(pieces)

  pieces <- pieces[
    !is.na(pieces) &
      nzchar(pieces)
  ]

  unique(pieces)
}


safe_warnings <- function(expr) {

  warning_messages <- character(0)

  value <- tryCatch(

    withCallingHandlers(

      expr,

      warning = function(w) {

        warning_messages <<-
          c(
            warning_messages,
            conditionMessage(w)
          )

        invokeRestart("muffleWarning")
      }
    ),

    error = function(e) {

      structure(
        list(
          error = conditionMessage(e)
        ),
        class = "fit_error"
      )
    }
  )

  list(
    value = value,
    warnings = unique(warning_messages)
  )
}


is_fit_error <- function(x) {

  inherits(
    x,
    "fit_error"
  )
}


get_model_matrix_rank <- function(formula_obj, data) {

  mm <- tryCatch(
    model.matrix(
      formula_obj,
      data = data
    ),
    error = function(e) NULL
  )

  if (is.null(mm)) {

    return(
      list(
        rank = NA_integer_,
        columns = NA_integer_,
        full_rank = FALSE
      )
    )
  }

  qr_obj <- qr(mm)

  list(
    rank = qr_obj$rank,
    columns = ncol(mm),
    full_rank = (
      qr_obj$rank == ncol(mm)
    )
  )
}


check_fit_convergence <- function(
    fit,
    control
) {

  if (is.null(fit$conv)) {

    return(
      list(
        converged = NA,
        lconv_value = NA_real_,
        gconv_value = NA_real_,
        xconv_value = NA_real_
      )
    )
  }

  cv <- as.numeric(fit$conv)

  if (length(cv) < 3) {

    return(
      list(
        converged = NA,
        lconv_value = NA_real_,
        gconv_value = NA_real_,
        xconv_value = NA_real_
      )
    )
  }

  l_ok <-
    is.finite(cv[1]) &&
    abs(cv[1]) <= control$lconv

  g_ok <-
    is.finite(cv[2]) &&
    abs(cv[2]) <= control$gconv

  x_ok <-
    is.finite(cv[3]) &&
    abs(cv[3]) <= control$xconv

  list(
    converged = (
      l_ok &&
      g_ok &&
      x_ok
    ),
    lconv_value = cv[1],
    gconv_value = cv[2],
    xconv_value = cv[3]
  )
}


safe_log10_p <- function(p) {

  ifelse(
    is.finite(p) & p > 0,
    -log10(p),
    ifelse(
      p == 0,
      Inf,
      NA_real_
    )
  )
}


safe_or <- function(beta) {

  ifelse(
    is.finite(beta),
    exp(beta),
    NA_real_
  )
}


############################
# 4. READ DATA
############################

cat(
  "\n",
  paste(rep("=", 72), collapse = ""),
  "\nREADING INPUT DATA\n",
  paste(rep("=", 72), collapse = ""),
  "\n",
  sep = ""
)

raw <- read_excel(
  INPUT_FILE,
  sheet = SHEET_NAME
)

cat(
  "Rows loaded: ",
  nrow(raw),
  "\n",
  sep = ""
)

cat(
  "Columns loaded: ",
  ncol(raw),
  "\n",
  sep = ""
)

required_columns <- c(
  "Bacteria",
  "Year of isolation",
  "Genome type",
  "Source",
  "ARG_list"
)

missing_columns <- setdiff(
  required_columns,
  names(raw)
)

if (length(missing_columns) > 0) {

  stop(
    "\nRequired columns are missing:\n",
    paste(
      missing_columns,
      collapse = ", "
    )
  )
}


############################
# 5. BASIC CLEANING
############################

dat <- raw

dat$Bacteria <- clean_character(
  dat$Bacteria
)

dat$Source <- clean_character(
  dat$Source
)

dat$Genome_type_clean <- clean_character(
  dat$`Genome type`
)

dat$Year_numeric <- safe_numeric(
  dat$`Year of isolation`
)


############################
# 6. EXCLUDE MAGs
############################

is_mag <- grepl(
  "metagenome|MAG|metagenomic",
  dat$Genome_type_clean,
  ignore.case = TRUE
)

dat_isolate <- dat[
  !is_mag &
    !is.na(dat$Genome_type_clean),
  ,
  drop = FALSE
]

cat(
  "Total genomes: ",
  nrow(dat),
  "\n",
  sep = ""
)

cat(
  "Isolate genomes retained: ",
  nrow(dat_isolate),
  "\n",
  sep = ""
)

cat(
  "MAGs / metagenomic genomes excluded: ",
  sum(is_mag, na.rm = TRUE),
  "\n",
  sep = ""
)


############################
# 7. COMPLETE-CASE COHORT
############################

dat_cc <- dat_isolate[
  !is.na(dat_isolate$Source) &
    !is.na(dat_isolate$Year_numeric) &
    !is.na(dat_isolate$Bacteria),
  ,
  drop = FALSE
]

if (nrow(dat_cc) == 0) {
  stop("No complete-case isolate genomes remain.")
}

cat(
  "Complete-case isolate cohort: ",
  nrow(dat_cc),
  "\n",
  sep = ""
)

cat(
  "Year range: ",
  min(dat_cc$Year_numeric),
  " - ",
  max(dat_cc$Year_numeric),
  "\n",
  sep = ""
)


############################
# 8. SOURCE FACTOR
############################

source_levels_observed <- unique(
  dat_cc$Source
)

if (!REFERENCE_SOURCE %in% source_levels_observed) {

  stop(
    "\nReference source not found: ",
    REFERENCE_SOURCE,
    "\nObserved sources are:\n",
    paste(
      sort(source_levels_observed),
      collapse = "\n"
    )
  )
}

source_levels <- c(
  REFERENCE_SOURCE,
  setdiff(
    sort(source_levels_observed),
    REFERENCE_SOURCE
  )
)

dat_cc$Source <- factor(
  dat_cc$Source,
  levels = source_levels
)

cat("\nSource counts:\n")

print(
  table(
    dat_cc$Source,
    useNA = "ifany"
  )
)


############################
# 9. SPECIES
############################

dat_cc$Species_raw <- extract_species(
  dat_cc$Bacteria
)

species_counts <- table(
  dat_cc$Species_raw,
  useNA = "no"
)

retained_species <- names(
  species_counts[
    species_counts >= MIN_SPECIES_N
  ]
)

dat_cc$Species_pool <- ifelse(
  !is.na(dat_cc$Species_raw) &
    dat_cc$Species_raw %in% retained_species,
  dat_cc$Species_raw,
  "Other"
)

dat_cc$Species_pool <- factor(
  dat_cc$Species_pool
)

if (!PREFERRED_SPECIES_REFERENCE %in% levels(dat_cc$Species_pool)) {

  stop(
    "\nThe requested species reference \"",
    PREFERRED_SPECIES_REFERENCE,
    "\" is not present in Species_pool after applying MIN_SPECIES_N = ",
    MIN_SPECIES_N,
    ".\n\nRetained species are:\n",
    paste(sort(levels(dat_cc$Species_pool)), collapse = "\n"),
    "\n\nDo not silently substitute another species reference. ",
    "Either lower MIN_SPECIES_N or explicitly choose a different reference."
  )
}

species_reference <- PREFERRED_SPECIES_REFERENCE

dat_cc$Species_pool <- relevel(
  dat_cc$Species_pool,
  ref = species_reference
)

cat(
  "\nRetained species: ",
  length(retained_species),
  "\n",
  sep = ""
)

species_reference_n <- sum(
  dat_cc$Species_pool == species_reference,
  na.rm = TRUE
)

cat(
  "Species reference: ",
  species_reference,
  " (n = ",
  species_reference_n,
  ")\n",
  sep = ""
)


############################
# 10. YEAR CENTERING
############################

year_center <- mean(
  dat_cc$Year_numeric,
  na.rm = TRUE
)

dat_cc$Year_centered <-
  dat_cc$Year_numeric -
  year_center


############################
# 11. PARSE ALL ARGs
############################

cat(
  "\n",
  paste(rep("=", 72), collapse = ""),
  "\nPARSING ARG LISTS\n",
  paste(rep("=", 72), collapse = ""),
  "\n",
  sep = ""
)

arg_lists <- lapply(
  dat_cc$ARG_list,
  parse_arg_list
)

all_args <- sort(
  unique(
    unlist(
      arg_lists,
      use.names = FALSE
    )
  )
)

cat(
  "Unique ARG labels detected: ",
  length(all_args),
  "\n",
  sep = ""
)


############################
# 12. BUILD ARG MATRIX
############################

arg_matrix <- matrix(
  0L,
  nrow = nrow(dat_cc),
  ncol = length(all_args),
  dimnames = list(
    NULL,
    all_args
  )
)

for (i in seq_along(arg_lists)) {

  if (length(arg_lists[[i]]) == 0) {
    next
  }

  idx <- match(
    arg_lists[[i]],
    all_args
  )

  idx <- idx[
    !is.na(idx)
  ]

  if (length(idx) > 0) {
    arg_matrix[i, idx] <- 1L
  }
}


############################
# 13. ARG PREVALENCE
############################

arg_positive <- colSums(
  arg_matrix
)

arg_negative <- nrow(arg_matrix) -
  arg_positive

arg_prevalence <- data.frame(

  ARG = all_args,

  Positive_n = as.integer(
    arg_positive
  ),

  Negative_n = as.integer(
    arg_negative
  ),

  Total_n = nrow(dat_cc),

  Prevalence_percent =
    100 *
    arg_positive /
    nrow(dat_cc),

  Eligible =
    arg_positive >= MIN_ARG_POSITIVE &
    arg_negative >= MIN_ARG_NEGATIVE,

  stringsAsFactors = FALSE
)

eligible_args <- arg_prevalence$ARG[
  arg_prevalence$Eligible
]

cat(
  "Eligible ARGs: ",
  length(eligible_args),
  "\n",
  sep = ""
)

# Eligibility is determined from the current input dataset.
# Do not hard-code the previous diagnostic count because a changed workbook,
# cohort, or ARG list can legitimately alter the number of eligible ARGs.


############################
# 14. ELIGIBLE ARG MATRIX
############################

arg_matrix_eligible <-
  arg_matrix[
    ,
    eligible_args,
    drop = FALSE
  ]


############################
# 15. MODEL SPECIFICATIONS
############################

model_specs <- list(

  Source_only = list(
    label = "Source only",
    formula_rhs = "Source"
  ),

  Source_year = list(
    label = "Source + Year",
    formula_rhs = "Source + Year_centered"
  ),

  Source_species_year = list(
    label = "Source + Species + Year",
    formula_rhs =
      "Source + Species_pool + Year_centered"
  )

)

PRIMARY_MODEL <- "Source_species_year"


############################
# 16. FIT CONTROL
############################

MAIN_CONTROL <- logistf.control(
  maxit = 500,
  maxhs = 0,
  maxstep = 5,
  lconv = 1e-05,
  gconv = 1e-05,
  xconv = 1e-05,
  collapse = TRUE,
  fit = "NR"
)

PROFILE_CONTROL <- logistpl.control(
  maxit = 100,
  maxhs = 0,
  maxstep = 5,
  lconv = 1e-05,
  xconv = 1e-05,
  ortho = FALSE,
  pr = FALSE
)


############################
# 17. MAIN FIT FUNCTION
############################

fit_one_model <- function(
    arg_name,
    model_name,
    data,
    control = MAIN_CONTROL
) {

  outcome <- paste0(
    ".ARG_",
    make.names(arg_name)
  )

  model_data <- as.data.frame(data, stringsAsFactors = FALSE)

  model_data[[outcome]] <-
    as.integer(
      arg_matrix_eligible[, arg_name]
    )

  rhs <- model_specs[[
    model_name
  ]]$formula_rhs

  formula_obj <- as.formula(
    paste(
      outcome,
      "~",
      rhs
    )
  )

  rank_info <- get_model_matrix_rank(
    formula_obj,
    model_data
  )

  fit_wrap <- safe_warnings(

    logistf(
      formula = formula_obj,
      data = model_data,
      pl = FALSE,
      firth = TRUE,
      control = control,
      model = TRUE
    )

  )

  fit <- fit_wrap$value

  if (is_fit_error(fit)) {

    return(
      list(
        fit = NULL,
        formula = formula_obj,
        rank_info = rank_info,
        warnings = fit_wrap$warnings,
        error = fit$error
      )
    )
  }

  conv_info <- check_fit_convergence(
    fit,
    control
  )

  coef_vec <- coef(fit)

  finite_coef <- all(
    is.finite(coef_vec)
  )

  numerical_ok <-
    rank_info$full_rank &&
    finite_coef &&
    isTRUE(conv_info$converged)

  list(
    fit = fit,
    formula = formula_obj,
    rank_info = rank_info,
    warnings = fit_wrap$warnings,
    error = NA_character_,
    convergence = conv_info,
    finite_coef = finite_coef,
    numerical_ok = numerical_ok
  )
}


############################
# 18. SOURCE SPARSITY
############################

source_sparsity_for_arg <- function(
    arg_name,
    data,
    arg_vector
) {

  outcome <- arg_vector

  source_split <- split(
    outcome,
    data$Source
  )

  rows <- lapply(
    names(source_split),
    function(src) {

      y <- source_split[[src]]

      n_total <- length(y)
      n_positive <- sum(
        y == 1,
        na.rm = TRUE
      )

      n_negative <- sum(
        y == 0,
        na.rm = TRUE
      )

      data.frame(

        ARG = arg_name,

        Source = src,

        N = n_total,

        Positive_n = n_positive,

        Negative_n = n_negative,

        Prevalence_percent =
          ifelse(
            n_total > 0,
            100 * n_positive / n_total,
            NA_real_
          ),

        Zero_positive =
          n_positive == 0,

        Zero_negative =
          n_negative == 0,

        Small_source_n =
          n_total < SMALL_SOURCE_N,

        Small_positive_n =
          n_positive < SMALL_EVENT_N,

        Small_negative_n =
          n_negative < SMALL_NONEVENT_N,

        Sparse_flag =
          n_total < SMALL_SOURCE_N |
          n_positive < SMALL_EVENT_N |
          n_negative < SMALL_NONEVENT_N,

        stringsAsFactors = FALSE
      )
    }
  )

  bind_rows(rows)
}


############################
# 19. STORAGE OBJECTS
############################

coefficient_results <- list()

model_results <- list()

global_results <- list()

source_sparsity_results <- list()

warning_results <- list()

profile_results <- list()

optimizer_results <- list()

source_contingency_results <- list()


############################
# 20. MAIN ELIGIBLE-ARG × 3 ANALYSIS
############################

cat(
  "\n",
  paste(rep("=", 72), collapse = ""),
  "\nRUNNING FULL FIRTH ANALYSIS\n",
  paste(rep("=", 72), collapse = ""),
  "\n",
  sep = ""
)

total_models <-
  length(eligible_args) *
  length(model_specs)

model_counter <- 0L


for (arg_name in eligible_args) {

  arg_idx <- match(
    arg_name,
    colnames(arg_matrix_eligible)
  )

  y <- as.integer(
    arg_matrix_eligible[, arg_idx]
  )

  data_arg <- as.data.frame(dat_cc, stringsAsFactors = FALSE)

  data_arg$.ARG_OUTCOME <- y

  for (model_name in names(model_specs)) {

    model_counter <- model_counter + 1L

    cat(
      "\rModel ",
      model_counter,
      " / ",
      total_models,
      ": ",
      arg_name,
      " | ",
      model_name,
      "      ",
      sep = ""
    )

    rhs <- model_specs[[
      model_name
    ]]$formula_rhs

    formula_obj <- as.formula(
      paste(
        ".ARG_OUTCOME ~",
        rhs
      )
    )

    rank_info <- get_model_matrix_rank(
      formula_obj,
      data_arg
    )

    fit_wrap <- safe_warnings(

      logistf(
        formula = formula_obj,
        data = data_arg,
        pl = FALSE,
        firth = TRUE,
        control = MAIN_CONTROL,
        model = TRUE
      )

    )

    fit <- fit_wrap$value

    if (is_fit_error(fit)) {

      model_results[[length(model_results) + 1L]] <-
        data.frame(

          ARG = arg_name,
          Model = model_name,
          Model_label =
            model_specs[[model_name]]$label,

          N = nrow(data_arg),

          Positive_n = sum(y == 1),
          Negative_n = sum(y == 0),

          Design_rank =
            rank_info$rank,

          Design_columns =
            rank_info$columns,

          Full_rank =
            rank_info$full_rank,

          Fit_returned = FALSE,

          Numerical_status = "FIT_ERROR",

          Converged = FALSE,

          Lconv = NA_real_,
          Gconv = NA_real_,
          Xconv = NA_real_,

          Iterations = NA_real_,

          Warning_count =
            length(fit_wrap$warnings),

          Warning_text =
            paste(
              fit_wrap$warnings,
              collapse = " | "
            ),

          Error_text =
            fit$error,

          stringsAsFactors = FALSE
        )

      warning_results[[length(warning_results) + 1L]] <-
        data.frame(

          ARG = arg_name,
          Model = model_name,
          Warning_type = "Fit_error",
          Warning_text = fit$error,

          stringsAsFactors = FALSE
        )

      next
    }

    conv_info <- check_fit_convergence(
      fit,
      MAIN_CONTROL
    )

    coef_vec <- coef(fit)

    coef_names <- names(
      coef_vec
    )

    finite_coef <- all(
      is.finite(coef_vec)
    )

    numerical_status <- if (
      rank_info$full_rank &&
        finite_coef &&
        isTRUE(conv_info$converged)
    ) {
      "NUMERICALLY_STABLE"
    } else if (
      !rank_info$full_rank
    ) {
      "RANK_DEFICIENT"
    } else if (
      !finite_coef
    ) {
      "NONFINITE_COEFFICIENT"
    } else {
      "CONVERGENCE_WARNING"
    }

    model_results[[length(model_results) + 1L]] <-
      data.frame(

        ARG = arg_name,

        Model = model_name,

        Model_label =
          model_specs[[model_name]]$label,

        N = nrow(data_arg),

        Positive_n =
          sum(y == 1),

        Negative_n =
          sum(y == 0),

        Design_rank =
          rank_info$rank,

        Design_columns =
          rank_info$columns,

        Full_rank =
          rank_info$full_rank,

        Fit_returned = TRUE,

        Numerical_status =
          numerical_status,

        Converged =
          conv_info$converged,

        Lconv =
          conv_info$lconv_value,

        Gconv =
          conv_info$gconv_value,

        Xconv =
          conv_info$xconv_value,

        Iterations =
          ifelse(
            !is.null(fit$iter),
            fit$iter,
            NA_real_
          ),

        Warning_count =
          length(fit_wrap$warnings),

        Warning_text =
          paste(
            fit_wrap$warnings,
            collapse = " | "
          ),

        Error_text = NA_character_,

        stringsAsFactors = FALSE
      )


    ##########################
    # COEFFICIENT TABLE
    ##########################

    se_vec <- tryCatch(
      sqrt(
        diag(
          vcov(fit)
        )
      ),
      error = function(e) {
        rep(
          NA_real_,
          length(coef_vec)
        )
      }
    )

    p_vec <- tryCatch(
      fit$prob,
      error = function(e) {
        rep(
          NA_real_,
          length(coef_vec)
        )
      }
    )

    ci_low <- tryCatch(
      fit$ci.lower,
      error = function(e) {
        rep(
          NA_real_,
          length(coef_vec)
        )
      }
    )

    ci_high <- tryCatch(
      fit$ci.upper,
      error = function(e) {
        rep(
          NA_real_,
          length(coef_vec)
        )
      }
    )

    coef_df <- data.frame(

      ARG = arg_name,

      Model = model_name,

      Term = coef_names,

      Estimate = as.numeric(
        coef_vec
      ),

      SE = as.numeric(
        se_vec
      ),

      OR = safe_or(
        coef_vec
      ),

      CI_low = safe_or(
        ci_low
      ),

      CI_high = safe_or(
        ci_high
      ),

      P_value = as.numeric(
        p_vec
      ),

      CI_method = "Wald",

      stringsAsFactors = FALSE
    )

    coefficient_results[[
      length(coefficient_results) + 1L
    ]] <- coef_df


    ##########################
    # WARNINGS
    ##########################

    if (length(fit_wrap$warnings) > 0) {

      warning_results[[
        length(warning_results) + 1L
      ]] <-
        data.frame(

          ARG = arg_name,

          Model = model_name,

          Warning_type =
            "Model_warning",

          Warning_text =
            paste(
              fit_wrap$warnings,
              collapse = " | "
            ),

          stringsAsFactors = FALSE
        )
    }


    ##########################
    # GLOBAL SOURCE TEST
    ##########################

    global_test <- safe_warnings(

      anova(
        fit,
        formula = "Source"
      )

    )

    if (
      !is_fit_error(
        global_test$value
      )
    ) {

      gt <- global_test$value

      chisq_value <- tryCatch(
        as.numeric(
          gt$chisq[1]
        ),
        error = function(e) NA_real_
      )

      df_value <- tryCatch(
        as.numeric(
          gt$df[1]
        ),
        error = function(e) NA_real_
      )

      p_value <- tryCatch(
        as.numeric(
          gt$pval[1]
        ),
        error = function(e) NA_real_
      )

      global_results[[
        length(global_results) + 1L
      ]] <-
        data.frame(

          ARG = arg_name,

          Model = model_name,

          Global_Source_ChiSq =
            chisq_value,

          Global_Source_df =
            df_value,

          Global_Source_P =
            p_value,

          Global_Source_Test =
            "Penalized likelihood-ratio test",

          stringsAsFactors = FALSE
        )

    } else {

      global_results[[
        length(global_results) + 1L
      ]] <-
        data.frame(

          ARG = arg_name,

          Model = model_name,

          Global_Source_ChiSq =
            NA_real_,

          Global_Source_df =
            NA_real_,

          Global_Source_P =
            NA_real_,

          Global_Source_Test =
            paste(
              "ERROR:",
              global_test$value$error
            ),

          stringsAsFactors = FALSE
        )
    }


    ##########################
    # SOURCE SPARSITY
    ##########################

    source_sparsity_results[[
      length(source_sparsity_results) + 1L
    ]] <-
      source_sparsity_for_arg(
        arg_name = arg_name,
        data = data_arg,
        arg_vector = y
      )
  }
}

cat("\n\nFull Firth analysis completed.\n")


############################
# 21. COMBINE RESULTS
############################

coefficients_all <-
  bind_rows(
    coefficient_results
  )

model_summary <-
  bind_rows(
    model_results
  )

global_source <-
  bind_rows(
    global_results
  )

source_sparsity <-
  bind_rows(
    source_sparsity_results
  )

warnings_all <- if (
  length(warning_results) > 0
) {

  bind_rows(
    warning_results
  )

} else {

  data.frame(
    ARG = character(),
    Model = character(),
    Warning_type = character(),
    Warning_text = character(),
    stringsAsFactors = FALSE
  )
}


############################
# 22. GLOBAL SOURCE FDR
############################

global_source <- global_source %>%

  group_by(Model) %>%

  mutate(

    Global_Source_Q =
      p.adjust(
        Global_Source_P,
        method = "BH"
      )

  ) %>%

  ungroup()


############################
# 23. SOURCE COEFFICIENT TABLE
############################

source_coefficients <-
  coefficients_all %>%

  filter(
    Model == PRIMARY_MODEL,
    grepl(
      "^Source",
      Term
    )
  )


############################
# 24. PAIRWISE FDR
############################

source_coefficients <-
  source_coefficients %>%

  mutate(

    Pairwise_Q =
      p.adjust(
        P_value,
        method = "BH"
      )

  )


############################
# 25. SOURCE TERM CLEANING
############################

source_coefficients$Source_comparison <-
  sub(
    "^Source",
    "",
    source_coefficients$Term
  )

source_coefficients$Source_comparison <-
  gsub(
    "`",
    "",
    source_coefficients$Source_comparison
  )


############################
# 26. SPARSITY JOIN
############################

source_coefficients <-
  source_coefficients %>%

  left_join(

    source_sparsity %>%

      filter(
        ARG %in% eligible_args
      ) %>%

      select(
        ARG,
        Source,
        N,
        Positive_n,
        Negative_n,
        Sparse_flag
      ),

    by = c(
      "ARG" = "ARG",
      "Source_comparison" = "Source"
    )

  )


############################
# 27. WIDE-CI FLAG
############################

source_coefficients <- source_coefficients %>%

  mutate(

    CI_ratio = ifelse(
      is.finite(CI_low) &
        is.finite(CI_high) &
        CI_low > 0 &
        CI_high > 0,
      CI_high / CI_low,
      NA_real_
    ),

    Wide_CI =
      !is.na(CI_ratio) &
      CI_ratio > WIDE_CI_FACTOR

  )


############################
# 28. PRIMARY MODEL STATUS
############################

primary_model_summary <-
  model_summary %>%

  filter(
    Model == PRIMARY_MODEL
  )

primary_global <-
  global_source %>%

  filter(
    Model == PRIMARY_MODEL
  )


############################
# 29. PRIMARY ARG-LEVEL DIAGNOSTIC FLAGS
############################

profile_status_placeholder <- data.frame(

  ARG = eligible_args,

  Profile_Status =
    ifelse(
      RUN_PROFILE_DIAGNOSTICS,
      "PENDING",
      "NOT_RUN"
    ),

  Profile_Warning_Count = 0L,

  Profile_Warning_Text = NA_character_,

  Profile_CI_Nonfinite = FALSE,

  stringsAsFactors = FALSE
)

primary_sparse_summary <-
  source_sparsity %>%

  group_by(ARG) %>%

  summarise(

    Source_levels =
      n(),

    Sparse_source_levels =
      sum(
        Sparse_flag,
        na.rm = TRUE
      ),

    Zero_positive_source_levels =
      sum(
        Zero_positive,
        na.rm = TRUE
      ),

    Zero_negative_source_levels =
      sum(
        Zero_negative,
        na.rm = TRUE
      ),

    Minimum_source_n =
      min(
        N,
        na.rm = TRUE
      ),

    Minimum_positive_n =
      min(
        Positive_n,
        na.rm = TRUE
      ),

    Minimum_negative_n =
      min(
        Negative_n,
        na.rm = TRUE
      ),

    .groups = "drop"

  )


primary_diagnostics <-
  primary_model_summary %>%

  select(
    ARG,
    N,
    Positive_n,
    Negative_n,
    Design_rank,
    Design_columns,
    Full_rank,
    Fit_returned,
    Numerical_status,
    Converged,
    Lconv,
    Gconv,
    Xconv,
    Iterations,
    Warning_count
  ) %>%

  left_join(
    primary_sparse_summary,
    by = "ARG"
  ) %>%

  left_join(
    profile_status_placeholder,
    by = "ARG"
  ) %>%

  left_join(
    primary_global %>%
      select(
        ARG,
        Global_Source_P,
        Global_Source_Q
      ),
    by = "ARG"
  )


############################
# 30. PROFILE-LIKELIHOOD DIAGNOSTICS
############################

if (RUN_PROFILE_DIAGNOSTICS) {

  cat(
    "\n",
    paste(rep("=", 72), collapse = ""),
    "\nRUNNING PROFILE-LIKELIHOOD DIAGNOSTICS\n",
    paste(rep("=", 72), collapse = ""),
    "\n",
    sep = ""
  )

  profile_counter <- 0L

  for (arg_name in eligible_args) {

    profile_counter <- profile_counter + 1L

    cat(
      "\rProfile ",
      profile_counter,
      " / ",
      length(eligible_args),
      ": ",
      arg_name,
      "      ",
      sep = ""
    )

    y <- as.integer(
      arg_matrix_eligible[
        ,
        arg_name
      ]
    )

    profile_data <- dat_cc

    profile_data$.ARG_OUTCOME <- y

    formula_obj <- as.formula(
      ".ARG_OUTCOME ~ Source + Species_pool + Year_centered"
    )

    # First obtain the ordinary Firth fit so that the coefficient
    # positions of Source are known.
    base_wrap <- safe_warnings(

      logistf(
        formula = formula_obj,
        data = profile_data,
        pl = FALSE,
        firth = TRUE,
        control = MAIN_CONTROL,
        model = TRUE
      )

    )

    if (
      is_fit_error(
        base_wrap$value
      )
    ) {

      profile_results[[
        length(profile_results) + 1L
      ]] <-
        data.frame(

          ARG = arg_name,

          Profile_Model = PRIMARY_MODEL,

          Term = NA_character_,

          Profile_CI_Low = NA_real_,

          Profile_CI_High = NA_real_,

          Profile_CI_Available = FALSE,

          Profile_Status = "BASE_FIT_ERROR",

          Profile_Warning_Text =
            base_wrap$value$error,

          stringsAsFactors = FALSE
        )

      next
    }

    base_fit <- base_wrap$value

    source_idx <- which(
      grepl(
        "^Source",
        names(
          coef(base_fit)
        )
      )
    )

    if (length(source_idx) == 0) {

      profile_results[[
        length(profile_results) + 1L
      ]] <-
        data.frame(

          ARG = arg_name,

          Profile_Model = PRIMARY_MODEL,

          Term = NA_character_,

          Profile_CI_Low = NA_real_,

          Profile_CI_High = NA_real_,

          Profile_CI_Available = FALSE,

          Profile_Status = "NO_SOURCE_COEFFICIENTS",

          Profile_Warning_Text =
            NA_character_,

          stringsAsFactors = FALSE
        )

      next
    }


    ########################
    # PROFILE FIT
    ########################

    profile_wrap <- safe_warnings(

      logistf(
        formula = formula_obj,
        data = profile_data,
        pl = TRUE,
        plconf = source_idx,
        firth = TRUE,
        control = MAIN_CONTROL,
        plcontrol = PROFILE_CONTROL,
        model = TRUE
      )

    )

    pf <- profile_wrap$value

    if (
      is_fit_error(pf)
    ) {

      profile_results[[
        length(profile_results) + 1L
      ]] <-
        data.frame(

          ARG = arg_name,

          Profile_Model = PRIMARY_MODEL,

          Term = names(
            coef(base_fit)
          )[source_idx],

          Profile_CI_Low = NA_real_,

          Profile_CI_High = NA_real_,

          Profile_CI_Available = FALSE,

          Profile_Status = "PROFILE_FIT_ERROR",

          Profile_Warning_Text =
            pf$error,

          stringsAsFactors = FALSE
        )

      next
    }


    profile_warning_text <-
      paste(
        profile_wrap$warnings,
        collapse = " | "
      )

    profile_warning_count <-
      length(
        profile_wrap$warnings
      )

    pf_low <- tryCatch(
      pf$ci.lower,
      error = function(e) {
        rep(
          NA_real_,
          length(
            coef(pf)
          )
        )
      }
    )

    pf_high <- tryCatch(
      pf$ci.upper,
      error = function(e) {
        rep(
          NA_real_,
          length(
            coef(pf)
          )
        )
      }
    )

    source_names <-
      names(
        coef(pf)
      )[source_idx]

    source_low <-
      pf_low[source_idx]

    source_high <-
      pf_high[source_idx]

    available <-
      is.finite(source_low) &
      is.finite(source_high)

    status <- if (
      profile_warning_count == 0 &
        all(available)
    ) {

      "PROFILE_OK"

    } else if (
      all(available)
    ) {

      "PROFILE_WARNING_BUT_CI_AVAILABLE"

    } else {

      "PROFILE_CI_INCOMPLETE"
    }


    profile_results[[
      length(profile_results) + 1L
    ]] <-
      data.frame(

        ARG = arg_name,

        Profile_Model = PRIMARY_MODEL,

        Term = source_names,

        Profile_CI_Low =
          safe_or(
            source_low
          ),

        Profile_CI_High =
          safe_or(
            source_high
          ),

        Profile_CI_Available =
          available,

        Profile_Status =
          status,

        Profile_Warning_Count =
          profile_warning_count,

        Profile_Warning_Text =
          profile_warning_text,

        stringsAsFactors = FALSE
      )
  }

  cat("\n\nProfile diagnostics completed.\n")
}

profile_all <-
  if (length(profile_results) > 0) {

    bind_rows(
      profile_results
    )

  } else {

    data.frame(
      ARG = character(),
      Profile_Model = character(),
      Term = character(),
      Profile_CI_Low = numeric(),
      Profile_CI_High = numeric(),
      Profile_CI_Available = logical(),
      Profile_Status = character(),
      Profile_Warning_Count = integer(),
      Profile_Warning_Text = character(),
      stringsAsFactors = FALSE
    )
  }


############################
# 31. UPDATE PROFILE STATUS
############################

if (nrow(profile_all) > 0) {

  profile_arg_summary <-
    profile_all %>%

    group_by(ARG) %>%

    summarise(

      Profile_Status =
        if (
          all(
            Profile_Status == "PROFILE_OK"
          )
        ) {

          "PROFILE_OK"

        } else if (
          any(
            Profile_Status ==
              "PROFILE_CI_INCOMPLETE"
          )
        ) {

          "PROFILE_CI_INCOMPLETE"

        } else {

          "PROFILE_WARNING"
        },

      Profile_Warning_Count =
        sum(
          Profile_Warning_Count,
          na.rm = TRUE
        ),

      Profile_CI_Nonfinite =
        any(
          !Profile_CI_Available
        ),

      Profile_Warning_Text =
        paste(
          unique(
            Profile_Warning_Text[
              !is.na(
                Profile_Warning_Text
              ) &
                nzchar(
                  Profile_Warning_Text
                )
            ]
          ),
          collapse = " | "
        ),

      .groups = "drop"
    )

  primary_diagnostics <-
    primary_diagnostics %>%

    select(
      -Profile_Status,
      -Profile_Warning_Count,
      -Profile_Warning_Text,
      -Profile_CI_Nonfinite
    ) %>%

    left_join(
      profile_arg_summary,
      by = "ARG"
    )

} else {

  primary_diagnostics$Profile_Status <-
    ifelse(
      RUN_PROFILE_DIAGNOSTICS,
      "NO_PROFILE_RESULTS",
      "NOT_RUN"
    )

  primary_diagnostics$Profile_Warning_Count <- NA_integer_

  primary_diagnostics$Profile_CI_Nonfinite <- NA
}


############################
# 32. FINAL ARG-LEVEL FLAGS
############################

primary_diagnostics <-
  primary_diagnostics %>%

  mutate(

    Numerical_problem =
      !Fit_returned |
      !Full_rank |
      !Converged |
      Numerical_status !=
      "NUMERICALLY_STABLE",

    Sparse_data_problem =
      Sparse_source_levels > 0,

    Profile_problem =
      !is.na(Profile_Status) &
      !Profile_Status %in% c(
        "PROFILE_OK",
        "NOT_RUN"
      ),

    Overall_flag = case_when(

      Numerical_problem ~
        "NUMERICAL_PROBLEM",

      Profile_problem &
        Sparse_data_problem ~
        "PROFILE_AND_SPARSE_CAUTION",

      Profile_problem ~
        "PROFILE_CAUTION",

      Sparse_data_problem ~
        "SPARSE_SOURCE_CAUTION",

      TRUE ~
        "NO_NUMERICAL_OR_PROFILE_FLAG"
    )
  )


############################
# 33. OPTIMIZER SENSITIVITY
############################

if (RUN_OPTIMIZER_SENSITIVITY) {

  cat(
    "\n",
    paste(rep("=", 72), collapse = ""),
    "\nRUNNING OPTIMIZER SENSITIVITY\n",
    paste(rep("=", 72), collapse = ""),
    "\n",
    sep = ""
  )

  optimizer_specs <- list(

    M1_default = logistf.control(
      maxit = 500,
      maxhs = 0,
      maxstep = 5,
      lconv = 1e-05,
      gconv = 1e-05,
      xconv = 1e-05,
      collapse = TRUE,
      fit = "NR"
    ),

    M2_long = logistf.control(
      maxit = 5000,
      maxhs = 0,
      maxstep = 5,
      lconv = 1e-05,
      gconv = 1e-05,
      xconv = 1e-05,
      collapse = TRUE,
      fit = "NR"
    ),

    M3_small_step = logistf.control(
      maxit = 500,
      maxhs = 0,
      maxstep = 1,
      lconv = 1e-05,
      gconv = 1e-05,
      xconv = 1e-05,
      collapse = TRUE,
      fit = "NR"
    )
  )

  optimizer_coefficients <- list()

  optimizer_summary <- list()

  opt_counter <- 0L

  for (arg_name in eligible_args) {

    y <- as.integer(
      arg_matrix_eligible[
        ,
        arg_name
      ]
    )

    opt_data <- dat_cc

    opt_data$.ARG_OUTCOME <- y

    formula_obj <- as.formula(
      ".ARG_OUTCOME ~ Source + Species_pool + Year_centered"
    )

    for (opt_name in names(optimizer_specs)) {

      opt_counter <- opt_counter + 1L

      cat(
        "\rOptimizer fit ",
        opt_counter,
        " / ",
        length(eligible_args) *
          length(optimizer_specs),
        ": ",
        arg_name,
        " | ",
        opt_name,
        "      ",
        sep = ""
      )

      opt_wrap <- safe_warnings(

        logistf(
          formula = formula_obj,
          data = opt_data,
          pl = FALSE,
          firth = TRUE,
          control = optimizer_specs[[opt_name]],
          model = TRUE
        )

      )

      if (
        is_fit_error(
          opt_wrap$value
        )
      ) {

        optimizer_summary[[
          length(optimizer_summary) + 1L
        ]] <-
          data.frame(

            ARG = arg_name,
            Optimizer = opt_name,
            Fit_returned = FALSE,
            Converged = FALSE,
            Warning_count =
              length(
                opt_wrap$warnings
              ),
            Error_text =
              opt_wrap$value$error,
            stringsAsFactors = FALSE
          )

        next
      }

      opt_fit <- opt_wrap$value

      conv_info <- check_fit_convergence(
        opt_fit,
        optimizer_specs[[opt_name]]
      )

      optimizer_summary[[
        length(optimizer_summary) + 1L
      ]] <-
        data.frame(

          ARG = arg_name,
          Optimizer = opt_name,
          Fit_returned = TRUE,
          Converged =
            conv_info$converged,
          Warning_count =
            length(
              opt_wrap$warnings
            ),
          Error_text = NA_character_,
          stringsAsFactors = FALSE
        )

      source_names <- names(
        coef(opt_fit)
      )

      source_idx <- grep(
        "^Source",
        source_names
      )

      if (length(source_idx) > 0) {

        optimizer_coefficients[[
          length(
            optimizer_coefficients
          ) + 1L
        ]] <-
          data.frame(

            ARG = arg_name,

            Optimizer = opt_name,

            Term =
              source_names[
                source_idx
              ],

            Estimate =
              as.numeric(
                coef(opt_fit)[
                  source_idx
                ]
              ),

            OR =
              safe_or(
                coef(opt_fit)[
                  source_idx
                ]
              ),

            stringsAsFactors = FALSE
          )
      }
    }
  }

  optimizer_summary_all <-
    bind_rows(
      optimizer_summary
    )

  optimizer_coefficients_all <-
    bind_rows(
      optimizer_coefficients
    )

  # Compare every non-default optimizer against default.
  if (
    nrow(
      optimizer_coefficients_all
    ) > 0
  ) {

    default_opt <-
      optimizer_coefficients_all %>%

      filter(
        Optimizer == "M1_default"
      ) %>%

      select(
        ARG,
        Term,
        Default_Estimate = Estimate,
        Default_OR = OR
      )

    optimizer_results <-
      optimizer_coefficients_all %>%

      left_join(
        default_opt,
        by = c(
          "ARG",
          "Term"
        )
      ) %>%

      mutate(

        Abs_Estimate_Difference =
          abs(
            Estimate -
              Default_Estimate
          ),

        Abs_OR_Difference =
          abs(
            OR -
              Default_OR
          ),

        Relative_OR_Difference =
          ifelse(
            is.finite(
              Default_OR
            ) &
              Default_OR != 0,

            abs(
              OR -
                Default_OR
            ) /
              abs(
                Default_OR
              ),

            NA_real_
          ),

        Optimizer_Matches_Default =
          is.finite(
            Abs_Estimate_Difference
          ) &
          Abs_Estimate_Difference <
          1e-08
      )

  } else {

    optimizer_results <-
      data.frame()
  }

} else {

  optimizer_summary_all <-
    data.frame()

  optimizer_coefficients_all <-
    data.frame()

  optimizer_results <-
    data.frame()
}


############################
# 34. SOURCE × SPECIES STRUCTURE
############################

source_species_table <-
  as.data.frame(
    table(
      dat_cc$Source,
      dat_cc$Species_pool
    )
  )

names(source_species_table) <-
  c(
    "Source",
    "Species",
    "N"
  )

species_multi_source <-
  source_species_table %>%

  filter(
    N > 0
  ) %>%

  group_by(
    Species
  ) %>%

  summarise(
    Number_of_sources =
      n(),
    Total_n =
      sum(N),
    .groups = "drop"
  ) %>%

  mutate(
    Multiple_sources =
      Number_of_sources >= 2
  )


############################
# 35. SOURCE SAMPLE SIZES
############################

source_sample_sizes <-
  dat_cc %>%

  count(
    Source,
    name = "N"
  ) %>%

  arrange(
    desc(N)
  )


############################
# 36. SOURCE CONTINGENCY DIAGNOSTIC
############################

source_contingency <-
  source_sparsity %>%

  group_by(
    Source
  ) %>%

  summarise(

    ARGs_evaluated =
      n_distinct(ARG),

    ARGs_with_zero_positive =
      sum(
        Zero_positive,
        na.rm = TRUE
      ),

    ARGs_with_zero_negative =
      sum(
        Zero_negative,
        na.rm = TRUE
      ),

    ARGs_with_small_positive_n =
      sum(
        Small_positive_n,
        na.rm = TRUE
      ),

    ARGs_with_small_negative_n =
      sum(
        Small_negative_n,
        na.rm = TRUE
      ),

    .groups = "drop"
  )


############################
# 37. PRIMARY RESULTS
############################

primary_results <-
  source_coefficients %>%

  select(

    ARG,

    Source = Source_comparison,

    N,

    Positive_n,

    Negative_n,

    Estimate,

    SE,

    OR,

    CI_low,

    CI_high,

    P_value,

    Pairwise_Q,

    Sparse_flag,

    Wide_CI,

    CI_method
  ) %>%

  arrange(
    Pairwise_Q,
    P_value
  )


############################
# 38. PRIMARY GLOBAL RESULTS
############################

primary_global_results <-
  primary_global %>%

  left_join(
    primary_diagnostics %>%
      select(
        ARG,
        Overall_flag
      ),
    by = "ARG"
  ) %>%

  arrange(
    Global_Source_Q,
    Global_Source_P
  )


############################
# 39. ARG-LEVEL SUMMARY
############################

arg_level_summary <-
  arg_prevalence %>%

  filter(
    ARG %in% eligible_args
  ) %>%

  left_join(
    primary_global_results %>%
      select(
        ARG,
        Global_Source_ChiSq,
        Global_Source_df,
        Global_Source_P,
        Global_Source_Q,
        Overall_flag
      ),
    by = "ARG"
  ) %>%

  left_join(
    primary_diagnostics %>%
      select(
        ARG,
        Numerical_problem,
        Sparse_data_problem,
        Profile_problem,
        Profile_Status,
        Sparse_source_levels,
        Zero_positive_source_levels,
        Minimum_source_n,
        Minimum_positive_n,
        Minimum_negative_n
      ),
    by = "ARG"
  )


############################
# 40. ALL-MODEL GLOBAL RESULTS
############################

global_all_models <- global_source %>%

  arrange(
    Model,
    Global_Source_Q,
    Global_Source_P
  )


############################
# 41. ALL-MODEL SOURCE COEFFICIENTS
############################

all_source_coefficients <-
  coefficients_all %>%

  filter(
    grepl(
      "^Source",
      Term
    )
  ) %>%

  mutate(

    Source_comparison =
      gsub(
        "`",
        "",
        sub(
          "^Source",
          "",
          Term
        )
      )

  ) %>%

  group_by(
    Model
  ) %>%

  mutate(

    Pairwise_Q =
      p.adjust(
        P_value,
        method = "BH"
      )

  ) %>%

  ungroup()


############################
# 42. PRIMARY FOREST DATA
############################

forest_data <-
  primary_results %>%

  filter(
    is.finite(Pairwise_Q)
  ) %>%

  arrange(
    Pairwise_Q,
    P_value
  ) %>%

  slice_head(
    n = TOP_FOREST_N
  ) %>%

  mutate(

    Label =
      paste(
        ARG,
        Source,
        sep = " — "
      ),

    Label = factor(
      Label,
      levels = rev(unique(Label[order(log2(OR), na.last = TRUE)]))
    )

  )


############################
# 43. FIGURE 1
# GLOBAL SOURCE ASSOCIATION
############################

# One row per ARG is required for this plot. Build the plotting table
# explicitly rather than relying on fct_reorder() to reconcile duplicates.
global_plot_data <-
  primary_global_results %>%
  select(ARG, Global_Source_Q, Global_Source_P) %>%
  group_by(ARG) %>%
  summarise(
    Global_Source_Q = suppressWarnings(min(Global_Source_Q, na.rm = TRUE)),
    Global_Source_P = suppressWarnings(min(Global_Source_P, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  mutate(
    Global_Source_Q = ifelse(is.infinite(Global_Source_Q), NA_real_, Global_Source_Q),
    neglog10_q = safe_log10_p(Global_Source_Q)
  ) %>%
  filter(!is.na(ARG))

if (anyDuplicated(global_plot_data$ARG)) {
  stop("Internal plotting error: Figure 1 still contains duplicate ARG labels.")
}

if (nrow(global_plot_data) > 0) {

  global_plot_data <- global_plot_data %>%
    mutate(
      ARG = factor(
        ARG,
        levels = ARG[
          order(
            ifelse(
              is.na(neglog10_q),
              -Inf,
              neglog10_q
            )
          )
        ]
      )
    )
}


p_global <- ggplot(
  global_plot_data,
  aes(
    x = neglog10_q,
    y = ARG
  )
) +

  geom_point(
    size = 2.5
  ) +

  geom_vline(
    xintercept =
      -log10(0.05),
    linetype = "dashed"
  ) +

  labs(

    title =
      "Global Source Association Across Eligible ARGs",

    subtitle =
      "Firth logistic regression; Source + Species + Year",

    x =
      expression(
        -log[10]("BH-adjusted P")
      ),

    y =
      "ARG"
  ) +

  theme_bw() +

  theme(

    axis.text.y =
      element_text(
        size = 6
      ),

    plot.title =
      element_text(
        face = "bold"
      )
  )


ggsave(
  file.path(
    FIG_DIR,
    "Figure_1_Global_Source_Association.svg"
  ),
  p_global,
  width = FIG_WIDTH,
  height = FIG_HEIGHT,
  device = "svg"
)

ggsave(
  file.path(
    FIG_DIR,
    "Figure_1_Global_Source_Association.png"
  ),
  p_global,
  width = FIG_WIDTH,
  height = FIG_HEIGHT,
  dpi = FIG_DPI
)


############################
# 44. FIGURE 2
# SOURCE OR HEATMAP
############################

heatmap_data <-
  primary_results %>%

  mutate(

    log2_OR =
      ifelse(
        is.finite(OR) &
          OR > 0,
        log2(OR),
        NA_real_
      )

  )

p_heatmap <- ggplot(
  heatmap_data,
  aes(
    x = Source,
    y = ARG,
    fill = log2_OR
  )
) +

  geom_tile(
    colour = "white",
    linewidth = 0.2
  ) +

  geom_hline(
    yintercept =
      seq(
        0.5,
        length(unique(
          heatmap_data$ARG
        )) + 0.5,
        by = 1
      ),
    colour = "white",
    linewidth = 0.05
  ) +

  labs(

    title =
      "Adjusted Source Associations for Eligible ARGs",

    subtitle =
      "Odds ratios shown on the log2 scale; reference = Human infectious",

    x =
      "Isolation source",

    y =
      "ARG",

    fill =
      "log2(OR)"
  ) +

  theme_bw() +

  theme(

    axis.text.x =
      element_text(
        angle = 45,
        hjust = 1
      ),

    axis.text.y =
      element_text(
        size = 5
      ),

    plot.title =
      element_text(
        face = "bold"
      )
  )


ggsave(
  file.path(
    FIG_DIR,
    "Figure_2_Adjusted_Source_OR_Heatmap.svg"
  ),
  p_heatmap,
  width = 13,
  height = max(
    10,
    0.14 *
      length(
        unique(
          heatmap_data$ARG
        )
      )
  ),
  device = "svg"
)

ggsave(
  file.path(
    FIG_DIR,
    "Figure_2_Adjusted_Source_OR_Heatmap.png"
  ),
  p_heatmap,
  width = 13,
  height = max(
    10,
    0.14 *
      length(
        unique(
          heatmap_data$ARG
        )
      )
  ),
  dpi = FIG_DPI
)


############################
# 45. FIGURE 3
# TOP SOURCE-SPECIFIC ASSOCIATIONS
############################

forest_data <- forest_data %>%

  mutate(

    OR_low =
      pmax(
        CI_low,
        .Machine$double.xmin
      ),

    OR_high =
      pmax(
        CI_high,
        .Machine$double.xmin
      )
  )

p_forest <- ggplot(
  forest_data,
  aes(
    y = Label,
    x = OR
  )
) +

  geom_vline(
    xintercept = 1,
    linetype = "dashed"
  ) +

  geom_errorbar(
    aes(
      xmin = OR_low,
      xmax = OR_high
    ),
    orientation = "y",
    height = 0.2
  ) +

  geom_point(
    size = 2.5
  ) +

  scale_x_log10() +

  labs(

    title =
      "Top Source-Specific Adjusted Associations",

    subtitle =
      "Firth logistic regression; Source + Species + Year",

    x =
      "Adjusted odds ratio (log scale)",

    y =
      NULL
  ) +

  theme_bw() +

  theme(

    axis.text.y =
      element_text(
        size = 7
      ),

    plot.title =
      element_text(
        face = "bold"
      )
  )


ggsave(
  file.path(
    FIG_DIR,
    "Figure_3_Top_Source_Associations.svg"
  ),
  p_forest,
  width = 12,
  height = max(
    8,
    0.25 *
      nrow(forest_data)
  ),
  device = "svg"
)

ggsave(
  file.path(
    FIG_DIR,
    "Figure_3_Top_Source_Associations.png"
  ),
  p_forest,
  width = 12,
  height = max(
    8,
    0.25 *
      nrow(forest_data)
  ),
  dpi = FIG_DPI
)


############################
# 46. FIGURE 4
# DIAGNOSTIC FLAGS
############################

flag_counts <-
  primary_diagnostics %>%

  count(
    Overall_flag
  ) %>%

  arrange(
    desc(n)
  )

p_flags <- ggplot(
  flag_counts,
  aes(
    x = reorder(
      Overall_flag,
      n
    ),
    y = n
  )
) +

  geom_col() +

  geom_text(
    aes(
      label = n
    ),
    vjust = -0.25
  ) +

  labs(

    title =
      "Primary Firth Model Diagnostic Status",

    x =
      "Diagnostic classification",

    y =
      "Number of eligible ARGs"
  ) +

  theme_bw() +

  theme(

    axis.text.x =
      element_text(
        angle = 45,
        hjust = 1
      ),

    plot.title =
      element_text(
        face = "bold"
      )
  )


ggsave(
  file.path(
    FIG_DIR,
    "Figure_4_Diagnostic_Status.svg"
  ),
  p_flags,
  width = 11,
  height = 7,
  device = "svg"
)

ggsave(
  file.path(
    FIG_DIR,
    "Figure_4_Diagnostic_Status.png"
  ),
  p_flags,
  width = 11,
  height = 7,
  dpi = FIG_DPI
)


############################
# 47. FIGURE 5
# SOURCE SPARSITY
############################

source_sparse_plot <-
  source_sparsity %>%

  group_by(
    Source
  ) %>%

  summarise(

    ARGs =
      n_distinct(ARG),

    Sparse_ARGs =
      sum(
        Sparse_flag,
        na.rm = TRUE
      ),

    Fraction_sparse =
      Sparse_ARGs /
      ARGs,

    .groups = "drop"

  ) %>%

  mutate(

    Source = reorder(Source, Fraction_sparse)
  )

p_sparse <- ggplot(
  source_sparse_plot,
  aes(
    x = Source,
    y = Fraction_sparse
  )
) +

  geom_col() +

  geom_text(
    aes(
      label =
        paste0(
          Sparse_ARGs,
          " / ",
          ARGs
        )
    ),
    vjust = -0.25,
    size = 3
  ) +

  scale_y_continuous(
    limits = c(
      0,
      1.08
    )
  ) +

  labs(

    title =
      "Source-Cell Sparsity Across Eligible ARGs",

    subtitle =
      "Sparse = source n < 5, positive n < 2, or negative n < 2",

    x =
      "Isolation source",

    y =
      "Fraction of ARGs with sparse source cells"
  ) +

  theme_bw() +

  theme(

    axis.text.x =
      element_text(
        angle = 45,
        hjust = 1
      ),

    plot.title =
      element_text(
        face = "bold"
      )
  )


ggsave(
  file.path(
    FIG_DIR,
    "Figure_5_Source_Cell_Sparsity.svg"
  ),
  p_sparse,
  width = 11,
  height = 7,
  device = "svg"
)

ggsave(
  file.path(
    FIG_DIR,
    "Figure_5_Source_Cell_Sparsity.png"
  ),
  p_sparse,
  width = 11,
  height = 7,
  dpi = FIG_DPI
)


############################
# 48. EXCEL OUTPUT
############################

cat(
  "\n",
  paste(rep("=", 72), collapse = ""),
  "\nWRITING OUTPUTS\n",
  paste(rep("=", 72), collapse = ""),
  "\n",
  sep = ""
)


############################
# ARG PREVALENCE OUTPUT
############################

write.csv(
  arg_prevalence,
  file.path(
    OUTPUT_DIR,
    "ARG_Prevalence_Eligibility.csv"
  ),
  row.names = FALSE,
  na = ""
)


############################
# PRIMARY RESULTS
############################

write.csv(
  primary_results,
  file.path(
    OUTPUT_DIR,
    "Primary_Adjusted_Source_Associations.csv"
  ),
  row.names = FALSE,
  na = ""
)

write.csv(
  primary_global_results,
  file.path(
    OUTPUT_DIR,
    "Primary_Global_Source_Tests.csv"
  ),
  row.names = FALSE,
  na = ""
)

write.csv(
  primary_diagnostics,
  file.path(
    OUTPUT_DIR,
    "Primary_ARG_Diagnostics.csv"
  ),
  row.names = FALSE,
  na = ""
)

write.csv(
  profile_all,
  file.path(
    OUTPUT_DIR,
    "Primary_Profile_Diagnostics.csv"
  ),
  row.names = FALSE,
  na = ""
)

write.csv(
  source_sparsity,
  file.path(
    OUTPUT_DIR,
    "Source_Sparsity_All_ARGs.csv"
  ),
  row.names = FALSE,
  na = ""
)

write.csv(
  global_all_models,
  file.path(
    OUTPUT_DIR,
    "Global_Source_Tests_All_Models.csv"
  ),
  row.names = FALSE,
  na = ""
)

write.csv(
  all_source_coefficients,
  file.path(
    OUTPUT_DIR,
    "Source_Coefficients_All_Models.csv"
  ),
  row.names = FALSE,
  na = ""
)


############################
# WORKBOOK
############################

output_xlsx <- file.path(
  OUTPUT_DIR,
  "Firth_ARG_Source_Full.xlsx"
)

wb_out <- createWorkbook()


add_sheet <- function(
    wb,
    name,
    data
) {

  addWorksheet(
    wb,
    name
  )

  if (
    is.null(data) ||
    ncol(data) == 0
  ) {

    writeData(
      wb,
      name,
      data.frame(
        Status =
          "No data"
      )
    )

  } else {

    writeDataTable(
      wb,
      name,
      data,
      tableStyle =
        "TableStyleMedium2"
    )

    freezePane(
      wb,
      name,
      firstRow = TRUE
    )

    setColWidths(
      wb,
      name,
      cols = 1:ncol(data),
      widths = "auto"
    )
  }
}


add_sheet(
  wb_out,
  "ARG_Prevalence",
  arg_prevalence
)

add_sheet(
  wb_out,
  "Primary_Source_OR",
  primary_results
)

add_sheet(
  wb_out,
  "Primary_Global_Test",
  primary_global_results
)

add_sheet(
  wb_out,
  "ARG_Diagnostics",
  primary_diagnostics
)

add_sheet(
  wb_out,
  "Profile_Diagnostics",
  profile_all
)

add_sheet(
  wb_out,
  "Source_Sparsity",
  source_sparsity
)

add_sheet(
  wb_out,
  "Source_Sample_Sizes",
  source_sample_sizes
)

add_sheet(
  wb_out,
  "Source_Contingency",
  source_contingency
)

add_sheet(
  wb_out,
  "Source_Species",
  source_species_table
)

add_sheet(
  wb_out,
  "Species_Multi_Source",
  species_multi_source
)

add_sheet(
  wb_out,
  "All_Model_Global",
  global_all_models
)

add_sheet(
  wb_out,
  "All_Model_Source_OR",
  all_source_coefficients
)

add_sheet(
  wb_out,
  "All_Coefficients",
  coefficients_all
)

add_sheet(
  wb_out,
  "Warnings",
  warnings_all
)

add_sheet(
  wb_out,
  "Optimizer_Summary",
  optimizer_summary_all
)

add_sheet(
  wb_out,
  "Optimizer_Comparison",
  optimizer_results
)

add_sheet(
  wb_out,
  "Model_Summary",
  model_summary
)

add_sheet(
  wb_out,
  "Session_Info",
  data.frame(

    Item = c(
      "R_version",
      "logistf_version",
      "Input_file",
      "Input_sheet",
      "Total_rows",
      "Isolate_genomes",
      "MAGs_excluded",
      "Complete_case_n",
      "Unique_ARGs",
      "Eligible_ARGs",
      "Eligibility_positive_threshold",
      "Eligibility_negative_threshold",
      "Reference_source",
      "Species_pool_threshold",
      "Species_reference",
      "Species_reference_n",
      "Year_center",
      "Primary_model",
      "Main_CI_method",
      "Profile_diagnostics",
      "Optimizer_sensitivity"
    ),

    Value = c(

      R.version.string,

      as.character(
        packageVersion(
          "logistf"
        )
      ),

      INPUT_FILE,

      SHEET_NAME,

      nrow(raw),

      nrow(dat_isolate),

      sum(
        is_mag,
        na.rm = TRUE
      ),

      nrow(dat_cc),

      length(all_args),

      length(eligible_args),

      MIN_ARG_POSITIVE,

      MIN_ARG_NEGATIVE,

      REFERENCE_SOURCE,

      MIN_SPECIES_N,

      species_reference,

      species_reference_n,

      year_center,

      PRIMARY_MODEL,

      "Wald",

      RUN_PROFILE_DIAGNOSTICS,

      RUN_OPTIMIZER_SENSITIVITY

    ),

    stringsAsFactors = FALSE
  )
)


############################
# FIGURE STATUS
############################

figure_status <- data.frame(

  Figure = c(
    "Figure 1",
    "Figure 2",
    "Figure 3",
    "Figure 4",
    "Figure 5"
  ),

  Description = c(

    "Global source association across eligible ARGs",

    "Adjusted source odds-ratio heatmap",

    "Top source-specific adjusted associations",

    "Primary Firth diagnostic status",

    "Source-cell sparsity"

  ),

  SVG = file.exists(
    file.path(
      FIG_DIR,
      c(
        "Figure_1_Global_Source_Association.svg",
        "Figure_2_Adjusted_Source_OR_Heatmap.svg",
        "Figure_3_Top_Source_Associations.svg",
        "Figure_4_Diagnostic_Status.svg",
        "Figure_5_Source_Cell_Sparsity.svg"
      )
    )
  ),

  PNG = file.exists(
    file.path(
      FIG_DIR,
      c(
        "Figure_1_Global_Source_Association.png",
        "Figure_2_Adjusted_Source_OR_Heatmap.png",
        "Figure_3_Top_Source_Associations.png",
        "Figure_4_Diagnostic_Status.png",
        "Figure_5_Source_Cell_Sparsity.png"
      )
    )
  ),

  stringsAsFactors = FALSE
)

add_sheet(
  wb_out,
  "Figure_Status",
  figure_status
)


############################
# SAVE WORKBOOK
############################

saveWorkbook(
  wb_out,
  output_xlsx,
  overwrite = TRUE
)


############################
# 49. TEXT REPORT
############################

report_file <- file.path(
  OUTPUT_DIR,
  "Firth_ARG_Source_Full_Report.txt"
)

report_lines <- c(

  "FIRTH ARG–SOURCE ANALYSIS REPORT",
  "================================",
  "",

  paste(
    "R version:",
    R.version.string
  ),

  paste(
    "logistf version:",
    as.character(
      packageVersion(
        "logistf"
      )
    )
  ),

  "",

  paste(
    "Input file:",
    INPUT_FILE
  ),

  paste(
    "Input sheet:",
    SHEET_NAME
  ),

  "",

  paste(
    "Total genomes:",
    nrow(raw)
  ),

  paste(
    "Isolate genomes:",
    nrow(dat_isolate)
  ),

  paste(
    "MAGs excluded:",
    sum(
      is_mag,
      na.rm = TRUE
    )
  ),

  paste(
    "Complete-case isolate genomes:",
    nrow(dat_cc)
  ),

  paste(
    "Unique ARG labels:",
    length(all_args)
  ),

  paste(
    "Eligible ARGs:",
    length(eligible_args)
  ),

  paste(
    "Eligibility:",
    paste0(
      ">=",
      MIN_ARG_POSITIVE,
      " positives and >=",
      MIN_ARG_NEGATIVE,
      " negatives"
    )
  ),

  "",

  paste(
    "Reference source:",
    REFERENCE_SOURCE
  ),

  paste(
    "Species reference:",
    species_reference
  ),

  paste(
    "Species reference n:",
    species_reference_n
  ),

  paste(
    "Species pooling threshold:",
    MIN_SPECIES_N
  ),

  paste(
    "Year center:",
    round(
      year_center,
      4
    )
  ),

  "",

  "PRIMARY MODEL:",
  "ARG ~ Source + Species_pool + Year_centered",

  "Primary coefficient CI method: Wald",

  "Global Source test: penalized likelihood-ratio test",

  "Multiple-testing correction: Benjamini-Hochberg",

  "",

  "DIAGNOSTIC CLASSIFICATION:",

  paste(
    "Numerical problems:",
    sum(
      primary_diagnostics$Numerical_problem,
      na.rm = TRUE
    )
  ),

  paste(
    "ARGs with sparse source cells:",
    sum(
      primary_diagnostics$Sparse_data_problem,
      na.rm = TRUE
    )
  ),

  paste(
    "ARGs with profile diagnostics flagged:",
    sum(
      primary_diagnostics$Profile_problem,
      na.rm = TRUE
    )
  ),

  "",

  "IMPORTANT INTERPRETATION NOTE:",

  "Firth logistic regression addresses separation-related estimation",
  "problems but does not create information in sparse source cells.",

  "Sparse source categories, zero-event cells, and nonconverged",
  "profile-likelihood limits are therefore retained as diagnostic",
  "flags rather than being silently removed.",

  "The adjusted source coefficients represent conditional associations",
  "after accounting for species and year under the specified model.",

  "",

  "Output workbook:",

  output_xlsx,

  "",

  "Figure directory:",

  FIG_DIR
)

writeLines(
  report_lines,
  report_file
)


############################
# 50. FINAL CONSOLE SUMMARY
############################

cat(
  "\n",
  paste(rep("=", 72), collapse = ""),
  "\nANALYSIS COMPLETE\n",
  paste(rep("=", 72), collapse = ""),
  "\n",
  sep = ""
)

cat(
  "\nEligible ARGs: ",
  length(eligible_args),
  "\n",
  sep = ""
)

cat(
  "Primary models fitted: ",
  sum(
    model_summary$Model ==
      PRIMARY_MODEL &
      model_summary$Fit_returned,
    na.rm = TRUE
  ),
  " / ",
  length(eligible_args),
  "\n",
  sep = ""
)

cat(
  "Primary numerical problems: ",
  sum(
    primary_diagnostics$Numerical_problem,
    na.rm = TRUE
  ),
  "\n",
  sep = ""
)

cat(
  "Primary ARGs with sparse source cells: ",
  sum(
    primary_diagnostics$Sparse_data_problem,
    na.rm = TRUE
  ),
  "\n",
  sep = ""
)

cat(
  "Primary ARGs with profile diagnostics flagged: ",
  sum(
    primary_diagnostics$Profile_problem,
    na.rm = TRUE
  ),
  "\n",
  sep = ""
)

cat(
  "\nWorkbook:\n",
  output_xlsx,
  "\n",
  sep = ""
)

cat(
  "\nFigures:\n",
  FIG_DIR,
  "\n",
  sep = ""
)

cat(
  "\nReport:\n",
  report_file,
  "\n",
  sep = ""
)

cat(
  "\nIMPORTANT:\n",
  "Do not interpret every significant pairwise source coefficient as an ",
  "independent biological effect. Review the diagnostic and sparsity ",
  "flags before selecting manuscript-level associations.\n",
  sep = ""
)

###############################################################################
# END
###############################################################################
