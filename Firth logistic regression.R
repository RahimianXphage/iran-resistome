# =============================================================================
# Firth Logistic Regression for ARG Presence ~ Source + Species + Year
# With:
# - Reference species set to "Acinetobacter baumannii"
# - Rare species collapsed into "Other" (occurrence < 5)
# - Separate FDR correction for Source, Species, and Year coefficients
# - Output with coefficient type indicator
# =============================================================================

# 1. Install required packages (if not already installed)
packages <- c("logistf", "openxlsx", "dplyr", "tidyr", "stringr", "readxl")
new_packages <- packages[!(packages %in% installed.packages()[,"Package"])]
if(length(new_packages)) install.packages(new_packages, dependencies = TRUE)

# 2. Load libraries
library(logistf)
library(openxlsx)
library(dplyr)
library(tidyr)
library(stringr)
library(readxl)

# =============================================================================
# 3. Set working directory and create output folder
# =============================================================================
setwd("D:/Projects/Iran native/Iran AMR/stats/Hurdle-R")
cat("Working directory:", getwd(), "\n")

output_folder <- "Firth_results_with_species_improved"
if (!dir.exists(output_folder)) {
  dir.create(output_folder)
  cat("Created output folder:", output_folder, "\n")
}

# =============================================================================
# 4. Read all Excel files and identify ARG vs. Inf files
# =============================================================================
all_files <- list.files(pattern = "\\.xlsx$")
cat("Files found:", all_files, "\n")

extract_category <- function(filename) {
  base <- tools::file_path_sans_ext(filename)
  is_inf <- grepl("^Inf ", base) || grepl("^Inf_", base) || grepl("^Inf-", base)
  cat_name <- base
  if (is_inf) {
    cat_name <- sub("^Inf[ _-]", "", base)
  } else {
    cat_name <- sub("_ARG$| ARG$", "", base)
  }
  cat_name <- trimws(cat_name)
  return(list(category = cat_name, is_inf = is_inf))
}

arg_files <- list()
inf_files <- list()
for (f in all_files) {
  if (grepl("~\\$", f)) next
  info <- extract_category(f)
  if (info$is_inf) {
    inf_files[[info$category]] <- f
  } else {
    arg_files[[info$category]] <- f
  }
}

common_cats <- intersect(names(arg_files), names(inf_files))
cat("\nMatched categories:", common_cats, "\n")
if (length(common_cats) == 0) stop("No matching categories found.")

# =============================================================================
# 5. Read Inf files to get strain -> category, year, and species
# =============================================================================
strain_data <- data.frame(strain = character(),
                          category = character(),
                          year = numeric(),
                          species = character(),
                          stringsAsFactors = FALSE)

for (cat in common_cats) {
  inf_file <- inf_files[[cat]]
  df <- read_excel(inf_file)
  
  strain_col <- NULL
  possible_strain <- c("Bacteria", "Strain", "Name", "Organism")
  for (col in possible_strain) {
    if (col %in% colnames(df)) {
      strain_col <- col
      break
    }
  }
  if (is.null(strain_col)) strain_col <- colnames(df)[1]
  
  year_col <- NULL
  possible_year <- c("Year of isolation", "Year", "Isolation year", "year")
  for (col in possible_year) {
    if (col %in% colnames(df)) {
      year_col <- col
      break
    }
  }
  
  df$clean_strain <- tolower(trimws(gsub("\\s+", " ", gsub("strain", "", df[[strain_col]], ignore.case = TRUE))))
  df$clean_strain <- gsub("\\.$", "", df$clean_strain)
  
  # Extract species (first two words)
  df$species <- word(df$clean_strain, 1, 2)
  df$species[is.na(df$species) | df$species == ""] <- word(df$clean_strain, 1)
  
  if (!is.null(year_col)) {
    year_vals <- as.numeric(df[[year_col]])
  } else {
    year_vals <- rep(NA, nrow(df))
  }
  
  temp <- data.frame(strain = df$clean_strain,
                     category = cat,
                     year = year_vals,
                     species = df$species,
                     stringsAsFactors = FALSE)
  strain_data <- rbind(strain_data, temp)
}

strain_data <- strain_data[!duplicated(strain_data$strain), ]
rownames(strain_data) <- NULL
cat("Total strains:", nrow(strain_data), "\n")
all_strains <- strain_data$strain

# =============================================================================
# 6. Collapse rare species (occurrence < 5) into "Other"
# =============================================================================
species_counts <- table(strain_data$species)
rare_species <- names(species_counts[species_counts < 5])
cat("Number of species with <5 occurrences:", length(rare_species), "\n")
strain_data$species_collapsed <- strain_data$species
strain_data$species_collapsed[strain_data$species %in% rare_species] <- "Other"

# =============================================================================
# 7. Set reference species to "Acinetobacter baumannii" (case-insensitive)
# =============================================================================
# Find the exact string in the collapsed species column
ref_species <- "acinetobacter baumannii"  # all lowercase as per cleaning
# Check if it exists; if not, fallback to most common (excluding "Other")
if (!ref_species %in% strain_data$species_collapsed) {
  cat("Warning: 'Acinetobacter baumannii' not found. Using most common species as reference.\n")
  species_counts_collapsed <- table(strain_data$species_collapsed)
  ref_species <- names(species_counts_collapsed)[which.max(species_counts_collapsed)]
  if (ref_species == "Other" && length(species_counts_collapsed) > 1) {
    ref_species <- names(species_counts_collapsed)[order(species_counts_collapsed, decreasing = TRUE)[2]]
  }
}
cat("Reference species set to:", ref_species, "\n")

# Relevel factor with the chosen reference first
strain_data$species_collapsed <- factor(strain_data$species_collapsed,
                                        levels = c(ref_species, setdiff(unique(strain_data$species_collapsed), ref_species)))

# =============================================================================
# 8. Read ARG files to build presence matrix
# =============================================================================
arg_presence <- list()
for (cat in common_cats) {
  arg_file <- arg_files[[cat]]
  df <- read_excel(arg_file)
  
  bacteria_col <- NULL
  possible_bac <- c("Bacteria", "Strain", "Name", "Organism")
  for (col in possible_bac) {
    if (col %in% colnames(df)) {
      bacteria_col <- col
      break
    }
  }
  if (is.null(bacteria_col)) bacteria_col <- colnames(df)[1]
  
  arg_col <- NULL
  possible_arg <- c("ARG", "Gene", "Resistance gene", "Name")
  for (col in possible_arg) {
    if (col %in% colnames(df)) {
      arg_col <- col
      break
    }
  }
  if (is.null(arg_col)) arg_col <- colnames(df)[2]
  
  df$clean_strain <- tolower(trimws(gsub("\\s+", " ", gsub("strain", "", df[[bacteria_col]], ignore.case = TRUE))))
  df$clean_strain <- gsub("\\.$", "", df$clean_strain)
  df <- df[df$clean_strain %in% all_strains, ]
  
  for (i in 1:nrow(df)) {
    strain <- df$clean_strain[i]
    arg <- trimws(df[[arg_col]][i])
    if (is.na(arg) || arg == "") next
    if (!strain %in% names(arg_presence)) {
      arg_presence[[strain]] <- character(0)
    }
    arg_presence[[strain]] <- unique(c(arg_presence[[strain]], arg))
  }
}

all_args <- unique(unlist(arg_presence))
cat("Total unique ARGs:", length(all_args), "\n")

# =============================================================================
# 9. Filter ARGs with occurrence >= 5 (overall)
# =============================================================================
MIN_OCC <- 5
arg_occ <- sapply(all_args, function(arg) {
  sum(sapply(arg_presence, function(x) arg %in% x))
})
args_retained <- names(arg_occ[arg_occ >= MIN_OCC])
cat("ARGs retained (occ >= 5):", length(args_retained), "\n")

# =============================================================================
# 10. Build design matrix
# =============================================================================
design_df <- strain_data[, c("strain", "category", "year", "species_collapsed")]
for (arg in args_retained) {
  design_df[[arg]] <- sapply(design_df$strain, function(s) {
    if (s %in% names(arg_presence) && arg %in% arg_presence[[s]]) 1 else 0
  })
}

# Reference for Source (Water)
REFERENCE <- "Water"
if (!REFERENCE %in% unique(design_df$category)) {
  stop("Reference category 'Water' not found.")
}
design_df$category <- factor(design_df$category, levels = c(REFERENCE, setdiff(unique(design_df$category), REFERENCE)))

# Centre year
design_df$year_centered <- design_df$year - median(design_df$year, na.rm = TRUE)

USE_YEAR <- TRUE
if (USE_YEAR) {
  design_df_use <- design_df[!is.na(design_df$year), ]
  cat("Strains with year data:", nrow(design_df_use), "\n")
} else {
  design_df_use <- design_df
  cat("Using all strains (year excluded):", nrow(design_df_use), "\n")
}

# =============================================================================
# 11. Fit Firth logistic regression for each ARG
# =============================================================================
results <- list()
cat("\nFitting Firth logistic regression for each ARG (with Source + Species + Year)...\n")
for (i in seq_along(args_retained)) {
  arg <- args_retained[i]
  cat(sprintf("  ARG %d/%d: %s\n", i, length(args_retained), arg))
  
  if (USE_YEAR) {
    form <- as.formula(paste0("`", arg, "` ~ category + species_collapsed + year_centered"))
  } else {
    form <- as.formula(paste0("`", arg, "` ~ category + species_collapsed"))
  }
  
  tryCatch({
    fit <- logistf(form, data = design_df_use)
    coefs <- fit$coefficients
    pvals <- fit$prob
    ci <- confint(fit)
    
    for (idx in names(coefs)) {
      if (idx == "(Intercept)") next
      
      # Determine coefficient type
      if (idx == "year_centered") {
        coef_type <- "Year"
        cat_name <- "year (per year)"
      } else if (grepl("^category", idx)) {
        coef_type <- "Source"
        cat_name <- gsub("category", "", idx)
      } else if (grepl("^species_collapsed", idx)) {
        coef_type <- "Species"
        cat_name <- gsub("species_collapsed", "", idx)
      } else {
        coef_type <- "Other"
        cat_name <- idx
      }
      
      or_val <- exp(coefs[idx])
      ci_low <- exp(ci[idx, 1])
      ci_high <- exp(ci[idx, 2])
      p_val <- pvals[idx]
      
      results[[length(results)+1]] <- data.frame(
        ARG = arg,
        Coefficient_Type = coef_type,
        Category = cat_name,
        Odds_Ratio = or_val,
        CI_lower = ci_low,
        CI_upper = ci_high,
        p_value = p_val,
        coef = coefs[idx],
        stringsAsFactors = FALSE
      )
    }
  }, error = function(e) {
    results[[length(results)+1]] <- data.frame(
      ARG = arg,
      Coefficient_Type = "FAILED",
      Category = "FAILED",
      Odds_Ratio = NA,
      CI_lower = NA,
      CI_upper = NA,
      p_value = NA,
      coef = NA,
      stringsAsFactors = FALSE
    )
    cat("    Warning: Firth failed for", arg, "\n")
  })
}

df_results <- do.call(rbind, results)
df_results <- df_results[!duplicated(df_results), ]

# =============================================================================
# 12. Add occurrence and prevalence
# =============================================================================
occ_map <- sapply(args_retained, function(arg) {
  sum(sapply(arg_presence, function(x) arg %in% x))
})
df_results$Occurrence <- occ_map[df_results$ARG]
df_results$Prevalence <- round(df_results$Occurrence / nrow(strain_data) * 100, 3)

# =============================================================================
# 13. Separate FDR correction for each coefficient type
# =============================================================================
df_results$p_adj <- NA
df_results$significant <- FALSE

coef_types <- unique(df_results$Coefficient_Type)
coef_types <- coef_types[coef_types != "FAILED"]

for (ct in coef_types) {
  idx <- which(df_results$Coefficient_Type == ct & !is.na(df_results$p_value))
  if (length(idx) > 0) {
    p_vals <- df_results$p_value[idx]
    p_adj <- p.adjust(p_vals, method = "BH")
    df_results$p_adj[idx] <- p_adj
    df_results$significant[idx] <- p_adj < 0.05
  }
}

# =============================================================================
# 14. Export to Excel
# =============================================================================
output_file <- file.path(output_folder, "firth_results_with_species_improved.xlsx")
write.xlsx(df_results, output_file, rowNames = FALSE)
cat("\nResults exported to:", output_file, "\n")

# =============================================================================
# 15. Summary
# =============================================================================
cat("\nSummary of Firth regression results (with Species collapsed):\n")
cat("Total ARGs tested:", length(args_retained), "\n")
cat("ARGs with successful Firth fit:", length(unique(df_results$ARG[!is.na(df_results$Odds_Ratio)])), "\n")
cat("ARGs that failed:", length(unique(df_results$ARG[is.na(df_results$Odds_Ratio)])), "\n")

cat("\nSignificant associations by coefficient type (FDR < 0.05):\n")
for (ct in coef_types) {
  sig_count <- sum(df_results$Coefficient_Type == ct & df_results$significant, na.rm = TRUE)
  cat("  ", ct, ":", sig_count, "\n")
}

# Save session info
sink(file.path(output_folder, "session_info.txt"))
sessionInfo()
sink()

cat("\nAnalysis complete.\n")
