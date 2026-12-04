# Purpose: Export the gene-repression profiles used by PseudoBrowser, with
# severity, sensitivity, EK50, Emax, efficacy-bin summaries and fitted curves.
# Calculations come directly from preprocessing_scripts/11_AMG_gene_vulnerability.R.
# This script loads that script's settings/functions without its final main()
# call, then runs its unchanged main() in a separate output folder. 
#
# Required upstream order:
# 1. Barcode counting and preprocessing_scripts/02_AMG_metacounter.R produce
#    edgeR_data/b1-b4_melted_results.tsv.gz. Use the complete contrast exports.
# 2. preprocessing_scripts/11_AMG_gene_vulnerability.R must be present, including
#    the drc anchor-weight compatibility check. It reads annotation_input/PAO1_curated.tsv.
# 3. For the optional candidate-method check, script 03 followed by script 17
#    produces out_17_AMG_mismatch_interaction_candidates/Mismatch_based_evidence.tsv.
#
# Run from the analysis-repository root (the folder containing edgeR_data/):
# source("mismatch_analysis/AMG_export_PseudoBrowser_profiles.R")
# or: Rscript mismatch_analysis/AMG_export_PseudoBrowser_profiles.R
# Packages: data.table, drc, readxl. The system zip program packages the results.
# Outputs: OUTPUT_DIR/profiles/ contains the six unchanged-format script 11
# outputs. OUTPUT_DIR also contains the browser-ID mapping, agreement checks,
# source/settings provenance and PseudoBrowser_profiles.zip. 
# Recalculation can take time: every gene is evaluated in all 21 browser contrasts.

# -----------------------------
# User settings
# -----------------------------
VULNERABILITY_SCRIPT <- "preprocessing_scripts/11_AMG_gene_vulnerability.R"
PREPARED_DIR <- "preprocessing_scripts/out_11_AMG_gene_vulnerability"
OUTPUT_DIR <- "mismatch_analysis/out_AMG_export_PseudoBrowser_profiles"

# TRUE regenerates metrics, bins and curves together with the authoritative code.
# FALSE reuses prepared results only if all six script 11 outputs are available.
RECALCULATE <- TRUE
OVERWRITE <- TRUE

REFERENCE_LABEL <- "Repository frozen workbooks"
REFERENCE_S5 <- "Table_scripts/out_AMG_TableS5_MH_fitness/Supplementary_Table_S5_frozen.xlsx"
REFERENCE_S7 <- "Table_scripts/out_AMG_TableS7_MH_FBS/Supplementary_Table_S7_frozen.xlsx"
REFERENCE_S8 <- "Table_scripts/out_AMG_TableS8_aminoglycoside_interactions/Supplementary_Table_S8_frozen.xlsx"
CANDIDATE_METRICS <- "preprocessing_scripts/out_17_AMG_mismatch_interaction_candidates/Mismatch_based_evidence.tsv"

# Compare full-precision numeric values, allowing only small floating-point error.
# Missing versus numeric values always count as a difference.
NUMERIC_TOLERANCE <- 1e-8

# -----------------------------
# Small input and comparison helpers
# -----------------------------
read_tsv <- function(path) {
  connection <- if (endsWith(path, ".gz")) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(connection))
  data.table::as.data.table(utils::read.delim(connection, check.names = FALSE,
    stringsAsFactors = FALSE, quote = "\"", comment.char = "", na.strings = c("", "NA")))
}

write_tsv <- function(x, path) {
  # Use a connection so compressed output does not require R.utils.
  connection <- if (endsWith(path, ".gz")) gzfile(path, "wt") else file(path, "wt")
  on.exit(close(connection))
  utils::write.table(as.data.frame(x), connection, sep = "\t", quote = TRUE,
    row.names = FALSE, na = "NA", qmethod = "double")
}

require_columns <- function(x, columns, label) {
  missing <- setdiff(columns, names(x))
  if (length(missing)) stop(label, " lacks: ", paste(missing, collapse = ", "), call. = FALSE)
}

row_keys <- function(x, columns) {
  require_columns(x, columns, "Keyed data")
  if (anyNA(x[, columns, with = FALSE])) stop("Missing profile identifiers.", call. = FALSE)
  do.call(paste, c(as.list(x[, columns, with = FALSE]), sep = "\r"))
}

read_reference <- function(path, sheet) {
  x <- data.table::as.data.table(readxl::read_xlsx(path, sheet = sheet, .name_repair = "minimal"))
  require_columns(x, "PAO1_ID", paste(basename(path), sheet))
  x <- x[!is.na(PAO1_ID) & trimws(as.character(PAO1_ID)) != ""]
  if (!nrow(x)) stop("No reference rows read from ", path, ", sheet ", sheet, call. = FALSE)
  x[, PAO1_ID := trimws(as.character(PAO1_ID))]
  x
}

# Compare only the published/reference population. Extra calculated genes are
# retained for browsing and are not treated as missing reference measurements.
# A missing calculated profile is an error even when the reference value is NA.
compare_fields <- function(reference, calculated, keys, fields, source, sheet,
                           text_fields = character()) {
  reference_keys <- row_keys(reference, keys)
  calculated_keys <- row_keys(calculated, keys)
  if (anyDuplicated(reference_keys) || anyDuplicated(calculated_keys)) {
    stop("Duplicate identifiers in agreement check: ", source, " / ", sheet, call. = FALSE)
  }
  index <- match(reference_keys, calculated_keys)
  present <- !is.na(index)
  summaries <- list()
  differences <- list()
  for (reference_field in names(fields)) {
    calculated_field <- unname(fields[[reference_field]])
    require_columns(reference, reference_field, source)
    require_columns(calculated, calculated_field, "Calculated profiles")
    reference_value <- reference[[reference_field]]
    calculated_value <- calculated[[calculated_field]][index]
    if (reference_field %in% text_fields) {
      reference_value <- as.character(reference_value)
      calculated_value <- as.character(calculated_value)
      equal <- (is.na(reference_value) & is.na(calculated_value)) |
        (!is.na(reference_value) & !is.na(calculated_value) & reference_value == calculated_value)
      absolute_difference <- rep(NA_real_, length(reference_value))
    } else {
      reference_value <- as.numeric(reference_value)
      calculated_value <- as.numeric(calculated_value)
      absolute_difference <- abs(reference_value - calculated_value)
      equal <- (is.na(reference_value) & is.na(calculated_value)) |
        (is.finite(reference_value) & is.finite(calculated_value) & absolute_difference <= NUMERIC_TOLERANCE)
    }
    equal[is.na(equal)] <- FALSE
    equal <- present & equal
    bad <- which(!equal)
    summaries[[reference_field]] <- data.table::data.table(
      source = source, sheet = sheet, metric = reference_field,
      calculated_field = calculated_field, n_reference = nrow(reference),
      n_agree = sum(equal), n_different = length(bad), n_missing_profiles = sum(!present),
      n_both_missing_values = sum(present & is.na(reference_value) & is.na(calculated_value)),
      max_absolute_difference = if (any(is.finite(absolute_difference))) max(absolute_difference[is.finite(absolute_difference)]) else NA_real_,
      status = if (length(bad)) "FAIL" else "PASS")
    if (length(bad)) {
      differences[[reference_field]] <- data.table::data.table(
        source = source, sheet = sheet, metric = reference_field,
        comparison_id = if ("comparison_id" %in% keys) as.character(reference$comparison_id[bad]) else NA_character_,
        PAO1_ID = as.character(reference$PAO1_ID[bad]),
        reference_value = as.character(reference_value[bad]),
        calculated_value = as.character(calculated_value[bad]),
        absolute_difference = absolute_difference[bad],
        reason = ifelse(!present[bad], "profile_missing",
          ifelse(is.na(reference_value[bad]) != is.na(calculated_value[bad]), "missing_value_differs", "value_differs")))
    }
  }
  list(summary = data.table::rbindlist(summaries), differences = data.table::rbindlist(differences))
}

# -----------------------------
# Main workflow
# -----------------------------
main <- function() {
  packages <- c("data.table", "drc", "readxl")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Required packages: ", paste(missing, collapse = ", "), call. = FALSE)
  required_files <- c(VULNERABILITY_SCRIPT, REFERENCE_S5, REFERENCE_S7)
  if (any(!file.exists(required_files))) {
    stop("Run from the repository root. Missing inputs:\n",
      paste(required_files[!file.exists(required_files)], collapse = "\n"), call. = FALSE)
  }

  # 1. Load the exact local script 11, without allowing its automatic final call
  # to overwrite the repository's retained results. Functions and analysis
  # settings are evaluated unchanged in a private environment.
  analysis <- new.env(parent = globalenv())
  expressions <- parse(VULNERABILITY_SCRIPT, keep.source = FALSE)
  if (!length(expressions) || !identical(expressions[[length(expressions)]], quote(main()))) {
    stop("Expected script 11 to end with main(); inspect the supplied source before exporting.", call. = FALSE)
  }
  for (expression in expressions[-length(expressions)]) eval(expression, envir = analysis)
  needed <- c("main", "COMPARISONS", "ek50_from_prediction", "EK50_GRID",
    "EK50_ANCHOR_RESIDUAL_MULTIPLIER", "EK50_ANCHOR_WEIGHT")
  if (any(!vapply(needed, exists, logical(1), envir = analysis, inherits = FALSE))) {
    stop("The required script 11 functions or drc compatibility correction are missing.", call. = FALSE)
  }
  if (!isTRUE(all.equal(analysis$EK50_ANCHOR_RESIDUAL_MULTIPLIER, 3))) {
    stop("The configured anchor influence differs from the manuscript routine.", call. = FALSE)
  }

  # 2. Match the 21 browser contrasts by batch and original contrast.
  
  expected <- c(
    "b1|None_0_T1 - None_0_T0", "b1|None_0_T2 - None_0_T0", "b1|None_0_T2 - None_0_T1",
    "b1|TOB_0.4_T1 - None_0_T0", "b1|TOB_0.4_T1 - None_0_T1",
    "b1|TOB_0.4_T2 - None_0_T0", "b1|TOB_0.4_T2 - None_0_T2", "b1|TOB_0.4_T2 - TOB_0.4_T1",
    "b2|None_0_T1 - None_0_T0", "b2|AMK_2_T1 - None_0_T0", "b2|AMK_2_T1 - None_0_T1",
    "b3|None_0_T1 - None_0_T0", "b3|FBS_60_T1 - None_0_T0", "b3|FBS_60_T1 - None_0_T1",
    "b4|None_0_T1 - None_0_T0", "b4|TOB_0.025_T1 - None_0_T0", "b4|TOB_0.025_T1 - None_0_T1",
    "b4|TOB_0.1_T1 - None_0_T0", "b4|TOB_0.1_T1 - None_0_T1",
    "b4|TOB_1_T1 - None_0_T0", "b4|TOB_1_T1 - None_0_T1")
  manifest <- data.table::as.data.table(analysis$COMPARISONS)
  selected <- match(expected, paste(manifest$batch, manifest$condition, sep = "|"))
  if (anyNA(selected)) stop("Script 11 does not contain all 21 browser contrasts.", call. = FALSE)
  manifest <- manifest[selected]
  data.table::setorder(manifest, comparison_order)
  manifest[, browser_comparison_id := paste0(batch, "_", gsub("\\.", "_", gsub(" - ", "_", condition, fixed = TRUE)))]
  manifest[, display_label := paste0(toupper(batch), ": ",
    gsub(" - ", " vs ", gsub("None_0", "MH_control", condition, fixed = TRUE), fixed = TRUE))]
  if (anyDuplicated(manifest$browser_comparison_id)) stop("Duplicate browser comparison IDs.")

  # 3. Regenerate metrics, bins and curves together, or reuse a complete run.
  # Only output location, curve export and overwrite permission are changed.
  # Input selection, fitting, guide filtering, binning and information gates
  # remain those of script 11. 
  
  profile_dir <- file.path(OUTPUT_DIR, "profiles")
  files <- c("gene_vulnerability_long.tsv.gz", "MH_vulnerability.tsv",
    "vulnerability_bins.tsv.gz", "vulnerability_curves.tsv.gz",
    "Comparison_summary.tsv", "Analysis_settings.tsv")
  if (!OVERWRITE && dir.exists(OUTPUT_DIR) && length(list.files(OUTPUT_DIR))) {
    stop("Output folder is not empty; change OUTPUT_DIR or OVERWRITE.", call. = FALSE)
  }
  dir.create(profile_dir, recursive = TRUE, showWarnings = FALSE)
  if (RECALCULATE) {
    analysis$COMPARISONS <- as.data.frame(manifest[, setdiff(names(manifest), c("browser_comparison_id", "display_label")), with = FALSE])
    analysis$OUTPUT_DIR <- profile_dir
    analysis$EXPORT_CURVES <- TRUE
    analysis$OVERWRITE <- OVERWRITE
    message("Recalculating all 21 browser comparisons with the unchanged script 11 routine.")
    analysis$main()
  } else {
    paths <- file.path(PREPARED_DIR, files)
    if (any(!file.exists(paths))) {
      stop("Prepared results are incomplete. Set RECALCULATE <- TRUE. Missing:\n",
        paste(paths[!file.exists(paths)], collapse = "\n"), call. = FALSE)
    }
    if (normalizePath(PREPARED_DIR) != normalizePath(profile_dir)) {
      if (!all(file.copy(paths, file.path(profile_dir, files), overwrite = OVERWRITE))) {
        stop("Could not copy the complete prepared output set.", call. = FALSE)
      }
    }
  }

  master <- read_tsv(file.path(profile_dir, "gene_vulnerability_long.tsv.gz"))
  consensus <- read_tsv(file.path(profile_dir, "MH_vulnerability.tsv"))
  bins <- read_tsv(file.path(profile_dir, "vulnerability_bins.tsv.gz"))
  curves <- read_tsv(file.path(profile_dir, "vulnerability_curves.tsv.gz"))
  settings <- read_tsv(file.path(profile_dir, "Analysis_settings.tsv"))
  require_columns(master, c("PAO1_ID", "comparison_id", "severity", "sensitivity_y_pred",
    "EK50", "Emax", "minimum_mismatch_y_pred", "n_points", "n_unique_efficacy", "n_bins"), "Script 11 metrics")
  require_columns(curves, c("PAO1_ID", "comparison_id", "dose", "p", "pmin", "pmax"), "Script 11 curves")
  require_columns(bins, c("PAO1_ID", "comparison_id", "n_bin"), "Script 11 bins")
  if (!setequal(master$comparison_id, manifest$comparison_id)) {
    stop("The metrics do not contain exactly the 21 selected comparisons.", call. = FALSE)
  }
  keys <- c("comparison_id", "PAO1_ID")
  if (anyDuplicated(row_keys(master, keys))) stop("Duplicate gene/comparison metrics.")
  if (!nrow(curves)) stop("The curve file is empty. Recalculate with EXPORT_CURVES enabled.")

  # Prepared results must have the same numeric rules and source inputs as the
  # currently supplied routine. This also catches a saved run from before the
  # drc anchor correction. Runtime versions are recorded, not forced to match.
  for (i in which(settings$section == "setting")) {
    setting <- settings$item[i]
    if (!exists(setting, envir = analysis, inherits = FALSE)) next
    wanted <- paste(get(setting, envir = analysis), collapse = ",")
    if (setting == "EXPORT_CURVES") wanted <- "TRUE"
    if (settings$value[i] != wanted) stop("Prepared setting differs: ", setting, call. = FALSE)
  }
  inputs <- settings[section == "input_md5"]
  if (any(!file.exists(inputs$item)) || any(unname(tools::md5sum(inputs$item)) != inputs$value)) {
    stop("The recorded script 11 inputs differ from the current files. Recalculate the profiles.", call. = FALSE)
  }

  # 4. Check that the supplied curves and bins belong to these descriptors.
  # EK50 is reconstructed with the same R helper,
  # then receives the same mismatch-support and information requirements.
  checks <- list()
  master_keys <- row_keys(master, keys)
  if (length(setdiff(row_keys(curves, keys), master_keys))) stop("Curves contain unknown profile identifiers.")
  curve_summary <- curves[, {
    estimate <- analysis$ek50_from_prediction(as.data.frame(.SD))
    grid_ok <- .N == length(analysis$EK50_GRID) &&
      all(abs(sort(dose) - analysis$EK50_GRID) <= NUMERIC_TOLERANCE)
    list(Emax = estimate$Emax, EK50 = estimate$EK50, grid_matches = grid_ok)
  }, by = keys, .SDcols = c("dose", "p")]
  if (any(!curve_summary$grid_matches)) stop("Incomplete or inconsistent curve prediction grids.")
  index <- match(row_keys(curve_summary, keys), master_keys)
  below_support <- is.finite(curve_summary$EK50) & is.finite(master$minimum_mismatch_y_pred[index]) &
    curve_summary$EK50 < master$minimum_mismatch_y_pred[index]
  too_sparse <- master$n_points[index] < analysis$MIN_POINTS_EK50 |
    master$n_unique_efficacy[index] < analysis$MIN_UNIQUE_EFFICACY_EK50
  curve_summary$EK50[below_support | too_sparse] <- NA_real_
  expected_curve <- master[is.finite(Emax) | master_keys %in% row_keys(curve_summary, keys)]
  checks[["curves"]] <- compare_fields(expected_curve, curve_summary, keys,
    c(Emax = "Emax", EK50 = "EK50"), "Internal consistency", "Curve endpoints and half-effect crossings")
  bin_summary <- bins[, .(n_points = sum(n_bin), n_bins = .N), by = keys]
  checks[["bins"]] <- compare_fields(master[n_points > 0], bin_summary, keys,
    c(n_points = "n_points", n_bins = "n_bins"), "Internal consistency", "Binned guide counts")

  # 5. Compare the main measures to the reference workbooks, including NA
  # patterns and supporting batch counts. Consensus is checked against S5;
  # B3 MH/FBS per-comparison values and their statuses are checked against S7.

    reference_s5 <- read_reference(REFERENCE_S5, "MH_vulnerability")
  consensus_fields <- c("control_median_severity", "control_median_sensitivity", "control_median_EK50",
    "n_control_severity_estimates", "n_control_sensitivity_estimates", "n_control_EK50_estimates")
  checks[["S5"]] <- compare_fields(reference_s5, consensus, "PAO1_ID",
    stats::setNames(consensus_fields, consensus_fields), REFERENCE_LABEL, "S5 MH_vulnerability")
  reference_s7 <- read_reference(REFERENCE_S7, "Sev_Sens_EK50_MH_FBS_vs_T0")
  for (environment in c("MH", "FBS")) {
    comparison <- if (environment == "MH") "B3_None_T1_vs_T0" else "B3_FBS_60_T1_vs_None_T0"
    fields <- stats::setNames(c("severity", "sensitivity_y_pred", "EK50", "sensitivity_status", "EK50_status"),
      paste0(environment, c("_medLFC_vs_T0", "_sensitivity", "_EK50", "_sensitivity_status", "_EK50_status")))
    checks[[paste0("S7_", environment)]] <- compare_fields(reference_s7, master[comparison_id == comparison],
      "PAO1_ID", fields, REFERENCE_LABEL, paste("S7", environment),
      text_fields = paste0(environment, c("_sensitivity_status", "_EK50_status")))
  }

  # S8's exploratory candidates are a separate script 17 analysis with its own
  # guide filtering and directional thresholds. Check them against script 17's
  # results, never against the general script 11 vulnerability profiles.
  candidate_checked <- file.exists(REFERENCE_S8) && file.exists(CANDIDATE_METRICS)
  if (candidate_checked) {
    candidates <- read_tsv(CANDIDATE_METRICS)
    reference_s8 <- read_reference(REFERENCE_S8, "Mismatch_based_evidence")
    checks[["S8"]] <- compare_fields(reference_s8, candidates, keys,
      c("interaction_threshold (sensitivity)" = "interaction_threshold (sensitivity)", EC50 = "EC50", Emax = "Emax"),
      REFERENCE_LABEL, "S8 separate script 17 candidates")
  } else {
    message("S8 candidate check skipped: supply both REFERENCE_S8 and CANDIDATE_METRICS to include it.")
  }

  # 6. Save the checks and an explicit comparison-ID hand-off. The original
  # script 11 columns stay intact; the browser joins them through this mapping.
  summary <- data.table::rbindlist(lapply(checks, `[[`, "summary"))
  differences <- data.table::rbindlist(lapply(checks, `[[`, "differences"), use.names = TRUE, fill = TRUE)
  if (!ncol(differences)) differences <- data.table::data.table(source = character(), sheet = character(),
    metric = character(), comparison_id = character(), PAO1_ID = character(), reference_value = character(),
    calculated_value = character(), absolute_difference = numeric(), reason = character())
  if (!candidate_checked) summary <- data.table::rbindlist(list(summary, data.table::data.table(
    source = REFERENCE_LABEL, sheet = "S8 separate script 17 candidates", metric = "EC50/Emax/threshold",
    status = "NOT_CHECKED")), use.names = TRUE, fill = TRUE)
  write_tsv(manifest, file.path(OUTPUT_DIR, "browser_comparisons.tsv"))
  write_tsv(summary, file.path(OUTPUT_DIR, "agreement_summary.tsv"))
  write_tsv(differences, file.path(OUTPUT_DIR, "agreement_differences.tsv.gz"))
  source_paths <- c(VULNERABILITY_SCRIPT, REFERENCE_S5, REFERENCE_S7,
    if (candidate_checked) c(REFERENCE_S8, CANDIDATE_METRICS))
  provenance <- data.table::data.table(section = "source_md5", item = source_paths,
    value = unname(tools::md5sum(source_paths)))
  provenance <- data.table::rbindlist(list(provenance, data.table::data.table(section = "export",
    item = c("reference_label", "recalculated", "numeric_tolerance", "preprint_DOI", "R", packages),
    value = c(REFERENCE_LABEL, as.character(RECALCULATE), as.character(NUMERIC_TOLERANCE),
      "10.64898/2026.11.01.763562", R.version.string,
      vapply(packages, function(p) as.character(utils::packageVersion(p)), character(1))))))
  write_tsv(provenance, file.path(OUTPUT_DIR, "export_settings.tsv"))
  if (!file.copy(VULNERABILITY_SCRIPT, file.path(OUTPUT_DIR, "source_11_AMG_gene_vulnerability.R"), overwrite = TRUE)) {
    stop("Could not retain the exact calculation source with the exported results.")
  }

  # Package just the browser hand-off and its checks, not raw reads or guide
  # matrices. 
  if (nzchar(Sys.which("zip"))) {
    old_directory <- getwd()
    on.exit(setwd(old_directory), add = TRUE)
    setwd(OUTPUT_DIR)
    zip_name <- "PseudoBrowser_profiles.zip"
    if (file.exists(zip_name)) unlink(zip_name)
    export_files <- c(file.path("profiles", files), "browser_comparisons.tsv", "agreement_summary.tsv",
      "agreement_differences.tsv.gz", "export_settings.tsv", "source_11_AMG_gene_vulnerability.R")
    zip_status <- utils::zip(zip_name, export_files, flags = "-q")
    setwd(old_directory)
    if (!is.null(zip_status) && zip_status != 0L) stop("The export succeeded but ZIP creation failed.")
  } else {
    message("The system zip program is unavailable. Zip this complete output folder manually: ", OUTPUT_DIR)
  }
  print(as.data.frame(summary), row.names = FALSE)
  if (any(summary$status == "FAIL")) {
    warning("Agreement differences were found.", call. = FALSE)
  } else {
    message("All performed agreement checks passed. Reference scope: ", REFERENCE_LABEL)
  }
  message("Underlying descriptors, bins and curves: ", profile_dir,
    "\nAgreement checks: ", file.path(OUTPUT_DIR, "agreement_summary.tsv"),
    "\nDifferences: ", file.path(OUTPUT_DIR, "agreement_differences.tsv.gz"))
  invisible(list(profile_dir = profile_dir, agreement = summary))
}

main()
