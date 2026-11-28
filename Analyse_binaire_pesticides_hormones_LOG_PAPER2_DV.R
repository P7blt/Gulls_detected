# =============================================================================
# BINARY PESTICIDE DETECTION AND CIRCULATING ENDOCRINE VARIABLES (2022–2023)
# Bellot et al. | Reproducible analysis for the manuscript
# =============================================================================
# Scope: detection (Detected / Not detected) in four biological matrices ONLY.
# Analyses and figures retained are those in manuscript Section 2.7.1.
# No pooled heatmap without SMI is calculated or displayed.
# This script reproduces Figure 1, Table 1, Figure 2, and associated
# supplementary tables. Continuous PEI, plasma sums, and RDA are NOT included.
# Fix (2026-11-27): unambiguous hormone metadata lookup in fit_binary();
# previously DHT, E2 and the two ratios were accidentally omitted from tables.
#
# Main analytical choices (matching the manuscript):
#   * 10 quantified hormones and two ratios, analysed on the log10 scale;
#   * E2 below LOD for individual 23RBG19 replaced with 0.0006 ng/mL;
#   * SMI estimated by sex-specific SMA slopes and standardized within sex;
#   * detection = >=1 of seven pesticides above LOD in a given matrix;
#   * pooled models: response ~ detection + sex + SMI + year (Figure 1);
#   * sex-specific models: response ~ detection + SMI + year;
#   * BH-FDR by endocrine group x sex x matrix (Table 1, Figure 2);
#   * all models fitted with year as a FIXED factor (no model selection).
#
# Run in RStudio using Source, or source("Analyse_binaire_pesticides_hormones_LOG_PAPER2.R")
# All model results/tables are printed to the Console; plots use the RStudio Plots pane.
# The Console transcript is saved to Paper 2 as a .txt file (no CSV/PDF/plot exports).
# Required source files and dependencies are listed in README.md.
# =============================================================================

# 0. Packages and paths ------------------------------------------------------
# Designed for RStudio: direct Console output and direct Plots display.
# The initial long CHECK1 script used sink() for log files. A sink left open by
# a failed/partial run hides all print() and cat() outputs, so restore Console.
if (sink.number(type = "message") != 2L) sink(type = "message")
while (sink.number(type = "output") > 0L) sink(type = "output")


# Capture all printed console output in a dated .txt file WHILE preserving
# normal display in RStudio's Console. The Plots pane works as before.
# Messages and warnings are additionally copied into the log.
# Save the transcript in the same "Paper 2" folder as the hormone TXT files.
paper2_dir <- "C:/Users/Utilisateur/OneDrive - UQAM/Ordinateur/Bureau/Paper 2"
if (!dir.exists(paper2_dir)) {
  stop("Paper 2 folder not found: ", paper2_dir)
}
console_log_file <- file.path(
  paper2_dir,
  paste0("Sorties_analyse_binaire_", format(Sys.time(), "%Y-%m-%d_%H-%M-%S"), ".txt")
)
console_log_connection <- file(console_log_file, open = "wt", encoding = "UTF-8")
sink(console_log_connection, type = "output", split = TRUE)
console_log_error <- NULL

tryCatch(
  withCallingHandlers({
cat("\nStarting binary pesticide-detection analysis...\n")

# Send plots to RStudio's Plots pane, including when another graphics device
# (e.g. a PDF opened in an earlier analysis) is currently active.
if (identical(Sys.getenv("RSTUDIO"), "1")) {
  options(device = "RStudioGD")
}
plot_in_rstudio <- function(plot_object, label) {
  if (identical(Sys.getenv("RSTUDIO"), "1")) {
    existing <- grDevices::dev.list()
    if (!is.null(existing)) {
      idx <- which(names(existing) == "RStudioGD")
      if (length(idx)) grDevices::dev.set(existing[idx[1L]])
    }
  }
  print(plot_object)
  cat(label, " displayed in Plots.\n", sep = "")
  invisible(plot_object)
}

# The complete results for the 96 sex-specific models are printed by default.
# Set to FALSE only if you prefer a shorter console output.
PRINT_ALL_96_MODELS <- TRUE

packages <- c("dplyr", "tidyr", "tibble", "stringr", "broom",
              "ggplot2", "ggeffects", "patchwork")
missing_packages <- setdiff(packages, rownames(installed.packages()))
if (length(missing_packages)) {
  stop("Install the missing packages: ", paste(missing_packages, collapse = ", "))
}
invisible(lapply(packages, library, character.only = TRUE))

# Original input locations from CHECK1_COMPLET_CORRIGE_FINAL(1).R.
# Paths are intentionally identical to the original script. No file chooser,
# relative paths, data/ directory, or automatic file search is used.
file_hormones <- "C:/Users/Utilisateur/OneDrive - UQAM/Ordinateur/Bureau/Paper 2/Hormones without HT.txt"
file_pesticides <- "C:/Users/Utilisateur/OneDrive - UQAM/Post-doc_Goélands_Pauline_Bellot_2024/Analyse_paysage_Goélands/Papiers_1_pesticides.txt"
file_morpho <- "C:/Users/Utilisateur/OneDrive - UQAM/Ordinateur/Bureau/Paper 2/morpho .txt"
file_thyroid <- "C:/Users/Utilisateur/OneDrive - UQAM/Ordinateur/Bureau/Paper 2/Thyroid hormones only.txt"

files <- c(
  hormones = file_hormones,
  thyroid = file_thyroid,
  pesticides = file_pesticides,
  morphology = file_morpho
)
missing_files <- files[!file.exists(files)]
if (length(missing_files)) {
  stop("Input file(s) missing at the ORIGINAL locations:\n",
       paste(names(missing_files), missing_files, sep = ": ", collapse = "\n"),
       "\nCheck that OneDrive is synchronized and these files still exist.")
}
cat("\nSource data files (original paths):\n")
print(files)
script_dir <- getwd()  # only used for informational Console output

# 1. Metadata and helper functions ------------------------------------------
matrices <- c("Estomac", "Guano", "Foie", "Plasma")
matrix_labels <- c(Estomac = "Stomach content", Guano = "Guano",
                   Foie = "Liver", Plasma = "Plasma")
sex_labels <- c(F = "Female", M = "Male")

hormone_info <- tibble::tribble(
  ~variable,                      ~hormone,                         ~endocrine_group,
  "Testosterone",                  "Testosterone",                    "Sex steroids",
  "X5a.Dihydrotestosterone",       "5α-Dihydrotestosterone",         "Sex steroids",
  "Progesterone",                  "Progesterone",                    "Sex steroids",
  "E2.17b.estradiol.",             "17β-Estradiol (E2)",             "Sex steroids",
  "Cortisol",                      "Cortisol",                        "Glucocorticoids",
  "Cortisone",                     "Cortisone",                       "Glucocorticoids",
  "Corticosterone",                "Corticosterone",                 "Glucocorticoids",
  "Ratio_Cortisol_Corticosterone", "Cortisol/Corticosterone ratio",  "Glucocorticoids",
  "rT3",                           "rT3",                            "Thyroid hormones",
  "T3",                            "T3",                             "Thyroid hormones",
  "T4",                            "T4",                             "Thyroid hormones",
  "Ratio_T3_T4",                   "T3/T4 ratio",                    "Thyroid hormones"
)
measured_hormones <- hormone_info$variable[!grepl("^Ratio_", hormone_info$variable)]
pesticides_7 <- c("Acetamiprid", "Carbendazim", "Chlorantraniliprole",
                  "Clothianidin", "Imidacloprid", "Pyrimethanil", "Thiabendazole")
group_order <- c("Sex steroids", "Glucocorticoids", "Thyroid hormones")
report_hormone_order <- c("5α-Dihydrotestosterone", "Testosterone", "Progesterone",
                          "17β-Estradiol (E2)", "Cortisol", "Cortisone",
                          "Corticosterone", "Cortisol/Corticosterone ratio",
                          "rT3", "T3", "T4", "T3/T4 ratio")

clean_id <- function(x) gsub("\\s+", "", trimws(as.character(x)))
find_year <- function(d) {
  out <- names(d)[grepl("^(ann[eé]?e?s?|year|years)$", names(d), ignore.case = TRUE)]
  if (!length(out)) stop("Cannot find the year column.")
  out[1]
}
as_numeric <- function(x) {
  x <- trimws(as.character(x))
  x[tolower(x) %in% c("", "na", "nd", "n.d.")] <- NA_character_
  suppressWarnings(as.numeric(gsub(",", ".", x, fixed = TRUE)))
}
as_pesticide <- function(x) {
  x <- trimws(as.character(x))
  x[grepl("(?i)^(nd|n\\.d\\.|<lod|not detected)$", x, perl = TRUE)] <- "0"
  suppressWarnings(as.numeric(gsub(",", ".", x, fixed = TRUE)))
}
z_score <- function(x) {
  if (sum(is.finite(x)) < 2 || !is.finite(sd(x, na.rm = TRUE)) ||
      sd(x, na.rm = TRUE) == 0) stop("Cannot standardize a constant variable.")
  as.numeric(scale(x))
}
sma_slope <- function(log_mass, log_length) {
  r <- cor(log_length, log_mass)
  if (!is.finite(r) || r == 0 || sd(log_length) == 0) {
    stop("Cannot calculate the sex-specific SMA slope.")
  }
  sign(r) * sd(log_mass) / sd(log_length)
}
console_section <- function(title) {
  cat("\n", strrep("=", 72), "\n", title, "\n",
      strrep("=", 72), "\n", sep = "")
}
print_console_table <- function(x) {
  print.data.frame(as.data.frame(x), row.names = FALSE, right = FALSE)
}
console_section("Inputs")
cat("Working directory: ", normalizePath(getwd(), winslash = "/"), "\n", sep = "")
cat("Script directory: ", script_dir, "\n", sep = "")

# 2. Data preparation (as described in Materials and Methods) ----------------
# 2.1 Hormones, corrected thyroid data, and one below-LOD E2 value
hormones <- read.delim(files["hormones"], sep = "\t", header = TRUE,
                       check.names = TRUE, fileEncoding = "UTF-8") %>%
  dplyr::mutate(ID_clean = clean_id(ID))
hormones$Annee <- as.character(hormones[[find_year(hormones)]])
hormones <- dplyr::filter(hormones, Annee %in% c("2022", "2023"))

thyroid <- read.table(files["thyroid"], sep = "\t", header = TRUE,
                      check.names = FALSE, stringsAsFactors = FALSE) %>%
  dplyr::mutate(
    ID_clean = stringr::str_extract(toupper(as.character(ID)), "2[23](RBG|GBC)[0-9]+"),
    Annee = dplyr::case_when(
      stringr::str_starts(ID_clean, "22") ~ "2022",
      stringr::str_starts(ID_clean, "23") ~ "2023",
      TRUE ~ NA_character_
    ),
    rT3 = as_numeric(rt3), T3 = as_numeric(T3), T4 = as_numeric(T4)
  ) %>%
  dplyr::select(ID_clean, Annee, rT3, T3, T4)
if (anyNA(thyroid$ID_clean) || anyNA(thyroid$Annee) ||
    anyDuplicated(thyroid[c("ID_clean", "Annee")])) {
  stop("Invalid, missing, or duplicate thyroid ID/year keys.")
}
if (anyDuplicated(hormones[c("ID_clean", "Annee")])) {
  stop("Duplicate hormone ID/year keys.")
}

n_before <- nrow(hormones)
hormones <- hormones %>%
  dplyr::select(-dplyr::any_of(c("rT3", "rt3", "T3", "T4"))) %>%
  dplyr::left_join(thyroid, by = c("ID_clean", "Annee"))
stopifnot(nrow(hormones) == n_before)
if (!all(measured_hormones %in% names(hormones))) {
  stop("Missing hormone columns: ",
       paste(setdiff(measured_hormones, names(hormones)), collapse = ", "))
}
hormones <- hormones %>%
  dplyr::mutate(dplyr::across(dplyr::all_of(measured_hormones), as_numeric))

# Only one censored hormone measurement; no other hormone imputation.
e2_row <- which(hormones$ID_clean == "23RBG19")
if (length(e2_row) != 1L || is.na(hormones$E2.17b.estradiol.[e2_row]) ||
    !hormones$E2.17b.estradiol.[e2_row] %in% c(0, 0.0006)) {
  stop("Check the reported E2 < LOD value for 23RBG19.")
}
hormones$E2.17b.estradiol.[e2_row] <- 0.0006

hormones <- hormones %>%
  dplyr::mutate(
    Ratio_T3_T4 = dplyr::if_else(T3 > 0 & T4 > 0, T3 / T4, NA_real_),
    Ratio_Cortisol_Corticosterone = dplyr::if_else(
      Cortisol > 0 & Corticosterone > 0, Cortisol / Corticosterone, NA_real_)
  )
for (h in hormone_info$variable) {
  x <- hormones[[h]]
  hormones[[paste0(h, "_log")]] <- ifelse(is.finite(x) & x > 0, log10(x), NA_real_)
}

# 2.2 Morphometry and sex-specific scaled mass index (Peig & Green, 2009)
morphology <- read.table(files["morphology"], sep = "\t", header = TRUE,
                         stringsAsFactors = FALSE, fileEncoding = "latin1") %>%
  dplyr::rename(
    Mass_g = Masse..g., Culmen_mm = Culmen..mm.,
    Beak_depth_mm = Ep..Bec..mm.
  ) %>%
  dplyr::mutate(
    ID_clean = clean_id(ID.oiseau), Annee = as.character(Annee),
    Sexe = as.character(Sexe),
    Mass_g = as_numeric(Mass_g), Culmen_mm = as_numeric(Culmen_mm),
    Beak_depth_mm = as_numeric(Beak_depth_mm)
  ) %>%
  dplyr::filter(Annee %in% c("2022", "2023"), Sexe %in% c("F", "M"))

# If multiple records exist for an individual, follow the original one-record
# convention but stop on contradictory sex, mass, or size measurements.
conflicts <- morphology %>%
  dplyr::group_by(ID_clean, Annee) %>%
  dplyr::summarise(n_profiles = dplyr::n_distinct(
    paste(Sexe, Mass_g, Culmen_mm, Beak_depth_mm, sep = "|")),
    .groups = "drop") %>%
  dplyr::filter(n_profiles > 1)
if (nrow(conflicts)) stop("Conflicting morphology records for the same bird/year.")
morphology <- dplyr::distinct(morphology, ID_clean, Annee, .keep_all = TRUE)

smi_data <- dplyr::bind_rows(lapply(c("F", "M"), function(sex) {
  d <- dplyr::filter(morphology, Sexe == sex)
  length_variable <- if (sex == "F") "Beak_depth_mm" else "Culmen_mm"
  d <- d %>%
    dplyr::filter(is.finite(Mass_g), Mass_g > 0,
                  is.finite(.data[[length_variable]]), .data[[length_variable]] > 0)
  if (nrow(d) < 3L) stop("Insufficient morphology data for sex ", sex)
  exponent <- sma_slope(log(d$Mass_g), log(d[[length_variable]]))
  reference_length <- mean(d[[length_variable]])
  d$SMI <- d$Mass_g * (reference_length / d[[length_variable]]) ^ exponent
  d$SMI_std <- z_score(d$SMI)
  message(sex, " : SMA slope = ", round(exponent, 4),
          "; reference length = ", round(reference_length, 3), " mm")
  dplyr::select(d, ID_clean, Annee, Sexe, SMI, SMI_std)
}))

hormones <- hormones %>%
  dplyr::select(-dplyr::any_of(c("Sexe", "SMI", "SMI_std"))) %>%
  dplyr::left_join(smi_data, by = c("ID_clean", "Annee"))

# 2.3 Pesticides: seven target compounds and matrix-specific binary detection
pesticide_lines <- readLines(files["pesticides"], encoding = "latin1", warn = FALSE)
pesticides <- read.table(
  textConnection(iconv(pesticide_lines, from = "latin1", to = "UTF-8", sub = "")),
  sep = "\t", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE
)
# The supplied file contains a trailing space in 'Thiabendazole ' and some
# 'Foie ' matrix labels. Normalize both before selecting the seven analytes.
names(pesticides) <- trimws(names(pesticides))
if (anyDuplicated(names(pesticides))) stop("Duplicate pesticide columns after trimming.")
pesticide_year_column <- find_year(pesticides)
pesticides <- pesticides %>%
  dplyr::mutate(
    ID_clean = clean_id(ID),
    Annee = as.character(.data[[pesticide_year_column]]),
    Matrice = tolower(trimws(as.character(Matrice))),
    Matrice = dplyr::case_when(
      grepl("est", Matrice) ~ "Estomac",
      grepl("gua", Matrice) ~ "Guano",
      grepl("foi", Matrice) ~ "Foie",
      grepl("pla", Matrice) ~ "Plasma",
      TRUE ~ Matrice
    )
  ) %>%
  dplyr::filter(Annee %in% c("2022", "2023"), Matrice %in% matrices)

# Preserve spelling variants in the original laboratory data.
for (target in c("Clothianidin", "Imidacloprid")) {
  candidates <- if (target == "Clothianidin") {
    c("Chlotianidine", "Clothianidin")
  } else {
    c("Imidaclopride", "Imidacloprid")
  }
  source_name <- intersect(candidates, names(pesticides))
  if (length(source_name)) pesticides[[target]] <- pesticides[[source_name[1]]]
}
if (!all(pesticides_7 %in% names(pesticides))) {
  stop("Missing pesticide columns: ",
       paste(setdiff(pesticides_7, names(pesticides)), collapse = ", "))
}
pesticides <- pesticides %>%
  dplyr::mutate(dplyr::across(dplyr::all_of(pesticides_7), as_pesticide))

binary_detection <- pesticides %>%
  dplyr::select(ID_clean, Annee, Matrice, dplyr::all_of(pesticides_7)) %>%
  dplyr::mutate(
    n_evaluable = rowSums(!is.na(dplyr::pick(dplyr::all_of(pesticides_7)))),
    n_detected = rowSums(dplyr::pick(dplyr::all_of(pesticides_7)) > 0, na.rm = TRUE),
    Detection = dplyr::case_when(
      n_evaluable == 0 ~ NA_character_,
      n_detected > 0 ~ "Detected",
      TRUE ~ "Not detected"
    )
  ) %>%
  dplyr::select(ID_clean, Annee, Matrice, Detection, n_evaluable, n_detected)
if (anyDuplicated(binary_detection[c("ID_clean", "Annee", "Matrice")])) {
  stop("Duplicate pesticide records for individual/year/matrix.")
}
partial_records <- binary_detection %>%
  dplyr::filter(n_evaluable > 0, n_evaluable < length(pesticides_7))
if (nrow(partial_records)) {
  warning(nrow(partial_records), " partially measured pesticide record(s): ",
          "original convention is retained (no detections among measured ",
          "compounds = Not detected). Review before publication.")
  console_section("Input quality check — Partially measured pesticide records")
  print_console_table(partial_records)
}

# One row per bird x matrix, as in the original code.
data_binary <- hormones %>%
  dplyr::left_join(binary_detection, by = c("ID_clean", "Annee")) %>%
  dplyr::filter(!is.na(Matrice)) %>%
  dplyr::mutate(
    Sexe = factor(Sexe, levels = c("F", "M")),
    Annee = factor(Annee, levels = c("2022", "2023")),
    Detection = factor(Detection, levels = c("Not detected", "Detected"))
  )
if (anyDuplicated(data_binary[c("ID_clean", "Annee", "Matrice")])) {
  stop("Analysis dataset has duplicated bird/year/matrix records.")
}
console_section("Data preparation completed")
cat("Individuals: ", dplyr::n_distinct(data_binary$ID_clean),
    " | Bird-by-matrix observations: ", nrow(data_binary), "\n", sep = "")
cat("Females: ", sum(!duplicated(data_binary$ID_clean) & data_binary$Sexe == "F"),
    " | Males: ", sum(!duplicated(data_binary$ID_clean) & data_binary$Sexe == "M"),
    "\n", sep = "")

# 3. Statistical models: shared fitting function -----------------------------
# Each bird is included only once in each separate hormone x matrix model.
# The model is NOT a pooled multi-matrix regression.
fit_binary <- function(hormone, matrix, sex = NULL) {
  response <- paste0(hormone, "_log")
  d <- data_binary %>%
    dplyr::filter(Matrice == matrix) %>%
    dplyr::select(ID_clean, Annee, Sexe, Detection, SMI_std,
                  y = dplyr::all_of(response)) %>%
    tidyr::drop_na()
  if (!is.null(sex)) d <- dplyr::filter(d, Sexe == sex)
  d <- droplevels(d)
  if (nrow(d) < 10 || dplyr::n_distinct(d$Detection) < 2 ||
      dplyr::n_distinct(d$Annee) < 2 ||
      (is.null(sex) && dplyr::n_distinct(d$Sexe) < 2)) {
    stop("Cannot fit model: ", hormone, ", ", matrix, ", ", sex %||% "All")
  }
  f <- if (is.null(sex)) y ~ Detection + Sexe + SMI_std + Annee else
    y ~ Detection + SMI_std + Annee
  model <- stats::lm(f, data = d)
  if (model$rank < length(stats::coef(model))) {
    stop("Rank-deficient model: ", hormone, ", ", matrix, ", ", sex %||% "All")
  }
  effect <- broom::tidy(model, conf.int = TRUE) %>%
    dplyr::filter(term == "DetectionDetected")
  if (nrow(effect) != 1) stop("Missing pesticide detection coefficient.")
  # IMPORTANT: `hormone` is also a COLUMN of hormone_info.
  # A dplyr::filter(variable == hormone) comparison would silently compare
  # TWO COLUMNS and discard DHT, E2, and the two derived ratios.
  # Use explicit base-R indexing to select by the FUNCTION ARGUMENT instead.
  info <- hormone_info[hormone_info$variable == hormone, , drop = FALSE]
  if (nrow(info) != 1L) {
    stop("Expected exactly one metadata row for hormone: ", hormone)
  }
  row <- tibble::tibble(
    `Endocrine group` = info$endocrine_group,
    Hormone = info$hormone,
    Matrix = matrix,
    Sex = if (is.null(sex)) "All" else sex,
    n = nrow(d), beta = effect$estimate,
    conf.low = effect$conf.low, conf.high = effect$conf.high,
    t = effect$statistic, raw_p = effect$p.value
  )
  list(model = model, data = d, result = row)
}
`%||%` <- function(a, b) if (is.null(a)) b else a

# 4. Pooled detection models and Figure 1 ------------------------------------
# SINGLE Figure 1 specification, matching manuscript Section 2.7.1:
#   log10(response) ~ pesticide detection + sex + standardized SMI + year.
# The alternative pooled model WITHOUT SMI is intentionally excluded.
pooled_fits <- list()
for (matrix in matrices) for (h in hormone_info$variable) {
  key <- paste("All", matrix, h, sep = "__")
  pooled_fits[[key]] <- fit_binary(h, matrix)
}
pooled_results <- dplyr::bind_rows(lapply(pooled_fits, `[[`, "result"))
cat("Pooled models produced: ", nrow(pooled_results), " / 48\n", sep = "")
if (nrow(pooled_results) != 48L) {
  stop("Expected 48 pooled hormone-by-matrix results, obtained ", nrow(pooled_results),
       ". Check hormone metadata selection in fit_binary().")
}
console_section("Figure 1 — Pooled detection models (sex + SMI + year)")
cat("Models fitted: ", nrow(pooled_results),
    " | Raw p < 0.05: ", sum(pooled_results$raw_p < 0.05),
    " | 0.05 <= raw p < 0.10: ",
    sum(pooled_results$raw_p >= 0.05 & pooled_results$raw_p < 0.10), "\n", sep = "")
cat("Pooled associations with raw p < 0.10:\n")
print_console_table(pooled_results %>%
  dplyr::filter(raw_p < 0.10) %>%
  dplyr::mutate(beta = round(beta, 3), raw_p = round(raw_p, 4)) %>%
  dplyr::select(`Endocrine group`, Hormone, Matrix, n, beta, t, raw_p))
cat("\nComplete pooled models (48 hormone–matrix combinations):\n")
print_console_table(pooled_results %>%
  dplyr::mutate(beta = round(beta, 3), t = round(t, 3),
                raw_p = round(raw_p, 4),
                CI = sprintf("[%.3f, %.3f]", conf.low, conf.high)) %>%
  dplyr::select(`Endocrine group`, Hormone, Matrix, n, beta, CI, t, raw_p))

heatmap_hormones <- c("17β-Estradiol (E2)", "Progesterone", "5α-Dihydrotestosterone",
                      "Testosterone", "Cortisol", "Cortisone", "Corticosterone",
                      "Cortisol/Corticosterone ratio", "rT3", "T3", "T4", "T3/T4 ratio")
heatmap_data <- pooled_results %>%
  dplyr::mutate(
    Hormone = dplyr::recode(Hormone,
      "Cortisol/Corticosterone ratio" = "Cortisol:Corticosterone",
      "T3/T4 ratio" = "T3:T4"),
    Hormone = factor(Hormone, levels = gsub("/Corticosterone ratio", ":Corticosterone",
      sub("T3/T4 ratio", "T3:T4", heatmap_hormones, fixed = TRUE), fixed = TRUE)),
    Matrix = factor(Matrix, levels = matrices, labels = unname(matrix_labels[matrices])),
    `Endocrine group` = factor(`Endocrine group`, levels = group_order),
    annotation = dplyr::case_when(raw_p < 0.05 ~ "<0.05",
                                   raw_p < 0.10 ~ "<0.10", TRUE ~ "")
  )

heat_max <- max(abs(heatmap_data$t))
figure_1 <- ggplot2::ggplot(heatmap_data,
                            ggplot2::aes(x = Hormone, y = Matrix, fill = t)) +
  ggplot2::geom_tile(color = "white", linewidth = 0.9) +
  ggplot2::geom_text(ggplot2::aes(label = annotation), size = 4.2,
                     fontface = "bold", color = "grey10") +
  ggplot2::facet_grid(. ~ `Endocrine group`, scales = "free_x", space = "free_x") +
  ggplot2::scale_fill_gradient2(low = "#3A6EA5", mid = "#F7F3EC",
                                high = "#B2182B", midpoint = 0,
                                limits = c(-heat_max, heat_max), name = "t-value") +
  ggplot2::labs(x = NULL, y = NULL) +
  ggplot2::theme_minimal(base_size = 14) +
  ggplot2::theme(
    strip.background = ggplot2::element_rect(fill = "grey30", color = NA),
    strip.text = ggplot2::element_text(color = "white", face = "bold"),
    axis.text.x = ggplot2::element_text(angle = 30, hjust = 1, face = "bold"),
    axis.text.y = ggplot2::element_text(face = "bold"),
    panel.grid = ggplot2::element_blank()
  )
# Explicitly draw in RStudio's Plots tab, even when run with source().
plot_in_rstudio(figure_1, "Figure 1 — pooled heatmap")

# 5. Sex-specific models, Table 1, and BH-FDR --------------------------------
sex_fits <- list()
for (sex in c("F", "M")) for (matrix in matrices) {
  for (h in hormone_info$variable) {
    key <- paste(sex, matrix, h, sep = "__")
    sex_fits[[key]] <- fit_binary(h, matrix, sex)
  }
}
sex_results <- dplyr::bind_rows(lapply(sex_fits, `[[`, "result")) %>%
  dplyr::group_by(`Endocrine group`, Sex, Matrix) %>%
  dplyr::mutate(fdr_p = p.adjust(raw_p, method = "BH")) %>%
  dplyr::ungroup()
cat("Sex-specific models produced: ", nrow(sex_results), " / 96\n", sep = "")
if (nrow(sex_results) != 96L) {
  stop("Expected 96 sex-specific hormone-by-matrix results, obtained ",
       nrow(sex_results), ".")
}

# Exactly four tests per endocrine group x sex x matrix (24 families).
fdr_families <- sex_results %>%
  dplyr::count(`Endocrine group`, Sex, Matrix, name = "n_tests")
stopifnot(nrow(fdr_families) == 24L, all(fdr_families$n_tests == 4L))

format_model_table <- function(x, include_sex = TRUE) {
  z <- x %>%
    dplyr::mutate(
      `Endocrine group` = factor(`Endocrine group`, levels = group_order),
      Hormone = factor(Hormone, levels = report_hormone_order),
      Matrix = factor(Matrix, levels = matrices,
                      labels = unname(matrix_labels[matrices])),
      Sex = dplyr::recode(Sex, F = "Female", M = "Male"),
      `β` = sprintf("%.3f", beta),
      `95% CI` = sprintf("[%.3f, %.3f]", conf.low, conf.high),
      `Raw p-value` = sprintf("%.3f", raw_p),
      `FDR-adjusted p` = sprintf("%.3f", fdr_p)
    ) %>%
    dplyr::arrange(`Endocrine group`, Hormone, Matrix, Sex) %>%
    dplyr::select(`Endocrine group`, Hormone, Matrix, Sex, n, `β`,
                  `95% CI`, `Raw p-value`, `FDR-adjusted p`) %>%
    dplyr::mutate(dplyr::across(c(`Endocrine group`, Hormone, Matrix), as.character))
  if (!include_sex) z <- dplyr::select(z, -Sex)
  z
}

table_1 <- format_model_table(dplyr::filter(sex_results, raw_p < 0.10))
console_section("Table 1 — Sex-specific detection models (raw p < 0.10)")
cat("Sex-specific models: ", nrow(sex_results),
    " | Table 1 rows: ", nrow(table_1),
    " | FDR < 0.05: ", sum(sex_results$fdr_p < 0.05),
    " | FDR < 0.10: ", sum(sex_results$fdr_p < 0.10),
    "\n", sep = "")
print_console_table(table_1)
console_section("Associations with FDR-adjusted p < 0.10")
print_console_table(format_model_table(dplyr::filter(sex_results, fdr_p < 0.10)))
if (PRINT_ALL_96_MODELS) {
  console_section("All 96 sex-specific models (including non-significant results)")
  print_console_table(format_model_table(sex_results))
}

# 6. Figure 2: ONLY FDR-adjusted p < 0.10 (eight published panels) -----------
# Use the SAME fitted model as in Table 1 for model-adjusted predictions.
plot_one_association <- function(fit, meta, letter) {
  d <- fit$data
  pred <- as.data.frame(ggeffects::ggpredict(fit$model, terms = "Detection"))
  d$Detection_label <- factor(as.character(d$Detection),
                              levels = c("Not detected", "Detected"))
  pred$Detection_label <- factor(as.character(pred$x),
                                 levels = c("Not detected", "Detected"))
  short_name <- dplyr::recode(as.character(meta$Hormone),
    "5α-Dihydrotestosterone" = "DHT",
    "Cortisol/Corticosterone ratio" = "Cortisol:Corticosterone")
  label <- paste0(letter, ". ", short_name, "\n", matrix_labels[[meta$Matrix]])
  sex <- meta$Sex
  color <- if (sex == "F") "#A9526B" else "#1A5276"
  light_color <- if (sex == "F") "#C97B94" else "#7FA4C2"
  line_type <- if (meta$fdr_p < 0.05) "solid" else "dashed"
  y_values <- c(d$y, pred$predicted, pred$conf.low, pred$conf.high)
  y_range <- range(y_values, finite = TRUE)
  padding <- max(diff(y_range) * 0.10, 0.015)
  lim <- y_range + c(-padding, padding)
  ggplot2::ggplot() +
    ggplot2::geom_jitter(data = d, ggplot2::aes(Detection_label, y),
                         width = 0.07, height = 0, size = 1.8,
                         color = light_color, alpha = 0.6) +
    ggplot2::geom_line(data = pred,
      ggplot2::aes(Detection_label, predicted, group = 1),
      linewidth = 0.8, linetype = line_type, color = color) +
    ggplot2::geom_errorbar(data = pred,
      ggplot2::aes(Detection_label, ymin = conf.low, ymax = conf.high),
      width = 0.10, linewidth = 0.65, color = color) +
    ggplot2::geom_point(data = pred,
      ggplot2::aes(Detection_label, predicted), size = 3, color = color) +
    ggplot2::scale_y_continuous(limits = lim,
      breaks = seq(lim[1], lim[2], length.out = 3),
      labels = function(x) sprintf("%.2f", x), expand = ggplot2::expansion(mult = 0)) +
    ggplot2::labs(title = label, x = NULL, y = NULL) +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 11),
                   axis.text.x = ggplot2::element_text(size = 9))
}

panels <- sex_results %>%
  dplyr::filter(fdr_p < 0.10) %>%
  dplyr::mutate(
    sex_order = match(Sex, c("F", "M")),
    hormone_order = match(Hormone, report_hormone_order),
    matrix_order = match(Matrix, matrices)
  ) %>%
  dplyr::arrange(sex_order, hormone_order, matrix_order)
if (nrow(panels) != 8L) {
  warning("Figure 2 does not have the expected 8 panels: ", nrow(panels))
}
fig2_plots <- lapply(seq_len(nrow(panels)), function(i) {
  p <- panels[i, ]
  source_variable <- hormone_info$variable[match(p$Hormone, hormone_info$hormone)]
  key <- paste(p$Sex, p$Matrix, source_variable, sep = "__")
  plot_one_association(sex_fits[[key]], p, LETTERS[i])
})
figure_2 <- patchwork::wrap_plots(fig2_plots, ncol = 4)
plot_in_rstudio(figure_2, paste0("Figure 2 — ", nrow(panels), " sex-specific panels"))

# Coefficients and diagnostics of the exact eight published Figure 2 models.
# These are printed directly, as lm() summary() in the original workflow.
console_section("Figure 2 — Detailed LM summaries (8 published associations)")
for (i in seq_len(nrow(panels))) {
  p <- panels[i, ]
  h <- hormone_info$variable[match(p$Hormone, hormone_info$hormone)]
  key <- paste(p$Sex, p$Matrix, h, sep = "__")
  cat("\n--- ", LETTERS[i], ". ", p$Hormone, " | ",
      unname(matrix_labels[p$Matrix]), " | ",
      unname(sex_labels[p$Sex]), " ---\n", sep = "")
  cat(sprintf("Detection effect: beta = %.4f; raw p = %.5f; FDR p = %.5f\n",
              p$beta, p$raw_p, p$fdr_p))
  print(summary(sex_fits[[key]]$model))
}

# 7. Supplementary Information: complete results and descriptives ------------
# Full 96 tests, separated by sex; includes non-significant results.
# The 96-model printout above contains both supplementary tables.
# These separate objects are retained for convenient inspection in RStudio.
table_s6a_females <- format_model_table(dplyr::filter(sex_results, Sex == "F"), FALSE)
table_s6b_males <- format_model_table(dplyr::filter(sex_results, Sex == "M"), FALSE)
console_section("Supporting Information — S6a, females (48 tests)")
print_console_table(table_s6a_females)
console_section("Supporting Information — S6b, males (48 tests)")
print_console_table(table_s6b_males)

# Hormone descriptives use one record per individual, NOT 4 matrix copies.
hormone_descriptives <- hormones %>%
  dplyr::select(ID_clean, Annee, Sexe, dplyr::all_of(measured_hormones)) %>%
  tidyr::pivot_longer(dplyr::all_of(measured_hormones),
                       names_to = "variable", values_to = "concentration") %>%
  dplyr::filter(!is.na(Sexe), !is.na(concentration)) %>%
  dplyr::group_by(variable, Sexe) %>%
  dplyr::summarise(n = dplyr::n(), mean = mean(concentration),
                   SEM = sd(concentration) / sqrt(n),
                   minimum = min(concentration), maximum = max(concentration),
                   .groups = "drop") %>%
  dplyr::left_join(hormone_info, by = "variable") %>%
  dplyr::transmute(Hormone = hormone, Sex = unname(sex_labels[as.character(Sexe)]),
                   n, Mean = mean, SEM, Minimum = minimum, Maximum = maximum)
console_section("Supporting Information — Hormone descriptives")
print_console_table(hormone_descriptives)

detection_counts <- data_binary %>%
  dplyr::distinct(ID_clean, Annee, Sexe, Matrice, Detection) %>%
  dplyr::group_by(Matrice) %>%
  dplyr::summarise(
    `Combined N+` = sum(Detection == "Detected", na.rm = TRUE),
    `Combined N-` = sum(Detection == "Not detected", na.rm = TRUE),
    `Female N+` = sum(Sexe == "F" & Detection == "Detected", na.rm = TRUE),
    `Female N-` = sum(Sexe == "F" & Detection == "Not detected", na.rm = TRUE),
    `Male N+` = sum(Sexe == "M" & Detection == "Detected", na.rm = TRUE),
    `Male N-` = sum(Sexe == "M" & Detection == "Not detected", na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(Matrix = unname(matrix_labels[Matrice])) %>%
  dplyr::select(Matrix, dplyr::everything(), -Matrice)
console_section("Supporting Information — Pesticide detection counts")
print_console_table(detection_counts)
cat("Supplementary Tables S6a/S6b are available as ",
    "table_s6a_females and table_s6b_males in R.\n", sep = "")

# 8. Model diagnostics (all fitted models, no automatic exclusions) -----------
# Check normality visually via Q-Q plots, residual scatter and influential
# observations. Thresholds are screening flags, NOT grounds for automatic
# exclusion: abs(studentized residual) > 3, Cook's D > 4/n, leverage > 2p/n.
model_diagnostics <- function(fits, analysis_name) {
  lapply(names(fits), function(key) {
    item <- fits[[key]]
    mod <- item$model
    df <- item$data
    n <- nrow(df)
    p <- mod$rank
    tibble::tibble(
      Analysis = analysis_name, Key = key, Bird_ID = df$ID_clean,
      Fitted = fitted(mod), Residual = residuals(mod),
      Studentized_residual = stats::rstudent(mod),
      Cooks_D = stats::cooks.distance(mod),
      Leverage = stats::hatvalues(mod),
      n = n, p = p,
      Flag_residual = abs(Studentized_residual) > 3,
      Flag_Cook = Cooks_D > 4 / n,
      Flag_leverage = Leverage > 2 * p / n
    )
  }) %>% dplyr::bind_rows()
}
diagnostic_rows <- dplyr::bind_rows(
  model_diagnostics(pooled_fits, "Pooled"),
  model_diagnostics(sex_fits, "Sex-specific")
)
diagnostic_summary <- diagnostic_rows %>%
  dplyr::group_by(Analysis, Key) %>%
  dplyr::summarise(n = dplyr::first(n),
                   max_abs_studentized_residual = max(abs(Studentized_residual), na.rm = TRUE),
                   max_Cooks_D = max(Cooks_D, na.rm = TRUE),
                   n_residual_flags = sum(Flag_residual, na.rm = TRUE),
                   n_Cook_flags = sum(Flag_Cook, na.rm = TRUE),
                   n_leverage_flags = sum(Flag_leverage, na.rm = TRUE),
                   .groups = "drop")
flagged_diagnostics <- dplyr::filter(
  diagnostic_rows, Flag_residual | Flag_Cook | Flag_leverage)
console_section("Model diagnostics — screening only, no exclusions")
cat("Total fitted models checked: ", nrow(diagnostic_summary), "\n", sep = "")
cat("Models with >=1 flagged observation: ",
    sum(diagnostic_summary$n_residual_flags > 0 |
        diagnostic_summary$n_Cook_flags > 0 |
        diagnostic_summary$n_leverage_flags > 0), "\n", sep = "")
cat("Diagnostic flags by analysis:\n")
print_console_table(diagnostic_summary %>%
  dplyr::group_by(Analysis) %>%
  dplyr::summarise(models = dplyr::n(),
                   models_with_residual_flag = sum(n_residual_flags > 0),
                   models_with_Cook_flag = sum(n_Cook_flags > 0),
                   models_with_leverage_flag = sum(n_leverage_flags > 0),
                   .groups = "drop"))
cat("\nModels with at least one flagged observation:\n")
print_console_table(diagnostic_summary %>%
  dplyr::filter(n_residual_flags > 0 | n_Cook_flags > 0 | n_leverage_flags > 0) %>%
  dplyr::select(Analysis, Key, n, n_residual_flags, n_Cook_flags, n_leverage_flags))
cat("Full diagnostic objects remain available in R: ",
    "diagnostic_rows, diagnostic_summary, flagged_diagnostics.\n", sep = "")

# Graphs for the eight models shown in Figure 2 (all 96 have numeric checks).
key_fig2 <- vapply(seq_len(nrow(panels)), function(i) {
  p <- panels[i, ]
  h <- hormone_info$variable[match(p$Hormone, hormone_info$hormone)]
  paste(p$Sex, p$Matrix, h, sep = "__")
}, character(1))
diagnostic_plot_data <- diagnostic_rows %>%
  dplyr::filter(Analysis == "Sex-specific", Key %in% key_fig2) %>%
  dplyr::mutate(Model = factor(Key, levels = key_fig2))

p_resid <- ggplot2::ggplot(diagnostic_plot_data,
                           ggplot2::aes(Fitted, Studentized_residual)) +
  ggplot2::geom_point(alpha = 0.65, size = 0.8) +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
  ggplot2::facet_wrap(~ Model, scales = "free", ncol = 2) +
  ggplot2::labs(x = "Fitted log10 concentration / ratio",
                y = "Studentized residual") +
  ggplot2::theme_bw(base_size = 9)
p_qq <- ggplot2::ggplot(diagnostic_plot_data,
                        ggplot2::aes(sample = Studentized_residual)) +
  ggplot2::stat_qq(size = 0.8) + ggplot2::stat_qq_line() +
  ggplot2::facet_wrap(~ Model, scales = "free", ncol = 2) +
  ggplot2::labs(x = "Theoretical quantiles", y = "Studentized residual") +
  ggplot2::theme_bw(base_size = 9)
if (nrow(diagnostic_plot_data)) {
  plot_in_rstudio(p_resid, "Model diagnostics — residuals vs fitted")
  plot_in_rstudio(p_qq, "Model diagnostics — Q-Q plots")
}

console_section("Analysis finished — Console, Plots and TXT transcript")
cat("No CSV/PDF or figure files were saved automatically.\n")
cat("Console: pooled models, Table 1, all 96 sex-specific models, supplementary summaries and diagnostics.\n")
cat("Plots: Figure 1, Figure 2, residuals-vs-fitted, Q-Q. Use the Plots arrows to navigate.\n")

  },
  warning = function(w) {
    # Default R warning display remains unchanged; this is an extra copy.
    cat("WARNING: ", conditionMessage(w), "\n", sep = "",
        file = console_log_connection)
  },
  message = function(m) {
    # Default R message display remains unchanged; this is an extra copy.
    cat("MESSAGE: ", conditionMessage(m), "\n", sep = "",
        file = console_log_connection)
  }),
  error = function(e) {
    console_log_error <<- conditionMessage(e)
    # sink(..., split=TRUE) writes this to BOTH Console and the .txt log.
    cat("\nANALYSIS ERROR: ", console_log_error, "\n", sep = "")
  },
  interrupt = function(e) {
    console_log_error <<- "Analysis interrupted"
    cat("\nANALYSIS INTERRUPTED\n")
  }
)

# Restore the usual RStudio output channel even if the analysis fails.
sink(type = "output")
close(console_log_connection)
cat("\nConsole transcript saved to:\n", console_log_file, "\n", sep = "")
if (!is.null(console_log_error)) stop(console_log_error, call. = FALSE)

getwd()
