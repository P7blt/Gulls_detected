# =============================================================================
# Ring-billed gulls: continuous pesticide exposure, endocrine responses and RDA
# Manuscript analyses only | 2022-2023 | Reproducible R script
# =============================================================================
# Scope (in manuscript order):
#   1. Prepare 12 log10 endocrine responses and sex-specific SMI.
#   2. Build the multi-matrix PEI (four matrices; seven pesticides).
#   3. Build standardized summed plasma pesticide concentrations.
#   4. Fit sex-specific linear models for each continuous exposure metric.
#   5. Apply BH-FDR within endocrine group x sex x exposure metric.
#   6. Print Table 2, full model results and manuscript Figure 3.
#   7. Run complementary sex-specific partial RDAs (all 12 responses).
#      Plot original RDA1 hormone loadings by endocrine group and sex.
#   8. Print LM diagnostics and display residual/Q-Q plots.
#
# Model: log10(endocrine response) ~ standardized exposure + SMI_std + year
# Year is a FIXED covariate. Hormones are NOT z-scored in individual LMs.
# Hormones ARE z-scored separately by sex for RDA (vegan).
#

# =============================================================================

# -----------------------------------------------------------------------------
# 0. Original local file paths and packages
# -----------------------------------------------------------------------------

file_hormones <- "C:/Users/Utilisateur/OneDrive - UQAM/Ordinateur/Bureau/Paper 2/Hormones without HT.txt"
file_thyroid <- "C:/Users/Utilisateur/OneDrive - UQAM/Ordinateur/Bureau/Paper 2/Thyroid hormones only.txt"
file_morpho <- "C:/Users/Utilisateur/OneDrive - UQAM/Ordinateur/Bureau/Paper 2/morpho .txt"
file_pesticides <- "C:/Users/Utilisateur/OneDrive - UQAM/Post-doc_Goélands_Pauline_Bellot_2024/Analyse_paysage_Goélands/Papiers_1_pesticides.txt"

# Only the text transcript is saved here. Figures remain in the Plots tab.
output_dir <- "C:/Users/Utilisateur/OneDrive - UQAM/Ordinateur/Bureau/Paper 2"

required_packages <- c("dplyr", "tidyr", "purrr", "stringr", "tibble",
                       "broom", "ggplot2", "patchwork", "vegan")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Install missing packages: ", paste(missing_packages, collapse = ", "))
}

# Optional control: show the residual + Q-Q plots for each association with
# raw p < 0.10 (7 pairs of plots, after Figure 3 and the RDA results).
SHOW_MODEL_DIAGNOSTIC_PLOTS <- TRUE
# Detailed summary(lm) for every PEI/plasma x sex x hormone model (48 total).
PRINT_ALL_MODEL_SUMMARIES <- TRUE

# vegan uses Condition(...) in RDA formulas. Attach it for this special term.
suppressPackageStartupMessages(library(vegan))

# -----------------------------------------------------------------------------
# 1. Reusable helpers
# -----------------------------------------------------------------------------

section <- function(title) {
  cat("\n", strrep("=", 72), "\n", title, "\n",
      strrep("=", 72), "\n", sep = "")
}

show_table <- function(x, digits = 4) {
  if (!nrow(x)) {
    cat("(No rows)\n")
  } else {
    print.data.frame(as.data.frame(x), digits = digits,
                     row.names = FALSE, max = 10000)
  }
}

clean_id <- function(x) {
  x <- toupper(gsub("\\s+", "", trimws(as.character(x))))
  stringr::str_extract(x, "2[23](RBG|GBC)[0-9]+")
}

find_year <- function(df) {
  candidates <- grep("^(annee|annees|annes|year|years)$",
                     names(df), ignore.case = TRUE, value = TRUE)
  if (length(candidates) != 1L) {
    stop("Cannot identify one year column: ", paste(names(df), collapse = ", "))
  }
  candidates[[1L]]
}

numeric_value <- function(x) {
  y <- trimws(as.character(x))
  y[y == "" | tolower(y) %in% c("na", "n/a")] <- NA_character_
  suppressWarnings(as.numeric(gsub(",", ".", y, fixed = TRUE)))
}

pesticide_value <- function(x) {
  y <- trimws(as.character(x))
  missing <- is.na(y) | y == ""
  y[grepl("^(nd|n\\.d\\.|n/d|not detected|<lod)$", y,
          ignore.case = TRUE)] <- "0"
  out <- suppressWarnings(as.numeric(gsub(",", ".", y, fixed = TRUE)))
  invalid <- !missing & !is.na(y) & is.na(out)
  if (any(invalid)) {
    stop("Unrecognized pesticide value(s): ",
         paste(unique(y[invalid]), collapse = ", "))
  }
  out[missing] <- NA_real_
  out
}

scaled <- function(x) {
  if (sum(is.finite(x)) < 2L || stats::sd(x, na.rm = TRUE) == 0) {
    stop("Cannot standardize a variable with insufficient variability.")
  }
  as.numeric(scale(x))
}

sma_slope <- function(mass, length_mm) {
  a <- log(mass)
  b <- log(length_mm)
  r <- stats::cor(b, a)
  if (!is.finite(r) || r == 0 || stats::sd(b) == 0) {
    stop("SMA slope cannot be estimated.")
  }
  sign(r) * stats::sd(a) / stats::sd(b)
}

assert_unique <- function(df, keys, description) {
  if (anyDuplicated(df[keys])) {
    stop("Duplicate key in ", description, ": ", paste(keys, collapse = " + "))
  }
}

hormone_info <- tibble::tribble(
  ~variable,                        ~Hormone,                        ~`Endocrine group`,
  "Testosterone",                   "Testosterone",                  "Sex steroids",
  "X5a.Dihydrotestosterone",        "5α-Dihydrotestosterone",        "Sex steroids",
  "E2.17b.estradiol.",              "17β-Estradiol (E2)",             "Sex steroids",
  "Progesterone",                   "Progesterone",                  "Sex steroids",
  "Cortisol",                       "Cortisol",                      "Glucocorticoids",
  "Cortisone",                      "Cortisone",                     "Glucocorticoids",
  "Corticosterone",                 "Corticosterone",               "Glucocorticoids",
  "Ratio_Cortisol_Corticosterone",  "Cortisol/Corticosterone ratio", "Glucocorticoids",
  "rT3",                            "rT3",                           "Thyroid hormones",
  "T3",                             "T3",                            "Thyroid hormones",
  "T4",                             "T4",                            "Thyroid hormones",
  "Ratio_T3_T4",                    "T3/T4 ratio",                   "Thyroid hormones"
)

pesticides_7 <- c("Acetamiprid", "Carbendazim", "Chlorantraniliprole",
                  "Clothianidin", "Imidacloprid", "Pyrimethanil", "Thiabendazole")
matrices <- c("Estomac", "Foie", "Guano", "Plasma")
metric_order <- c("Multi-matrix PEI", "Summed plasma pesticide")
group_order <- c("Sex steroids", "Glucocorticoids", "Thyroid hormones")

# -----------------------------------------------------------------------------
# 2. Main workflow; output duplicated to console and one TXT transcript
# -----------------------------------------------------------------------------

run_continuous_analysis <- function() {
  base::cat("\nSTARTING continuous exposure models (PEI / plasma / RDA)\n")
  utils::flush.console()
  # A previous script may have left a console redirection active. Clear it once.
  # This script never uses sink() for its own logging.
  if (sink.number(type = "output") > 0L) {
    while (sink.number(type = "output") > 0L) sink(type = "output")
    message("Previous output sink(s) closed to restore RStudio Console.")
  }

  if (!dir.exists(output_dir)) stop("Paper 2 directory not found: ", output_dir)
  input_files <- c(hormones = file_hormones, thyroid = file_thyroid,
                   morphology = file_morpho, pesticides = file_pesticides)
  absent <- input_files[!file.exists(input_files)]
  if (length(absent)) stop("Missing source file(s):\n", paste(absent, collapse = "\n"))

  log_file <- file.path(output_dir, paste0(
    "Sorties_analyses_PEI_plasma_RDA_",
    format(Sys.time(), "%Y-%m-%d_%H-%M-%S"), ".txt"))
  file.create(log_file)

  # Mirror explicitly to Console AND text file, without capturing RStudio output.
  # This prevents console output from vanishing when Source is clicked.
  cat <- function(..., sep = " ", fill = FALSE, labels = NULL) {
    base::cat(..., sep = sep, fill = fill, labels = labels)
    base::cat(..., sep = sep, fill = fill, labels = labels,
              file = log_file, append = TRUE)
    utils::flush.console()
    invisible(NULL)
  }
  section <- function(title) {
    cat("\n", strrep("=", 72), "\n", title, "\n",
        strrep("=", 72), "\n", sep = "")
  }
  show_table <- function(x, digits = 4) {
    if (is.null(x) || !nrow(x)) {
      cat("(No rows)\n")
    } else {
      output <- capture.output(print.data.frame(
        as.data.frame(x), digits = digits,
        row.names = FALSE, max = 100000))
      cat(paste(output, collapse = "\n"), "\n", sep = "")
    }
    invisible(x)
  }
  show_object <- function(x) {
    cat(paste(capture.output(print(x)), collapse = "\n"), "\n", sep = "")
    invisible(x)
  }
  show_model_summary <- function(model) {
    cat(paste(capture.output(summary(model)), collapse = "\n"),
        "\n", sep = "")
    invisible(model)
  }

  # Warnings and messages are mirrored to the text log, too.
  withCallingHandlers({
    section("Continuous pesticide exposure, endocrine responses and RDA")
    cat("Date: ", format(Sys.time()), "\n", sep = "")
    cat("Input paths:\n")
    for (nm in names(input_files)) cat("  ", nm, ": ", input_files[[nm]], "\n", sep = "")
    cat("\nConsole output ENABLED. Graphics will appear in RStudio Plots.\n")

    # -------------------------------------------------------------------------
    # 2.1. Endocrine data: corrected thyroid file, E2 below LOD, and two ratios
    # -------------------------------------------------------------------------
    h <- read.delim(file_hormones, sep = "\t", header = TRUE,
                    check.names = TRUE, fileEncoding = "UTF-8",
                    stringsAsFactors = FALSE)
    h <- dplyr::mutate(h,
                       ID_clean = clean_id(ID),
                       Annee = as.character(.data[[find_year(h)]]))
    h <- dplyr::filter(h, Annee %in% c("2022", "2023"))
    assert_unique(h, c("ID_clean", "Annee"), "hormones")

    th <- read.delim(file_thyroid, sep = "\t", header = TRUE,
                     check.names = FALSE, fileEncoding = "UTF-8",
                     stringsAsFactors = FALSE)
    th <- dplyr::mutate(th, ID_clean = clean_id(ID),
                        Annee = substr(ID_clean, 1, 2),
                        Annee = ifelse(Annee == "22", "2022", "2023"),
                        rT3 = numeric_value(rt3),
                        T3 = numeric_value(T3),
                        T4 = numeric_value(T4))
    if (anyNA(th$ID_clean)) stop("Unrecognized thyroid sample IDs.")
    th <- dplyr::select(th, ID_clean, Annee, rT3, T3, T4)
    assert_unique(th, c("ID_clean", "Annee"), "thyroid")
    h <- dplyr::select(h, -dplyr::any_of(c("rt3", "rT3", "T3", "T4")))
    h <- dplyr::left_join(h, th, by = c("ID_clean", "Annee"))

    measured <- c("Testosterone", "X5a.Dihydrotestosterone",
                  "E2.17b.estradiol.", "Progesterone", "Cortisol",
                  "Cortisone", "Corticosterone", "rT3", "T3", "T4")
    missing_hormones <- setdiff(measured, names(h))
    if (length(missing_hormones)) {
      stop("Missing endocrine data columns: ",
           paste(missing_hormones, collapse = ", "))
    }
    h <- dplyr::mutate(h, dplyr::across(dplyr::all_of(measured), numeric_value))

    # The only hormone measurement below its LOD (0.0006 ng/mL).
    target <- which(h$ID_clean == "23RBG19")
    if (length(target) != 1L || is.na(h$E2.17b.estradiol.[target]) ||
        !(h$E2.17b.estradiol.[target] %in% c(0, 0.0006))) {
      stop("Check the E2 below-LOD correction for 23RBG19.")
    }
    h$E2.17b.estradiol.[target] <- 0.0006

    h <- dplyr::mutate(
      h,
      Ratio_Cortisol_Corticosterone = dplyr::if_else(
        Cortisol > 0 & Corticosterone > 0,
        Cortisol / Corticosterone, NA_real_),
      Ratio_T3_T4 = dplyr::if_else(
        T3 > 0 & T4 > 0, T3 / T4, NA_real_)
    )
    for (var in hormone_info$variable) {
      x <- h[[var]]
      h[[paste0(var, "_log")]] <- ifelse(is.finite(x) & x > 0,
                                        log10(x), NA_real_)
    }
    response_cols <- paste0(hormone_info$variable, "_log")

    # -------------------------------------------------------------------------
    # 2.2. Sex-specific Scaled Mass Index (Peig & Green, 2009)
    # -------------------------------------------------------------------------
    morph <- read.table(file_morpho, header = TRUE, sep = "\t",
                        check.names = TRUE, fileEncoding = "latin1",
                        stringsAsFactors = FALSE)
    morph <- dplyr::rename(
      morph,
      Masse_g = Masse..g., Culmen_mm = Culmen..mm.,
      Ep_Bec_mm = Ep..Bec..mm.
    )
    morph <- dplyr::mutate(
      morph,
      ID_clean = clean_id(ID.oiseau),
      Annee = as.character(Annee),
      Sexe = as.character(Sexe),
      Masse_g = numeric_value(Masse_g),
      Culmen_mm = numeric_value(Culmen_mm),
      Ep_Bec_mm = numeric_value(Ep_Bec_mm)
    )
    morph <- dplyr::filter(morph,
                           Annee %in% c("2022", "2023"), Sexe %in% c("F", "M"))
    assert_unique(morph, c("ID_clean", "Annee"), "morphology")

    smi <- dplyr::bind_rows(lapply(c("F", "M"), function(sex) {
      sub <- dplyr::filter(morph, Sexe == sex)
      length_col <- if (sex == "F") "Ep_Bec_mm" else "Culmen_mm"
      sub <- sub[is.finite(sub$Masse_g) & sub$Masse_g > 0 &
                   is.finite(sub[[length_col]]) & sub[[length_col]] > 0, ]
      if (nrow(sub) < 3L) stop("Too few morphometry records: ", sex)
      exponent <- sma_slope(sub$Masse_g, sub[[length_col]])
      ref_length <- mean(sub[[length_col]])
      sub$SMI <- sub$Masse_g * (ref_length / sub[[length_col]]) ^ exponent
      sub$SMI_std <- scaled(sub$SMI)
      cat("SMI ", sex, ": SMA slope = ", round(exponent, 4),
          "; reference length = ", round(ref_length, 3), " mm\n", sep = "")
      dplyr::select(sub, ID_clean, Annee, Sexe, SMI, SMI_std)
    }))
    h <- dplyr::select(h, -dplyr::any_of(c("Sexe", "SMI", "SMI_std")))
    h <- dplyr::left_join(h, smi, by = c("ID_clean", "Annee"))
    if (anyNA(h$SMI_std) || anyNA(h$Sexe)) stop("Missing SMI or sex data.")
    h$Annee <- factor(h$Annee, levels = c("2022", "2023"))
    h$Sexe <- factor(h$Sexe, levels = c("F", "M"))

    # -------------------------------------------------------------------------
    # 2.3. Pesticides: seven compounds, four biological matrices
    # -------------------------------------------------------------------------
    pesticide_lines <- readLines(file_pesticides, encoding = "latin1", warn = FALSE)
    p <- read.table(
      textConnection(iconv(pesticide_lines, from = "latin1", to = "UTF-8", sub = "")),
      sep = "\t", header = TRUE, check.names = FALSE,
      stringsAsFactors = FALSE
    )
    names(p) <- trimws(names(p))
    if (anyDuplicated(names(p))) stop("Duplicate pesticide columns after trimming.")
    p <- dplyr::mutate(
      p,
      ID_clean = clean_id(ID),
      Annee = as.character(.data[[find_year(p)]]),
      Matrice = tolower(trimws(as.character(Matrice))),
      Matrice = dplyr::case_when(
        grepl("est", Matrice) ~ "Estomac",
        grepl("foi", Matrice) ~ "Foie",
        grepl("gua", Matrice) ~ "Guano",
        grepl("pla", Matrice) ~ "Plasma",
        TRUE ~ Matrice
      )
    )
    p <- dplyr::filter(p, Annee %in% c("2022", "2023"),
                        Matrice %in% matrices)
    assert_unique(p, c("ID_clean", "Annee", "Matrice"), "pesticides")

    aliases <- list(Clothianidin = c("Chlotianidine", "Clothianidin"),
                    Imidacloprid = c("Imidaclopride", "Imidacloprid"))
    for (target in names(aliases)) {
      source_column <- intersect(aliases[[target]], names(p))
      if (!length(source_column)) stop("Missing pesticide: ", target)
      p[[target]] <- p[[source_column[[1L]]]]
    }
    absent_compounds <- setdiff(pesticides_7, names(p))
    if (length(absent_compounds)) {
      stop("Missing pesticide columns: ", paste(absent_compounds, collapse = ", "))
    }
    p <- dplyr::mutate(p,
                       dplyr::across(dplyr::all_of(pesticides_7), pesticide_value))
    pest_matrix <- as.matrix(p[, pesticides_7, drop = FALSE])
    p$n_evaluable <- rowSums(!is.na(pest_matrix))
    p$SumPest <- ifelse(p$n_evaluable == 0L, NA_real_,
                        rowSums(pest_matrix, na.rm = TRUE))
    partial <- p[p$n_evaluable > 0 & p$n_evaluable < length(pesticides_7),
                 c("ID_clean", "Annee", "Matrice", "n_evaluable"), drop = FALSE]
    if (nrow(partial)) {
      section("Data quality: partially measured pesticide samples")
      show_table(partial)
      warning("Some records contain fewer than seven measured pesticides. ",
              "Following the original code, available compounds are summed. ",
              "Review this analytical convention before publication.")
    }

    # -------------------------------------------------------------------------
    # 3. Multi-matrix Pesticide Exposure Index (PEI)
    # -------------------------------------------------------------------------
    section("PEI: four-matrix completeness and construction")
    matrix_counts <- p |>
      dplyr::distinct(ID_clean, Annee, Matrice) |>
      dplyr::count(ID_clean, Annee, name = "n_matrices")
    incomplete <- dplyr::filter(matrix_counts, n_matrices < 4L)
    cat("Individuals with four matrices: ",
        sum(matrix_counts$n_matrices == 4L), "\n", sep = "")
    if (nrow(incomplete)) {
      cat("Individuals excluded from the PEI (incomplete matrices):\n")
      show_table(incomplete)
    }
    complete_ids <- dplyr::filter(matrix_counts, n_matrices == 4L)
    p_complete <- dplyr::inner_join(p, complete_ids,
                                    by = c("ID_clean", "Annee"))
    if (anyNA(p_complete$SumPest)) {
      stop("A complete-matrix individual has an entirely missing pesticide measurement.")
    }
    p_complete <- dplyr::mutate(p_complete,
                                SumPest_log = log10(SumPest + 1))
    p_complete <- dplyr::group_by(p_complete, Matrice)
    p_complete <- dplyr::mutate(p_complete, matrix_z = scaled(SumPest_log))
    p_complete <- dplyr::ungroup(p_complete)
    pei <- p_complete |>
      dplyr::group_by(ID_clean, Annee) |>
      dplyr::summarise(PEI = sum(matrix_z), n_matrices = dplyr::n(),
                       .groups = "drop")
    if (any(pei$n_matrices != 4L)) stop("PEI requires exactly four matrices.")
    pei$PEI_std <- scaled(pei$PEI)
    show_table(pei |> dplyr::summarise(
      n = dplyr::n(), mean_PEI = mean(PEI_std), SD_PEI = stats::sd(PEI_std),
      min_PEI = min(PEI_std), max_PEI = max(PEI_std)
    ))

    # -------------------------------------------------------------------------
    # 4. Standardized sum of seven plasma pesticide concentrations
    # -------------------------------------------------------------------------
    section("Summed plasma pesticide exposure: construction")
    plasma <- dplyr::filter(p, Matrice == "Plasma")
    if (anyNA(plasma$SumPest)) stop("Missing summed plasma exposure.")
    plasma <- dplyr::transmute(
      plasma,
      ID_clean, Annee,
      SumPlasma = SumPest,
      SumPlasma_log = log10(SumPest + 1)
    )
    plasma$SumPlasma_std <- scaled(plasma$SumPlasma_log)
    show_table(plasma |> dplyr::summarise(
      n = dplyr::n(), mean_plasma = mean(SumPlasma_std),
      SD_plasma = stats::sd(SumPlasma_std),
      min_plasma = min(SumPlasma_std), max_plasma = max(SumPlasma_std)
    ))

    # Both LMs use all 12 endocrine responses available per individual, as in
    # the original PEI/plasma code. Missing matrices affect only PEI eligibility.
    peidat <- dplyr::left_join(h, pei, by = c("ID_clean", "Annee"))
    peidat <- tidyr::drop_na(
      peidat, dplyr::all_of(c("PEI_std", "SMI_std", response_cols))
    )
    pldat <- dplyr::left_join(h, plasma, by = c("ID_clean", "Annee"))
    pldat <- tidyr::drop_na(
      pldat, dplyr::all_of(c("SumPlasma_std", "SMI_std", response_cols))
    )
    section("Analysis sample sizes")
    cat("PEI: ", nrow(peidat), " birds; F = ", sum(peidat$Sexe == "F"),
        "; M = ", sum(peidat$Sexe == "M"), "\n", sep = "")
    cat("Plasma: ", nrow(pldat), " birds; F = ", sum(pldat$Sexe == "F"),
        "; M = ", sum(pldat$Sexe == "M"), "\n", sep = "")
    if (nrow(peidat) != 65L || nrow(pldat) != 67L) {
      warning("Sample sizes differ from manuscript (expected PEI=65 and plasma=67).")
    }

    # -------------------------------------------------------------------------
    # 5. Sex-specific linear models for both continuous exposure metrics
    # -------------------------------------------------------------------------
    fit_continuous <- function(df, metric, predictor, sex, hormone) {
      d <- dplyr::filter(df, Sexe == sex)
      response <- paste0(hormone, "_log")
      formula <- stats::reformulate(
        c(predictor, "SMI_std", "Annee"), response = response
      )
      mod <- stats::lm(formula, data = d)
      if (mod$rank != length(stats::coef(mod))) {
        stop("Rank-deficient model: ", metric, ", ", sex, ", ", hormone)
      }
      coeff <- broom::tidy(mod, conf.int = TRUE)
      coeff <- dplyr::filter(coeff, term == predictor)
      if (nrow(coeff) != 1L) stop("Missing predictor term in LM: ", predictor)
      info <- hormone_info[hormone_info$variable == hormone, , drop = FALSE]
      if (nrow(info) != 1L) stop("Hormone metadata not found: ", hormone)
      res <- tibble::tibble(
        Metric = metric,
        `Endocrine group` = info[["Endocrine group"]],
        Hormone = info$Hormone,
        variable = hormone,
        Sex = if (sex == "F") "Females" else "Males",
        n = nrow(d),
        beta = coeff$estimate,
        SE = coeff$std.error,
        CI_low = coeff$conf.low,
        CI_high = coeff$conf.high,
        raw_p = coeff$p.value
      )
      list(result = res, model = mod, data = d)
    }

    fits <- list()
    for (metric in metric_order) {
      df <- if (metric == "Multi-matrix PEI") peidat else pldat
      predictor <- if (metric == "Multi-matrix PEI") "PEI_std" else "SumPlasma_std"
      for (sex in c("F", "M")) {
        for (hormone in hormone_info$variable) {
          key <- paste(metric, sex, hormone, sep = "__")
          fits[[key]] <- fit_continuous(df, metric, predictor, sex, hormone)
        }
      }
    }
    model_results <- dplyr::bind_rows(lapply(fits, `[[`, "result"))
    if (nrow(model_results) != 48L) {
      stop("Expected 48 models for the two exposure metrics, got ",
           nrow(model_results))
    }
    cat("Linear models fitted: ", nrow(model_results), " / 48\n", sep = "")
    model_results <- model_results |>
      dplyr::group_by(Metric, `Endocrine group`, Sex) |>
      dplyr::mutate(FDR_p = stats::p.adjust(raw_p, method = "BH")) |>
      dplyr::ungroup() |>
      dplyr::mutate(
        Metric = factor(Metric, levels = metric_order),
        `Endocrine group` = factor(`Endocrine group`, levels = group_order),
        Sex = factor(Sex, levels = c("Females", "Males"))
      ) |>
      dplyr::arrange(Metric, `Endocrine group`, Sex, raw_p)

    table_format <- function(df) {
      df |>
        dplyr::mutate(
          Hormone = dplyr::recode(
            as.character(Hormone),
            "5α-Dihydrotestosterone" = "5α-DHT",
            "Cortisol/Corticosterone ratio" = "Cortisol:Corticosterone",
            "T3/T4 ratio" = "T3:T4"
          ),
          `β` = sprintf("%.3f", beta),
          `95% CI` = sprintf("[%.3f, %.3f]", CI_low, CI_high),
          `Raw p-value` = ifelse(raw_p < 0.001, "<0.001", sprintf("%.3f", raw_p)),
          `FDR-adjusted p` = ifelse(FDR_p < 0.001, "<0.001", sprintf("%.3f", FDR_p))
        ) |>
        dplyr::select(Metric, `Endocrine group`, Hormone, Sex, n,
                      `β`, `95% CI`, `Raw p-value`, `FDR-adjusted p`)
    }

    section("Sex-specific LMs: all 48 results, with BH-FDR")
    show_table(table_format(model_results))
    section("Table 2: all associations with raw p < 0.10")
    table2 <- dplyr::filter(model_results, raw_p < 0.10)
    show_table(table_format(table2))
    cat("\nTable 2 rows: ", nrow(table2),
        " (PEI = ", sum(table2$Metric == "Multi-matrix PEI"),
        ", plasma = ", sum(table2$Metric == "Summed plasma pesticide"),
        ").\n", sep = "")
    cat("FDR-adjusted p < 0.05: ", sum(model_results$FDR_p < 0.05),
        " | FDR-adjusted p < 0.10: ", sum(model_results$FDR_p < 0.10),
        "\n", sep = "")

    # Two complete Supporting Information tables, separated by sex (24 rows each).
    # Within each sex, PEI (12 rows) precedes summed plasma (12 rows).
    section("Supporting Information: complete models - FEMALES (24 models)")
    SI_Females <- table_format(dplyr::filter(model_results, Sex == "Females")) |>
      dplyr::select(-Sex)
    stopifnot(nrow(SI_Females) == 24L)
    show_table(SI_Females)

    section("Supporting Information: complete models - MALES (24 models)")
    SI_Males <- table_format(dplyr::filter(model_results, Sex == "Males")) |>
      dplyr::select(-Sex)
    stopifnot(nrow(SI_Males) == 24L)
    show_table(SI_Males)

    # -------------------------------------------------------------------------
    # 6. Manuscript Figure 3: three PEI associations (A, B, C)
    # -------------------------------------------------------------------------
    # Adjusted predictions fix SMI_std=0 and average the two year predictions
    # with equal weights. Observed points remain individual log10 outcomes.
    section("Figure 3: adjusted PEI associations (printed in Plots)")

    get_pei_prediction <- function(mod, data, npoints = 200L) {
      xseq <- seq(min(data$PEI_std), max(data$PEI_std), length.out = npoints)
      nd <- data.frame(
        PEI_std = rep(xseq, 2L),
        SMI_std = 0,
        Annee = factor(rep(c("2022", "2023"), each = npoints),
                       levels = c("2022", "2023"))
      )
      X <- stats::model.matrix(stats::delete.response(stats::terms(mod)),
                               data = nd)
      Xm <- (X[seq_len(npoints), , drop = FALSE] +
             X[npoints + seq_len(npoints), , drop = FALSE]) / 2
      betas <- stats::coef(mod)
      V <- stats::vcov(mod)
      fit <- as.numeric(Xm %*% betas)
      se <- sqrt(rowSums((Xm %*% V) * Xm))
      # Same interval convention as in the original Figure 3 code (1.96 SE).
      data.frame(PEI_std = xseq, fit = fit,
                 lower = fit - 1.96 * se, upper = fit + 1.96 * se)
    }

    figure3_specs <- tibble::tribble(
      ~tag, ~variable, ~sex, ~title, ~line_type,
      "A", "X5a.Dihydrotestosterone", "F", "5α-DHT", "solid",
      "B", "Corticosterone", "M", "Corticosterone", "dashed",
      "C", "Ratio_Cortisol_Corticosterone", "M", "Cortisol:Corticosterone", "dashed"
    )
    plot_figure3_panel <- function(i) {
      info <- figure3_specs[i, ]
      key <- paste("Multi-matrix PEI", info$sex, info$variable, sep = "__")
      model <- fits[[key]]$model
      data <- fits[[key]]$data
      response <- paste0(info$variable, "_log")
      pred <- get_pei_prediction(model, data)
      female <- info$sex == "F"
      col_line <- if (female) "#A9526B" else "#1A5276"
      col_points <- if (female) "#6E3D4D" else "#34495E"
      col_ribbon <- if (female) "#C97B94" else "#2C3E50"
      p <- ggplot2::ggplot() +
        ggplot2::geom_ribbon(
          data = pred,
          ggplot2::aes(x = PEI_std, ymin = lower, ymax = upper),
          fill = col_ribbon, alpha = if (female) 0.22 else 0.12
        ) +
        ggplot2::geom_line(
          data = pred, ggplot2::aes(x = PEI_std, y = fit),
          colour = col_line, linewidth = 1.1,
          linetype = info$line_type
        ) +
        ggplot2::geom_point(
          data = data, ggplot2::aes(x = PEI_std, y = .data[[response]]),
          colour = col_points, alpha = 0.75, size = 2.7
        ) +
        ggplot2::labs(title = paste0(info$tag, ". ", info$title),
                      x = "PEI (standardized)",
                      y = paste0(info$title, " (log10)")) +
        ggplot2::theme_classic(base_size = 12) +
        ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"),
                       axis.title = ggplot2::element_text(face = "bold"),
                       legend.position = "none")
      # Original manuscript Figure 3 panel limits, without deleting data.
      ylimit <- switch(info$variable,
                       X5a.Dihydrotestosterone = c(-1, 0),
                       Corticosterone = c(1, 2.25),
                       Ratio_Cortisol_Corticosterone = c(-3.25, -2.25))
      p + ggplot2::coord_cartesian(xlim = c(-1, 3), ylim = ylimit)
    }
    figure3 <- patchwork::wrap_plots(
      lapply(seq_len(nrow(figure3_specs)), plot_figure3_panel), ncol = 3
    )
    print(figure3)
    cat("Figure 3 displayed in the RStudio Plots tab.\n")

    # All model summaries appear in the Console and in the TXT file.
    if (isTRUE(PRINT_ALL_MODEL_SUMMARIES)) {
      section("Detailed linear-model summaries: all 48 models")
      for (name in names(fits)) {
        obj <- fits[[name]]
        r <- obj$result
        cat("\n--- ", r$Metric, " | ", r$Sex, " | ", r$Hormone,
            " | n=", r$n, " ---\n", sep = "")
        show_model_summary(obj$model)
      }
    }


    # -------------------------------------------------------------------------
    # 7. Complementary RDA: one global 12-variable RDA per sex
    # -------------------------------------------------------------------------
    # RDA is complementary, not a replacement for hormone-specific LMs.
    # Use the same 65-bird PEI analysis sample. Hormones are z-scaled here ONLY.
    section("Complementary partial RDA: complete endocrine profile by sex")
    rda_objects <- list()
    rda_results <- list()
    rda_loadings <- list()
    for (sex in c("F", "M")) {
      d <- dplyr::filter(peidat, Sexe == sex)
      Y <- scale(as.matrix(d[, response_cols, drop = FALSE]))
      if (anyNA(Y)) stop("RDA hormone standardization produced missing values.")
      colnames(Y) <- hormone_info$Hormone
      rd <- vegan::rda(Y ~ PEI_std + Condition(Annee + SMI_std), data = d)
      set.seed(123)
      permutation <- vegan::anova.cca(rd, by = "term", permutations = 999)
      rsq <- vegan::RsquareAdj(rd)
      pval <- as.numeric(permutation["PEI_std", "Pr(>F)"])
      summ <- tibble::tibble(
        Sex = if (sex == "F") "Females" else "Males",
        n = nrow(d),
        R2 = as.numeric(rsq$r.squared),
        adjusted_R2 = as.numeric(rsq$adj.r.squared),
        p_value = pval
      )
      rda_results[[sex]] <- summ
      rda_objects[[sex]] <- list(model = rd, permutation = permutation)
      loading <- vegan::scores(rd, display = "species", choices = 1, scaling = 2)
      rda_loadings[[sex]] <- tibble::tibble(
        Sex = summ$Sex,
        Hormone = rownames(loading),
        RDA1_loading = as.numeric(loading[, 1])
      )
      cat("\nRDA permutation test — ", summ$Sex, ":\n", sep = "")
      show_object(permutation)
    }
    rda_table <- dplyr::bind_rows(rda_results)
    show_table(rda_table)
    cat("\nRDA1 hormone loadings (exploratory; not a significance test):\n")
    show_table(dplyr::bind_rows(rda_loadings))


    # -------------------------------------------------------------------------
    # 7.1. RDA1 loadings figure, restored from the original analysis script.
    # Positive/negative loadings are descriptive; these are NOT significance tests.
    # -------------------------------------------------------------------------
    section("RDA figure: RDA1 hormone loadings, females and males")

    rda_plot_data <- dplyr::bind_rows(rda_loadings) |>
      dplyr::left_join(
        dplyr::select(hormone_info, Hormone, `Endocrine group`),
        by = "Hormone"
      ) |>
      dplyr::mutate(
        Hormone_plot = dplyr::case_when(
          Hormone == "5α-Dihydrotestosterone" ~ "5α-DHT",
          Hormone == "17β-Estradiol (E2)" ~ "17β-Estradiol",
          Hormone == "Cortisol/Corticosterone ratio" ~ "Cortisol:Corticosterone",
          Hormone == "T3/T4 ratio" ~ "T3:T4",
          TRUE ~ Hormone
        ),
        Sex = factor(Sex, levels = c("Females", "Males")),
        endocrine_group = factor(
          `Endocrine group`,
          levels = c("Sex steroids", "Glucocorticoids", "Thyroid hormones")
        ),
        fill_cat = dplyr::case_when(
          Sex == "Females" & RDA1_loading >= 0 ~ "F_up",
          Sex == "Females" & RDA1_loading < 0 ~ "F_down",
          Sex == "Males" & RDA1_loading >= 0 ~ "M_up",
          Sex == "Males" & RDA1_loading < 0 ~ "M_down"
        ),
        Hormone_plot = factor(
          Hormone_plot,
          levels = rev(c(
            "5α-DHT", "Testosterone", "17β-Estradiol", "Progesterone",
            "Cortisol", "Cortisone", "Corticosterone",
            "Cortisol:Corticosterone", "rT3", "T3", "T4", "T3:T4"
          ))
        )
      )

    if (anyNA(rda_plot_data$endocrine_group) ||
        anyNA(rda_plot_data$Hormone_plot) ||
        nrow(rda_plot_data) != 24L) {
      stop("RDA figure: unexpected hormone labels or number of loadings.")
    }

    fig_rda_global <- ggplot2::ggplot(
      rda_plot_data,
      ggplot2::aes(x = RDA1_loading, y = Hormone_plot, fill = fill_cat)
    ) +
      ggplot2::geom_col(width = 0.65) +
      ggplot2::geom_vline(
        xintercept = 0, color = "grey30",
        linewidth = 0.45, linetype = "dashed"
      ) +
      ggplot2::facet_grid(
        endocrine_group ~ Sex, scales = "free_y", space = "free_y"
      ) +
      ggplot2::scale_fill_manual(
        values = c(
          F_up = "#A9526B", F_down = "#D9B8C4",
          M_up = "#1A5276", M_down = "#A9C2D1"
        )
      ) +
      ggplot2::labs(x = "Loading on RDA1", y = NULL, fill = NULL) +
      ggplot2::theme_classic(base_size = 13) +
      ggplot2::theme(
        legend.position = "none",
        strip.background.x = ggplot2::element_rect(
          fill = "grey20", color = NA
        ),
        strip.text.x = ggplot2::element_text(
          face = "bold", size = 14, color = "white",
          margin = ggplot2::margin(t = 5, b = 5)
        ),
        strip.background.y = ggplot2::element_blank(),
        strip.text.y = ggplot2::element_text(
          face = "bold", size = 14, color = "black",
          margin = ggplot2::margin(l = 7, r = 3)
        ),
        axis.title.x = ggplot2::element_text(
          size = 13, face = "bold", margin = ggplot2::margin(t = 8)
        ),
        axis.text.x = ggplot2::element_text(size = 11, color = "grey20"),
        axis.text.y = ggplot2::element_text(
          size = 12, face = "bold", color = "grey15"
        ),
        axis.ticks.y = ggplot2::element_blank(),
        axis.line.y = ggplot2::element_blank(),
        panel.grid.major.x = ggplot2::element_line(
          color = "grey90", linewidth = 0.3
        ),
        panel.grid.major.y = ggplot2::element_blank(),
        panel.spacing.x = grid::unit(1.5, "lines"),
        panel.spacing.y = grid::unit(0.8, "lines"),
        plot.margin = ggplot2::margin(5, 10, 5, 5)
      )

    # The figure is printed at the END of the script, so it is immediately
    # visible in the RStudio Plots tab (Figure 3 is the preceding plot).
    cat("RDA1 loadings figure prepared (female/male × three endocrine groups).\\n")

    # -------------------------------------------------------------------------
    # 8. LM diagnostics (no automatic removal; no leave-one-out)
    # -------------------------------------------------------------------------
    section("Diagnostics for all 48 LMs")
    diagnostic_table <- purrr::imap_dfr(fits, function(obj, name) {
      model <- obj$model
      n <- stats::nobs(model)
      pnum <- model$rank
      standardized <- stats::rstandard(model)
      cook <- stats::cooks.distance(model)
      leverage <- stats::hatvalues(model)
      result <- obj$result
      tibble::tibble(
        Metric = result$Metric,
        Hormone = result$Hormone,
        Sex = result$Sex,
        n = n,
        max_abs_std_resid = max(abs(standardized), na.rm = TRUE),
        n_abs_std_resid_gt3 = sum(abs(standardized) > 3, na.rm = TRUE),
        max_Cooks_D = max(cook, na.rm = TRUE),
        n_Cooks_D_gt_4_over_n = sum(cook > 4 / n, na.rm = TRUE),
        n_leverage_gt_2p_over_n = sum(leverage > 2 * pnum / n,
                                     na.rm = TRUE)
      )
    })
    show_table(diagnostic_table, digits = 3)
    cat("\nDiagnostic thresholds are screening flags, not automatic exclusions.\n")

    if (isTRUE(SHOW_MODEL_DIAGNOSTIC_PLOTS)) {
      section("Residual vs fitted and normal Q-Q plots (raw p < 0.10 models)")
      for (i in seq_len(nrow(table2))) {
        r <- table2[i, ]
        sex <- if (as.character(r$Sex) == "Females") "F" else "M"
        key <- paste(as.character(r$Metric), sex, r$variable, sep = "__")
        old_par <- graphics::par(no.readonly = TRUE)
        graphics::par(mfrow = c(1, 2))
        graphics::plot(fits[[key]]$model, which = 1,
                       main = paste(r$Hormone, sex, "Residuals"))
        graphics::plot(fits[[key]]$model, which = 2,
                       main = paste(r$Hormone, sex, "Q-Q"))
        graphics::par(old_par)
        cat("Diagnostic plots displayed: ", as.character(r$Metric),
            " | ", r$Hormone, " | ", as.character(r$Sex), "\n", sep = "")
      }
    }

    # Keep Figure 3 and the RDA plot together at the end of Plots history.
    # RDA is the final displayed plot; Previous returns to Figure 3.
    print(figure3)
    print(fig_rda_global)
    cat("Plots: RDA loadings displayed last; click Previous for Figure 3.\n")

    section("Summary: manuscript continuous exposure analyses completed")
    cat("PEI = ", nrow(peidat), " birds; plasma = ", nrow(pldat),
        " birds; LMs = ", nrow(model_results),
        "; RDA = 2; Table 2 rows = ", nrow(table2), "\n", sep = "")
    cat("No exploratory alternative models or automated exclusions.\n")
    cat("Console and Plots were printed; only this TXT log is saved.\n")
    cat("TXT log: ", log_file, "\n", sep = "")
    invisible(list(
      PEI = pei,
      plasma_exposure = plasma,
      analysis_PEI = peidat,
      analysis_plasma = pldat,
      linear_models = fits,
      complete_results = model_results,
      Table2 = table2,
      SI_Females = SI_Females,
      SI_Males = SI_Males,
      Figure3 = figure3,
      Figure_RDA = fig_rda_global,
      RDA = rda_objects,
      RDA_summary = rda_table,
      diagnostics = diagnostic_table,
      text_log = log_file
    ))

  }, message = function(condition) {
    cat("MESSAGE: ", conditionMessage(condition), "\n", sep = "")
    invokeRestart("muffleMessage")
  }, warning = function(condition) {
    cat("WARNING: ", conditionMessage(condition), "\n", sep = "")
    invokeRestart("muffleWarning")
  })
}

# This direct call prints into Console and RStudio Plots even with Source (no echo).
continuous_analysis <- run_continuous_analysis()

