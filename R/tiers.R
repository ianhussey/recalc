# Tiers of analytic choices, and which software makes each one -------------------
#
# One table holds every analytic choice recalc varies. `tier` is about the
# choice itself; the software columns say which programs can produce it. Both
# feed the verdict in `.judge()`.
#
# standard: at least two of the seven common packages (SPSS, SAS, Stata, R,
#   jamovi, JASP, Prism) report it under the name a paper would use, or it is
#   the default of one of them.
# niche: a correct calculation that does not meet that rule.
# relabelled: an input read as a different quantity from the one reported (SDs
#   as SEs), looked for only when nothing else fits. A match does not show that
#   the input was mislabelled, only that the value would fit if it were.
#
# Software entries come from the program's documentation or source, or from
# outputs recorded in ianhussey/recalc-verification. A program in neither `yes`
# nor `no` is unknown, and an unknown never counts against a reported value.

.software_names <- c(
  "SPSS", "SAS", "Stata", "R", "jamovi", "JASP", "Prism",
  "NCSS", "MedCalc", "Python", "MATLAB", "OpenEpi", "web calculator"
)

.tier_names <- c("standard", "niche", "relabelled")

# The verdict on a value, or a source, that needs a niche choice.
.niche_verdict <- "consistent but niche choices"

# The verdict on a value that is inconsistent as reported, and would be
# consistent if the SDs were SEs.
.fits_if_se <- "inconsistent, fits if SE"

# The same for a two-sided p that would be consistent if the test were
# one-tailed.
.fits_if_one_tailed <- "inconsistent, fits if one-tailed"

.choice <- function(quantity, argument, choice, tier, description,
                    yes = character(), no = character(),
                    other_name = character()) {
  stopifnot(
    all(c(yes, no, other_name) %in% .software_names),
    !anyDuplicated(c(yes, no, other_name)),
    tier %in% .tier_names
  )
  status <- rep("unknown", length(.software_names))
  names(status) <- .software_names
  status[yes] <- "yes"
  status[no] <- "no"
  status[other_name] <- "other name"
  c(
    list(quantity = quantity, argument = argument, choice = choice,
         tier = tier, description = description),
    as.list(status)
  )
}

.build_choices <- function() {
  point_click <- c("SPSS", "jamovi", "JASP")
  d <- "Cohen's d"
  d1 <- "one-sample d"
  d_ci <- "Cohen's d CI"
  pd <- "paired Cohen's d"
  p22 <- "chi-squared p"
  ma <- "meta-analysis"
  or <- "odds ratio"
  or_ci <- "odds ratio CI"
  nnt <- "number needed to treat"
  decimals <- c("whole percentages", "percentages with 1 decimal",
                "percentages with 2 decimals")
  rounded_risks <- paste("calculated from", decimals)
  rounded_rd <- paste("calculated from a risk difference in", decimals)
  rows <- list(
    # t-test p
    .choice("t-test p", "p_methods", "student_t", "standard",
            "Student's t (equal variances)", .software_names[1:7]),
    .choice("t-test p", "p_methods", "welch_t", "standard",
            "Welch's t (unequal variances)", .software_names[1:6]),

    # one-way ANOVA
    .choice("one-way ANOVA", "p_methods", "classic_f", "standard",
            "Fisher's ANOVA (equal variances)", .software_names[1:7]),
    .choice("one-way ANOVA", "p_methods", "welch_f", "standard",
            "Welch's ANOVA (unequal variances)",
            c("SPSS", "SAS", "R", "jamovi", "JASP", "Prism")),

    # two-way ANOVA. R: aov() for type I, car::Anova() for types II and III.
    .choice("two-way ANOVA", "ss_types", "type1_rows", "standard",
            "type I sums of squares, row factor first",
            .software_names[1:6], "Prism"),
    .choice("two-way ANOVA", "ss_types", "type1_columns", "standard",
            "type I sums of squares, column factor first",
            .software_names[1:6], "Prism"),
    .choice("two-way ANOVA", "ss_types", "type2", "standard",
            "type II sums of squares",
            c("SPSS", "SAS", "R", "jamovi", "JASP"), "Prism"),
    .choice("two-way ANOVA", "ss_types", "type3", "standard",
            "type III sums of squares", .software_names[1:7]),
    .choice("two-way eta-squared", "eta2_types", "partial", "standard",
            "partial eta-squared", c("SPSS", "SAS", "Stata", "R", "jamovi", "JASP")),
    .choice("two-way eta-squared", "eta2_types", "listed", "standard",
            "share of all sums of squares in the table", c("R", "jamovi", "JASP")),
    .choice("two-way eta-squared", "eta2_types", "total", "niche",
            "share of the corrected total", other_name = "SAS"),

    # d: denominator
    .choice(d, "d_formulas", "pooled_df", "standard", "pooled SD",
            c(point_click, "Stata", "R", "web calculator")),
    .choice(d, "d_formulas", "simple_avg", "standard",
            "root mean of the two variances",
            c("R", "jamovi", "JASP"), "SPSS"),
    .choice(d, "d_formulas", "pooled_n", "niche", "SD pooled with N weights",
            no = point_click),
    .choice(d, "d_formulas", "n_divisor", "niche",
            "pooled SD with N, not N - 2, as divisor", "R", point_click),
    .choice(d, "d_formulas", "glass_sd1", "niche",
            "Glass's delta, SD of group 1", other_name = c("Stata", "R"),
            no = c("SPSS", "jamovi")),
    .choice(d, "d_formulas", "glass_sd2", "niche",
            "Glass's delta, SD of group 2",
            other_name = c("SPSS", "Stata", "R"), no = "jamovi"),
    .choice(d, "d_formulas", "from_t", "niche", "2t / sqrt(df)",
            no = c(point_click, "Stata")),
    # d: small-sample correction
    .choice(d, "hedges_correction", "none", "standard", "no correction",
            c(setdiff(.software_names[1:7], "SAS"), "web calculator")),
    .choice(d, "hedges_correction", "approx", "standard",
            "Hedges' correction (approximate)", "R", "Stata"),
    .choice(d, "hedges_correction", "exact", "standard",
            "Hedges' correction (exact)", c("Stata", "R")),
    .choice(d, "hedges_correction", "exact_unequal", "niche",
            "Hedges' correction with unequal-variance df", "R",
            c("Stata", "jamovi")),
    # d of a one-sample t-test
    .choice(d1, "d_formulas", "sample_sd", "standard", "sample SD",
            c(point_click, "R")),
    .choice(d1, "d_formulas", "n_divisor", "niche",
            "SD with N, not N - 1, as divisor"),
    .choice(d1, "hedges_correction", "none", "standard", "no correction",
            c(point_click, "R")),
    .choice(d1, "hedges_correction", "approx", "standard",
            "Hedges' correction (approximate)"),
    .choice(d1, "hedges_correction", "exact", "standard",
            "Hedges' correction (exact)", "R"),
    # d: CI
    .choice(d_ci, "ci_methods", "nct", "standard", "noncentral t CI",
            c("Stata", "R", "jamovi", "JASP")),
    .choice(d_ci, "ci_methods", "nct_unequal", "niche",
            "noncentral t CI with unequal variances", "R", "jamovi"),
    .choice(d_ci, "ci_methods", "wald_t", "niche", "d +/- t * SE",
            "R", c("Stata", "jamovi", "JASP")),
    .choice(d_ci, "ci_methods", "wald_z", "niche", "d +/- z * SE",
            no = c("Stata", "jamovi", "JASP")),
    .choice(d_ci, "ci_methods", "welch_t", "niche",
            "d +/- t * SE with Welch's df", no = c("Stata", "jamovi", "JASP")),
    .choice(d_ci, "se_formulas", "hedges_olkin", "standard",
            "Hedges-Olkin SE", c("R", "web calculator")),
    .choice(d_ci, "se_formulas", "cumming", "niche", "SE with df, not N"),
    .choice(d_ci, "se_formulas", "uncorrected", "niche",
            "SE without the d term"),
    .choice(d_ci, "se_formulas", "hedges_olkin_j", "niche",
            "Hedges-Olkin SE times Hedges' correction", "R"),

    # d of a paired t-test. SPSS: "standard deviation of the difference",
    # "average of variances" and "corrected standard deviation of the difference".
    # R: effectsize, metafor and MOTE (dav_sd).
    .choice(pd, "d_formulas", "dz", "standard", "d_z, SD of the change",
            c("SPSS", "R", "jamovi")),
    .choice(pd, "d_formulas", "dav", "standard",
            "d_av, root mean of the two variances", c("SPSS", "R")),
    .choice(pd, "d_formulas", "drm", "standard",
            "d_rm, SD of the change corrected for the correlation", c("SPSS", "R")),
    .choice(pd, "d_formulas", "dav_sd", "niche", "d_av, mean of the two SDs", "R"),
    .choice(pd, "d_formulas", "sd1", "niche", "SD at time 1", other_name = "R"),
    .choice(pd, "d_formulas", "sd2", "niche", "SD at time 2", other_name = "R"),
    .choice(pd, "hedges_correction", "none", "standard", "no correction",
            c("SPSS", "R", "jamovi")),
    .choice(pd, "hedges_correction", "approx", "standard",
            "Hedges' correction (approximate)", "R"),
    .choice(pd, "hedges_correction", "exact", "standard",
            "Hedges' correction (exact)", "R"),
    .choice(pd, "hedges_correction", "exact_2n", "niche",
            "Hedges' correction with 2(n - 1) df", "R"),

    # Cramer's V
    .choice("Cramer's V", "v_formulas", "plain", "standard", "Cramer's V",
            c("SPSS", "SAS", "Stata", "R", "jamovi", "JASP")),
    .choice("Cramer's V", "v_formulas", "bias_corrected", "niche",
            "Cramer's V with bias correction", "R"),

    # Risk ratio, risk difference and NNT. R: metafor's default for empty cells. Rounding an
    # NNT up is what guidelines advise (Cook & Sackett, 1995, and the CEBM), so authors do it.
    .choice("risk ratio", "percent_digits", "none", "standard", "unrounded risks"),
    .choice("risk ratio", "percent_digits", "printed", "standard",
            "the percentages as printed"),
    .choice("risk ratio", "percent_digits", "0", "niche", rounded_risks[1]),
    .choice("risk ratio", "percent_digits", "1", "niche", rounded_risks[2]),
    .choice("risk ratio", "percent_digits", "2", "niche", rounded_risks[3]),
    .choice("risk ratio", "zero_cells", "none", "standard", "no correction"),
    .choice("risk ratio", "zero_cells", "add_half", "standard",
            "0.5 added to each cell", "R"),
    .choice("risk difference", "percent_digits", "none", "standard", "unrounded risks"),
    .choice("risk difference", "percent_digits", "printed", "standard",
            "the percentages as printed"),
    .choice("risk difference", "percent_digits", "0", "niche", rounded_risks[1]),
    .choice("risk difference", "percent_digits", "1", "niche", rounded_risks[2]),
    .choice("risk difference", "percent_digits", "2", "niche", rounded_risks[3]),
    .choice("risk difference", "zero_cells", "none", "standard", "no correction"),
    .choice("risk difference", "zero_cells", "add_half", "standard",
            "0.5 added to each cell", "R"),
    .choice(nnt, "percent_digits", "none", "standard", "unrounded risks"),
    .choice(nnt, "percent_digits", "printed", "standard", "the percentages as printed"),
    .choice(nnt, "percent_digits", "0", "niche", rounded_risks[1]),
    .choice(nnt, "percent_digits", "1", "niche", rounded_risks[2]),
    .choice(nnt, "percent_digits", "2", "niche", rounded_risks[3]),
    .choice(nnt, "percent_digits", "rd_0", "niche", rounded_rd[1]),
    .choice(nnt, "percent_digits", "rd_1", "niche", rounded_rd[2]),
    .choice(nnt, "percent_digits", "rd_2", "niche", rounded_rd[3]),
    .choice(nnt, "nnt_rounding", "nearest", "standard", "nearest number"),
    .choice(nnt, "nnt_rounding", "up", "standard", "rounded up"),

    # Cohen's kappa. SAS: AGREE prints simple and weighted kappa, by default with linear
    # weights. Stata: kap, wgt(w) and wgt(w2), and kappa for raters who are not
    # distinguished. SPSS: Crosstabs, Weighted Kappa and Fleiss Multiple Rater Kappa. R: irr,
    # psych and vcd.
    .choice("Cohen's kappa", "weights", "unweighted", "standard", "unweighted kappa",
            c("SPSS", "SAS", "Stata", "R")),
    .choice("Cohen's kappa", "weights", "linear", "niche", "kappa with linear weights",
            other_name = c("SPSS", "SAS", "Stata", "R")),
    .choice("Cohen's kappa", "weights", "quadratic", "niche",
            "kappa with quadratic weights",
            other_name = c("SPSS", "SAS", "Stata", "R")),
    .choice("Cohen's kappa", "weights", "fleiss", "niche", "Fleiss' kappa",
            other_name = c("SPSS", "Stata", "R")),

    # 2x2 p
    .choice(p22, "p_methods", "pearson", "standard", "Pearson chi-squared",
            setdiff(.software_names, "MedCalc")),
    .choice(p22, "p_methods", "yates", "standard",
            "chi-squared with Yates' correction",
            setdiff(.software_names, c("Stata", "MedCalc", "MATLAB")),
            "Stata"),
    .choice(p22, "p_methods", "likelihood_ratio", "standard",
            "likelihood-ratio chi-squared",
            c("SPSS", "SAS", "Stata", "R", "jamovi", "JASP", "NCSS", "Python"),
            c("Prism", "OpenEpi")),
    .choice(p22, "p_methods", "n1_chisq", "niche",
            "N - 1 (Mantel-Haenszel) chi-squared",
            c("MedCalc", "web calculator"), "Prism",
            other_name = c("SPSS", "SAS", "NCSS", "OpenEpi")),
    .choice(p22, "p_methods", "fisher", "standard",
            "Fisher's exact (sum of small p-values)",
            c("SAS", "Stata", "R", "jamovi", "JASP", "Prism", "NCSS",
              "MedCalc", "Python", "MATLAB", "web calculator"),
            "OpenEpi"),
    .choice(p22, "p_methods", "fisher_central", "niche",
            "Fisher's exact (doubled one-sided p)",
            c("R", "OpenEpi", "web calculator"),
            c("SAS", "Stata", "jamovi", "JASP", "Prism", "NCSS", "Python",
              "MATLAB")),
    .choice(p22, "p_methods", "fisher_midp", "niche",
            "Fisher's mid-p (doubled one-sided)",
            c("R", "OpenEpi"),
            c("SAS", "jamovi", "JASP", "Prism", "Python", "MATLAB")),
    .choice(p22, "p_methods", "fisher_midp_sas", "niche",
            "Fisher's mid-p (SAS definition)",
            "SAS",
            c("jamovi", "JASP", "Prism", "Python", "MATLAB", "OpenEpi")),
    .choice(p22, "p_methods", "fisher_monte_carlo", "niche",
            "Fisher's exact test, estimated by simulation",
            c("SPSS", "SAS", "R")),
    .choice(p22, "p_methods", "wald_z", "niche",
            "z-test with unpooled SE", no = c("jamovi", "NCSS")),
    .choice(p22, "p_methods", "wald_logor", "standard",
            "Wald test of the log odds ratio (logistic regression)",
            "R"),
    .choice(p22, "p_methods", "wald_logor_cc", "niche",
            "Wald test of the log odds ratio, 0.5 added to each cell", "R"),

    # odds ratio
    .choice(or, "or_estimators", "uncond_mle", "standard",
            "cross-product odds ratio",
            c("SPSS", "SAS", "Stata", "R", "jamovi", "JASP")),
    .choice(or, "or_estimators", "cond_mle", "standard",
            "conditional maximum-likelihood odds ratio",
            c("R", "JASP"), c("Stata", "jamovi")),
    # R: metafor with to = "all"
    .choice(or, "or_cc_apply", "always", "niche",
            "0.5 added to each cell although none is 0", "R"),
    .choice(or_ci, "or_cc_apply", "always", "niche",
            "0.5 added to each cell although none is 0", "R"),
    .choice(or_ci, "or_ci_methods", "wald_logor", "standard",
            "Wald (Woolf) CI",
            c("SAS", "Stata", "R", "jamovi", "JASP", "Prism")),
    .choice(or_ci, "or_ci_methods", "cornfield_exact", "standard",
            "exact conditional CI", c("SAS", "Stata", "R", "JASP"),
            c("jamovi", "Prism")),
    .choice(or_ci, "or_ci_methods", "profile_likelihood", "standard",
            "profile-likelihood CI", c("SAS", "R"), "Prism"),
    .choice(or_ci, "or_ci_methods", "baptista_pike", "standard",
            "Baptista-Pike exact CI", c("Prism", "R"),
            c("SAS", "Stata", "jamovi", "JASP")),
    .choice(or_ci, "or_ci_methods", "midp_exact", "niche", "mid-p exact CI",
            c("SAS", "R"), c("Stata", "jamovi", "Prism")),

    # meta-analysis. `recalc_meta_software()` has the single packages. Most programs
    # offer every estimator, so here first tier means the default of a program: an
    # author who picks another one usually says so.
    .choice(ma, "tau2_methods", "common", "standard", "common-effect model",
            c("Stata", "R")),
    .choice(ma, "tau2_methods", "DL", "standard", "DerSimonian-Laird",
            c("SPSS", "Stata", "R")),
    .choice(ma, "tau2_methods", "REML", "standard", "REML",
            c("SPSS", "Stata", "R", "JASP")),
    .choice(ma, "tau2_methods", "ML", "niche", "maximum likelihood",
            c("SPSS", "Stata", "R")),
    .choice(ma, "tau2_methods", "PM", "niche", "Paule-Mandel (empirical Bayes)",
            c("SPSS", "Stata", "R")),
    .choice(ma, "tau2_methods", "HE", "niche", "Hedges", c("SPSS", "Stata", "R")),
    .choice(ma, "tau2_methods", "HS", "niche", "Hunter-Schmidt",
            c("SPSS", "Stata", "R")),
    .choice(ma, "tau2_methods", "SJ", "niche", "Sidik-Jonkman",
            c("SPSS", "Stata", "R")),
    .choice(ma, "ci_methods", "wald", "standard", "Wald CI", c("Stata", "R")),
    .choice(ma, "ci_methods", "hk", "standard", "Hartung-Knapp CI",
            c("SPSS", "Stata", "R", "JASP")),
    .choice(ma, "ci_methods", "hk_trunc", "niche", "truncated Hartung-Knapp CI",
            c("SPSS", "Stata", "R")),
    .choice(ma, "ci_methods", "t", "niche", "t-based CI without Hartung-Knapp",
            c("Stata", "R")),
    .choice(ma, "i2_methods", "q", "standard", "I-squared from Q", c("Stata", "R")),
    .choice(ma, "i2_methods", "tau2", "standard", "I-squared from tau-squared",
            c("Stata", "R", "JASP")),
    .choice(ma, "prediction_methods", "normal", "standard",
            "prediction interval, normal distribution", "R"),
    .choice(ma, "prediction_methods", "t_k1", "standard",
            "prediction interval, k - 1 df", "R"),
    .choice(ma, "prediction_methods", "t_k2", "standard",
            "prediction interval, k - 2 df", c("Stata", "R")),
    .choice(ma, "prediction_methods", "t_k1_hk", "standard",
            "prediction interval, k - 1 df, Hartung-Knapp SE", c("R", "JASP")),
    .choice(ma, "prediction_methods", "t_k2_hk", "niche",
            "prediction interval, k - 2 df, Hartung-Knapp SE", "R"),

    # inputs read as another quantity
    .choice("t-test p", "include_se_sd_confusion", "se_converted", "relabelled",
            "if the SDs were SEs", .software_names),
    .choice(d, "include_se_sd_confusion", "se_converted", "relabelled",
            "if the SDs were SEs", .software_names),
    .choice(d1, "include_se_sd_confusion", "se_converted", "relabelled",
            "if the SD were an SE", .software_names)
  )
  out <- .rows_to_df(rows)
  names(out) <- names(rows[[1L]])
  tibble::as_tibble(out)
}

# The table, built on first use.
.choices_cache <- new.env(parent = emptyenv())
.choices_table <- function() {
  if (is.null(.choices_cache$table)) {
    .choices_cache$table <- .build_choices()
  }
  .choices_cache$table
}

#' The analytic choices recalc considers, their tiers, and who makes them
#'
#' A reported result can be reproduced by a choice that every statistics
#' package makes, or only by one that hardly any does. recalc always runs all
#' of them, and says in the `verdict` column which kind was needed. This table
#' lists the choices, the tier each is in, and which software is known to make
#' it.
#'
#' @section Tiers:
#' \describe{
#'   \item{standard}{At least two of SPSS, SAS, Stata, R, jamovi, JASP and
#'     Prism report the quantity this way under the name a paper would use, or
#'     it is the default of one of them.}
#'   \item{niche}{A correct calculation that does not meet that rule: for
#'     example, one offered only by a web calculator, or printed by the common
#'     packages under a different name (Glass's delta reported as Cohen's d).}
#'   \item{relabelled}{An input read as a different quantity from the one
#'     reported: the SDs read as SEs. Tried when nothing else reproduces the
#'     value.}
#' }
#' A result that needs several choices has the tier of the least common one.
#'
#' @section Verdicts:
#' The `verdict` column of every result is one of:
#' \describe{
#'   \item{consistent}{A standard choice reproduces the reported value, or a
#'     choice made by the software you named in `software`.}
#'   \item{consistent but niche choices}{Only a niche choice reproduces it.}
#'   \item{other software only}{You named the software, and every choice that
#'     reproduces the value is one that this software is known not to offer.}
#'   \item{inconsistent, fits if SE}{Nothing reproduces it from the SDs as
#'     reported. If the reported SDs were SEs, it would be consistent.}
#'   \item{inconsistent, fits if one-tailed}{Nothing reproduces a *p* as
#'     two-sided. If the test were one-tailed, it would be consistent. Tried by the
#'     *t*-test checks before the SDs are read as SEs, and by [recalc_p_from_t_df()],
#'     [recalc_p_from_z()], [recalc_p_from_r()] and [recalc_estimate_ci_p()].}
#'   \item{inconsistent}{No choice considered reproduces it.}
#'   \item{not judged}{The value does not fit, but could if the paper used a method it does
#'     not mention, such as a ratio with a CI that is not a Wald interval; see
#'     [recalc_estimate_ci_p()], [recalc_d_from_t()], [recalc_v_from_chisq()] and
#'     [recalc_p_from_r()]. Also used for a risk ratio or kappa that does not exist for the
#'     counts.}
#' }
#' `consistent` is `TRUE` for the first three, `NA` for "not judged" and `FALSE` for the
#' others.
#' "Inconsistent, fits if SE" does not show that SEs were reported as SDs. It
#' says what would follow if they had been, and a value that is wrong for
#' another reason can fit too. The same holds for "fits if one-tailed". `matched_by` names the choices that reproduce the value, with
#' the software known to make them.
#'
#' @section Software:
#' Each software column is `"yes"`, `"no"`, `"unknown"`, or `"other name"` where
#' the program prints the value under another name (SPSS prints the N - 1
#' chi-squared as "Linear-by-Linear Association"). An entry is filled
#' in only from the program's documentation or source code, or from output
#' recorded in the package's validation. Programs differ between versions, and
#' `"no"` means "not in the versions looked at". `"R"` covers base R and the
#' packages car, effectsize, effsize, epitools, exact2x2, irr, lavaan, meta, metafor, MOTE,
#' psych, TOSTER and vcd. [recalc_meta_software()] has single programs for meta-analysis. An
#' `"unknown"` never counts against a reported value.
#'
#' @param quantity Optional character vector: return only these quantities, for
#'   example `"Cohen's d"`.
#' @return A tibble with one row per choice: `quantity`, `argument` (of the
#'   check that varies it), `choice`, `tier`, `description`, and one column per
#'   program.
#' @family helpers
#' @examples
#' recalc_choices("odds ratio CI")
#' @export
recalc_choices <- function(quantity = NULL) {
  out <- .choices_table()
  if (is.null(quantity)) {
    return(out)
  }
  bad <- setdiff(quantity, out$quantity)
  if (length(bad) > 0L) {
    stop(
      "Unknown quantity: ", paste(bad, collapse = ", "), ". Choose from: ",
      paste(unique(out$quantity), collapse = ", "), ".",
      call. = FALSE
    )
  }
  out[out$quantity %in% quantity, ]
}

# The software the paper says it used, as a name in `.software_names`.
.match_software <- function(software) {
  if (is.null(software) || all(is.na(software))) {
    return(NULL)
  }
  if (!is.character(software)) {
    stop("`software` must be a character string.", call. = FALSE)
  }
  i <- match(tolower(trimws(software)), tolower(.software_names))
  if (anyNA(i)) {
    stop(
      "`software` must be one of: ", paste(.software_names, collapse = ", "),
      ". Leave it out for any other program.",
      call. = FALSE
    )
  }
  .software_names[i]
}

# Internal: which discrete choices of a results frame are in the table.
# Others (direction, orientation) are settled by the user or are not a difference
# between programs, and have no tier. The same goes for a continuity correction of a
# table with a 0; without a 0 it is a niche choice.
.choice_columns <- c(
  p_method = "p_methods", method = "p_methods", d_formula = "d_formulas",
  hedges_correction = "hedges_correction", ci_method = "ci_methods",
  se_formula = "se_formulas", sd_interpretation = "include_se_sd_confusion",
  estimator = "or_estimators", cc_label = "or_cc_apply",
  ss_type = "ss_types", eta2_type = "eta2_types", v_formula = "v_formulas",
  risks_from = "percent_digits", zero_cells = "zero_cells",
  nnt_rounding = "nnt_rounding", kappa_weights = "weights"
)

# What a program can be said to do with a choice. A combination of choices has
# the status that comes first here; the best of several combinations is the one
# that comes last in the second order.
.status_and <- c("no", "unknown", "other name", "yes")
.status_or <- c("no", "other name", "unknown", "yes")

# Internal: verdict on one reported value.
#
# `methods` are the combinations of choices (pasted with "|", in the order of
# `cols`) and `reached` says which of them reproduce the reported value.
# `consistent` is the decision already made, over every combination including
# the SDs read as SEs; `.with_verdict()` turns it into FALSE for a value that
# only that reading fits.
# `set` names the arguments the user set. Their choices are first tier, whatever
# the table says.
.judge <- function(methods, cols, quantity, reached, consistent,
                   software = NULL, set = character()) {
  out <- list(verdict = NA_character_, matched_by = NA_character_)
  if (length(consistent) != 1L || is.na(consistent)) {
    return(out)
  }
  if (!consistent) {
    out$verdict <- "inconsistent"
    return(out)
  }
  out$verdict <- "consistent"
  reached <- which(reached %in% TRUE)
  if (length(reached) == 0L) {
    return(out)
  }
  if (.recording$on) {
    out$fits <- .fitting_choices(methods[reached], cols, quantity, software, set)
  }
  parts <- .method_choices(methods[reached], cols)
  table <- .choices_table()
  table <- table[table$quantity %in% quantity, ]
  key <- paste(table$argument, table$choice)
  n <- length(reached)
  tier <- rep(1L, n)
  status <- matrix("yes", n, length(.software_names),
                   dimnames = list(NULL, .software_names))
  made_by <- status # as `status`, but including the choices the user set
  text <- rep("", n)
  for (col in intersect(cols, names(.choice_columns))) {
    argument <- .choice_columns[[col]]
    if (identical(quantity, "odds ratio CI") && col == "ci_method") {
      argument <- "or_ci_methods"
    }
    row <- match(paste(argument, parts[[col]]), key)
    known <- !is.na(row)
    show <- known & !parts[[col]] %in% c("none", "z")
    text[show] <- paste0(
      text[show], ifelse(text[show] == "", "", ", "),
      table$description[row[show]]
    )
    for (s in .software_names) {
      now <- rep("yes", n)
      now[known] <- table[[s]][row[known]]
      made_by[, s] <- .status_and[
        pmin(match(made_by[, s], .status_and), match(now, .status_and))
      ]
    }
    if (argument %in% set) next
    tier[known] <- pmax(tier[known], match(table$tier[row[known]], .tier_names))
    for (s in .software_names) {
      now <- rep("yes", n)
      now[known] <- table[[s]][row[known]]
      status[, s] <- .status_and[
        pmin(match(status[, s], .status_and), match(now, .status_and))
      ]
    }
  }
  best <- tier == min(tier)
  if (min(tier) < 3L && !is.null(software)) {
    # the stated software settles the question where it is known; reading an input
    # as another quantity is not a feature of any program, so it is left out
    usable <- tier < 3L
    by <- apply(status[, software, drop = FALSE], 1L, function(s) {
      .status_or[max(match(s, .status_or))]
    })
    if (any(by[usable] == "yes")) {
      best <- usable & by == "yes"
      out$verdict <- "consistent"
    } else if (any(by[usable] == "unknown")) {
      best <- usable & by == "unknown"
      best <- best & tier == min(tier[best])
      out$verdict <- c("consistent", .niche_verdict)[min(tier[best])]
    } else if (any(by[usable] == "other name")) {
      best <- usable & by == "other name"
      out$verdict <- .niche_verdict
    } else {
      out$verdict <- "other software only"
    }
  } else {
    out$verdict <- c("consistent", .niche_verdict, .fits_if_se)[min(tier)]
  }
  pick <- which(best)
  pick <- pick[order(tier[pick], nchar(text[pick]))]
  label <- vapply(pick, function(i) {
    programs <- .software_names[made_by[i, ] %in% c("yes", "other name")]
    if (tier[i] == 3L || length(programs) == 0L) {
      text[i]
    } else {
      paste0(text[i], " [", paste(programs, collapse = ", "), "]")
    }
  }, character(1))
  label <- unique(label[label != ""])
  if (length(label) > 0L) {
    more <- length(label) - 3L
    out$matched_by <- paste0(
      paste(utils::head(label, 3L), collapse = "; "),
      if (more > 0L) paste0("; and ", more, " more") else ""
    )
  }
  out
}

# Internal: the arguments in `args` that the user set, by name.
.set_by_user <- function(args, names) {
  names[!vapply(args[names], is.null, logical(1))]
}

# Internal: which methods' rounded intervals contain a reported value (or, for
# an inequality, can satisfy it). `prefix` names the interval's columns.
.methods_reached <- function(intervals, value, operator, digits, prefix) {
  if (is.null(intervals) || is.na(value)) {
    return(logical(0))
  }
  col <- function(side) intervals[[paste0(prefix, "_", side)]]
  if (operator != "equals") {
    return(.meets_threshold(col("min"), col("max"), value, operator))
  }
  tol <- 10^(-digits) * 1e-6
  value >= col("min_rounded") - tol & value <= col("max_rounded") + tol
}

# Internal: put a judgement on a standard row. A value that fits only if
# the SDs were SEs is inconsistent as reported.
.with_verdict <- function(row, judged) {
  if (judged$verdict %in% .fits_if_se) {
    row$consistent <- FALSE
  }
  row$verdict <- judged$verdict
  row$matched_by <- judged$matched_by
  if (.recording$on) {
    row$.fits <- list(judged$fits)
  }
  row
}
