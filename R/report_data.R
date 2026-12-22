# Builds data/results/summary.json for the report from the saved result files.
# One small function per group of keys; each takes plain data frames so it can be tested on tiny inputs.
# Keys are documented in report/KEYS.md.

library(purrr)
library(glue)
library(stringr)
library(fs)
library(posterior, include.only = c("ess_bulk", "mcse_mean", "rhat"))
library(jsonlite, include.only = c("read_json", "write_json"))

#' Markers with the largest absolute loading on a factor.
#'
#' (data.frame, int, string, int) -> string
top_markers <- function(loadings, factor, col = "scaled", n = 4L) {
    x <- loadings[loadings$factor == factor, ]
    str_flatten(head(x$marker[order(-abs(x[[col]]))], n), ", ")
}

#' Top markers per factor and step (scaled loadings), raw top 5 for activation.
#'
#' (data.frame x3) -> list
loadings_keys <- function(activation, level, response) {
    both <- function(d) c(top_markers(d, 1L), top_markers(d, 2L))
    lv <- both(level)
    rs <- both(response)
    list(
        activation_factor1_top = top_markers(activation, 1L),
        activation_factor2_top = top_markers(activation, 2L),
        activation_factor1_raw_top = top_markers(activation, 1L, "mean", 5L),
        activation_factor2_raw_top = top_markers(activation, 2L, "mean", 5L),
        level_factor1_top = lv[1], level_factor2_top = lv[2],
        level_top = as.character(glue("factor 1: {lv[1]}; factor 2: {lv[2]}")),
        response_factor1_top = rs[1], response_factor2_top = rs[2],
        response_top = as.character(glue("factor 1: {rs[1]}; factor 2: {rs[2]}"))
    )
}

#' Patients confidently and uncertainly in the top 10.
#'
#' (data.frame, int, number, number) -> list
top10_counts <- function(top10, factor, high = 0.8, low = 0.2) {
    p <- top10$p_top[top10$factor == factor]
    list(n80 = sum(p > high), n_uncertain = sum(p > low & p < high))
}

#' "id (p), ..." for the stand-outs of one factor, highest first.
#'
#' (data.frame, int) -> string
standout_text <- function(standout, factor) {
    x <- standout[standout$factor == factor, ]
    x <- x[order(-x$p_top), ]
    str_flatten(glue("{x$patient} ({sprintf('%.2f', x$p_top)})"), ", ")
}

#' Patient counts and stand-outs; matched = factor index per average.
#'
#' (data.frame, data.frame, list) -> list
patient_keys <- function(top10, standout, matched) {
    cy <- top10_counts(top10, matched$cytokine)
    en <- top10_counts(top10, matched$endothelial)
    list(
        top10 = list(
            cytokine_n80 = cy$n80, endothelial_n80 = en$n80,
            cytokine_n_uncertain = cy$n_uncertain, endothelial_n_uncertain = en$n_uncertain
        ),
        patients = list(
            cytokine_standouts = standout_text(standout, matched$cytokine),
            endothelial_standouts = standout_text(standout, matched$endothelial)
        )
    )
}

#' Agreement of the model with the simple cytokine and endothelial averages.
#'
#' (list) -> list
average_keys <- function(averages) {
    list(
        spearman_cytokine = averages$spearman$cytokine[1],
        spearman_endothelial = averages$spearman$endothelial[2],
        n_changed_cytokine = averages$n_changed$cytokine,
        n_changed_endothelial = averages$n_changed$endothelial
    )
}

#' Adjusted p-values of the exploratory clinical associations.
#'
#' (data.frame) -> list
clinical_keys <- function(clinical) {
    best <- clinical[which.min(clinical$p_bh), ]
    list(
        n_tests = nrow(clinical), min_adj_p = min(clinical$p_bh), min_holm_p = min(clinical$p_holm),
        min_raw_p = min(clinical$p), n_bh_below_01 = sum(clinical$p_bh < 0.1),
        n_raw_below_05 = sum(clinical$p < 0.05),
        top_variable = best$variable, top_score = best$score
    )
}

#' Observed value, p-value and 90% range of the replicates for each statistic.
#'
#' (data.frame) -> list
ppc_keys <- function(ppc) {
    pick <- c(
        cor_arms = "cor_arms", frac_rise_drug = "frac_up", skewness = "skew_no",
        marker_cor = "cor_within_no", max_influence = "pc1_top_share"
    )
    out <- list()
    # three keys per statistic: observed value, p-value, replicate range
    for (key in names(pick)) {
        r <- ppc[ppc$stat == pick[[key]], ]
        out[[key]] <- r$observed
        out[[as.character(glue("{key}_p"))]] <- r$p
        out[[as.character(glue("{key}_range"))]] <-
            as.character(glue("{sprintf('%.3g', r$rep_q05)} to {sprintf('%.3g', r$rep_q95)}"))
    }
    out
}

#' Stable and unstable refit counts and the 3-factor refit details.
#'
#' (data.frame, data.frame) -> list
refit_keys <- function(verdict, stability) {
    f3 <- stability[stability$variant == "factors3", ]
    detail <- function(step) {
        x <- f3[f3$step == step & !f3$stable, ]
        x <- x[which.min(x$rho), ]
        list(rho = x$rho, overlap = x$overlap)
    }
    a <- detail("activation")
    l <- detail("level")
    list(
        stable_count = sum(verdict$stable), unstable_count = sum(!verdict$stable),
        factors3_activation_rho = a$rho, factors3_activation_overlap = a$overlap,
        factors3_level_rho = l$rho, factors3_level_overlap = l$overlap
    )
}

#' Rows of the validation table whose test name contains a pattern (fixed match); stops when none.
#'
#' (data.frame, string) -> data.frame
table4_value <- function(table4, pattern) {
    rows <- table4[str_detect(table4$test, fixed(pattern)), ]
    if (nrow(rows) == 0) fail(glue("no table4 row matching: {pattern}"))
    rows
}

#' The validation results of notes/table4.csv.
#'
#' (data.frame) -> list
validation_keys <- function(table4) {
    val <- function(p) as.numeric(table4_value(table4, p)$value[1])
    vals <- function(ps) map_chr(ps, \(p) table4_value(table4, p)$value[1])
    passed <- function(ps) all(map_lgl(ps, \(p) isTRUE(table4_value(table4, p)$pass[1])))
    strip <- function(x) str_trim(str_remove(x, "\\s*\\(.*$"))
    cov_rows <- c("activation 90% coverage", "level 90% coverage", "response 90% coverage")
    sbc_rows <- c("activation SBC, 300", "level SBC, 300", "response SBC, 300")
    agree <- table4[str_detect(table4$test, "^Rust vs R"), ]
    sbc_verdict <- if (passed(sbc_rows)) "no clear departure" else "departure"
    sbc_ks <- str_flatten(strip(vals(sbc_rows)), " / ")
    agree_verdict <- if (all(agree$pass)) "agree" else "disagree"
    # score recovery, coverage and SBC results
    list(
        activation_cor = val("activation score correlation"),
        response_cor = val("response score correlation"),
        d_coverage = str_flatten(vals(cov_rows), " / "),
        sbc = as.character(glue(
            "{sbc_verdict} (parameters with KS p < 0.01, activation / level / response: {sbc_ks})"
        )),
        sbc_fixed_s = str_flatten(strip(vals(c(
            "activation SBC with s fixed", "level SBC with s fixed", "response SBC with s fixed"
        ))), " / "),
        # independence and pure-noise checks
        indep_cor = val("independence, mean Spearman"),
        indep_abs_cor = val("independence, median"),
        noise_share = val("pure noise max share, median"),
        noise_share_p95 = val("pure noise max share, p95"),
        min_ess_sim = min(as.numeric(vals(c("activation min ESS", "level min ESS", "response min ESS")))),
        rust_r_agree = as.character(glue(
            "{agree_verdict} (largest |z| {format(max(as.numeric(agree$value)))})"
        )),
        rust_r_real_z = val("Rust vs R, real_activation")
    )
}

#' Held-out scores from the evidence table of the plan (section 3).
#'
#' (character) -> list
compare_keys <- function(plan_lines) {
    # the three table rows follow the header and its separator line
    start <- str_which(plan_lines, "^\\| Step \\| Chosen model")[1]
    rows <- plan_lines[(start + 2):(start + 4)]
    cells <- map(str_split(rows, fixed("|")), \(r) str_trim(r[-1]))
    chosen <- map_dbl(cells, \(r) as.numeric(str_remove_all(r[2], "\\*")))
    # alternatives are "name score; name score"; keep the trailing number of each
    alts <- map(cells, \(r) {
        parts <- str_trim(str_split_1(r[3], fixed(";")))
        as.numeric(str_replace(parts, "^.* (-?[0-9.]+)$", "\\1"))
    })
    list(
        activation = list(
            chosen = chosen[1], loglin = alts[[1]][1], asinh = alts[[1]][2], noplasma = alts[[1]][3]
        ),
        level = list(chosen = chosen[2], all_baseline = alts[[2]][1], nobaseline = alts[[2]][2]),
        response = list(chosen = chosen[3], given_level = alts[[3]][1], given_lumen = alts[[3]][2])
    )
}

#' Largest R-hat over the columns of a draws-by-parameter matrix.
#'
#' (matrix) -> number
max_rhat_matrix <- function(m) {
    max(apply(m, 2, function(v) suppressWarnings(rhat(v))))
}

#' Largest R-hat over all rotation-free parameters and loadings.
#'
#' (list of draws) -> number
max_rhat_fits <- function(fits) {
    max(map_dbl(fits, \(d) {
        lam <- t(matrix(d@lambda, prod(dim(d@lambda)[1:2]), dim(d@lambda)[3]))
        max(max_rhat_matrix(lam), map_dbl(param_matrices(d), max_rhat_matrix))
    }))
}

#' Smallest correlation between matched scores of two fits.
#'
#' (list, list) -> number
min_score_cor <- function(ref, alt) {
    mt <- match_factors(ref, alt)
    min(map_dbl(seq_len(ncol(ref)), \(j) abs(cor(ref[, j], alt[, mt$index[j]]))))
}

#' ESS and R-hat.
#'
#' (list, number) -> list
diagnostics_keys <- function(summary_fit, max_rhat) {
    list(
        min_ess = min(map_dbl(summary_fit$ess$per_step, \(s) s$min_all)),
        max_rhat = max_rhat
    )
}

#' Wrapper over the saved files under `root`; reads fits and the master sheet.
#'
#' (character) -> list
build_summary <- function(root = ".") {
    res <- path(root, "data", "results")
    csv <- function(name) read.csv(path(res, glue("{name}.csv")), stringsAsFactors = FALSE)
    json <- function(name) read_json(path(res, glue("{name}.json")), simplifyVector = TRUE)
    fit <- json("summary_fit")
    check <- json("summary_check")
    top10 <- csv("top10_activation")
    pk <- patient_keys(top10, csv("standout_activation"), check$averages$matched_factor)
    # one saved fit per step, named by step
    fits <- c("activation", "level", "response") |>
        set_names() |>
        map(\(s) readRDS(path(res, "fits", glue("{s}.rds"))))
    comm <- map_dbl(fit$communality, max)
    unclipped <- readRDS(path(res, "fits", "activation_unclipped.rds"))
    table4 <- read.csv(path(root, "notes", "table4.csv"), stringsAsFactors = FALSE)
    # one block of keys per report section
    out <- list(
        diagnostics = diagnostics_keys(fit, sprintf("%.4f", max_rhat_fits(fits))),
        winsor = winsor_keys(root, fits$activation, unclipped),
        validation = validation_keys(table4),
        compare = compare_keys(readLines(path(root, "docs", "plan.md"))),
        loadings = loadings_keys(csv("loadings_activation"), csv("loadings_level"), csv("loadings_response")),
        noise = list(
            explained_share_real = comm[["activation"]], level_max_share = comm[["level"]],
            response_max_share = comm[["response"]]
        ),
        top10 = pk$top10, patients = pk$patients, avg = average_keys(check$averages),
        clinical = clinical_keys(csv("clinical_associations")),
        ppc = ppc_keys(csv("ppc")),
        refit = refit_keys(csv("stability_verdict"), csv("stability"))
    )
    out
}

#' Clipped residual count and score agreement of clipped vs unclipped fits.
#'
#' (string, draws, draws) -> list
winsor_keys <- function(root, clipped_fit, unclipped_fit) {
    steps <- readRDS(path(root, "data", "processed", "activation.rds"))
    # first spreadsheet in data/, ignoring "~" lock files
    files <- dir_ls(path(root, "data"))
    xlsx <- files[str_detect(path_file(files), "^[^~].*xlsx")][1]
    df <- read_master(as.character(xlsx))
    prep <- prepare_steps(df)
    sc <- function(d) apply(d@f, c(1, 2), mean)
    list(
        n_clipped = unname(prep$clipped[["activation"]]), n_values = length(steps@y),
        score_cor = min_score_cor(sc(clipped_fit), sc(unclipped_fit))
    )
}

#' Writes summary.json.
#'
#' (list, string) -> string
write_summary_json <- function(summary, path) write_summary(summary, path)
