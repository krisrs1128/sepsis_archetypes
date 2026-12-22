# Builds data/results/summary.json for the report from the saved result files.
# One small function per group of keys; each takes plain data frames so it can be tested on tiny inputs.
# Keys are documented in report/KEYS.md.

# (data.frame, int, string, int) -> string; markers with the largest absolute loading on a factor
top_markers <- function(loadings, factor, col = "scaled", n = 4L) {
    x <- loadings[loadings$factor == factor, ]
    paste(head(x$marker[order(-abs(x[[col]]))], n), collapse = ", ")
}

# (data.frame x3) -> list; top markers per factor and step (scaled loadings), raw top 5 for activation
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
        level_top = paste0("factor 1: ", lv[1], "; factor 2: ", lv[2]),
        response_factor1_top = rs[1], response_factor2_top = rs[2],
        response_top = paste0("factor 1: ", rs[1], "; factor 2: ", rs[2])
    )
}

# (data.frame, int, number, number) -> list; patients confidently and uncertainly in the top 10
top10_counts <- function(top10, factor, high = 0.8, low = 0.2) {
    p <- top10$p_top[top10$factor == factor]
    list(n80 = sum(p > high), n_uncertain = sum(p > low & p < high))
}

# (data.frame, int) -> string; "id (p), ..." for the stand-outs of one factor, highest first
standout_text <- function(standout, factor) {
    x <- standout[standout$factor == factor, ]
    x <- x[order(-x$p_top), ]
    paste(sprintf("%s (%.2f)", x$patient, x$p_top), collapse = ", ")
}

# (data.frame, data.frame, list) -> list; patient counts and stand-outs; matched = factor index per average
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

# (list) -> list; agreement of the model with the simple cytokine and endothelial averages
average_keys <- function(averages) {
    list(
        spearman_cytokine = averages$spearman$cytokine[1],
        spearman_endothelial = averages$spearman$endothelial[2],
        n_changed_cytokine = averages$n_changed$cytokine,
        n_changed_endothelial = averages$n_changed$endothelial
    )
}

# (data.frame) -> list; adjusted p-values of the exploratory clinical associations
clinical_keys <- function(clinical) {
    best <- clinical[which.min(clinical$p_bh), ]
    list(
        n_tests = nrow(clinical), min_adj_p = min(clinical$p_bh), min_holm_p = min(clinical$p_holm),
        min_raw_p = min(clinical$p), n_bh_below_01 = sum(clinical$p_bh < 0.1),
        n_raw_below_05 = sum(clinical$p < 0.05),
        top_variable = best$variable, top_score = best$score
    )
}

# (data.frame) -> list; observed value, p-value and 90% range of the replicates for each statistic
ppc_keys <- function(ppc) {
    pick <- c(
        cor_arms = "cor_arms", frac_rise_drug = "frac_up", skewness = "skew_no",
        marker_cor = "cor_within_no", max_influence = "pc1_top_share"
    )
    out <- list()
    for (key in names(pick)) {
        r <- ppc[ppc$stat == pick[[key]], ]
        out[[key]] <- r$observed
        out[[paste0(key, "_p")]] <- r$p
        out[[paste0(key, "_range")]] <- sprintf("%.3g to %.3g", r$rep_q05, r$rep_q95)
    }
    out
}

# (data.frame, data.frame) -> list; stable and unstable refit counts and the 3-factor refit details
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

# (data.frame) -> list; value column of one test row, as given
table4_value <- function(table4, pattern) {
    rows <- table4[grepl(pattern, table4$test, fixed = TRUE), ]
    if (nrow(rows) == 0) stop("no table4 row matching: ", pattern, call. = FALSE)
    rows
}

# (data.frame) -> list; the validation results of notes/table4.csv
validation_keys <- function(table4) {
    val <- function(p) as.numeric(table4_value(table4, p)$value[1])
    vals <- function(ps) vapply(ps, function(p) table4_value(table4, p)$value[1], "")
    passed <- function(ps) all(vapply(ps, function(p) isTRUE(table4_value(table4, p)$pass[1]), NA))
    strip <- function(x) trimws(sub("\\s*\\(.*$", "", x))
    cov_rows <- c("activation 90% coverage", "level 90% coverage", "response 90% coverage")
    sbc_rows <- c("activation SBC, 300", "level SBC, 300", "response SBC, 300")
    agree <- table4[grepl("^Rust vs R", table4$test), ]
    list(
        activation_cor = val("activation score correlation"),
        response_cor = val("response score correlation"),
        d_coverage = paste(vals(cov_rows), collapse = " / "),
        sbc = sprintf(
            "%s (parameters with KS p < 0.01, activation / level / response: %s)",
            if (passed(sbc_rows)) "no clear departure" else "departure",
            paste(strip(vals(sbc_rows)), collapse = " / ")
        ),
        sbc_fixed_s = paste(strip(vals(c(
            "activation SBC with s fixed", "level SBC with s fixed", "response SBC with s fixed"
        ))), collapse = " / "),
        indep_cor = val("independence, mean Spearman"),
        indep_abs_cor = val("independence, median"),
        noise_share = val("pure noise max share, median"),
        noise_share_p95 = val("pure noise max share, p95"),
        min_ess_sim = min(as.numeric(vals(c("activation min ESS", "level min ESS", "response min ESS")))),
        rust_r_agree = sprintf(
            "%s (largest |z| %s)", if (all(agree$pass)) "agree" else "disagree",
            format(max(as.numeric(agree$value)))
        ),
        rust_r_real_z = val("Rust vs R, real_activation")
    )
}

# (character) -> list; held-out scores from the evidence table of the plan (section 3)
compare_keys <- function(plan_lines) {
    start <- grep("^\\| Step \\| Chosen model", plan_lines)[1]
    rows <- plan_lines[(start + 2):(start + 4)]
    cells <- lapply(strsplit(rows, "|", fixed = TRUE), function(r) trimws(r[-1]))
    chosen <- vapply(cells, function(r) as.numeric(gsub("\\*", "", r[2])), 0)
    alts <- lapply(cells, function(r) {
        parts <- trimws(strsplit(r[3], ";", fixed = TRUE)[[1]])
        as.numeric(sub("^.* (-?[0-9.]+)$", "\\1", parts))
    })
    list(
        activation = list(
            chosen = chosen[1], loglin = alts[[1]][1], asinh = alts[[1]][2], noplasma = alts[[1]][3]
        ),
        level = list(chosen = chosen[2], all_baseline = alts[[2]][1], nobaseline = alts[[2]][2]),
        response = list(chosen = chosen[3], given_level = alts[[3]][1], given_lumen = alts[[3]][2])
    )
}

# (matrix) -> number; largest R-hat over the columns of a draws-by-parameter matrix
max_rhat_matrix <- function(m) {
    max(apply(m, 2, function(v) suppressWarnings(posterior::rhat(v))))
}

# (list of draws) -> number; largest R-hat over all rotation-free parameters and loadings
max_rhat_fits <- function(fits) {
    max(vapply(fits, function(d) {
        lam <- t(matrix(d@lambda, prod(dim(d@lambda)[1:2]), dim(d@lambda)[3]))
        max(max_rhat_matrix(lam), vapply(param_matrices(d), max_rhat_matrix, 0))
    }, 0))
}

# (list, list) -> number; smallest correlation between matched scores of two fits
min_score_cor <- function(ref, alt) {
    mt <- match_factors(ref, alt)
    min(vapply(seq_len(ncol(ref)), function(j) abs(stats::cor(ref[, j], alt[, mt$index[j]])), 0))
}

# (list, list) -> list; ESS and R-hat
diagnostics_keys <- function(summary_fit, max_rhat) {
    list(
        min_ess = min(vapply(summary_fit$ess$per_step, function(s) s$min_all, 0)),
        max_rhat = max_rhat
    )
}

# (character) -> list; wrapper over the saved files under `root`; reads fits and the master sheet
build_summary <- function(root = ".") {
    res <- file.path(root, "data", "results")
    csv <- function(name) utils::read.csv(file.path(res, paste0(name, ".csv")), stringsAsFactors = FALSE)
    json <- function(name) jsonlite::read_json(file.path(res, paste0(name, ".json")), simplifyVector = TRUE)
    fit <- json("summary_fit")
    check <- json("summary_check")
    top10 <- csv("top10_activation")
    pk <- patient_keys(top10, csv("standout_activation"), check$averages$matched_factor)
    fits <- lapply(c("activation", "level", "response"), function(s) {
        readRDS(file.path(res, "fits", paste0(s, ".rds")))
    })
    names(fits) <- c("activation", "level", "response")
    comm <- vapply(fit$communality, max, 0)
    out <- list(
        diagnostics = diagnostics_keys(fit, sprintf("%.4f", max_rhat_fits(fits))),
        winsor = winsor_keys(root, fits$activation, readRDS(file.path(res, "fits", "activation_unclipped.rds"))),
        validation = validation_keys(utils::read.csv(file.path(root, "notes", "table4.csv"), stringsAsFactors = FALSE)),
        compare = compare_keys(readLines(file.path(root, "docs", "plan.md"))),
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

# (string, draws, draws) -> list; clipped residual count and score agreement of clipped vs unclipped fits
winsor_keys <- function(root, clipped_fit, unclipped_fit) {
    steps <- readRDS(file.path(root, "data", "processed", "activation.rds"))
    df <- read_master(list.files(file.path(root, "data"), pattern = "^[^~].*xlsx", full.names = TRUE)[1])
    prep <- prepare_steps(df)
    sc <- function(d) apply(d@f, c(1, 2), mean)
    list(
        n_clipped = unname(prep$clipped[["activation"]]), n_values = length(steps@y),
        score_cor = min_score_cor(sc(clipped_fit), sc(unclipped_fit))
    )
}

# (list, string) -> string; writes summary.json
write_summary_json <- function(summary, path) write_summary(summary, path)
