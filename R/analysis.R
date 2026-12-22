#' Helpers for the real-data fit and checks (notebooks 03 and 04). One thing per function.

library(purrr)
library(glue)
library(fs)
library(jsonlite, include.only = c("read_json", "write_json"))
library(posterior, include.only = c("ess_bulk", "mcse_mean", "rhat"))

# ---- scores and loadings ------------------------------------------------------

#' Posterior mean scores, rows named by patient.
#'
#' (step, draws) -> matrix n x k
score_matrix <- function(step, d) {
    m <- apply(d@f, c(1, 2), mean)
    rownames(m) <- rownames(step@y)
    m
}

#' Probability that each patient is in the top `top` on each factor.
#'
#' (draws, int) -> matrix n x k
top_probability <- function(d, top = 10L) {
    k <- dim(d@f)[2]
    # vapply kept: strict numeric columns, one per factor
    out <- vapply(seq_len(k), function(j) {
        rowMeans(apply(d@f[, j, ], 2, function(x) rank(-x) <= top))
    }, numeric(dim(d@f)[1]))
    matrix(out, nrow = dim(d@f)[1])
}

#' Scores table with one row per patient and factor.
#'
#' (step, draws, int) -> data.frame
scores_table <- function(step, d, top = 10L) {
    n <- dim(d@f)[1]
    k <- dim(d@f)[2]
    p_top <- top_probability(d, top)
    map(seq_len(k), \(j) {
        a <- d@f[, j, ]
        data.frame(
            patient = rownames(step@y), factor = j, mean = rowMeans(a),
            sd = apply(a, 1, sd), q05 = apply(a, 1, quantile, 0.05),
            q95 = apply(a, 1, quantile, 0.95), p_top = p_top[, j]
        )
    }) |> list_rbind()
}

#' Posterior mean and 90% interval of each loading.
#'
#' (step, draws) -> data.frame
loadings_table <- function(step, d) {
    p <- dim(d@lambda)[1]
    k <- dim(d@lambda)[2]
    map(seq_len(k), \(j) {
        a <- d@lambda[, j, ]
        data.frame(
            marker = step@markers, factor = j, mean = rowMeans(a),
            q05 = apply(a, 1, quantile, 0.05),
            q95 = apply(a, 1, quantile, 0.95),
            scaled = d@s * rowMeans(a)
        )
    }) |> list_rbind()
}

#' Posterior mean of the standardized residual (patient x marker).
#'
#' (step, draws, int) -> matrix n x p
residual_matrix <- function(step, d, n_use = 500L) {
    idx <- unique(round(seq(1, dim(d@theta)[3], length.out = n_use)))
    acc <- map(idx, \(t) {
        th <- matrix(d@theta[, , t], nrow = dim(d@theta)[1])
        scaled_residual(step, th, d@s)
    }) |> reduce(`+`)
    acc <- acc / length(idx)
    dimnames(acc) <- list(rownames(step@y), step@markers)
    acc
}

#' Smallest bulk ESS over the loadings after alignment.
#'
#' (draws) -> number
ess_lambda <- function(d) {
    flat <- t(matrix(d@lambda, prod(dim(d@lambda)[1:2]), dim(d@lambda)[3]))
    min(apply(flat, 2, function(v) suppressWarnings(ess_bulk(v))))
}

# ---- stability of refits ------------------------------------------------------

#' Alt column and sign matching each ref column.
#'
#' (matrix n x k, matrix n x k2) -> list(index, sign)
match_factors <- function(ref, alt) {
    cc <- cor(ref, alt)
    index <- integer(ncol(ref))
    for (j in seq_len(ncol(ref))) {
        score <- abs(cc[j, ])
        score[index[seq_len(j - 1)]] <- -1
        index[j] <- which.max(score)
    }
    list(index = index, sign = sign(cc[cbind(seq_len(ncol(ref)), index)]))
}

#' Size of the overlap of the two top sets.
#'
#' (numeric, numeric, int) -> int
top_overlap <- function(a, b, top = 10L) {
    top <- min(top, length(a))
    length(intersect(order(-a)[seq_len(top)], order(-b)[seq_len(top)]))
}

#' Spearman correlation and top-set overlap of each reference factor with its best match in
#' `alt`, on the patients both fits share. Stable: rho >= min_rho and overlap >= min_overlap.
#'
#' (matrix, matrix, number, int, int) -> data.frame
stability_table <- function(ref, alt, min_rho = 0.9, min_overlap = 7L, top = 10L) {
    common <- intersect(rownames(ref), rownames(alt))
    r <- ref[common, , drop = FALSE]
    a <- alt[common, , drop = FALSE]
    mt <- match_factors(r, a)
    map(seq_len(ncol(r)), \(j) {
        b <- mt$sign[j] * a[, mt$index[j]]
        rho <- cor(r[, j], b, method = "spearman")
        ov <- top_overlap(r[, j], b, top)
        data.frame(
            factor = j, matched = mt$index[j], rho = rho, overlap = ov, n = length(common),
            stable = rho >= min_rho && ov >= min_overlap
        )
    }) |> list_rbind()
}

# ---- model variants -----------------------------------------------------------

#' Same data, k factors.
#'
#' (step, int) -> step
step_with_factors <- function(step, k) {
    pr <- step@prior
    pr$k <- as.integer(k)
    step(step@y, step@x, step@form, step@markers, step@d_lab, pr)
}

#' Activation with the prior sd of log d set to `sd` (near zero fixes d).
#'
#' (step, number) -> step
step_with_fixed_d <- function(step, sd = 1e-3) {
    pr <- step@prior
    pr$theta_sd[, 1] <- sd
    step(step@y, step@x, step@form, step@markers, step@d_lab, pr)
}

#' The step with the patients named in `ids` removed.
#'
#' (step, character) -> step
drop_patients <- function(step, ids) {
    keep <- which(!rownames(step@y) %in% ids)
    x <- if (is.null(step@x)) NULL else step@x[keep, , drop = FALSE]
    step(step@y[keep, , drop = FALSE], x, step@form, step@markers, step@d_lab, step@prior)
}

#' The same three steps with no Winsorizing at all.
#'
#' (data.frame, numeric) -> list of steps
unclipped_steps <- function(df, d_lab) {
    mk <- master_markers(df)
    g <- function(kind) marker_matrix(df, kind, mk)
    log_p <- log(g("plasma"))
    log_l <- log(g("lumen"))
    ok <- complete.cases(g("NO"), g("DT"))
    sd <- level_contrast(log(g("NO")[ok, ]), log(g("DT")[ok, ]))
    list(
        activation = step(log_l, log_p, "activation", mk, unname(d_lab)),
        level = build_level(sd$S, log_l[ok, ]),
        response = build_response(sd$delta)
    )
}

#' The steps a named variant refits.
#'
#' (list, list, string, character, int) -> list of steps
variant_steps <- function(steps, raw, variant, drop_ids = c("#0002", "#0095"), k = 3L) {
    switch(variant,
        factors3 = map(steps, step_with_factors, k = k),
        drop_extremes = map(steps, drop_patients, ids = drop_ids),
        unclipped = raw,
        fixed_d = list(activation = step_with_fixed_d(steps$activation)),
        stop(glue("unknown variant: {variant}"), call. = FALSE)
    )
}

#' Fit every step, keeping the names.
#'
#' (list of steps, int, int, int) -> list of draws
fit_steps <- function(steps, iter = 50000L, burn = 5000L, seed = 1L) {
    map(steps, fit_step, iter = iter, burn = burn, seed = seed)
}

# ---- posterior predictive checks ----------------------------------------------

#' Moment skewness of each column.
#'
#' (matrix) -> numeric
column_skewness <- function(x) {
    apply(x, 2, function(v) mean((v - mean(v))^3) / sd(v)^3 * (1 - 1 / length(v))^1.5)
}

#' The check statistics of plan section 5 for NO and DT.
#'
#' (matrix, matrix) -> named numeric
arm_stats <- function(no, dt) {
    delta <- dt - no
    cn <- cor(no)
    pc1 <- prcomp(no, scale. = TRUE)$x[, 1]^2
    c(
        cor_arms = median(diag(cor(no, dt))),
        frac_up = mean(delta > 0),
        markers_up = mean(colMeans(delta) > 0),
        skew_no = median(abs(column_skewness(no))),
        skew_delta = median(abs(column_skewness(delta))),
        cor_within_no = mean(abs(cn[upper.tri(cn)])),
        max_z_no = max(abs(scale(no))),
        max_z_delta = max(abs(scale(delta))),
        pc1_top_share = max(pc1) / sum(pc1)
    )
}

#' Replicated experiments: S from the level fit given observed lumen, Delta from the response fit.
#'
#' (step, draws, step, draws, int, int or NULL) -> matrix n_rep x stats
ppc_replicates <- function(level_step, level_d, response_step, response_d, n_rep = 500L,
                           seed = NULL) {
    if (!is.null(seed)) set.seed(seed)
    il <- sample.int(dim(level_d@lambda)[3], n_rep, replace = TRUE)
    ir <- sample.int(dim(response_d@lambda)[3], n_rep, replace = TRUE)
    # vapply kept: strict numeric(9) rows, draws taken in replicate order
    t(vapply(seq_len(n_rep), function(r) {
        s <- simulate_from_draws(level_step, level_d, il[r], new_f = TRUE)@y
        dl <- simulate_from_draws(response_step, response_d, ir[r], new_f = TRUE)@y
        arms <- recover_arms(s, dl)
        arm_stats(arms$no, arms$dt)
    }, numeric(9)))
}

#' Observed value, replicate summary and p-value. The p-value is a two-sided posterior
#' predictive p-value with a +1 correction.
#'
#' (named numeric, matrix reps x stats) -> data.frame
ppc_summary <- function(observed, replicates) {
    stat <- names(observed)
    map(stat, \(s) {
        r <- replicates[, s]
        o <- observed[[s]]
        p <- 2 * min(sum(r >= o) + 1, sum(r <= o) + 1) / (length(r) + 1)
        data.frame(
            stat = s, observed = o, rep_mean = mean(r), rep_q05 = quantile(r, 0.05),
            rep_q95 = quantile(r, 0.95), p = min(1, p), row.names = NULL
        )
    }) |> list_rbind()
}

# ---- comparison with simple averages ------------------------------------------

#' Robust z-score (median, MAD) limited to +-3.
#'
#' (numeric) -> numeric
robust_z_capped <- function(x) {
    pmin(pmax((x - median(x, na.rm = TRUE)) / mad(x, na.rm = TRUE), -3), 3)
}

#' Simple activation averages: asinh of `_secreted` scaled by its median, robust z capped at 3,
#' averaged within the cytokine and the endothelial markers (as in docs/checks/c11.R).
#'
#' (data.frame, character, character) -> matrix n x 2
secreted_averages <- function(df, cytokines, endothelial) {
    sec <- marker_matrix(df, "secreted", master_markers(df))
    q <- apply(asinh(sweep(sec, 2, apply(abs(sec), 2, median), "/")), 2, robust_z_capped)
    out <- cbind(cytokine = rowMeans(q[, cytokines]), endothelial = rowMeans(q[, endothelial]))
    rownames(out) <- rownames(sec)
    out
}

#' Rank 1 is the highest value. A patient changes when the rank moves by `min_shift` or more,
#' or when membership of the top `top` differs.
#'
#' (named numeric, named numeric, int, int) -> data.frame
rank_change_table <- function(model, avg, min_shift = 10L, top = 10L) {
    common <- intersect(names(model), names(avg))
    rm <- rank(-model[common], ties.method = "first")
    ra <- rank(-avg[common], ties.method = "first")
    out <- data.frame(
        patient = common, rank_model = unname(rm), rank_avg = unname(ra),
        shift = unname(rm - ra), in_top_model = unname(rm <= top), in_top_avg = unname(ra <= top)
    )
    out$changed <- abs(out$shift) >= min_shift | out$in_top_model != out$in_top_avg
    out
}

# ---- clinical associations ----------------------------------------------------

#' Numeric clinical columns, rows named by patient.
#'
#' (data.frame, character) -> data.frame
clinical_table <- function(df, vars) {
    out <- as.data.frame(map(df[, vars, drop = FALSE], as.numeric))
    rownames(out) <- df$Patient_ID
    out
}

#' Two-level outcome: Wilcoxon p and AUC (probability that the higher level has the higher
#' score). Otherwise Spearman rho. p is NA when a group has fewer than 3 patients.
#'
#' (numeric, numeric) -> data.frame(type, n, effect, p)
association_test <- function(score, outcome) {
    # keep complete pairs only
    ok <- is.finite(score) & is.finite(outcome)
    s <- score[ok]
    y <- outcome[ok]
    n <- length(y)
    if (length(unique(y)) < 2) {
        return(data.frame(type = "constant", n = n, effect = NA_real_, p = NA_real_))
    }
    # two-level outcome: AUC and Wilcoxon test
    if (length(unique(y)) == 2) {
        g <- y == max(y)
        auc <- (sum(rank(s)[g]) - sum(g) * (sum(g) + 1) / 2) / (sum(g) * sum(!g))
        p <- if (min(sum(g), sum(!g)) < 3) {
            NA_real_
        } else {
            suppressWarnings(wilcox.test(s[g], s[!g], exact = FALSE)$p.value)
        }
        return(data.frame(type = "binary", n = n, effect = auc, p = p))
    }
    # otherwise Spearman correlation
    ct <- suppressWarnings(cor.test(s, y, method = "spearman", exact = FALSE))
    data.frame(type = "continuous", n = n, effect = unname(ct$estimate), p = ct$p.value)
}

#' Every score against every clinical variable, rows matched by name. Holm and BH are over
#' all tests.
#'
#' (matrix n x m, data.frame) -> data.frame
clinical_associations <- function(scores, clinical) {
    ids <- intersect(rownames(scores), rownames(clinical))
    grid <- expand.grid(
        variable = names(clinical), score = colnames(scores), stringsAsFactors = FALSE
    )
    out <- map(seq_len(nrow(grid)), \(i) {
        cbind(grid[i, ], association_test(scores[ids, grid$score[i]], clinical[ids, grid$variable[i]]))
    }) |> list_rbind()
    # multiplicity adjustment over all tests
    out$p_holm <- p.adjust(out$p, "holm")
    out$p_bh <- p.adjust(out$p, "BH")
    out[order(out$p), ]
}

# ---- saved results ------------------------------------------------------------

#' Write dir/name.csv and return the path.
#'
#' (data.frame, string, string) -> string
write_result <- function(x, name, dir) {
    dir_create(dir)
    path <- as.character(path(dir, glue("{name}.csv")))
    write.csv(x, path, row.names = FALSE)
    path
}

#' Write the list as JSON and return the path.
#'
#' (list, string) -> string
write_summary <- function(x, path) {
    dir_create(path_dir(path))
    write_json(x, path, auto_unbox = TRUE, pretty = TRUE, digits = 6, na = "null")
    path
}

# ---- combining ----------------------------------------------------------------

#' Scores side by side, NA where a patient is absent.
#'
#' (list of matrices, character) -> matrix
combine_scores <- function(mats, patients) {
    cols <- map(names(mats), \(nm) {
        m <- mats[[nm]]
        out <- matrix(NA_real_, length(patients), ncol(m), dimnames = list(patients, NULL))
        out[rownames(m), ] <- m
        colnames(out) <- as.character(glue("{nm}_f{seq_len(ncol(m))}"))
        out
    })
    reduce(cols, cbind)
}
