# Helpers for the real-data fit and checks (notebooks 03 and 04). One thing per function.

# ---- scores and loadings ------------------------------------------------------

# (step, draws) -> matrix n x k; posterior mean scores, rows named by patient
score_matrix <- function(step, d) {
    m <- apply(d@f, c(1, 2), mean)
    rownames(m) <- rownames(step@y)
    m
}

# (draws, int) -> matrix n x k; probability that each patient is in the top `top` on each factor
top_probability <- function(d, top = 10L) {
    k <- dim(d@f)[2]
    out <- vapply(seq_len(k), function(j) {
        rowMeans(apply(d@f[, j, ], 2, function(x) rank(-x) <= top))
    }, numeric(dim(d@f)[1]))
    matrix(out, nrow = dim(d@f)[1])
}

# (step, draws, int) -> data.frame; one row per patient and factor
scores_table <- function(step, d, top = 10L) {
    n <- dim(d@f)[1]
    k <- dim(d@f)[2]
    p_top <- top_probability(d, top)
    do.call(rbind, lapply(seq_len(k), function(j) {
        a <- d@f[, j, ]
        data.frame(
            patient = rownames(step@y), factor = j, mean = rowMeans(a),
            sd = apply(a, 1, stats::sd), q05 = apply(a, 1, stats::quantile, 0.05),
            q95 = apply(a, 1, stats::quantile, 0.95), p_top = p_top[, j]
        )
    }))
}

# (step, draws) -> data.frame; posterior mean and 90% interval of each loading
loadings_table <- function(step, d) {
    p <- dim(d@lambda)[1]
    k <- dim(d@lambda)[2]
    do.call(rbind, lapply(seq_len(k), function(j) {
        a <- d@lambda[, j, ]
        data.frame(
            marker = step@markers, factor = j, mean = rowMeans(a),
            q05 = apply(a, 1, stats::quantile, 0.05),
            q95 = apply(a, 1, stats::quantile, 0.95),
            scaled = d@s * rowMeans(a)
        )
    }))
}

# (step, draws, int) -> matrix n x p; posterior mean of the standardized residual (patient x marker)
residual_matrix <- function(step, d, n_use = 500L) {
    idx <- unique(round(seq(1, dim(d@theta)[3], length.out = n_use)))
    acc <- Reduce(`+`, lapply(idx, function(t) {
        th <- matrix(d@theta[, , t], nrow = dim(d@theta)[1])
        scaled_residual(step, th, d@s)
    })) / length(idx)
    dimnames(acc) <- list(rownames(step@y), step@markers)
    acc
}

# (draws) -> number; smallest bulk ESS over the loadings after alignment
ess_lambda <- function(d) {
    flat <- t(matrix(d@lambda, prod(dim(d@lambda)[1:2]), dim(d@lambda)[3]))
    min(apply(flat, 2, function(v) suppressWarnings(posterior::ess_bulk(v))))
}

# ---- stability of refits ------------------------------------------------------

# (matrix n x k, matrix n x k2) -> list(index, sign); alt column and sign matching each ref column
match_factors <- function(ref, alt) {
    cc <- stats::cor(ref, alt)
    index <- integer(ncol(ref))
    for (j in seq_len(ncol(ref))) {
        score <- abs(cc[j, ])
        score[index[seq_len(j - 1)]] <- -1
        index[j] <- which.max(score)
    }
    list(index = index, sign = sign(cc[cbind(seq_len(ncol(ref)), index)]))
}

# (numeric, numeric, int) -> int; size of the overlap of the two top sets
top_overlap <- function(a, b, top = 10L) {
    top <- min(top, length(a))
    length(intersect(order(-a)[seq_len(top)], order(-b)[seq_len(top)]))
}

# (matrix, matrix, number, int, int) -> data.frame
# Spearman correlation and top-set overlap of each reference factor with its best match in
# `alt`, on the patients both fits share. Stable: rho >= min_rho and overlap >= min_overlap.
stability_table <- function(ref, alt, min_rho = 0.9, min_overlap = 7L, top = 10L) {
    common <- intersect(rownames(ref), rownames(alt))
    r <- ref[common, , drop = FALSE]
    a <- alt[common, , drop = FALSE]
    mt <- match_factors(r, a)
    rows <- lapply(seq_len(ncol(r)), function(j) {
        b <- mt$sign[j] * a[, mt$index[j]]
        rho <- stats::cor(r[, j], b, method = "spearman")
        ov <- top_overlap(r[, j], b, top)
        data.frame(
            factor = j, matched = mt$index[j], rho = rho, overlap = ov, n = length(common),
            stable = rho >= min_rho && ov >= min_overlap
        )
    })
    do.call(rbind, rows)
}

# ---- model variants -----------------------------------------------------------

# (step, int) -> step; same data, k factors
step_with_factors <- function(step, k) {
    pr <- step@prior
    pr$k <- as.integer(k)
    step(step@y, step@x, step@form, step@markers, step@d_lab, pr)
}

# (step, number) -> step; activation with the prior sd of log d set to `sd` (near zero fixes d)
step_with_fixed_d <- function(step, sd = 1e-3) {
    pr <- step@prior
    pr$theta_sd[, 1] <- sd
    step(step@y, step@x, step@form, step@markers, step@d_lab, pr)
}

# (step, character) -> step; the patients named in `ids` removed
drop_patients <- function(step, ids) {
    keep <- which(!rownames(step@y) %in% ids)
    x <- if (is.null(step@x)) NULL else step@x[keep, , drop = FALSE]
    step(step@y[keep, , drop = FALSE], x, step@form, step@markers, step@d_lab, step@prior)
}

# (data.frame, numeric) -> list of steps; the same three steps with no Winsorizing at all
unclipped_steps <- function(df, d_lab) {
    mk <- master_markers(df)
    g <- function(kind) marker_matrix(df, kind, mk)
    log_p <- log(g("plasma"))
    log_l <- log(g("lumen"))
    ok <- stats::complete.cases(g("NO"), g("DT"))
    sd <- level_contrast(log(g("NO")[ok, ]), log(g("DT")[ok, ]))
    list(
        activation = step(log_l, log_p, "activation", mk, unname(d_lab)),
        level = build_level(sd$S, log_l[ok, ]),
        response = build_response(sd$delta)
    )
}

# (list, list, string, character, int) -> list of steps; the steps a named variant refits
variant_steps <- function(steps, raw, variant, drop_ids = c("#0002", "#0095"), k = 3L) {
    switch(variant,
        factors3 = lapply(steps, step_with_factors, k = k),
        drop_extremes = lapply(steps, drop_patients, ids = drop_ids),
        unclipped = raw,
        fixed_d = list(activation = step_with_fixed_d(steps$activation)),
        stop("unknown variant: ", variant, call. = FALSE)
    )
}

# (list of steps, int, int, int) -> list of draws, same names
fit_steps <- function(steps, iter = 50000L, burn = 5000L, seed = 1L) {
    lapply(steps, fit_step, iter = iter, burn = burn, seed = seed)
}

# ---- posterior predictive checks ----------------------------------------------

# (matrix) -> numeric; moment skewness of each column
column_skewness <- function(x) {
    apply(x, 2, function(v) mean((v - mean(v))^3) / stats::sd(v)^3 * (1 - 1 / length(v))^1.5)
}

# (matrix, matrix) -> named numeric; the check statistics of plan section 5 for NO and DT
arm_stats <- function(no, dt) {
    delta <- dt - no
    cn <- stats::cor(no)
    pc1 <- stats::prcomp(no, scale. = TRUE)$x[, 1]^2
    c(
        cor_arms = stats::median(diag(stats::cor(no, dt))),
        frac_up = mean(delta > 0),
        markers_up = mean(colMeans(delta) > 0),
        skew_no = stats::median(abs(column_skewness(no))),
        skew_delta = stats::median(abs(column_skewness(delta))),
        cor_within_no = mean(abs(cn[upper.tri(cn)])),
        max_z_no = max(abs(scale(no))),
        max_z_delta = max(abs(scale(delta))),
        pc1_top_share = max(pc1) / sum(pc1)
    )
}

# (step, draws, step, draws, int, int or NULL) -> matrix n_rep x stats
# Replicated experiments: S from the level fit given observed lumen, Delta from the response fit.
ppc_replicates <- function(level_step, level_d, response_step, response_d, n_rep = 500L,
                           seed = NULL) {
    if (!is.null(seed)) set.seed(seed)
    il <- sample.int(dim(level_d@lambda)[3], n_rep, replace = TRUE)
    ir <- sample.int(dim(response_d@lambda)[3], n_rep, replace = TRUE)
    t(vapply(seq_len(n_rep), function(r) {
        s <- simulate_from_draws(level_step, level_d, il[r], new_f = TRUE)@y
        dl <- simulate_from_draws(response_step, response_d, ir[r], new_f = TRUE)@y
        arms <- recover_arms(s, dl)
        arm_stats(arms$no, arms$dt)
    }, numeric(9)))
}

# (named numeric, matrix reps x stats) -> data.frame; observed value, replicate summary, p-value
# Two-sided posterior predictive p-value with a +1 correction.
ppc_summary <- function(observed, replicates) {
    stat <- names(observed)
    rows <- lapply(stat, function(s) {
        r <- replicates[, s]
        o <- observed[[s]]
        p <- 2 * min(sum(r >= o) + 1, sum(r <= o) + 1) / (length(r) + 1)
        data.frame(
            stat = s, observed = o, rep_mean = mean(r), rep_q05 = stats::quantile(r, 0.05),
            rep_q95 = stats::quantile(r, 0.95), p = min(1, p), row.names = NULL
        )
    })
    do.call(rbind, rows)
}

# ---- comparison with simple averages ------------------------------------------

# (numeric) -> numeric; robust z-score (median, MAD) limited to +-3
robust_z_capped <- function(x) {
    pmin(pmax((x - stats::median(x, na.rm = TRUE)) / stats::mad(x, na.rm = TRUE), -3), 3)
}

# (data.frame, character, character) -> matrix n x 2
# Simple activation averages: asinh of `_secreted` scaled by its median, robust z capped at 3,
# averaged within the cytokine and the endothelial markers (as in docs/checks/c11.R).
secreted_averages <- function(df, cytokines, endothelial) {
    sec <- marker_matrix(df, "secreted", master_markers(df))
    q <- apply(asinh(sweep(sec, 2, apply(abs(sec), 2, stats::median), "/")), 2, robust_z_capped)
    out <- cbind(cytokine = rowMeans(q[, cytokines]), endothelial = rowMeans(q[, endothelial]))
    rownames(out) <- rownames(sec)
    out
}

# (named numeric, named numeric, int, int) -> data.frame
# Rank 1 is the highest value. A patient changes when the rank moves by `min_shift` or more,
# or when membership of the top `top` differs.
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

# (data.frame, character) -> data.frame; numeric clinical columns, rows named by patient
clinical_table <- function(df, vars) {
    out <- as.data.frame(lapply(df[, vars, drop = FALSE], as.numeric))
    rownames(out) <- df$Patient_ID
    out
}

# (numeric, numeric) -> data.frame(type, n, effect, p)
# Two-level outcome: Wilcoxon p and AUC (probability that the higher level has the higher
# score). Otherwise Spearman rho. p is NA when a group has fewer than 3 patients.
association_test <- function(score, outcome) {
    ok <- is.finite(score) & is.finite(outcome)
    s <- score[ok]
    y <- outcome[ok]
    n <- length(y)
    if (length(unique(y)) < 2) {
        return(data.frame(type = "constant", n = n, effect = NA_real_, p = NA_real_))
    }
    if (length(unique(y)) == 2) {
        g <- y == max(y)
        auc <- (sum(rank(s)[g]) - sum(g) * (sum(g) + 1) / 2) / (sum(g) * sum(!g))
        p <- if (min(sum(g), sum(!g)) < 3) {
            NA_real_
        } else {
            suppressWarnings(stats::wilcox.test(s[g], s[!g], exact = FALSE)$p.value)
        }
        return(data.frame(type = "binary", n = n, effect = auc, p = p))
    }
    ct <- suppressWarnings(stats::cor.test(s, y, method = "spearman", exact = FALSE))
    data.frame(type = "continuous", n = n, effect = unname(ct$estimate), p = ct$p.value)
}

# (matrix n x m, data.frame) -> data.frame
# Every score against every clinical variable, rows matched by name. Holm and BH are over all tests.
clinical_associations <- function(scores, clinical) {
    ids <- intersect(rownames(scores), rownames(clinical))
    grid <- expand.grid(
        variable = names(clinical), score = colnames(scores), stringsAsFactors = FALSE
    )
    rows <- lapply(seq_len(nrow(grid)), function(i) {
        cbind(grid[i, ], association_test(scores[ids, grid$score[i]], clinical[ids, grid$variable[i]]))
    })
    out <- do.call(rbind, rows)
    out$p_holm <- stats::p.adjust(out$p, "holm")
    out$p_bh <- stats::p.adjust(out$p, "BH")
    out[order(out$p), ]
}

# ---- saved results ------------------------------------------------------------

# (data.frame, string, string) -> string; writes dir/name.csv and returns the path
write_result <- function(x, name, dir) {
    dir.create(dir, showWarnings = FALSE, recursive = TRUE)
    path <- file.path(dir, paste0(name, ".csv"))
    utils::write.csv(x, path, row.names = FALSE)
    path
}

# (list, string) -> string; writes the list as JSON and returns the path
write_summary <- function(x, path) {
    dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
    jsonlite::write_json(x, path, auto_unbox = TRUE, pretty = TRUE, digits = 6, na = "null")
    path
}

# ---- combining ------------------------------------------------------------------

# (list of matrices, character) -> matrix; scores side by side, NA where a patient is absent
combine_scores <- function(mats, patients) {
    cols <- lapply(names(mats), function(nm) {
        m <- mats[[nm]]
        out <- matrix(NA_real_, length(patients), ncol(m), dimnames = list(patients, NULL))
        out[rownames(m), ] <- m
        colnames(out) <- paste0(nm, "_f", seq_len(ncol(m)))
        out
    })
    do.call(cbind, cols)
}
