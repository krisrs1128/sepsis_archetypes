# Excel master sheet -> the three `step` objects of plan section 1.
# Notation: P plasma, L lumen, S = (log NO + log DT) / 2, delta = log DT - log NO.

# (character) -> data.frame; patient rows only (healthy controls are not fitted)
read_master <- function(path) {
    raw <- readxl::read_excel(path, skip = 1, na = c("", "n/a"))
    as.data.frame(raw[startsWith(raw$Patient_ID, "#"), ])
}

# (data.frame) -> character; the markers measured in plasma
master_markers <- function(df) {
    sub("_plasma$", "", grep("_plasma$", names(df), value = TRUE))
}

# (data.frame, character, character) -> matrix; raw concentrations, patients x markers
marker_matrix <- function(df, kind, markers) {
    m <- as.matrix(df[, paste0(markers, "_", kind), drop = FALSE])
    dimnames(m) <- list(df$Patient_ID, markers)
    m
}

# (matrix) -> matrix; log shifted so each column minimum maps to log(1), the earlier approach
shifted_log <- function(x) {
    log(sweep(x, 2, apply(x, 2, min, na.rm = TRUE)) + 1)
}

# (matrix, matrix) -> list(S, delta); level and change on the log scale
level_contrast <- function(log_no, log_dt) {
    list(S = (log_no + log_dt) / 2, delta = log_dt - log_no)
}

# (matrix, matrix) -> list(no, dt); inverse of level_contrast on the log scale
recover_arms <- function(S, delta) {
    list(no = S - delta / 2, dt = S + delta / 2)
}

# (numeric, numeric) -> numeric; median +- k MAD, unchanged when MAD is 0
winsorize_vector <- function(x, k = 3) {
    h <- k * stats::mad(x, na.rm = TRUE)
    if (h == 0) {
        return(x)
    }
    m <- stats::median(x, na.rm = TRUE)
    pmin(pmax(x, m - h), m + h)
}

# (matrix, numeric) -> matrix; marker-by-marker MAD winsorizing
winsorize_mad <- function(x, k = 3) {
    out <- apply(x, 2, winsorize_vector, k = k)
    dimnames(out) <- dimnames(x)
    out
}

# (matrix, matrix) -> integer; number of values that changed
count_clipped <- function(before, after) {
    sum(before != after, na.rm = TRUE)
}

# (matrix, matrix) -> matrix; the same residual must be clipped, so the fit is subtracted
clip_residuals <- function(y, fit, k = 3) {
    fit + winsorize_mad(y - fit, k)
}

# (matrix, matrix, matrix) -> matrix; (L - secreted) / P, constant per marker when exact
carryover_ratios <- function(plasma, lumen, secreted) {
    (lumen - secreted) / plasma
}

# (matrix) -> numeric; the lab's decay factor per marker (median guards against rounding)
recover_d_lab <- function(ratios) {
    apply(ratios, 2, stats::median, na.rm = TRUE)
}

# (matrix, matrix, numeric) -> matrix; log(d e^x + c) with c least squares on the log scale
activation_curve <- function(y, x, d_lab) {
    fit <- y
    for (a in seq_len(ncol(y))) {
        loss <- function(log_c) sum((y[, a] - log(d_lab[[a]] * exp(x[, a]) + exp(log_c)))^2)
        log_c <- stats::optimize(loss, interval = c(-10, 15))$minimum
        fit[, a] <- log(d_lab[[a]] * exp(x[, a]) + exp(log_c))
    }
    fit
}

# (matrix, matrix, numeric, character) -> step; activation: log L given log P
build_activation <- function(log_p, log_l, d_lab) {
    fit <- activation_curve(log_l, log_p, d_lab)
    step(clip_residuals(log_l, fit), log_p, "activation", colnames(log_l), unname(d_lab))
}

# (matrix, matrix) -> step; level: S given log L
build_level <- function(S, log_l) {
    step(S, log_l, "level", colnames(S))
}

# (matrix) -> step; response: delta
build_response <- function(delta) {
    step(delta, NULL, "response", colnames(delta))
}

# (data.frame) -> list(steps, d_lab, clipped, n); the whole section 1 pipeline
prepare_steps <- function(df) {
    mk <- master_markers(df)
    g <- function(kind) marker_matrix(df, kind, mk)
    d_lab <- recover_d_lab(carryover_ratios(g("plasma"), g("lumen"), g("secreted")))
    log_p <- log(g("plasma"))
    log_l <- log(g("lumen"))
    act <- build_activation(log_p, log_l, d_lab)
    ok <- stats::complete.cases(g("NO"), g("DT"))
    sd <- level_contrast(log(g("NO")[ok, ]), log(g("DT")[ok, ]))
    S <- winsorize_mad(sd$S)
    delta <- winsorize_mad(sd$delta)
    log_l_ok <- log_l[ok, ]
    log_l_w <- winsorize_mad(log_l_ok)
    clipped <- c(
        activation = count_clipped(log_l, act@y), S = count_clipped(sd$S, S),
        delta = count_clipped(sd$delta, delta), level_x = count_clipped(log_l_ok, log_l_w)
    )
    list(
        steps = list(
            activation = act, level = build_level(S, log_l_w),
            response = build_response(delta)
        ),
        d_lab = d_lab, clipped = clipped,
        n = c(patients = nrow(df), drug = sum(ok), markers = length(mk))
    )
}

# (list, character) -> NULL; one .rds per step
save_steps <- function(steps, dir) {
    dir.create(dir, showWarnings = FALSE, recursive = TRUE)
    for (nm in names(steps)) saveRDS(steps[[nm]], file.path(dir, paste0(nm, ".rds")))
}

# (list) -> data.frame; long table of one quantity under the four views of the notebook
distribution_table <- function(raw, winsorized_log) {
    views <- list(
        "raw" = raw, "shifted log" = shifted_log(raw), "log" = log(raw),
        "winsorized log" = winsorized_log
    )
    do.call(rbind, lapply(names(views), function(v) {
        m <- views[[v]]
        data.frame(
            view = factor(v, names(views)), marker = rep(colnames(m), each = nrow(m)),
            value = as.vector(m)
        )
    }))
}

# (data.frame, numeric) -> ggplot; markers in columns, views in rows, free scales
plot_distributions <- function(tab, bins = 12) {
    ggplot2::ggplot(tab, ggplot2::aes(value)) +
        ggplot2::geom_histogram(bins = bins, fill = "grey35", colour = "white", linewidth = 0.2) +
        ggplot2::facet_grid(view ~ marker, scales = "free", switch = "y") +
        ggplot2::labs(x = NULL, y = NULL) +
        ggplot2::theme_minimal(base_size = 7) +
        ggplot2::theme(
            panel.grid = ggplot2::element_blank(),
            axis.text.y = ggplot2::element_blank(),
            axis.text.x = ggplot2::element_text(size = 4),
            strip.text.y.left = ggplot2::element_text(angle = 0, hjust = 1, colour = "#C8442B"),
            strip.text.x = ggplot2::element_text(face = "bold")
        )
}
