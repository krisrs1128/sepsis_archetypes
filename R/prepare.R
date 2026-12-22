#' Excel master sheet -> the three `step` objects of plan section 1.
#'
#' Notation: P plasma, L lumen, S = (log NO + log DT) / 2, delta = log DT - log NO.

library(readxl)
library(ggplot2)
library(glue)
library(purrr)
library(stringr)
library(fs)

#' The master sheet in `dir`: the first .xlsx file, skipping "~" lock files.
#'
#' (character) -> character
master_path <- function(dir) {
    list.files(dir, pattern = "^[^~].*xlsx", full.names = TRUE)[1]
}

#' Patient rows of the master sheet; healthy controls are not fitted.
#'
#' (character) -> data.frame
read_master <- function(path) {
    raw <- read_excel(path, skip = 1, na = c("", "n/a"))
    as.data.frame(raw[str_starts(raw$Patient_ID, "#"), ])
}

#' The markers measured in plasma.
#'
#' (data.frame) -> character
master_markers <- function(df) {
    names(df) |>
        str_subset("_plasma$") |>
        str_remove("_plasma$")
}

#' Raw concentrations, patients x markers.
#'
#' (data.frame, character, character) -> matrix
marker_matrix <- function(df, kind, markers) {
    m <- as.matrix(df[, as.character(glue("{markers}_{kind}")), drop = FALSE])
    dimnames(m) <- list(df$Patient_ID, markers)
    m
}

#' Log shifted so each column minimum maps to log(1), the earlier approach.
#'
#' (matrix) -> matrix
shifted_log <- function(x) {
    log(sweep(x, 2, apply(x, 2, min, na.rm = TRUE)) + 1)
}

#' Level and change on the log scale.
#'
#' (matrix, matrix) -> list(S, delta)
level_contrast <- function(log_no, log_dt) {
    list(S = (log_no + log_dt) / 2, delta = log_dt - log_no)
}

#' Inverse of level_contrast on the log scale.
#'
#' (matrix, matrix) -> list(no, dt)
recover_arms <- function(S, delta) {
    list(no = S - delta / 2, dt = S + delta / 2)
}

#' Median +- k MAD, unchanged when MAD is 0.
#'
#' (numeric, numeric) -> numeric
winsorize_vector <- function(x, k = 3) {
    h <- k * mad(x, na.rm = TRUE)
    if (h == 0) {
        return(x)
    }
    m <- median(x, na.rm = TRUE)
    pmin(pmax(x, m - h), m + h)
}

#' Marker-by-marker MAD winsorizing.
#'
#' (matrix, numeric) -> matrix
winsorize_mad <- function(x, k = 3) {
    out <- apply(x, 2, winsorize_vector, k = k)
    dimnames(out) <- dimnames(x)
    out
}

#' Number of values that changed.
#'
#' (matrix, matrix) -> integer
count_clipped <- function(before, after) {
    sum(before != after, na.rm = TRUE)
}

#' The same residual must be clipped, so the fit is subtracted.
#'
#' (matrix, matrix, numeric) -> matrix
clip_residuals <- function(y, fit, k = 3) {
    fit + winsorize_mad(y - fit, k)
}

#' (L - secreted) / P, constant per marker when exact.
#'
#' (matrix, matrix, matrix) -> matrix
carryover_ratios <- function(plasma, lumen, secreted) {
    (lumen - secreted) / plasma
}

#' The lab's decay factor per marker; the median guards against rounding.
#'
#' (matrix) -> numeric
recover_d_lab <- function(ratios) {
    apply(ratios, 2, median, na.rm = TRUE)
}

#' Fitted log(d e^x + c) for one marker, c by least squares on the log scale.
#'
#' (numeric, numeric, numeric) -> numeric
fit_activation_marker <- function(y, x, d) {
    loss <- function(log_c) sum((y - log(d * exp(x) + exp(log_c)))^2)
    log_c <- optimize(loss, interval = c(-10, 15))$minimum
    log(d * exp(x) + exp(log_c))
}

#' log(d e^x + c) with c least squares on the log scale, per marker.
#'
#' (matrix, matrix, numeric) -> matrix
activation_curve <- function(y, x, d_lab) {
    fit <- y
    for (a in seq_len(ncol(y))) {
        fit[, a] <- fit_activation_marker(y[, a], x[, a], d_lab[[a]])
    }
    fit
}

#' Activation step: log L given log P.
#'
#' (matrix, matrix, numeric) -> step
build_activation <- function(log_p, log_l, d_lab) {
    fit <- activation_curve(log_l, log_p, d_lab)
    step(clip_residuals(log_l, fit), log_p, "activation", colnames(log_l), unname(d_lab))
}

#' Level step: S given log L.
#'
#' (matrix, matrix) -> step
build_level <- function(S, log_l) {
    step(S, log_l, "level", colnames(S))
}

#' Response step: delta.
#'
#' (matrix) -> step
build_response <- function(delta) {
    step(delta, NULL, "response", colnames(delta))
}

#' Section 1 quantities before any winsorizing: lab decay factors, log plasma and lumen
#' for every patient, and S, delta and lumen for the drug-treated patients (`drug`).
#'
#' (data.frame) -> list(markers, d_lab, log_p, log_l, drug, log_l_drug, S, delta)
master_quantities <- function(df) {
    mk <- master_markers(df)
    g <- function(kind) marker_matrix(df, kind, mk)
    log_l <- log(g("lumen"))
    drug <- complete.cases(g("NO"), g("DT"))
    sd <- level_contrast(log(g("NO")[drug, ]), log(g("DT")[drug, ]))
    list(
        markers = mk,
        d_lab = recover_d_lab(carryover_ratios(g("plasma"), g("lumen"), g("secreted"))),
        log_p = log(g("plasma")), log_l = log_l,
        drug = drug, log_l_drug = log_l[drug, ], S = sd$S, delta = sd$delta
    )
}

#' The whole section 1 pipeline.
#'
#' (data.frame) -> list(steps, d_lab, clipped, n)
prepare_steps <- function(df) {
    m <- master_quantities(df)
    act <- build_activation(m$log_p, m$log_l, m$d_lab)
    # drug-treated patients: level and change, winsorized
    S <- winsorize_mad(m$S)
    delta <- winsorize_mad(m$delta)
    level_x <- winsorize_mad(m$log_l_drug)
    # how many values each winsorizing changed
    clipped <- c(
        activation = count_clipped(m$log_l, act@y), S = count_clipped(m$S, S),
        delta = count_clipped(m$delta, delta), level_x = count_clipped(m$log_l_drug, level_x)
    )
    list(
        steps = list(
            activation = act, level = build_level(S, level_x),
            response = build_response(delta)
        ),
        d_lab = m$d_lab, clipped = clipped,
        n = c(patients = nrow(df), drug = sum(m$drug), markers = length(m$markers))
    )
}

#' One .rds per step.
#'
#' (list, character) -> NULL
save_steps <- function(steps, dir) {
    dir_create(dir)
    iwalk(steps, \(s, nm) saveRDS(s, path(dir, glue("{nm}.rds"))))
}

#' Long table of one quantity under the four views of the notebook.
#'
#' (matrix, matrix) -> data.frame
distribution_table <- function(raw, winsorized_log) {
    views <- list(
        "raw" = raw, "shifted log" = shifted_log(raw), "log" = log(raw),
        "winsorized log" = winsorized_log
    )
    views |>
        imap(\(m, v) data.frame(
            view = factor(v, names(views)), marker = rep(colnames(m), each = nrow(m)),
            value = as.vector(m)
        )) |>
        list_rbind()
}

#' Markers in columns, views in rows, free scales.
#'
#' (data.frame, numeric) -> ggplot
plot_distributions <- function(tab, bins = 12) {
    ggplot(tab, aes(value)) +
        geom_histogram(bins = bins, fill = "grey35", colour = "white", linewidth = 0.2) +
        facet_grid(view ~ marker, scales = "free", switch = "y") +
        labs(x = NULL, y = NULL) +
        theme_minimal(base_size = 7) +
        theme(
            panel.grid = element_blank(),
            axis.text.y = element_blank(),
            axis.text.x = element_text(size = 4),
            strip.text.y.left = element_text(angle = 0, hjust = 1, colour = "#C8442B"),
            strip.text.x = element_text(face = "bold")
        )
}
