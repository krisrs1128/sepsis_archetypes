# Model visualization: a theme and one function per figure, all returning a ggplot.
# Model access goes through mean_value, simulate_from_draws, draw_prior only.

ACCENT <- "#C8442B"
INK <- "black"
GREY <- "grey55"

# (int) -> theme; white ground, no gridlines, small text
theme_stepfactor <- function(base_size = 8) {
    ggplot2::theme_minimal(base_size = base_size) +
        ggplot2::theme(
            panel.grid = ggplot2::element_blank(),
            axis.line = ggplot2::element_line(colour = INK, linewidth = 0.25),
            axis.ticks = ggplot2::element_line(colour = INK, linewidth = 0.25),
            strip.text = ggplot2::element_text(hjust = 0, face = "bold"),
            plot.title = ggplot2::element_text(face = "bold", size = base_size + 2),
            plot.title.position = "plot",
            plot.background = ggplot2::element_rect(fill = "white", colour = NA),
            legend.position = "none"
        )
}

# (step) -> character n; patient labels, row names when present
patient_ids <- function(step) {
    ids <- rownames(step@y)
    if (is.null(ids)) as.character(seq_len(nrow(step@y))) else ids
}

# (matrix n x p, character p) -> data.frame long with columns row, marker, value
long_matrix <- function(m, markers) {
    data.frame(
        row = rep(seq_len(nrow(m)), ncol(m)),
        marker = factor(rep(markers, each = nrow(m)), levels = markers),
        value = as.vector(m)
    )
}

# (draws, int) -> numeric p; marginal sd of outcome around m: s * sqrt(sum lambda^2 + psi)
marginal_sd <- function(d, i) {
    d@s * sqrt(rowSums(matrix(d@lambda[, , i], nrow = dim(d@lambda)[1])^2) + d@psi[i, ])
}

# (draws, int, int or NULL) -> integer; draw indices to use
pick_draws <- function(d, n_draws, seed = NULL) {
    if (!is.null(seed)) set.seed(seed)
    nt <- dim(d@lambda)[3]
    sort(sample.int(nt, min(n_draws, nt)))
}

# Fig 1. (step, draws, int, int or NULL) -> ggplot
# Outcome against predictor per marker, fitted curve and 90% predictive band.
plot_curve <- function(step, d, n_draws = 300L, seed = NULL, n_grid = 60L) {
    if (step@form == "response") fail("plot_curve needs a predictor: activation or level")
    p <- ncol(step@y)
    idx <- pick_draws(d, n_draws, seed)
    rng <- apply(step@x, 2, range)
    grid <- sapply(seq_len(p), function(a) seq(rng[1, a], rng[2, a], length.out = n_grid))
    ys <- sapply(idx, function(i) {
        th <- matrix(d@theta[, , i], nrow = p)
        m <- mean_value(step@form, grid, th, step@prior$center, n_grid)
        m + sweep(matrix(stats::rnorm(n_grid * p), n_grid, p), 2, marginal_sd(d, i), "*")
    })
    ys <- array(ys, c(n_grid, p, length(idx)))
    band <- do.call(rbind, lapply(seq_len(p), function(a) {
        q <- apply(ys[, a, ], 1, stats::quantile, c(0.05, 0.5, 0.95))
        data.frame(
            marker = step@markers[a], x = grid[, a],
            lo = q[1, ], mid = q[2, ], hi = q[3, ]
        )
    }))
    band$marker <- factor(band$marker, levels = step@markers)
    pts <- data.frame(
        marker = factor(rep(step@markers, each = nrow(step@y)), levels = step@markers),
        x = as.vector(step@x), y = as.vector(step@y)
    )
    pts <- data.frame(
        marker = factor(rep(step@markers, each = nrow(step@y)), levels = step@markers),
        x = as.vector(step@x), y = as.vector(step@y)
    )
    # outside the band = unusual for that marker, the only accent
    lim <- split(band, band$marker)
    pts$out <- mapply(function(mk, x, y) {
        b <- lim[[as.character(mk)]]
        y < stats::approx(b$x, b$lo, x)$y || y > stats::approx(b$x, b$hi, x)$y
    }, pts$marker, pts$x, pts$y)
    ggplot2::ggplot() +
        ggplot2::geom_ribbon(
            data = band, ggplot2::aes(x, ymin = lo, ymax = hi),
            fill = "grey88"
        ) +
        ggplot2::geom_line(data = band, ggplot2::aes(x, mid), colour = INK, linewidth = 0.4) +
        ggplot2::geom_point(
            data = pts, ggplot2::aes(x, y, colour = out),
            size = 0.7, na.rm = TRUE
        ) +
        ggplot2::scale_colour_manual(values = c(`FALSE` = INK, `TRUE` = ACCENT)) +
        ggplot2::facet_wrap(~marker, scales = "free") +
        ggplot2::labs(
            title = "Points outside the grey band are unusual for their marker",
            subtitle = "Line: fitted curve. Band: 90% predictive interval.",
            x = if (step@form == "activation") "log plasma" else "log lumen",
            y = if (step@form == "activation") "log lumen" else "log (NO, DT) mean"
        ) +
        theme_stepfactor()
}

# (step, draws, int) -> data.frame; pooled simulated outcomes from posterior draws
pooled_sims <- function(step, d, idx) {
    sims <- lapply(idx, function(i) simulate_from_draws(step, d, i, new_f = TRUE)@y)
    do.call(rbind, sims)
}

# Fig 2. (step, draws, step, draws, int, int or NULL) -> ggplot
# NO against DT per marker, rebuilt from S (level step) and Delta (response step).
plot_no_dt <- function(level_step, level_draws, response_step, response_draws,
                       n_draws = 20L, seed = NULL) {
    if (level_step@form != "level" || response_step@form != "response") {
        fail("plot_no_dt needs a level step and a response step")
    }
    if (!identical(level_step@markers, response_step@markers)) {
        fail("level and response steps must share markers")
    }
    mk <- level_step@markers
    to_arms <- function(s, delta) list(no = s - delta / 2, dt = s + delta / 2)
    obs <- to_arms(level_step@y, response_step@y)
    il <- pick_draws(level_draws, n_draws, seed)
    ir <- pick_draws(response_draws, n_draws)
    n_use <- min(length(il), length(ir))
    sim <- to_arms(
        pooled_sims(level_step, level_draws, il[seq_len(n_use)]),
        pooled_sims(response_step, response_draws, ir[seq_len(n_use)])
    )
    pair <- function(a) {
        data.frame(
            no = long_matrix(a$no, mk)$value, dt = long_matrix(a$dt, mk)$value,
            marker = long_matrix(a$no, mk)$marker
        )
    }
    ggplot2::ggplot() +
        ggplot2::geom_abline(slope = 1, intercept = 0, colour = GREY, linewidth = 0.25) +
        ggplot2::geom_density_2d(
            data = pair(sim), ggplot2::aes(no, dt),
            colour = GREY, linewidth = 0.25, bins = 5
        ) +
        ggplot2::geom_point(data = pair(obs), ggplot2::aes(no, dt), size = 0.7, colour = ACCENT) +
        ggplot2::facet_wrap(~marker, scales = "free") +
        ggplot2::labs(
            title = "Predictive contours follow the observed NO and DT pairs",
            subtitle = "Dots: patients. Grey contours: model. Diagonal: no drug effect.",
            x = "log NO", y = "log DT"
        ) +
        theme_stepfactor()
}

# Fig 3. (step, draws, int, int or NULL) -> ggplot
# Data histogram with prior and posterior predictive densities on top.
plot_predictive <- function(step, d, n_draws = 20L, seed = NULL) {
    mk <- step@markers
    idx <- pick_draws(d, n_draws, seed)
    post <- long_matrix(pooled_sims(step, d, idx), mk)
    prior_d <- draw_prior(step, d@s, length(idx))
    prior_sims <- lapply(seq_along(idx), function(i) {
        simulate_from_draws(step, prior_d, i, new_f = TRUE)@y
    })
    prior <- long_matrix(do.call(rbind, prior_sims), mk)
    obs <- long_matrix(step@y, mk)
    # prior predictive can be far wider than the data; show the data range only
    rng <- range(obs$value)
    pad <- diff(rng) * 0.5
    lab <- data.frame(
        marker = factor(mk[1], levels = mk), x = rng[1] - pad, y = c(0.9, 0.8, 0.7),
        text = c("data", "posterior", "prior"), colour = c(GREY, INK, ACCENT)
    )
    ggplot2::ggplot() +
        ggplot2::geom_histogram(
            data = obs, ggplot2::aes(value, ggplot2::after_stat(density)),
            bins = 12, fill = "grey85", colour = "white", linewidth = 0.2
        ) +
        ggplot2::geom_density(
            data = post, ggplot2::aes(value), colour = INK, linewidth = 0.4
        ) +
        ggplot2::geom_density(
            data = prior, ggplot2::aes(value), colour = ACCENT, linewidth = 0.4
        ) +
        ggplot2::geom_text(
            data = lab, ggplot2::aes(x, y, label = text, colour = I(colour)),
            hjust = 0, size = 2.3
        ) +
        ggplot2::coord_cartesian(xlim = c(rng[1] - pad, rng[2] + pad)) +
        ggplot2::facet_wrap(~marker, scales = "free") +
        ggplot2::labs(
            title = "The posterior predictive matches the data; the prior is wider",
            x = "outcome", y = NULL
        ) +
        theme_stepfactor() +
        ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank())
}

# Fig 4. (step, draws, string, character 2 or NULL, int, int or NULL) -> ggplot
# Nullabor-style lineup: the real data sit at a random panel among simulated ones.
# The true position is in attr(plot, "position"); do not print it before viewers guess.
plot_lineup <- function(step, d, source = c("posterior", "prior"), markers = NULL,
                        n_panels = 20L, seed = NULL) {
    source <- match.arg(source)
    if (!is.null(seed)) set.seed(seed)
    markers <- if (is.null(markers)) step@markers[1:2] else markers
    if (length(markers) != 2 || !all(markers %in% step@markers)) {
        fail("markers must be two names from the step")
    }
    cols <- match(markers, step@markers)
    nt <- dim(d@lambda)[3]
    pos <- sample.int(n_panels, 1)
    one <- function(k) {
        y <- if (k == pos) {
            step@y
        } else if (source == "posterior") {
            simulate_from_draws(step, d, sample.int(nt, 1), new_f = TRUE)@y
        } else {
            simulate_from_prior(step, d@s)@y
        }
        data.frame(panel = k, a = y[, cols[1]], b = y[, cols[2]])
    }
    dat <- do.call(rbind, lapply(seq_len(n_panels), one))
    dat$panel <- factor(dat$panel, levels = seq_len(n_panels))
    p <- ggplot2::ggplot(dat, ggplot2::aes(a, b)) +
        ggplot2::geom_point(size = 0.6, colour = INK) +
        ggplot2::facet_wrap(~panel, ncol = 5) +
        ggplot2::labs(
            title = "One panel is the real data",
            subtitle = paste("The others come from the", source, "predictive."),
            x = markers[1], y = markers[2]
        ) +
        theme_stepfactor() +
        ggplot2::theme(axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank())
    attr(p, "position") <- pos
    p
}

# Fig 5. (step, draws, int vector, numeric 2, int) -> ggplot
# Change in concentration along each factor, at posterior mean loadings.
plot_sweep <- function(step, d, factors = 1:2, range = c(-2, 2), top = 3L) {
    k <- dim(d@lambda)[2]
    if (!all(factors %in% seq_len(k))) fail("factors must be among 1..", k)
    lam <- apply(d@lambda, c(1, 2), mean)
    f <- seq(range[1], range[2], length.out = 21)
    dat <- do.call(rbind, lapply(factors, function(j) {
        data.frame(
            factor = paste("Factor", j), marker = rep(step@markers, each = length(f)),
            f = f, change = 100 * (exp(rep(d@s * lam[, j], each = length(f)) * f) - 1),
            size = rep(abs(d@s * lam[, j]), each = length(f))
        )
    }))
    # only the strongest markers per factor get the accent and a label
    dat$strong <- ave(dat$size, dat$factor, dat$marker, FUN = max) >= ave(
        dat$size, dat$factor,
        FUN = function(v) sort(unique(v), decreasing = TRUE)[min(top, length(unique(v)))]
    )
    ends <- dat[dat$f == range[2], ]
    ggplot2::ggplot(dat, ggplot2::aes(f, change, group = marker)) +
        ggplot2::geom_hline(yintercept = 0, colour = GREY, linewidth = 0.25) +
        ggplot2::geom_line(ggplot2::aes(colour = strong, linewidth = strong)) +
        ggplot2::geom_text(
            data = ends, ggplot2::aes(label = marker, colour = strong),
            hjust = 0, nudge_x = 0.06, size = 2.2
        ) +
        ggplot2::scale_colour_manual(values = c(`FALSE` = GREY, `TRUE` = ACCENT)) +
        ggplot2::scale_linewidth_manual(values = c(`FALSE` = 0.25, `TRUE` = 0.5)) +
        ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.02, 0.2))) +
        ggplot2::facet_wrap(~factor) +
        ggplot2::labs(
            title = "Moving a factor by two units changes a few markers most",
            x = "factor score", y = "change in concentration (%)"
        ) +
        theme_stepfactor()
}

# (numeric 2, matrix 2 x 2, numeric) -> data.frame; points of a normal ellipse
ellipse_path <- function(mu, sigma, level = 0.9, n = 60L) {
    e <- eigen(sigma, symmetric = TRUE)
    th <- seq(0, 2 * pi, length.out = n)
    circle <- rbind(cos(th), sin(th)) * sqrt(stats::qchisq(level, 2))
    xy <- t(mu + e$vectors %*% (sqrt(pmax(e$values, 0)) * circle))
    data.frame(x = xy[, 1], y = xy[, 2])
}

# Fig 6. (step, draws, int 2, int) -> ggplot
# Posterior mean scores with 90% ellipses; accent = ellipse excludes the origin.
plot_patients <- function(step, d, factors = c(1L, 2L), n_label = 5L) {
    k <- dim(d@f)[2]
    if (length(factors) != 2 || !all(factors %in% seq_len(k))) {
        fail("factors must be two indices among 1..", k)
    }
    n <- dim(d@f)[1]
    ids <- patient_ids(step)
    per <- lapply(seq_len(n), function(i) {
        draws_i <- t(d@f[i, factors, ])
        mu <- colMeans(draws_i)
        sg <- stats::cov(draws_i)
        list(mu = mu, sg = sg, far = drop(t(mu) %*% solve(sg) %*% mu) > stats::qchisq(0.9, 2))
    })
    ell <- do.call(rbind, lapply(seq_len(n), function(i) {
        cbind(ellipse_path(per[[i]]$mu, per[[i]]$sg), id = ids[i], far = per[[i]]$far)
    }))
    ell$far <- as.logical(ell$far)
    pts <- data.frame(
        id = ids, x = sapply(per, function(q) q$mu[1]), y = sapply(per, function(q) q$mu[2]),
        far = sapply(per, function(q) q$far)
    )
    top <- pts[order(-(pts$x^2 + pts$y^2))[seq_len(min(n_label, n))], ]
    ggplot2::ggplot() +
        ggplot2::geom_hline(yintercept = 0, colour = GREY, linewidth = 0.25) +
        ggplot2::geom_vline(xintercept = 0, colour = GREY, linewidth = 0.25) +
        ggplot2::geom_path(
            data = ell, ggplot2::aes(x, y, group = id, colour = far), linewidth = 0.2
        ) +
        ggplot2::geom_point(data = pts, ggplot2::aes(x, y, colour = far), size = 0.8) +
        ggplot2::geom_text(
            data = top, ggplot2::aes(x, y, label = id), size = 2.2,
            vjust = -0.8, colour = INK
        ) +
        ggplot2::scale_colour_manual(values = c(`FALSE` = GREY, `TRUE` = ACCENT)) +
        ggplot2::labs(
            title = "Few patients lie clearly away from zero on the two factors",
            subtitle = "Red: the 90% ellipse excludes the average patient.",
            x = paste("Factor", factors[1]), y = paste("Factor", factors[2])
        ) +
        theme_stepfactor()
}
