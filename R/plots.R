# Model visualization: a theme and one function per figure, all returning a ggplot.
# Model access goes through mean_value, simulate_from_draws, draw_prior only.

library(ggplot2)
library(purrr)
library(glue)

ACCENT <- "#C8442B"
INK <- "black"
GREY <- "grey55"

#' White ground, no gridlines, small text.
#'
#' (int) -> theme
theme_stepfactor <- function(base_size = 8) {
    # minimal base, then strip gridlines and keep thin black axes
    theme_minimal(base_size = base_size) +
        theme(
            panel.grid = element_blank(),
            axis.line = element_line(colour = INK, linewidth = 0.25),
            axis.ticks = element_line(colour = INK, linewidth = 0.25),
            strip.text = element_text(hjust = 0, face = "bold"),
            plot.title = element_text(face = "bold", size = base_size + 2),
            plot.title.position = "plot",
            plot.background = element_rect(fill = "white", colour = NA),
            legend.position = "none"
        )
}

#' Patient labels, row names when present.
#'
#' (step) -> character n
patient_ids <- function(step) {
    ids <- rownames(step@y)
    if (is.null(ids)) as.character(seq_len(nrow(step@y))) else ids
}

#' Long format of a score matrix, one row per cell.
#'
#' (matrix n x p, character p) -> data.frame long with columns row, marker, value
long_matrix <- function(m, markers) {
    data.frame(
        row = rep(seq_len(nrow(m)), ncol(m)),
        marker = factor(rep(markers, each = nrow(m)), levels = markers),
        value = as.vector(m)
    )
}

#' Marginal sd of outcome around m: s * sqrt(sum lambda^2 + psi).
#'
#' (draws, int) -> numeric p
marginal_sd <- function(d, i) {
    d@s * sqrt(rowSums(matrix(d@lambda[, , i], nrow = dim(d@lambda)[1])^2) + d@psi[i, ])
}

#' Draw indices to use, sorted; the seed is applied when given.
#'
#' (draws, int, int or NULL) -> integer
pick_draws <- function(d, n_draws, seed = NULL) {
    if (!is.null(seed)) set.seed(seed)
    nt <- dim(d@lambda)[3]
    sort(sample.int(nt, min(n_draws, nt)))
}

#' Predictive band (5%, 50%, 95%) per marker over a grid of predictor values.
#'
#' (step, draws, matrix n_grid x p, int vector, int) -> data.frame with columns marker, x, lo, mid, hi
curve_band <- function(step, d, grid, idx, n_grid) {
    p <- ncol(step@y)
    # one predictive sample of the curve per draw, flattened to a column
    ys <- map(idx, \(i) {
        th <- matrix(d@theta[, , i], nrow = p)
        m <- mean_value(step@form, grid, th, step@prior$center, n_grid)
        as.vector(m + sweep(matrix(rnorm(n_grid * p), n_grid, p), 2, marginal_sd(d, i), "*"))
    })
    ys <- array(do.call(cbind, ys), c(n_grid, p, length(idx)))
    # quantiles over draws, one block per marker
    band <- map(seq_len(p), \(a) {
        q <- apply(ys[, a, ], 1, quantile, c(0.05, 0.5, 0.95))
        data.frame(
            marker = step@markers[a], x = grid[, a],
            lo = q[1, ], mid = q[2, ], hi = q[3, ]
        )
    }) |> list_rbind()
    band$marker <- factor(band$marker, levels = step@markers)
    band
}

#' Flags observed points that fall outside the predictive band at their x.
#'
#' (data.frame, data.frame) -> logical per row of pts
outside_band <- function(pts, band) {
    lim <- split(band, band$marker)
    pmap_lgl(list(as.character(pts$marker), pts$x, pts$y), \(mk, x, y) {
        b <- lim[[mk]]
        y < approx(b$x, b$lo, x)$y || y > approx(b$x, b$hi, x)$y
    })
}

#' Fig 1. Outcome against predictor per marker, fitted curve and 90% predictive band.
#'
#' (step, draws, int, int or NULL, int) -> ggplot
plot_curve <- function(step, d, n_draws = 300L, seed = NULL, n_grid = 60L) {
    if (step@form == "response") fail("plot_curve needs a predictor: activation or level")
    p <- ncol(step@y)
    idx <- pick_draws(d, n_draws, seed)
    # evenly spaced predictor grid over each marker's observed range
    rng <- apply(step@x, 2, range)
    grid <- do.call(cbind, map(seq_len(p), \(a) seq(rng[1, a], rng[2, a], length.out = n_grid)))
    band <- curve_band(step, d, grid, idx, n_grid)
    pts <- data.frame(
        marker = factor(rep(step@markers, each = nrow(step@y)), levels = step@markers),
        x = as.vector(step@x), y = as.vector(step@y)
    )
    # outside the band = unusual for that marker, the only accent
    pts$out <- outside_band(pts, band)
    ggplot() +
        # band and fitted curve
        geom_ribbon(data = band, aes(x, ymin = lo, ymax = hi), fill = "grey88") +
        geom_line(data = band, aes(x, mid), colour = INK, linewidth = 0.4) +
        # observed points, accented when outside the band
        geom_point(data = pts, aes(x, y, colour = out), size = 0.7, na.rm = TRUE) +
        scale_colour_manual(values = c(`FALSE` = INK, `TRUE` = ACCENT)) +
        facet_wrap(~marker, scales = "free") +
        labs(
            title = "Points outside the grey band are unusual for their marker",
            subtitle = "Line: fitted curve. Band: 90% predictive interval.",
            x = if (step@form == "activation") "log plasma" else "log lumen",
            y = if (step@form == "activation") "log lumen" else "log (NO, DT) mean"
        ) +
        theme_stepfactor()
}

#' Pooled simulated outcomes from posterior draws.
#'
#' (step, draws, int) -> matrix
pooled_sims <- function(step, d, idx) {
    map(idx, \(i) simulate_from_draws(step, d, i, new_f = TRUE)@y) |> reduce(rbind)
}

#' NO and DT arms rebuilt from S (level) and Delta (response).
#'
#' (matrix, matrix) -> list with matrices no and dt
to_arms <- function(s, delta) list(no = s - delta / 2, dt = s + delta / 2)

#' Paired NO and DT values in long format.
#'
#' (list with matrices no and dt, character p) -> data.frame with columns no, dt, marker
arm_pairs <- function(a, mk) {
    data.frame(
        no = long_matrix(a$no, mk)$value, dt = long_matrix(a$dt, mk)$value,
        marker = long_matrix(a$no, mk)$marker
    )
}

#' Fig 2. NO against DT per marker, rebuilt from S (level step) and Delta (response step).
#'
#' (step, draws, step, draws, int, int or NULL) -> ggplot
plot_no_dt <- function(level_step, level_draws, response_step, response_draws,
                       n_draws = 20L, seed = NULL) {
    if (level_step@form != "level" || response_step@form != "response") {
        fail("plot_no_dt needs a level step and a response step")
    }
    if (!identical(level_step@markers, response_step@markers)) {
        fail("level and response steps must share markers")
    }
    mk <- level_step@markers
    obs <- to_arms(level_step@y, response_step@y)
    # simulate the same number of draws from each fit
    il <- pick_draws(level_draws, n_draws, seed)
    ir <- pick_draws(response_draws, n_draws)
    n_use <- min(length(il), length(ir))
    sim <- to_arms(
        pooled_sims(level_step, level_draws, il[seq_len(n_use)]),
        pooled_sims(response_step, response_draws, ir[seq_len(n_use)])
    )
    ggplot() +
        # diagonal marks no drug effect
        geom_abline(slope = 1, intercept = 0, colour = GREY, linewidth = 0.25) +
        # model contours, then observed patients
        geom_density_2d(
            data = arm_pairs(sim, mk), aes(no, dt),
            colour = GREY, linewidth = 0.25, bins = 5
        ) +
        geom_point(data = arm_pairs(obs, mk), aes(no, dt), size = 0.7, colour = ACCENT) +
        facet_wrap(~marker, scales = "free") +
        labs(
            title = "Predictive contours follow the observed NO and DT pairs",
            subtitle = "Dots: patients. Grey contours: model. Diagonal: no drug effect.",
            x = "log NO", y = "log DT"
        ) +
        theme_stepfactor()
}

#' Fig 3. Data histogram with prior and posterior predictive densities on top.
#'
#' (step, draws, int, int or NULL) -> ggplot
plot_predictive <- function(step, d, n_draws = 20L, seed = NULL) {
    mk <- step@markers
    idx <- pick_draws(d, n_draws, seed)
    post <- long_matrix(pooled_sims(step, d, idx), mk)
    # prior predictive from fresh prior draws, one simulation each
    prior_d <- draw_prior(step, d@s, length(idx))
    prior_sims <- map(seq_along(idx), \(i) {
        simulate_from_draws(step, prior_d, i, new_f = TRUE)@y
    })
    prior <- long_matrix(reduce(prior_sims, rbind), mk)
    obs <- long_matrix(step@y, mk)
    # prior predictive can be far wider than the data; show the data range only
    rng <- range(obs$value)
    pad <- diff(rng) * 0.5
    lab <- data.frame(
        marker = factor(mk[1], levels = mk), x = rng[1] - pad, y = c(0.9, 0.8, 0.7),
        text = c("data", "posterior", "prior"), colour = c(GREY, INK, ACCENT)
    )
    ggplot() +
        # data histogram
        geom_histogram(
            data = obs, aes(value, after_stat(density)),
            bins = 12, fill = "grey85", colour = "white", linewidth = 0.2
        ) +
        # posterior and prior predictive densities
        geom_density(data = post, aes(value), colour = INK, linewidth = 0.4) +
        geom_density(data = prior, aes(value), colour = ACCENT, linewidth = 0.4) +
        # legend written as text inside the first panel
        geom_text(
            data = lab, aes(x, y, label = text, colour = I(colour)),
            hjust = 0, size = 2.3
        ) +
        coord_cartesian(xlim = c(rng[1] - pad, rng[2] + pad)) +
        facet_wrap(~marker, scales = "free") +
        labs(
            title = "The posterior predictive matches the data; the prior is wider",
            x = "outcome", y = NULL
        ) +
        theme_stepfactor() +
        theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
}

#' Fig 4. Nullabor-style lineup: the real data sit at a random panel among simulated ones.
#' The true position is in attr(plot, "position"); do not print it before viewers guess.
#'
#' (step, draws, string, character 2 or NULL, int, int or NULL) -> ggplot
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
    # panel k: the real data at pos, otherwise a simulation from the chosen predictive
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
    dat <- map(seq_len(n_panels), one) |> list_rbind()
    dat$panel <- factor(dat$panel, levels = seq_len(n_panels))
    p <- ggplot(dat, aes(a, b)) +
        geom_point(size = 0.6, colour = INK) +
        facet_wrap(~panel, ncol = 5) +
        labs(
            title = "One panel is the real data",
            subtitle = glue("The others come from the {source} predictive."),
            x = markers[1], y = markers[2]
        ) +
        theme_stepfactor() +
        theme(axis.text = element_blank(), axis.ticks = element_blank())
    # hide the answer in an attribute
    attr(p, "position") <- pos
    p
}

#' Change in concentration (%) along each chosen factor, per marker, at posterior mean loadings.
#'
#' (draws, step, int vector, numeric 2) -> data.frame with columns factor, marker, f, change, size
sweep_data <- function(d, step, factors, range) {
    lam <- apply(d@lambda, c(1, 2), mean)
    f <- seq(range[1], range[2], length.out = 21)
    map(factors, \(j) {
        data.frame(
            factor = as.character(glue("Factor {j}")), marker = rep(step@markers, each = length(f)),
            f = f, change = 100 * (exp(rep(d@s * lam[, j], each = length(f)) * f) - 1),
            size = rep(abs(d@s * lam[, j]), each = length(f))
        )
    }) |> list_rbind()
}

#' Fig 5. Change in concentration along each factor, at posterior mean loadings.
#'
#' (step, draws, int vector, numeric 2, int) -> ggplot
plot_sweep <- function(step, d, factors = 1:2, range = c(-2, 2), top = 3L) {
    k <- dim(d@lambda)[2]
    if (!all(factors %in% seq_len(k))) fail("factors must be among 1..", k)
    dat <- sweep_data(d, step, factors, range)
    # only the strongest markers per factor get the accent and a label
    dat$strong <- ave(dat$size, dat$factor, dat$marker, FUN = max) >= ave(
        dat$size, dat$factor,
        FUN = function(v) sort(unique(v), decreasing = TRUE)[min(top, length(unique(v)))]
    )
    ends <- dat[dat$f == range[2], ]
    ggplot(dat, aes(f, change, group = marker)) +
        geom_hline(yintercept = 0, colour = GREY, linewidth = 0.25) +
        geom_line(aes(colour = strong, linewidth = strong)) +
        # marker names at the right end of each line
        geom_text(
            data = ends, aes(label = marker, colour = strong),
            hjust = 0, nudge_x = 0.06, size = 2.2
        ) +
        scale_colour_manual(values = c(`FALSE` = GREY, `TRUE` = ACCENT)) +
        scale_linewidth_manual(values = c(`FALSE` = 0.25, `TRUE` = 0.5)) +
        # room on the right for the labels
        scale_x_continuous(expand = expansion(mult = c(0.02, 0.2))) +
        facet_wrap(~factor) +
        labs(
            title = "Moving a factor by two units changes a few markers most",
            x = "factor score", y = "change in concentration (%)"
        ) +
        theme_stepfactor()
}

#' Points of a normal ellipse.
#'
#' (numeric 2, matrix 2 x 2, number, int) -> data.frame with columns x, y
ellipse_path <- function(mu, sigma, level = 0.9, n = 60L) {
    e <- eigen(sigma, symmetric = TRUE)
    th <- seq(0, 2 * pi, length.out = n)
    circle <- rbind(cos(th), sin(th)) * sqrt(qchisq(level, 2))
    xy <- t(mu + e$vectors %*% (sqrt(pmax(e$values, 0)) * circle))
    data.frame(x = xy[, 1], y = xy[, 2])
}

#' Posterior mean, covariance and whether the 90% ellipse excludes the origin, per patient.
#'
#' (draws, int 2) -> list of lists with mu, sg, far
patient_summaries <- function(d, factors) {
    map(seq_len(dim(d@f)[1]), \(i) {
        draws_i <- t(d@f[i, factors, ])
        mu <- colMeans(draws_i)
        sg <- cov(draws_i)
        list(mu = mu, sg = sg, far = drop(t(mu) %*% solve(sg) %*% mu) > qchisq(0.9, 2))
    })
}

#' Fig 6. Posterior mean scores with 90% ellipses; accent = ellipse excludes the origin.
#'
#' (step, draws, int 2, int) -> ggplot
plot_patients <- function(step, d, factors = c(1L, 2L), n_label = 5L) {
    k <- dim(d@f)[2]
    if (length(factors) != 2 || !all(factors %in% seq_len(k))) {
        fail("factors must be two indices among 1..", k)
    }
    n <- dim(d@f)[1]
    ids <- patient_ids(step)
    per <- patient_summaries(d, factors)
    # ellipse outlines, one group per patient
    ell <- map(seq_len(n), \(i) {
        cbind(ellipse_path(per[[i]]$mu, per[[i]]$sg), id = ids[i], far = per[[i]]$far)
    }) |> list_rbind()
    ell$far <- as.logical(ell$far)
    # centres, and the few furthest from the origin get labels
    pts <- data.frame(
        id = ids, x = map_dbl(per, \(q) q$mu[1]), y = map_dbl(per, \(q) q$mu[2]),
        far = map_lgl(per, \(q) q$far)
    )
    top <- pts[order(-(pts$x^2 + pts$y^2))[seq_len(min(n_label, n))], ]
    ggplot() +
        geom_hline(yintercept = 0, colour = GREY, linewidth = 0.25) +
        geom_vline(xintercept = 0, colour = GREY, linewidth = 0.25) +
        geom_path(data = ell, aes(x, y, group = id, colour = far), linewidth = 0.2) +
        geom_point(data = pts, aes(x, y, colour = far), size = 0.8) +
        geom_text(
            data = top, aes(x, y, label = id), size = 2.2,
            vjust = -0.8, colour = INK
        ) +
        scale_colour_manual(values = c(`FALSE` = GREY, `TRUE` = ACCENT)) +
        labs(
            title = "Few patients lie clearly away from zero on the two factors",
            subtitle = "Red: the 90% ellipse excludes the average patient.",
            x = glue("Factor {factors[1]}"), y = glue("Factor {factors[2]}")
        ) +
        theme_stepfactor()
}
