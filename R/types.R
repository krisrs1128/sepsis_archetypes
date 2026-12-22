#' Contracts shared by every module: the `step` input and the `draws` output.
#'
#' Constructors are the only place inputs are validated.

library(S7)
library(glue)
library(stringr)

FORMS <- c("activation", "level", "response")

#' Number of expected-value parameters per marker.
#'
#' (log d, log c), (alpha, beta), (mu) for activation, level, response.
#' (string) -> int
n_theta <- function(form) c(activation = 2L, level = 2L, response = 1L)[[form]]

#' Stop with a message, without the call prefix.
#'
#' (string) -> error
fail <- function(...) stop(..., call. = FALSE)

#' Stops unless form is one of FORMS.
#'
#' (string) -> NULL
check_form <- function(form) {
    if (!is.character(form) || length(form) != 1 || !form %in% FORMS) {
        fail(glue("form must be one of {str_flatten(FORMS, ', ')}"))
    }
}

#' Stops unless m is a finite numeric matrix.
#'
#' (matrix, string) -> NULL
check_matrix <- function(m, name) {
    ok <- is.matrix(m) && is.numeric(m) && all(is.finite(m))
    if (!ok) fail(glue("{name} must be a finite numeric matrix"))
}

#' Stops unless the prior spec is complete and consistent.
#'
#' (list, int, int) -> NULL
check_prior <- function(prior, p, q) {
    # required fields
    need <- c(
        "k", "lambda_var", "psi_shape", "psi_rate",
        "theta_mean", "theta_sd", "center"
    )
    if (!is.list(prior) || !all(need %in% names(prior))) {
        fail(glue("prior must be a list with {str_flatten(need, ', ')}"))
    }
    # number of factors
    k_ok <- length(prior$k) == 1 && prior$k >= 2 && prior$k == round(prior$k)
    if (!k_ok) fail("prior k must be an integer >= 2")
    # positive scalars
    for (nm in c("lambda_var", "psi_shape", "psi_rate")) {
        v <- prior[[nm]]
        if (length(v) != 1 || !is.finite(v) || v <= 0) {
            fail(glue("prior {nm} must be a positive scalar"))
        }
    }
    # p x q mean and scale of theta
    for (nm in c("theta_mean", "theta_sd")) {
        m <- prior[[nm]]
        if (!is.matrix(m) || !all(dim(m) == c(p, q)) || !all(is.finite(m))) {
            fail(glue("prior {nm} must be a finite p x q matrix"))
        }
    }
    if (any(prior$theta_sd <= 0)) fail("prior theta_sd must be positive")
    # centering vector
    if (length(prior$center) != p || !all(is.finite(prior$center))) {
        fail("prior center must be a finite vector of length p")
    }
}

#' Priors of plan section 2, on the original scale of y.
#'
#' (form, y, x, d_lab) -> list
default_prior <- function(form, y, x, d_lab) {
    p <- ncol(y)
    sd_y <- apply(y, 2, sd)
    mean_y <- colMeans(y)
    center <- if (form == "level") colMeans(x) else rep(0, p)
    # prior location and scale of theta, per form
    theta <- switch(form,
        activation = list(
            mean = cbind(log(d_lab), apply(y, 2, median)),
            sd = cbind(rep(0.2, p), rep(2, p))
        ),
        level = list(
            mean = cbind(mean_y, 0),
            sd = cbind(sd_y, sd_y / apply(x, 2, sd))
        ),
        response = list(mean = cbind(mean_y), sd = cbind(sd_y))
    )
    list(
        k = 2L, lambda_var = 0.25, psi_shape = 2, psi_rate = 0.5,
        theta_mean = unname(theta$mean), theta_sd = unname(theta$sd),
        center = center
    )
}

#' One step of the experiment.
#'
#' y: n x p numeric, outcome (log scale). x: n x p numeric or NULL (response).
#' form: "activation" | "level" | "response" (form of the expected value m).
#' markers: character p. d_lab: numeric p > 0 (activation only) or NULL.
#' prior: list, see check_prior; NULL gives default_prior.
step <- new_class(
    "step",
    properties = list(
        y = class_any, x = class_any, form = class_character,
        markers = class_character, d_lab = class_any,
        prior = class_list
    ),
    constructor = function(y, x, form, markers, d_lab = NULL, prior = NULL) {
        # form and outcome
        check_form(form)
        check_matrix(y, "y")
        # predictor: absent for response, same shape as y otherwise
        if (form == "response") {
            if (!is.null(x)) fail("x must be NULL for response")
        } else {
            if (is.null(x)) fail("x is required for activation and level")
            check_matrix(x, "x")
            if (!all(dim(x) == dim(y))) fail("x and y must have the same dim")
        }
        # marker names
        p <- ncol(y)
        if (!is.character(markers) || length(markers) != p) {
            fail("markers must be a character vector with one name per column of y")
        }
        if (anyDuplicated(markers)) fail("markers must be unique")
        # lab decay factor: activation only
        if (form == "activation") {
            ok <- is.numeric(d_lab) && length(d_lab) == p && all(is.finite(d_lab))
            if (!ok) fail("d_lab must be a numeric vector of length p")
            if (any(d_lab <= 0)) fail("d_lab must be positive")
        } else if (!is.null(d_lab)) {
            fail("d_lab must be NULL unless form is activation")
        }
        # prior: default when missing, then validate
        if (is.null(prior)) prior <- default_prior(form, y, x, d_lab)
        check_prior(prior, p, n_theta(form))
        new_object(
            S7_object(),
            y = y, x = x, form = form, markers = markers,
            d_lab = d_lab, prior = prior
        )
    }
)

#' The same step with y, x or prior replaced; the constructor validates it again.
#'
#' (step, matrix, matrix or NULL, list) -> step
modify_step <- function(step, y = step@y, x = step@x, prior = step@prior) {
    step(y, x, step@form, step@markers, step@d_lab, prior)
}

#' The patients `idx` of a step (any row index), same prior.
#'
#' (step, integer or logical) -> step
subset_step <- function(step, idx) {
    x <- if (is.null(step@x)) NULL else step@x[idx, , drop = FALSE]
    modify_step(step, y = step@y[idx, , drop = FALSE], x = x)
}

#' Posterior (or prior, or truth) samples for one step.
#'
#' n patients, p markers, k factors, q = n_theta(form) mean parameters, T draws.
#' lambda: p x k x T. psi: T x p (noise variances). theta: p x q x T.
#' f: n x k x T (scores). s: numeric p > 0 (fixed scale). form: as in step.
draws <- new_class(
    "draws",
    properties = list(
        lambda = class_any, psi = class_any, theta = class_any,
        f = class_any, s = class_any, form = class_character
    ),
    constructor = function(lambda, psi, theta, f, s, form) {
        check_form(form)
        # the three 3-d arrays
        arrays <- list(lambda = lambda, theta = theta, f = f)
        for (nm in names(arrays)) {
            a <- arrays[[nm]]
            if (!is.numeric(a) || length(dim(a)) != 3 || !all(is.finite(a))) {
                fail(glue("{nm} must be a finite numeric 3-d array"))
            }
        }
        # dimensions must agree across arrays
        p <- dim(lambda)[1]
        k <- dim(lambda)[2]
        nt <- dim(lambda)[3]
        if (!is.matrix(psi) || !all(dim(psi) == c(nt, p)) || any(psi <= 0)) {
            fail("psi must be a positive T x p matrix")
        }
        if (!all(dim(theta) == c(p, n_theta(form), nt))) {
            fail(glue("theta must have dim p x {n_theta(form)} x T for {form}"))
        }
        if (dim(f)[2] != k || dim(f)[3] != nt) fail("f must have dim n x k x T")
        # fixed scale
        if (!is.numeric(s) || length(s) != p || any(!is.finite(s)) || any(s <= 0)) {
            fail("s must be a positive numeric vector of length p")
        }
        new_object(
            S7_object(),
            lambda = lambda, psi = psi, theta = theta, f = f, s = s, form = form
        )
    }
)

#' The parameters of draw t as matrices: lambda p x k, psi p, theta p x q.
#'
#' (draws, int) -> list(lambda, psi, theta)
draw_at <- function(d, t) {
    list(
        lambda = matrix(d@lambda[, , t], dim(d@lambda)[1]),
        psi = d@psi[t, ],
        theta = matrix(d@theta[, , t], dim(d@theta)[1])
    )
}

#' The draws `keep`, e.g. a thinned subset.
#'
#' (draws, integer) -> draws
subset_draws <- function(d, keep) {
    draws(
        d@lambda[, , keep, drop = FALSE], d@psi[keep, , drop = FALSE],
        d@theta[, , keep, drop = FALSE], d@f[, , keep, drop = FALSE], d@s, d@form
    )
}

#' Posterior mean over the draws (third dim), e.g. the n x k scores from f.
#'
#' (array a x b x T) -> matrix a x b
draw_mean <- function(a) apply(a, c(1, 2), mean)

#' One row per draw, one column per entry of the first two dims (column-major).
#'
#' (array a x b x T) -> matrix T x ab
flatten_draws <- function(a) t(matrix(a, prod(dim(a)[1:2]), dim(a)[3]))
