# Contracts shared by every module: the `step` input and the `draws` output.
# Constructors are the only place inputs are validated.

FORMS <- c("activation", "level", "response")

# number of expected-value parameters per marker: (log d, log c), (alpha, beta), (mu)
n_theta <- function(form) c(activation = 2L, level = 2L, response = 1L)[[form]]

fail <- function(...) stop(..., call. = FALSE)

# () -> NULL; stops unless m is a finite numeric matrix
check_matrix <- function(m, name) {
  ok <- is.matrix(m) && is.numeric(m) && all(is.finite(m))
  if (!ok) fail(name, " must be a finite numeric matrix")
}

# (list, int, int) -> NULL; stops unless the prior spec is complete and consistent
check_prior <- function(prior, p, q) {
  need <- c(
    "k", "lambda_var", "psi_shape", "psi_rate",
    "theta_mean", "theta_sd", "center"
  )
  if (!is.list(prior) || !all(need %in% names(prior))) {
    fail("prior must be a list with ", paste(need, collapse = ", "))
  }
  k_ok <- length(prior$k) == 1 && prior$k >= 2 && prior$k == round(prior$k)
  if (!k_ok) fail("prior k must be an integer >= 2")
  for (nm in c("lambda_var", "psi_shape", "psi_rate")) {
    v <- prior[[nm]]
    if (length(v) != 1 || !is.finite(v) || v <= 0) {
      fail("prior ", nm, " must be a positive scalar")
    }
  }
  for (nm in c("theta_mean", "theta_sd")) {
    m <- prior[[nm]]
    if (!is.matrix(m) || !all(dim(m) == c(p, q)) || !all(is.finite(m))) {
      fail("prior ", nm, " must be a finite p x q matrix")
    }
  }
  if (any(prior$theta_sd <= 0)) fail("prior theta_sd must be positive")
  if (length(prior$center) != p || !all(is.finite(prior$center))) {
    fail("prior center must be a finite vector of length p")
  }
}

# (form, y, x, d_lab) -> list; priors of plan section 2, on the original scale of y
default_prior <- function(form, y, x, d_lab) {
  p <- ncol(y)
  sd_y <- apply(y, 2, stats::sd)
  mean_y <- colMeans(y)
  center <- if (form == "level") colMeans(x) else rep(0, p)
  theta <- switch(form,
    activation = list(
      mean = cbind(log(d_lab), apply(y, 2, stats::median)),
      sd = cbind(rep(0.2, p), rep(2, p))
    ),
    level = list(
      mean = cbind(mean_y, 0),
      sd = cbind(sd_y, sd_y / apply(x, 2, stats::sd))
    ),
    response = list(mean = cbind(mean_y), sd = cbind(sd_y))
  )
  list(
    k = 2L, lambda_var = 0.25, psi_shape = 2, psi_rate = 0.5,
    theta_mean = unname(theta$mean), theta_sd = unname(theta$sd),
    center = center
  )
}

# One step of the experiment.
# y: n x p numeric, outcome (log scale). x: n x p numeric or NULL (response).
# form: "activation" | "level" | "response" (form of the expected value m).
# markers: character p. d_lab: numeric p > 0 (activation only) or NULL.
# prior: list, see check_prior; NULL gives default_prior.
step <- S7::new_class(
  "step",
  properties = list(
    y = S7::class_any, x = S7::class_any, form = S7::class_character,
    markers = S7::class_character, d_lab = S7::class_any,
    prior = S7::class_list
  ),
  constructor = function(y, x, form, markers, d_lab = NULL, prior = NULL) {
    if (!is.character(form) || length(form) != 1 || !form %in% FORMS) {
      fail("form must be one of ", paste(FORMS, collapse = ", "))
    }
    check_matrix(y, "y")
    if (form == "response") {
      if (!is.null(x)) fail("x must be NULL for response")
    } else {
      if (is.null(x)) fail("x is required for activation and level")
      check_matrix(x, "x")
      if (!all(dim(x) == dim(y))) fail("x and y must have the same dim")
    }
    p <- ncol(y)
    if (!is.character(markers) || length(markers) != p) {
      fail("markers must be a character vector with one name per column of y")
    }
    if (anyDuplicated(markers)) fail("markers must be unique")
    if (form == "activation") {
      ok <- is.numeric(d_lab) && length(d_lab) == p && all(is.finite(d_lab))
      if (!ok) fail("d_lab must be a numeric vector of length p")
      if (any(d_lab <= 0)) fail("d_lab must be positive")
    } else if (!is.null(d_lab)) {
      fail("d_lab must be NULL unless form is activation")
    }
    if (is.null(prior)) prior <- default_prior(form, y, x, d_lab)
    check_prior(prior, p, n_theta(form))
    S7::new_object(
      S7::S7_object(),
      y = y, x = x, form = form, markers = markers,
      d_lab = d_lab, prior = prior
    )
  }
)

# Posterior (or prior, or truth) samples for one step; n patients, p markers,
# k factors, q = n_theta(form) mean parameters, T draws.
# lambda: p x k x T. psi: T x p (noise variances). theta: p x q x T.
# f: n x k x T (scores). s: numeric p > 0 (fixed scale). form: as in step.
draws <- S7::new_class(
  "draws",
  properties = list(
    lambda = S7::class_any, psi = S7::class_any, theta = S7::class_any,
    f = S7::class_any, s = S7::class_any, form = S7::class_character
  ),
  constructor = function(lambda, psi, theta, f, s, form) {
    if (!is.character(form) || length(form) != 1 || !form %in% FORMS) {
      fail("form must be one of ", paste(FORMS, collapse = ", "))
    }
    arrays <- list(lambda = lambda, theta = theta, f = f)
    for (nm in names(arrays)) {
      a <- arrays[[nm]]
      if (!is.numeric(a) || length(dim(a)) != 3 || !all(is.finite(a))) {
        fail(nm, " must be a finite numeric 3-d array")
      }
    }
    p <- dim(lambda)[1]
    k <- dim(lambda)[2]
    nt <- dim(lambda)[3]
    if (!is.matrix(psi) || !all(dim(psi) == c(nt, p)) || any(psi <= 0)) {
      fail("psi must be a positive T x p matrix")
    }
    if (!all(dim(theta) == c(p, n_theta(form), nt))) {
      fail("theta must have dim p x ", n_theta(form), " x T for ", form)
    }
    if (dim(f)[2] != k || dim(f)[3] != nt) fail("f must have dim n x k x T")
    if (!is.numeric(s) || length(s) != p || any(!is.finite(s)) || any(s <= 0)) {
      fail("s must be a positive numeric vector of length p")
    }
    S7::new_object(
      S7::S7_object(),
      lambda = lambda, psi = psi, theta = theta, f = f, s = s, form = form
    )
  }
)
