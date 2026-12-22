#' Plain R Gibbs sampler (Metropolis for log d, log c) following plan section 2.
#' It is the reference the Rust sampler is tested against, so clarity beats speed.

library(purrr)

#' Residuals r = (y - m) / s on the standardized scale.
#'
#' (step, matrix p x q, numeric p) -> matrix n x p
scaled_residual <- function(step, theta, s) {
    sweep(step@y - step_mean(step, theta), 2, s, "/")
}

#' Least squares estimate of the mean parameters.
#'
#' (step) -> matrix p x q
least_squares_theta <- function(step) {
    p <- ncol(step@y)
    pr <- step@prior
    # fit one marker's mean parameters, by form
    fit_one <- function(a) {
        y <- step@y[, a]
        x <- if (is.null(step@x)) NULL else step@x[, a]
        switch(step@form,
            response = mean(y),
            level = unname(coef(lm(y ~ I(x - pr$center[a])))),
            activation = optim(
                pr$theta_mean[a, ],
                function(th) sum((y - log(exp(th[1]) * exp(x) + exp(th[2])))^2)
            )$par
        )
    }
    matrix(unlist(map(seq_len(p), fit_one)), p, ncol(pr$theta_mean), byrow = TRUE)
}

#' Scale s fixed at the residual sd of a least squares fit.
#'
#' (step) -> numeric p
fixed_scale <- function(step) {
    apply(step@y - step_mean(step, least_squares_theta(step)), 2, sd)
}

#' Start values from the leading singular vectors.
#'
#' (matrix n x p, int) -> list(lambda, psi, f)
init_factors <- function(r, k) {
    n <- nrow(r)
    sv <- svd(r, k, k)
    list(
        lambda = sv$v %*% diag(sv$d[seq_len(k)], k) / sqrt(n),
        psi = rep(0.5, ncol(r)),
        f = sv$u * sqrt(n)
    )
}

#' Start values shared by both samplers: least squares theta, then init_factors of its residual.
#'
#' (step, numeric p) -> list(theta, lambda, psi, f)
initial_state <- function(step, s) {
    theta <- least_squares_theta(step)
    c(list(theta = theta), init_factors(scaled_residual(step, theta, s), step@prior$k))
}

#' Draw f_i | r_i, Lambda, Psi.
#'
#' (matrix n x p, matrix p x k, numeric p) -> matrix n x k
update_scores <- function(r, lambda, psi) {
    k <- ncol(lambda)
    w <- lambda / psi
    v <- chol2inv(chol(diag(k) + crossprod(lambda, w)))
    mean_f <- r %*% w %*% v
    mean_f + matrix(rnorm(nrow(r) * k), nrow(r)) %*% chol(v)
}

#' Draw lambda_a | f, r, one row of loadings per marker.
#'
#' (matrix n x p, matrix n x k, numeric p, number) -> matrix p x k
update_loadings <- function(r, f, psi, lambda_var) {
    k <- ncol(f)
    ff <- crossprod(f)
    fr <- crossprod(f, r)
    out <- matrix(0, ncol(r), k)
    for (a in seq_len(ncol(r))) {
        # Gaussian conditional with precision prec and mean mu
        prec <- ff / psi[a] + diag(1 / lambda_var, k)
        ch <- chol(prec)
        mu <- backsolve(ch, backsolve(ch, fr[, a] / psi[a], transpose = TRUE))
        out[a, ] <- mu + backsolve(ch, rnorm(k))
    }
    out
}

#' Draw psi_a | r, f, lambda from its inverse gamma conditional.
#'
#' (matrix n x p, matrix n x k, matrix p x k, list) -> numeric p
update_noise <- function(r, f, lambda, prior) {
    sse <- colSums((r - f %*% t(lambda))^2)
    1 / rgamma(
        ncol(r), prior$psi_shape + nrow(r) / 2, prior$psi_rate + sse / 2
    )
}

#' Normal conditional of the linear mean parameters given the factor part of y.
#'
#' (step, matrix n x p, matrix p x k, numeric p, numeric p) -> matrix p x q
update_linear_theta <- function(step, f, lambda, psi, s) {
    pr <- step@prior
    p <- ncol(step@y)
    n <- nrow(step@y)
    q <- ncol(pr$theta_mean)
    common <- f %*% t(lambda)
    out <- matrix(0, p, q)
    for (a in seq_len(p)) {
        # outcome net of the factor part, and the marker's design matrix
        u <- step@y[, a] - s[a] * common[, a]
        design <- if (q == 1) matrix(1, n, 1) else cbind(1, step@x[, a] - pr$center[a])
        noise <- s[a]^2 * psi[a]
        # posterior precision and mean, then one draw
        prec <- crossprod(design) / noise + diag(1 / pr$theta_sd[a, ]^2, q)
        ch <- chol(prec)
        rhs <- crossprod(design, u) / noise + pr$theta_mean[a, ] / pr$theta_sd[a, ]^2
        mu <- backsolve(ch, backsolve(ch, rhs, transpose = TRUE))
        out[a, ] <- mu + backsolve(ch, rnorm(q))
    }
    out
}

#' Random-walk Metropolis on (log d, log c), one coordinate at a time.
#'
#' (step, matrix p x 2, matrix n x p, matrix p x k, numeric p, numeric p, matrix p x 2)
#' -> list(theta, accepted)
update_activation_theta <- function(step, theta, f, lambda, psi, s, scale) {
    pr <- step@prior
    common <- f %*% t(lambda)
    # log posterior of each marker's (log d, log c) given the factor part
    log_post <- function(th) {
        r <- scaled_residual(step, th, s)
        -colSums((r - common)^2) / (2 * psi) -
            rowSums(((th - pr$theta_mean) / pr$theta_sd)^2) / 2
    }
    current <- log_post(theta)
    accepted <- matrix(FALSE, nrow(theta), 2)
    for (q in 1:2) {
        # propose a move in coordinate q, accept per marker
        prop <- theta
        prop[, q] <- prop[, q] + rnorm(nrow(theta)) * scale[, q]
        cand <- log_post(prop)
        acc <- log(runif(nrow(theta))) < cand - current
        theta[acc, ] <- prop[acc, ]
        current[acc] <- cand[acc]
        accepted[, q] <- acc
    }
    list(theta = theta, accepted = accepted)
}

#' Varimax of the leading rank-k root of the posterior mean of Lambda Lambda', signs fixed
#' so each column sums to a positive value.
#'
#' (array p x k x T) -> matrix p x k
varimax_target <- function(lambda) {
    k <- dim(lambda)[2]
    nt <- dim(lambda)[3]
    mean_cov <- reduce(map(seq_len(nt), \(t) tcrossprod(lambda[, , t])), `+`) / nt
    e <- eigen(mean_cov, symmetric = TRUE)
    root <- e$vectors[, 1:k] %*% diag(sqrt(pmax(e$values[1:k], 0)), k)
    target <- unclass(varimax(root)$loadings)
    sweep(target, 2, sign(colSums(target)), "*")
}

#' Rotate every draw to the varimax target; used by both samplers.
#'
#' (draws) -> draws
align_draws <- function(d) {
    target <- varimax_target(d@lambda)
    lambda <- d@lambda
    f <- d@f
    # orthogonal Procrustes rotation of each draw onto the target
    for (t in seq_len(dim(lambda)[3])) {
        sv <- svd(crossprod(lambda[, , t], target))
        rot <- sv$u %*% t(sv$v)
        lambda[, , t] <- lambda[, , t] %*% rot
        f[, , t] <- f[, , t] %*% rot
    }
    draws(lambda, d@psi, d@theta, f, d@s, d@form)
}

#' Gibbs sampler, post-burn draws aligned by varimax. The scale s is fixed, by default from
#' the data; give fixed_s to test calibration with a known s (see sbc_ranks).
#'
#' (step, int, int, int or NULL, numeric p) -> draws
fit_reference <- function(step, iter = 3000L, burn = 1000L, seed = 1L,
                          fixed_s = fixed_scale(step)) {
    s <- fixed_s
    set.seed(seed)
    pr <- step@prior
    n <- nrow(step@y)
    p <- ncol(step@y)
    k <- pr$k
    q <- ncol(pr$theta_mean)
    # start values; the scores f are drawn first in every sweep, so need none
    st <- initial_state(step, s)
    theta <- st$theta
    lambda <- st$lambda
    psi <- st$psi
    scale <- matrix(0.1, p, 2)
    # storage for the post-burn draws
    keep <- iter - burn
    out <- list(
        lambda = array(0, c(p, k, keep)), psi = matrix(0, keep, p),
        theta = array(0, c(p, q, keep)), f = array(0, c(n, k, keep))
    )
    for (t in seq_len(iter)) {
        # one Gibbs sweep over scores, loadings and noise
        r <- scaled_residual(step, theta, s)
        f <- update_scores(r, lambda, psi)
        lambda <- update_loadings(r, f, psi, pr$lambda_var)
        psi <- update_noise(r, f, lambda, pr)
        # mean parameters: Metropolis for activation, Gibbs otherwise
        if (step@form == "activation") {
            up <- update_activation_theta(step, theta, f, lambda, psi, s, scale)
            theta <- up$theta
            # adapt the proposal only during burn-in so the chain stays valid
            if (t <= burn) scale <- scale * exp((up$accepted - 0.4) * 0.1)
        } else {
            theta <- update_linear_theta(step, f, lambda, psi, s)
        }
        # store the draw once burn-in is over
        if (t > burn) {
            i <- t - burn
            out$lambda[, , i] <- lambda
            out$psi[i, ] <- psi
            out$theta[, , i] <- theta
            out$f[, , i] <- f
        }
    }
    align_draws(draws(out$lambda, out$psi, out$theta, out$f, s, step@form))
}
