# =============================================================================
# mixed_copula_easy.R  --  friendly front-end for mixed_copula.R
#
# You name the distribution and give its parameters on their natural scale.
# The library works out the cdf, left limits, quantiles, atoms, and the
# largest count to sum to, and it checks your inputs before they can silently
# give a wrong likelihood.
#
#   margins : marg_normal, marg_lognormal, marg_gamma, marg_beta,
#             marg_poisson, marg_nbinom, marg_binomial, marg_zero_inflated(.)
#   copulas : cop_gaussian, cop_clayton, cop_gumbel, cop_frank, cop_mix
#   density : dcop2(y1, y2, margin1, margin2, copula, log = TRUE)
#   simulate: rcop2(n, margin1, margin2, copula)
#   scales  : par_cor(z), par_positive(z), par_gumbel(z), mix_weights(z)
#             turn unconstrained numbers (what the optimiser moves) into valid
#             parameters
# =============================================================================
source("mixed_copula.R")     # core engine (adjust the path if needed)

# ---- parameter transforms: optimiser scale -> valid parameter ----------------
par_cor      <- function(z) tanh(z)        # (-1, 1)   for Gaussian rho
par_positive <- function(z) exp(z)         # (0, Inf)  for sd, size, Clayton theta
par_gumbel   <- function(z) 1 + exp(z)     # (1, Inf)  for Gumbel theta
# (mix_weights(z) from the core file: K-1 logits -> K weights summing to 1)

# ---- input checking ---------------------------------------------------------
# Parameters are only checked when they are plain numbers.  Inside an RTMB
# objective they are AD values and are skipped (use the par_* transforms there).
.is_ad <- function(v) inherits(v, "advector")
.need <- function(fn, name, v, ok, rule, tip = NULL) {
  if (!.is_ad(v) && !all(ok(v)))
    stop(sprintf("%s: '%s' must be %s (got %s).%s", fn, name, rule,
                 paste(signif(utils::head(as.numeric(v), 3), 4), collapse = ", "),
                 if (is.null(tip)) "" else paste0(" Tip: ", tip)), call. = FALSE)
}

# ---- copulas (natural-scale arguments, checked) -----------------------------
.cop_gaussian <- cop_gaussian; .cop_clayton <- cop_clayton
.cop_gumbel   <- cop_gumbel;   .cop_frank   <- cop_frank; .cop_mix <- cop_mix

cop_gaussian <- function(rho) {
  .need("cop_gaussian()", "rho", rho, function(v) abs(v) < 1, "strictly between -1 and 1",
        "use rho = par_cor(z)")
  .cop_gaussian(rho)
}
cop_clayton <- function(theta) {
  .need("cop_clayton()", "theta", theta, function(v) v > 0, "> 0",
        "use theta = par_positive(z)")
  .cop_clayton(theta)
}
cop_gumbel <- function(theta) {
  .need("cop_gumbel()", "theta", theta, function(v) v >= 1, ">= 1 (1 = independence)",
        "use theta = par_gumbel(z)")
  .cop_gumbel(theta)
}
cop_frank <- function(theta) {
  .need("cop_frank()", "theta", theta, function(v) abs(v) > 1e-6, "non-zero (0 = independence)")
  .cop_frank(theta)
}
# cop_mix(gauss = cop_gaussian(r), clay = cop_clayton(t), weights = mix_weights(z))
cop_mix <- function(..., weights) {
  comps <- list(...)
  if (length(comps) < 2) stop("cop_mix(): give at least two copulas.", call. = FALSE)
  if (missing(weights)) stop("cop_mix(): give weights = c(...) or mix_weights(z).", call. = FALSE)
  if (length(weights) != length(comps))
    stop(sprintf("cop_mix(): %d copulas but %d weights.", length(comps), length(weights)), call. = FALSE)
  .need("cop_mix()", "weights", weights, function(v) all(v >= 0) && abs(sum(v) - 1) < 1e-8,
        "non-negative and sum to 1", "use weights = mix_weights(z) with K-1 free logits")
  .cop_mix(unname(comps), weights)
}

# ---- margins ----------------------------------------------------------------
# A margin object holds: kind ("continuous" | "discrete" | "mixed"), a data
# check, and a function spec(y) that builds the core margin once the data are
# known (needed e.g. to know how far to sum a count pmf).
.is_whole <- function(x) abs(x - round(x)) < 1e-9
.marg <- function(kind, name, check, d = NULL, p = NULL, pmf = NULL, q = NULL,
                  xmax = NULL, positive = FALSE)
  structure(list(kind = kind, name = name, check = check, d = d, p = p, pmf = pmf,
                 q = q, xmax = xmax, positive = positive), class = "cop_marg")

marg_normal <- function(mean, sd) {
  .need("marg_normal()", "sd", sd, function(v) v > 0, "> 0", "use sd = exp(log_sd)")
  .marg("continuous", "normal", function(y) NULL,
        d = function(x) dnorm(x, mean, sd), p = function(x) pnorm(x, mean, sd),
        q = function(u) qnorm(u, mean, sd))
}
marg_lognormal <- function(meanlog, sdlog) {
  .need("marg_lognormal()", "sdlog", sdlog, function(v) v > 0, "> 0", "use sdlog = exp(.)")
  xs <- function(x) x + (x <= 0)             # keeps log() finite; masked below
  .marg("continuous", "lognormal",
        function(y) if (any(y <= 0)) "values must be > 0 (for zeros use marg_zero_inflated())",
        d = function(x) dnorm(log(xs(x)), meanlog, sdlog) / xs(x) * (x > 0),
        p = function(x) pnorm(log(xs(x)), meanlog, sdlog) * (x > 0),
        q = function(u) qlnorm(u, meanlog, sdlog), positive = TRUE)
}
marg_gamma <- function(shape, scale) {
  .need("marg_gamma()", "shape", shape, function(v) v > 0, "> 0", "use exp()")
  .need("marg_gamma()", "scale", scale, function(v) v > 0, "> 0", "use exp()")
  xs <- function(x) x + (x <= 0)
  .marg("continuous", "gamma",
        function(y) if (any(y <= 0)) "values must be > 0 (for zeros use marg_zero_inflated())",
        d = function(x) dgamma(xs(x), shape = shape, scale = scale) * (x > 0),
        p = function(x) pgamma(xs(x), shape = shape, scale = scale) * (x > 0),
        q = function(u) qgamma(u, shape = shape, scale = scale), positive = TRUE)
}
# beta with mean mu in (0,1) and precision phi > 0  (shape1 = mu*phi, shape2 = (1-mu)*phi)
marg_beta <- function(mu, phi) {
  .need("marg_beta()", "mu", mu, function(v) v > 0 & v < 1, "strictly between 0 and 1 (the MEAN)", "use mu = plogis(.)")
  .need("marg_beta()", "phi", phi, function(v) v > 0, "> 0 (precision; bigger = less spread)", "use phi = exp(.)")
  .marg("continuous", "beta",
        function(y) if (any(y <= 0 | y >= 1)) "values must be strictly between 0 and 1 (exact 0s or 1s need a zero/one-inflated model)",
        d = function(x) dbeta(x, mu * phi, (1 - mu) * phi),
        p = function(x) pbeta(x, mu * phi, (1 - mu) * phi),
        q = function(u) qbeta(u, mu * phi, (1 - mu) * phi))
}
.count_check <- function(y) {
  if (any(y < 0) || any(!.is_whole(y))) "values must be whole numbers >= 0"
}
marg_poisson <- function(lambda) {
  .need("marg_poisson()", "lambda", lambda, function(v) v > 0, "> 0", "use lambda = exp(.)")
  .marg("discrete", "poisson", .count_check,
        pmf = function(k) exp(-lambda + k * log(lambda) - lgamma(k + 1)),
        q = function(u) qpois(u, lambda), xmax = function(y) max(y))
}
# negative binomial with mean mu and size (variance = mu + mu^2 / size)
marg_nbinom <- function(mu, size) {
  .need("marg_nbinom()", "mu", mu, function(v) v > 0, "> 0 (the MEAN)", "use mu = exp(.)")
  .need("marg_nbinom()", "size", size, function(v) v > 0, "> 0 (dispersion; bigger = closer to Poisson)", "use size = exp(.)")
  .marg("discrete", "nbinom", .count_check,
        pmf = function(k) exp(lgamma(k + size) - lgamma(size) - lgamma(k + 1) +
                              size * (log(size) - log(size + mu)) + k * (log(mu) - log(size + mu))),
        q = function(u) qnbinom(u, mu = mu, size = size), xmax = function(y) max(y))
}
# binomial / Bernoulli: `size` is DATA (trials), `prob` is the parameter
marg_binomial <- function(size, prob) {
  if (.is_ad(size)) stop("marg_binomial(): 'size' is the number of trials and must be data, not a parameter.", call. = FALSE)
  .need("marg_binomial()", "prob", prob, function(v) v > 0 & v < 1, "strictly between 0 and 1", "use prob = plogis(.)")
  .marg("discrete", "binomial",
        function(y) { m <- .count_check(y); if (!is.null(m)) m else if (any(y > size)) "values exceed 'size'" },
        pmf = function(k) { ke <- pmin(k, size); ok <- as.numeric(k <= size)
          ok * exp(lgamma(size + 1) - lgamma(ke + 1) - lgamma(size - ke + 1) +
                   ke * log(prob) + (size - ke) * log1p(-prob)) },
        q = function(u) qbinom(u, size, prob), xmax = function(y) max(size))
}
# extra point mass at 0 with probability `pi` on top of any margin above
marg_zero_inflated <- function(base, pi) {
  if (!inherits(base, "cop_marg")) stop("marg_zero_inflated(): first argument must be a marg_*() object.", call. = FALSE)
  .need("marg_zero_inflated()", "pi", pi, function(v) v > 0 & v < 1, "strictly between 0 and 1", "use pi = plogis(.)")
  qzi <- function(u) ifelse(u <= pi, 0, base$q(pmin(pmax((u - pi) / (1 - pi), 0), 1 - 1e-12)))
  if (base$kind == "discrete") {
    .marg("discrete", paste0("zero-inflated ", base$name), base$check,
          pmf = function(k) pi * (k == 0) + (1 - pi) * base$pmf(k), q = qzi, xmax = base$xmax)
  } else {
    if (!base$positive)
      stop("marg_zero_inflated(): the base must be a positive-valued margin (lognormal or gamma) or a count.", call. = FALSE)
    .marg("mixed", paste0("zero-inflated ", base$name),
          function(y) if (any(y < 0)) "values must be >= 0",
          d = function(x) (1 - pi) * base$d(x), q = qzi,
          p = function(x) pi * (x >= 0) + (1 - pi) * base$p(x),
          positive = FALSE)
  }
}

# build the core margin once the data are known
.spec <- function(m, y) {
  if (m$kind == "continuous") return(margin_continuous(m$d, m$p, m$q))
  if (m$kind == "discrete")
    return(margin_discrete(function(x) cdf_from_pmf(x, m$pmf, m$xmax(y)), q = m$q))
  margin_mixed(d = m$d, p = m$p, atoms = 0, q = m$q,
               plower = function(x) {            # F(x-): the jump at 0 is excluded
                 pi_jump <- m$p(rep(0, length(x)))
                 m$p(x) - pi_jump * (x == 0)
               })
}

# ---- the checked density ----------------------------------------------------
dcop2 <- function(y1, y2, margin1, margin2, copula, log = TRUE) {
  if (!inherits(margin1, "cop_marg") || !inherits(margin2, "cop_marg"))
    stop("dcop2(): margin1/margin2 must come from marg_*() (e.g. marg_normal(mean, sd)).", call. = FALSE)
  if (is.null(copula$cdf))
    stop("dcop2(): 'copula' must come from cop_*() (e.g. cop_gaussian(rho)).", call. = FALSE)
  if (!(inherits(y1, "simref") || inherits(y2, "simref"))) {      # skip when simulating
    if (length(y1) != length(y2))
      stop(sprintf("dcop2(): y1 has %d values but y2 has %d.", length(y1), length(y2)), call. = FALSE)
    for (i in 1:2) {
      y <- list(y1, y2)[[i]]; m <- list(margin1, margin2)[[i]]
      if (any(!is.finite(y))) stop(sprintf("dcop2(): y%d contains NA/NaN/Inf.", i), call. = FALSE)
      msg <- m$check(y)
      if (!is.null(msg)) stop(sprintf("dcop2(): y%d with a %s margin: %s.", i, m$name, msg), call. = FALSE)
      if (m$kind == "continuous" && length(y) > 10 && all(.is_whole(y)))
        warning(sprintf("dcop2(): y%d is all whole numbers but has a continuous (%s) margin; are these counts?", i, m$name), call. = FALSE)
    }
  }
  out <- dmixedcop2(y1, y2, .spec(margin1, y1), .spec(margin2, y2), copula, log = log)
  out
}

rcop2 <- function(n, margin1, margin2, copula) {
  rmixedcop2(n, .spec(margin1, 0), .spec(margin2, 0), copula)
}
