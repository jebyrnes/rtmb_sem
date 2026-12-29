# =============================================================================
# mixed_copula.R
#
# Bivariate copulas with mixed discrete / continuous / point-mass margins,
# and mixtures of copulas, written so that every density is RTMB (AD) safe.
#
# Based on: Gunawan, Khaled & Kohn, "Mixed Marginal Copula Modeling"
#           (arXiv:1605.09101), Eq. (1)-(2), Example 1 and Section 3.3.
#
# Notation:  u = F1(x1), v = F2(x2)   (probability integral transforms)
#            b = F(x)  (upper bound),  a = F(x-)  (lower bound, left limit)
#            C(u,v)    copula cdf,     c(u,v)  copula density
#            hvu(u,v) = C_{2|1}(v|u) = dC/du      (h-function)
#            huv(u,v) = C_{1|2}(u|v) = dC/dv
#
# Likelihood of one observation (paper Eq. 2, bivariate case):
#   both continuous : c(b1,b2) f1(x1) f2(x2)
#   x1 cont, x2 atom: f1(x1) [ hvu(b1,b2) - hvu(b1,a2) ]
#   x1 atom, x2 cont: f2(x2) [ huv(b1,b2) - huv(a1,b2) ]
#   both atoms      : C(b1,b2) - C(a1,b2) - C(b1,a2) + C(a1,a2)
#
# A "mixture of copulas" is itself a copula, so C, c, hvu, huv of the mixture
# are just weighted sums of the component versions.  The four formulas above
# therefore work unchanged for a mixture.
# =============================================================================

# ---- small helpers ----------------------------------------------------------

# keep probabilities strictly inside (0,1).  An affine squeeze is used instead of
# pmin/pmax because RTMB refuses comparisons on AD values; the distortion is
# at most eps (default 1e-10).
clamp01 <- function(u, eps = 1e-10) eps + (1 - 2 * eps) * u

# Gauss-Legendre nodes/weights on [-1,1] (plain numeric, computed once)
.gl <- local({
  n <- 48
  i <- seq_len(n - 1)
  J <- matrix(0, n, n)
  J[cbind(i, i + 1)] <- J[cbind(i + 1, i)] <- i / sqrt(4 * i^2 - 1)
  e <- eigen(J, symmetric = TRUE)
  o <- order(e$values)
  list(x = e$values[o], w = 2 * e$vectors[1, o]^2)
})

# Bivariate standard normal cdf  Phi2(h, k; rho)  built only from AD-safe
# operations (no mvtnorm).  Uses
#   Phi2 = Phi(h)Phi(k) + (1/2pi) * int_0^asin(rho) exp(-(h^2-2 h k sin t+k^2)/(2 cos^2 t)) dt
# which is smooth for all |rho| < 1 and is evaluated by Gauss-Legendre.
pbivnorm_ad <- function(h, k, rho) {
  th  <- asin(rho)
  out <- pnorm(h) * pnorm(k)
  for (j in seq_along(.gl$x)) {
    t  <- th * (.gl$x[j] + 1) / 2
    s  <- sin(t)
    c2 <- cos(t)^2
    out <- out + (th / 2) * .gl$w[j] / (2 * pi) *
      exp(-(h^2 - 2 * s * h * k + k^2) / (2 * c2))
  }
  out
}

# =============================================================================
# 1. Copula families.  Each constructor returns a list with
#    cdf(u,v), pdf(u,v), logpdf(u,v), hvu(u,v), huv(u,v), r(n)
#    Parameters may be scalars or length-n vectors (e.g. covariate-dependent).
# =============================================================================

# ---- Gaussian: rho in (-1,1) ------------------------------------------------
cop_gaussian <- function(rho) {
  s <- sqrt(1 - rho^2)
  list(
    family = "gaussian", par = rho,
    cdf = function(u, v) pbivnorm_ad(qnorm(clamp01(u)), qnorm(clamp01(v)), rho),
    logpdf = function(u, v) {
      x <- qnorm(clamp01(u)); y <- qnorm(clamp01(v))
      -0.5 * log(1 - rho^2) - (rho^2 * (x^2 + y^2) - 2 * rho * x * y) / (2 * (1 - rho^2))
    },
    pdf = function(u, v) exp(cop_gaussian(rho)$logpdf(u, v)),
    hvu = function(u, v) pnorm((qnorm(clamp01(v)) - rho * qnorm(clamp01(u))) / s),
    huv = function(u, v) pnorm((qnorm(clamp01(u)) - rho * qnorm(clamp01(v))) / s),
    r = function(n) {
      z1 <- rnorm(n); z2 <- rnorm(n)
      cbind(pnorm(z1), pnorm(rho * z1 + sqrt(1 - rho^2) * z2))
    }
  )
}

# ---- Clayton: theta > 0 (lower-tail dependence) -----------------------------
cop_clayton <- function(theta) {
  list(
    family = "clayton", par = theta,
    cdf = function(u, v) {
      u <- clamp01(u); v <- clamp01(v)
      (u^-theta + v^-theta - 1)^(-1 / theta)
    },
    logpdf = function(u, v) {
      u <- clamp01(u); v <- clamp01(v)
      log1p(theta) - (1 + theta) * (log(u) + log(v)) -
        (2 + 1 / theta) * log(u^-theta + v^-theta - 1)
    },
    pdf = function(u, v) exp(cop_clayton(theta)$logpdf(u, v)),
    hvu = function(u, v) {
      u <- clamp01(u); v <- clamp01(v)
      u^(-theta - 1) * (u^-theta + v^-theta - 1)^(-1 / theta - 1)
    },
    huv = function(u, v) {
      u <- clamp01(u); v <- clamp01(v)
      v^(-theta - 1) * (u^-theta + v^-theta - 1)^(-1 / theta - 1)
    },
    r = function(n) {
      u <- runif(n); w <- runif(n)
      cbind(u, (1 + u^-theta * (w^(-theta / (1 + theta)) - 1))^(-1 / theta))
    }
  )
}

# ---- Gumbel: theta >= 1 (upper-tail dependence) -----------------------------
cop_gumbel <- function(theta) {
  list(
    family = "gumbel", par = theta,
    cdf = function(u, v) {
      u <- clamp01(u); v <- clamp01(v)
      A <- (-log(u))^theta + (-log(v))^theta
      exp(-A^(1 / theta))
    },
    logpdf = function(u, v) {
      u <- clamp01(u); v <- clamp01(v)
      lu <- -log(u); lv <- -log(v)
      A <- lu^theta + lv^theta
      s <- A^(1 / theta)
      -s - log(u) - log(v) + (theta - 1) * (log(lu) + log(lv)) +
        (1 / theta - 2) * log(A) + log(s + theta - 1)
    },
    pdf = function(u, v) exp(cop_gumbel(theta)$logpdf(u, v)),
    hvu = function(u, v) {
      u <- clamp01(u); v <- clamp01(v)
      lu <- -log(u); lv <- -log(v)
      A <- lu^theta + lv^theta
      exp(-A^(1 / theta)) * lu^(theta - 1) / u * A^(1 / theta - 1)
    },
    huv = function(u, v) {
      u <- clamp01(u); v <- clamp01(v)
      lu <- -log(u); lv <- -log(v)
      A <- lu^theta + lv^theta
      exp(-A^(1 / theta)) * lv^(theta - 1) / v * A^(1 / theta - 1)
    },
    r = function(n) {                       # Marshall-Olkin with positive stable
      al <- 1 / theta
      U <- runif(n, 0, pi); W <- rexp(n)
      V <- sin(al * U) / sin(U)^(1 / al) * (sin((1 - al) * U) / W)^((1 - al) / al)
      cbind(exp(-(rexp(n) / V)^(1 / theta)), exp(-(rexp(n) / V)^(1 / theta)))
    }
  )
}

# ---- Frank: theta != 0 (symmetric, allows negative dependence) --------------
cop_frank <- function(theta) {
  d <- exp(-theta) - 1
  list(
    family = "frank", par = theta,
    cdf = function(u, v) {
      u <- clamp01(u); v <- clamp01(v)
      -log(1 + (exp(-theta * u) - 1) * (exp(-theta * v) - 1) / d) / theta
    },
    logpdf = function(u, v) {
      u <- clamp01(u); v <- clamp01(v)
      D <- d + (exp(-theta * u) - 1) * (exp(-theta * v) - 1)
      log(-theta * d) - theta * (u + v) - 2 * log(abs(D))
    },
    pdf = function(u, v) exp(cop_frank(theta)$logpdf(u, v)),
    hvu = function(u, v) {
      u <- clamp01(u); v <- clamp01(v)
      exp(-theta * u) * (exp(-theta * v) - 1) /
        (d + (exp(-theta * u) - 1) * (exp(-theta * v) - 1))
    },
    huv = function(u, v) {
      u <- clamp01(u); v <- clamp01(v)
      exp(-theta * v) * (exp(-theta * u) - 1) /
        (d + (exp(-theta * u) - 1) * (exp(-theta * v) - 1))
    },
    r = function(n) {
      u <- runif(n); w <- runif(n)
      a <- exp(-theta * u)
      cbind(u, -log(1 + w * d / (a - w * (a - 1))) / theta)
    }
  )
}

# ---- Mixture of copulas:  C = sum_k w_k C_k ---------------------------------
# comps: list of copula objects;  w: weights (sum to 1)
cop_mix <- function(comps, w) {
  K <- length(comps)
  wsum <- function(f) function(u, v) {
    out <- w[1] * comps[[1]][[f]](u, v)
    for (k in seq_len(K)[-1]) out <- out + w[k] * comps[[k]][[f]](u, v)
    out
  }
  list(
    family = "mixture", comps = comps, w = w,
    cdf = wsum("cdf"), pdf = wsum("pdf"), hvu = wsum("hvu"), huv = wsum("huv"),
    logpdf = function(u, v) log(wsum("pdf")(u, v) + 1e-300),
    r = function(n) {
      k <- sample.int(K, n, replace = TRUE, prob = as.numeric(w))
      out <- matrix(0, n, 2)
      for (j in seq_len(K)) {
        idx <- which(k == j)
        if (length(idx)) out[idx, ] <- comps[[j]]$r(n)[idx, , drop = FALSE]
      }
      out
    }
  )
}

# mixture weights from unconstrained logits (first component is the reference)
mix_weights <- function(z) { e <- exp(c(0, z)); e / sum(e) }

# =============================================================================
# 2. Margin specifications
# =============================================================================
# d(x)      density (of the continuous part)      -- continuous / mixed
# p(x)      cdf  F(x)
# plower(x) left limit F(x-)                       -- discrete / mixed
# q(u)      quantile function (only needed for simulation)
# atoms     values carrying probability mass       -- mixed
# All functions take the full data vector x, and may close over parameter
# vectors of length(x) (e.g. mu = exp(X %*% beta)).  They must return finite
# values for every x.

margin_continuous <- function(d, p, q = NULL)
  structure(list(type = "continuous", d = d, p = p, plower = p, q = q), class = "cop_margin")

margin_discrete <- function(p, plower = NULL, q = NULL) {
  if (is.null(plower)) plower <- function(x) p(pmax(x - 1, 0)) * (x > 0)   # integer support
  structure(list(type = "discrete", d = NULL, p = p, plower = plower, q = q),
            class = "cop_margin")
}

margin_mixed <- function(d, p, plower, atoms, q = NULL)
  structure(list(type = "mixed", d = d, p = p, plower = plower, atoms = atoms, q = q),
            class = "cop_margin")

# cdf of a count distribution built by summing its pmf (AD-safe for ANY pmf,
# including ones whose cdf RTMB cannot differentiate, e.g. negative binomial).
# pmf(k) returns P(X = k), scalar or length(x).  x must be integer-valued.
cdf_from_pmf <- function(x, pmf, xmax = max(x)) {
  n <- length(x)
  tape <- get("ad_context", asNamespace("RTMB"))()   # TRUE inside MakeADFun
  res <- if (tape) RTMB::advector(numeric(n)) else numeric(n)
  cum <- 0
  for (k in 0:xmax) {
    cum <- cum + pmf(k)
    idx <- which(x == k)
    if (length(idx)) {
      v <- if (length(cum) == 1) rep(cum, length(idx)) else cum[idx]
      res[idx] <- if (tape) RTMB::advector(v) else v
    }
  }
  res
}

.is_atom <- function(m, x) switch(m$type,
  continuous = rep(0, length(x)),
  discrete   = rep(1, length(x)),
  mixed      = as.numeric(x %in% m$atoms))

.margin_parts <- function(m, x, eps) {
  atom <- .is_atom(m, x)
  b <- clamp01(m$p(x), eps)
  a <- if (any(atom == 1)) clamp01(m$plower(x), eps) else b
  a <- b * (1 - atom) + a * atom             # a == b where F is continuous
  f <- if (is.null(m$d)) rep(1, length(x)) else m$d(x)
  list(atom = atom, a = a, b = b, f = f)
}

# =============================================================================
# 3. The mixed-margin copula density (paper Eq. 2)
#    Vectorised, AD-safe, in the style of RTMBdist d-functions:
#    returns a length-n vector of (log-)densities.
#    Density is w.r.t. Lebesgue measure on continuous coordinates and counting
#    measure on atoms.
# =============================================================================
dmixedcop2 <- function(x1, x2, margin1, margin2, copula, log = FALSE, eps = 1e-10) {

  # ---- simulation hook for RTMB's obj$simulate() (x1, x2 wrapped by OBS) ----
  if (inherits(x1, "simref") || inherits(x2, "simref")) {
    if (!(inherits(x1, "simref") && inherits(x2, "simref")))
      stop("Wrap both responses in OBS() so they can be simulated jointly.")
    if (is.null(margin1$q) || is.null(margin2$q))
      stop("Margins need a quantile function q() for simulation.")
    U <- copula$r(length(x1))
    x1[] <- margin1$q(U[, 1])
    x2[] <- margin2$q(U[, 2])
    return(if (log) rep(0, length(x1)) else rep(1, length(x1)))
  }

  n  <- length(x1)
  m1 <- .margin_parts(margin1, x1, eps)
  m2 <- .margin_parts(margin2, x2, eps)
  cc <- (1 - m1$atom) * (1 - m2$atom)         # both continuous
  cd <- (1 - m1$atom) * m2$atom               # x1 continuous, x2 atom
  dc <- m1$atom * (1 - m2$atom)               # x1 atom, x2 continuous
  dd <- m1$atom * m2$atom                     # both atoms

  # continuous-continuous: log c(b1,b2) + log f1 + log f2
  ll_cc <- copula$logpdf(m1$b, m2$b) +
    log(m1$f + 1e-300) + log(m2$f + 1e-300)

  # the three branches that involve differences of h-functions / cdfs
  rest <- 0
  if (any(cd == 1))
    rest <- rest + cd * m1$f * (copula$hvu(m1$b, m2$b) - copula$hvu(m1$b, m2$a))
  if (any(dc == 1))
    rest <- rest + dc * m2$f * (copula$huv(m1$b, m2$b) - copula$huv(m1$a, m2$b))
  if (any(dd == 1))
    rest <- rest + dd * (copula$cdf(m1$b, m2$b) - copula$cdf(m1$a, m2$b) -
                         copula$cdf(m1$b, m2$a) + copula$cdf(m1$a, m2$a))

  ll <- cc * ll_cc + (1 - cc) * log(abs(rest) + 1e-300)
  if (log) ll else exp(ll)
}

# =============================================================================
# 4. Plain-R simulation (no RTMB needed)
# =============================================================================
rmixedcop2 <- function(n, margin1, margin2, copula) {
  U <- copula$r(n)
  cbind(x1 = margin1$q(U[, 1]), x2 = margin2$q(U[, 2]))
}
