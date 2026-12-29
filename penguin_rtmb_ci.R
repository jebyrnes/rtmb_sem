## ---------------------------------------------------------------
## Simple RTMB example, now with confidence intervals
## bill_depth ~ bill_length, separate intercept + slope per species
## ---------------------------------------------------------------
library(RTMB)
library(palmerpenguins)
library(ggplot2)

## 1. Data ---------------------------------------------------------
dat <- na.omit(penguins[, c("bill_depth_mm", "bill_length_mm", "species")])

y        <- dat$bill_depth_mm
x        <- dat$bill_length_mm
sp       <- as.integer(dat$species)      # 1, 2, 3
sp_names <- levels(dat$species)

# (a) A grid of 50 bill lengths per species (for drawing smooth lines)
gdat <- do.call(rbind, lapply(1:3, function(i) {
  xi <- x[sp == i]
  data.frame(sp = i, x = seq(min(xi), max(xi), length.out = 50))
}))

# (b) 10 NEW bill lengths per species (we want predictions here)
ndat <- do.call(rbind, lapply(1:3, function(i) {
  xi <- x[sp == i]
  data.frame(sp = i,
             x = seq(quantile(xi, 0.1), quantile(xi, 0.9), length.out = 10))
}))

## 2. The model ----------------------------------------------------
# Anything we pass to ADREPORT() gets a standard error from sdreport().
nll <- function(par) {
  getAll(par)                              # unpack a, b, logsigma
  sigma <- exp(logsigma)

  mu <- a[sp] + b[sp] * x                  # the model for the real data

  line   <- a[gdat$sp] + b[gdat$sp] * gdat$x   # same line, on the grid
  mu_new <- a[ndat$sp] + b[ndat$sp] * ndat$x   # same line, at the new points
  ADREPORT(line)
  ADREPORT(mu_new)
  ADREPORT(sigma)

  -sum(dnorm(y, mean = mu, sd = sigma, log = TRUE))
}

## 3. Fit ----------------------------------------------------------
start <- list(a = rep(mean(y), 3), b = rep(0, 3), logsigma = log(sd(y)))
obj <- MakeADFun(nll, start, silent = TRUE)
opt <- nlminb(obj$par, obj$fn, obj$gr)

sdr <- sdreport(obj)                       # estimates + standard errors
rpt <- summary(sdr, "report")              # everything we ADREPORT'ed
rpt[rownames(rpt) == "sigma", ]            # residual SD and its SE

## 4. (a) Confidence interval for each species' line ---------------
# A 95% CI is estimate +/- 1.96 standard errors.
gdat$fit   <- rpt[rownames(rpt) == "line", "Estimate"]
gdat$se    <- rpt[rownames(rpt) == "line", "Std. Error"]
gdat$lower <- gdat$fit - 1.96 * gdat$se
gdat$upper <- gdat$fit + 1.96 * gdat$se
gdat$species <- sp_names[gdat$sp]

ggplot() +
  geom_point(data = dat, aes(bill_length_mm, bill_depth_mm, colour = species),
             alpha = 0.5) +
  geom_ribbon(data = gdat, aes(x, ymin = lower, ymax = upper, fill = species),
              alpha = 0.3) +
  geom_line(data = gdat, aes(x, fit, colour = species), linewidth = 1) +
  labs(x = "Bill length (mm)", y = "Bill depth (mm)",
       title = "Fitted lines with 95% confidence intervals") +
  theme_bw()

## 5. (b) Predictions at 10 new points per species -----------------
sigma_hat <- rpt["sigma", "Estimate"]

ndat$fit   <- rpt[rownames(rpt) == "mu_new", "Estimate"]
ndat$se    <- rpt[rownames(rpt) == "mu_new", "Std. Error"]
ndat$species <- sp_names[ndat$sp]

# CI: where is the TRUE AVERAGE depth for penguins with this bill length?
ndat$ci_lower <- ndat$fit - 1.96 * ndat$se
ndat$ci_upper <- ndat$fit + 1.96 * ndat$se

# Prediction interval: where will a SINGLE NEW penguin fall?
# (uncertainty in the line + the penguin-to-penguin scatter sigma)
pred_se <- sqrt(ndat$se^2 + sigma_hat^2)
ndat$pi_lower <- ndat$fit - 1.96 * pred_se
ndat$pi_upper <- ndat$fit + 1.96 * pred_se

print(ndat[, c("species", "x", "fit", "se", "ci_lower", "ci_upper",
               "pi_lower", "pi_upper")], digits = 3)

ggplot() +
  geom_point(data = dat, aes(bill_length_mm, bill_depth_mm, colour = species),
             alpha = 0.25) +
  geom_line(data = gdat, aes(x, fit, colour = species)) +
  geom_linerange(data = ndat, aes(x, ymin = pi_lower, ymax = pi_upper,
                                  colour = species), alpha = 0.4) +
  geom_pointrange(data = ndat, aes(x, fit, ymin = ci_lower, ymax = ci_upper,
                                   colour = species), linewidth = 1.2) +
  labs(x = "Bill length (mm)", y = "Bill depth (mm)",
       title = "Predictions at 10 new bill lengths per species",
       subtitle = "Thick bars = 95% CI for the mean; thin bars = 95% prediction interval") +
  theme_bw()
