## ---------------------------------------------------------------
## Simple RTMB regression, using RTMB's OWN tools for checking & uncertainty
##
##   bill_depth ~ bill_length, separate intercept + slope per species
##
## RTMB functions used:
##   OBS()               mark the response (unlocks simulate + oneStepPredict)
##   %~%                 "y is distributed as ..." shorthand for the likelihood
##   ADREPORT / REPORT   get SEs (ADREPORT) or plain values (REPORT) back out
##   sdreport + as.list  estimates and SEs, shaped like the model's own variables
##   checkConsistency    does simulation agree with the likelihood?
##   obj$simulate        simulate new datasets from the fitted model
##   oneStepPredict      quantile ("OSA") residuals for model checking
##   tmbprofile/confint  profile-likelihood confidence intervals
## ---------------------------------------------------------------
library(RTMB)
library(palmerpenguins)
library(ggplot2)
library(patchwork)

## 1. Data ---------------------------------------------------------
dat      <- na.omit(penguins[, c("bill_depth_mm", "bill_length_mm", "species")])
sp_names <- levels(dat$species)
sp_int   <- as.integer(dat$species)               # 1, 2, 3

# 50 bill lengths per species, for drawing smooth lines
grid <- do.call(rbind, lapply(1:3, function(i) {
  xi <- dat$bill_length_mm[sp_int == i]
  data.frame(sp = i, x = seq(min(xi), max(xi), length.out = 50))
}))

# 10 NEW bill lengths per species, for predictions
newp <- do.call(rbind, lapply(1:3, function(i) {
  xi <- dat$bill_length_mm[sp_int == i]
  data.frame(sp = i, x = seq(quantile(xi, 0.1), quantile(xi, 0.9), length.out = 10))
}))

data <- list(y = dat$bill_depth_mm, x = dat$bill_length_mm, sp = sp_int,
             xg = grid$x, spg = grid$sp,          # grid for lines
             xn = newp$x, spn = newp$sp)          # new points

## 2. The model ----------------------------------------------------
# The data are passed in explicitly (so we can swap in simulated data later)
nll <- function(par, data) {
  getAll(data, par, warn = FALSE)               # unpack a, b, logsigma, y, x, sp ...
  y <- OBS(y)                                   # "y is the response"
  sigma <- exp(logsigma)

  mu <- a[sp] + b[sp] * x                       # each penguin gets its species' line
  y %~% dnorm(mu, sd = sigma)                   # likelihood: y ~ Normal(mu, sigma)

  line   <- a[spg] + b[spg] * xg                # the lines on the grid
  mu_new <- a[spn] + b[spn] * xn                # the lines at the new points

  ADREPORT(line); ADREPORT(mu_new); ADREPORT(sigma)   # ask for SEs of these
  REPORT(mu); REPORT(line); REPORT(mu_new); REPORT(sigma)  # and plain values
}

cmb <- function(f, d) function(p) f(p, d)       # helper: bake the data into the function

## 3. Fit ----------------------------------------------------------
start <- list(a = rep(mean(data$y), 3), b = rep(0, 3), logsigma = log(sd(data$y)))

obj <- MakeADFun(cmb(nll, data), start, silent = TRUE)
opt <- nlminb(obj$par, obj$fn, obj$gr)
sdr <- sdreport(obj)
sdr                                              # estimates and SEs

# Estimates and SEs shaped like the original parameter list
as.list(sdr, "Est")
as.list(sdr, "Std")

## 4. Is the model code itself right? (simulation check) -----------
# Simulates 100 datasets from the model and checks the likelihood agrees
set.seed(1)
chk <- checkConsistency(obj)
chk                                              # want: "Simulation appears to be correct"

## 5. Residuals: one-step-ahead (OSA) quantile residuals -----------
# For a Gaussian model 'fullGaussian' is exact. discrete = FALSE because the
# response is continuous (the many repeated values are just rounding).
osa <- oneStepPredict(obj, method = "fullGaussian", discrete = FALSE, trace = FALSE)

fitted  <- obj$report(opt$par)$mu                # fitted values straight from the model
diag_df <- data.frame(fitted = fitted, res = osa$residual, species = dat$species)

p1 <- ggplot(diag_df, aes(fitted, res, colour = species)) +
  geom_point() + geom_hline(yintercept = 0, linetype = "dashed") +
  labs(title = "OSA residuals vs fitted", x = "Fitted", y = "OSA residual")

p2 <- ggplot(diag_df, aes(sample = res)) +
  stat_qq() + stat_qq_line(colour = "red") +
  labs(title = "Normal Q-Q", x = "Theoretical", y = "OSA residual")

p3 <- ggplot(diag_df, aes(fitted, abs(res), colour = species)) +
  geom_point() +
  geom_smooth(aes(group = 1), colour = "black", se = FALSE,
              method = "loess", formula = y ~ x) +
  labs(title = "Constant variance?", x = "Fitted", y = "|OSA residual|")

p4 <- ggplot(diag_df, aes(species, res, fill = species)) +
  geom_boxplot(show.legend = FALSE) +
  labs(title = "OSA residuals by species", x = NULL, y = "OSA residual")

(p1 + p2 + p3 + p4) + plot_layout(ncol = 2, guides = "collect")

## 6. Does simulated data look like the real data? -----------------
n_sim <- 200
set.seed(2)
sims <- replicate(n_sim, obj$simulate(opt$par)$y)   # a (penguins x n_sim) matrix

sim_df <- data.frame(y = as.vector(sims[, 1:50]),   # first 50 simulated datasets
                     sim = rep(1:50, each = nrow(sims)),
                     species = rep(dat$species, 50))

ggplot() +
  geom_density(data = sim_df, aes(y, group = sim), colour = "grey70") +
  geom_density(data = dat, aes(bill_depth_mm), linewidth = 1) +
  facet_wrap(~ species) +
  labs(x = "Bill depth (mm)", title = "Observed (black) vs simulated (grey) bill depths") +
  theme_bw()

## 7. Coefficients: Wald CI vs profile-likelihood CI ---------------
par_names <- c(paste0("intercept_", sp_names), paste0("slope_", sp_names), "log_sigma")

tab <- as.data.frame(summary(sdr, "fixed"))
tab$parameter  <- par_names
tab$wald_lower <- tab$Estimate - 1.96 * tab$`Std. Error`
tab$wald_upper <- tab$Estimate + 1.96 * tab$`Std. Error`

# tmbprofile() re-fits the model while holding one parameter at a time fixed
prof_ci <- t(sapply(seq_along(opt$par), function(i)
  as.numeric(confint(tmbprofile(obj, name = i, trace = FALSE)))))
tab$prof_lower <- prof_ci[, 1]
tab$prof_upper <- prof_ci[, 2]
print(tab[, c("parameter", "Estimate", "Std. Error", "wald_lower", "wald_upper",
              "prof_lower", "prof_upper")], digits = 3, row.names = FALSE)

# Profile a COMBINATION of parameters: do the Adelie and Chinstrap slopes differ?
# (coefficients are in the order: a1 a2 a3 b1 b2 b3 logsigma)
prof_diff <- tmbprofile(obj, name = "slope difference",
                        lincomb = c(0, 0, 0, 1, -1, 0, 0), trace = FALSE)
confint(prof_diff)                               # does the interval contain 0?
plot(prof_diff)

## 8. (a) Confidence intervals for each species' line --------------
est <- as.list(sdr, "Est", report = TRUE)        # estimates of everything we ADREPORT'ed
se  <- as.list(sdr, "Std", report = TRUE)        # ... and their standard errors

grid$species <- sp_names[grid$sp]
grid$fit   <- est$line
grid$lower <- est$line - 1.96 * se$line
grid$upper <- est$line + 1.96 * se$line

## Check by parametric bootstrap: refit the model to each simulated dataset
boot <- lapply(1:n_sim, function(i) {
  d <- data
  d$y <- sims[, i]                               # swap in simulated response
  o <- MakeADFun(cmb(nll, d), start, silent = TRUE)
  p <- nlminb(o$par, o$fn, o$gr)
  o$report(p$par)[c("line", "mu_new", "sigma")]  # REPORT'ed values at the new fit
})
boot_line  <- sapply(boot, `[[`, "line")         # 150 x n_sim
boot_new   <- sapply(boot, `[[`, "mu_new")       #  30 x n_sim
boot_sigma <- sapply(boot, `[[`, "sigma")        #  n_sim

q <- function(m, p) apply(m, 1, quantile, probs = p)
grid$boot_lower <- q(boot_line, 0.025)
grid$boot_upper <- q(boot_line, 0.975)

ggplot() +
  geom_point(data = dat, aes(bill_length_mm, bill_depth_mm, colour = species), alpha = 0.4) +
  geom_ribbon(data = grid, aes(x, ymin = lower, ymax = upper, fill = species), alpha = 0.3) +
  geom_line(data = grid, aes(x, boot_lower, colour = species), linetype = "dashed") +
  geom_line(data = grid, aes(x, boot_upper, colour = species), linetype = "dashed") +
  geom_line(data = grid, aes(x, fit, colour = species), linewidth = 1) +
  labs(x = "Bill length (mm)", y = "Bill depth (mm)",
       title = "Fitted lines with 95% confidence intervals",
       subtitle = "Ribbon = sdreport (delta method); dashed = parametric bootstrap") +
  theme_bw()

## 9. (b) Predictions at 10 new points per species -----------------
newp$species  <- sp_names[newp$sp]
newp$fit      <- est$mu_new
newp$ci_lower <- est$mu_new - 1.96 * se$mu_new   # CI for the mean (sdreport)
newp$ci_upper <- est$mu_new + 1.96 * se$mu_new

# Prediction interval for ONE new penguin: add the penguin-to-penguin scatter to
# every bootstrap line, then take quantiles
y_new <- boot_new + matrix(rnorm(length(boot_new), 0, rep(boot_sigma, each = nrow(boot_new))),
                           nrow = nrow(boot_new))
newp$pi_lower <- q(y_new, 0.025)
newp$pi_upper <- q(y_new, 0.975)

print(newp[, c("species", "x", "fit", "ci_lower", "ci_upper", "pi_lower", "pi_upper")],
      digits = 3, row.names = FALSE)

ggplot() +
  geom_point(data = dat, aes(bill_length_mm, bill_depth_mm, colour = species), alpha = 0.25) +
  geom_line(data = grid, aes(x, fit, colour = species)) +
  geom_linerange(data = newp, aes(x, ymin = pi_lower, ymax = pi_upper, colour = species),
                 alpha = 0.4) +
  geom_pointrange(data = newp, aes(x, fit, ymin = ci_lower, ymax = ci_upper, colour = species),
                  linewidth = 1.2) +
  labs(x = "Bill length (mm)", y = "Bill depth (mm)",
       title = "Predictions at 10 new bill lengths per species",
       subtitle = "Thick = 95% CI for the mean (sdreport); thin = 95% prediction interval (simulation)") +
  theme_bw()
