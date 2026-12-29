## ---------------------------------------------------------------
## Simple RTMB example: bill_depth ~ bill_length * species
## Each species gets its own intercept and its own slope.
## ---------------------------------------------------------------
library(RTMB)
library(palmerpenguins)
library(ggplot2)
library(patchwork)

## 1. Data ---------------------------------------------------------
dat <- na.omit(penguins[, c("bill_depth_mm", "bill_length_mm", "species")])

y  <- dat$bill_depth_mm            # response
x  <- dat$bill_length_mm           # predictor
sp <- as.integer(dat$species)      # species as 1, 2, 3 (Adelie, Chinstrap, Gentoo)

## 2. The model ----------------------------------------------------
# a[1:3] = intercept for each species
# b[1:3] = slope for each species
# sigma  = standard deviation of the errors (stored on the log scale
#          so it can never go negative)
nll <- function(par) {
  getAll(par)                          # unpack a, b, logsigma
  mu    <- a[sp] + b[sp] * x           # each penguin gets ITS species' line
  sigma <- exp(logsigma)
  -sum(dnorm(y, mean = mu, sd = sigma, log = TRUE))   # negative log-likelihood
}

## 3. Fit ----------------------------------------------------------
start <- list(a = rep(mean(y), 3),     # starting guesses
              b = rep(0, 3),
              logsigma = log(sd(y)))

obj <- MakeADFun(nll, start, silent = TRUE)
opt <- nlminb(obj$par, obj$fn, obj$gr)

est       <- obj$env$parList(opt$par)  # estimates as a tidy list
a_hat     <- est$a
b_hat     <- est$b
sigma_hat <- exp(est$logsigma)

names(a_hat) <- names(b_hat) <- levels(dat$species)
a_hat; b_hat; sigma_hat

## 4. Residuals ----------------------------------------------------
fitted <- a_hat[sp] + b_hat[sp] * x
res    <- (y - fitted) / sigma_hat     # standardised residuals

diag_df <- data.frame(fitted, res, species = dat$species)

## 5. Checking assumptions ----------------------------------------
# (a) Residuals vs fitted: want a random cloud around 0 (no curve)
p1 <- ggplot(diag_df, aes(fitted, res, colour = species)) +
  geom_point() +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(title = "Residuals vs fitted", x = "Fitted", y = "Residual")

# (b) Q-Q plot: want points on the line (errors are normal)
p2 <- ggplot(diag_df, aes(sample = res)) +
  stat_qq() +
  stat_qq_line(colour = "red") +
  labs(title = "Normal Q-Q", x = "Theoretical", y = "Sample")

# (c) Spread vs fitted: want a flat trend (constant variance)
p3 <- ggplot(diag_df, aes(fitted, abs(res), colour = species)) +
  geom_point() +
  geom_smooth(aes(group = 1), colour = "black", se = FALSE,
              method = "loess", formula = y ~ x) +
  labs(title = "Constant variance?", x = "Fitted", y = "|Residual|")

# (d) Residuals by species: want similar spread in each group
p4 <- ggplot(diag_df, aes(species, res, fill = species)) +
  geom_boxplot(show.legend = FALSE) +
  labs(title = "Residuals by species", x = NULL, y = "Residual")

(p1 + p2 + p3 + p4) + plot_layout(ncol = 2, guides = "collect")

## 6. Plot the fitted lines on the data ----------------------------
dat$fitted <- fitted

ggplot(dat, aes(bill_length_mm, bill_depth_mm, colour = species)) +
  geom_point(alpha = 0.6) +
  geom_line(aes(y = fitted), linewidth = 1) +
  labs(x = "Bill length (mm)", y = "Bill depth (mm)",
       title = "Separate line for each species") +
  theme_bw()

## Optional check: same lines from lm()
# lm(bill_depth_mm ~ 0 + species + species:bill_length_mm, data = dat)
