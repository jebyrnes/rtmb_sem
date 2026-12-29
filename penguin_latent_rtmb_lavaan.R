## ---------------------------------------------------------------
## Latent "body condition" model for penguins, fit in RTMB
##
##   body condition (eta) -> bill depth, bill length, body mass  (indicators)
##   body condition (eta) -> flipper length                      (outcome)
##
## Every species gets its own intercepts, loadings, slope and error SDs.
## Scale of eta: within each species, eta ~ Normal(mean 0, SD 1).
## (So eta is a species-specific z-score of "condition".)
## Then the comparison with lavaan at the end.
## ---------------------------------------------------------------
library(RTMB)
library(palmerpenguins)
library(ggplot2)
library(patchwork)
library(lavaan)

## 1. Data ---------------------------------------------------------
dat <- na.omit(penguins[, c("species", "bill_depth_mm", "bill_length_mm",
                            "body_mass_g", "flipper_length_mm")])
names(dat) <- c("species", "depth", "len", "mass", "flip")
dat$mass   <- dat$mass / 1000                 # kg, so all numbers are similar in size
dat        <- dat[order(dat$species), ]       # keep rows grouped by species
sp_names   <- levels(dat$species)

# Hold out 10 penguins per species to act as "new" penguins
set.seed(1)
test_rows <- unlist(lapply(sp_names, function(s) sample(which(dat$species == s), 10)))
dat_test  <- dat[test_rows, ]
dat_train <- dat[-test_rows, ]

# Training data as plain vectors
depth <- dat_train$depth;  len <- dat_train$len
mass  <- dat_train$mass;   flip <- dat_train$flip
sp    <- as.integer(dat_train$species)        # 1, 2, 3
n     <- nrow(dat_train)

# Held-out penguins (flipper length is NOT used for prediction set 2)
depth_new <- dat_test$depth;  len_new <- dat_test$len;  mass_new <- dat_test$mass
sp_new    <- as.integer(dat_test$species)

# Prediction set 1: 10 chosen body-condition values for each species
eta_grid <- rep(seq(-2, 2, length.out = 10), times = 3)
sp_grid  <- rep(1:3, each = 10)

## 2. The model ----------------------------------------------------
# Parameters (each is a vector of 3 numbers, one per species):
#   a_depth, a_len, a_mass   intercepts of the three indicators
#   l_depth, l_len, l_mass   loadings (how strongly eta drives each indicator)
#   ls_*                     log of each indicator's error SD
#   a_flip, b_flip, ls_flip  flipper length: intercept, slope on eta, log error SD
#   eta                      body condition of each penguin (the latent variable;
#                            one number per penguin, treated as a random effect)
nll <- function(par) {
  getAll(par)

  sd_depth <- exp(ls_depth); sd_len <- exp(ls_len)
  sd_mass  <- exp(ls_mass);  sd_flip <- exp(ls_flip)

  ## --- Likelihood ---------------------------------------------
  f <- -sum(dnorm(eta, 0, 1, log = TRUE))      # body condition ~ Normal(0, 1)

  # each indicator = intercept + loading * eta + noise
  f <- f - sum(dnorm(depth, a_depth[sp] + l_depth[sp] * eta, sd_depth[sp], log = TRUE))
  f <- f - sum(dnorm(len,   a_len[sp]   + l_len[sp]   * eta, sd_len[sp],   log = TRUE))
  f <- f - sum(dnorm(mass,  a_mass[sp]  + l_mass[sp]  * eta, sd_mass[sp],  log = TRUE))

  # flipper length = intercept + slope * eta + noise
  f <- f - sum(dnorm(flip,  a_flip[sp]  + b_flip[sp]  * eta, sd_flip[sp],  log = TRUE))

  ## --- Things we want standard errors for ---------------------
  ADREPORT(sd_depth); ADREPORT(sd_len); ADREPORT(sd_mass); ADREPORT(sd_flip)

  ## Prediction set 1: GIVEN a body condition, predict all 4 variables
  pred_depth <- a_depth[sp_grid] + l_depth[sp_grid] * eta_grid
  pred_len   <- a_len[sp_grid]   + l_len[sp_grid]   * eta_grid
  pred_mass  <- a_mass[sp_grid]  + l_mass[sp_grid]  * eta_grid
  pred_flip  <- a_flip[sp_grid]  + b_flip[sp_grid]  * eta_grid
  ADREPORT(pred_depth); ADREPORT(pred_len); ADREPORT(pred_mass); ADREPORT(pred_flip)

  ## Prediction set 2: GIVEN only the 3 indicators (+ species), find eta.
  # Each indicator gives a clue about eta. Clues from indicators with a big
  # loading and small noise count for more. Because everything is Normal,
  # the best guess for eta is a weighted average of the clues:
  w_depth <- (l_depth[sp_new] / sd_depth[sp_new])^2   # information from depth
  w_len   <- (l_len[sp_new]   / sd_len[sp_new])^2     # information from length
  w_mass  <- (l_mass[sp_new]  / sd_mass[sp_new])^2    # information from mass
  total   <- 1 + w_depth + w_len + w_mass             # the "1" is the prior, eta ~ N(0,1)

  eta_hat <- (l_depth[sp_new] * (depth_new - a_depth[sp_new]) / sd_depth[sp_new]^2 +
              l_len[sp_new]   * (len_new   - a_len[sp_new])   / sd_len[sp_new]^2 +
              l_mass[sp_new]  * (mass_new  - a_mass[sp_new])  / sd_mass[sp_new]^2) / total
  eta_post_sd <- sqrt(1 / total)        # how unsure we still are about eta

  # Flipper length follows from eta, plus its own noise
  flip_hat     <- a_flip[sp_new] + b_flip[sp_new] * eta_hat
  flip_post_sd <- sqrt((b_flip[sp_new] * eta_post_sd)^2 + sd_flip[sp_new]^2)
  ADREPORT(eta_hat); ADREPORT(eta_post_sd)
  ADREPORT(flip_hat); ADREPORT(flip_post_sd)

  f
}

## 3. Fit ----------------------------------------------------------
by_sp <- function(v, fun) as.numeric(tapply(v, sp, fun))   # one value per species

start <- list(
  eta = rep(0, n),
  a_depth = by_sp(depth, mean), a_len = by_sp(len, mean), a_mass = by_sp(mass, mean),
  l_depth = 0.7 * by_sp(depth, sd), l_len = 0.7 * by_sp(len, sd), l_mass = 0.7 * by_sp(mass, sd),
  ls_depth = log(0.7 * by_sp(depth, sd)), ls_len = log(0.7 * by_sp(len, sd)),
  ls_mass = log(0.7 * by_sp(mass, sd)),
  a_flip = by_sp(flip, mean), b_flip = 0.5 * by_sp(flip, sd),
  ls_flip = log(0.7 * by_sp(flip, sd))
)

# random = "eta": the latent variable is integrated out (a mixed-model trick)
obj <- MakeADFun(nll, start, random = "eta", silent = TRUE)
opt <- nlminb(obj$par, obj$fn, obj$gr, control = list(iter.max = 1000, eval.max = 1000))
opt$convergence                               # 0 = converged

sdr <- sdreport(obj)
rpt <- summary(sdr, "report")                 # everything we ADREPORT'ed

## 4. Summary of all coefficients (estimate, SE, 95% CI) -----------
fixed <- summary(sdr, "fixed")
fixed <- fixed[!grepl("^ls_", rownames(fixed)), ]                 # drop log-SDs...
coefs <- rbind(fixed, rpt[grepl("^sd_", rownames(rpt)), ])        # ...use the SDs instead

coefs <- data.frame(
  parameter = rownames(coefs),
  species   = rep(sp_names, length.out = nrow(coefs)),   # every parameter comes in 3s
  estimate  = coefs[, "Estimate"],
  se        = coefs[, "Std. Error"],
  row.names = NULL
)
coefs$lower <- coefs$estimate - 1.96 * coefs$se
coefs$upper <- coefs$estimate + 1.96 * coefs$se
print(coefs, digits = 3)

ggplot(coefs, aes(species, estimate, ymin = lower, ymax = upper, colour = species)) +
  geom_pointrange() +
  facet_wrap(~ parameter, scales = "free_y") +
  labs(x = NULL, y = "Estimate (95% CI)", title = "RTMB coefficient estimates") +
  theme_bw() + theme(axis.text.x = element_blank(), legend.position = "bottom")

## 5. Prediction set 1: given body condition -> all 4 variables -----
sd_of <- function(v) coefs$estimate[coefs$parameter == paste0("sd_", v)][sp_grid]

pred1 <- do.call(rbind, lapply(c("depth", "len", "mass", "flip"), function(v) {
  r <- rpt[rownames(rpt) == paste0("pred_", v), ]
  data.frame(variable = v, species = sp_names[sp_grid], eta = eta_grid,
             fit = r[, "Estimate"], se = r[, "Std. Error"], sd = sd_of(v))
}))
pred1$ci_lower <- pred1$fit - 1.96 * pred1$se                 # CI for the average
pred1$ci_upper <- pred1$fit + 1.96 * pred1$se
pred1$pi_lower <- pred1$fit - 1.96 * sqrt(pred1$se^2 + pred1$sd^2)   # for one new penguin
pred1$pi_upper <- pred1$fit + 1.96 * sqrt(pred1$se^2 + pred1$sd^2)
print(head(pred1, 10), digits = 3)

ggplot(pred1, aes(eta, fit)) +
  geom_ribbon(aes(ymin = pi_lower, ymax = pi_upper), alpha = 0.15) +
  geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper), alpha = 0.4, fill = "steelblue") +
  geom_line() +
  geom_point() +
  facet_grid(variable ~ species, scales = "free_y") +
  labs(x = "Body condition (latent)", y = "Predicted value",
       title = "Prediction set 1: observed variables given body condition",
       subtitle = "Dark band = 95% CI for the mean; light band = 95% prediction interval") +
  theme_bw()

## 6. Prediction set 2: indicators + species -> body condition & flipper ----
pull <- function(name) rpt[rownames(rpt) == name, ]
eta_r  <- pull("eta_hat");   eta_sd  <- pull("eta_post_sd")[, "Estimate"]
flip_r <- pull("flip_hat");  flip_sd <- pull("flip_post_sd")[, "Estimate"]

# Total uncertainty = uncertainty in the model parameters
#                   + uncertainty that remains for this individual penguin
pred2 <- data.frame(
  species   = dat_test$species,
  eta       = eta_r[, "Estimate"],
  eta_se    = sqrt(eta_r[, "Std. Error"]^2 + eta_sd^2),
  flip_pred = flip_r[, "Estimate"],
  flip_se   = sqrt(flip_r[, "Std. Error"]^2 + flip_sd^2),
  flip_obs  = dat_test$flip
)
pred2$eta_lower  <- pred2$eta - 1.96 * pred2$eta_se
pred2$eta_upper  <- pred2$eta + 1.96 * pred2$eta_se
pred2$flip_lower <- pred2$flip_pred - 1.96 * pred2$flip_se
pred2$flip_upper <- pred2$flip_pred + 1.96 * pred2$flip_se
pred2$id <- seq_len(nrow(pred2))
print(pred2, digits = 3)

# How often does the 95% interval contain the real flipper length?
mean(pred2$flip_obs >= pred2$flip_lower & pred2$flip_obs <= pred2$flip_upper)

g1 <- ggplot(pred2, aes(id, eta, ymin = eta_lower, ymax = eta_upper, colour = species)) +
  geom_pointrange() +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(x = "New penguin", y = "Estimated body condition",
       title = "Body condition from indicators only") +
  theme_bw()

g2 <- ggplot(pred2, aes(flip_obs, flip_pred, ymin = flip_lower, ymax = flip_upper,
                        colour = species)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_pointrange() +
  labs(x = "Observed flipper length (mm)", y = "Predicted flipper length (mm)",
       title = "Flipper length predicted from indicators only",
       subtitle = "Bars = 95% prediction interval; dashed = perfect prediction") +
  theme_bw()

g1 + g2 + plot_layout(guides = "collect")

## 7. The same model in lavaan -------------------------------------
# Multi-group SEM; std.lv = TRUE fixes eta's variance to 1 in each group and
# (with no equality constraints on intercepts) its mean is fixed at 0 in
# each group -- exactly the scaling we used in RTMB.
model <- '
  eta  =~ depth + len + mass     # body condition measured by 3 indicators
  flip ~ eta                     # body condition influences flipper length
'
fit <- sem(model, data = dat_train, group = "species",
           std.lv = TRUE, meanstructure = TRUE)
summary(fit)

# Tidy lavaan's coefficients to use the same names as the RTMB table
pe <- parameterEstimates(fit)
pe$species <- sp_names[pe$group]
pe <- pe[(pe$op == "=~") |
         (pe$op == "~1" & pe$lhs != "eta") |
         (pe$op == "~"  & pe$lhs == "flip") |
         (pe$op == "~~" & pe$lhs == pe$rhs & pe$lhs != "eta"), ]
pe$parameter <- ifelse(pe$op == "=~", paste0("l_", pe$rhs),
                ifelse(pe$op == "~1", paste0("a_", pe$lhs),
                ifelse(pe$op == "~",  "b_flip", paste0("sd_", pe$lhs))))
is_var <- pe$op == "~~"                         # lavaan reports variances, we report SDs
pe$se[is_var]  <- pe$se[is_var] / (2 * sqrt(pe$est[is_var]))   # delta method
pe$est[is_var] <- sqrt(pe$est[is_var])
lav_tab <- data.frame(parameter = pe$parameter, species = pe$species,
                      estimate = pe$est, se = pe$se)

cmp <- merge(coefs[, c("parameter", "species", "estimate", "se")], lav_tab,
             by = c("parameter", "species"), suffixes = c("_rtmb", "_lavaan"))
cmp$est_diff <- cmp$estimate_rtmb - cmp$estimate_lavaan
cmp$se_diff  <- cmp$se_rtmb - cmp$se_lavaan
print(cmp, digits = 3)
max(abs(cmp$est_diff))                           # should be ~ 0

c1 <- ggplot(cmp, aes(estimate_lavaan, estimate_rtmb, colour = species)) +
  geom_abline(slope = 1, intercept = 0) + geom_point(size = 2) +
  labs(title = "Estimates", x = "lavaan", y = "RTMB") + theme_bw()
c2 <- ggplot(cmp, aes(se_lavaan, se_rtmb, colour = species)) +
  geom_abline(slope = 1, intercept = 0) + geom_point(size = 2) +
  labs(title = "Standard errors", x = "lavaan", y = "RTMB") + theme_bw()
c1 + c2 + plot_layout(guides = "collect")

# Predictions in lavaan --------------------------------------------
# lavPredict() gives body-condition scores for new data. We blank out flipper
# length so only the indicators are used, as in prediction set 2. lavaan needs
# missing = "ml" to cope with the NA (estimates are identical: no missing data
# in the training set).
fit_ml <- sem(model, data = dat_train, group = "species",
              std.lv = TRUE, meanstructure = TRUE, missing = "ml")
new_na <- dat_test
new_na$flip <- NA
eta_lav <- do.call(rbind, lavPredict(fit_ml, newdata = new_na, type = "lv"))[, "eta"]

pick     <- function(nm) lav_tab$estimate[lav_tab$parameter == nm]   # 3 values, one per species
flip_lav <- pick("a_flip")[sp_new] + pick("b_flip")[sp_new] * eta_lav

pcmp <- data.frame(species = dat_test$species,
                   eta_rtmb = pred2$eta,       eta_lavaan = unname(eta_lav),
                   flip_rtmb = pred2$flip_pred, flip_lavaan = unname(flip_lav))
print(pcmp, digits = 4)

p1 <- ggplot(pcmp, aes(eta_lavaan, eta_rtmb, colour = species)) +
  geom_abline(slope = 1, intercept = 0) + geom_point(size = 2) +
  labs(title = "Body condition", x = "lavaan", y = "RTMB") + theme_bw()
p2 <- ggplot(pcmp, aes(flip_lavaan, flip_rtmb, colour = species)) +
  geom_abline(slope = 1, intercept = 0) + geom_point(size = 2) +
  labs(title = "Flipper length", x = "lavaan", y = "RTMB") + theme_bw()
p1 + p2 + plot_layout(guides = "collect")

# NOTE: lavPredict() returns point predictions only. lavaan gives no standard
# errors or intervals for them, whereas RTMB gets them for free via ADREPORT().
