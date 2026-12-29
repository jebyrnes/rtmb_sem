library(lavaan)
library(piecewiseSEM)

keeley$rich_s <- keeley$rich/10

m1 <- "
rich_s ~ cover
cover ~ firesev
"

m2 <-"
rich_s ~ cover
cover ~ firesev
cover ~~ rich_s
"

m3 <-"
rich_s ~ cover + firesev
cover ~ firesev
"

f1 <- sem(m1, data = keeley)
f2 <- sem(m2, data = keeley)
f3 <- sem(m3, data = keeley)

coef(f1)
coef(f2)
coef(f3)

plot(rich_s ~ abiotic, data = keeley)

library(RTMB)


keeley_mod_nocorr <- function(data, params){
  # let's goooooooo!
  getAll(data, params)
  
  # Setup for SEM separating endogenous variables out
  rich <- OBS(rich)
  cover_obs <- cover
  cover <- OBS(cover)
 
  
  # cover predictors
  cover_sigma <- exp(log_cover_sigma)
  cover_hat <- firesev_cover * firesev + cover_int
  cover %~% dnorm(cover_hat, cover_sigma)
  
  # predictors of richness
  # GLM with a log link 
  rich_sigma <- exp(log_rich_sigma)
  rich_hat <- cover_rich * cover_obs + rich_int
  rich %~% dnorm(rich_hat, rich_sigma)
  
}

keeley_mod_corr <- function(data, params){
  # let's goooooooo!
  getAll(data, params)
  
  # Setup for SEM separating endogenous variables out
  rich <- OBS(rich)
  cover_obs <- cover
  cover <- OBS(cover)
  rho   <- tanh(atanh_rho)
  
  # cover predictors
  cover_sigma <- exp(log_cover_sigma)
  cover_hat <- firesev_cover * firesev + cover_int

  # predictors of richness
  rich_sigma <- exp(log_rich_sigma)
  rich_hat <- cover_rich * cover_obs + rich_int

  Smat <- diag(2)
  diag(Smat) <- c(rich_sigma^2, cover_sigma^2)
  Smat[1,2] <- Smat[2,1] <- rho * rich_sigma*cover_sigma
  
  # centered at 0
  cbind(rich - rich_hat, cover - cover_hat) %~% 
    dmvnorm(Sigma = Smat)
}

keeley_params <- list(
  cover_rich = 1,
  rich_int = 1,
  
  firesev_cover = 1,
  cover_int = 1,
  
  log_cover_sigma = log(sd(keeley$cover)),
  log_rich_sigma = log(sd(keeley$rich)),
  atanh_rho = 0
  
)

cmb <- function(f, d) function(p) f(p, d)

# RTMB object
keeley_fit_corr <- cmb(keeley_mod_corr, keeley) |>
  MakeADFun(keeley_params,
            silent = TRUE)

keeley_fit_nocorr <- cmb(keeley_mod_nocorr, keeley) |>
  MakeADFun(keeley_params[names(keeley_params)!="atanh_rho"],
            silent = TRUE)

#optimize
keeley_opt_corr <- with(keeley_fit_corr,
                   nlminb(par, fn, gr))

keeley_opt_nocorr <- with(keeley_fit_nocorr,
                       nlminb(par, fn, gr))

sdreport(keeley_fit_corr)
sdreport(keeley_fit_nocorr)


## Copula
keeley_mod_cop <- function(data, params){
  # let's goooooooo!
  getAll(data, params)
  
  # Setup for SEM separating endogenous variables out
  rich <- OBS(rich)
  cover_obs <- cover
  cover <- OBS(cover)
  rho   <- tanh(atanh_rho)
  
  # cover predictors
  cover_sigma <- exp(log_cover_sigma)
  cover_hat <- firesev_cover * firesev + cover_int
  
  # predictors of richness
  rich_sigma <- exp(log_rich_sigma)
  rich_hat <- cover_rich * cover_obs + rich_int
  
  # likelihood with gaussian copula
  cover_p <- pnorm(cover - cover_hat, 0, cover_sigma)
  rich_p <- pnorm(rich - rich_hat, 0, rich_sigma)

  cover_d <- dnorm(cover - cover_hat, 0, cover_sigma, log = TRUE)
  rich_d <- dnorm(rich - rich_hat, 0, rich_sigma, log = TRUE)
  
 -sum(dcopula(cover_d, rich_d, cover_p, rich_p, copula = cgaussian(rho), log = TRUE))
}

keeley_fit_cop <- cmb(keeley_mod_cop, keeley) |>
  MakeADFun(keeley_params,
            silent = TRUE)

keeley_opt_cop <- with(keeley_fit_cop,
                        nlminb(par, fn, gr))

sdreport(keeley_fit_cop)
