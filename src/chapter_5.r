## ----echo=FALSE, message=FALSE, results='hide'--------------------------------
options(width=60)
source("libs.r")


## -----------------------------------------------------------------------------
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
hormone_data <-
  data.frame(diabetes = gl(2, 50, labels = c("T1", "T2"))) %>%
  dplyr::mutate(
    age = ifelse(diabetes == "T1", 
               rnorm(50, mean = 25, sd = 5),
               rnorm(50, mean = 60, sd = 5)),
    height = rnorm(100, mean = 180, sd = 10),
    hormone = 100 - 3.5 * (diabetes == "T2") + 
      0.1 * age + rnorm(100))

head(hormone_data, n = 2)
tail(hormone_data, n = 2)


## ----ch:RegressionAnalysis:sec:LM:hormoneExampledata, fig.cap='Simulated hormone data. The different age distributions disguise the diabetes effect.'----
ggplot(hormone_data, aes(x=age, y=hormone, color=diabetes)) +
  ylab("hormone level")	+
  geom_point()


## ----hormone_data.calc.lm-----------------------------------------------------
hormone_fit <- lm(hormone ~ diabetes + age + height, 
	data = hormone_data)
coefficients(hormone_fit)


## -----------------------------------------------------------------------------
bootLSE = function(lm_object, R){
	
  # lm_object - a model fit returned by stats::lm
  # R         - number of MC simulations
  
  
  # m is a data.frame containing Y (first column) and all 
  # necessary/used covariates
  m <- model.frame(lm_object)

  m[,1] <- fitted.values(lm_object)
  # m[,1] equals now the covariates times estimate of beta

  # Step (B) 
  res <- residuals(lm_object)
  centered_res <- res - mean(res)
  
  getCoef <- function(d, i){
    # note m[,1] directly after entering getCoef() equals
    # fitted.values(lm_object). 
    
    # Step (C)
    # here we add an iid sample of the centered residuals
    m[,1] <- m[,1] + d[i]
    
    # Step (D)
    # refitting using the same model, but the new locally 
    # modified dataset m, that exists in the scope of getCoef()
    coefficients(update(lm_object, data=m))
  }
  
  ret <- boot::boot(centered_res, getCoef, R=R)$t
  colnames(ret) <- names(coefficients(lm_object))
  ret
}
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
bootLSE(hormone_fit, R=10)


## -----------------------------------------------------------------------------
bootLSE_ci = function(lm_object, conf.level=0.95, R=999){
  
  # lm_object  - a model fit returned by stats::lm
  # conf.level - confidence level for the required interval
  # R          - number of MC simulations
  
  m <- model.frame(lm_object)
  m[,1] <- fitted.values(lm_object)
  # m[,1] equals now the covariates times estimate of beta

  res <- residuals(lm_object)
  centered_res <- res - mean(res)

  beta_est <- coefficients(lm_object)

  scaled_beta <- function(d, i){
    m[,1] <- m[,1] + d[i]
    fit <- update(lm_object, data=m)
    (beta_est - coefficients(fit)) / sqrt(diag(vcov(fit)))
  }

  boot_scaled_beta <- boot(centered_res, scaled_beta, R=R)$t

  a <- (1 - conf.level) / 2

  # calculate the quantiles for the intercept and the covariates
  # based on the boostrapped (centered and scaled) beta.
  qlu <- apply(boot_scaled_beta, 2, quantile, probs = c(a, 1 - a))
  
  # calculate the standard deviation for the covariates
  # based on the original data set.
  sigma_est <- sqrt(diag(vcov(lm_object)))
  
  # return the estimate and the confidence intervals
  # according the formula "est +/- quantile x standard deviation"
  rbind(
    lower    = beta_est - qlu[2,] * sigma_est, 
    estimate = beta_est,
    upper    = beta_est - qlu[1,] * sigma_est)
}


## ----cache=TRUE---------------------------------------------------------------
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
bootLSE_ci(hormone_fit)


## ----cache=TRUE---------------------------------------------------------------
boot_cmp_M1_M2 = function(m1_frml, m2_frml, data, R = 999){
  # M2 must be the smaller model
  
  # m1_frml - formula for model M1
  # m2_frml - formula for model M2
  # data    - data to be modeled
  # R       - number of MC simulations
  
  fit_M1 = lm(m1_frml, data = data)
  fit_M2 = lm(m2_frml, data = data)
  
  # we only need the coefficients that are in M1 an not in M2  
  names_extra_coef = setdiff(
    names(coefficients(fit_M1)),
    names(coefficients(fit_M2)))

  # Step (A)
  # coefficients, variances and the Mahalanobis distance
  # for the additional covariates of the larger model M1
  coef_m1 = coefficients(fit_M1)[names_extra_coef]
  S = vcov(fit_M1)[names_extra_coef,names_extra_coef]
  S_inv = solve(S)
  maha_dist = sqrt(t(coef_m1) %*% S_inv %*% coef_m1)[1,1]
    
  # m is a data.frame containing Y (first column) and all 
  # necessary/used covariates
  m = model.frame(fit_M1)

  # Step (B)
  # m[,1] equals covariates times estimate of beta under M2
  m[,1] = fitted.values(fit_M2)
  res = residuals(fit_M2)
  
  centered_res = res - mean(res)
  
  get_standardized_beta = function(d, i){
    # This following still belongs to Step (B)
    # here we add an iid sample of the centered residuals, i.e.
    # generating a data set under model M2
    m[,1] = m[,1] + d[i]
    
    # Step (C)
    # refitting using this new data set under model M1
    refit = update(fit_M1, data=m)
    coef_refit = coefficients(refit)[names_extra_coef]  
    S_boot = vcov(refit)[names_extra_coef,names_extra_coef]
    S_inv_boot = solve(S_boot)

    sqrt(t(coef_refit) %*% S_inv_boot %*% coef_refit)[1,1]
  }
  boot_maha_dist = boot::boot(centered_res, get_standardized_beta, 
                              R=R)

  # Step (D)
  c(pvalue = mean(boot_maha_dist$t > maha_dist))
}

set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
# checking H0: beta(height) = 0, H1: beta(height) != 0
# H0 holds true
boot_cmp_M1_M2(hormone ~ diabetes + age + height, 
               hormone ~ diabetes + age, data=hormone_data)
# checking H0; (beta(age), beta(height)) = (0,0), 
#          H1: (beta(age), beta(height)) != (0,0)
# H1 holds true
boot_cmp_M1_M2(hormone ~ diabetes + age + height, 
               hormone ~ diabetes, data=hormone_data)


## ----eval=FALSE, echo=FALSE---------------------------------------------------
# # vcov-function and calculation by hand are equal
# fit_M1 = lm(hormone ~ diabetes + age + height, data = hormone_data)
# print(vcov(fit_M1))
# 
# x = hormone_data %>%
#  dplyr::select(diabetes, age, height) %>%
#  dplyr::mutate(intercept = 1, diabetes =ifelse(diabetes=="T1", 0, 1)) %>%
#  dplyr::select(intercept, diabetes, age, height)
# mx = as.matrix(x)
# print(sum(residuals(fit_M1)^2)/(dim(x)[1]-dim(x)[2])*solve(t(mx) %*% mx))


## -----------------------------------------------------------------------------
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
gen_rents <- function(N = 100){
  data.frame(size = 35 + rexp(n = 100, rate = 1 / 100)) %>% 
  dplyr::mutate(price = 100 + 10 * size 
  + rnorm(100, mean = 0, sd = 2*size))
}
rents <- gen_rents()


## ----ch:RegressionAnalysis:sec:LCorrMod:rentData, fig.cap='Simulated rent data', echo=FALSE----
ggplot(rents, aes(x = size, y = price)) + 
	xlab("size in m^2") +
	ylab("price in Euro") +
  geom_point()


## ----ch:RegressionAnalysis:sec:LCorrMod:rentResidualResampling, fig.cap='Simulated rent data and a simple bootstrap using only the residuals.'----
fit <- lm(price ~ size, data = rents)
rents$type <- "original"
boot_rents <- rents
boot_rents$type <- "residual bootstrap"
boot_rents$price <- fitted(fit) + sample(residuals(fit))
ggplot(data=rbind(rents, boot_rents), 
       aes(y = price, x = size, col = type)) + 
       xlab("size in m^2") + 
       ylab("price in Euro") +
  geom_point() + 
  theme(legend.position = "bottom")


## -----------------------------------------------------------------------------
WB = function(lm_object){
	
  # lm_object - a model fit returned by stats::lm
  
  # Step (B) 
  res <- residuals(lm_object)

  # Step (C) 
  e = 2 * rbinom(length(res), 1, prob = 0.5) - 1
  res <- res * e
  
  # Step (D)
  # m is a data.frame containing Y (first column) and all 
  # necessary/used covariates
  m <- model.frame(lm_object)
  m[,1] <- fitted.values(lm_object) + res
  # m[,1] equals now the covariates times estimate of beta plus
  # the wild-boostrap-residual
  
  m
}


## ----ch:RegressionAnalysis:sec:LCorrMod:rent_WB_resampling, fig.cap='Simulated rent data with a data set obtained by the wild bootstrap.'----
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
fit <- lm(price ~ size, data = rents)
rents$type <- "original"
wb_rents <- 
  fit %>% 
  WB %>% 
  dplyr::mutate(type = "wild bootstrap")
ggplot(data=rbind(rents, wb_rents), 
       aes(y = price, x = size, col = type)) + 
       xlab("size in m^2") +
       ylab("price in Euro") +
  geom_point() + 
  theme(legend.position = "bottom")


## -----------------------------------------------------------------------------
model_parametric_boot <- function(model, data, B = 1000) {

  # Step A 
  # was already performed and the result is passed 
  # to this function via the parameter 'model'
  data_boot <- data

  # get the name of the dependent variable
  y_name <- all.vars(formula(model), max.names = 1)
  
  ret <- sapply(seq_len(B), function(i) {
    # Step C 	
    data_boot[[y_name]] <- simulate(model)[,1]
    
    # Step D
    m_boot <- update(model, formula. = formula(model), 
	                 data = data_boot)
    coefficients(m_boot)
  })
  ret
}


## ----cache=TRUE---------------------------------------------------------------
fit = glm(hormone ~ age + diabetes, data = hormone_data, 
          family = gaussian())
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
beta.boot = model_parametric_boot(fit, hormone_data, B = 1000)


## -----------------------------------------------------------------------------
apply(beta.boot, 1, quantile, c(0.025, 0.975)) %>% t


## -----------------------------------------------------------------------------
confint(fit)


## -----------------------------------------------------------------------------
data_preprocess <- function(dt){
  dt %>% 
    dplyr::mutate_at(
      as.factor,   # adapt the data-type of various variables
      .vars = dplyr::vars(season, yr, mnth, holiday, weekday, 
                          workingday, weathersit)) %>% 
    dplyr::mutate(
      # set humidity of 0 to missing
      hum = ifelse(hum == 0, NA, hum), 
      christmas = as.factor( 
      # one between chritmas and new year, zero otherwise
        lubridate::month(dteday) == 12 & 
          dplyr::between(lubridate::day(dteday), 24, 31))) %>% 
    dplyr::group_by(yr, mnth) %>% 
    # replace missing humidity with the
    # average for that particular year and month
    dplyr::mutate(
      hum_imp = ifelse(is.na(hum), 
                       mean(hum, na.rm = TRUE), 
                       hum)) %>% 
    dplyr::ungroup() %>% 
    # rename dependent variable to 'y'
    dplyr::rename(y = registered) %>% 
    dplyr::select(-instant, -casual, -cnt)
}

ridership <- readr::read_csv("day.csv", show_col_types=FALSE) %>%
  data_preprocess()


## ----ch:RegressionAnalysis:sec:GLM:BikeGGPairs, echo = FALSE, fig.cap="Scatterplot and correlation of normalized temperature and normalized feeling temperature. The scatterplot reveals a very unexpected point."----
ridership %>% 
  dplyr::select(temp, atemp) %>% 
  GGally::ggpairs()


## ----ch:RegressionAnalysis:sec:GLM:Ridership_vs_time, fig.cap="Ridership versus time. Colored according to the seasons. The vertical line shows the date 2012-10-29, when hurricane Sandy hits the east coast."----
ridership %>% 
  ggplot(aes(x = dteday, y = y)) + 
  geom_point(aes(color = season)) + 
  geom_vline(xintercept = lubridate::ymd("2012-10-29"))


## -----------------------------------------------------------------------------
ridership %>% 
  dplyr::filter(y == 20) %>% 
  t()


## -----------------------------------------------------------------------------
ridership <- 
  ridership %>% 
  dplyr::filter(dteday < lubridate::ymd("2012-10-29"))


## -----------------------------------------------------------------------------
frml <- y ~ temp + I(temp^2) + hum_imp + I(hum_imp^2) + 
  windspeed + yr*season + workingday + 
  weathersit + holiday + christmas


## -----------------------------------------------------------------------------
fit_poi <- glm(frml, data = ridership, family = poisson())
summary(fit_poi)


## ----linewidth=65-------------------------------------------------------------
fit_nb <- MASS::glm.nb(frml, data = ridership)
summary(fit_nb)


## ----linewidth=65-------------------------------------------------------------
fit_norm <- glm(frml, data = ridership, family = gaussian())
summary(fit_norm)


## ----linewidth=65-------------------------------------------------------------
fit_lognorm <- 
  ridership %>% 
  dplyr::mutate(y = log(y)) %>% 
  glm(frml, data = ., family = gaussian())
summary(fit_lognorm)


## ----ch:RegressionAnalysis:sec:GLM:Ridership_pois_diagnostics, echo = FALSE, fig.cap="Diagnostic plots for the Poisson-model of the ridership"----
par(mfrow = c(2,2))
plot(fit_poi)


## ----ch:RegressionAnalysis:sec:GLM:Ridership_nb_diagnostics, echo = FALSE, fig.cap="Diagnostic plots for the negativ-binomial-model of the ridership"----
par(mfrow = c(2,2))
plot(fit_nb)


## ----ch:RegressionAnalysis:sec:GLM:Ridership_norm_diagnostics, echo = FALSE, fig.cap="Diagnostic plots for the Gaussian-model of the ridership"----
par(mfrow = c(2,2))
plot(fit_norm)


## ----ch:RegressionAnalysis:sec:GLM:Ridership_lognorm_diagnostics, echo = FALSE, fig.cap="Diagnostic plots for the Gaussian-model of the log-transformed ridership"----
par(mfrow = c(2,2))
plot(fit_lognorm)


## -----------------------------------------------------------------------------
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
semiparametric_data <-
  data.frame(X = runif(400, min = 1, max = 30)) %>%
  dplyr::mutate(
    mu = 4 * exp(-X/2) - 3 * exp(-X/10),
    epsilon = rnorm(400, sd = 0.25),
    Y = mu + epsilon)

fit_sp <- minpack.lm::nlsLM(
  formula = Y ~ a * exp(X/b) + c * exp(X/d), 
  data = semiparametric_data,
  start = c(a = 4, b = -2, c = -3, d = -10),
  control = nls.control(maxiter = 1000))
fit_sp
confint(fit_sp)


## -----------------------------------------------------------------------------
rrademacher <- function(n) {
  2 * rbinom(n = n, size = 1, prob = 1/2) - 1
}

bootstrap_sp <- function(data, fit_obj) {
  # Step B
  epsilon_hat <- residuals(fit_obj)
  # Step C
  boot_epsilon <- rrademacher(length(epsilon_hat)) * epsilon_hat
  # Step D
  boot_X <- data$X
  boot_Y <- predict(fit_obj) + boot_epsilon
  # Step E
  minpack.lm::nlsLM(
    formula = boot_Y ~ a * exp( boot_X/b) + c * exp(boot_X/d),
    start = coef(fit_obj),
    control = nls.control(warnOnly = T, maxiter = 1000))
}
fit_wb <- lapply(
  1:200, 
  function(dummy) bootstrap_sp(semiparametric_data, fit_sp))

coef_wb <- sapply(fit_wb, coef) %>% 
  t() %>% 
  as.data.frame()
tail(coef_wb)


## -----------------------------------------------------------------------------
apply(coef_wb, 2, quantile, prob = c(0.025, 0.975))


## ----ch:RegressionAnalysis:sec:semiPara:rex:scatterplot_for_parameters, fig.cap='Simulated non-linear model. Matrix of plots showing the distribution of the bootstrapped parameters.', message=FALSE----
coef_wb %>% 
  GGally::ggpairs()


## -----------------------------------------------------------------------------
pred_wb <- sapply(fit_wb, predict) %>% 
  as.data.frame() %>% 
  dplyr::mutate(X = semiparametric_data$X) %>% 
  tidyr::gather(boot_model, y_pred_wb, -X)


## -----------------------------------------------------------------------------
head(pred_wb)
tail(pred_wb)


## ----ch:RegressionAnalysis:sec:semiPara:rex:scatterplot_with_models, fig.cap='Simulated non-linear model. Fitted model as solid red line and 200 boots-trapped models as solid black lines.'----
semiparametric_data %>% 
  dplyr::mutate(y_pred = predict(fit_sp))  %>%
  ggplot(aes(x = X, y = Y)) + 
  geom_point() +
  geom_line(data = pred_wb, 
            aes(x = X, y = y_pred_wb, group = boot_model), 
            alpha = 0.1) + 
  geom_line(aes(y = y_pred), color = "red") + 
  theme_minimal()


## -----------------------------------------------------------------------------
norm_ci <- function(model) {
  s <- sqrt(vcov(model)["x", "x"])
  beta_est <- model$coefficients["x"]
  q05 <- qnorm(0.05)
  q95 <- qnorm(0.95)
  dplyr::tibble(
    lower=beta_est - q95*s,
    estimate=beta_est,
    upper=beta_est - q05*s
  )
}


## -----------------------------------------------------------------------------
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
x <- (1:50)/50
Y <- x*0.5 + rnorm(n=50, sd=sqrt(4))
fit <- lm(Y~x)
# calculating the covariance structure manually
mx = matrix(c(rep(1,50), x), 50, 2)
# 50 - 2 because we estimate the intercept and beta
print(sum(residuals(fit)^2)/(50 - 2)*solve(t(mx) %*% mx))
vcov(fit)


## -----------------------------------------------------------------------------
norm_ci(model=fit)


## -----------------------------------------------------------------------------
boot_ci <- function(model) {
  dplyr::as_tibble(
    t(bootLSE_ci(model, conf.level=0.9, R=1000)[, "x"])
  )
}
boot_ci(model=fit)


## ----cache=TRUE---------------------------------------------------------------
gen_model <- function() {
  x <- (1:50)/50
  Y <- x*0.5 + rnorm(n=50, sd=sqrt(4))
  lm(Y~x)
}
dg = simTool::expand_tibble(fun="gen_model")
pg = simTool::expand_tibble(proc=c("norm_ci", "boot_ci"))
eg = simTool::eval_tibbles(
  dg,
  pg,
  replications = 100,
  post_analyze = function(res) dplyr::tibble(
    ci_len=res$upper - res$lower,
    coverage=res$lower <= 0.5 & 0.5 <= res$upper
  ),
  summary_fun=list(mean=mean)
)
eg


## -----------------------------------------------------------------------------
# note that the functions below reuse this global object 'x'
# this is in general not a good idea but we do not want
# to make the function signatures unnecessary complicated.
x <- (1:50)/50
gen_model <- function() {
  Y <- x*0.5 + rnorm(n=50, sd=sqrt(4))
  lm(Y~x)  
}


## -----------------------------------------------------------------------------
approx_beta_under_H0 <- function(lm_object) {
  res <- residuals(lm_object)
  centered_res <- res - mean(res)
  replicate(1000, {
    Y_boot <- x * 0.4 + sample(centered_res, replace = TRUE)
    coefficients(lm(Y_boot ~ x))["x"]
  })
}


## -----------------------------------------------------------------------------
p_value <- function(lm_object) {
  mean(coefficients(lm_object)["x"] <
    approx_beta_under_H0(lm_object))  
}


## ----cache=TRUE---------------------------------------------------------------
x <- (1:50)/50
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
p_values <- replicate(100, p_value(gen_model()))
library(tibble)
library(ggplot2)
ggplot(tibble::tibble(p=p_values), aes(x=p)) +
 stat_function(fun = identity) +
 stat_ecdf() +
 xlim(0, 1)


## ----cache=TRUE---------------------------------------------------------------
# again 50 points but not spread between 0 and 1
# but between 0 and 10
x <- (1:50)/5
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
p_values <- replicate(100, p_value(gen_model()))
ggplot(tibble::tibble(p=p_values), aes(x=p)) +
 stat_function(fun = identity) +
 stat_ecdf() +
 xlim(0, 1)


## -----------------------------------------------------------------------------
norm_ci <- function(model) {
  s <- sqrt(vcov(model)["x", "x"])
  beta_est <- model$coefficients["x"]
  q05 <- qnorm(0.05)
  q95 <- qnorm(0.95)
  dplyr::tibble(
    lower=beta_est - q95*s,
    estimate=beta_est,
    upper=beta_est - q05*s
  )
}

## -----------------------------------------------------------------------------
boot_ci <- function(model) {
  dplyr::as_tibble(
    t(bootLSE_ci(model, conf.level=0.9, R=1000)[, "x"])
  )
}

## ----cache=TRUE---------------------------------------------------------------
# we only need to update how the data and therefore
# the model is generated
gen_model <- function() {
  x <- (1:50)/50
  Y <- x*0.5 + x*rnorm(n=50, sd=sqrt(4))
  lm(Y~x)
}
dg = simTool::expand_tibble(fun="gen_model")
pg = simTool::expand_tibble(proc=c("norm_ci", "boot_ci"))
eg = simTool::eval_tibbles(
  dg,
  pg,
  replications = 100,
  post_analyze = function(res) dplyr::tibble(
    ci_len=res$upper - res$lower,
    coverage=res$lower <= 0.5 & 0.5 <= res$upper
  ),
  summary_fun=list(mean=mean)
)
eg


## -----------------------------------------------------------------------------
approx_beta_under_H0 <- function(lm_object) {
  res <- residuals(lm_object)
  centered_res <- res - mean(res)
  replicate(1000, {
    Y_boot <- x * 0.4 + sample(centered_res, replace = TRUE)
    coefficients(lm(Y_boot ~ x))["x"]
  })
}

## -----------------------------------------------------------------------------
p_value <- function(lm_object) {
  mean(coefficients(lm_object)["x"] <
    approx_beta_under_H0(lm_object))  
}


## ----cache=TRUE---------------------------------------------------------------
x <- (1:50)/5
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
p_values <- replicate(100, p_value(gen_model()))
library(tibble)
library(ggplot2)
ggplot(tibble::tibble(p=p_values), aes(x=p)) +
 stat_function(fun = identity) +
 stat_ecdf() +
 xlim(0, 1)


## ----<------------------------------------------------------------------------
library(tibble)
library(dplyr)
library(ggplot2)
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
N=100
gen_data <- function() {
  x <- seq(from=1, to=20, length.out=N)
  Y <- 10 + 5*x + rnorm(N)
  tibble::tibble(Y=Y, x=x)
}
reg <- function(data) {
  lm(Y~x-1, data=as.data.frame(data))
}
clb <- function(data) {
  dplyr::sample_frac(data, replace=TRUE) %>% 
    dplyr::mutate(version="classical")
}
wb <- function(data) {
  fit <- reg(data)
  tau <- 2*rbinom(n=nrow(data), size=1, prob=0.5) - 1
  res <- residuals(fit)
  res_boot <- res*tau
  beta_est_time_x <- fitted.values(fit)
  data %>% dplyr::select(x) %>% 
    dplyr::mutate(Y=beta_est_time_x + res_boot, version="wild")
}

data <- gen_data()
dplyr::bind_rows(clb(data), wb(data)) %>% 
  ggplot(aes(x=x, y=Y)) +
  geom_point() + 
  facet_grid(~version)


## -----------------------------------------------------------------------------
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
d <- dplyr::bind_rows(
  tibble::tibble(
    beta=replicate(1000, coef(reg(clb(gen_data())))),
    version="classical"
  ),
  tibble::tibble(
    beta=replicate(1000, coef(reg(wb(gen_data())))),
    version="wild"
  )
)
d %>% 
  ggplot(aes(x=beta, fill=version)) + 
  geom_density(alpha=0.2)


## ----hormone_data.calc.LSE----------------------------------------------------
x = hormone_data %>%
  dplyr::select(diabetes, age, height) %>%
  dplyr::mutate(intercept = 1, diabetes =
           ifelse(diabetes=="T1", 0, 1)
)

Y = hormone_data$hormone

calc.LSE = function(Y, x){
  x = as.matrix(x)
  Y = as.matrix(Y)
  xx.inv = solve(t(x) %*% x)
  xx.inv %*% t(x) %*% Y
}
calc.LSE(Y, x)


## -----------------------------------------------------------------------------
coefficients(lm(hormone ~ diabetes + age + height,
	data = hormone_data))


## -----------------------------------------------------------------------------
x = hormone_data %>%
  dplyr::select(diabetes, age, height) %>%
  dplyr::mutate(intercept = 1, diabetes =
           ifelse(diabetes=="T1", 0, 1)
)

Y = hormone_data$hormone

least_square_error <- function(beta) {
  res <- Y - as.matrix(x) %*% beta
  sum(res^2)
}
# starting point c(0,0,0,0) would also work.
# We are choosing a starting point that would be optimal
# if none of the covariates contribute to Y.
nlm(least_square_error, p=c(0,0,0,mean(Y)))


## -----------------------------------------------------------------------------
coefficients(lm(hormone ~ diabetes + age + height,
	data = hormone_data))

