## ----echo=FALSE, message=FALSE, results='hide'--------------------------------
options(width=60)
source("libs.r")


## -----------------------------------------------------------------------------
Rn1 <- function(mod, est_b_time_x) {

  # mod          - a model fit, 
  # est_b_time_x - scalar product of the covariates and
  #                estimator of beta
  
  o_idx <- order(est_b_time_x)
  ordered_res <- residuals(mod, type = "response")[o_idx]
  dplyr::tibble(est_b_time_x = est_b_time_x[o_idx], 
                res = ordered_res,
                Rn1_x = cumsum(ordered_res) / sqrt(length(o_idx)),
                ordering = o_idx)
}

CvM <- function(mod, est_b_time_x) {
  
  # mod          - a model fit, 
  # est_b_time_x - scalar product of the covariates and
  #                estimator of beta

  Wn2 <- mean(Rn1(mod, est_b_time_x)$Rn1_x^2)
  Wn2
}


## -----------------------------------------------------------------------------
gof_model_boot <- function(model, data, B = 1000) {

  # mod  - a model fit, 
  #   + residuals(mod, type = "response") must return
  #     Y - m_est(X), where is the estimator of the 
  #     regression function m
  #   + predict(model, type = "link") must return
  #     the scalar product of the covariates and
  #     estimator of beta
  #   + simulate(model) must generate generate 
  #     target/dependent variables according to
  #     the fitted model
  # data - observed data
  # B    - number of bootstrapped MEPs 
  
  # progress bar that appears if calculations will take more
  # than 1 second
  pb <- dplyr::progress_estimated(B, min_time = 1) 
  
  est_b_time_x <- predict(model, type = "link")
  # Calculate the statistic for the original MEP
  Wn2 <- CvM(model, est_b_time_x = est_b_time_x)
  
  # copy to build up the bootstrap data set
  data_boot <- data
  
  # name of the target/dependent variable
  y_name <- all.vars(formula(model), max.names = 1)
  
  # bootstrap the statistic
  Wn2_boot <- sapply(seq_len(B), function(i) {
    
    pb$tick()$print() # print progress
    
    # due to Step C only the target/dependent variable 
    # needs to be updated.
    data_boot[[y_name]] <- simulate(model)[,1]
    
    # refit the model using the bootstrapped data set
    m_boot <- update(model, formula. = formula(model), 
                     data = data_boot)
    
    # Calculate the statistic for the bootstrapped MEP
    CvM(m_boot, est_b_time_x)
  })
  ret <- list(Wn2_boot = Wn2_boot, 
              Wn2 = Wn2,
              pvalue_cvm = mean(Wn2_boot > Wn2))
  ret
}


## -----------------------------------------------------------------------------
plot_Rn1_and_residuals <- function(model, data, B) {
  # mod  - a model fit, 
  #   + residuals(mod, type = "response") must return
  #     Y - m_est(X), where is the estimator of the 
  #     regression function m
  #   + predict(model, type = "link") must return
  #     the scalar product of the covariates and
  #     estimator of beta
  #   + simulate(model) must generate generate 
  #     target/dependent variables according to
  #     the fitted model
  # data - observed data
  # B    - number of bootstrapped MEPs 
 
  y_name <- all.vars(formula(model), max.names = 1)
  est_b_time_x <- predict(model, type = "link")
  # MEP of the original model
  org_model <- Rn1(model, est_b_time_x) %>% dplyr::as_tibble()
  
  # bootstrapped MEP
  boot_model <- purrr::map_dfr(seq_len(B), function(boot_idx){
    # due to Step C only the target/dependent variable 
    # needs to be updated.
    data[[y_name]] <- simulate(model, data = data)[,1]
    
    # refit the model using the bootstrapped data set
    # and calculate the MEP
    update(model, formula. = formula(model), data = data) %>%
      Rn1(est_b_time_x = est_b_time_x) %>%
      dplyr::as_tibble() %>%
      dplyr::mutate(original = FALSE, idx = boot_idx)
  })

  # statistics for the bootstrapped models
  Wn2_boot <- boot_model %>%
    dplyr::group_by(idx) %>%
    dplyr::summarise(CvM = mean(Rn1_x^2))
  
  pvalue_cvm <- mean(Wn2_boot$CvM > mean(org_model$Rn1_x^2))
  
  plot_Rn1 <- boot_model %>%
    ggplot(aes(x = est_b_time_x, y = Rn1_x)) +
    geom_line(aes(group = idx), alpha = 0.1) +
    geom_line(data = org_model, color = "red") +
    ggtitle(paste0("p-value (CvM) = ", pvalue_cvm))
  
  plot_res <- boot_model %>%
    ggplot(aes(x = est_b_time_x, y = res)) +
    geom_point(alpha = 0.1) +
    geom_point(data = org_model, color = "red")
  
  cowplot::plot_grid(plot_Rn1, plot_res, nrow = 2)
}


## ----echo = FALSE-------------------------------------------------------------
data_preprocess <- function(dt){
  dt %>% 
    dplyr::mutate_at(
      as.factor,   # adapt the data-type of various variables
      .vars = dplyr::vars(season, yr, mnth, holiday, weekday, workingday, 
                   weathersit)) %>% 
    dplyr::mutate(
      hum = ifelse(hum == 0, NA, hum), # set humidity of 0 to missing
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


## ----linewidth=50-------------------------------------------------------------
ridership <- readr::read_csv("day.csv", show_col_types=FALSE) %>%
  data_preprocess()
  
ridership <- 
  ridership %>% 
  dplyr::filter(dteday < lubridate::ymd("2012-10-29"))


## ----ch:gof:sec:apply:ridership_Rn1_under_null, fig.cap='Estimated marked empirical process and residuals in red and the corresponding bootstrapped versions in black if the ridership data would follow a negative-binomial model.'----
frml <- y ~ temp + I(temp^2) + hum_imp + I(hum_imp^2) +
   windspeed + yr*season + workingday +
   weathersit + holiday + christmas  
fit_nb <- MASS::glm.nb(frml, data = ridership)
ridership_generated <- ridership
# generate riderships that follow a negative-binomial
# distribution according to the fitted model
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
ridership_generated$y <- simulate(fit_nb, data = data)[,1]
fit_nb_generated <- MASS::glm.nb(frml, data = ridership_generated)
plot_Rn1_and_residuals(fit_nb_generated, 
                       data = ridership_generated, B = 100)


## ----ch:gof:sec:apply:ridership_Rn1_poisson, fig.cap='Estimated marked empirical process and residuals in red and the corresponding bootstrapped versions in black for the Poisson model.'----
fit_poi <- glm(frml, data = ridership, family = poisson())
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
plot_Rn1_and_residuals(fit_poi, data = ridership, B = 100)


## -----------------------------------------------------------------------------
fit_qpoi <- glm(frml, data = ridership, family = quasipoisson())


## ----ch:gof:sec:apply:ridership_Rn1_gaussian, fig.cap='Estimated marked empirical process and residuals in red and the corresponding bootstrapped versions in black for the Gaussian model.'----
fit_norm <- glm(frml, data = ridership, family = gaussian())
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
plot_Rn1_and_residuals(fit_norm, data = ridership, B = 100)


## ----ch:gof:sec:apply:ridership_Rn1_log_gaussian, fig.cap='Estimated marked empirical process and residuals in red and the corresponding bootstrapped versions in black for the Gaussian model with log-transformed target.'----
fit_lognorm <-
 ridership %>%
 mutate(y = log(y)) %>%
 glm(frml, data = ., family = gaussian())
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
plot_Rn1_and_residuals(fit_lognorm, data = ridership, B = 100)


## ----ch:gof:sec:apply:ridership_Rn1_nb, fig.cap='Estimated marked empirical process and residuals in red and the corresponding bootstrapped versions in black for the negative-binomal model.'----
fit_nb <- MASS::glm.nb(frml, data = ridership)
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
plot_Rn1_and_residuals(fit_nb, data = ridership, B = 100)


## -----------------------------------------------------------------------------
genData <- function(N, coef_x1_square, coef_x2, coef_x3) {
  # N - sample size
  # data is generated according to 
  # normal distribution with variance one
  # and mean 
  # 10 + coef_x1_square * X1^2 + coef_x2 * X2 + coef_x3 * X3

  d <- data.frame(
    X1 = runif(N, 0, 3),
    X2 = runif(N, 1, 2),
    X3 = rbinom(N, size = 1, prob = 0.3),
    noise1 = runif(N),
    noise2 = runif(N)
  )
  lin_comb <- 10 + coef_x1_square * d$X1^2 +
    coef_x2 * d$X2 +
    coef_x3 * d$X3
  d$X3 <- as.factor(d$X3)
  d$Y <- rnorm(N, mean = lin_comb, sd = 1)
  return(d)
}
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
gaus_data <- genData(200, coef_x1_square = 1, coef_x2 = 2, 
                     coef_x3 = 3)


## ----ch:gof:sec:apply:scatter_gaus_data, message = FALSE, fig.cap="Artificial data set following the model $Y = \\beta_1 X_1^2 + \\beta_2 X_2 + \\beta_3 X_3 + \\epsilon$."----
GGally::ggpairs(gaus_data[, c("X1", "X2", "X3", "Y")])


## ----linewidth=65-------------------------------------------------------------
fit <- glm(formula = Y ~ X1 + X2 + X3 + noise1 + noise2,
    data = gaus_data, family = "gaussian")
(fit)


## ----ch:gof:sec:apply:gaus_data_M1, fig.cap="Dianostic plots for a linear model that only incorporate first degree terms for $X_1$, $X_2$, and $X_3$."----
fit <- glm(formula = Y ~ X1 + X2 + X3,
           data = gaus_data, family = "gaussian")
par(mfrow = c(2,2))
plot(fit)


## ----ch:gof:sec:apply:gaus_data_M1_reject, fig.cap="Estimated marked empirical process and residuals in red and the corresponding bootstrapped versions in black for a linear model that only incorporate first degree terms for $X_1$, $X_2$, and $X_3$."----
plot_Rn1_and_residuals(fit, gaus_data, B = 100)


## ----linewidth=65-------------------------------------------------------------
fit <- glm(formula = Y ~ X1 + X2 + X3 + I(X1^2) + I(X2^2) + 
             X1:X2 + X1:X3 + X2:X3,
           data = gaus_data, family = "gaussian")
step(fit)


## ----ch:gof:sec:apply:gaus_data_M2, fig.cap="Dianostic plots for a linear model that incorporate all terms of the true model."----
fit <- glm(formula = Y ~ I(X1^2) + X2 + X3,
           data = gaus_data, family = "gaussian")
par(mfrow = c(2,2))
plot(fit)


## ----ch:gof:sec:apply:gaus_data_M2_Rn1, fig.cap="Estimated marked empirical process and residuals in red and the corresponding bootstrapped versions in black for a linear model that incorporate all terms of the true model."----
plot_Rn1_and_residuals(fit, gaus_data, B = 100)


## -----------------------------------------------------------------------------
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
gaus_data2 <- genData(200, coef_x1_square = 1, coef_x2 = 2, 
                      coef_x3 = 6)
fit <- glm(formula = Y ~ I(X1^2) + X2, data = gaus_data2, 
           family = "gaussian")


## ----ch:gof:sec:apply:gaus_data_diagnostic_x3_missing, echo = FALSE, fig.cap="Dianostic plots for a linear model that incorporates all terms of the true model beside $X_3$."----
par(mfrow = c(2,2))
plot(fit)


## ----ch:gof:sec:apply:gaus_data_Rn1_x3_missing, fig.cap="Estimated marked empirical process and residuals in red and the corresponding bootstrapped versions in black for a linear model that incorporates all terms of the true model beside $X_3$."----
plot_Rn1_and_residuals(fit, gaus_data2, B = 100)


## -----------------------------------------------------------------------------
gof_boot <- function(data, formula_str) {
 # fits a guassian model, performs 
 # parametric GOF test and returns
 # the corresponding p-values

 # data - original data set
 # formula_str - a formula as a string
	
 frml <- as.formula(formula_str)
 m <- glm(frml, data = data, family = gaussian())

 gof <- gof_model_boot(m, data, B = 100)
 gof$pvalue_cvm
}


## ----sim_para_simple_gaus, cache=TRUE-----------------------------------------
dg <- simTool::expand_tibble(
 proc = "genData",
 N = 200,
 coef_x1_square = 1,
 coef_x2 = 2,
 coef_x3 = 6)
pg <- simTool::expand_tibble(
 fun = c("gof_boot"),
 formula_str = c("Y ~ X1 + X2 + X3",
                 "Y ~ I(X1^2) + X2")
 )

eg <- simTool::eval_tibbles(
 data_grid = dg, proc_grid = pg,
 replications = 100, ncpus = 3,
 cluster_global_objects = ls())


## ----ch:gof:sec:apply:gaus_data_gof_sim, fig.cap="Empirical cumulative distribution function of the $p-$values of  the parametric GOF test."----
eg$simulation %>%
 ggplot(aes(x = results, color = formula_str)) +
 stat_ecdf() +
 geom_abline(slope = 1, intercept = 0) +
 #facet_grid(formula_str ~ N) +
 theme(legend.position = "top")


## -----------------------------------------------------------------------------
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
gen_data <- function(N = 200, sd = 0.2)  {
  dplyr::mutate(
    data.frame(X = runif(N, min = 6, max = 14)),
    mu = sin(0.5 * X),
    epsilon = rnorm(N, sd = sd),
    Y = mu + epsilon)
}
nonlinear <- gen_data()


## ----ch:GOFforGLM:sec:GOFforSPGLM:sinscatter, message = FALSE, fig.cap='Scatter plot of artificial data following $Y = \\sin( 0.5 X ) + \\epsilon$.'----
GGally::ggpairs(nonlinear[, c("X", "Y")])


## ----ch:GOFforGLM:sec:GOFforSPGLM:quadmodel, fig.cap='Diagnostic plots of a linear model that incorporates the first two polynomial degrees, where $Y = \\sin( 0.5 X ) + \\epsilon$.'----
par(mfrow = c(2,2))
quadratic_fit <- glm(Y ~ X + I(X^2), data = nonlinear) 
plot(quadratic_fit)


## ----echo=FALSE---------------------------------------------------------------

# dont want to show the implementation already at this
# point, but need it for the inline-R-expr in the
# sentence that follows below
rrademacher <- function(n) {
  2 * rbinom(n = n, size = 1, prob = 1/2) - 1
}

gof_wb_boot <- function(model, data, B = 1000) {

  # progress bar that appears if calculations will take more
  # than 1 second
  pb <- dplyr::progress_estimated(B, min_time = 1) 
 
  if (inherits(model, "nls")) {
    est_b_time_x <- data$X * coef(model)
  } else {
    est_b_time_x <- predict(model, type = "link")
  }
  
  Wn2 <- CvM(model, est_b_time_x = est_b_time_x)
  epsilon_hat <- residuals(model)
  y_hat <- predict(model)
  
  data_boot <- data
  y_name <- all.vars(formula(model), max.names = 1)
  Wn2_boot <- sapply(seq_len(B), function(i) {
    
    pb$tick()$print() # print progress
    
    tau <- rrademacher(length(epsilon_hat))
    data_boot[[y_name]] <- y_hat + tau * epsilon_hat
    m_boot <- update(model, formula. = formula(model), 
                     data = data_boot)
    CvM(m_boot, est_b_time_x)
  })
  ret <- list(Wn2_boot = Wn2_boot, 
              Wn2 = Wn2,
              pvalue_cvm = mean(Wn2_boot > Wn2))
  ret
}


## -----------------------------------------------------------------------------
rrademacher <- function(n) {
  2 * rbinom(n = n, size = 1, prob = 1/2) - 1
}

gof_wb_boot <- function(model, data, B = 1000) {
  # mod  - a model fit (stats::glm or minpack.lm::nlsLM)
  #   + for models based on nlsLM it is assumed that
  #     the formula is of the type fun(para * X), where
  #     'para' is the parameter and 'X' is the covariate
  # data - observed data, column with name 'X'
  #        is the only covariate
  # B    - number of bootstrapped MEPs 
 
  # progress bar that appears if calculations will take more
  # than 1 second
  pb <- dplyr::progress_estimated(B, min_time = 1) 
 
  if (inherits(model, "nls")) {
    # only models of type fun(para * X) are supported
    est_b_time_x <- data$X * coef(model)
  } else {
    est_b_time_x <- predict(model, type = "response")
  }
  
  # statistics for the original model
  Wn2 <- CvM(model, est_b_time_x = est_b_time_x)
  epsilon_hat <- residuals(model)
  y_hat <- predict(model)
 
  # copy to build up the bootstrap data set
  data_boot <- data
  y_name <- all.vars(formula(model), max.names = 1)

  # statistics for the boostrap models
  Wn2_boot <- sapply(seq_len(B), function(i) {
    
    pb$tick()$print() # print progress
    
    # according to Step E only the target/dependent
    # variable needs to be updated
    tau <- rrademacher(length(epsilon_hat))
    data_boot[[y_name]] <- y_hat + tau * epsilon_hat
    
    # refit the model using the bootstrapped data set
    m_boot <- update(model, formula. = formula(model), 
                     data = data_boot)
    # statistic for the boostrapped model fit
    CvM(m_boot, est_b_time_x)
  })
  ret <- list(Wn2_boot = Wn2_boot, 
              Wn2 = Wn2,
              pvalue_cvm = mean(Wn2_boot > Wn2))
  ret
}


## ----sim_gof_nls, cache=TRUE--------------------------------------------------
gof_boot_nls <- function(data) {
 # performs a least square estimation 
 # for sin(a * X) and a 
 # semi-parametric GOF test 
 # returns the corresponding p-values

 # data - original data set
	
  fit <- minpack.lm::nlsLM(Y ~ sin(a * X), 
             data = data,
             start = c(a = 0.5),
             control = nls.control(maxiter = 500))
  gof <- gof_wb_boot(fit, data, B = 100)
  gof$pvalue_cvm
}

gof_boot_lm <- function(data, formula_str) {
 # fits a guassian model, performs 
 # semi-parametric GOF test and returns
 # the corresponding p-values

 # data - original data set
 # formula_str - a formula as a string
	
  frml <- as.formula(formula_str)
  fit <- glm(frml, data = data, family = gaussian())
  gof <- gof_wb_boot(fit, data, B = 100)
  gof$pvalue_cvm
}
dg <- simTool::expand_tibble(proc = "gen_data", N = 100, 
                             sd = 0.2)
pg <- dplyr::bind_rows(
  simTool::expand_tibble(fun = "gof_boot_nls"),
  simTool::expand_tibble(
    fun = "gof_boot_lm", 
    formula_str = c("Y ~ X + I(X^2)", 
                "Y ~ X + I(X^2) + I(X^3)",
                "Y ~ X + I(X^3) + I(X^5)" 
                ))
)
eg <- simTool::eval_tibbles(
 data_grid = dg, proc_grid = pg,
 replications = 100, ncpus = 3,
 cluster_global_objects = ls())


## ----ch:GOFforGLM:sec:GOFforSPGLM:sec:artificaldata:result_sim, message=FALSE, fig.cap='Empirical cumulative distribution function of the $p-$values of GOF test based on the wild bootstrap for the semiparametric model and of the parametric GOF test for the linear models, $Y = \\sin(0.5 X) + \\epsilon$ is conditionally normal distributed.'----
eg$simulation %>% 
  dplyr::mutate(formula_str = ifelse(is.na(formula_str), "-", 
                                     formula_str)) %>% 
  ggplot(aes(x = results)) +
  stat_ecdf(aes(linetype=fun, color=formula_str)) +
  stat_function(fun = identity) 


## ----sim_gof_para_vs_wb, echo = FALSE, cache=TRUE-----------------------------
est_b_time_x <- function(fit, rhs, data) {
  if (inherits(fit, "glm")){ 
    return(predict(fit, response = "link"))
  }
  if (inherits(fit, "nls")){
    if (rhs == "X + I(X^2)"){
      return(matrix(c(data$X, data$X^2), ncol = 2) %*% coef(model)[-1] + coef(model)[1])
    }
    if (rhs == "X + I(X^2) + I(X^3)"){
      return(matrix(c(data$X, data$X^2, data$X^3), ncol = 3) %*% coef(model)[-1] + coef(model)[1])
    }
    if (rhs == "X + I(X^3) + I(X^5)"){
      return(matrix(c(data$X, data$X^3, data$X^5), ncol = 3) %*% coef(model)[-1] + coef(model)[1])
    }
    if (rhs == "true model") {
      para <- coef(fit)
      return(para[1] + para[2] * sin(para[3] * data$X))
    }
  }
}

gof_wb_boot <- function(model, rhs, data, start, B = 1000) {
  # progress bar that appears if calculations will take more
  # than 1 second
  pb <- dplyr::progress_estimated(B, min_time = 1) 
  est_b_time_x <- est_b_time_x(fit = model, rhs = rhs, data = data)
  
  Wn2 <- CvM(model, est_b_time_x = est_b_time_x)
  epsilon_hat <- residuals(model)
  y_hat <- predict(model)
  
  data_boot <- data
  y_name <- all.vars(formula(model), max.names = 1)
  Wn2_boot <- sapply(seq_len(B), function(i) {
    pb$tick()$print() # print progress
    tau <- rrademacher(length(epsilon_hat))
    data_boot[[y_name]] <- y_hat + tau * epsilon_hat
    m_boot <- update(model, formula. = formula(model), 
                     data = data_boot,
                     start = start)
    CvM(m_boot, est_b_time_x)
  })
  ret <- list(Wn2_boot = Wn2_boot, 
              Wn2 = Wn2,
              pvalue_cvm = mean(Wn2_boot > Wn2))
  ret
}



gof_glm <- function(data, rhs) {
 frml <- as.formula(paste("Y ~", rhs))
 m <- glm(frml, data = data, family = gaussian())

 gof <- gof_model_boot(m, data, B = 100)
 gof$pvalue_cvm
}

gof_LSE <- function(data, rhs) {
  start <- NULL
  if (rhs == "true model") {
    frml <- as.formula("Y ~ identity(a + b * sin(c * X))")  # identity necessary, otherwise the b*sin becomes an interaction term.
    start <- list(a = 4, b = 2, c = 0.5)
    fit <- minpack.lm::nlsLM(frml, data = data, start = start,
                             control = nls.control(maxiter = 500))
  } else {
    frml <- as.formula(paste("Y ~", rhs))
    fit <- glm(frml, data = data, family = gaussian())
  }
  
  gof <- gof_wb_boot(fit, rhs, data, start, B = 100)
  gof$pvalue_cvm
}

gen_data <- function(N, sd)  {
  dplyr::mutate(
    data.frame(X = runif(N, min = 6, max = 14)),
    mu = 40 + 20 * sin(0.5 * X),
    epsilon = rnorm(N, sd = sd),
    Y = mu + epsilon
  )
}
dg <- simTool::expand_tibble(proc = "gen_data", N = c(10, 50), 
                             sd = 1)
pg <- dplyr::bind_rows(
  simTool::expand_tibble(
    fun = c("gof_glm", "gof_LSE"),
    rhs = c("X + I(X^2)",
                "X + I(X^2) + I(X^3)",
                "X + I(X^3) + I(X^5)"
                )),
  simTool::expand_tibble(
    fun = c("gof_LSE"), 
    rhs = c("true model"))
)
eg_para_vs_wb <- simTool::eval_tibbles(
 data_grid = dg, proc_grid = pg,
 replications = 100, ncpus = 3,
 cluster_global_objects = ls())


## ----ch:GOFforGLM:sec:GOFforSPGLM:sec:cmpparawb:result_sim_gauss, fig.cap='Empirical cumulative distribution function of the $p-$values of GOF test based on the wild bootstrap (gof\\_LSE) for the semiparametric model and of the parametric GOF test for the linear models (gof\\_glm), where $\\e(Y|X) = 40 + 20 \\sin(0.5 X)$ and $Y$ is conditionally normal distributed. Sample size of the generated data set is denoted by $N$. The right-hand side (rhs) describes which model was tested.'----
eg_para_vs_wb$simulation %>% 
  ggplot(aes(x = results)) +
  stat_ecdf(aes(linetype = fun, color = rhs)) +
  facet_grid(N~., labeller = label_both) + 
  stat_function(fun = identity, color = "black")


## ----sim_gof_para_vs_wb2, echo = FALSE, cache = TRUE--------------------------
est_b_time_x <- function(model, rhs, data) {
  if (inherits(model, "nls")){
    if (rhs == "X + I(X^2)"){
      return(matrix(c(data$X, data$X^2), ncol = 2) %*% coef(model)[-1] + coef(model)[1])
    }
    if (rhs == "X + I(X^2) + I(X^3)"){
      return(matrix(c(data$X, data$X^2, data$X^3), ncol = 3) %*% coef(model)[-1] + coef(model)[1])
    }
    if (rhs == "X + I(X^3) + I(X^5)"){
      return(matrix(c(data$X, data$X^3, data$X^5), ncol = 3) %*% coef(model)[-1] + coef(model)[1])
    }
    if (rhs == "true model") {
      para <- coef(model)
      return(para[1] + para[2] * sin(para[3] * data$X))
    }
  }
}

gof_wb_boot <- function(model, rhs, data, start, B = 1000) {
  # progress bar that appears if calculations will take more
  # than 1 second
  pb <- dplyr::progress_estimated(B, min_time = 1) 
  est_b_time_x <- est_b_time_x(model = model, rhs = rhs, data = data)  
  
  
  Wn2 <- CvM(model, est_b_time_x = est_b_time_x)
  epsilon_hat <- residuals(model)
  y_hat <- predict(model)
  
  data_boot <- data
  y_name <- all.vars(formula(model), max.names = 1)
  Wn2_boot <- sapply(seq_len(B), function(i) {
    
    pb$tick()$print() # print progress
    
    tau <- rrademacher(length(epsilon_hat))
    data_boot[[y_name]] <- y_hat + tau * epsilon_hat
    m_boot <- update(model, formula. = formula(model), 
                     data = data_boot,
                     start = start,
                     control = nls.control(maxiter = 500))
    CvM(m_boot, est_b_time_x)
  })
  ret <- list(Wn2_boot = Wn2_boot, 
              Wn2 = Wn2,
              pvalue_cvm = mean(Wn2_boot > Wn2))
  ret
}

gof_glm <- function(data, rhs) {
 frml <- as.formula(paste("Y ~", rhs))
 m <- glm(frml, data = data, family = poisson())

 gof <- gof_model_boot(m, data, B = 100)
 gof$pvalue_cvm
}

gof_LSE <- function(data, rhs) {
  if (rhs == "X + I(X^2)") {
    frml <- "Y ~ identity(a + b * X + c * X^2)"  
  } else if (rhs == "X + I(X^2) + I(X^3)") {
    frml <- "Y ~ identity(a + b * X + c * X^2 + d * X^3)"  
  } else if (rhs == "X + I(X^3) + I(X^5)") {
    frml <- "Y ~ identity(a + b * X + c * X^3 + d * X^5)"  
  } else if (rhs == "true model") {
    frml <- paste("Y ~", rhs)
  }

  if (rhs != "true model") {
    poifrml <- as.formula(paste("Y ~ ", rhs))
    
    poifit <- glm(poifrml, data = data, family = poisson())
    start <- as.list(coef(poifit))
    #  start <- as.list(rep(0, length(coef(poifit))))
    names(start) <- letters[1:length(start)]
  } else {
    frml = "Y ~ identity(a + b * sin(c * X))"
    start = list(a = 40, b = 20, c = 0.5)
    #poifit <- glm(Y~X, data = data, family = poisson())
  }
  frml <- as.formula(frml)
  fit <- minpack.lm::nlsLM(
    frml, data = data, 
    start = start,
    control = nls.control(maxiter = 500))
  gof <- gof_wb_boot(fit, rhs, data, start, B = 100)
  gof$pvalue_cvm
}
gen_data <- function(N)  {
  dplyr::mutate(
    data.frame(X = runif(N, min = 6, max = 14)),
    mu = 40 + 20 * sin(0.5 * X),
    Y = rpois(N, lambda = mu)
  )
}

dg <- simTool::expand_tibble(proc = "gen_data", N = c(10, 50))
pg <- dplyr::bind_rows(
  simTool::expand_tibble(
    fun = c("gof_glm", "gof_LSE"),
    rhs = c("X + I(X^2)", 
                "X + I(X^2) + I(X^3)",
                "X + I(X^3) + I(X^5)" 
                )),
    simTool::expand_tibble(
      fun = "gof_LSE",
      rhs = "true model"
    )
)
eg_para_vs_wb2 <- simTool::eval_tibbles(
 data_grid = dg, proc_grid = pg,
 replications = 100, ncpus = 3,
 cluster_global_objects = ls())


## ----ch:GOFforGLM:sec:GOFforSPGLM:sec:cmpparawb:result_sim_poi, fig.cap='Empirical cumulative distribution function of the $p-$values of GOF test based on the wild bootstrap (gof\\_LSE) for the semiparametric model and of the parametric GOF test for the linear models (gof\\_glm), where $\\e(Y|X) = 40 + 20 \\sin(0.5 X)$ and $Y$ is conditionally Poisson distributed. Sample size of the generated data set is denoted by $N$. The right-hand side (rhs) describes which model was tested.'----
eg_para_vs_wb2$simulation %>% 
  ggplot(aes(x = results)) +
  stat_ecdf(aes(linetype = fun, color = rhs)) +
  facet_grid(N~., labeller = label_both) + 
  stat_function(fun = identity, color = "black") 


## -----------------------------------------------------------------------------
KS <- function(mod, est_b_time_x) {
  
  # mod          - a model fit, 
  # est_b_time_x - scalar product of the covariates and
  #                estimator of beta

  Dn <- max(abs(Rn1(mod, est_b_time_x)$Rn1_x))
  Dn
}


## -----------------------------------------------------------------------------
gof_model_boot <- function(model, data, B = 1000) {

  # mod  - a model fit, 
  #   + residuals(mod, type = "response") must return
  #     Y - m_est(X), where is the estimator of the 
  #     regression function m
  #   + predict(model, type = "link") must return
  #     the scalar product of the covariates and
  #     estimator of beta
  #   + simulate(model) must generate generate 
  #     target/dependent variables according to
  #     the fitted model
  # data - observed data
  # B    - number of bootstrapped MEPs 
  
  # progress bar that appears if calculations will take more
  # than 1 second
  pb <- dplyr::progress_estimated(B, min_time = 1) 
  
  est_b_time_x <- predict(model, type = "link")
  # Calculate the statistic for the original MEP
  Wn2 <- CvM(model, est_b_time_x = est_b_time_x)
  Dn <- KS(model, est_b_time_x = est_b_time_x)
  
  # copy to build up the bootstrap data set
  data_boot <- data
  
  # name of the target/dependent variable
  y_name <- all.vars(formula(model), max.names = 1)
  
  # bootstrap the statistic
  stat_boot <- sapply(seq_len(B), function(i) {
    
    pb$tick()$print() # print progress
    
    # due to Step C only the target/dependent variable 
    # needs to be updated.
    data_boot[[y_name]] <- simulate(model)[,1]
    
    # refit the model using the bootstrapped data set
    m_boot <- update(model, formula. = formula(model), 
                     data = data_boot)
    
    # Calculate the statistic for the bootstrapped MEP
    c(Wn2=CvM(m_boot, est_b_time_x), Dn=KS(m_boot, est_b_time_x))
  })
  ret <- tibble::tibble(
    pvalue_cvm = mean(stat_boot["Wn2",] > Wn2),
    pvalue_ks = mean(stat_boot["Dn",]> Dn)
  )
  ret
}


## ----ch:GOF:solution:Performance_CvM_vs_KS:sim, cache=TRUE--------------------
gen_data <- function(N)  {
  dplyr::mutate(
    data.frame(X = runif(N, min = 6, max = 14)),
    mu = 40 + 20 * sin(0.5 * X),
    Y = rpois(N, lambda = mu)
  )
}
gof_glm <- function(data, rhs) {
 frml <- as.formula(paste("Y ~", rhs))
 m <- glm(frml, data = data, family = poisson())

 ret <- gof_model_boot(m, data, B = 100)
 ret
}
dg <- simTool::expand_tibble(proc = "gen_data", N = 50)
pg <-simTool::expand_tibble(
    fun = c("gof_glm"),
    rhs = c("X + I(X^2)", 
                "X + I(X^2) + I(X^3)",
                "X + I(X^3) + I(X^5)" 
                ))
eg_cvm_vs_ks <- simTool::eval_tibbles(
 data_grid = dg, proc_grid = pg,
 replications = 200, ncpus = 3,
 cluster_global_objects = c(
   "Rn1", "CvM", "KS",
   "gof_glm", "gen_data", "gof_model_boot"
   ))


## ----ch:GOF:solution:Performance_CvM_vs_KS:pvalues, fig.cap='Ecdf of $p-$values of the GOF test for GLM models based on the KS and CvM statistics, where $\\e(Y|X) = 40 + 20 \\sin(0.5 X)$ and $Y$ is conditionally Poisson distributed.', out.height='8cm', out.width='8cm', fig.pos='', fig.align='center'----
eg_cvm_vs_ks$simulation %>% 
  tidyr::pivot_longer(cols=c("pvalue_cvm", "pvalue_ks")) %>% 
  ggplot(aes(x = value)) +
  stat_ecdf(aes(linetype = name, color = rhs)) +
  stat_function(fun = identity, color = "black")

## ----ch:GOF:solution:Scatter_CvM_vs_KS:pvalues, fig.cap='Scatterplot of $p-$values of the GOF test for GLM models based on the KS and CvM statistics. The data follows a conditional Poisson distribution with $\\e(Y|X) = 40 + 20 \\sin(0.5 X)$. Axes are restricted to the area of interest; the black identity line is provided for reference.', out.height='8cm', out.width='8cm', fig.pos='', fig.align='center', warning=FALSE----
eg_cvm_vs_ks$simulation %>%
  dplyr::filter(rhs=="X + I(X^2)") %>%
  ggplot(aes(x = pvalue_cvm, y=pvalue_ks)) +
  geom_point(aes(color = rhs)) +
  xlim(c(0,0.25)) +
  ylim(c(0,0.4)) +
  stat_function(fun = identity, color = "black")

