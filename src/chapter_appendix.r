## ----echo=FALSE, message=FALSE, results='hide'--------------------------------
#require(knitr)
#suppressPackageStartupMessages(require(simTool))
options(width=60)
source("libs.r")


## ----linewidth=60-------------------------------------------------------------
rownames(installed.packages(priority = "recommended"))


## -----------------------------------------------------------------------------
library(boot)


## -----------------------------------------------------------------------------
arithMean <- function(originalSample, indexVector){
  mean(originalSample[indexVector])
}


## ----cache=TRUE---------------------------------------------------------------
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
x <- rnorm(20, mean=5, sd=2) # the original sample
print(b <- boot::boot(data=x, statistic=arithMean, R=100))


## -----------------------------------------------------------------------------
b$t0
head(as.vector(b$t))


## ----bootPlot, fig.cap="Standard plot for an object returned by \\texttt{boot()}", out.width='10cm', out.height='10cm', fig.align='center'----
plot(b)


## ----cache=TRUE---------------------------------------------------------------
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
x <- rnorm(20, mean=5, sd=2) # the original sample
n <- length(x)
m <- 100
indices <- sample.int(n=n, size=n*m, replace=TRUE)
dim(indices) <- c(m, n)
repsOfT <- sapply(1:100, function(i){
  arithMean(x, indices[i,])
})
print(all(repsOfT == b$t))


## ----linewidth=60, cache=TRUE-------------------------------------------------
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
x <- rnorm(10, mean = 3, sd = 2)

generateData <- function(originalSample, paraEstimates){
  rnorm(length(originalSample), paraEstimates[1], 
    paraEstimates[2])
}

trimmedMean <- function(x){
  mean(x, trim = 0.1)
}

# pass the estimated model parameter to the argument mle
boot::boot(data = x, statistic = trimmedMean, R = 100, 
  sim = "parametric", ran.gen=generateData, 
  mle = c(mean(x), sd(x)))


## -----------------------------------------------------------------------------
arithMean <- function(originalSample, indexVector){
  mean(originalSample[indexVector])
}


## ----linewidth=60, cache=TRUE-------------------------------------------------
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
x <- rnorm(20, mean=5, sd=2) # the original sample
b <- boot::boot(data=x, statistic=arithMean, R=999)
boot::boot.ci(b, conf=0.9, type=c("norm","basic", "perc", "bca"))


## -----------------------------------------------------------------------------
arithMean <- function(originalSample, indexVector){
  bootstrapSample = originalSample[indexVector]
  c(mean(bootstrapSample), var(bootstrapSample))  
}


## ----linewidth=60, cache=TRUE-------------------------------------------------
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
x <- rnorm(20, mean=5, sd=2) # the original sample
b <- boot::boot(data=x, statistic=arithMean, R=999)
# note b$t[,2] contains the variance estimate var(bootstrapSample) 
# from the function arithMean()
boot::boot.ci(b, conf=0.9, type="stud", 
              var.t0=var(x), var.t=b$t[,2])


## -----------------------------------------------------------------------------
print(dg <- dplyr::bind_rows(
  expand_tibble(fun = "rexp", n = c(10L, 20L), rate = 1:2),
  expand_tibble(fun = "rnorm", n = c(10L, 20L), mean = 1:2)
))


## -----------------------------------------------------------------------------
print(pg <- dplyr::bind_rows(
  expand_tibble(proc = "min"),
  expand_tibble(proc = "mean", trim = c(0.1, 0.2))
))


## -----------------------------------------------------------------------------
dg <- expand_tibble(fun = "rnorm", n = 10, mean = 1:2)
pg <- expand_tibble(proc = "min")
eg <- eval_tibbles(data_grid = dg, proc_grid = pg,
                   replications = 2)
eg


## -----------------------------------------------------------------------------
dg <- expand_tibble(fun = "runif", n = c(10, 20, 30))
pg <- expand_tibble(proc = c("min", "max"))
eval_tibbles(
  data_grid = dg, proc_grid = pg, replications = 1000,
  summary_fun = list(mean = mean)
)


## -----------------------------------------------------------------------------
eval_tibbles(
  data_grid = dg, proc_grid = pg, replications = 1000,
  summary_fun = list(mean = mean, sd = sd)
)


## -----------------------------------------------------------------------------
regData <- function(n, SD) {
  x <- seq(0, 1, length = n)
  y <- 10 + 2 * x + rnorm(n, sd = SD)
  tibble(x = x, y = y)
}
eval_tibbles(
  expand_tibble(fun = "regData", n = 5L, SD = 1:2),
  expand_tibble(proc = "lm", formula = c("y~x", "y~I(x^2)")),
  replications = 2
)


## -----------------------------------------------------------------------------
eval_tibbles(
  expand_tibble(fun = "regData", n = 5L, SD = 1:2),
  expand_tibble(proc = "lm", formula = c("y~x", "y~I(x^2)")),
  post_analyze = purrr::compose(function(mat) 
    mat["(Intercept)", "Estimate"], coef, summary.lm),
  replications = 2
)


## -----------------------------------------------------------------------------
presever_rownames <- function(mat) {
  rn <- rownames(mat)
  ret <- tibble::as_tibble(mat)
  ret$term <- rn
  ret
}

eval_tibbles(
  expand_tibble(fun = "regData", n = 5L, SD = 1:2),
  expand_tibble(proc = "lm", formula = c("y~x", "y~I(x^2)")),
  post_analyze = purrr::compose(
    presever_rownames, coef, summary, identity),
  replications = 3
)


## -----------------------------------------------------------------------------
eval_tibbles(
  expand_tibble(fun = "regData", n = 5L, SD = 1:2),
  expand_tibble(proc = "lm", 
                formula = c("y~x", "y~I(x^2)")),
  post_analyze = purrr::compose(
    presever_rownames, coef, summary, identity),
  summary_fun = list(mean = mean, sd = sd),
  group_for_summary = "term",
  replications = 3
)


## -----------------------------------------------------------------------------
dg <- expand_tibble(fun = c("rnorm"), mean = c(1,1000), 
                    sd = c(1,10), n = c(10L, 100L))
pg <- expand_tibble(proc = "quantile", probs = 0.975)
post_ana <- function(q_est, .truth){
  tibble::tibble(bias = q_est - stats::qnorm(
    0.975, mean = .truth$mean, sd = .truth$sd))
}
eval_tibbles(dg, pg, replications = 10^3,
             discard_generated_data = TRUE,
             ncpus = 2,
             post_analyze = post_ana,
             summary_fun = list(mean = mean))


## -----------------------------------------------------------------------------
dg <- dplyr::bind_rows(
  expand_tibble(fun = c("rnorm"), mean = 0, n = c(10L, 100L),
                .truth = qnorm(0.975)),
  expand_tibble(fun = c("rexp"), rate = 1, n = c(10L, 100L),
                .truth = qexp(0.975, rate = 1)),
  expand_tibble(fun = c("runif"), max = 2, n = c(10L, 100L),
                .truth = qunif(0.975, max = 2))
)
pg <- expand_tibble(proc = "quantile", probs = 0.975)
post_ana <- function(q_est, .truth){
  ret <- q_est - .truth
  names(ret) <- "bias"
  ret
}
eval_tibbles(dg, pg, replications = 10^3, 
             discard_generated_data = TRUE,
             ncpus = 2,
             post_analyze = post_ana,
             summary_fun = list(mean = mean))


## -----------------------------------------------------------------------------
dg <- dplyr::bind_rows(
  expand_tibble(
    fun = c("rnorm"), mean = 0, n = c(10L, 1000L), 
    .truth = list(function(prob) qnorm(prob, mean = 0))),
  expand_tibble(
    fun = c("rexp"), rate = 1, n = c(10L, 1000L),
    .truth = list(function(prob) qexp(prob, rate = 1))),
  expand_tibble(
    fun = c("runif"), max = 2, n = c(10L, 1000L),
    .truth = list(function(prob) qunif(prob, max = 2)))
)
bias_quantile <- function(x, prob, .truth) {
  est <- quantile(x, probs = prob)
  ret <- est - .truth[[1]](prob)
  names(ret) <- "bias"
  ret
}
pg <- expand_tibble(proc = "bias_quantile", prob = c(0.9, 0.975))
eval_tibbles(dg, pg, replications = 10^3, 
             discard_generated_data = TRUE,
             ncpus = 1,
             summary_fun = list(mean = mean))


## -----------------------------------------------------------------------------
eval_tibbles(
  data_grid = dg, proc_grid = pg, replications = 10,
  ncpus = 2, summary_fun = list(mean = mean)
)


## ----echo=FALSE, message=FALSE------------------------------------------------
# unfortunately, this was done in another child-rnw and this
# objects are not available anymore so I have to create the
# again by hand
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
ridership <- readr::read_csv("day.csv") %>% 
  data_preprocess()
  
ridership <- 
  ridership %>% 
  dplyr::filter(dteday < lubridate::ymd("2012-10-29"))

frml <- y ~ temp + I(temp^2) + hum_imp + I(hum_imp^2) +
   windspeed + yr*season + workingday +
   weathersit + holiday + christmas  
fit_lognorm <-ridership %>%
  mutate(y = log(y)) %>%
  glm(frml, data = ., family =gaussian())


## -----------------------------------------------------------------------------
library(bootGOF)
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
gof_test <- bootGOF::GOF_model(
  model = fit_lognorm, 
  data = ridership, 
  nmb_boot_samples = 100,
  simulator_type = "parametric",
  y_name = "y",
  Rn1_statistic = bootGOF::Rn1_CvM$new())
gof_test$get_pvalue()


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


## -----------------------------------------------------------------------------
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
library(minpack.lm)
fit <- minpack.lm::nlsLM(Y ~ sin(a * X),
  data = nonlinear,
  start = c(a = 0.5),
  control = nls.control(maxiter = 500))
fit


## -----------------------------------------------------------------------------
fit_and_data <- list(fit = fit, data = nonlinear)


## -----------------------------------------------------------------------------
library(R6)
my_nls_info_extractor <- R6::R6Class(
  classname = "my_nls_info_extractor",
  inherit = GOF_model_info_extractor,
  public = list(
    yhat = function(model) {
      predict(object = model$fit)
    },
    y_minus_yhat = function(model) {
      residuals(object = model$fit)
    },
    beta_x_covariates = function(model) {
      a_hat <- coef(object = model$fit)
      X <- model$data$X
      ret <- a_hat * X
      return(ret)
    }
  ))
my_info_extractor <- my_nls_info_extractor$new()


## -----------------------------------------------------------------------------
my_simulator <- GOF_sim_wild_rademacher$new(
  gof_model_info_extractor = my_info_extractor
)


## -----------------------------------------------------------------------------
my_nls_trainer <- R6::R6Class(
  classname = "GOF_nls_trainer",
  inherit = GOF_model_trainer,
  public = list(
    refit = function(model, data) {
      fit <- update(object = model$fit, data = data)
      ret <- list(fit = fit, data = data)
      return(ret)
    }))
my_trainer <- my_nls_trainer$new()


## -----------------------------------------------------------------------------
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
gof_test <- GOF_model_test$new(
  model = fit_and_data,
  data = nonlinear,
  nmb_boot_samples = 500,
  y_name = "Y",
  Rn1_statistic = Rn1_CvM$new(),
  gof_model_info_extractor = my_info_extractor,
  gof_model_resample = GOF_model_resample$new(
    gof_model_simulator = my_simulator,
    gof_model_trainer = my_trainer
  )
)
gof_test$get_pvalue()


## ----linewidth=65-------------------------------------------------------------
sessionInfo()

