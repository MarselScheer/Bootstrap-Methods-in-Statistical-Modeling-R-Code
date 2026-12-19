## ----echo=FALSE, message=FALSE, results='hide'--------------------------------
options(width=60)
source("libs.r")


## ----MC.conf.int.for.E--------------------------------------------------------
step.B1 <- function(x, m = 1000){
  # x - observed data
  # m - number of MC replications
  
  # Realize step (B1)
  # generates m classical bootstrap data sets
  # calculates the standardized statistic and returns
  # them as a vector
  
  n <- length(x)
  mean.observed.x <- mean(x)
  
  # studentize x.boot according to step (B1)
  studentize <- function(x.boot){
    sqrt(n) * (mean(x.boot) - mean.observed.x) / sd(x.boot)
  }
  
  # step (B1)
  replicate(m, {
    x.boot <- sample(x, n, replace=TRUE)
    studentize(x.boot)
  })
}

ci <- function(x, conf.level){
  # x - observed data
  # conf.level - confidence level
  # returns left and right bound of the confidence interval 
  # as a vector
  
  alpha  <- 1 - conf.level
  t.boot <- step.B1(x, m=999)
  
  # quantiles based on the MC simulation, see step (B) and (B2)
  ql.boot <- quantile(t.boot, alpha / 2)
  qr.boot <- quantile(t.boot, 1 - alpha / 2)
  
  n <- length(x)
  mean.observed.x <- mean(x)
  sd.observed.x   <- sd(x) 
  
  # calculations according to step (C)
  left  <- mean.observed.x - qr.boot * sd.observed.x / sqrt(n)
  right <- mean.observed.x - ql.boot * sd.observed.x / sqrt(n)
  
  ret <- c(left, right)
  names(ret) <- c("lower", "upper")
  ret
}

set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion") 
#x is a vector with the observed data
x <- rnorm(20, mean = 5, sd = 2)
ci(x = x, conf.level = 0.90)


## ----bootpackage.ci-----------------------------------------------------------
bootstrap.ci <- function(x, conf.level, R){
  # x - observed data
  # conf.level - confidence level
  # R number of MC simulations
  
  # calculate mean and variance for the bootstrapped sample
  mean_and_var <- function(d, i){
    # d - observed data
    # i - boot::boot tells us which indices to be used to 
    #     obtain the resampling version of the observed data
    
    d_boot <- d[i]
    c(mean_boot <- mean(d_boot), variance_boot = var(d_boot))
  }
  
  # resampled mean and variance
  b <- boot::boot(x, mean_and_var, R = R)
 
  # type = "stud" stands for studentized statistics
  ret <- boot::boot.ci(b, conf = conf.level, type = "stud", 
                      # var.t0 - variance of the observed data
                      var.t0 = var(x), 
                      # var.t - variances for every 
                      #         resampled data sets
                      var.t = b$t[,2])$student[4:5]
  
  names(ret) <- c("lower", "upper")
  ret
}

## ----cache=TRUE---------------------------------------------------------------
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
bootstrap.ci(rnorm(20, mean=5, sd=2), conf.level=0.9, R=999)


## ----warning=FALSE------------------------------------------------------------
normal.ci <- function(x, conf.level){
  # x - observed data
  # conf.level - confidence level
  
  # calculate confidence interval based on the
  # central limit theorem 
  
  mean_observed_x <- mean(x)
  sd_observed_x   <- sd(x)
  n <- length(x)
  q <- qnorm((1-conf.level)/2)
  
  c(lower = mean_observed_x + q * sd_observed_x / sqrt(n), 
    upper = mean_observed_x - q * sd_observed_x / sqrt(n))
}

# data will be generated using the uniform distribution
# and the exponential distribution
dg <- bind_rows(
  simTool::expand_tibble(fun = "runif", n = 10, max = 6),
  simTool::expand_tibble(fun = "rexp",  n = 10, rate = 0.1)) %>% 
  as.data.frame

# 80% and 90% confidence intervals will be calculated by using
# the function boostrap.ci() and normal.ci()
pg <- bind_rows(
  simTool::expand_tibble(proc = "bootstrap.ci", 
                      conf.level = c(0.8, 0.9), R = 999),
  simTool::expand_tibble(proc = "normal.ci", 
                      conf.level = c(0.8, 0.9))) %>% 
  as.data.frame


## ----cache=TRUE, warning=FALSE------------------------------------------------
# create data sets according to data.frame dg
# calculate confidence intervals according to data.frame pg
# do this 1000 times on 4 cpus on the local machine
eg <- simTool::eval_tibbles(dg, pg, replications = 1000, 
                         ncpus = 4,
                         cluster_seed = rep(123456, 6),
                         discard_generated_data = TRUE,
                         simplify = FALSE,
                         # convert the resulting vectors
                         # to a tibble
                         post_analyze = tibble::enframe)

results <- eg$simulation %>% 
  # put the lower and upper limit
  # into two columns
  tidyr::unnest(results) %>% 
  tidyr::spread(key = name, value = value) %>% 
  # calculate the width of every constructed 
  # confidence interval and determine if it
  # covers the true mean
  dplyr::mutate(width = upper - lower,
         mu = ifelse(fun == "rexp", 10, 3),
         muCovered = lower <= mu & mu <= upper) %>% 
  dplyr::group_by(fun, conf.level, proc) %>% 
  # calculate the covarage and mean length of the
  # confidence intervals conditioned on the different
  # distribution function, the confidence level of
  # the interval and the function used to calculate
  # the confidence interval
  dplyr::summarize(obsCoverage = mean(muCovered), 
                   meanIntervalWidth = mean(width),
		   .groups="drop_last")


## ----echo=FALSE, message=FALSE, warning=FALSE, results='asis'-----------------
print(xtable::xtable(results, caption="Observed coverage and mean interval length of 80\\% and 90\\% confidence intervals, based on resampling scheme \\ref{ch:ClassicalBootstrap:sec:Introduction:rssStudentizedCI} and nomal approximation. The underlying distribution functions of the random samples ($n$=10) are \\textit{Exp}(0.1) and \\textit{UNI}(0,6).", label="tab:ch:ClassicalBootstrap:sec:Introduction:compare_intervals", digits=c(1,1,1,1,2,2)), include.rownames=FALSE)


## ----implement.ex.3.5.without.simtool-----------------------------------------
library(dplyr)
one_sim <- function(data_gen_fun, ci_funs) {
  # This implements step 8-10
  
  # data_gen_fun - generates data
  # ci_funs - list with functions that are applied
  #           each to the generated data
  
  X <- data_gen_fun()
  
  # apply all confidence interval procedures
  # to the ONE generated data set
  cis <- lapply(
    X=names(ci_funs), 
    FUN=function(n) {
      # turn the confidence interval into a tibble
      dplyr::as_tibble(t(ci_funs[[n]](X))) %>% 
        # attach the name of the used procedure to
        # the confidence interval
        dplyr::mutate(proc=n) 
      
    })
  # return all confidence intervals calculated
  # for ONE generated data set as a tibble
  dplyr::bind_rows(cis)
}

sim_ex_3.5 <- function(data_gen_funs, ci_funs, sim_size=1000) {
  
  # data_gen_funs - list of functions that generate data
  # ci_funs - list with functions that are applied
  #           each to the generated data
  # sim_size - number of data sets to be generated
  
  ret <- lapply(
    # loop through the functions that generate data
    X=names(data_gen_funs), 
    FUN=function(n) {
      outer_sim <- lapply(
        # loop through the replications
        X=1:sim_size,
        FUN = function(i) {
          # generate a data set and calculate all confidence
          # intervals
          inner_sim <- one_sim(
            data_gen_fun = data_gen_funs[[n]],
            ci_funs = ci_funs
          )
          inner_sim %>% dplyr::mutate(replication=i)
        })
      # combine all replications to one tibble
      dplyr::bind_rows(outer_sim) %>% 
        # attach the name of the used data generating function
        dplyr::mutate(fun=n)
    })
  # combine all replications for all data generating functions
  dplyr::bind_rows(ret)
}


## -----------------------------------------------------------------------------
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
rexp(n=3, rate=0.1)
f <- purrr::partial(rexp, n=3, rate=0.1)
# f is the same as rexp but with 'n' and 'rate' set to 3 and 0.1
print(f)
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
f()


## -----------------------------------------------------------------------------
f <- purrr::partial(rexp, rate=0.1)
print(f)
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
f(n=3)


## ----solution.ex.3.5.without.simtool, cache=TRUE------------------------------
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
raw_results <- sim_ex_3.5(
  # we need some kind of way to be able to track which
  # results belong to which data generating/analyzing
  # constellation, hence we introduce this notation of
  # fun_parameter1_parameter2_... of course this is a quite
  # error prone approach.
  data_gen_funs=list(
    rexp_10_0.1=purrr::partial(rexp, n=10, rate=0.1),
    runif_10_NA_3=purrr::partial(runif, n=10, max=3)
  ),
  ci_funs=list(
    normal.ci_0.8=purrr::partial(normal.ci, conf.level=0.8),
    bootstrap.ci_0.8_999=purrr::partial(
      bootstrap.ci, conf.level=0.8, R=999
    ),
    normal.ci_0.9=purrr::partial(normal.ci, conf.level=0.9),
    bootstrap.ci_0.9_999=purrr::partial(
      bootstrap.ci, conf.level=0.9, R=999
    )
  ),
  sim_size = 10
) 
raw_results


## ----prettify.ex.3.5.without.simtool, cache=TRUE, warning=FALSE---------------
raw_results %>% 
  tidyr::separate(
    col="proc", into=c("proc", "conf.level", "R"), sep="_"
  ) %>% 
  tidyr::separate(
    col="fun", into=c("fun", "n", "rate", "max"), sep="_"
  ) %>% 
  dplyr::mutate(conf.level=as.numeric(conf.level),
                R=as.numeric(R), n=as.numeric(n),
                rate=as.numeric(rate), max=as.numeric(max)
  )


## ----cache=TRUE---------------------------------------------------------------
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
p <- 1 - exp(-1)
p_est <- function(N) {
  u = runif(N)
  Xnn = max(u)
  sim <- sapply(1:(10^5), function(dummy){
    Xnn.boot = max(sample(u, size = N, replace = TRUE))
    Xnn - Xnn.boot <= 0
  })
  mean(sim)
}
for (N in c(10, 25, 50, 100)) {
  print(paste(
    "N =", N,
    ", |1-exp(-1) - est| =", round(abs(p-p_est(N=N)), 5)
  ))
}


## ----cache=TRUE, fig.cap='Plot to Solution \\ref{ch:ClassicalBootstrap:sec:solution:3.4} (Exercise \\ref{ch:ClassicalBootstrap:sec:Exercise:afg_3.4}) showing a empricial process and its bootstrapped version.', fig.pos='h'----
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
u <- runif(100)
build_emp_proc <- function(data, F) {
  # This returns the empirical process as a function
  #
  # data - vector with random variables
  # F - distribution function of the random variables in 'data'
  
  N <- length(data)
  Fn <- ecdf(data)
  rtn <- function(x) N^(1/2) * (Fn(x) - F(x))
  rtn
}

emp_proc <- build_emp_proc(u, identity)
u_boot <- sample(u, replace=TRUE)
emp_proc_boot <- build_emp_proc(u_boot, ecdf(u))

# properly plotting of empirical process is a bit akward because
# it jumps at each observation. Hence, we plot the segments from
# random variable i till i + 1.
u <- sort(u)
eps <- min(diff(u)) / 3
plot(emp_proc, u[1], u[2] - eps, xlim=c(0, 1), ylim=c(-0.7, 0.7),
     lwd=2)
for (i in 2:99) {
  plot(emp_proc, u[i], u[i + 1] - eps, add=TRUE, lwd=2)
}
for (i in 1:99) {
  plot(emp_proc_boot, u[i], u[i + 1] - eps, add=TRUE, col=2,
       lwd=2)
}
legend('topleft', c('original', 'boot'), lty = 1, col = c(1,2))

