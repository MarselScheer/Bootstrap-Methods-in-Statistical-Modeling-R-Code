## ----echo=FALSE, message=FALSE, results='hide'--------------------------------
options(width=60)
source("libs.r")


## ----fun.oneSampleBootpvalue--------------------------------------------------
oneSampleBootpvalue <- function(x, mu0, R = 999){  
  # x   - observed data
  # mu0 - Mean under null hypothesis
  # R   - number of MC simulations
  
  # test statistic
  tstat <- function(d, i, mu0) {
    sqrt(length(i)) * abs(mean(d[i]) - mu0) / sd(d[i])
  }  

  # test statistic for the observed data x
  t0 <- tstat(x, 1:length(x), mu0)

  # R resampled test statistics, where
  # mu0 = mean(x) will be passed to the function tstat
  bt <- boot::boot(x, tstat, R = R, mu0 = mean(x))$t[,1]

  # return p-value  
  c(pvalue = mean(bt > t0))
}


## ----ex1.fun.oneSampleBootpvalue, cache=TRUE----------------------------------
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
#H0 is correct
x <- rexp(100, rate = 1/17)
oneSampleBootpvalue(x, 17)


## ----ex2.fun.oneSampleBootpvalue, cache=TRUE----------------------------------
#H0 is not correct
x <- rexp(100,rate = 1/14)
oneSampleBootpvalue(x, 17)


## ----def.sim.oneSampleBootpvalue, warning=FALSE-------------------------------
dg <- simTool::expand_tibble(fun = "rexp", n = 100, 
                             rate = c(1/14, 1/17))
pg <- simTool::expand_tibble(proc = "oneSampleBootpvalue", 
                             mu0 = 17, 
                             R = 999)


## ----sim:oneSampleBootpvalue, fig.cap='Datasets are generated under the null hypothesis $\\mu = 17$ and the alternative {\\color{red}$\\mu = 14$}. $p-$values were obtained by \\textit{oneSampleBootpvalue} from R-example \\ref{ch:BootstrapBasedTests:sec:OneSampleTest:rex:OneSampleTest}. The figure shows the {\\color{blue} edf.\\ of 100 $p-$values under the null hypothesis}, {\\color{red} edf.\\ of 100 $p-$values under the alternativ}, and the uniform distribution function (diagonal).', out.height='6cm', out.width='8cm', fig.pos='', fig.align='center', cache=TRUE, warning=FALSE----
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
eg <- simTool::eval_tibbles(dg, pg, replications = 100)
eg$simulation %>% 
  dplyr::mutate(null.hypothesis = (rate == 1/17)) %>% 
  ggplot(aes(x = results, color = null.hypothesis)) + 
  stat_ecdf() + 
  stat_function(fun = identity, col = "black") +
  labs(color = "Null Hypothesis") +
  ggtitle("Emp. distribution of p-values")


## ----fun.twoSamleLocModBootpValue---------------------------------------------
twoSampleLocModBootpValue <- function(x, y,
  alternative = c("two-sided", "less", "greater"), R = 999){
  
  # x - observed data (first sample)
  # y - observed data (second sample)
  # alternative - specifies the alternative hypothesis
  # R - number of MC simulations
  
  alternative <- match.arg(alternative)
  
  n1 <- length(x)
  n2 <- length(y)
  
  # test statistic
  tstat <- function(d, i){
    boot.xy <- d[i]
    
    # x and y are redfined in the scope of the 
    # the function tstat. The orginial variables
    # passed to the function twoSampleLocModBootpValue
    # are not changed!
    x       <- boot.xy[1:n1]
    y       <- boot.xy[-(1:n1)]
    
    s       <- sqrt( ((n1-1) * var(x) + (n2 - 1) * var(y)) / 
                      (n1 + n2 - 2) )
    mu.x    <- mean(x)
    mu.y    <- mean(y)
    (mu.x - mu.y) / s / sqrt(1 / n1 + 1 / n2)
  }
  
  xy <- c(x,y)
  
  # test statistics for the observed data
  t0 <- tstat(xy, 1:(n1 + n2))
  
  # R resampled test statistics
  bt <- boot::boot(xy, tstat, R = R)$t[,1]
  
  # return p-value
  if(alternative == "greater") return(c(pvalue = mean(bt > t0)))
  if(alternative == "less") return(c(pvalue = mean(bt < t0)))
  c(pvalue = mean(abs(bt) > abs(t0)))
}


## ----ex1.fun.twoSamleLocModBootpValue, cache=TRUE-----------------------------
# H0 correct, mu_x equals mu_y
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
twoSampleLocModBootpValue(rnorm(10, mean = 3, sd = 2), 
                          rnorm(20, mean = 3, sd = 2), 
                          alternative = "greater")


## ----ex2.fun.twoSamleLocModBootpValue, cache=TRUE-----------------------------
# H0 not correct
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
twoSampleLocModBootpValue(rnorm(10, mean = 3, sd = 2), 
                          rnorm(20, mean = 2, sd = 2), 
                          alternative = "greater")


## ----fun.twoSampleBootpvalue--------------------------------------------------
twoSampleBootpvalue = function(x, y, 
        alternative = c("two-sided", "less", "greater"), R = 999){
  
  # x - observed data (first sample)
  # y - observed data (second sample)
  # alternative - specifies the alternative hypothesis
  # R - number of MC simulations
  
  alternative <- match.arg(alternative)
  
  n1 <- length(x)
  n2 <- length(y)
  
  # test statistic
  tstat <- function(d, i){
    boot.xy <- d[i]    
    x       <- boot.xy[1:n1]
    y       <- boot.xy[-(1:n1)]
    s       <- sqrt( var(x) / n1 + var(y) / n2 )
    mu.x    <- mean(x)
    mu.y    <- mean(y)
    (mu.x - mu.y) / s
  }
  # test statistic for the observed data
  xy <- c(x,y)
  t0 <- tstat(xy, 1:(n1+n2))  
  
  # in order to facilitate step (A) 
  # x and y are centered
  x  <- x - mean(x)
  y  <- y - mean(y)
  xy <- c(x,y)

  # R resampled test statistics
  # Note, the strata parameter explains boot() to resample
  # from the first n1 entries and from the last n2 entries
  # separately 
  bt <- boot::boot(xy, tstat, R = R, 
                   strata = c(rep(1, n1), rep(2,n2)))$t[,1]
  
  # return pvalue
  if(alternative == "greater") return(c(pvalue = mean(bt > t0)))
  if(alternative == "less") return(c(pvalue = mean(bt < t0)))
  c(pvalue = mean(abs(bt) > abs(t0)))
}


## ----ex.fun.twoSampleBootpvalue, cache=TRUE-----------------------------------
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
#H0: mu.x = mu.y vs. H1: mu.x > mu.y
#H0 correct
twoSampleBootpvalue(rnorm(10, 3, 2), rnorm(20, 3, 3), 
                    alternative = "greater")
#H0: mu.x = mu.y vs. H1: mu.x > mu.y
#H0 not correct
twoSampleBootpvalue(rnorm(10, 3, 2), rnorm(20, 1, 3), 
                    alternative = "greater")


## ----fun.boot.gof.normal.p----------------------------------------------------

# generic functions to calculate Kolmogorov-Smirnov distance
# and Cramer-von Mises distance
KS <- function(z){
  # z - appropriately transformed and sorted data
  len <- length(z)
  sqrt(len) * max(c((1:len) / len - z, z - (0:(len-1)) / len))
}
CvM <- function(z){
  # z - appropriately transformed and sorted data
  len <- length(z)
  1 / (12 * len) + sum( (z - (2 * (1:len) - 1) / (2 * len))^2 )
}


boot.gof.normal.p <- function(x, R = 999){
  # x - observed data
  # R - number of MC simulations
  
  # calculate KS and CvM distance
  gofStat <- function(d) {    
    d  <- sort(d)
    z <- pnorm(d, mean = mean(d), sd = sd(d))
    c(KS(z), CvM(z))
  }
  
  # test statistics for observed data
  t0 <- gofStat(x)
  
  # generates normal distributed random variables
  # for the use in boot()
  ran.gen <- function(d, p){
    rnorm(length(d), mean = p[1], sd = p[2])
  }
  
  # R resampled KS and CvM distances
  # NOTE, boot() will pass x to the first argument
  # and mle to the second argument of ran.gen
  bt <- boot::boot(x, gofStat, sim = "parametric", 
            ran.gen = ran.gen, mle = c(mean(x), sd(x)), R = R)$t
  
  # return pvalues
  c(ks.pvalue = mean(bt[,1] > t0[1]), 
    cvm.pvalue = mean(bt[,2] > t0[2]))
}


## ----ex.fun.boot.gof.normal.p, cache=TRUE-------------------------------------
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
#data are normally distributed, H0 is correct
x <- rnorm(100, mean = 2, sd = 4)
boot.gof.normal.p(x)
#data are exponentially distributed, H0 is not correct
x <- rexp(100, rate = 2)
boot.gof.normal.p(x)


## ----fun.mle.weibull----------------------------------------------------------
mle.weibull <- function(x){
  # x - observed data
  
  # negative log-likelihood-function assuming
  # a weibull distribution
  nLL <- function(shape, scale) 
    if (shape > 0 && scale >=0) {
      -sum(stats::dweibull(x, shape, scale, log = TRUE)) 
    } else {
      NA
    }
  
  # minimize the negative log-likelihood
  ret <- coef(stats4::mle(nLL, start = list(shape = 1, scale = 1),
  	nobs = length(x)))
  
  # rename to increase readability later
  names(ret) <- paste("est", names(ret), sep=".")
  ret
}


## ----fun.boot.gof.weibull.p---------------------------------------------------
boot.gof.weibull.p <- function(x, R = 999){
  # x - observed data
  
  # calculate KS and CvM distance
  gofStat <- function(d) {    
    d     <- sort(d)
    est   <- mle.weibull(d)
    shape <- est["est.shape"]
    scale <- est["est.scale"]
    d     <- pweibull(d, shape, scale)

    c(KS(d), CvM(d))
  }
  
  # test statistics for observed data
  t0 <- gofStat(x)
  
  # generates weibull distributed random variables
  # for the use in boot()
  ran.gen <- function(d, p){
    rweibull(length(d), shape = p[1], scale = p[2])
  }
  
  # R resampled KS and CvM distances
  # NOTE, boot() will pass x to the first argument
  # and mle to the second argument of ran.gen
  est <- mle.weibull(x)
  bt <- boot::boot(x, gofStat, sim = "parametric", 
            ran.gen = ran.gen, mle = est, R = R)$t
  
  # return pvalues
  c(ks.pvalue = mean(bt[,1] > t0[1]), 
    cvm.pvalue = mean(bt[,2] > t0[2]))
}


## ----ex1.fun.boot.gof.weibull.p, cache=TRUE, warning=FALSE--------------------
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
#H0 is correct
x <- rweibull(200, shape = 4, scale = 0.5)
boot.gof.weibull.p(x)
#H0 is not correct
x <- rbeta(200, shape1 = 4, shape2 = 5)
boot.gof.weibull.p(x)


## ----sim:oneSampleBootpvalueReimplement, fig.cap='Datasets are generated under the null hypothesis $\\mu = 17$ and the alternative {\\color{red}$\\mu = 14$}. $p-$values were obtained by \\textit{oneSampleBootpvalue} from R-example \\ref{ch:BootstrapBasedTests:sec:OneSampleTest:rex:OneSampleTest}. The figure shows the {\\color{blue} edf.\\ of 100 $p-$values under the null hypothesis}, {\\color{red} edf.\\ of 100 $p-$values under the alternativ}, and the uniform distribution function (diagonal).', out.height='6cm', out.width='8cm', fig.pos='', fig.align='center', cache=TRUE, warning=FALSE----
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
lapply(X = 1:100, FUN = function(dummy) {
  dplyr::tribble(
    ~null.hypothesis, ~pvalue,
    FALSE, oneSampleBootpvalue(rexp(n=100, rate=1/14), mu0=17),
    TRUE, oneSampleBootpvalue(rexp(n=100, rate=1/17), mu0=17)
    )
}) %>%
  dplyr::bind_rows() %>%
  ggplot(aes(x = pvalue, color = null.hypothesis)) +
  stat_ecdf() +
  stat_function(fun = identity, col = "black") +
  labs(color = "Null Hypothesis") +
  ggtitle("Emp. distribution of p-values")


## -----------------------------------------------------------------------------
library(stats)
library(stats4)
library(boot)
library(profvis)

KS <- function(z){
  len <- length(z)
  sqrt(len) * max(c((1:len) / len - z, z - (0:(len-1)) / len))
}
CvM <- function(z){
  len <- length(z)
  1 / (12 * len) + sum( (z - (2 * (1:len) - 1) / (2 * len))^2 )
}
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
x <- rweibull(200, shape = 4, scale = 0.5)
R <- 999
gofStat <- function(d) {    
  d     <- sort(d)
  est   <- mle.weibull(d)
  shape <- est["est.shape"]
  scale <- est["est.scale"]
  d     <- pweibull(d, shape, scale)
  
  c(KS(d), CvM(d))
}
ran.gen <- function(d, p){
  rweibull(length(d), shape = p[1], scale = p[2])
}


## ----eval=FALSE---------------------------------------------------------------
# profvis({
#   mle.weibull <- function(x){
#     nLL <- function(shape, scale)
#       if (shape > 0 && scale >=0) {
#         -sum(stats::dweibull(x, shape, scale, log = TRUE))
#       } else {
#         NA
#       }
#     ret <- coef(stats4::mle(nLL,
#                             start = list(shape = 1, scale = 1),
#                             nobs = length(x)))
#     names(ret) <- paste("est", names(ret), sep=".")
#     ret
#   }
#   est <- mle.weibull(x)
#   bt <- boot::boot(x, gofStat, sim = "parametric",
#                    ran.gen = ran.gen, mle = est, R = R)$t
# })


## ----eval=FALSE---------------------------------------------------------------
# profvis({
#   pre.est = function(x){
#     xx = x[-which.max(x)]
#     lm.est = coef(lm(log(-log(1-ecdf(x)(xx))) ~ log(xx)))
#     names(lm.est) = NULL
#     list(shape = lm.est[2], scale = exp(-lm.est[1]/lm.est[2]))
#   }
# 
#   mle.weibull <- function(x){
#     nLL <- function(shape, scale)
#       if (shape > 0 && scale >=0) {
#         -sum(stats::dweibull(x, shape, scale, log = TRUE))
#       } else {
#         NA
#       }
#     ret <- coef(stats4::mle(nLL, start = pre.est(x),
#                             nobs = length(x)))
#     names(ret) <- paste("est", names(ret), sep=".")
#     ret
#   }
#   est <- mle.weibull(x)
#   bt <- boot::boot(x, gofStat, sim = "parametric",
#                    ran.gen = ran.gen, mle = est, R = R)$t
# })


## -----------------------------------------------------------------------------
mle.weibull <- function(x){
  nLL <- function(shape, scale) 
    if (shape > 0 && scale >=0) {
      -sum(stats::dweibull(x, shape, scale, log = TRUE)) 
    } else {
      NA
    }
  ret <- coef(stats4::mle(nLL, 
                          start = list(shape = 1, scale = 1),
                          nobs = length(x)))
  names(ret) <- paste("est", names(ret), sep=".")
  ret
}
est <- mle.weibull(x)
est


## ----eval=FALSE---------------------------------------------------------------
# profvis({
#   mle.weibull <- function(x){
#     nLL <- function(shape, scale)
#       if (shape > 0 && scale >=0) {
#         -sum(stats::dweibull(x, shape, scale, log = TRUE))
#       } else {
#         NA
#       }
#     ret <- coef(stats4::mle(
#       nLL,
#       start = list(shape = 4.295, scale = 0.493),
#       nobs = length(x)))
#     names(ret) <- paste("est", names(ret), sep=".")
#     ret
#   }
#   bt <- boot::boot(x, gofStat, sim = "parametric",
#                    ran.gen = ran.gen, mle = est, R = R)$t
# })


## ----cache=TRUE---------------------------------------------------------------
x <- c(17.59, 17.51, 15.13, 17.46, 14.55,
       16.74, 16.21, 16.81, 14.66, 18.76)
y <- c(16.61, 15.91, 15.96, 18.95, 16.86,
       14.06, 18.61, 20.53, 17.36, 16.90)
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
twoSampleLocModBootpValue(x,y, alternative = "two-sided", R=1000)


## ----cache=TRUE---------------------------------------------------------------
x <- c(2.11, 2.30, 6.41, 8.95, 0.13, 4.06, 4.86, 2.37, 2.68,
       10.83)
y <- c(0.16,  1.12,  2.08,  0.49,  0.22,  1.55,  1.85,  3.07)
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
pvalues <- replicate(
  100,
  twoSampleBootpvalue(x,y, alternative = "two-sided", R=1000)
)
summary(pvalues)


## ----cache=TRUE---------------------------------------------------------------
library(simTool)
library(dplyr)
library(tidyr)
boot.gof.exp.p <- function(x, R = 999){
  # x - observed data
  # R - number of MC simulations
  
  # calculate KS and CvM distance
  gofStat <- function(d) {    
    d  <- sort(d)
    z <- pexp(d, rate = 1/mean(d))
    c(KS(z), CvM(z))
  }
  
  # test statistics for observed data
  t0 <- gofStat(x)
  
  # generates exponential distributed random variables
  # for the use in boot()
  ran.gen <- function(d, p){
    rexp(length(d), rate = p[1])
  }
  
  # R resampled KS and CvM distances
  # NOTE, boot() will pass x to the first argument
  # and mle to the second argument of ran.gen
  bt <- boot::boot(x, gofStat, sim = "parametric", 
                   ran.gen = ran.gen, mle = c(1/mean(x)), R = R)$t
  
  # return pvalues
  dplyr::tibble(ks.pvalue = mean(bt[,1] > t0[1]), 
    cvm.pvalue = mean(bt[,2] > t0[2]))
}
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
x <- rchisq(25, df=1)
boot.gof.exp.p(x, R=500)


## ----cache=TRUE---------------------------------------------------------------
dg <- simTool::expand_tibble(
  fun = "rchisq",
  n = c(25, 50, 100), 
  df=1
)
pg <- simTool::expand_tibble(
  proc = "boot.gof.exp.p",
  R = 500
)
eg <- simTool::eval_tibbles(dg, pg, replications = 1000)
eg


## -----------------------------------------------------------------------------
pvalues <- eg$simulation %>%
  tidyr::pivot_longer(cols=c("ks.pvalue", "cvm.pvalue"))
print(pvalues)
pvalues %>% 
  dplyr::group_by(n, name) %>% 
  dplyr::summarise(sum(value <= 0.1),
                   .groups="drop_last")


## -----------------------------------------------------------------------------
pvalues %>% 
  ggplot(aes(x = value, color = name)) + 
  facet_grid(n~.) +
  stat_ecdf() + 
  stat_function(fun = identity, col = "black") +
  labs(color = "p-value type") +
  ggtitle("Emp. distribution of p-values")

