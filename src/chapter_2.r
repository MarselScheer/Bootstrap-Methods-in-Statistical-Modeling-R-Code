## ----echo=FALSE, message=FALSE, results='hide'--------------------------------
options(width=60)
source("libs.r")


## ----eval = FALSE-------------------------------------------------------------
# help(distributions)


## ----dpqrbsp, cache=TRUE------------------------------------------------------
#call the help for rnorm
help(rnorm)
#density function at x = 2
dnorm(x = 2, mean = 2, sd = 2)
#distribution function at x = 2
pnorm(q = 2, mean = 2, sd = 2)
#0.5-quantile
qnorm(p = 0.5, mean = 2, sd = 2)
#3 normal random variables
rnorm(n = 3, mean = 2, sd = 2)


## ----prng---------------------------------------------------------------------
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")


## ----qunatileTransform, fig.align='center', fig.cap='Histogram of 1000 \\textit{EXP}(2) distributed random variables and the {\\color{red} \\textit{EXP}(2)-density}', out.height='10cm', out.width='10cm', cache=TRUE, fig.pos='h'----
gen.exp <- function(n, alpha){
  #n - number of observations
  #alpha - distribution parameter
  
  return(-log(1 - runif(n)) / alpha)
}

# set the seed for the pseudo random number generator
# for reproducible results
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")

# generate 1000 EXP(2) random variables
obs <- gen.exp(n = 1000, alpha = 2)

# draw a histogram with 50 cells
hist(obs, breaks = 50, freq = FALSE, 
     main = "Histogram of 1000 EXP(2)",
     xlab = "", ylab = "density",
     xlim=c(0,4),
     ylim=c(0,2))

# add the density function of a EXP(2) distributed random 
# variable to the plot
curve(dexp(x, rate = 2), add = TRUE, col = "red")


## ----rejectionMethod, fig.align='center', fig.cap='Histogram of 10000 $\\mc{N}(0,1)$ rvs. generated with the rejection method and the {\\color{red} $\\mc{N}(0,1)$-density}.', out.width='10cm', out.height='10cm', cache=TRUE, fig.pos='h'----
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
gen.norm.rm <- function(n){
  # n - number of observations
  
  # constant used during the method of rejection
  M = sqrt(2 * pi * exp(-1))
  
  # actual method of rejection, returning one observation
  MethodOfRejection <- function() {
    repeat{
      Y = rcauchy(1)
      if(runif(1) <= dnorm(Y) / (M * dcauchy(Y)))
        return(Y)
    }
  }
  
  # calling MethodOfRejection n times
  replicate(n, MethodOfRejection())
}
obs <- gen.norm.rm(n = 10000)
hist(obs, breaks = 50, freq = FALSE, xlab = "", xlim=c(-4,4), 
		ylab = "density", 
     	main = "Rejection-Method")
curve(dnorm(x), col = "red", add = TRUE)


## ----cache=TRUE---------------------------------------------------------------
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
sample_randomly = function(x, n) {
  # x - observed data
  # n - number of samples to draw

  # replace is TRUE, otherwise an observed data point
  # would be drawn at most once
  sample(x=x, size = n, replace = TRUE)
}
X = rnorm(3)
# we expect that each data point is sampled 100 times
table(sample_randomly(x = X, n = 300))


## ----cache=TRUE---------------------------------------------------------------
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
gen.weibull <- function(n, alpha, beta) {
  # n - number of samples to generate
  # alpha, beta - parameter of the Weibull distribution

  U = runif(n)
  alpha * (-log(1-U))^(1/beta)
}
X = gen.weibull(10000, alpha=2, beta=2)
# draw a histogram with 50 cells
hist(X, breaks = 50, freq = FALSE,
     main = "Histogram of 10000 WEIB(2,2)",
     xlab = "", ylab = "density",
     xlim=c(0,6),
     ylim=c(0,.5))

# add the density function of a WEIB(2,2) distributed random
# variable to the plot
curve(dweibull(x, shape=2, scale=2), add = TRUE, col = "red")

