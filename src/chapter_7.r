## ----echo=FALSE, message=FALSE, results='hide'--------------------------------
options(width=60)
source("libs.r")


## ----ClaytonCopula, fig.cap='Clayton copula with $\\theta=10$.', out.height='8cm', out.width='8cm', fig.pos='', fig.align='center', cache=TRUE, warning=FALSE----
clayton_copula <- function(u1, u2, a) {
  return((u1^(-a) + u2^(-a) - 1)^(-1/a))
}
a <- 10
u1 <- seq(from = 0.01, to = 1, by = 0.05)
u2 <- u1
z <- outer(u1, u2, function(x, y) clayton_copula(x, y, a = a))
persp(x = u1, y = u2, z = z,
      xlab = "u1", ylab = "u2", zlab = "C(u1, u2, theta)",
      col = "lightblue", shade=0.75,
      theta = -20, phi = 0)


## -----------------------------------------------------------------------------
gen_bivariate_copula <- function(n, c_u1_inv, f1_inv, f2_inv) {
  # n        - number of samples to generate
  # c_u1_inv - inverse with respect to u2 of partial derivative
  #            of the copula with respect to u1
  # f1_inv   - quantile transformation of marginal of u1
  # f2_inv   - quantile transformation of marginal of u2

  # Step 1
  s_vec <- runif(n = n)
  t_vec <- runif(n = n)

  # Step 2
  u_vec <- s_vec
  v_vec <- c_u1_inv(s=u_vec, t=t_vec)

  # Step 3
  x1_vec <- f1_inv(u_vec)
  x2_vec <- f2_inv(v_vec)
  return(tibble::tibble(X1=x1_vec, X2=x2_vec))
}


## ----fig.cap='Sample based on Clayton copula with $\\theta=10$ and $UNI$ marginal distrubtions for $X_1$ and $X_2$.', out.height='8cm', out.width='8cm', fig.pos='', fig.align='center', cache=TRUE, warning=FALSE----
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
c_u1_inv <- function(s, t, theta) {
  res <- (t^(1/(1+theta)) * s)^(-theta) + 1 - s^(-theta)
  return(res^(-1/theta))
}
rvs_clayton <- gen_bivariate_copula(
  n = 100,
  c_u1_inv = purrr::partial(c_u1_inv, theta=10),
  f1_inv=qunif,
  f2_inv=qunif)
rvs_clayton %>%
  ggplot(aes(x=X1, y=X2)) + geom_point()


## ----fig.cap='Sample based on Clayton copula with $\\theta=10$ and where $X_1 \\sim EXP(0.1)$ and $X_2 \\sim N(10,2)$.', out.height='8cm', out.width='8cm', fig.pos='', fig.align='center', cache=TRUE, warning=FALSE----
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
gen_bivariate_copula(
  n = 100,
  c_u1_inv = purrr::partial(c_u1_inv, theta=10),
  f1_inv=purrr::partial(qexp, rate=0.1),
  f2_inv=purrr::partial(qnorm, mean=10, sd=sqrt(2))) %>%
  ggplot(aes(x=X1, y=X2)) + geom_point()


## ----cache=TRUE, warning=FALSE, linewidth=60----------------------------------
clayton_density <- function(s, t, theta){
     term1 <- theta + 1
     term2 <- (s * t)^(-theta - 1)
     term3 <- (s^(-theta) + t^(-theta) - 1)^(-(2*theta + 1)/theta)
     return(term1 * term2 * term3)
}
neg_log_lik <- function(x, y) {
  nll <- function(theta) {
    return(-sum(log(
      clayton_density(x, y, theta = theta)
      )))
  }
  return(nll)
}
nll <- neg_log_lik(x=rvs_clayton$X1, y=rvs_clayton$X2)
fit <- stats4::mle(
  minuslogl=nll,
  start = list(theta = 1),
  method = "L-BFGS-B",
  lower = 0.01
)

summary(fit)


## -----------------------------------------------------------------------------
# Importing and merging data by date
elementary <- read_delim(
  "../data/Tab16-S32-Elementar-2014-2023.csv",
  ";", escape_double = FALSE, trim_ws = TRUE,
  show_col_types = FALSE
) %>%
  dplyr::select(date=Datum, elementary=Werte)
storm <- read_delim(
  "../data/Tab8-S18-Sturm-2013-2022.csv",
  ";", escape_double = FALSE, trim_ws = TRUE,
  show_col_types = FALSE
) %>%
  dplyr::select(storm=Werte, date=Datum)
elementary_and_storm <- storm %>%
  dplyr::left_join(elementary, by="date") %>% 
  dplyr::filter(grepl("^[678]", date))


## -----------------------------------------------------------------------------
project_to_0_1 <- function(x) {
  Fn <- ecdf(x)
  return(Fn(x))
}
elementary_and_storm <- elementary_and_storm %>%
  dplyr::mutate(
    elementary_0_1 = project_to_0_1(elementary),
    storm_0_1 = project_to_0_1(storm),
    data="real", # will be used later
  )


## ----linewidth=60-------------------------------------------------------------
shrink_for_mle <- function(x) {
  # x - vector with data
  return(x * length(x) / (length(x) + 1))
}
nll <- neg_log_lik(
  x=shrink_for_mle(elementary_and_storm$storm_0_1),
  y=shrink_for_mle(elementary_and_storm$elementary_0_1)
)
fit <- stats4::mle(
  minuslogl=nll,
  start = list(theta = 1),
  method = "L-BFGS-B",
  lower = 0.01
)
summary(fit)


## ----gdv_with_simulated_data, fig.cap='Monthly losses for June, July, and August projected to the unit interval via the ecdf for residential property insurance for storm and hail damage and elementary damage for years 2014 - 2023, rvs following a Clayton copula fitted to the data as well as uniformly distributed data without any dependency.', out.height='8cm', out.width='8cm', fig.pos='', fig.align='center', cache=TRUE, warning=FALSE, echo=FALSE----
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
n_pairs = nrow(elementary_and_storm)
simulated_clayton <- gen_bivariate_copula(
  n = n_pairs,
  # fit is an S4-class and @ is used to access the so called 'slots'
  c_u1_inv = purrr::partial(c_u1_inv, theta=fit@coef),
  f1_inv=qunif,
  f2_inv=qunif) %>%
  dplyr::rename(storm_0_1=X1, elementary_0_1=X2) %>%
  dplyr::mutate(data="Clayton simulated")
simulated_independent <- tibble::tibble(
  storm_0_1=runif(n_pairs),
  elementary_0_1=runif(n_pairs),
  data="Independent simulated"
)

dplyr::bind_rows(
  elementary_and_storm,
  simulated_clayton,
  simulated_independent) %>%
  ggplot() +
  geom_point(aes(storm_0_1, elementary_0_1, color=data)) +
  xlab("Storm damage project to [0,1]") +
  ylab("Elementary damage project to [0,1]") +
  theme(legend.position = "bottom")


## ----NestedGumbelCopula, fig.cap='Scatterplot for all pairs of a nested Gumbel copula with $\\theta_0=2$ for the outer copula and $\\theta_1=50, \\theta_2=8$ for the two inner copulas.', out.height='8cm', out.width='8cm', fig.pos='', fig.align='center', cache=TRUE, warning=FALSE----
# this only defines the copula structure
nested_gumbel <- onacopula(
  "Gumbel",
  # do not confuse the C() here with stats::C() to set
  # the "contrasts" attribute. In this context it is used
  # to define the hierachical structure
  C(2, c(), # outer copula, theta_0 = 2
    c(
      # inner 2-dim copula (col 1 and 4), theta_1 = 50
      C(50, c(1,4)),
      # inner 3-dim copula (col 2, 3 and 5), theta_2 = 8
      C(8, c(2,3,5))
    )
  )
)
# generate 100 samples using the defined copula structure
rvs <- rnacopula(100, nested_gumbel) %>%
  tibble::as_tibble()
ggpairs(rvs)


## ----CODE-COPY-FROM-K4, echo=FALSE--------------------------------------------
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

mle_gamma <- function(x){
  # x - observed data

  ret <- suppressWarnings(MASS::fitdistr(x, "gamma")$estimate)

  # rename to increase readability later
  names(ret) <- paste("est", names(ret), sep=".")
  ret
}


boot_gof_gamma_p <- function(x, R = 999){
  # x - observed data
  
  # calculate KS and CvM distance
  gofStat <- function(d) {    
    d     <- sort(d)
    est   <- mle_gamma(d)
    d     <- pgamma(d, est["est.shape"], est["est.rate"])
    
    c(KS(d), CvM(d))
  }
  
  # test statistics for observed data
  t0 <- gofStat(x)
  
  # generates weibull distributed random variables
  # for the use in boot()
  ran.gen <- function(d, p){
    rgamma(length(d), shape = p[1], rate=p[2])
  }
  
  # R resampled KS and CvM distances
  # NOTE, boot() will pass x to the first argument
  # and mle to the second argument of ran.gen
  est <- mle_gamma(x)
  bt <- boot::boot(x, gofStat, sim = "parametric", 
                   ran.gen = ran.gen, mle = est, R = R)$t
  # return pvalues
  c(ks.pvalue = mean(bt[,1] > t0[1]), 
    cvm.pvalue = mean(bt[,2] > t0[2]))
}


mle_invexp <- function(x){
  # x - observed data
  
  # negative log-likelihood-function assuming
  # a inverse gaussian distribution
  nLL <- function(rate) 
    if (rate > 0) {
      -sum(actuar::dinvexp(x, rate, log=TRUE)) 
    } else {
      NA
    }
  # minimize the negative log-likelihood
  ret <- coef(stats4::mle(nLL, start = list(rate = 5),
                          nobs = length(x)))
  
  # rename to increase readability later
  names(ret) <- paste("est", names(ret), sep=".")
  ret
}
boot_gof_invexp_p <- function(x, R = 999){
  # x - observed data
  
  # calculate KS and CvM distance
  gofStat <- function(d) {    
    d     <- sort(d)
    est   <- mle_invexp(d)
    d     <- actuar::pinvexp(d, rate=est["est.rate"])
    
    c(KS(d), CvM(d))
  }
  
  # test statistics for observed data
  t0 <- gofStat(x)
  
  # generates weibull distributed random variables
  # for the use in boot()
  ran.gen <- function(d, p){
    actuar::rinvexp(length(d), rate = p[1])
  }
  
  # R resampled KS and CvM distances
  # NOTE, boot() will pass x to the first argument
  # and mle to the second argument of ran.gen
  est <- mle_invexp(x)
  bt <- boot::boot(x, gofStat, sim = "parametric", 
                   ran.gen = ran.gen, mle = est, R = R)$t
  # return pvalues
  c(ks.pvalue = mean(bt[,1] > t0[1]), 
    cvm.pvalue = mean(bt[,2] > t0[2]))
}

## ----cache=TRUE---------------------------------------------------------------
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
boot_gof_gamma_p(elementary_and_storm$storm)
boot_gof_invexp_p(elementary_and_storm$elementary)


## ----fig.cap='Histogram of the storm loss in million EURO and the fitted Gamma density', out.height='8cm', out.width='8cm', fig.pos='', fig.align='center', cache=TRUE, warning=FALSE----
mle_storm <- mle_gamma(elementary_and_storm$storm)
elementary_and_storm %>% 
  ggplot(aes(x=storm)) +
  xlab("Storm loss in million EURO") +
  geom_histogram(aes(y = after_stat(density)), binwidth = 20) + 
  stat_function(fun = dgamma,
                args = list(shape=mle_storm["est.shape"],
                            rate=mle_storm["est.rate"]
                ),
                aes(color = "Gamma"), linewidth = 1) + 
  scale_color_manual(name = "Distributions", 
                   values = c("Gamma" = "red"))


## ----fig.cap='Histogram of the elementary loss in million EURO and the fitted inverse Exponential density', out.height='8cm', out.width='8cm', fig.pos='', fig.align='center', cache=TRUE, warning=FALSE----
mle_elem <- mle_invexp(elementary_and_storm$elementary)
elementary_and_storm %>% 
  ggplot(aes(x=elementary)) + 
  xlab("Elementary loss in million EURO") +
  geom_histogram(aes(y = after_stat(density)), binwidth = 20) + 
  stat_function(fun = actuar::dinvexp, 
                args = list(rate=mle_elem["est.rate"]),
                aes(color = "Inv. Exponential"), linewidth = 1) + 
  scale_color_manual(name = "Distributions", 
                   values = c("Inv. Exponential" = "red"))


## -----------------------------------------------------------------------------
density_2d_incl_marginals <- function(
    xy, copula_density, Fx, Fy, fx, fy
  ) {
  # xy - 2d dimensional matrix with the observations
  # copula_density - density function of the copula
  # Fx - distribution function of the x-axis
  # Fy - distribution function of the y-axis
  # fx - density function of the x-axis
  # fy - density function of the y-axis
  
  copula_density(
    cbind(Fx(xy[,1]), Fy(xy[,2]))
  ) * fx(xy[,1]) * fy(xy[,2])
}


## ----cache=TRUE---------------------------------------------------------------
gen_gumbel_with_gamma_and_invexp <- function(
    n, theta, shape_x, rate_x, rate_y
) {
  # n - number of samples to generate
  # theta - parameter of the Gumbel copula
  # mean_x, shape_x - parameter of Gamma distribution
  #                   for the x-axis (first dimension)
  # rate_y - parameter of inverse Exponential distribution
  #          for the y-axis (second dimension)
  rtn <- rCopula(n, onacopulaL("Gumbel", list(theta, 1:2)))
  
  # using Quantile-transformation to transform the x- and y-axis
  # into Gamma and inverse Exponential distribution
  rtn[,1] <- qgamma(
    rtn[,1], shape=shape_x, rate=rate_x
  )
  rtn[,2] <- actuar::qinvexp(
    rtn[,2], rate=rate_y
  )
  return(rtn)
}
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
rvs <- gen_gumbel_with_gamma_and_invexp(
  n=1000, theta=1.5, 
  shape_x=3, rate_x=0.02,
  rate_y=0.03
)

nLL_2d_incl_marginals <- function(xy, theta, shape_x, rate_x,
                                  rate_y) {
  # xy - 2d dimensional matrix with the observations
  # theta - parameter of the Gumbel copula
  # mean_x, shape_x - parameter of Gamma distribution
  #                   for the x-axis (first dimension)
  # rate_y - parameter of inverse Exponential distribution
  #          for the y-axis (second dimension)
  
  copula_density <- function(data) { 
    dCopula(data, onacopulaL("Gumbel", list(theta, 1:2)))
  }
  Fx <- function(x) pgamma(
    q=x, shape=shape_x, rate=rate_x
  )
  Fy <- function(y) actuar::pinvexp(
    q=y, rate=rate_y
  )
  fx <- function(x) dgamma(
    x=x, shape=shape_x, rate=rate_x
  )
  fy <- function(y) actuar::dinvexp(
    x=y, rate=rate_y
  )
  ret <- density_2d_incl_marginals(
      xy=xy,
      copula_density = copula_density, 
      Fx=Fx, Fy=Fy, fx=fx, fy=fy
    )
  
  # replace 0 with a "small" number to avoid numerical issues
  ret[ret == 0] <- 10^(-8)
  return(-sum(log(ret)))
}
stats4::mle(
  function(theta, shape_x, rate_x, rate_y) 
    nLL_2d_incl_marginals(
      rvs, theta, shape_x, rate_x, rate_y
    ),
  start = list(
    theta = 2, shape_x=3, rate_x=0.1, rate_y=0.1
  ),
  method = "L-BFGS-B",
  lower = list(
    theta = 1.01, shape_x=0.01, rate_x=0.01, rate_y=0.01
  )
)@coef


## ----cache=TRUE, linewidth=60-------------------------------------------------
elementary_and_storm_matrix <- elementary_and_storm %>% 
  dplyr::select(storm, elementary) %>% 
  as.matrix()
fit <- stats4::mle(
  function(theta, shape_x, rate_x, rate_y) 
    nLL_2d_incl_marginals(
      elementary_and_storm_matrix, theta, 
      shape_x, rate_x, rate_y
    ),
  start = list(
    theta = 5, 
    shape_x=mle_storm["est.shape"], rate_x=mle_storm["est.rate"],
    rate_y=mle_elem["est.rate"]
  ),
  method = "L-BFGS-B",
  lower = list(
    theta=1.01, shape_x=0.01, rate_x=0.01, rate_y=0.01
  )
)
summary(fit)


## -----------------------------------------------------------------------------
mle_gumbel_gamma_and_invexp <- function(xy){
  # xy - 2d dimensional matrix with the observations
  
  nLL <- function(theta, shape_x, rate_x, rate_y) {
    nLL_2d_incl_marginals(
      xy, theta, shape_x, rate_x, rate_y
    )
  }

  # we fit the marginals to have reasonable
  # start parameters for estimating the
  # parameters of copula and marginals
  # together
  mle_storm <- mle_gamma(xy[,1])
  mle_elem <- mle_invexp(xy[,2])

  # minimize the negative log-likelihood
  ret <- coef(stats4::mle(
    minuslogl = nLL,
    start = list(
      theta = 2, 
      shape_x=mle_storm["est.shape"],
      rate_x=mle_storm["est.rate"],
      rate_y=mle_elem["est.rate"]
    ),
    method = "L-BFGS-B",
    lower = list(
      theta=1.01, shape_x=0.01, rate_x=0.01, rate_y=0.01
    )
  ))

  # rename to increase readability later
  names(ret) <- paste("est", names(ret), sep=".")
  ret
}


## -----------------------------------------------------------------------------
ecdf2d <- function(xy) {
  # xy - 2d dimensional matrix with the observations
  
  ecdf2d_at_point <- function(ai, bi) mean(
    xy[,1] <= ai & xy[,2] <= bi
  )
  mapply(ecdf2d_at_point, xy[,1], xy[,2])
}
F_hat <- function(xy) {
  # xy - 2d dimensional matrix with the observations
  
  mle <- mle_gumbel_gamma_and_invexp(xy)
  copula_distribution <- function(xy) { 
    pCopula(xy, onacopulaL("Gumbel", list(mle["est.theta"], 1:2)))
  }
  Fx <- function(x) pgamma(
    q=x, shape=mle["est.shape_x"], rate=mle["est.rate_x"]
  )
  Fy <- function(y) actuar::pinvexp(
    q=y, rate=mle["est.rate_y"]
  )
  xy[,1] <- Fx(xy[,1])
  xy[,2] <- Fy(xy[,2])
  return(copula_distribution(xy))
}
CvM <- function(xy) {
  # xy - 2d dimensional matrix with the observations
  
  alpha_n <- sqrt(nrow(xy)) * (ecdf2d(xy) - F_hat(xy))
  mean(alpha_n^2)
}

## ----cache=TRUE---------------------------------------------------------------
boot_gof_gumbel_gamma_and_invexp_p <- function(xy, R = 999){
  # xy - 2d dimensional matrix with the observations
  # R - number of bootstrap samples
  
  # test statistics for observed data
  t0 <- CvM(xy)
  
  # generates 2d vectors following a Gumbel copula 
  # with Gamma and inverse Exponential distribution
  # for the marginals for the use in boot()
  ran.gen <- function(xy, p){
    rtn <- gen_gumbel_with_gamma_and_invexp(
      n=nrow(xy), theta=p[1], 
      shape_x=p[2], rate_x=p[3],
      rate_y=p[4]
    )
    return(rtn)
  }
  
  # R resampled CvM distances
  # NOTE, boot() will pass xy to the first argument
  # and the estimated parameters to the second argument
  # of ran.gen
  mle <- mle_gumbel_gamma_and_invexp(xy)
  bt <- boot::boot(xy, CvM, sim = "parametric", 
                   ran.gen = ran.gen, mle = mle, R = R)$t
  # return pvalue
  c(cvm.pvalue = mean(bt > t0))
}
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
# reduce number of bootstrap samples to speed up calculations
boot_gof_gumbel_gamma_and_invexp_p(
  elementary_and_storm_matrix, R=100
)


## ----sim-pvalues-gof-gumbel-gamma-invexp, cache=TRUE, echo=FALSE, eval=FALSE----
# ##
# ## Takes around 30-40 min to complete
# ##
# dg <- simTool::expand_tibble(
#   fun = "gen_gumbel_with_gamma_and_invexp",
#   n = c(30),
#   theta=1.3,
#   shape_x=3.2,
#   rate_x=0.026,
#   rate_y=0.033
# )
# pg <- simTool::expand_tibble(
#   proc = "boot_gof_gumbel_gamma_and_invexp_p",
#   R = c(100)
# )
# eg <- simTool::eval_tibbles(
#   dg, pg, replications = 100, ncpus = 3,
#   discard_generated_data = TRUE,
#   cluster_global_objects = c(
#     "CvM", "ecdf2d", "F_hat", "mle_gumbel_gamma_and_invexp",
#     "mle_gamma", "mle_invexp",
#     "nLL_2d_incl_marginals", "density_2d_incl_marginals",
#     "gen_gumbel_with_gamma_and_invexp"
#   ),
#   cluster_libraries = c("copula", "actuar"))

## ----echo=FALSE, eval=FALSE---------------------------------------------------
# eg$simulation %>%
#  dplyr::mutate(n=as.factor(n), R=as.factor(R)) %>%
#  ggplot(aes(x = results, colour=n)) +
#  stat_ecdf() +
#  geom_abline(slope = 1, intercept = 0)


## -----------------------------------------------------------------------------
normalized_ranks <- function(xy) {
  # xy - 2d dimensional matrix with the observations
  
  ret <- cbind(rank(xy[,1]), rank(xy[,2]))
  return(ret/nrow(xy))
}


## -----------------------------------------------------------------------------
C_hat <- function(xy) {
  # xy - 2d dimensional matrix with the observations
  
  # avoid evaluating density of the Gumbel copula
  # at the boundary of the unit hypercube
  mle_factor <- nrow(xy)/(nrow(xy) + 1)
  mle <- mle_gumbel(xy * mle_factor)
  copula_distribution <- function(xy) { 
    pCopula(xy, onacopulaL("Gumbel", list(mle["est.theta"], 1:2)))
  }
  return(copula_distribution(xy))
}
CvM <- function(xy) {
  # xy - 2d dimensional matrix with the observations
  
  beta_n <- sqrt(nrow(xy)) * (ecdf2d(xy) - C_hat(xy))
  mean(beta_n^2)
}


## -----------------------------------------------------------------------------
mle_gumbel <- function(xy) {
  # xy - 2d dimensional matrix with the observations
  
  nll <- function(theta) {
    gumbel_density <- function(data) { 
      dCopula(data, onacopulaL("Gumbel", list(theta, 1:2)))
    }
    
    ret = gumbel_density(xy)
    ret[ret == 0] <- 10^(-8)
    return(-sum(log(ret)))
  }
  
  ret <- coef(stats4::mle(
    minuslogl=nll,
    start = list(theta = 2),
    method = "L-BFGS-B",
    lower = 1.01
  ))
  names(ret) <- paste("est", names(ret), sep=".")
  return(ret)
}

gen_gumbel <- function(n, theta) {
  # n - number of samples to generate
  # theta - parameter of the Gumbel copula
  
  return(rCopula(n=n, onacopulaL("Gumbel", list(theta, 1:2))))
}


## -----------------------------------------------------------------------------
boot_gof_gumbel_only_copula <- function(xy, R = 999){
  # xy - 2d dimensional matrix with the observations
  # R - number of bootstrap samples
  
  # we only work with the normalized ranks of the 
  # original data
  xy <- normalized_ranks(xy=xy)
  # test statistics for observed data
  t0 <- CvM(xy)
  
  # generates 2d vectors following a Gumbel copula 
  # but transformed to normalized ranks
  # for the use in boot()
  ran.gen <- function(xy, p){
    ret <- gen_gumbel(n=nrow(xy), theta=p[1])
    # though the data lives already on the unit hypercube
    # we need to work with the normalized ranks of data
    ret <- normalized_ranks(ret)
    return(ret)
  }
  
  # avoid evaluating density of the Gumbel copula
  # at the boundary of the unit hypercube
  mle_factor <- nrow(xy)/(nrow(xy) + 1)
  mle <- mle_gumbel(xy * mle_factor)
  # R resampled CvM distances
  # NOTE, boot() will pass xy to the first argument
  # and mle to the second argument of ran.gen
  bt <- boot::boot(xy, CvM, sim = "parametric", 
                   ran.gen = ran.gen, mle = mle, R = R)$t
  # return pvalue
  c(cvm.pvalue = mean(bt > t0))
}
set.seed(123,kind ="Mersenne-Twister",normal.kind ="Inversion")
# reduce number of bootstrap samples to speed up calculations
boot_gof_gumbel_only_copula(
  elementary_and_storm_matrix, R=100
)


## -----------------------------------------------------------------------------
gen_clayton_with_marginals <- function(n, theta) {
  ret <- rCopula(n=n, onacopulaL("Clayton", list(theta, 1:2)))
  ret[,1] <- qexp(ret[,1])
  ret[,2] <- qweibull(ret[,2], shape=2)
  return(ret)
}
gen_gumbel_with_marginals <- function(n, theta) {
  ret <- rCopula(n=n, onacopulaL("Gumbel", list(theta, 1:2)))
  ret[,1] <- qcauchy(ret[,1])
  ret[,2] <- qlnorm(ret[,2])
  return(ret)
}


## ----GOFCopulaOnly, cache=TRUE, eval=TRUE-------------------------------------
dg <- dplyr::bind_rows(
  simTool::expand_tibble(
    fun = "gen_clayton_with_marginals",
    n = 30,
    theta=c(0.5, 1, 2)
  ),
  simTool::expand_tibble(
    fun = "gen_gumbel_with_marginals",
    n = 30,
    theta=c(1.5, 2, 3)
  )
)

pg <- simTool::expand_tibble(
  proc = "boot_gof_gumbel_only_copula",
  R = 200
)
eg <- simTool::eval_tibbles(
  dg, pg, replications = 200, ncpus = 3,
  discard_generated_data = TRUE,
  cluster_global_objects = c(
    "CvM", "ecdf2d", "C_hat", 
    "mle_gumbel", "gen_gumbel",
    "gen_clayton_with_marginals", "gen_gumbel_with_marginals",
    "normalized_ranks",
    "boot_gof_gumbel_only_copula"
  ),
  cluster_libraries = c("copula"))



## ----SimGOFCopulaOnly, fig.cap='Ecdf of $p-$values under the null hypothesis, i.e. data follows a Gumbel copula, when the simulated data follows a Gumbel copula or a Clayton copule', out.height='8cm', out.width='8cm', fig.pos='', fig.align='center', warning=FALSE----
eg$simulation %>%
  dplyr::mutate(theta=as.factor(theta)) %>% 
  ggplot(aes(x = results, colour=theta)) +
  stat_ecdf() +
  facet_wrap(~fun) +
  geom_abline(slope = 1, intercept = 0)

