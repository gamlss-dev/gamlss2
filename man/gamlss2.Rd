\name{gamlss2} 
\alias{gamlss2}
\alias{gamlss2.formula}
\alias{gamlss2.list}

\title{Generalized Additive Models for Location, Scale, and Shape}

\description{
  The function \code{gamlss2()} fits generalized additive models for location,
  scale, and shape (GAMLSS). It estimates one additive predictor for each
  parameter of the chosen response distribution, such as \code{mu},
  \code{sigma}, \code{nu}, or \code{tau}. The number and meaning of these
  parameters are determined by the selected family object, see
  \code{\link{gamlss2.family}}.

  In addition to ordinary linear terms, \code{gamlss2()} supports smooth terms
  from \pkg{mgcv} as well special user-defined model-terms, see \code{\link{specials}}.
}

\usage{
gamlss2(formula, \dots)

\method{gamlss2}{formula}(formula, data, family = Normal,
  subset, na.action, weights, offset, start = NULL,
  knots = NULL, control = gamlss2_control(\dots), \dots)

\method{gamlss2}{list}(formula, \dots)
}

\arguments{
  \item{formula}{A GAM-type \code{\link[stats]{formula}} or
    \code{\link[Formula]{Formula}} describing the additive predictors for the
    distribution parameters. All smooth terms from \pkg{mgcv} are supported,
    see also \code{\link[mgcv]{formula.gam}}. For \code{gamlss2.list()},
    \code{formula} is a list of \code{\link[stats]{formula}}s.}
  \item{data}{A data frame, list, or environment containing the variables in the model.
    If not found in \code{data}, the variables are taken from \code{environment(formula)},
    typically the environment from which \code{gamlss2()} is called.}
  \item{family}{A \pkg{distributions3} distribution object or constructor
    (default \code{\link[distributions3]{Normal}}) from which the family is
    created, or a \code{\link{gamlss2.family}} object.}
  \item{subset}{An optional vector specifying a subset of observations to be used
    in the fitting process.}
  \item{na.action}{\code{NA} processing for setting up the \code{\link[stats]{model.frame}}.}
  \item{weights}{An optional vector of prior \code{weights} to be used in the fitting process.
    Should be \code{NULL} or a numeric vector.}
  \item{offset}{Optional offset terms to be included in the linear predictors during
    fitting. If a single numeric vector is supplied, it is assigned to the first
    parameter of the distribution. If offsets are needed for several parameters,
    provide a data frame or list in the same order as the parameter names in the
    family object.}
  \item{start}{Optional starting values for the estimation algorithm, see
    \code{\link{gamlss2_start}}.}
  \item{knots}{An optional list of user-specified knots, see \code{\link[mgcv]{smoothCon}}.}
  \item{control}{A list of control arguments, see \code{\link{gamlss2_control}}.}
  \item{\dots}{Arguments passed to \code{\link{gamlss2_control}}.}
}

\details{
  \code{gamlss2} is a fresh implementation of distributional regression
  methods using generalized additive models for location, scale, and
  shape (GAMLSS, Rigby and Stasinopoulos 2005), first implemented in
  the classic \pkg{gamlss} package (Stasinopoulos and Rigby 2007). See
  Merder et al. (2026) for an overview of the methods implemented
  and Umlauf et al. (2025) for a brief introduction to the package.

  \itemize{
    \item By default, estimation in \code{gamlss2} is carried out with the \code{\link{RS}} algorithm.
      The optimizer can be changed through \code{\link{gamlss2_control}}. A family
      object may also provide its own optimizer.
    \item The returned object depends on the chosen optimizer. In the standard case,
      this is an object of class \code{"gamlss2"}, for which standard methods are
      available including \code{summary}, \code{predict}, \code{plot}, and other
      extractors.
  }
} 

\value{
  The object returned by the selected optimizer. By default, this is an object
  of class \code{"gamlss2"} produced by \code{\link{RS}}, a named list with
  the main components:
  \item{coefficients}{Ordinary linear coefficients, grouped by distribution parameter.}
  \item{fitted.linear, fitted.specials}{Fitted linear, smooth, and other special-term
    objects, grouped by distribution parameter.}
  \item{fitted.values}{A data frame of fitted predictors on the link scale,
    with one column per distribution parameter.}
  \item{family, call, formula, terms}{The family specification, model call,
    formula, and term information.}
  \item{logLik, deviance, df, nobs}{The log-likelihood, deviance, effective model
    degrees of freedom, and number of observations.}
  \item{iterations, converged, elapsed}{The iteration count, logical convergence
    indicator, and elapsed fitting time in seconds.}
  \item{term_effects}{Partial-effect data and uncertainty intervals used for plotting.}
  \item{model, x, y}{The model frame, model matrix, and response, when retained.}

  Component availability depends on the optimizer and storage controls,
  including \code{light}; see \code{\link{gamlss2_control}}. Other optimizers may
  add components or classes. Standard extractor methods are available, with
  \code{predict} returning the full fitted \pkg{distributions3} objects by default.
}

\references{
Merder J, Rigby R, Mayr A, Heller G, Kneib T, Umlauf N, De Bastiani F, Stauffer R, Tonkin J, Logothetis N, Zeileis A, Stasinopoulos DM (2026).
  \dQuote{Distributional Regression Using Generalized Additive Models for Location, Scale and Shape.}
  \emph{Nature Reviews Methods Primers}, \bold{6}(1), 49.
  \doi{10.1038/s43586-026-00498-z}

Rigby RA, Stasinopoulos DM (2005).
  \dQuote{Generalized Additive Models for Location, Scale and Shape (with Discussion).}
  \emph{Journal of the Royal Statistical Society, Series C (Applied Statistics)}, \bold{54}(3), 507--554.
  \doi{10.1111/j.1467-9876.2005.00510.x}

Stasinopoulos DM, Rigby RA (2007).
  \dQuote{Generalized Additive Models for Location Scale and Shape (GAMLSS) in R.}
  \emph{Journal of Statistical Software}, \bold{23}(7), 1--46.
  \doi{10.18637/jss.v023.i07}

Umlauf N, Stasinopoulos DM, De Bastiani F, Heller G, Kneib T, Mayr A, Rigby R, Stauffer R, Zeileis A (2025).
  \dQuote{gamlss2: The Next Generation of Distributional Regression}.
  In O'Sullivan D, Sweeney J, Moghaddam S, Burke K (eds.).
  \emph{Proceedings of the 39th International Workshop on Statistical Modelling}, 312--317.
  Department of Mathematics and Statistics, University of Limerick, Limerick, Ireland.
  \url{https://iwsm2025.ie/wp-content/uploads/2025/07/IWSM2025_Limerick_Proceedings.pdf}
}

\seealso{
  \code{\link{RS}}, \code{\link{gamlss2_control}}, \code{\link{gamlss2.family}},
  \code{\link{gamlss2_start}}
}

\examples{
## example 1: air quality data
air <- subset(airquality, !is.na(Ozone))

## positive skewed response
hist(air$Ozone)

## specify a distributional model formula
f <- Ozone ~ s(Temp) + s(Wind) | s(Temp)

## estimate a Gamma regression model
m1 <- gamlss2(f, data = air, family = Gamma)

## model summary
summary(m1)

## plot parameter-specific effects
plot(m1, which = "effects")

## plot diagnostics
plot(m1, which = "resid")

## new data: vary temperature while holding wind constant
nd1 <- with(air, data.frame(
  Temp = seq(min(Temp), max(Temp), length.out = 100),
  Wind = median(Wind)
))

## predict Gamma distribution objects
nd1$Dist <- predict(m1, newdata = nd1)

## extract 5%, 50%, and 95% quantiles
nd1$Q <- quantile(nd1$Dist, c(0.05, 0.5, 0.95))

## extract exceedance probabilities P(Ozone > 90)
nd1$Prob <- cdf(nd1$Dist, 90, lower.tail = FALSE)

## inspect predictions
head(nd1, 3)

## visualization of quantiles
plot(Ozone ~ Temp, data = air,
  pch = 19,
  col = rgb(0.1, 0.1, 0.1, alpha = 0.3),
  xlab = "Temperature (degrees F)",
  ylab = "Ozone (ppb)")
matlines(nd1$Temp, nd1$Q,
  lwd = 2,
  lty = c(2, 1, 2),
  col = 4)

## visualization of exceedance probabilities
plot(Prob ~ Temp, data = nd1,
  type = "l",
  lwd = 2,
  col = 4,
  xlab = "Temperature (degrees F)",
  ylab = "P(Ozone > 90)")


## example 2: HarzTraffic count data
data("HarzTraffic", package = "gamlss2")

## seasonal count model for motorcycles
m2 <- gamlss2(
  bikes ~ s(yday, bs = "cc") | s(yday, bs = "cc"),
  data = HarzTraffic,
  family = NegativeBinomial
)

## model summary
summary(m2)

## plot parameter-specific effects
plot(m2, which = "effects")

## plot diagnostics
plot(m2, which = "resid")

## new data: all days of the year
nd2 <- data.frame(yday = 1:365)

## predict NegativeBinomial distribution objects
nd2$dist <- predict(m2, newdata = nd2)

## extract 5%, 50%, and 95% quantiles
nd2$q <- quantile(nd2$dist, c(0.05, 0.5, 0.95))

## extract exceedance probabilities P(motorcycles > 500)
nd2$prob <- cdf(nd2$dist, 500, lower.tail = FALSE)

## inspect predictions
head(nd2, 3)

## visualization of quantiles
plot(bikes ~ yday, data = HarzTraffic,
  pch = 19,
  col = gray(0.1, alpha = 0.3),
  xlab = "Day of the year",
  ylab = "Number of motorcycles")
matlines(nd2$yday, nd2$q,
  lwd = 2,
  lty = c(2, 1, 2),
  col = 4)

## visualization of exceedance probabilities
plot(prob ~ yday, data = nd2,
  type = "l",
  lwd = 2,
  col = 4,
  xlab = "Day of the year",
  ylab = "P(motorcycles > 90)")
}

\keyword{models}
\keyword{regression}

