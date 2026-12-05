\name{gamlss2} 
\alias{gamlss2}
\alias{gamlss2.formula}
\alias{gamlss2.list}

\title{Generalized Additive Models for Location Scale and Shape}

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
  The function \code{gamlss2()} is the main entry point for fitting distributional
  regression models in \pkg{gamlss2}.
  \itemize{
    \item By default, estimation is carried out with the \code{\link{RS}} algorithm.
      The optimizer can be changed through \code{\link{gamlss2_control}}. A family
      object may also provide its own optimizer.
    \item The returned object depends on the chosen optimizer. In the standard case,
      this is an object of class \code{"gamlss2"}, for which summary, plotting,
      prediction, and extractor methods are available.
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
  add components or classes. Standard extractor methods are available;
  \code{fitted(object)} returns distribution parameters by default.
}

\seealso{
  \code{\link{RS}}, \code{\link{gamlss2_control}}, \code{\link{gamlss2.family}},
  \code{\link{gamlss2_start}}
}

\examples{
## air quality data
air <- subset(airquality, !is.na(Ozone))

## positive skewed response
hist(air$Ozone)

## specify a distributional model
f <- Ozone ~ s(Temp) + s(Wind) | s(Temp)

## estimate model
m1 <- gamlss2(f, data = air, family = Gamma)

## model summary
summary(m1)

## plot parameter-specific effects
plot(m1, which = "effects")

## plot diagnostics
plot(m1, which = "resid")

## predict distribution parameters
par <- predict(m1, parameter = c("mu", "sigma"))
print(head(par))

## create new data:
## vary temperature while holding wind constant
nd <- with(air, data.frame(
  Temp = seq(min(Temp), max(Temp), length.out = 100),
  Wind = median(Wind)
))

## fitted conditional quantiles
nd$dist <- predict(m1, newdata = nd)
nd$q <- quantile(nd$dist, c(0.05, 0.5, 0.95))
head(nd, 3)

## visualize
plot(Ozone ~ Temp, data = air, pch = 19,
  col = rgb(0.1, 0.1, 0.1, alpha = 0.3),
  xlab = "Temperature (degrees F)",
  ylab = "Ozone (ppb)")
matlines(nd$Temp, nd$q,
  lwd = 2,
  lty = c(2, 1, 2),
  col = 4)

## exceedance probabilities
nd5 <- with(air, data.frame(
  Temp = seq(min(Temp), max(Temp), length.out = 5),
  Wind = min(Wind)
))

## use distributions3 methods
d <- predict(m1, newdata = nd5)
nd5$Probs <- 1 - cdf(d, 90)

barplot(
  nd5$Probs,
  names.arg = round(nd5$Temp),
  xlab = "Temperature (degrees F)",
  ylab = "Pr(Ozone > 90 ppb)",
  ylim = c(0, 1)
)

## count response example using HarzTraffic data
data("HarzTraffic", package = "gamlss2")

## seasonal count model for motorcycles
m2 <- gamlss2(
  bikes ~ s(yday, bs = "cc") | s(yday, bs = "cc"),
  data = HarzTraffic,
  family = NegativeBinomial
)

## summary
summary(m2)

## effect plots
plot(m2)

## residual diagnostics
plot(m2, which = "resid")

## quantiles over the day of the year
nd <- data.frame(yday = 1:365)
d <- predict(m2, newdata = nd)
pq <- quantile(d, probs = c(0.05, 0.5, 0.95))

## visualize fitted quantiles
plot(bikes ~ yday, data = HarzTraffic, pch = 19,
  col = gray(0.1, alpha = 0.3))
matlines(nd$yday, pq, lty = c(2, 1, 2),
  lwd = 2, col = 4)
}

\keyword{models}
\keyword{regression}

