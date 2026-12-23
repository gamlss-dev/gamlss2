\name{family.Gamma}
\alias{family.Gamma}
\alias{family.GammaR}

\title{Gamma Distribution Family}

\description{
  Create a Gamma family for \code{\link{gamlss2}} with separate
  predictors for the conditional mean and coefficient of variation,
  or for the shape and rate parameters.
}

\usage{
\method{family}{Gamma}(object, links = NULL, initialize = NULL, ...,
  regression = TRUE)

\method{family}{GammaR}(object, links = NULL, initialize = NULL, ...)
}

\arguments{
  \item{object}{A \code{\link[distributions3]{Gamma}} or
    \code{\link[distributions3]{GammaR}} object. Use \code{Gamma()} or
    \code{GammaR()} to model both parameters. To fix one parameter, supply
    its value and set the parameter to be modeled to \code{NA}, for example
    \code{GammaR(mu = NA, sigma = 1)} or \code{Gamma(shape = NA, rate = 1)}.
    For a vector of distributions, only the first element specifies the family.}
  \item{links}{A named vector or list with a link for each modeled
    parameter. If set to \code{NULL}, log links are used for both parameters:
    \code{c(mu = "log", sigma = "log")} in the regression parameterization or
    \code{c(shape = "log", rate = "log")} in the shape/rate parameterization.
    Use \code{GammaR()} to customize links for \code{mu} and \code{sigma}.
    See also the parameter tables below.}
  \item{initialize}{A named list of functions of the form
    \code{function(y, ...)} returning vectors of starting values
    on the parameter scale (one per observation). Use \code{NULL}
    for the family defaults or \code{FALSE} to omit any
    family-specific initialization. Use \code{GammaR()} to customize starting
    values for \code{mu} and \code{sigma}.}
  \item{regression}{logical. Should an empty \code{Gamma()} object use the
    \code{GammaR} regression parameterization? This is the default when
    \code{links} and \code{initialize} are \code{NULL} or include \code{mu}.
    Set to \code{FALSE} to retain the shape/rate parameterization.}
  \item{...}{Further arguments passed to \code{\link{family.distribution}},
    including the logical arguments \code{score}, \code{hessian}, and
    \code{expected}. These control whether analytical derivatives are used
    and whether the Hessian is expected rather than observed. Their defaults
    are \code{score = TRUE}, \code{hessian = FALSE}, and \code{expected = FALSE}.
    If \code{score} and/or \code{hessian} are set to \code{FALSE}, the
    corresponding elements are approximated numerically.}
}

\details{
\subsection{Applications}{
  The Gamma family can fit strictly positive, continuous responses whose
  conditional distributions are right-skewed, such as concentrations,
  durations, or costs. Responses must be finite and greater than zero.

  For illustration, the examples below show how to capture changes in the
  mean and relative variability of daily ozone concentrations with
  temperature and wind speed.
}

\subsection{Parameters}{
By default, \code{family(Gamma())} uses the
\code{\link[distributions3]{GammaR}} regression parameterization, also
available explicitly through \code{family(GammaR())}:

\tabular{llll}{
Parameter \tab Interpretation \tab Range \tab Default link \cr
\code{mu} (\eqn{\mu}{mu}) \tab Mean \tab \eqn{(0, \infty)}{(0, Inf)} \tab log \cr
\code{sigma} (\eqn{\sigma}{sigma}) \tab Coefficient of variation \tab \eqn{(0, \infty)}{(0, Inf)} \tab log
}

With \code{regression = FALSE}, the original
\code{\link[distributions3]{Gamma}} parameterization is used:

\tabular{llll}{
Parameter \tab Interpretation \tab Range \tab Default link \cr
\code{shape} (\eqn{\alpha}{alpha}) \tab Shape \tab \eqn{(0, \infty)}{(0, Inf)} \tab log \cr
\code{rate} (\eqn{\beta}{beta}) \tab Rate \tab \eqn{(0, \infty)}{(0, Inf)} \tab log
}

The parameterizations are related by
\eqn{\alpha = 1/\sigma^2}{shape = 1/sigma^2} and
\eqn{\beta = 1/(\mu\sigma^2)}{rate = 1/(mu * sigma^2)}, or equivalently
\eqn{\mu = \alpha/\beta}{mu = shape/rate} and
\eqn{\sigma = 1/\sqrt{\alpha}}{sigma = 1/sqrt(shape)}.
See the corresponding distribution help pages for further details, such as
the probability density function, cumulative distribution function, or moments.
}

\subsection{Regression}{
  With the default regression parameterization and links,
  \code{y ~ s(x) | z} models the log mean as a smooth function of \code{x}
  and the log coefficient of variation as a linear function of \code{z}.
  The formula \code{y ~ s(x)} estimates a common coefficient of variation.
  The formula \code{y ~ s(x) | .} fits separate smooths of
  \code{x} for the log mean and log coefficient of variation. In the
  shape/rate parameterization, the predictors instead model log shape
  and log rate, in that order.

  The default starting values for \code{GammaR} are
  \eqn{(y_i + \bar{y})/2}{(y[i] + mean(y))/2} for \code{mu} and 1 for
  \code{sigma}. In the shape/rate parameterization, a common shape is
  initialized from log moments and refined by two Newton corrections;
  the initial rate is the shape divided by the sample mean.

  By default, both parameterizations use the analytic score provided as an
  S3 method in \pkg{distributions3} and a numerical Hessian.
  Set \code{hessian = TRUE} for the analytic observed Hessian or add
  \code{expected = TRUE} for the expected Hessian.
}
}

\value{
  A \code{\link{gamlss2.family}} object for use in \code{\link{gamlss2}}.
  For the default specification, \code{family = Gamma} is shorthand for
  \code{family = family(Gamma())}, using the \code{GammaR} parameterization.
  Predictions then return \code{GammaR} distribution objects; families in
  the shape/rate parameterization return \code{Gamma} objects.
}

\seealso{
  \code{\link[distributions3]{Gamma}} and
  \code{\link[distributions3]{GammaR}} for distribution objects and
  \code{\link[stats:GammaDist]{dgamma}} for corresponding base R functions.

  \code{\link{family.distribution}}, \code{\link{gamlss2}},
  \code{\link{predict.gamlss2}}.
}

\examples{
## Gamma distributions in regression parameterization
## compare a change in mean with a change in coefficient of variation
x <- seq(0.01, 10, length.out = 201)
d <- GammaR(mu = c(2, 4, 2), sigma = c(0.5, 0.5, 1))
matplot(x, t(distributions3::pdf(d, x)), type = "l",
  lty = 1, col = c(1, 2, 4), lwd = 2, xlab = "x", ylab = "Density")
legend("topright", format(d), lty = 1, col = c(1, 2, 4), lwd = 2, bty = "n")

## Gamma families
f_default  <- family(Gamma())
f_constr   <- family(GammaR(mu = NA, sigma = 1))
f_sqrtmu   <- family(GammaR(), links = c(mu = "sqrt", sigma = "log"))
f_shape    <- family(Gamma(), regression = FALSE)
f_analytic <- family(Gamma(), hessian = TRUE, expected = TRUE)
f_numeric  <- family(Gamma(), score = FALSE, hessian = FALSE)

## compare parameters and their links
f_default
f_constr
f_sqrtmu
f_shape

## compare score when provided or not (i.e., later done numerically)
f_default$score
f_numeric$score

## model daily ozone concentrations in New York
air <- subset(airquality, !is.na(Ozone))
f <- Ozone ~ s(Temp) + s(Wind) | s(Temp)

## analytic vs. numeric score and hessian
m_analytic <- gamlss2(f, data = air, family = f_analytic)
m_numeric  <- gamlss2(f, data = air, family = f_numeric)

## compare log-likelihoods and fitted effects
logLik(m_analytic)
logLik(m_numeric)
plot(m_analytic)
plot(m_numeric)

## re-fit using the default regression family
m <- gamlss2(f, data = air, family = Gamma)

## illustrate predictions at different temperatures and median wind speed:
## - full distribution
## - 95th percentile (ppb)
## - probability of exceeding 90 ppb
nd <- data.frame(Temp = c(60, 70, 80, 90), Wind = median(air$Wind))
nd$dist <- predict(m, newdata = nd)
nd$q95 <- quantile(nd$dist, 0.95)
nd$p90 <- cdf(nd$dist, 90, lower.tail = FALSE)
nd

## simulate data for regression
set.seed(6020)
n <- 300
x <- sort(runif(n, -pi, pi))
d <- GammaR(mu = exp(sin(x)), sigma = exp(-1 + cos(x)))
y <- random(d, 1)

## estimate model with default family
m <- gamlss2(y ~ s(x) | s(x), family = Gamma)
plot(m)

## estimated quantiles
dist <- predict(m)
qu <- quantile(dist, probs = seq(0.01, 0.99, by = 0.01))

plot(x, y, ylim = range(y, qu))
matlines(x, qu, col = adjustcolor(4, 0.3), lwd = 2, lty = 1)

## add mean function
lines(x, mean(dist), col = 2, lwd = 3)
}

\keyword{distribution}
\keyword{regression}

