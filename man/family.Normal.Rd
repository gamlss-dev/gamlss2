\name{family.Normal}
\alias{family.Normal}

\title{Normal Distribution Family}

\description{
  Create a Normal (Gaussian) family for \code{\link{gamlss2}} with separate
  predictors for the conditional mean and standard deviation.
}

\usage{
\method{family}{Normal}(object, links = NULL, initialize = NULL,
  score = TRUE, hessian = TRUE, expected = TRUE, ...)
}

\arguments{
  \item{object}{A \code{\link[distributions3]{Normal}} object. Use
    \code{Normal()} to model both parameters. To fix one parameter, supply
    its value and set the parameter to be modeled to \code{NA},
    for example \code{Normal(mu = NA, sigma = 1)}. For a vector of
    distributions, only the first element specifies the family.}
  \item{links}{A named vector or list with a link for each modeled
    parameter. If set to \code{NULL}, the default
    \code{c(mu = "identity", sigma = "log")} is used. See also
    the parameter table below.}
  \item{initialize}{A named list of functions of the form
    \code{function(y, ...)} returning vectors of starting values
    on the parameter scale (one per observation). Use \code{NULL}
    for the family defaults or \code{FALSE} to omit any
    family-specific initialization.}
  \item{score, hessian, expected}{logical. Should the analytical methods for the
    score and (expected) Hessian be used in the optimization? All arguments
    are passed to \code{\link{family.distribution}}. If \code{score} and/or
    \code{hessian} are set to \code{FALSE}, the corresponding elements are
    approximated numerically.}
  \item{...}{Further arguments passed to \code{\link{family.distribution}}.}
}

\details{
\subsection{Applications}{
  The \code{\link[distributions3]{Normal}} family can fit continuous responses
  well whose conditional distributions are approximately symmetric and
  bell-shaped with light tails.
  
  For illustration, the examples below show how to capture changes in the mean
  and variability of daily maximum temperature over the summer.
}

\subsection{Parameters}{
The \code{\link[distributions3]{Normal}} distribution employs the following
parameterization. See the corresponding help page for further details, such
as the probability density function, cumulative distribution function or
moments of the distribution.

\tabular{llll}{
Parameter \tab Interpretation \tab Range \tab Default link \cr
\code{mu} (\eqn{\mu}{mu}) \tab Mean \tab \eqn{(-\infty, \infty)}{(-Inf, Inf)} \tab identity \cr
\code{sigma} (\eqn{\sigma}{sigma}) \tab Standard deviation \tab \eqn{(0, \infty)}{(0, Inf)} \tab log
}
}

\subsection{Regression}{
  With the default links, \code{y ~ s(x) | z} models the mean as a smooth
  function of \code{x} and the log standard deviation as a linear function
  of \code{z}.
  For a numeric \code{z} with coefficient \eqn{\beta}{beta}, a one-unit
  increase in \code{z} multiplies the standard deviation by
  \eqn{\exp(\beta)}{exp(beta)}. The formula \code{y ~ s(x)} estimates a
  common standard deviation, while \code{y ~ s(x) | .} fits separate
  smooths of \code{x} for the mean and log standard deviation.

  The default starting values are \eqn{(y_i + \bar{y})/2}{(y[i] + mean(y))/2}
  for \code{mu} and the sample standard deviation for \code{sigma}, with a
  positive fallback for degenerate samples.

  By default, \code{family(Normal())} uses the analytic score and expected
  Hessian provided as S3 methods in \pkg{distributions3}. With \code{regression = FALSE},
  the score remains analytic and the Hessian is numerical by default.
  Set \code{hessian = TRUE} for the analytic observed Hessian or add
  \code{expected = TRUE} for the expected Hessian.
}
}

\value{
  A \code{\link{gamlss2.family}} object for use in \code{\link{gamlss2}}.
  For the default specification, \code{family = Normal} is shorthand for
  \code{family = family(Normal())}.
}

\seealso{
  \code{\link[distributions3]{Normal}} for distribution objects and
  \code{\link[stats:Normal]{dnorm}} for corresponding base R functions.
  Related distributions include \code{\link[distributions3]{Logistic}}
  and \code{\link[distributions3]{LogNormal}}.

  \code{\link{family.distribution}}, \code{\link{gamlss2}},
  \code{\link{predict.gamlss2}}.
}

\examples{
## Normal distributions
## compare a change in mean with a change in standard deviation
x <- seq(-6, 6, length.out = 201)
d <- Normal(mu = c(0, 2, 0), sigma = c(1, 1, 2))
matplot(x, t(distributions3::pdf(d, x)), type = "l",
  lty = 1, col = c(1, 2, 4), lwd = 2, xlab = "x", ylab = "Density")
legend("topleft", format(d), lty = 1, col = c(1, 2, 4), lwd = 2, bty = "n")

## Normal families
f_default  <- family(Normal())
f_constr   <- family(Normal(mu = 0, sigma = NA))
f_logmu    <- family(Normal(), links = c(mu = "log", sigma = "log"))
f_numeric  <- family(Normal(), score = FALSE, hessian = FALSE, regression = FALSE)

## compare parameters and their links
f_default
f_constr
f_logmu

## compare score when provided or not (i.e., later done numerically)
f_default$score
f_numeric$score

## model daily maximum temperature in New York
air <- transform(airquality, Yearday = 120 + seq_along(Temp))
## analytic vs. numeric score and hessian
m_analytic <- gamlss2(Temp ~ s(Yearday) | ., data = air, family = f_default)
m_numeric  <- gamlss2(Temp ~ s(Yearday) | ., data = air, family = f_numeric)

## analytic model fits properly, numeric model misses smooth sigma effect
logLik(m_analytic)
logLik(m_numeric)
plot(m_analytic)
plot(m_numeric)

## re-fit default family (same as m_analytic above)
m <- gamlss2(Temp ~ s(Yearday) | ., data = air, family = Normal)

## illustrate different mid-month predictions: 
## - full distribution
## - 95th percentile (degrees F)
## - probability of exceeding 86 degrees F (30 C)
nd <- subset(air, Day == 15, select = c(Month, Yearday))
nd$dist <- predict(m, newdata = nd)
nd$q95 <- quantile(nd$dist, 0.95)
nd$p86 <- cdf(nd$dist, 86, lower.tail = FALSE)
nd

## simulate data for regression
set.seed(6020)
n <- 300
x <- sort(runif(n, -pi, pi))
d <- Normal(mu = sin(x), sigma = exp(-1 + cos(x)))
y <- random(d, 1)

## estimate model with default family
m <- gamlss2(y ~ s(x) | s(x), family = Normal)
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

