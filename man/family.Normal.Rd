\name{family.Normal}
\alias{family-Normal}

\title{Normal Distribution Family}

\description{
  Create a Normal (Gaussian) family for \code{\link{gamlss2}} with separate
  predictors for the conditional mean and standard deviation.
}

\usage{
\method{family}{Normal}(object, links = NULL, initialize = NULL, ...)
}

\arguments{
  \item{object}{A \code{\link[distributions3]{Normal}} object. Use
    \code{Normal()} to model both parameters. To fix one parameter, supply
    its value and set the parameter to be modeled to \code{NA},
    for example \code{Normal(mu = NA, sigma = 1)}.}
  \item{links}{A named vector or list with a link for each modeled
    parameter. Use \code{NULL} for the defaults in the parameter table.
    See \code{\link{make.link2}} for link specifications.}
  \item{initialize}{A named list of functions of the form
    \code{function(y, ...)} returning starting values on the parameter
    scale, one per observation. Use \code{NULL} for the family defaults
    or \code{FALSE} to omit family-specific initialization.}
  \item{...}{Arguments passed to \code{\link{family.distribution}},
    including controls for the score, Hessian, and fitting updates.}
}

\details{
\subsection{Applications}{
  Use the Normal family for continuous responses whose conditional
  distributions are approximately symmetric and bell-shaped with light
  tails. For example, the mean and variability of daily maximum temperature
  may change over the summer. In calibration studies, a scale predictor
  can describe differences in precision between instruments.
}

\subsection{Parameters}{
\tabular{lllll}{
\strong{Parameter} \tab \strong{Symbol} \tab \strong{Interpretation} \tab \strong{Range} \tab \strong{Default link} \cr
\code{mu} \tab \eqn{\mu}{mu} \tab Mean \tab \eqn{(-\infty, \infty)}{(-Inf, Inf)} \tab identity \cr
\code{sigma} \tab \eqn{\sigma}{sigma} \tab Standard deviation \tab \eqn{(0, \infty)}{(0, Inf)} \tab log
}
}

\subsection{Distribution}{
  The Normal distribution has support on the whole real line and density

  \deqn{f(y) = \frac{1}{\sigma\sqrt{2\pi}}\exp\left(-\frac{(y-\mu)^2}{2\sigma^2}\right).}{f(y) = exp(-(y - mu)^2 / (2 * sigma^2)) / (sigma * sqrt(2 * pi)).}

  Let \eqn{\Phi}{Phi} denote the standard Normal cumulative distribution
  function. The distribution function and the quantile function for
  \eqn{0 \lt p \lt 1} are

  \deqn{F(y) = \Phi((y-\mu)/\sigma), \qquad Q(p) = \mu + \sigma \Phi^{-1}(p).}{F(y) = Phi((y - mu) / sigma),  Q(p) = mu + sigma * Phi^(-1)(p).}

  The mean, median, and mode equal \eqn{\mu}{mu}. The variance is
  \eqn{\sigma^2}{sigma^2}. Skewness and excess kurtosis are both zero.
}

\subsection{Regression}{
  With the default links, \code{y ~ s(x) | z} models the mean as a smooth
  function of \code{x} and the log standard deviation as a linear function
  of \code{z}.
  For a numeric \code{z} with coefficient \eqn{\beta}{beta}, a one-unit
  increase in \code{z} multiplies the standard deviation by
  \eqn{\exp(\beta)}{exp(beta)}. The simple formula \code{y ~ s(x)} estimates a
  common standard deviation.

  The default starting values are \eqn{(y_i + \bar{y})/2}{(y[i] + mean(y))/2}
  for \code{mu} and the sample standard deviation for \code{sigma}, with a
  positive fallback for degenerate samples. By default, fitting uses the
  analytic score from \pkg{distributions3} and a numerical Hessian.
}
}

\value{
  A \code{\link{gamlss2.family}} object for use in \code{\link{gamlss2}}.
  For the default specification, \code{family = Normal} is shorthand for
  \code{family = family(Normal())}.
}

\seealso{
  \code{\link[distributions3]{Normal}} for distribution objects and
  \code{\link[stats:Normal]{dnorm}} for base R functions.
  Related distributions include \code{\link[distributions3]{Logistic}}
  and \code{\link[distributions3]{LogNormal}}.

  \code{\link{family.distribution}}, \code{\link{gamlss2}},
  \code{\link{predict.gamlss2}}.
}

\examples{
## compare a change in mean with a change in standard deviation
x <- seq(-6, 6, length.out = 201)
d <- Normal(mu = c(0, 2, 0), sigma = c(1, 1, 2))
cols <- c(1, 2, 4)
matplot(x, t(distributions3::pdf(d, x)), type = "l",
  lty = 1:3, col = cols, lwd = 2, xlab = "x", ylab = "Density")
legend("topleft", format(d), lty = 1:3, col = cols, lwd = 2, bty = "n")

\dontrun{
## daily maximum temperature in New York
air <- transform(airquality, day_index = seq_along(Temp))

## fit a spline for the mean and a linear trend for log(sigma)
fam <- family(Normal())
m <- gamlss2(Temp ~ s(day_index, k = 6) | ., data = air, family = fam)

## predict the distribution and 95th percentile (degrees F)
nd <- subset(air, Day == 15, select = c(Month, day_index))
nd$dist <- predict(m, newdata = nd)
nd$q95 <- quantile(nd$dist, 0.95)
nd

## exceedence probabilities
nd$p85 <- 1 - cdf(nd$dist, 85)
nd

## random numbers
set.seed(1328)
y <- random(d, 1000)
hist(y)

## simulate data for regression
set.seed(6020)
n <- 300
x <- sort(runif(n, -pi, pi))
d <- Normal(mu = sin(x), sigma = exp(-1 + cos(x)))
y <- random(d, 1)

## Normal family with expected Hessian
fam <- family(Normal(), hessian = TRUE, expected = TRUE)

## estimate model
m <- gamlss2(y ~ s(x) | s(x), family = fam)

## estimated quantiles
dist <- predict(m)
qu <- quantile(dist, probs = seq(0.01, 0.99, by = 0.01))

plot(x, y, ylim = range(y, qu))
matlines(x, qu, col = adjustcolor(4, 0.3), lwd = 2, lty = 1)

## add mean function
lines(mean(dist) ~ x, col = 2, lwd = 3)
}
}

\keyword{distribution}
\keyword{regression}

