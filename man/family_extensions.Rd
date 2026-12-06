\name{family_extensions}
\alias{family_extensions}
\alias{distribution_modifiers}
\alias{transform_family}
\alias{logit_family}
\alias{truncate_family}
\alias{censor_family}
\alias{inflate_family}
\alias{hurdle_family}
\alias{round_family}

\title{Extend Distribution Families}

\description{
  Extends an existing distribution family by transforming, conditioning,
  coarsening, or adding point masses. The resulting
  \code{"gamlss2.family"} objects can be used directly in
  \code{\link{gamlss2}} models, and family extensions can be nested to
  compose several operations.
}

\usage{
transform_family(family = Normal, transform, inverse, log_jacobian,
  increasing = TRUE, support = c(-Inf, Inf), valid_response = NULL,
  name = NULL)

logit_family(family = Normal)

truncate_family(family = Normal, lower = -Inf, upper = Inf,
  include = c(FALSE, TRUE), numhessian = FALSE)

censor_family(family = Normal, lower = -Inf, upper = Inf)

inflate_family(family = Normal, at = 0)

hurdle_family(family = Poisson, at = 0)

round_family(family = Normal, digits = 0L)
}

\arguments{
  \item{family}{
    A distribution or family accepted by the \pkg{gamlss2} family
    infrastructure, such as \code{Normal} or \code{Poisson}, or another modified
    family.
  }
  \item{transform}{
    A fixed monotone function mapping observations from the base scale to
    the response scale.
  }
  \item{inverse}{
    The inverse function of \code{transform}.
  }
  \item{log_jacobian}{
    A function returning the logarithm of the absolute derivative of
    \code{inverse}, evaluated on the response scale.
  }
  \item{increasing}{
    Logical. Is \code{transform} increasing?
  }
  \item{support}{
    Numeric vector with the two response-scale support bounds. These bounds
    are also used when evaluating the CDF outside the transformed support.
  }
  \item{valid_response}{
    Optional function returning logical values that indicate whether
    observations lie in the transformed support.
  }
  \item{name}{
    Optional character string used as the extended family label.
  }
  \item{lower, upper}{
    Fixed lower and upper boundaries. For \code{truncate_family()}, each
    can be a scalar or an observation-specific numeric vector. Two vectors
    must have the same length; a scalar is recycled to match the other bound.
    \code{censor_family()} requires scalar boundaries. For
    \code{censor_family()}, leaving both at their infinite defaults constructs
    an observation-specific right-censored family for a \code{Surv} response.
  }
  \item{include}{
    Logical vector of length two indicating whether the lower and upper
    truncation boundaries are retained. The default interval is
    \eqn{(lower, upper]}.
  }
  \item{numhessian}{
    Logical. Should the hessian be numerically approximated?
  }
  \item{at}{
    One or more fixed inflation points, or one fixed hurdle point.
  }
  \item{digits}{
    Integer number of decimal places retained by rounding.
  }
}

\details{
  For a fixed monotone transformation \eqn{Y = g(X)},
  \code{transform_family} uses
  \deqn{\log f_Y(y) = \log f_X(g^{-1}(y)) + \log |d g^{-1}(y) / dy|.}
  Increasing and decreasing transformations are supported. The convenience
  function \code{logit_family} constructs the logistic push-forward,
  which has strict support \eqn{0 < Y < 1}.
  Exact zeros and ones are not valid observations for this
  continuous transformation.

  The function \code{truncate_family} conditions the base distribution on
  the interval selected by \code{lower}, \code{upper}, and \code{include}.
  Its density or probability mass is divided by the probability of the
  retained interval. Fitting uses the truncated score with the base family's
  working weights, avoiding unstable smoothing updates based on
  observation-dependent curvature. These weights are an optimization
  approximation, not the Fisher information of the truncated distribution.
  The \code{score} and \code{hessian} functions retain the derivatives of
  the truncated log-density on the link scale.

  With vector truncation boundaries, each interval corresponds to one row.
  Non-scalar parameters and evaluation points must have the same length as
  the boundaries; scalar parameters, responses, and probabilities are
  broadcast over the intervals. The \code{random(par, n)} function requires
  \code{n} to equal the number of intervals and draws one value per interval.
  For fitting, bounds must match the final response length and order.
  Perform subsetting and missing-value removal before constructing the
  family. Bound vectors are not automatically subset, reordered, or replaced
  by \code{newdata}. To evaluate other rows, construct a family with the
  corresponding bounds and use its methods with the predicted parameters.

  With at least one finite boundary,
  \code{censor_family} observes
  \deqn{Y = \min(\max(X, lower), upper)}
  and consequently creates point masses at finite censoring boundaries.
  With both boundaries left infinite, it instead accepts a right-censored
  \code{survival::Surv(time, status)} response. An observed event contributes
  the base density or mass at \code{time}; a censored observation contributes
  the base survival probability beyond \code{time}.

  For inflation points \eqn{c_j}, \code{inflate_family} constructs
  \deqn{F(y) = \pi_0 F_0(y) + \sum_j \pi_j I(c_j \le y).}
  Natural base-distribution mass at an inflation point is retained. The
  appended parameters \code{pi1}, \code{pi2}, and so on have log links and
  represent positive odds \eqn{w_j} relative to the base component, not
  probabilities. Thus,
  \deqn{\pi_0 = \frac{1}{1 + \sum_j w_j}, \qquad \pi_j = \frac{w_j}{1 + \sum_\ell w_\ell}.}
  This is the baseline-odds parameterization also used by
  \code{\link{mixture_family}}. Quantiles account for every probability jump.

  The function \code{hurdle_family} instead constructs
  \deqn{F(y) = \pi_1 I(c \le y) + \pi_0 F_0(y \mid X \ne c).}
  Here \code{pi1} is also the odds \eqn{w_1}, so the hurdle probability is
  \eqn{w_1/(1 + w_1)}. This is the complete mass at \eqn{c}, including when
  the base distribution already assigns positive mass to that point.

  The function \code{round_family} uses intervals centered on a decimal grid
  and is restricted to continuous base distributions. Its quantile and
  random-number functions follow R's \code{round()} convention. For fixed,
  user-defined intervals, see \code{\link{discretize_family}}.

  Inflated, hurdle, and fixed-bin families provide exact means and variances
  when the required base-family moments are available. Censored and rounded moments
  requiring unavailable partial moments report an error.

  Continuous distributions with added point masses provide randomized
  quantile residuals. Bounds, atom locations, breaks, and transformations
  are fixed when the family is constructed. Other extensions requiring
  numerical normalization or derivatives during fitting are not provided.
}

\value{
  An object of class \code{"gamlss2.family"}. Existing base-family parameters
  retain their names, order, and links. Inflation and hurdle families append
  positive-odds parameters named \code{pi1}, \code{pi2}, and so on.
}

\seealso{
  \code{\link{gamlss2}}, \code{\link{gamlss2.family}},
  \code{\link{discretize_family}}, \code{\link{mixture_family}},
  \code{\link{distributions3_family}}
}

\examples{\dontrun{## simulate data
set.seed(6020)
n <- 300
x <- sort(runif(n, -3, 3))

## logistic transformation of a normal distribution
fam <- logit_family(Normal)
y <- fam$random(list(mu = sin(x), sigma = exp(-1 + cos(x))), n)
hist(y)
m <- gamlss2(y ~ s(x) | s(x), family = fam)
plot(m)

## zero-truncated Poisson distribution
fam <- truncate_family(Poisson, lower = 0)
y <- fam$random(list(lambda = exp(1/2 + sin(x))), n)
m <- gamlss2(y ~ s(x), family = fam)

## small helper for plotting fitted quantiles
fq <- function(model) {
  dist <- predict(model)
  matlines(x,
    quantile(dist, probs = c(0.05, 0.5, 0.95)),
      lty = 1, lwd = 2, col = 4
  )
}

plot(x, y)
fq(m)

## observation-specific truncation intervals
lower <- 10 + 2 * sin(x)
upper <- 30 + cos(x)
fam <- truncate_family(Normal, lower = lower, upper = upper)
y <- fam$random(list(mu = 20 + 2 * sin(x), sigma = 3), n)
m <- gamlss2(y ~ s(x) | 1, family = fam)
dist <- predict(m)
head(quantile(dist, probs = c(0.1, 0.5, 0.9)))

plot(x, y)
fq(m)

## normal distribution censored at both boundaries
fam <- censor_family(Normal, lower = -1, upper = 1)
y <- fam$random(list(mu = sin(x), sigma = exp(-1 + cos(x))), n)
hist(y)
m <- gamlss2(y ~ s(x) | s(x), family = fam)
plot(m)
plot(x, y)
fq(m)

## zero-inflated Poisson distribution
fam <- inflate_family(Poisson, at = 0)
## pi1 is the added-mass odds; its mixture probability is plogis(cos(x))
y <- fam$random(list(lambda = exp(1/2 + sin(x)), pi1 = exp(-1 + cos(x))), n)
barplot(table(y))
m <- gamlss2(y ~ s(x) | s(x), family = fam)
plot(m)
plot(x, y)
fq(m)

## zero-hurdle Poisson distribution
fam <- hurdle_family(Poisson, at = 0)
## pi1 is the hurdle odds; the probability of zero is plogis(cos(x))
y <- fam$random(list(lambda = exp(1/2 + sin(x)), pi1 = exp(cos(x))), n)
barplot(table(y))
m <- gamlss2(y ~ s(x) | s(x), family = fam)
plot(m)
plot(x, y)
fq(m)

## decimal rounding
fam <- round_family(Normal, digits = 1)
y <- fam$random(list(mu = sin(x), sigma = exp(-1 + cos(x))), n)
m <- gamlss2(y ~ s(x) | s(x), family = fam)
plot(m)
plot(m, which = "resid")
}}

\keyword{distribution}
\keyword{models}
\keyword{regression}

