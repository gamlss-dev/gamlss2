\name{term_effects}
\alias{term_effects}
\alias{term_effects.gamlss2}

\title{Extract Model Term Effects from GAMLSS Models}

\description{
  Extracts partial effects and corresponding uncertainty intervals from a
  fitted \code{gamlss2} model. The term effects are mainly used for plotting.
}

\usage{
term_effects(x, data = NULL, ...)

\method{term_effects}{gamlss2}(x, data = NULL, ...)
}

\arguments{
  \item{x}{An object of class \code{"gamlss2"}.}
  \item{data}{An optional data frame used to construct the effects. By default,
    the model frame of \code{x} is used.}
  \item{\dots}{Further arguments controlling uncertainty intervals, including
    \code{interval}, \code{level}, \code{method}, and \code{nsim}.}
}

\value{
  A list of class \code{"term_effects"} whose \code{effects} component is a named
  list of partial-effect data frames. Each data frame contains covariate values
  and fitted effects (\code{fit}), with interval bounds (\code{lower} and
  \code{upper}) when available.
}

\seealso{
  \code{\link{gamlss2}}, \code{\link{plot.gamlss2}}
}

\examples{\dontrun{## estimate model
m <- gamlss2(dist ~ s(speed), data = cars, family = Gamma)

## extract term_effects
r <- term_effects(m)
names(r$effects)

## plot estimated effects
plot(r)
}}

\keyword{models}
\keyword{regression}

