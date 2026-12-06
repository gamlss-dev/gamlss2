\name{JR}
\alias{JR}
\alias{jr}

\title{Joint REML Estimation}

\description{Fit a GAMLSS model by joint Laplace approximate REML.}

\usage{
## optimizer function
JR(x, y, specials, family, offsets,
  weights, start, xterms, sterms, control)

## refit function
jr(object, trace = TRUE, ...)
}

\arguments{
  \item{x, y, specials, family, offsets, weights, start, xterms, sterms, control}{
    Model components passed by \code{gamlss2()}.}
  \item{object}{A fitted \code{gamlss2} model retaining its design matrices.}
  \item{trace}{Print the final joint REML result.}
  \item{\dots}{Named joint REML control overrides.}
}

\details{
  Function \code{JR()} jointly estimates model coefficients and smoothing
  parameters using Laplace approximate REML. Use \code{optimizer = JR} in
  \code{\link{gamlss2}} or \code{jr(fit)} to update an existing model.

  The initial fit is obtained using \code{\link{RS}} or \code{\link{CG}}.
  Smooth terms must have quadratic penalties. Fixed smoothing parameters
  and \code{fx = TRUE} smooths are supported. Automatic ridge penalization,
  term selection, and fixed distributional parameters are not supported.

  The following control arguments can be specified in
  \code{\link{gamlss2_control}} or passed to \code{jr()}:
  \itemize{
    \item \code{jr.inner}: Function, the optimizer for the initial fit.
      Default is \code{RS}.
    \item \code{jr.outer.maxit}: Integer, maximum number of smoothing
      parameter iterations. Default is \code{60}.
    \item \code{jr.outer.maxeval}: Integer, maximum number of REML
      evaluations. Default is \code{150}.
    \item \code{jr.eps}: Numeric, relative coefficient step tolerance.
      Default is \code{1e-8}.
    \item \code{jr.maxit}: Integer, maximum number of
      coefficient iterations per objective evaluation. Default is \code{100}.
  }
  Arguments \code{eps} and \code{maxit} control the initial RS/CG fit.

  If joint REML fails, the initial fit is retained and the reason is stored
  in \code{reml.failure}. Check \code{isTRUE(fit$jr$converged)} before using
  joint covariance estimates.

  For local REML updates and other smoothing parameter selection methods,
  see \code{\link{gamlss2_smoothing}}.
}

\value{
  A fitted \code{gamlss2} model with joint REML results in \code{fit$jr}.
}

\seealso{
  \code{\link{RS}}, \code{\link{gamlss2_control}},
  \code{\link{gamlss2_smoothing}}, \code{\link{vcov.gamlss2}}
}

\examples{\dontrun{
m <- gamlss2(Ozone ~ s(Temp) + s(Wind) | s(Temp),
  data = airquality, family = Gamma)

plot(m)

m <- jr(m)
vcov(m, unconditional = TRUE)
}}

\keyword{models}

