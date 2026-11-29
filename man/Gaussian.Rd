\name{Gaussian}
\alias{Gaussian}

\title{Gaussian Distribution}

\description{
  The Gaussian family for continuous responses with an identity link for
  the mean \code{mu} and a log link for the standard deviation \code{sigma}.
}

\usage{
Gaussian(...)
}

\arguments{
  \item{\dots}{Optional link names for \code{mu} and \code{sigma}, in that
    order. The fast update assumes the default links.}
}

\details{
  The family's \code{update(par, y, eta, which)} function calls a C routine
  that computes the working response and weights together for the parameter
  named by \code{which}. It illustrates how to implement fast updates for
  a custom family by returning both as a list with components \code{eta}
  and \code{weights}.
}

\value{
  An object of class \code{"gamlss2.family"} for use with \code{\link{gamlss2}}.
}

\seealso{
  \code{\link{gamlss2.family}}, \code{\link{gamlss2}}
}

\examples{
## model mean stopping distance and its
## standard deviation as functions of speed
m <- gamlss2(dist ~ speed | speed, data = cars, family = Gaussian)
}

\keyword{regression}
\keyword{models}
\keyword{distribution}

