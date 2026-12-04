\name{family.distribution}
\alias{family.distribution}
\alias{family.GAMLSS}
\alias{family.gamlss.family}
\alias{distributions3_family}
\alias{family.Normal}
\alias{family.Poisson}
\alias{family.SinhArcsinh}
\alias{family.StudentsT}

\title{Generate a 'gamlss2' Family from a 'distributions3' Object}

\description{
Set up a \code{\link{gamlss2.family}} object based on an object
inheriting from \code{"distribution"} (as provided by the \pkg{distributions3}
package).
}

\usage{
\method{family}{distribution}(
  object,
  links,
  score = TRUE,
  hessian = FALSE,
  update = FALSE,
  expected = FALSE,
  initialize = NULL,
  ...
)

\method{family}{gamlss.family}(object, score = TRUE, hessian = FALSE, ...)

\method{family}{GAMLSS}(object, ...)

\method{family}{Normal}(object, links = NULL, initialize = NULL, ...)

\method{family}{Poisson}(object, links = NULL, initialize = NULL, ...)

\method{family}{SinhArcsinh}(object, links = NULL, initialize = NULL, ...)

\method{family}{StudentsT}(object, links = NULL, initialize = NULL, ...)

distributions3_family(
  distribution,
  links,
  score = TRUE,
  hessian = FALSE,
  update = FALSE,
  expected = FALSE,
  create_distribution = "structure",
  type = NULL,
  valid.response = NULL,
  initialize = NULL,
  ...
)
}

\arguments{
\item{object}{an object specifying a distribution, typically created by
\code{\link[distributions3]{Normal}} or \code{\link[distributions3]{Binomial}}
or \code{\link[gamlss.dist]{GAMLSS}}. Additionally, a
\code{\link[gamlss.dist]{gamlss.family}} from the \pkg{gamlss.dist} package
is also supported.}

\item{links}{named vector or list. Specification of one link per parameter to
be modeled, either via a character string to be passed to \code{\link{make.link2}} or
a \code{link-gamlss2} object (inheriting from \code{link-glm}).}

\item{score}{logical. Should the \code{\link[distributions3]{score}} method for
the distribution object be used to compute the scores? If set to \code{FALSE} they are
approximated numerically.}

\item{hessian}{logical. Should the \code{\link[distributions3]{hessian}} method for
the distribution object be used to compute the Hessians? If set to \code{FALSE} they are
approximated numerically.}

\item{update}{logical or function. Should the \code{\link[distributions3]{score}} and
\code{\link[distributions3]{hessian}} methods for the distribution object be used
to compute the updates of the linear predictor and the corresponding weights?
If set to \code{FALSE} they are approximated numerically. Instead of a logical
a \code{function(par, y, eta, which)} can be provided directly.}

\item{expected}{logical. Should the expected rather than the observed Hessian
be used?}

\item{...}{arguments passed from the methods to the workhorse function
\code{distributions3_family}.}

\item{distribution}{character. Name of the class and distribution object creator,
e.g., \code{"Normal"} or \code{"Binomial"}.}

\item{create_distribution}{either a function or one of the character strings
\code{"structure"} or \code{"do.call"}. This specifies how to create a distribution object
from a (fitted) parameter list (typically from \code{\link{gamlss2}}). Either a dedicated
function can be specified or such a function is set up internally. If
\code{create_distribution = "structure"} then only the class attribute is added in
a \code{structure()} call. If set to \code{"do.call"} then the distribution object is
created via \code{do.call()} to the class creator (such as \code{\link[distributions3]{Normal}}
etc.). The latter is safer but requires much more overhead, e.g., for checking validity
of all parameters.}

\item{type}{character. Specification of the type of distribution (\code{"continuous"}
vs. \code{"discrete"}).}

\item{valid.response}{function. A \code{function(x)} returning a logical indicating whether
\code{x} is a valid response for the distribution.}

\item{initialize}{list of functions. A named list with one \code{function(y, ...)}
per parameter to be modeled, returning an initialization for this parameter with the
same length as \code{y}.}
}

\details{
Using \code{family} methods, it is possible to set up \code{\link{gamlss2.family}}
objects based on \code{distribution} objects leveraging the \pkg{distributions3}
infrastructure. The workhorse function is \code{distributions3_family} that defines
all family elements using the standard \pkg{distributions3} generics. Additionally,
dedicated methods for specific classes such as \code{GAMLSS} define further family
elements for which no standard generic functions are available (e.g., the \code{links} or
\code{initialize} functions) and then call the \code{distributions3_family}
workhorse function.

The \code{StudentsT} method models the degrees of freedom \code{df}, using a
log link and an initial value of 10 by default.

All links, including user-supplied link objects, retain the generic derivative
path. Explicitly supplying any of \code{score}, \code{hessian}, \code{update}, or
\code{expected} also retains the generic path and its requested settings.
}

\value{
A list inheriting from \code{\link{gamlss2.family}}.
}

\examples{
## fit classical Poisson GLM for FIFA goals
data("FIFA2018", package = "distributions3")
m1 <- glm(goals ~ difference, data = FIFA2018, family = poisson)

## same model as GAMLSS using family from distributions3
m2 <- gamlss2(goals ~ difference, data = FIFA2018, family = Poisson)

## same with family set up explicitly
f <- family(Poisson(), links = c(lambda = "log"))
m3 <- gamlss2(goals ~ difference, data = FIFA2018, family = f)

## compare coefficients
cbind(coef(m1), coef(m2), coef(m3))

## inspect family structure
str(f)
}
