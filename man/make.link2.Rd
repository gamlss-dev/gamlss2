\name{make.link2}
\alias{make.link2}

\title{Create a Link for Families}

\description{
  Generator for the elements of a link, namely the link function, inverse link function,
  the first and second derivative of the inverse link function, and a function for domain
  checking.
}

\usage{
make.link2(link)
}

\arguments{
  \item{link}{link specification, typically a character string. In addition to the
    links supported by \code{\link[stats]{make.link}}, there are \code{"loglog"}
    (support: 0, 1), \code{"tanhalf"} (support: \eqn{-\pi}, \eqn{\pi}),
    \code{"softplus"} (see \code{\link{softplus}}),
    \code{"rhogit"} and \code{"sigmoid"} (both with support: -1, 1). Moreover,
    \code{link} can be a function that returns a link object.}
}

\value{
  A list of class \code{"link-gamlss2"} inheriting from \code{"link-glm"} with the following components:
  \item{linkfun}{Link function \code{function(mu)}.}
  \item{linkinv}{Inverse link function \code{function(eta)}.}
  \item{mu.eta}{Derivative of the inverse link function \code{function(eta)}.}
  \item{mu.eta2}{Secnd derivative of the inverse link function \code{function(eta)}.}
  \item{valideta}{Function \code{function(eta)} that returns \code{TRUE} if \code{eta} is in the domain of \code{linkinv}.}
  \item{name}{A character string representing the name of the link function.}
}

\seealso{
  \code{\link[stats]{make.link}}, \code{\link{gamlss2}}, \code{\link{gamlss2.family}}.
}

\examples{
## character specification
make.link2("loglog")
}

