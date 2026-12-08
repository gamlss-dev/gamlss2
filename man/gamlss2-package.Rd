\name{gamlss2-package}
\alias{gamlss2-package}

\docType{package}

\title{Flexible Distributional Regression Using Generalized Additive Models for Location, Scale, and Shape}

\description{
  Next generation infrastructure for generalized additive models for
  location, scale, and shape (GAMLSS) and distributional regression
  more generally. The package provides a fresh reimplementation of
  the classic \pkg{gamlss} package while being more modular and
  facilitating the creation of advanced terms and models.
}

\details{
  \pkg{gamlss2} is a fresh implementation of distributional regression
  methods using generalized additive models for location, scale, and
  shape (GAMLSS, Rigby and Stasinopoulos 2005), first implemented in
  the classic \pkg{gamlss} package (Stasinopoulos and Rigby 2007). See
  Merder et al. (2026) for an overview of the methods implemented
  and Umlauf et al. (2025) for a brief introduction to the package.
  
  The principal function is \code{\link{gamlss2}}. It fits separate additive
  predictors for each parameter of a response distribution.
  Distribution families can be defined directly but are best set up based on
  \pkg{distributions3} probability distribution objects (including a convenience
  interface to the classic \pkg{gamlss.dist} families).
  The additive predictors can include linear terms, smooth terms from \pkg{mgcv},
  and user-defined model terms (see \code{\link{specials}}).
  Fitting algorithms can be selected through \code{\link{gamlss2_control}}.
  Many standard methods for fitted model objects are provided, including
  \code{summary}, \code{predict}, \code{plot}, and other diagnostics.
  Predictions are provided as full probability \pkg{distributions3} objects
  by default (see \code{\link{predict.gamlss2}}), from which probabilities,
  quantiles, moments, and other quantities can be computed.

  \packageIndices{gamlss2}
}

\author{
  Nikolaus Umlauf,
  Mikis Stasinopoulos,
  Robert Rigby,
  Achim Zeileis,
  Reto Stauffer,
  Gillian Heller,
  Fernanda de Bastiani,
  Andreas Mayr.

  Maintainer: Nikolaus Umlauf \email{Nikolaus.Umlauf@uibk.ac.at}.
}

\keyword{package}

\references{
Merder J, Rigby R, Mayr A, Heller G, Kneib T, Umlauf N, De Bastiani F, Stauffer R, Tonkin J, Logothetis N, Zeileis A, Stasinopoulos DM (2026).
  \dQuote{Distributional Regression Using Generalized Additive Models for Location, Scale and Shape.}
  \emph{Nature Reviews Methods Primers}, \bold{6}(1), 49.
  \doi{10.1038/s43586-026-00498-z}

Rigby RA, Stasinopoulos DM (2005).
  \dQuote{Generalized Additive Models for Location, Scale and Shape (with Discussion).}
  \emph{Journal of the Royal Statistical Society, Series C (Applied Statistics)}, \bold{54}(3), 507--554.
  \doi{10.1111/j.1467-9876.2005.00510.x}

Stasinopoulos DM, Rigby RA (2007).
  \dQuote{Generalized Additive Models for Location Scale and Shape (GAMLSS) in R.}
  \emph{Journal of Statistical Software}, \bold{23}(7), 1--46.
  \doi{10.18637/jss.v023.i07}

Umlauf N, Stasinopoulos DM, De Bastiani F, Heller G, Kneib T, Mayr A, Rigby R, Stauffer R, Zeileis A (2025).
  \dQuote{gamlss2: The Next Generation of Distributional Regression}.
  In O'Sullivan D, Sweeney J, Moghaddam S, Burke K (eds.).
  \emph{Proceedings of the 39th International Workshop on Statistical Modelling}, 312--317.
  Department of Mathematics and Statistics, University of Limerick, Limerick, Ireland.
  \url{https://iwsm2025.ie/wp-content/uploads/2025/07/IWSM2025_Limerick_Proceedings.pdf}
}

\seealso{
  \code{\link{gamlss2}}, \code{\link{fake_formula}}
}
