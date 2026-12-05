\name{special_terms} 
\alias{special_terms}
\alias{special_fit}
\alias{special_predict}
\alias{specials}

\title{Special Model Terms for GAMLSS}

\description{
  The \pkg{gamlss2} package provides an interface for special model terms whose
  fitting is not handled by the standard linear or smooth-term machinery.
  Examples include neural networks, trees, or forests. A special term is expected
  to provide its own fitting and prediction methods so that it can be updated
  within the \code{\link{RS}} or \code{\link{CG}} backfitting algorithms.
}

\usage{
## generic fitting method
special_fit(x, \dots)

## generic predict method
special_predict(x, \dots)

## extractor function for fitted special terms
specials(object, parameter = NULL, terms = NULL, elements = NULL, ...)
}

\arguments{
  \item{x}{A model term object as supplied in the formula in the \code{\link{gamlss2}} call.}
  \item{object}{A fitted \code{\link{gamlss2}} object.}
  \item{parameter}{Character or integer selecting the distribution parameter
    whose fitted special terms should be extracted.}
  \item{terms}{Character or integer, specifies the special model terms that should be extracted.}
  \item{elements}{Character, specifies which elements of a fitted special term should be
    extracted. If \code{elements = "names"}, the corresponding element names are extracted.}
  \item{\dots}{Arguments needed for the \code{special_fit()} function to facilitate the
    fitting of the model term, see the details. Similarly, for the \code{special_predict()} function,
    the \code{\dots} argument encompasses the objects for computing predictions for the model term.}
}

\details{
  To implement a new special term, define:
  \enumerate{
    \item a constructor function that is used inside the model formula,
    \item a corresponding \code{special_fit()} method,
    \item and a corresponding \code{special_predict()} method.
  }

  The constructor function should collect the information needed for fitting,
  such as the model formula, the variables, and any control arguments. If the
  constructor has a new special name, this name must be registered via the
  \code{specials} argument of \code{\link{fake_formula}}. In the example below,
  this is not necessary because \code{"n"} is already registered.

  The following paragraphs describe the expected arguments and return values of
  the fitting and prediction methods.

  A method for \code{special_fit()} has the following arguments:
  \itemize{
    \item \code{x}: The special model term object, containing all the data for fitting.
    \item \code{z}: The current working response/residual from the backfitting step.
    \item \code{w}: The current working weights from the backfitting step.
    \item \code{y}: The response vector/matrix, e.g., used to evaluate the log-likelihood.
    \item \code{eta}: The current named list of predictors.
    \item \code{j}: Character, the parameter name for which the model term needs to be updated.
    \item \code{family}: The family object of the model, see \code{\link{gamlss2.family}}.
    \item \code{control}: A named list of control arguments, see \code{\link{gamlss2_control}}.
  }
  Only the first three arguments are required to set up a special model term;
  all remaining arguments are optional. The function must at least return a
  named list containing the component \code{"fitted.values"} in order to work
  with \code{\link{RS}} and \code{\link{CG}}.
  In practice, useful return components are:
  \itemize{
    \item \code{"fitted.values"}: Required. Numeric vector of fitted contributions of the special term.
    \item Additional fitted objects: Optional. For example, the fitted model object itself,
      degrees of freedom, or quantities needed for prediction.
    \item \code{"transfer"}: Optional. Information that should be passed from one backfitting
      iteration to the next.
  }

  A method for \code{special_predict()} has the following arguments:
  \itemize{
    \item \code{x}: Depending on the return value of function \code{special_fit()}, the
      fitted model term object, see the examples.
    \item{data}: The data for which predictions should be computed.
    \item{se.fit}: Logical, should standard errors of the predictions be computed.
  }
  The function \code{special_predict()} should return fitted contributions for
  the supplied \code{data}. The minimal valid return value is a numeric vector.
  If \code{se.fit = TRUE}, the method may instead return a data frame with a
  column named \code{"fit"} and optional columns such as \code{"lower"} and
  \code{"upper"} when interval information is available.
}

\seealso{
  \code{\link{gamlss2}},
  \code{\link{cf}}, \code{\link{ct}}, \code{\link{elm}},
  \code{\link{fk}}, \code{\link{gnet}}, \code{\link{im}},
  \code{\link{la}}, \code{\link{lin}}, \code{\link{lo}},
  \code{\link{ms}}, \code{\link{n}}, \code{\link{pb}},
  \code{\link{re}}, \code{\link{si}}, \code{\link{tree}},
  \code{\link{user}}
}

\examples{
## note: this is a quite long example,
##       to showcase the complete workflow
##
## special term for neural networks,
## the constructor function is used in the formula
## when calling gamlss2()
n <- function(formula, ...)
{
  stopifnot(requireNamespace("nnet"))

  ## list for setting up the special model term
  st <- list()

  ## list of control arguments
  ctr <- list(...)
  if(is.null(ctr$size))
    ctr$size <- 50
  if(is.null(ctr$maxit))
    ctr$maxit <- 1000
  if(is.null(ctr$decay))
    ctr$decay <- 0.1
  if(is.null(ctr$trace))
    ctr$trace <- FALSE
  if(is.null(ctr$MaxNWts))
    ctr$MaxNWts <- 10000
  if(is.null(ctr$scale))
    ctr$scale <- TRUE

  ## put all information together
  st$control <- ctr
  st$formula <- formula
  st$term <- all.vars(formula)
  st$label <- paste0("n(", paste0(gsub(" ", "", as.character(formula)), collapse = ""), ")")
  st$data <- model.frame(formula)

  ## scale per default!
  if(ctr$scale) {
    sx <- list()
    for(j in colnames(st$data)) {
      if(!is.factor(st$data[[j]])) {
        sx[[j]] <- range(st$data[[j]])
        st$data[[j]] <- (st$data[[j]] - sx[[j]][1]) / diff(sx[[j]])
      }
    }
    st$scalex <- sx
  }

  ## assign the "special" class and the new class "n"
  class(st) <- c("special", "n")

  return(st)
}

## set up the special "n" model term fitting function
special_fit.n <- function(x, z, w, control, ...)
{
  ## model formula needs to be updated
  .fnns <- update(x$formula, response_z ~ .)

  ## assign current working response
  x$data$response_z <- z
  x$data$weights_w <- w

  ## possible weights from last iteration
  Wts <- list(...)$transfer$Wts

  ## estimate model
  nnc <- parse(text = paste0('nnet::nnet(formula = .fnns, data = x$data, weights = weights_w,',
      'size = x$control$size, maxit = x$control$maxit, decay = x$control$decay,',
      'trace = x$control$trace, MaxNWts = x$control$MaxNWts, linout = TRUE',
      if(!is.null(Wts)) ', Wts = Wts)' else ')'))

  rval <- list("model" = eval(nnc))

  ## get the fitted.values
  rval$fitted.values <- predict(rval$model)

  ## transferring the weights for the next backfitting iteration
  ## note, "transfer" can be used to transfer anything from one
  ## iteration to the next
  rval$transfer <- list("Wts" = rval$model$wts)

  ## center fitted values
  rval$shift <- mean(rval$fitted.values)
  rval$fitted.values <- rval$fitted.values - rval$shift

  ## degrees of freedom
  rval$edf <- length(coef(rval$model))

  ## possible scaling
  rval$scalex <- x$scalex

  ## assign class for predict method
  class(rval) <- "n.fitted"

  return(rval)
}

## finally, the predict method
special_predict.n.fitted <- function(x, data, se.fit = FALSE, ...)
{
  if(!is.null(x$scalex)) {
    for(j in names(x$scalex)) {
      data[[j]] <- (data[[j]] - x$scalex[[j]][1]) / diff(x$scalex[[j]])
    }
  }
  p <- predict(x$model, newdata = data, type = "raw")
  p <- p - x$shift
  if(se.fit)
    p <- data.frame("fit" = p)
  return(p)
}

\dontrun{## example with data
data("HarzTraffic", package = "gamlss2")

## specify the model formula
f <- bikes ~ n(yday,decay=0.01) | .

## estimate model,
## set the seed for reproducibility
## note, data should be scaled!
set.seed(123)
m1 <- gamlss2(f, data = HarzTraffic, family = NegativeBinomial)

## visualize estimated effects
plot(m1, which = "effects")

## plot diagnostics
plot(m1, which = "resid")

## predict quantiles
nd <- data.frame("yday" = 0:364)
nd$dist <- predict(m1, newdata = nd)
pq <- quantile(nd$dist, probs = c(0.05, 0.5, 0.95))

## plot
plot(bikes ~ yday, data = HarzTraffic, pch = 19,
  col = rgb(0.1, 0.1, 0.1, alpha = 0.3))
matlines(nd$yday, pq, lwd = 2,
  lty = 1, col = 4)

## include another covariate
f <- bikes ~ n(~yday+rain,size=100,decay=0.1) | .

## estimate model
set.seed(456)
m2 <- gamlss2(f, data = HarzTraffic, family = NegativeBinomial)

## plot estimated effects
plot(m2, which = "effects")

## diagnostics
plot(m2, which = "resid")

## predict using new data
n <- 50
nd <- with(HarzTraffic, expand.grid(
  "yday" = seq(0, 364, length = n),
  "rain" = seq(min(rain), max(rain), length = n)
))

## median rent R estimate
nd$fit <- quantile(predict(m2, newdata = nd), probs = 0.5)

## visualize
library("lattice")

p1 <- wireframe(
  fit ~ yday + rain, data = nd,
  screen = list(z = 50, x = -70, y = -10),
  aspect = c(1, 0.9), drape = TRUE,
  main = "n(~yday+rain)",
  xlab = "Day of the year", ylab = "Precipitation [mm]",
  zlab = "#Bikes"
)

p2 <- levelplot(
  fit ~ yday + rain, data = nd,
  contour = TRUE,
  main = "n(~yday+rain)",
  xlab = "Day of the year",
  ylab = "Precipitation [mm]"
)

print(p1, split = c(1, 1, 2, 1), more = TRUE)
print(p2, split = c(2, 1, 2, 1), more = FALSE)

## extract fitted special terms,
## fitted NN for parameter mu
specials(m2, parameter = "mu", elements = "model")

## same for sigma
specials(m2, parameter = "sigma", elements = "model")

## return element names of fitted special term list
specials(m2, parameter = "sigma", elements = "names")
}}

\keyword{models}
\keyword{regression}
