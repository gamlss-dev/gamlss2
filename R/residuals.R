## Residuals.
residuals.gamlss2 <- function(object,
  type = c("quantile", "response", "parameter"), newdata = NULL, ...)
{
  family <- family(object)
  if(is.null(family$type))
    family$type <- "continuous"

  ## If there is a residuals function in the family
  ## object, use this function.
  if(!is.null(family$residuals)) {
    res <- family$residuals(object, type = type, ...)
    if(length(class(res)) < 2) {
      if(inherits(res, "numeric"))
        class(res) <- c("gamlss2.residuals", class(res))
    }
  } else {
    type <- match.arg(type)

    ## Get the response.
    object$y <- if(is.null(newdata)) {
      model.response(model.frame(object, keepresponse = TRUE))
    } else {
      model.response(model.frame(object, keepresponse = TRUE, data = newdata))
    }

    if(is.null(object$y)) {
      rn <- response_name(object)
      object$y <- if(is.null(newdata)) {
        model.frame(object, keepresponse = TRUE)[, rn]
      } else {
        model.frame(object, keepresponse = TRUE, data = newdata)[, rn]
      }
    }

    if(inherits(object$y, "factor")) {
      if(nlevels(object$y) == 2L) {
        object$y <- as.integer(object$y) - 1L
      } else {
        object$y <- as.integer(object$y)
      }
    }

    if(is.null(object$y))
      stop("response variable is missing, cannot compute residuals!")

    nobs <- nrow(object$y)
    y <- if(is.data.frame(object$y)) {
      if(ncol(object$y) < 2) {
        object$y[[1]]
      } else object$y
    } else {
      object$y
    }

    ## Check for binomial families.
    if(family$family %in% .bi.list) {
      fenv <- environment(family[["d"]])
      ybd <- get_y_bd(y)
      y <- ybd$y
      fenv$bd <- ybd$bd
    }

    ## Predict parameters.
    par <- predict(object, drop = FALSE, newdata = newdata, type = "parameter", ...)

    ## Randomized quantile residuals.
    if(type == "quantile") {
      if(!is.null(family$rqres)) {
        res <- family$rqres(par = par, y = y)
      } else {
        if(is.null(family$cdf)) {
          type <- "response"
          warning(paste("no $cdf() function in family '", family$family,
            "', cannot compute quantile residuals, computing response resdiuals instead!", sep = ""))
        } else {
          discrete <- FALSE
          if(!is.null(family$type)) {
            if(tolower(family$type) == "discrete")
              discrete <- TRUE
          }
          if(family$family == "binomial")
            discrete <- TRUE

          ## Discrete case.
          if(discrete) {
            ymin <- min(y, na.rm = TRUE)
            a <- family$cdf(par = par, y = ifelse(y == ymin, y, y - 1))
            a <- ifelse(y == ymin, 0, a)
            b <- family$cdf(par = par, y = y)
            u <- runif(length(y), a, b)
            u <- ifelse(u > 0.999999, u - 1e-16, u)
            u <- ifelse(u < 1e-06, u + 1e-16, u)
            res <- qnorm(u)
          } else {
            if(family$type == "mixed") {
              mass.p <- list(...)$mass.p
              prob.mp <- list(...)$prob.mp

              if(is.null(dim(mass.p)))
                mass.p <- matrix(mass.p, ncol = 1L)
              if(is.null(dim(prob.mp)))
                prob.mp <- matrix(prob.mp, ncol = 1L)

              if(ncol(mass.p) != ncol(prob.mp))
                stop()

              res <- family$cdf(par = par, y = y)
              for(j in mass.p) {
                i <- which(y == j)
                if(j == 1) {
                  pj <- 1
                }
              }
            } else {
              ## Continuous case.
              prob <- family$cdf(par = par, y = y)
              thres <- 0.999999999999999
              prob[prob > thres] <- thres
              prob[prob < (1 - thres)] <- 1 - thres
              res <- qnorm(prob)
            }
          }
        }
      }

      if(length(ix <- which(!is.finite(res))) > 0L) {
        res[ix] <- qnorm(family$cdf(par = par[ix, , drop = FALSE], y = y[ix], log = TRUE), log.p = TRUE)
      }

      if(any(isnf <- !is.finite(res))) {
        warning("non finite quantiles from probabilities, set to NA!")
        res[isnf] <- NA
      }

      attr(res, "type") <- "quantile"
    }

    ## Response residuals.
    if(type == "response") {
      mu <- if(is.null(family$mean)) {
        function(par, ...) { par[[1]] }
      } else family$mean
      res <- y - mu(par)
      attr(res, "type") <- "response"
    }

    ## FIXME: residuals for one parameter.
    if(type == "parameter") {
      stop("Not implemented yet!")
    }
   
    class(res) <- c("gamlss2.residuals", class(res))
  }

  if(any(j <- !is.finite(res)))
    res[j] <- NA

  return(res)
}

plot.gamlss2.residuals <- function(x, which = NULL, spar = TRUE, ...)
{
  if(is.null(which))
    which <- c("hist-resid", "qq-resid", "wp-resid")
  which.match <- c("hist-resid", "qq-resid", "wp-resid")
  if(!is.character(which)) {
    if(any(which > 3L))
      which <- which[which <= 3L]
    which <- which.match[which]
  } else which <- which.match[grep2(tolower(which), which.match, fixed = TRUE)]
  if(length(which) > length(which.match) || !any(which %in% which.match))
    stop("argument which is specified wrong!")

  if(spar) {
    owd <- par(no.readonly = TRUE)
    on.exit(par(owd))
    par(mfrow = c(1, length(which)))
  }

  if("hist-resid" %in% which)
    plot_hist(x, ...)

  if("qq-resid" %in% which)
    plot_qq(x, ...)

  if("wp-resid" %in% which)
    plot_wp(x, ...)

  invisible(NULL)
}
