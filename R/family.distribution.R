## auxiliary function for checking whether dedicated S3 methods are available
hasS3method <- function (method, classes) {
  any(sapply(classes, function(cls) {
    tryCatch(is.function(getS3method(method, class = cls)), error = function(e) FALSE)
  }))
}

## shortcut to allow family extraction not only from distributions3 objects but also distributions3 generators 
family.function <- function(object, ...) {
  object <- object()
  family(object, ...)
}

## S3 method for generating a gamlss2.family from a distribution object (from distributions3)
family.distribution <- function(object, links, score = TRUE, hessian = FALSE, update = FALSE, expected = FALSE, initialize = NULL, ...) {
  ## distributions3 class
  cl <- class(object)
  d <- setdiff(cl, "distribution")

  ## parameter names
  n0 <- length(object) == 0L
  if (length(object) > 1L) object <- object[1L]
  object <- unclass(object)
  nams <- names(object)

  ## create distribution object, possibly with fixed parameters
  if (!n0 && any(na <- sapply(object, is.na)) && any(!na)) {
    fix <- object[!na]
    nams <- nams[na]
    create_distribution <- function(par) {
      n <- length(par[[1L]])
      structure(c(par, lapply(fix, rep.int, times = n)), class = cl)
    }
  } else {
    create_distribution <- function(par) structure(par, class = cl)
  }

  ## process links and initialization
  if (is.null(names(links)) || !all(nams %in% names(links))) {
    stop("'links' must be a named vector or list providing links for ", paste(nams, collapse = ", "))
  }
  links <- links[nams]
  
  if (!is.null(initialize)) {
    if (!is.list(initialize) || is.null(names(initialize))) {
      warning("'initialize' must be a named list providing initializations for ", paste(nams, collapse = ", "))
      initialize <- NULL
    } else {
      initialize <- initialize[names(initialize) %in% nams]
      if (length(initialize) == 0L) initialize <- NULL
    }
  }

  ## score and hessian methods available?
  has_score <- hasS3method("score", d)
  has_hessian <- hasS3method("hessian", d)
  if (is.logical(update)) update <- update && has_score && has_hessian

  distributions3_family(d[1L],
    links = links,
    score = score && has_score,
    hessian = hessian && has_hessian,
    update = update,
    expected = expected,
    initialize = initialize,
    create_distribution = create_distribution,
    ...)
}

## S3 methods for generating a gamlss2.family from gamlss.dist objects
## (either a gamlss.family or a GAMLSS distribution)
family.GAMLSS <- function(object, ...) {
  .gamlss_family <- function (x) get(attr(object, "family")[1L], asNamespace("gamlss.dist"))()
  object <- .gamlss_family(object)
  NextMethod()
}

family.gamlss.family <- function(object, score = TRUE, hessian = FALSE, ...) {
  ## links specifications
  links <- unlist(object[endsWith(names(object), "link")])
  names(links) <- gsub(".link", "", names(links), fixed = TRUE)
  
  ## initialize functions
  initialize <- lapply(names(links), function(p) {
    function(y, ...) as.numeric(eval(object[[paste0(p, ".initial")]]))
  })
  names(initialize) <- names(links)
  
  ## distributions3 class
  create_distribution <- function(par) structure(par, class = c("GAMLSS", "distribution"), family = object$family)

  ## process "GAMLSS" distributions3 object but preserve original gamlss.dist family name
  fam <- distributions3_family("GAMLSS", links = links, score = score, hessian = hessian,
    create_distribution = create_distribution, type = tolower(object$type), initialize = initialize, ...)
  fam$gamlss.dist <- object$family
  return(fam)
}

## workhorse function
distributions3_family <- function(distribution, links, score = TRUE, hessian = FALSE, update = FALSE, expected = FALSE, create_distribution = "structure",
  type = NULL, valid_response = NULL, initialize = NULL, ...) {

  ## distribution class/generator
  if (!is.character(distribution)) stop("'distribution' must be a character corresponding to a distribution class and generator function")

  ## links must be provided as named vector or list (with matching names)
  links <- as.list(links)
  if (!is.list(links) || is.null(names(links))) stop("'links' must be a named vector or list providing the link for each distribution parameter")
  nams <- names(links)
  for (n in nams) {
    if (is.character(links[[n]])) links[[n]] <- make.link2(links[[n]])
    if (is.function(links[[n]])) links[[n]] <- links[[n]]()
    stopifnot(inherits(links[[n]], "link-glm"))
  }

  ## default strategies for creating distributions3 objects
  if (is.character(create_distribution)) create_distribution <- match.arg(create_distribution, c("structure", "do.call"))

  ## check for extra arguments
  xtra <- list(...)
  if (length(xtra) > 0L) {
    nams <- setdiff(nams, names(xtra))
    if (is.character(create_distribution) && create_distribution == "structure") {
      warning("'create_distribution' must be a function or set to 'do.call' for distributions with extra arguments")
      create_distribution <- "do.call"
    }
  }

  ## create distributions3 object from parameter list
  d3 <- if (is.function(create_distribution)) {
    create_distribution
  } else if (is.character(create_distribution) && create_distribution == "structure") {
      function(par) structure(par, class = c(distribution, "distribution"))
  } else if (is.character(create_distribution) && create_distribution == "do.call") {
      function(par) do.call(distribution, c(par, xtra))
  } else {
    stop("'create_distribution' must either be a function(par) or a character string")
  }
  
  ## set up family list
  rval <- list(
    "family"   = distribution,
    "names"    = nams,
    "links"    = links,
    "log_likelihood"   = function(par, y, ...) {
      d <- d3(par)
      sum(log_pdf(d, y, elementwise = length(d) > 1L, ...))
    },
    "mu"       = function(par, ...) mean(d3(par), ...),
    "pdf"      = function(par, y, log = FALSE) {
      d <- d3(par)
      if(log) log_pdf(d, y, elementwise = length(d) > 1L) else
        pdf(d, y, elementwise = length(d) > 1L)
    },
    "cdf"      = function(par, y, ...) {
      d <- d3(par)
      cdf(d, y, elementwise = length(d) > 1L, ...)
    },
    "random"   = function(par, n) random(d3(par), n),
    "quantile" = function(par, p) {
      d <- d3(par)
      quantile(d, p, elementwise = length(d) > 1L)
    },
    "crps"     = function(par, y, ...) sum(scoringRules::crps(d3(par), y, elementwise = TRUE, ...)),
    "mean"     = function(par) mean(d3(par)),
    "variance" = function(par) variance(d3(par)),
    "skewness" = function(par) skewness(d3(par)),
    "kurtosis" = function(par) kurtosis(d3(par)),
    "create_distribution" = d3
  )

  ## prefer the native distribution support when its class provides one.
  if(hasS3method("support", distribution))
    rval$support <- function(par, ...) support(d3(par), drop = FALSE, ...)

  ## add score function if desired and available
  has_score <- hasS3method("score", distribution)
  if (score && has_score) rval$score <- function(par, y, which, ...) {
    lnk <- links[[which]]
    eta <- lnk$linkfun(par[[which]])
    score(d3(par), y, which = which, ...) * lnk$mu.eta(eta)
  }

  ## add hessian function if desired and available
  has_hessian <- hasS3method("hessian", distribution)
  if (hessian && has_hessian) rval$hessian <- function(par, y, which, ...) {
    lnk <- links[[which]]
    eta <- lnk$linkfun(par[[which]])
    par <- d3(par)
    h <- hessian(par, y, which = which, expected = expected, ...)
    if (expected) {      
      h * lnk$mu.eta(eta)^2
    } else {
      h * lnk$mu.eta(eta)^2 + score(par, y, which = which, ...) * lnk$mu.eta2(eta)
    }
  }

  ## add Newton/Fisher update function if desired and available
  if (is.function(update)) {
    rval$update <- update
  } else if (is.logical(update) && update && has_score && has_hessian) {
    rval$update <- if (expected) {
      function(par, y, eta, which) { ## FIXME: update(par, y, eta, which) -> list(eta, weights)
        lnk <- links[[which]]
        mu.eta <- lnk$mu.eta(eta)
        par <- d3(par)

        s <- score(par, y, which = which)
        score <- deriv_checks(s * mu.eta, is.weight = FALSE)

        h <- hessian(par, y, which = which, expected = expected)
        hessian <- if (expected) {
          h * mu.eta^2
        } else {
          h * mu.eta^2 + s * lnk$mu.eta2(eta)
        }
        hessian <- deriv_checks(hessian, is.weight = TRUE)

        list(
          eta = eta + 1/hessian * score,
          weights = hessian
        )
      }
    }
  }

  ## family elements that are difficult to infer automatically
  rval$valid_response <- if (is.null(valid_response)) function(x) TRUE else valid_response
  if (!is.null(type)) rval$type <- match.arg(type, c("continuous", "discrete")) ## FIXME: further types allowed?
  if (!is.null(initialize) && is.list(initialize)) {
    initialize <- initialize[names(initialize) %in% nams]
    if (length(initialize) > 0L) rval$initialize <- initialize
  }

  ## return classed list
  class(rval) <- "gamlss2.family"
  return(rval)
}

## -----------------------------------------------------------------------------

## Compute location-scale starts in standardized units to avoid overflow and
## preserve small, nonzero scales. Only degenerate samples need a fallback.
initial_scale <- function(y, robust = FALSE) {
  magnitude <- max(abs(y))
  if (magnitude == 0) return(1)
  z <- y/magnitude
  scale <- if (robust) diff(quantile(z, c(0.25, 0.75)))/2 else sd(z)
  if (robust && scale == 0) scale <- mean(abs(z - median(z)))
  if (!is.finite(scale) || scale <= 0) scale <- sqrt(.Machine$double.eps)
  max(.Machine$double.xmin, min(scale * magnitude, .Machine$double.xmax))
}

family.Normal <- function(object, links = NULL, initialize = NULL, score = TRUE, hessian = TRUE, expected = TRUE, ...) {
  if (is.null(links)) links <- c(mu = "identity", sigma = "log")
  if (is.null(initialize)) initialize <- list(
    mu = function(y, ...) y/2 + mean(y)/2,
    sigma = function(y, ...) 0 * y + initial_scale(y))
  if (isFALSE(initialize)) initialize <- NULL
  NextMethod(object, links = links, initialize = initialize, score = score, hessian = hessian, expected = expected, ...)
}

family.Poisson <- function(object, links = NULL, initialize = NULL, ...) {
  if (is.null(links)) links <- c(lambda = "log")
  if (is.null(initialize)) initialize <- list(
    lambda = function(y, ...) pmax(y/2 + mean(y)/2, 1e-8))
  if (isFALSE(initialize)) initialize <- NULL
  NextMethod(object, links = links, initialize = initialize,
    type = "discrete",
    valid_response = function(x) all(is.finite(x) & x >= 0 & x == floor(x)), ...)
}

family.Bernoulli <- function(object, links = NULL, initialize = NULL, ...) {
  if (is.null(links)) links <- c(p = "logit")
  if (is.null(initialize)) initialize <- list(p = function(y, ...) (y + 0.5)/2)
  if (isFALSE(initialize)) initialize <- NULL
  NextMethod(object, links = links, initialize = initialize, type = "discrete",
    valid_response = function(x) all(is.finite(x) & x %in% c(0, 1)), ...)
}

## internal convenience function for checking "links" and "initialize" arguments
.null_or_has_mu <- function(x) is.null(x) || ("mu" %in% names(x))

family.NegativeBinomial <- function(object, links = NULL, initialize = NULL, ..., regression = TRUE) {

  ## switch to regression specification (mu rather than p) by default
  if (regression && length(object) == 0L && .null_or_has_mu(links) && .null_or_has_mu(initialize)) {
    object <- structure(list(mu = numeric(), size = numeric()), class = c("NegativeBinomial", "distribution"))
  }

  ## default links and initialization for all parameters (subset is done in NextMethod)
  if (is.null(links)) links <- c(p = "logit", mu = "log", size = "log")
  if (is.null(initialize)) {
    ## use a mean-dependent upper size bound targeting 1% excess variance.
    initial_size <- function(y) {
      if (!any(y > 0)) return(100)
      mu <- max(mean(y), 1e-8)
      upper <- max(100, 100 * min(mu, .Machine$double.xmax/100))
      if (mean((y - mu)^2) <= mu) return(upper)
      objective <- function(eta) {
        -sum(dnbinom(y, size = exp(eta), mu = mu, log = TRUE))
      }
      interval <- log(c(1e-8, upper))
      eta <- optimize(objective, interval = interval, tol = 1e-6)$minimum
      candidates <- c(eta, interval)
      exp(candidates[which.min(vapply(candidates, objective, numeric(1L)))])
    }
    initialize <- list(
      mu = function(y, ...) 0 * y + max(mean(y), 1e-8),
      p = function(y, ...) {
        size <- initial_size(y)
        p <- plogis(log(size) - log(max(mean(y), 1e-8)))
        0 * y + min(1 - .Machine$double.eps, max(.Machine$double.eps, p))
      },
      size = function(y, ...) 0 * y + initial_size(y))
  }
  if (isFALSE(initialize)) initialize <- NULL
  
  ## finite non-negative count?
  valid_count <- function(x) all(is.finite(x) & x >= 0 & x == floor(x))

  ## pass on to family.distribution
  NextMethod(object, links = links, initialize = initialize, type = "discrete", valid_response = valid_count, ...)
}

family.Gamma <- function(object, links = NULL, initialize = NULL, ..., regression = TRUE) {
  if (regression && length(object) == 0L && .null_or_has_mu(links) && .null_or_has_mu(initialize)) {
    object <- structure(list(mu = numeric(), sigma = numeric()), class = c("GammaR", "distribution"))
    return(family(object, links = NULL, initialize = NULL, ...))
  }
  if (is.null(links)) links <- c(shape = "log", rate = "log")
  if (is.null(initialize)) {
    ## Log-moment shape estimate followed by two Newton corrections.
    initial <- function(y) {
      z <- log(y)
      z <- z - max(z)
      ## Bound concentration also for constant and nearly constant responses.
      d <- max(log(mean(exp(z))) - mean(z), 1e-8)
      shape <- min(5e7, (3 - d + sqrt((d - 3)^2 + 24 * d))/(12 * d))
      for (i in 1:2) {
        candidate <- shape - (log(shape) - digamma(shape) - d)/(1/shape - trigamma(shape))
        if (is.finite(candidate) && candidate > 0) shape <- min(candidate, 5e7)
      }
      return(shape)
    }
    initialize <- list(
      shape = function(y, ...) 0 * y + initial(y),
      rate = function(y, ...) 0 * y + min(initial(y)/mean(y), .Machine$double.xmax))
  }
  if (isFALSE(initialize)) initialize <- NULL
  NextMethod(object, links = links, initialize = initialize, type = "continuous",
    valid_response = function(x) all(is.finite(x) & x > 0), ...)
}

family.GammaR <- function(object, links = NULL, initialize = NULL, ...) {
  if (is.null(links)) links <- c(mu = "log", sigma = "log")
  if (is.null(initialize)) {
    initialize <- list(
      mu = function(y, ...) { (y + mean(y)) / 2 },
      sigma = function(y, ...) { rep(1, length(y)) }
    )
  }
  if (isFALSE(initialize)) initialize <- NULL
  NextMethod(object, links = links, initialize = initialize, type = "continuous",
    valid_response = function(x) all(is.finite(x) & x > 0), ...)
}

family.LogNormal <- function(object, links = NULL, initialize = NULL, ...) {
  if (is.null(links)) links <- c(log_mu = "identity", log_sigma = "log")
  if (is.null(initialize)) initialize <- list(
    log_mu = function(y, ...) 0 * y + mean(log(y)),
    log_sigma = function(y, ...) 0 * y + max(sqrt(mean((log(y) - mean(log(y)))^2)), .Machine$double.eps^0.5))
  if (isFALSE(initialize)) initialize <- NULL
  NextMethod(object, links = links, initialize = initialize, type = "continuous",
    valid_response = function(x) all(is.finite(x) & x > 0), ...)
}

family.Beta <- function(object, links = NULL, initialize = NULL, ...) {
  if (is.null(links)) links <- c(alpha = "log", beta = "log")
  if (is.null(initialize)) {
    ## Moment estimates followed by five joint, damped Newton updates.
    initial <- function(y) {
      mu <- mean(y)
      v <- mean((y - mu)^2)
      phi <- if (v > 0) min(1e6, max(0.01, mu * (1 - mu)/v - 1)) else 1e6
      par <- c(mu, 1 - mu) * phi
      logs <- c(mean(log(y)), mean(log1p(-y)))
      ll <- function(par) lgamma(sum(par)) - sum(lgamma(par)) + sum((par - 1) * logs)
      value <- ll(par)
      for (i in 1:5) {
        s <- digamma(sum(par)) - digamma(par) + logs
        h <- diag(trigamma(par)) - trigamma(sum(par))
        delta <- tryCatch(drop(solve(h, s)), error = function(e) c(NA_real_, NA_real_))
        if (any(!is.finite(delta))) break
        accepted <- FALSE
        for (j in 0:19) {
          candidate <- par + delta/2^j
          if (all(is.finite(candidate)) && all(candidate > 0)) {
            ## Apply the precision bound to refinements as well as the seed.
            if (sum(candidate) > 1e6) candidate <- candidate * (1e6/sum(candidate))
            next.value <- ll(candidate)
            if (is.finite(next.value) && next.value >= value - 1e-12) {
              par <- candidate
              value <- next.value
              accepted <- TRUE
              break
            }
          }
        }
        if (!accepted) break
      }
      return(par)
    }
    initialize <- list(
      alpha = function(y, ...) 0 * y + initial(y)[[1L]],
      beta = function(y, ...) 0 * y + initial(y)[[2L]])
  }
  if (isFALSE(initialize)) initialize <- NULL
  NextMethod(object, links = links, initialize = initialize, type = "continuous",
    valid_response = function(x) all(is.finite(x) & x > 0 & x < 1), ...)
}

family.Weibull <- function(object, links = NULL, initialize = NULL, ...) {
  if (is.null(links)) links <- c(shape = "log", scale = "log")
  if (is.null(initialize)) {
    ## Refine the log-moment shape and obtain its profile-likelihood scale.
    initial <- function(y) {
      z <- log(y)
      mu <- mean(z)
      v <- mean((z - mu)^2)
      shape <- min(1e4, max(1e-4, pi/sqrt(6 * v)))
      z <- z - mu
      for (i in 1:3) {
        w <- shape * z
        w <- exp(w - max(w))
        w <- w/sum(w)
        m <- sum(w * z)
        s <- 1/shape - m
        h <- -1/shape^2 - sum(w * (z - m)^2)
        candidate <- shape - s/h
        if (is.finite(candidate) && candidate > 0) shape <- min(1e4, max(1e-4, candidate))
      }
      w <- shape * z
      scale <- exp(mu + (max(w) + log(mean(exp(w - max(w)))))/shape)
      return(c(shape, scale))
    }
    initialize <- list(
      shape = function(y, ...) 0 * y + initial(y)[[1L]],
      scale = function(y, ...) 0 * y + initial(y)[[2L]])
  }
  if (isFALSE(initialize)) initialize <- NULL
  NextMethod(object, links = links, initialize = initialize, type = "continuous",
    valid_response = function(x) all(is.finite(x) & x > 0), ...)
}

family.Binomial <- function(object, links = NULL, initialize = NULL, ...) {
  ## default: if no size specified, use size = 1
  if (length(object) == 0L) object <- structure(list(p = NA_real_, size = 1L), class = c("Binomial", "distribution"))

  ## treat size as fixed extra parameter, retain only p as distribution parameter
  size <- object$size
  if (!all(!is.na(size) & size >= 0 & is.finite(size) & size == floor(size))) {
    stop("'size' must be a vector of finite, non-negative counts")
  }
  if (all(size == size[1L])) size <- size[1L]
  object$size <- NULL
  object <- object[1L]

  ## add size again when setting up distributions3 object
  create_distribution <- function(par) {
    n <- length(par[[1L]])
    if (length(size) == 1L) size <- rep.int(size, n)
    if (n != length(size)) {
      warning(sprintf("no 'size' vector of length %s available, use size = 1 instead", n))
      size <- rep.int(1L, n)
    }
    structure(c(par, list(size = size)), class = c("Binomial", "distribution"))
  }

  ## default links and initialization
  if (is.null(links)) links <- c(p = "logit")
  if (is.null(initialize)) initialize <- list(p = function(y, ...) (y + 0.5)/(size + 1))
  if (isFALSE(initialize)) initialize <- NULL
  valid_binomial <- function(x) (length(size) == 1L || length(size) == length(x)) && all(is.finite(x) & x >= 0 & x <= size & x == floor(x))

  ## set up family
  rval <- distributions3_family("Binomial",
    links = links,
    initialize = initialize,
    type = "discrete",
    valid_response = valid_binomial,
    create_distribution = create_distribution,
    ...)
  rval$family <- "Binomial " ## FIXME: to keep gamlss2 from making get_y_bd() computations
  return(rval)
}

family.Exponential <- function(object, links = NULL, initialize = NULL, ..., regression = TRUE) {
  if (regression && length(object) == 1L && object$rate == 1L && .null_or_has_mu(links) && .null_or_has_mu(initialize)) {
    object <- structure(list(mu = numeric()), class = c("ExponentialR", "distribution"))
    return(family(object, links = NULL, initialize = NULL, ...))
  }
  if (is.null(links)) links <- c(rate = "log")
  if (is.null(initialize)) initialize <- list(
    rate = function(y, ...) {
      mu <- mean(y)
      if (mu == 0) mu <- 1e-8
      0 * y + 1/max(mu, .Machine$double.xmin)
    })
  if (isFALSE(initialize)) initialize <- NULL
  NextMethod(object, links = links, initialize = initialize, type = "continuous",
    valid_response = function(x) all(is.finite(x) & x >= 0), ...)
}

family.ExponentialR <- function(object, links = NULL, initialize = NULL, ...) {
  if (is.null(links)) links <- c(mu = "log")
  if (is.null(initialize)) initialize <- list(
    mu = function(y, ...) {
      (y + mean(y)) / 2
    })
  if (isFALSE(initialize)) initialize <- NULL
  NextMethod(object, links = links, initialize = initialize, type = "continuous",
    valid_response = function(x) all(is.finite(x) & x >= 0), ...)
}

family.Logistic <- function(object, links = NULL, initialize = NULL, ...) {
  if (is.null(links)) links <- c(location = "identity", scale = "log")
  if (is.null(initialize)) initialize <- list(
    location = function(y, ...) y/2 + mean(y)/2,
    scale = function(y, ...) 0 * y + max(initial_scale(y) * sqrt(3)/pi, .Machine$double.xmin))
  if (isFALSE(initialize)) initialize <- NULL
  NextMethod(object, links = links, initialize = initialize, type = "continuous",
    valid_response = function(x) all(is.finite(x)), ...)
}

family.Cauchy <- function(object, links = NULL, initialize = NULL, ...) {
  if (is.null(links)) links <- c(location = "identity", scale = "log")
  if (is.null(initialize)) initialize <- list(
    location = function(y, ...) 0 * y + median(y),
    scale = function(y, ...) 0 * y + initial_scale(y, robust = TRUE))
  if (isFALSE(initialize)) initialize <- NULL
  NextMethod(object, links = links, initialize = initialize, type = "continuous",
    valid_response = function(x) all(is.finite(x)), ...)
}

family.SinhArcsinh <- function(object, links = NULL, initialize = NULL, ..., regression = TRUE) {
  if (regression && length(object) == 1L) {
    return(family(object, hessian = TRUE, regression = FALSE))
  }
  if (is.null(links)) links <- c(mu = "identity", sigma = "log", nu = "log", tau = "log")
  if (is.null(initialize)) initialize <- list(
    mu = function(y, ...) y/2 + mean(y)/2,
    sigma = function(y, ...) 0 * y + max(initial_scale(y)/5, .Machine$double.xmin),
    nu = function(y, ...) rep(0.5, length(y)),
    tau = function(y, ...) rep(0.5, length(y)))
  if (isFALSE(initialize)) initialize <- NULL
  NextMethod(object, links = links, initialize = initialize, type = "continuous",
    valid_response = function(x) all(is.finite(x)), ...)
}

family.StudentsT <- function(object, links = NULL, initialize = NULL, ...) {
  if (is.null(links)) links <- c(df = "log")
  if (is.null(initialize)) initialize <- list(
    df = function(y, ...) rep(10, length(y)))
  if (isFALSE(initialize)) initialize <- NULL
  NextMethod(object, links = links, initialize = initialize, type = "continuous",
    valid_response = function(x) all(is.finite(x)), ...)
}


## countreg & pscl -------------------------------------------------------------

family.HurdlePoisson <- function(object, links = NULL, initialize = NULL, valid_response = NULL, ...) {
  if (is.null(links)) links <- c(pi = "logit", lambda = "log")
  if (is.null(initialize)) initialize <- list(
    pi = function(y) 0 * y + mean(y > 0),
    lambda = function(y, ...) pmax(y/2 + mean(y)/2, 1e-8))
  if (isFALSE(initialize)) initialize <- NULL
  if (is.null(valid_response)) valid_response = function(x) all(is.finite(x) & x >= 0 & x == floor(x))
  NextMethod(object, links = links, initialize = initialize, type = "discrete", valid_response = valid_response, ...)
}

family.ZIPoisson <- function(object, links = NULL, initialize = NULL, valid_response = NULL, ...) {
  if (is.null(links)) links <- c(pi = "logit", lambda = "log")
  if (is.null(initialize)) initialize <- list(
    pi = function(y) 0 * y + mean(y <= 0),
    lambda = function(y, ...) pmax(y/2 + mean(y)/2, 1e-8))
  if (isFALSE(initialize)) initialize <- NULL
  if (is.null(valid_response)) valid_response = function(x) all(is.finite(x) & x >= 0 & x == floor(x))
  NextMethod(object, links = links, initialize = initialize, type = "discrete", valid_response = valid_response, ...)
}

family.ZTPoisson <- function(object, links = NULL, initialize = NULL, valid_response = NULL, ...) {
  if (is.null(links)) links <- c(lambda = "log")
  if (is.null(initialize)) initialize <- list(
    lambda = function(y, ...) pmax(y/2 + mean(y)/2, 1e-8))
  if (isFALSE(initialize)) initialize <- NULL
  if (is.null(valid_response)) valid_response = function(x) all(is.finite(x) & x >= 1 & x == floor(x))
  NextMethod(object, links = links, initialize = initialize, type = "discrete", valid_response = valid_response, ...)
}

family.HurdleNegativeBinomial <- function(object, links = NULL, initialize = NULL, valid_response = NULL, ...) {
  if (is.null(links)) links <- c(pi = "logit", mu = "log", theta = "log")
  if (is.null(initialize)) initialize <- list(
    pi = function(y) 0 * y + mean(y > 0),
    mu = function(y, ...) pmax(y/2 + mean(y)/2, 1e-8),
    theta = function(y, ...) 0 * y + mean(y^2/pmax(var(y) - mean(y), 1e-8)))
  if (isFALSE(initialize)) initialize <- NULL
  if (is.null(valid_response)) valid_response = function(x) all(is.finite(x) & x >= 0 & x == floor(x))
  NextMethod(object, links = links, initialize = initialize, type = "discrete", valid_response = valid_response, ...)
}

family.ZINegativeBinomial <- function(object, links = NULL, initialize = NULL, valid_response = NULL, ...) {
  if (is.null(links)) links <- c(pi = "logit", mu = "log", theta = "log")
  if (is.null(initialize)) initialize <- list(
    pi = function(y) 0 * y + mean(y <= 0),
    mu = function(y, ...) pmax(y/2 + mean(y)/2, 1e-8),
    theta = function(y, ...) 0 * y + mean(y^2/pmax(var(y) - mean(y), 1e-8)))
  if (isFALSE(initialize)) initialize <- NULL
  if (is.null(valid_response)) valid_response = function(x) all(is.finite(x) & x >= 0 & x == floor(x))
  NextMethod(object, links = links, initialize = initialize, type = "discrete", valid_response = valid_response, ...)
}

family.ZTNegativeBinomial <- function(object, links = NULL, initialize = NULL, valid_response = NULL, ...) {
  if (is.null(links)) links <- c(mu = "log", theta = "log")
  if (is.null(initialize)) initialize <- list(
    mu = function(y, ...) pmax(y/2 + mean(y)/2, 1e-8),
    theta = function(y, ...) 0 * y + mean(y^2/pmax(var(y) - mean(y), 1e-8)))
  if (isFALSE(initialize)) initialize <- NULL
  if (is.null(valid_response)) valid_response = function(x) all(is.finite(x) & x >= 1 & x == floor(x))
  NextMethod(object, links = links, initialize = initialize, type = "discrete", valid_response = valid_response, ...)
}


## crch ------------------------------------------------------------------------

family.CensoredNormal <- function(object, links = NULL, initialize = NULL, valid_response = NULL, ...) {
  ## length should be 0 or 1
  n0 <- length(object) == 0L
  if (length(object) > 1L) object <- object[1L]

  ## censoring points should not be included in family
  cl <- class(object)
  object <- unclass(object)
  if (n0) {
    object$mu <- object$sigma <- NA_real_
    object$left <- -Inf
    object$right <- Inf
  } else if(!any(sapply(object, is.na))) {
    object$mu <- object$sigma <- NA_real_
  }
  if (is.na(object$left) || is.na(object$right)) stop("'left' and 'right' censoring points should not be included in the model parameters")
  class(object) <- cl

  ## family defaults
  if (is.null(links)) links <- c(mu = "identity", sigma = "log")

  if (is.null(initialize)) initialize <- list(
    mu = function(y, ...) y/2 + mean(y)/2,
    sigma = function(y, ...) 0 * y + initial_scale(y))
  if (isFALSE(initialize)) initialize <- NULL

  if (is.null(valid_response)) valid_response <- function(x) all(is.finite(x) & x >= object$left & x <= object$right)

  NextMethod(object, links = links, initialize = initialize, valid_response = valid_response, ...)
}

family.TruncatedNormal <- function(object, links = NULL, initialize = NULL, valid_response = NULL, ...) {
  ## length should be 0 or 1
  n0 <- length(object) == 0L
  if (length(object) > 1L) object <- object[1L]

  ## truncation points should not be included in family
  cl <- class(object)
  object <- unclass(object)
  if (n0) {
    object$mu <- object$sigma <- NA_real_
    object$left <- -Inf
    object$right <- Inf
  } else if(!any(sapply(object, is.na))) {
    object$mu <- object$sigma <- NA_real_
  }
  if (is.na(object$left) || is.na(object$right)) stop("'left' and 'right' truncation points should not be included in the model parameters")
  class(object) <- cl

  ## family defaults
  if (is.null(links)) links <- c(mu = "identity", sigma = "log")

  if (is.null(initialize)) initialize <- list(
    mu = function(y, ...) y/2 + mean(y)/2,
    sigma = function(y, ...) 0 * y + initial_scale(y))
  if (isFALSE(initialize)) initialize <- NULL

  if (is.null(valid_response)) valid_response <- function(x) all(is.finite(x) & x >= object$left & x <= object$right)

  NextMethod(object, links = links, initialize = initialize, valid_response = valid_response, ...)
}

family.CensoredLogistic <- function(object, links = NULL, initialize = NULL, valid_response = NULL, ...) {
  ## length should be 0 or 1
  n0 <- length(object) == 0L
  if (length(object) > 1L) object <- object[1L]

  ## censoring points should not be included in family
  cl <- class(object)
  object <- unclass(object)
  if (n0) {
    object$location <- object$scale <- NA_real_
    object$left <- -Inf
    object$right <- Inf
  } else if(!any(sapply(object, is.na))) {
    object$location <- object$scale <- NA_real_
  }
  if (is.na(object$left) || is.na(object$right)) stop("'left' and 'right' censoring points should not be included in the model parameters")
  class(object) <- cl

  ## family defaults
  if (is.null(links)) links <- c(location = "identity", scale = "log")

  if (is.null(initialize)) initialize <- list(
    location = function(y, ...) y/2 + mean(y)/2,
    scale = function(y, ...) 0 * y + initial_scale(y))
  if (isFALSE(initialize)) initialize <- NULL

  if (is.null(valid_response)) valid_response <- function(x) all(is.finite(x) & x >= object$left & x <= object$right)

  NextMethod(object, links = links, initialize = initialize, valid_response = valid_response, ...)
}

family.TruncatedLogistic <- function(object, links = NULL, initialize = NULL, valid_response = NULL, ...) {
  ## length should be 0 or 1
  n0 <- length(object) == 0L
  if (length(object) > 1L) object <- object[1L]

  ## truncation points should not be included in family
  cl <- class(object)
  object <- unclass(object)
  if (n0) {
    object$location <- object$scale <- NA_real_
    object$left <- -Inf
    object$right <- Inf
  } else if(!any(sapply(object, is.na))) {
    object$location <- object$scale <- NA_real_
  }
  if (is.na(object$left) || is.na(object$right)) stop("'left' and 'right' truncation points should not be included in the model parameters")
  class(object) <- cl

  ## family defaults
  if (is.null(links)) links <- c(location = "identity", scale = "log")

  if (is.null(initialize)) initialize <- list(
    location = function(y, ...) y/2 + mean(y)/2,
    scale = function(y, ...) 0 * y + initial_scale(y))
  if (isFALSE(initialize)) initialize <- NULL

  if (is.null(valid_response)) valid_response <- function(x) all(is.finite(x) & x >= object$left & x <= object$right)

  NextMethod(object, links = links, initialize = initialize, valid_response = valid_response, ...)
}

family.CensoredStudentsT <- function(object, links = NULL, initialize = NULL, valid_response = NULL, ...) {
  ## length should be 0 or 1
  n0 <- length(object) == 0L
  if (length(object) > 1L) object <- object[1L]

  ## censoring points should not be included in family
  cl <- class(object)
  object <- unclass(object)
  if (n0) {
    object$location <- object$scale <- object$df <- NA_real_
    object$left <- -Inf
    object$right <- Inf
  } else if(!any(sapply(object, is.na))) {
    object$location <- object$scale <- object$df <- NA_real_
  }
  if (is.na(object$left) || is.na(object$right)) stop("'left' and 'right' censoring points should not be included in the model parameters")
  class(object) <- cl

  ## family defaults
  if (is.null(links)) links <- c(location = "identity", scale = "log", df = "log")

  if (is.null(initialize)) initialize <- list(
    location = function(y, ...) y/2 + mean(y)/2,
    scale = function(y, ...) 0 * y + initial_scale(y),
    df = function(y, ...) 0 * y + 10)
  if (isFALSE(initialize)) initialize <- NULL

  if (is.null(valid_response)) valid_response <- function(x) all(is.finite(x) & x >= object$left & x <= object$right)

  NextMethod(object, links = links, initialize = initialize, valid_response = valid_response, ...)
}

family.TruncatedStudentsT <- function(object, links = NULL, initialize = NULL, valid_response = NULL, ...) {
  ## length should be 0 or 1
  n0 <- length(object) == 0L
  if (length(object) > 1L) object <- object[1L]

  ## truncation points should not be included in family
  cl <- class(object)
  object <- unclass(object)
  if (n0) {
    object$location <- object$scale <- object$df <- NA_real_
    object$left <- -Inf
    object$right <- Inf
  } else if(!any(sapply(object, is.na))) {
    object$location <- object$scale <- object$df <- NA_real_
  }
  if (is.na(object$left) || is.na(object$right)) stop("'left' and 'right' truncation points should not be included in the model parameters")
  class(object) <- cl

  ## family defaults
  if (is.null(links)) links <- c(location = "identity", scale = "log", df = "log")

  if (is.null(initialize)) initialize <- list(
    location = function(y, ...) y/2 + mean(y)/2,
    scale = function(y, ...) 0 * y + initial_scale(y),
    df = function(y, ...) 0 * y + 10)
  if (isFALSE(initialize)) initialize <- NULL

  if (is.null(valid_response)) valid_response <- function(x) all(is.finite(x) & x >= object$left & x <= object$right)

  NextMethod(object, links = links, initialize = initialize, valid_response = valid_response, ...)
}


## betareg ---------------------------------------------------------------------

family.BetaR <- function(object, links = NULL, initialize = NULL, valid_response = NULL, ...) {
  if (is.null(links)) links <- c(mu = "logit", phi = "log")

  if (is.null(initialize)) initialize <- list(
    mu = function(y, ...) y/2 + mean(y)/2,
    phi = function(y, ...) {
      n <- length(y)
      yhat <- y/2 + mean(y)/2
      s <- initial_scale(y)
      yhat * (1 - yhat)/(n * s^2) - 1/n})
  if (isFALSE(initialize)) initialize <- NULL

  if (is.null(valid_response)) valid_response <- function(x) all(x > 0 & x < 1)

  NextMethod(object, links = links, initialize = initialize, ...)
}

family.XBeta <- function(object, links = NULL, initialize = NULL, valid_response = NULL, ...) {
  if (is.null(links)) links <- c(mu = "logit", phi = "log", nu = "log")

  if (is.null(initialize)) initialize <- list(
    mu = function(y, ...) y/2 + mean(y)/2,
    phi = function(y, ...) {
      n <- length(y)
      yhat <- y/2 + mean(y)/2
      s <- initial_scale(y)
      yhat * (1 - yhat)/(n * s^2) - 1/n},
    nu = function(y, ...) 0 * y + mean(y <= 0 | y >= 1))
  if (isFALSE(initialize)) initialize <- NULL

  if (is.null(valid_response)) valid_response <- function(x) all(x >= 0 & x <= 1)

  NextMethod(object, links = links, initialize = initialize, ...)
}

family.XBetaX <- function(object, links = NULL, initialize = NULL, valid_response = NULL, ...) {
  if (is.null(links)) links <- c(mu = "logit", phi = "log", nu = "log")

  if (is.null(initialize)) initialize <- list(
    mu = function(y, ...) y/2 + mean(y)/2,
    phi = function(y, ...) {
      n <- length(y)
      yhat <- y/2 + mean(y)/2
      s <- initial_scale(y)
      yhat * (1 - yhat)/(n * s^2) - 1/n},
    nu = function(y, ...) 0 * y + mean(y <= 0 | y >= 1))
  if (isFALSE(initialize)) initialize <- NULL

  if (is.null(valid_response)) valid_response <- function(x) all(x >= 0 & x <= 1)

  NextMethod(object, links = links, initialize = initialize, ...)
}

family.Beta4 <- function(object, links = NULL, initialize = NULL, valid_response = NULL, ...) {
  ## length should be 0 or 1
  n0 <- length(object) == 0L
  if (length(object) > 1L) object <- object[1L]

  ## minimum/maximum should not be included in family
  cl <- class(object)
  object <- unclass(object)
  if (n0) {
    object$mu <- object$phi <- NA_real_
    object$theta1 <- 0
    object$theta2 <- 1
  } else if(!any(sapply(object, is.na))) {
    object$mu <- object$phi <- NA_real_
  }
  if (is.na(object$theta1) || is.na(object$theta2)) stop("minimum 'theta1' and maximum 'theta2' should not be included in the model parameters")
  class(object) <- cl

  ## family defaults
  if (is.null(links)) links <- c(mu = "logit", phi = "log")

  if (is.null(initialize)) initialize <- list(
    mu = function(y, ...) {
      y <- (y - object$theta1)/(object$theta2 - object$theta1)
      y/2 + mean(y)/2},
    phi = function(y, ...) {
      y <- (y - object$theta1)/(object$theta2 - object$theta1)
      n <- length(y)
      yhat <- y/2 + mean(y)/2
      s <- initial_scale(y)
      yhat * (1 - yhat)/(n * s^2) - 1/n})
  if (isFALSE(initialize)) initialize <- NULL

  if (is.null(valid_response)) valid_response <- function(x) all(x > object$theta1 & x < object$theta2)

  NextMethod(object, links = links, initialize = initialize, ...)
}

family.Beta01 <- function(object, links = NULL, initialize = NULL, valid_response = NULL, ...) {
  if (is.null(links)) links <- c(mu = "logit", phi = "log", p0 = "logit", p1 = "logit")

  if (is.null(initialize)) initialize <- list(
    mu = function(y, ...) y/2 + mean(y)/2,
    phi = function(y, ...) {
      n <- length(y)
      yhat <- y/2 + mean(y)/2
      s <- initial_scale(y)
      yhat * (1 - yhat)/(n * s^2) - 1/n},
    p0 = function(y, ...) 0 * y + mean(y <= 0),
    p1 = function(y, ...) 0 * y + mean(y >= 1))
  if (isFALSE(initialize)) initialize <- NULL

  if (is.null(valid_response)) valid_response <- function(x) all(x >= 0 & x <= 1)

  NextMethod(object, links = links, initialize = initialize, ...)
}
