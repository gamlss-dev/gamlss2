wald_information <- function(object, unconditional = FALSE, sandwich = FALSE)
{
  if(inherits(object, "bamlss2"))
    stop("Wald intervals require an ML fit; use FUN for posterior intervals.")
  info <- vcov_information(object, method = "joint",
    unconditional = unconditional, sandwich = sandwich)
  structure(list(
    V = info$covariance,
    blocks = info$blocks,
    indices = info$indices,
    information = info,
    state = info$state,
    unconditional = unconditional, sandwich = sandwich
  ), class = "gamlss2.interval.cache")
}

## Compute only the requested prediction variances.
wald_variance <- function(A, V)
{
  vcov_variance(A, V)
}

print.gamlss2.interval.cache <- function(x, ...)
{
  cat("Reusable joint Wald covariance:", ncol(x$V), "coefficients\n")
  invisible(x)
}

predict_wald <- function(object, parameter, newdata, type, terms, drop, dots,
  level, cache, unconditional = FALSE, sandwich = FALSE)
{
  if(!is.numeric(level) || !length(level) || any(!is.finite(level)) ||
      any(level <= 0 | level >= 1))
    stop("'level' must contain numbers strictly between zero and one.")
  if(any(c("FUN", "R", "seed", "burnin") %in% names(dots)))
    stop("Do not combine interval = 'wald' with FUN, R, seed, or burnin; these select simulation summaries.")
  if(inherits(object, "bamlss2"))
    stop("Wald intervals require an ML fit; use FUN for posterior intervals.")
  if(is.null(cache)) {
    cache <- wald_information(object, unconditional = unconditional,
      sandwich = sandwich)
  } else if(!inherits(cache, "gamlss2.interval.cache") ||
      !identical(isTRUE(cache$unconditional), unconditional) ||
      !identical(isTRUE(cache$sandwich), sandwich) ||
      !identical(cache$state, vcov_state_signature(object),
        num.eq = FALSE, single.NA = FALSE)) {
    stop("'interval.cache' must come from the same, unchanged fitted model.")
  }
  family <- object$family
  parameters <- family$names
  if(is.null(parameter)) parameter <- parameters
  if(!is.character(parameter)) parameter <- parameters[parameter]
  parameter <- parameters[pmatch(parameter, parameters)]
  if(!length(parameter) || anyNA(parameter) || anyDuplicated(parameter))
    stop("Unknown or duplicated prediction parameter.")
  if(type == "response" && !setequal(parameter, parameters))
    stop("Response intervals require all distributional parameters.")

  ## Ordinary predictions remain the source of the point estimates and their
  ## output shape. This call never requests draws or standard errors.
  if(is.null(dots$no_weights)) dots$no_weights <- TRUE
  point <- function(type, parameter, drop) do.call(predict.gamlss2,
    c(list(object = object, parameter = parameter, newdata = newdata, type = type,
      terms = terms, drop = drop), dots))
  fit <- point(type, parameter, drop)
  mf.args <- c(list(formula = object), dots)
  if(!is.null(newdata)) mf.args$data <- newdata
  mf <- do.call(model.frame.gamlss2, mf.args)
  X <- model.matrix(object, data = mf)
  n <- nrow(X)
  p <- ncol(cache$V)
  matrices <- term.matrices <- setNames(vector("list", length(parameters)), parameters)
  terms <- gsub(" ", "", terms)
  if(!length(terms)) terms <- NULL
  for(j in parameters) {
    labels <- c(object$xterms[[j]], object$sterms[[j]])
    selected <- if(is.null(terms)) labels else if(isTRUE(dots$nogrep)) terms else
      grep2(terms, labels, fixed = TRUE, value = TRUE)
    selected <- unique(selected)
    wanted <- function(labels) {
      if(isTRUE(dots$nogrep)) labels[labels %in% selected] else
        unique(unlist(lapply(selected, grep, x = labels, fixed = TRUE, value = TRUE)))
    }
    linear <- wanted(object$xterms[[j]])
    smooths <- wanted(object$sterms[[j]])
    A <- matrix(0, n, p)
    term.matrices[[j]] <- list()
    for(block in cache$blocks[[j]]) {
      if(is.null(block$label)) {
        use <- which(block$names %in% linear)
        if(length(block$index) && length(use))
          A[, block$index[use]] <- X[, block$names[use], drop = FALSE]
        for(k in use) {
          term.matrices[[j]][[block$names[k]]] <- list(
            index = if(length(block$index)) block$index[k] else integer(),
            X = X[, block$names[k], drop = FALSE])
        }
      } else if(block$label %in% smooths) {
        fitted <- object$fitted.specials[[j]][[block$label]]
        if(inherits(fitted, "fk.fitted")) {
          x <- model.frame(fitted$formula, mf, na.action = na.pass)[[1L]]
          B <- fk_basis(as.numeric(x), fitted$interior.knots, fitted$boundary,
            fitted$degree, fitted$basis.center)$X.full
        } else if(inherits(fitted, "ms.fitted")) {
          x <- model.frame(fitted$formula, mf, na.action = na.pass)[[1L]]
          B <- PredictMat(fitted$smooth, data.frame(x = x))
        } else {
          B <- PredictMat(object$specials[[block$label]], mf, n = n)
        }
        if(length(block$index))
          A[, block$index] <- B
        term.matrices[[j]][[block$label]] <- list(index = block$index, X = B)
      }
    }
    matrices[[j]] <- A
  }
  se <- fit
  transformed <- list()
  if(type == "terms") {
    for(j in parameter) {
      values <- if(length(parameter) == 1L && drop) fit else fit[[j]]
      sj <- values
      for(term in colnames(values)) {
        block <- term.matrices[[j]][[term]]
        A <- matrix(0, n, p)
        if(length(block$index)) A[, block$index] <- block$X
        sj[, term] <- sqrt(wald_variance(A, cache$information))
      }
      if(length(parameter) == 1L && drop) {
        se <- sj
      } else {
        se[[j]] <- sj
      }
    }
  } else {
    eta <- if(type != "link") as.list(point("link", parameters, FALSE)) else NULL
    fm <- family$mean
    if(is.null(fm)) fm <- if(!is.null(family$q))
      function(par) family$quantile(par = par, 0.5) else function(par) par[[1L]]
    targets <- if(type == "response") "response" else parameter
    ## Small predictor-space Jacobian for transformed parameters or means.
    derivatives <- setNames(vector("list", length(targets)), targets)
    if(type != "link") {
      for(j in parameters) {
        h <- .Machine$double.eps^(1/3) * pmax(1, abs(eta[[j]]))
        hi <- lo <- eta
        hi[[j]] <- eta[[j]] + h; lo[[j]] <- eta[[j]] - h
        hi <- family$map2par(hi); lo <- family$map2par(lo)
        for(target in targets)
          derivatives[[target]][[j]] <- if(type == "response")
            (fm(hi) - fm(lo)) / (2 * h) else (hi[[target]] - lo[[target]]) / (2 * h)
      }
    }
    for(target in targets) {
      values <- if(type == "response" || (length(parameter) == 1L && drop)) fit else fit[[target]]
      A <- if(type == "link") matrices[[target]] else matrix(0, n, p)
      if(type != "link") for(j in parameters)
        A <- A + matrices[[j]] * as.numeric(derivatives[[target]][[j]])
      sj <- values
      sj[] <- sqrt(wald_variance(A, cache$information))
      if(type == "parameter") {
        link <- family$links[[target]]
        if(is.function(link)) link <- make.link2(link)
        link.name <- if(inherits(link, "link-glm")) link$name else link
        others <- setdiff(parameters, target)
        separable <- all(vapply(others, function(j)
          all(derivatives[[target]][[j]] == 0), logical(1L)))
        if(is.character(link.name) && length(link.name) == 1L &&
            link.name %in% c("identity", "log", "logit", "probit", "cloglog", "cauchit") && isTRUE(separable)) {
          link <- make.link2(link)
          if(isTRUE(all.equal(as.numeric(link$linkinv(eta[[target]])),
              as.numeric(values), tolerance = 1e-12))) {
            s <- sqrt(wald_variance(matrices[[target]], cache$information))
            transformed[[target]] <- list(link = link, eta = eta[[target]], se = s)
          }
        }
      }
      if(type == "response" || (length(parameter) == 1L && drop)) {
        se <- sj
      } else {
        se[[target]] <- sj
      }
    }
  }

  ## Construct every requested interval from the common point estimates and
  ## standard errors. Plain lists arise for multi-parameter term predictions;
  ## data frames and matrices support arithmetic directly and keep their shape.
  shift <- function(x, s, multiplier) {
    if(is.list(x) && !is.data.frame(x))
      return(Map(shift, x, s, MoreArgs = list(multiplier = multiplier)))
    x + multiplier * s
  }
  set_target <- function(x, target, value) {
    if(length(parameter) == 1L && drop) {
      x[] <- value
      x
    } else {
      x[[target]][] <- value
      x
    }
  }
  bounds <- lapply(qnorm((1 + level) / 2), function(critical) {
    lower <- shift(fit, se, -critical)
    upper <- shift(fit, se, critical)
    for(target in names(transformed)) {
      z <- transformed[[target]]
      lower <- set_target(lower, target,
        z$link$linkinv(z$eta - critical * z$se))
      upper <- set_target(upper, target,
        z$link$linkinv(z$eta + critical * z$se))
    }
    list(lower = lower, upper = upper)
  })
  if(length(level) == 1L) {
    lower <- bounds[[1L]]$lower
    upper <- bounds[[1L]]$upper
  } else {
    interval.names <- paste0(format(100 * level, trim = TRUE,
      scientific = FALSE, digits = 15L), "%")
    lower <- setNames(lapply(bounds, `[[`, "lower"), interval.names)
    upper <- setNames(lapply(bounds, `[[`, "upper"), interval.names)
  }
  structure(list(fit = fit, se.fit = se, lower = lower, upper = upper),
    level = level, interval = "wald", interval.cache = cache)
}
