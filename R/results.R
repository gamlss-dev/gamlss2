## Compute results for linear effects
## and smooth terms for plotting and
## summary statistics.
term_effects <- function(x, data = NULL, ...)
{
  UseMethod("term_effects")
}

## Extract linear and special term information.
term_effects.gamlss2 <- function(x, data = NULL, ...)
{
  if(is.null(data))
    data <- model.frame(x, keepresponse = TRUE)

  res <- list()
  dots <- list(...)
  interval <- dots$interval %||% "wald"
  interval <- match.arg(interval,
    c("wald", "local", "none", "bayes", "simultaneous"))
  level <- dots$level %||% 0.95
  nsim <- dots$nsim %||% 2000L
  method <- dots$method %||% "local"
  method <- match.arg(method, c("local", "joint", "working", "numeric"))
  information <- draws <- NULL
  if(!inherits(x, "bamlss2") && method == "local" &&
      interval %in% c("bayes", "simultaneous"))
    stop("'interval = \"", interval,
      "\"' requires method = \"joint\", \"working\", or \"numeric\"",
      call. = FALSE)
  calculation <- if(interval == "local" ||
      (!inherits(x, "bamlss2") && method == "local" && interval == "wald"))
    "local" else interval
  if(!inherits(x, "bamlss2") &&
      !calculation %in% c("none", "local")) {
    information <- vcov_information(x, method = method)
  }
  information_block <- function(parameter, term) {
    z <- information$blocks[[parameter]]
    k <- which(vapply(z, function(x) identical(x$label, term), logical(1L)))
    if(!length(k))
      stop("coefficient block is unavailable for term '", term, "'",
        call. = FALSE)
    z[[k[1L]]]
  }
  np <- x$family$names

  if(length(x$sterms)) {
    res$effects <- list()
    k <- 1L
    for(j in np) {
      if(length(x$sterms[[j]]) & (j %in% names(x$fitted.specials))) {
        for(i in x$sterms[[j]]) {
          ## For mgcv smooths.
          if("mgcv.smooth" %in% class(x$specials[[i]])) {
            if(inherits(x$specials[[i]], "fs.interaction")) {
              dim <- length(x$specials[[i]]$term)
            } else {
              dim <- x$specials[[i]]$dim
            }
            by <- x$specials[[i]]$by
            if(dim < 3 & !is.null(x$fitted.specials[[j]][[i]])) {
              if(dim > 1) {
                xc <- unlist(lapply(data[, x$specials[[i]]$term, drop = FALSE], function(x) {
                  if(inherits(x, "matrix"))
                    return("numeric")
                  else
                    return(class(x))
                }))
                if(all(xc %in% c("numeric", "integer"))) {
                  nd <- expand.grid(seq(min(data[[x$specials[[i]]$term[1L]]]),
                    max(data[[x$specials[[i]]$term[1L]]]), length = 50),
                    seq(min(data[[x$specials[[i]]$term[2L]]]),
                    max(data[[x$specials[[i]]$term[2L]]]), length = 50))
                } else {
                  next
                }
              } else {
                if(!is.factor(data[[x$specials[[i]]$term]])) {
                  xr <- range(data[[x$specials[[i]]$term]], na.rm = TRUE)
                  nd <- data.frame(seq(xr[1L], xr[2L], length = 300L))
                } else {
                  xf <- sort(unique(data[[x$specials[[i]]$term]]))
                  nd <- data.frame(xf)
                }
              }
              names(nd) <- x$specials[[i]]$term
              if(by != "NA") {
                if(is.factor(data[[x$specials[[i]]$by]])) {
                  by.level <- x$specials[[i]]$by.level
                  xlevels <- levels(data[[x$specials[[i]]$by]])
                  nd[[by]] <- factor(by.level, levels = xlevels)
                } else {
                  nd[[by]] <- 1.0
                }
              }
              X <- PredictMat(x$specials[[i]], nd, n = nrow(nd))

              if(inherits(x, "bamlss2")) {
                cni <- paste0(j, ".s.", i, ".", seq.int(ncol(X)))
                fiti <- apply(x$samples[, cni, drop = FALSE], 1, function(b) {
                  drop(X %*% b)
                })
                nd$fit <- apply(fiti, 1, mean)
                nd$lower <- apply(fiti, 1, quantile, probs = 0.025)
                nd$upper <- apply(fiti, 1, quantile, probs = 1 - 0.025)
              } else {
                bhat <- as.numeric(coef(x$fitted.specials[[j]][[i]]))
                nd$fit <- drop(X %*% bhat)
                block <- if(is.null(information)) NULL else
                  information_block(j, i)
                A <- if(is.null(information)) NULL else
                  matrix(0, nrow(X), information$dimension)
                if(!is.null(A) && length(block$index))
                  A[, block$index] <- X[, block$active, drop = FALSE]

                if(calculation == "none") {
                  nd$lower <- NA_real_
                  nd$upper <- NA_real_

                } else if(calculation == "local") {
                  V <- x$fitted.specials[[j]][[i]]$vcov
                  if(is.null(V)) {
                    nd$lower <- nd$upper <- nd$fit
                  } else {
                    v <- rowSums((X %*% V) * X)
                    se <- sqrt(pmax(v, 0))
                    z <- qnorm(1 - (1 - level) / 2)
                    nd$lower <- nd$fit - z * se
                    nd$upper <- nd$fit + z * se
                  }

                } else if(calculation == "wald") {
                  ## Pointwise Wald band.
                  v <- vcov_variance(A, information)
                  se <- sqrt(v)
                  z <- qnorm(1 - (1 - level) / 2)
                  nd$lower <- nd$fit - z * se
                  nd$upper <- nd$fit + z * se

                } else if(calculation %in% c("bayes", "simultaneous")) {
                  ## Draw through the joint precision factor, retaining
                  ## covariance with every other fitted coefficient.
                  if(is.null(draws))
                    draws <- vcov_draws(information, nsim)
                  f_draw <- if(length(block$index))
                    X[, block$active, drop = FALSE] %*%
                      draws[block$index, , drop = FALSE] else
                    matrix(nd$fit, nrow(X), nsim)

                  if(calculation == "bayes") {
                    alpha <- (1 - level) / 2
                    nd$lower <- apply(f_draw, 1, quantile, probs = alpha)
                    nd$upper <- apply(f_draw, 1, quantile, probs = 1 - alpha)
                  } else {
                    ## Simultaneous band over the grid via max-|t|.
                    se <- apply(f_draw, 1, sd)
                    se_safe <- pmax(se, 1e-12)
                    t_sup <- apply(abs((f_draw - nd$fit) / se_safe), 2, max)
                    cval <- unname(quantile(t_sup, probs = level))

                    nd$lower <- nd$fit - cval * se
                    nd$upper <- nd$fit + cval * se
                  }

                } else {
                  stop("Unknown interval type: ", interval)
                }
              }
              if(by == "NA") {
                lab <- strsplit(x$specials[[i]]$label, "")[[1L]]
                lab <- paste0(lab[-length(lab)], collapse = "")
                lab <- paste0(lab, ",", round(x$fitted.specials[[j]][[i]]$edf, 2L), ")")
              } else {
                lab <- x$specials[[i]]$label
                lab <- gsub("):",
                  paste0(",", round(x$fitted.specials[[j]][[i]]$edf, 2L), "):"), lab,
                  fixed = TRUE)
              }
              lab <- paste0(j, ".", lab)
              attr(nd, "label") <- lab
              attr(nd, "variables") <- x$specials[[i]]$term
              res$effects[[lab]] <- nd
            }
          }
          ## gamlss smooth terms.
          if("smooth" %in% class(x$specials[[i]])) {
            if(inherits(x$fitted.specials[[j]][[i]]$coefficients, "pb")) {
              xn <- attr(x$specials[[i]], "Name")
              xr <- range(data[[xn]])
              nd <- data.frame(seq(xr[1L], xr[2L], length = 300L))
              names(nd) <- xn
              nd$fit <- x$fitted.specials[[j]][[i]]$coefficients$fun(nd[[xn]])
              lab <- paste0(j, ".", i)
              attr(nd, "label") <- lab
              res$effects[[lab]] <- nd
            }
          }

          ## special terms.
          if(("special" %in% class(x$specials[[i]])) & (i %in% names(x$fitted.specials[[j]]))) {
            ## An image term has no meaningful one- or two-dimensional effect
            ## grid. Its fitted effect is available through predict(...,
            ## type = "terms") without copying every pixel into term_effects().
            if(inherits(x$specials[[i]], "im"))
              next
            ## Free-knot terms use the evaluated expression as their column
            ## name. Explicitly supplied data can still contain the raw variable.
            if(inherits(x$specials[[i]], "fk") &&
                !x$specials[[i]]$term %in% names(data)) {
              data[[x$specials[[i]]$term]] <- model.frame(
                x$specials[[i]]$formula, data = data, na.action = na.pass)[[1L]]
            }
            dim <- length(x$specials[[i]]$term)
            if(dim > 2)
              next

            nd <- list()

            if(dim > 1) {
              xc <- unlist(lapply(data[, x$specials[[i]]$term, drop = FALSE], class))
              if(all(xc %in% c("integer", "numeric", "matrix", "array"))) {
                nd <- expand.grid(seq(min(data[[x$specials[[i]]$term[1L]]]),
                  max(data[[x$specials[[i]]$term[1L]]]), length = 50),
                  seq(min(data[[x$specials[[i]]$term[2L]]]),
                  max(data[[x$specials[[i]]$term[2L]]]), length = 50))
              } else {
                next
              }
              nd <- as.data.frame(nd)
              names(nd) <- x$specials[[i]]$term
            } else {
              if(!is.null(dim(data[[x$specials[[i]]$term]]))) {
                if(ncol(data[[x$specials[[i]]$term]]) < 2L)
                  data[[x$specials[[i]]$term]] <- as.numeric(data[[x$specials[[i]]$term]])
              }
              if(!is.matrix(data[[x$specials[[i]]$term]])) {
                if(!is.factor(data[[x$specials[[i]]$term]])) {
                  xr <- range(data[[x$specials[[i]]$term]])
                  nd <- data.frame(seq(xr[1L], xr[2L], length = 300L))
                } else {
                  xf <- sort(unique(data[[x$specials[[i]]$term]]))
                  nd <- data.frame(xf)
                }
                nd <- as.data.frame(nd)
                names(nd) <- x$specials[[i]]$term
              } else {
                 nd <- list()
                 nd[[x$specials[[i]]$term]] <- data[[x$specials[[i]]$term]]
              }
            }

            if(!is.null(x$samples)) {
              if(!is.null(x$specials[[i]]$pred_class))
                class(x$fitted.specials[[j]][[i]]) <- x$specials[[i]]$pred_class
              x$fitted.specials[[j]][[i]][x$specials[[i]]$keep] <- x$specials[[i]][x$specials[[i]]$keep]

              nc <- x$specials[[i]]$ncol
              if(is.null(nc))
                stop("need ncol in special term!")
              cni <- paste0(j, ".s.", i, ".", 1:nc)
              fiti <- special_predict(x$fitted.specials[[j]][[i]], data = nd,
                samples = x$samples[, cni, drop = FALSE])
              nd$fit <- apply(fiti, 1, mean)
              nd$lower <- apply(fiti, 1, quantile, probs = 0.025)
              nd$upper <- apply(fiti, 1, quantile, probs = 1 - 0.025)
            } else {
              fitted.special <- x$fitted.specials[[j]][[i]]
              block <- if(is.null(information)) NULL else
                information_block(j, i)
              if(calculation == "wald") {
                fitted.special$vcov <- information$covariance[
                  block$index, block$index, drop = FALSE]
              }

              if(calculation %in% c("bayes", "simultaneous")) {
                if(is.null(draws))
                  draws <- vcov_draws(information, nsim)
                fiti <- special_predict(fitted.special, data = nd,
                  samples = t(draws[block$index, , drop = FALSE]))
                if(!is.matrix(fiti) || nrow(fiti) != NROW(nd) ||
                    ncol(fiti) != nsim)
                  stop("special term '", i,
                    "' does not support joint coefficient simulations",
                    call. = FALSE)
                nd$fit <- rowMeans(fiti)
                if(calculation == "bayes") {
                  alpha <- (1 - level) / 2
                  nd$lower <- apply(fiti, 1, quantile, probs = alpha)
                  nd$upper <- apply(fiti, 1, quantile, probs = 1 - alpha)
                } else {
                  se <- apply(fiti, 1, sd)
                  safe <- pmax(se, 1e-12)
                  critical <- unname(quantile(apply(
                    abs((fiti - nd$fit) / safe), 2, max), probs = level))
                  nd$lower <- nd$fit - critical * se
                  nd$upper <- nd$fit + critical * se
                }
              } else {
                p <- special_predict(fitted.special, data = nd,
                  se.fit = calculation != "none", alpha = 1 - level)
                if(is.null(dim(p))) {
                  nd$fit <- as.numeric(p)
                } else {
                  if(is.matrix(p)) p <- as.data.frame(p)
                  nd <- cbind(nd, p)
                }
                if(calculation == "none")
                  nd$lower <- nd$upper <- NA_real_
              }
            }
            lab <- strsplit(x$specials[[i]]$label, "")[[1L]]
            lab <- paste0(lab[-length(lab)], collapse = "")
            lab <- paste0(lab, ",", round(x$fitted.specials[[j]][[i]]$edf, 2L), ")")
            lab <- paste0(j, ".", lab)
            attr(nd, "label") <- lab
            res$effects[[lab]] <- nd
          }
        }
      }
    }
  }
  if(length(x$xterms)) {
    xe <- term_effects_linear(x, data = data, information = information,
      interval = calculation, level = level)
    res$effects[names(xe)] <- xe
  }

  attr(res, "interval") <- if(inherits(x, "bamlss2")) "posterior" else interval
  attr(res, "information.method") <- if(is.null(information)) calculation else
    information$method

  class(res) <- "term_effects"

  return(res)
}

## Plot estimated effects.
plot.term_effects <- function(x, ...)
{
  if(length(x$effects) < 1L)
    return(invisible(NULL))

  np <- unique(sub("\\..*$", "", names(x$effects)))
  x <- list("term_effects" = x, "family" = list("names" = np))
  class(x) <- "term_effects"

  plot.gamlss2(x, which = "effects", ...)
}

'%||%' <- function(a, b) if (!is.null(a)) a else b

## Helper to remove any offsets.
remove_offset <- function(f) {
  tt <- terms(f, specials = "offset")
  labs <- attr(tt, "term.labels")

  ## Remove offset terms.
  labs <- labs[!grepl("^offset\\(", labs)]

  ## Response, if present.
  response <- if(length(f) == 3L)
    paste(deparse(f[[2L]]), collapse = "")
  else
    NULL

  ## Nothing left after removing the offset.
  if(!length(labs)) {
    if(is.null(response))
      return(as.formula("~ 1", env = environment(f)))
    else
      return(as.formula(
        paste(response, "~ 1"),
        env = environment(f)
      ))
  }

  reformulate(
    labs,
    response = response,
    intercept = attr(tt, "intercept"),
    env = environment(f)
  )
}

term_effects_linear <- function(x, parameter = NULL, data,
  information = NULL, interval = "wald", level = 0.95, ...)
{
  if(is.null(parameter)) {
    parameter <- list(...)$what
    if(is.null(parameter)) parameter <- list(...)$model
    if(is.null(parameter)) parameter <- x$family$names
  }
  if(!is.character(parameter))
    parameter <- x$family$names[parameter]
  parameter <- x$family$names[pmatch(parameter, x$family$names)]
  parameter <- parameter[!is.na(parameter)]
  if(length(parameter) < 1L)
    stop("argument parameter is specified wrong!")

  ff <- if(is.null(x$selection)) {
    formula(x)
  } else {
    f <- x$selection$formula
    names(f) <- NULL
    f
  }
  ff <- fake_formula(ff, nospecials = TRUE)

  env <- environment(formula(x))

  yn <- deparse(formula(as.Formula(formula(x)), rhs = 0)[[2L]])
  data <- data[, names(data) != yn, drop = FALSE]
  if(ncol(data) < 1L) {
    return(NULL)
  }

  ## Values used for term-specific prediction grids. A two-dimensional
  ## numerical term uses a square grid so it can be drawn with image/contour.
  grid_values <- function(z, n) {
    if(is.factor(z)) {
      return(factor(levels(z), levels = levels(z), ordered = is.ordered(z)))
    }
    if(is.character(z)) {
      z <- unique(z[!is.na(z)])
      return(factor(z, levels = z))
    }
    if(is.numeric(z)) {
      r <- range(z, na.rm = TRUE)
      if(!all(is.finite(r)))
        return(NULL)
      if(r[1L] == r[2L])
        return(r[1L])
      return(seq(r[1L], r[2L], length.out = n))
    }
    z <- unique(z[!is.na(z)])
    if(length(z) > n)
      z <- z[round(seq(1, length(z), length.out = n))]
    z
  }

  make_grid <- function(variables) {
    if(!length(variables) || length(variables) > 2L)
      return(NULL)
    n <- if(length(variables) == 1L) 300L else 50L
    values <- lapply(variables, function(v) grid_values(data[[v]], n))
    names(values) <- variables
    if(any(lengths(values) < 1L))
      return(NULL)
    do.call(expand.grid, c(values,
      list(KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)))
  }

  reference_value <- function(z) {
    if(is.matrix(z))
      z <- as.vector(z)
    i <- which(!is.na(z))[1L]
    if(is.na(i)) return(NA)
    z[i]
  }

  make_newdata <- function(grid, model_variables) {
    n <- nrow(grid)
    nd <- data[rep.int(1L, n), model_variables, drop = FALSE]
    for(v in model_variables)
      nd[[v]] <- rep(reference_value(data[[v]]), length.out = n)
    for(v in names(grid))
      nd[[v]] <- grid[[v]]
    rownames(nd) <- NULL
    nd
  }

  p <- list()
  for(j in seq_along(parameter)) {
    k <- match(parameter[j], x$family$names)
    cj <- x$fitted.linear[[k]]$coefficients
    if(is.null(cj))
      next
    if(is.null(information) &&
        (inherits(x, "bamlss2") || interval == "local")) {
      Vj <- x$fitted.linear[[k]]$vcov
      block.index <- seq_along(cj)
      names(block.index) <- names(cj)
    } else if(is.null(information)) {
      Vj <- NULL
      block.index <- seq_along(cj)
      names(block.index) <- names(cj)
    } else {
      Vj <- NULL
      block <- information$blocks[[parameter[j]]][[1L]]
      block.index <- rep(NA_integer_, block$size)
      block.index[block$active] <- block$index
      names(block.index) <- block$names
    }
    fj <- remove_offset(formula(ff, lhs = 0, rhs = k))
    mt <- terms(fj, data = data)
    labels <- attr(mt, "term.labels")
    model_variables <- intersect(all.vars(fj), names(data))
    evaluated <- !all(all.vars(fj) %in% names(data))
    if(evaluated) {
      ## Model frames can contain transformed columns without their raw inputs.
      ## Refer to these columns directly so transformations are not reapplied.
      expressions <- as.list(attr(mt, "variables"))[-1L]
      model_variables <- vapply(expressions, deparse1, character(1L))
      for(v in seq_along(expressions)) {
        if(!model_variables[v] %in% names(data))
          data[[model_variables[v]]] <- eval(expressions[[v]], data, env)
      }
      attr(mt, "variables") <- as.call(c(list(as.name("list")),
        lapply(model_variables, as.name)))
    }

    for(i in seq_along(labels)) {
      term_formula <- as.formula(paste("~", labels[i]), env = env)
      variables <- if(evaluated) {
        model_variables[attr(mt, "factors")[, i] > 0L]
      } else {
        intersect(all.vars(term_formula), names(data))
      }
      grid <- make_grid(variables)
      if(is.null(grid))
        next

      nd <- make_newdata(grid, model_variables)
      xlev <- if(length(x$xlevels) >= k) x$xlevels[[k]] else NULL
      contrasts <- if(!is.null(x$parameter.contrasts))
        x$parameter.contrasts[[k]] else x$contrasts
      X <- model.matrix(mt, data = nd, contrasts.arg = contrasts,
        xlev = xlev)
      ii <- colnames(X)[attr(X, "assign") == i]
      ii <- ii[ii %in% names(cj)]
      ii <- ii[!is.na(block.index[ii])]
      if(!length(ii))
        next

      Xj <- X[, ii, drop = FALSE]
      Xjc <- sweep(Xj, 2L, colMeans(Xj), FUN = "-")
      ind <- block.index[ii]
      bsub <- cj[ii]
      fit <- as.vector(Xjc %*% bsub)
      if(interval == "none") {
        sj <- rep(NA_real_, length(fit))
      } else if(!is.null(information)) {
        A <- matrix(0, nrow(Xjc), information$dimension)
        A[, ind] <- Xjc
        sj <- sqrt(vcov_variance(A, information))
      } else if(is.null(Vj)) {
        sj <- rep(NA_real_, length(fit))
      } else {
        Vsub <- Vj[ind, ind, drop = FALSE]
        vj <- rowSums((Xjc %*% Vsub) * Xjc)
        sj <- sqrt(vj)
      }
      z <- qnorm(1 - (1 - level) / 2)

      ji <- paste0(parameter[j], ".", labels[i])
      p[[ji]] <- data.frame(grid, "fit" = fit,
        "lower" = fit - z * sj, "upper" = fit + z * sj,
        check.names = FALSE)
      rownames(p[[ji]]) <- NULL
      attr(p[[ji]], "label") <- paste(ji, "effect")
      attr(p[[ji]], "linear") <- TRUE
    }
  }

  p
}

