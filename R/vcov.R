## Joint covariance matrix for gamlss2 models.
vcov.gamlss2 <- function(object,
  type = c("vcov", "cor", "se", "coef"), full = FALSE,
  method = c("joint", "working", "numeric"), unconditional = FALSE, ...)
{
  type <- match.arg(type)
  method <- match.arg(method)
  ## Internal controls before forwarding dots to optimHess.
  dots <- list(...)
  sandwich <- if("sandwich" %in% names(dots)) dots[["sandwich"]] else FALSE
  .details <- if(".details" %in% names(dots)) dots[[".details"]] else FALSE
  .linear.only <- isTRUE(dots[[".linear.only"]])
  .information <- isTRUE(dots[[".information"]])
  dots[c("sandwich", ".details", ".linear.only", ".information")] <- NULL
  if(.linear.only && (method != "working" || full || unconditional || sandwich))
    stop("internal linear covariance requires working information without corrections.",
      call. = FALSE)
  if(!is.logical(unconditional) || length(unconditional) != 1L ||
      is.na(unconditional))
    stop("'unconditional' must be TRUE or FALSE.", call. = FALSE)
  if(unconditional && method != "joint")
    stop("'unconditional = TRUE' requires method = 'joint'.", call. = FALSE)
  if(!is.logical(sandwich) || length(sandwich) != 1L || is.na(sandwich))
    stop("'sandwich' must be TRUE or FALSE.", call. = FALSE)
  if(sandwich && (unconditional || method != "joint"))
    stop("'sandwich = TRUE' requires method = 'joint' and unconditional = FALSE.",
      call. = FALSE)

  ## Utilities.
  .stop <- function(...)
    stop(..., call. = FALSE)

  .finite <- function(x)
    is.numeric(x) && all(is.finite(x))

  .matrix <- function(x)
  {
    if(.linear.only && inherits(x, "Matrix"))
      return(x)
    if(inherits(x, "Matrix"))
      x <- as.matrix(x)
    if(!is.matrix(x) || !is.numeric(x))
      return(NULL)
    return(x)
  }

  .same <- function(x, y, tol = 1e-7)
  {
    if(length(x) != length(y))
      return(FALSE)
    ii <- is.na(x) & is.na(y)
    if(any(xor(is.na(x), is.na(y))))
      return(FALSE)
    if(all(ii))
      return(TRUE)
    x <- x[!ii]
    y <- y[!ii]
    sc <- max(1, abs(x), abs(y))
    return(max(abs(x - y)) <= tol * sc)
  }

  .fixed <- function(name, pos = NULL)
  {
    z <- object$control$fixed
    if(is.null(z) || !length(z))
      return(FALSE)
    if(!is.null(names(z)) && name %in% names(z))
      z <- z[[name]]
    else if(!is.null(pos) && length(z) >= pos)
      z <- z[[pos]]
    else
      return(FALSE)
    return(length(z) == 1L && !is.na(z) && as.logical(z))
  }

  .get_named <- function(x, name, pos = NULL)
  {
    if(is.null(x))
      return(NULL)
    ## Named lists can omit predictors without ordinary linear terms.
    if(!is.null(names(x))) {
      if(name %in% names(x))
        return(x[[name]])
      return(NULL)
    }
    if(!is.null(pos) && length(x) >= pos)
      return(x[[pos]])
    return(NULL)
  }

  .coef_vector <- function(x)
  {
    if(is.null(x))
      return(numeric())
    if(is.numeric(x) && is.null(dim(x)))
      return(x)
    if(is.matrix(x) && (ncol(x) == 1L || nrow(x) == 1L))
      return(as.numeric(x))
    if(is.list(x)) {
      z <- unlist(x, recursive = TRUE, use.names = TRUE)
      if(is.numeric(z))
        return(z)
    }
    return(NULL)
  }

  .eta_list <- function(x, names)
  {
    out <- vector("list", length(names))
    names(out) <- names

    if(is.data.frame(x) || is.matrix(x)) {
      if(nrow(x) < 1L)
        .stop("empty fitted predictors in 'object$fitted.values'.")
      for(j in seq_along(names)) {
        if(!is.null(colnames(x)) && names[j] %in% colnames(x))
          out[[j]] <- as.numeric(x[, names[j]])
        else if(ncol(x) >= j)
          out[[j]] <- as.numeric(x[, j])
        else
          .stop("cannot match fitted predictors to family parameters.")
      }
      return(out)
    }

    if(is.list(x)) {
      for(j in seq_along(names)) {
        z <- .get_named(x, names[j], j)
        if(is.null(z))
          .stop("cannot match fitted predictors to family parameters.")
        out[[j]] <- as.numeric(z)
      }
      return(out)
    }

    if(length(names) == 1L && is.numeric(x)) {
      out[[1L]] <- as.numeric(x)
      return(out)
    }

    .stop("unsupported 'object$fitted.values' representation.")
  }

  .response <- function(n)
  {
    y <- object$y

    if(is.null(y) && !is.null(object$model))
      y <- tryCatch(stats::model.response(object$model),
        error = function(e) NULL)

    if(is.null(y)) {
      mf <- tryCatch(stats::model.frame(object), error = function(e) NULL)
      if(!is.null(mf))
        y <- tryCatch(stats::model.response(mf), error = function(e) NULL)
    }

    if(inherits(y, "factor")) {
      if(nlevels(y) == 2L) {
        y <- as.integer(y) - 1L
      } else {
        y <- as.integer(y)
      }
    }

    if(is.null(y))
      .stop(paste0(
        "the response is not available. Models fitted with 'light = TRUE' ",
        "must be refitted before joint covariance can be computed."
      ))

    ny <- if(is.matrix(y) || is.data.frame(y)) nrow(y) else length(y)
    if(ny != n)
      .stop("response and fitted predictors have incompatible lengths.")

    return(y)
  }

  .prior_weights <- function(n)
  {
    w <- object$weights

    if(is.null(w) && !is.null(object$model))
      w <- tryCatch(stats::model.weights(object$model),
        error = function(e) NULL)

    if(is.null(w))
      w <- rep(1, n)

    w <- as.numeric(w)

    if(length(w) != n || any(!is.finite(w)) || any(w < 0))
      .stop("invalid prior observation weights in fitted model.")

    return(w)
  }

  .linear_matrix <- function(name, b, n)
  {
    p <- length(b)
    if(!p)
      return(matrix(0, n, 0L))

    bn <- names(b)
    b0 <- as.numeric(b)
    b0[!is.finite(b0)] <- 0

    fl <- .get_named(object$fitted.linear, name)
    fv <- if(is.list(fl)) fl$fitted.values else NULL
    if(!is.null(fv))
      fv <- as.numeric(fv)

    .align <- function(X)
    {
      X <- .matrix(X)
      if(is.null(X) || nrow(X) != n)
        return(NULL)

      if(ncol(X) == p) {
        if(!is.null(bn) && !is.null(colnames(X))) {
          i <- match(bn, colnames(X))
          if(!anyNA(i))
            X <- X[, i, drop = FALSE]
          else {
            pbn <- paste0(name, ".", bn)
            i <- match(pbn, colnames(X))
            if(!anyNA(i))
              X <- X[, i, drop = FALSE]
          }
        }
      } else {
        if(is.null(bn) || is.null(colnames(X)))
          return(NULL)

        i <- match(bn, colnames(X))
        if(anyNA(i)) {
          pbn <- paste0(name, ".", bn)
          i <- match(pbn, colnames(X))
        }
        if(anyNA(i))
          return(NULL)
        X <- X[, i, drop = FALSE]
      }

      if(ncol(X) != p ||
          (if(.linear.only) !vcov_local_finite(X) else any(!is.finite(X))))
        return(NULL)

      ## Protect against changed contrasts or an incorrectly selected matrix.
      if(!is.null(fv) && length(fv) == n) {
        z <- as.numeric(X %*% b0)
        sc <- max(1, abs(z), abs(fv))
        if(max(abs(z - fv)) > 1e-6 * sc)
          return(NULL)
      }

      return(X)
    }

    ## The linear terms object is the most reliable representation.
    xt <- .get_named(object$xterms, name)
    if(!is.null(xt) && !is.null(object$model)) {
      X <- tryCatch(
        stats::model.matrix(xt, data = object$model),
        error = function(e) NULL
      )
      X <- .align(X)
      if(!is.null(X))
        return(X)
    }

    ## Use stored parameter-specific linear fit information if available.
    if(is.list(fl)) {
      for(nm in c("X", "x", "model.matrix")) {
        X <- .align(fl[[nm]])
        if(!is.null(X))
          return(X)
      }
    }

    ## Some optimizers store one matrix for each distribution parameter.
    if(is.list(object$x)) {
      X <- .align(.get_named(object$x, name))
      if(!is.null(X))
        return(X)
    }

    ## Finally try the model.matrix() method.
    mm <- tryCatch(
      getS3method("model.matrix", "gamlss2", optional = TRUE),
      error = function(e) NULL
    )

    if(is.function(mm)) {
      aa <- list(
        list(object = object, parameter = name),
        list(object = object, model = name),
        list(object = object)
      )

      for(a in aa) {
        Z <- tryCatch(do.call(mm, a), error = function(e) NULL)

        if(is.list(Z) && !is.data.frame(Z)) {
          zz <- .get_named(Z, name)
          if(!is.null(zz))
            Z <- zz
        }

        X <- .align(Z)
        if(!is.null(X))
          return(X)
      }
    }

    ## Stored full model matrix.
    X <- .align(object$x)
    if(!is.null(X))
      return(X)

    .stop(paste0(
      "cannot reconstruct and verify the linear model matrix for parameter '",
      name, "'."
    ))
  }

  .special_source <- function(name, term)
  {
    z <- object$specials
    if(is.null(z))
      return(NULL)

    if(is.list(z) && !is.null(names(z)) && term %in% names(z))
      return(z[[term]])

    if(is.list(z) && !is.null(names(z)) && name %in% names(z)) {
      zz <- z[[name]]
      if(is.list(zz) && !is.null(names(zz)) && term %in% names(zz))
        return(zz[[term]])
    }

    if(is.list(z)) {
      hit <- which(vapply(z, function(a) {
        is.list(a) && !is.null(a$label) &&
          identical(as.character(a$label), term)
      }, logical(1L)))
      if(length(hit) == 1L)
        return(z[[hit]])
    }

    return(NULL)
  }

  .special_matrix <- function(name, term, fit, source, b, n, compact = FALSE)
  {
    if(compact) {
      design <- vcov_local_design(fit, source, b, n)
      if(!is.null(design)) return(design)
      if(!inherits(fit, "ms.fitted")) {
        design <- vcov_local_predict_design(fit, b, object$model, n)
        if(!is.null(design)) return(design)
      }
      .stop(paste0("cannot obtain a verified coefficient-linear design for ",
        "special term '", term, "' in parameter '", name, "'."))
    }
    q <- length(b)
    if(!q)
      .stop(paste0(
        "special term '", term, "' in parameter '", name,
        "' has no coefficient vector."
      ))

    candidates <- list()
    for(z in list(fit, source)) {
      if(is.list(z)) {
        for(nm in c("X", "x", "model.matrix", "design"))
          if(!is.null(z[[nm]]))
            candidates[[length(candidates) + 1L]] <- z[[nm]]

        for(nn in c("smooth", "model", "fit")) {
          zz <- z[[nn]]
          if(is.list(zz)) {
            for(nm in c("X", "x", "model.matrix", "design"))
              if(!is.null(zz[[nm]]))
                candidates[[length(candidates) + 1L]] <- zz[[nm]]
          }
        }
      }
    }

    fv <- fit$fitted.values
    if(!is.null(fv))
      fv <- as.numeric(fv)

    b0 <- as.numeric(b)
    b0[!is.finite(b0)] <- 0

    .ok <- function(X)
    {
      X <- .matrix(X)
      if(!is.null(X) && nrow(X) != n) {
        binning <- if(is.list(source)) source$binning else NULL
        mi <- if(is.list(binning)) binning$match.index else NULL
        if(!is.null(mi) && length(mi) == n &&
          all(is.finite(mi)) && all(mi >= 1L) && all(mi <= nrow(X)))
          X <- X[as.integer(mi), , drop = FALSE]
      }
      if(is.null(X) || nrow(X) != n || ncol(X) != q ||
        any(!is.finite(X)))
        return(NULL)

      if(inherits(fit, "ms.fitted")) {
        center <- colMeans(X)
        X <- sweep(X, 2L, center, "-")
        if(!is.null(fv) && (length(fv) != n ||
            !.same(drop(X %*% b0), fv, tol = 1e-6)))
          return(NULL)
        attr(X, "ms.center") <- center
        return(X)
      }

      if(is.null(fv) || length(fv) != n)
        return(X)

      z <- drop(X %*% b0)
      sc <- max(1, abs(z), abs(fv))
      if(max(abs(z - fv)) <= 1e-6 * sc)
        return(X)

      ## Smooth terms are centered before entering the additive predictor.
      Xc <- sweep(X, 2L, colMeans(X), "-")
      z <- drop(Xc %*% b0)
      sc <- max(1, abs(z), abs(fv))
      if(max(abs(z - fv)) <= 1e-6 * sc)
        return(Xc)

      return(NULL)
    }

    for(X in candidates) {
      X <- .ok(X)
      if(!is.null(X))
        return(if(compact) vcov_local_design_matrix(X, n) else X)
    }

    ## Some coefficient-linear specials store a compact representation
    ## instead of the complete training design matrix. Reconstruct
    ## using special_predict() and accept it only if
    ## perturbation checks confirm coefficient-linearity.
    data <- object$model
    spredict <- tryCatch(
      getFromNamespace("special_predict", "gamlss2"),
      error = function(e) NULL
    )

    if(!is.null(data) && is.function(spredict)) {
      .predict <- function(cf)
      {
        z <- fit
        z$coefficients <- cf

        v <- tryCatch(
          spredict(z, data = data, se.fit = FALSE),
          error = function(e) NULL
        )

        if(is.data.frame(v)) {
          if("fit" %in% names(v))
            v <- v$fit
          else if(ncol(v) == 1L)
            v <- v[[1L]]
        }

        if(is.matrix(v) && ncol(v) == 1L)
          v <- v[, 1L]

        v <- as.numeric(v)

        if(length(v) != n || any(!is.finite(v)))
          return(NULL)

        return(v)
      }

      f0 <- .predict(b0)

      if(!is.null(f0)) {
        X <- matrix(NA_real_, n, q)

        for(j in seq_len(q)) {
          h <- .Machine$double.eps^(1 / 3) * (1 + abs(b0[j]))
          bp <- bm <- b0
          bp[j] <- bp[j] + h
          bm[j] <- bm[j] - h

          fp <- .predict(bp)
          fm <- .predict(bm)

          if(is.null(fp) || is.null(fm)) {
            X <- NULL
            break
          }

          X[, j] <- (fp - fm) / (2 * h)
        }

        if(!is.null(X) && all(is.finite(X))) {
          ## A local Jacobian is not sufficient for nonlinear specials.
          ## Verify coefficient dependence in several
          ## directions before using X as a coefficient design matrix.
          ok <- TRUE
          direction <- list(
            rep(1, q),
            rep(c(-1, 1), length.out = q),
            seq_len(q) / max(1, q)
          )

          for(dd in direction) {
            dd <- as.numeric(dd)
            scd <- max(1, sqrt(sum(dd^2)))
            dd <- dd / scd
            h <- 1e-4 * (1 + max(abs(b0)))
            f1 <- .predict(b0 + h * dd)

            if(is.null(f1)) {
              ok <- FALSE
              break
            }

            target <- f0 + h * drop(X %*% dd)
            sc <- max(1, abs(f0), abs(f1), abs(target))

            if(max(abs(f1 - target)) > 1e-6 * sc) {
              ok <- FALSE
              break
            }
          }

          if(ok) {
            X <- .ok(X)
            if(!is.null(X))
              return(if(compact) vcov_local_design_matrix(X, n) else X)
          }
        }
      }
    }

    .stop(paste0(
      "cannot obtain a verified coefficient-linear design matrix for ",
      "special term '", term, "' in parameter '", name,
      "'. Nonlinear specials are not supported by joint covariance."
    ))
  }

  .special_penalty <- function(name, term, fit, source, q)
  {
    ridge <- vcov_smooth_ridge(object, fit, source)
    .ridge <- function(P) {
      if(length(ridge) != 1L || !is.finite(ridge) || ridge < 0)
        .stop("invalid fitted smooth ridge.")
      if(ridge > 0) {
        P <- P + if(inherits(P, "Matrix")) Matrix::Diagonal(q, ridge) else
          diag(ridge, q)
        attr(P, "vcov.ridge") <- ridge
      }
      P
    }
    ## ms() supplies the active-set geometry separately. Other constrained
    ## specials still need a verified representation before they can be used.
    cl <- class(fit)
    if(!inherits(fit, "ms.fitted") &&
        (any(grepl("^ms[.]|^ms$", cl)) ||
          !is.null(fit$active) || !is.null(fit$active.set)))
      .stop(paste0(
        "special term '", term, "' in parameter '", name,
        "' uses active constraints. A plain H + P covariance is not ",
        "valid for this term."
      ))

    ## Prefer explicitly stored final penalty if the fitted term provides
    ## one. It must already be on the fitted coefficient scale.
    for(nm in c("penalty", "P.final", "penalty.matrix")) {
      z <- if(is.list(fit)) fit[[nm]] else NULL
      z <- .matrix(z)

      if(!is.null(z)) {
        if(any(dim(z) != q) ||
            (if(.linear.only) !vcov_local_finite(z) else any(!is.finite(z))))
          .stop(paste0(
            "invalid fitted penalty matrix for special term '", term, "'."
          ))

        if(.linear.only)
          return(.ridge(vcov_local_penalty(z, term)))
        z <- 0.5 * (z + t(z))
        ev <- eigen(z, symmetric = TRUE, only.values = TRUE)$values
        cut <- 1e-9 * max(1, max(abs(ev)))

        if(any(ev < -cut))
          .stop(paste0(
            "fitted penalty matrix for special term '", term,
            "' is not positive semidefinite."
          ))

        return(.ridge(z))
      }
    }

    ## Otherwise reconstruct the final quadratic penalty from the unscaled
    ## penalty matrices and the fitted smoothing parameter(s).
    S <- NULL
    if(is.list(source) && !is.null(source$S))
      S <- source$S
    if(is.null(S) && is.list(fit) && !is.null(fit$S))
      S <- fit$S

    if(is.null(S) && is.list(source) && isTRUE(source$fixed))
      return(.ridge(if(.linear.only) vcov_local_zero(q) else matrix(0, q, q)))

    if(is.null(S)) {
      lambda0 <- fit$lambdas
      if(is.null(lambda0))
        lambda0 <- fit$lambda
      if(!is.null(lambda0)) {
        lambda0 <- as.numeric(lambda0)
        if(length(lambda0) && all(is.finite(lambda0)) && all(lambda0 == 0))
          return(.ridge(if(.linear.only) vcov_local_zero(q) else matrix(0, q, q)))
      }
      .stop(paste0(
        "special term '", term, "' in parameter '", name,
        "' has coefficients but no verifiable quadratic penalty ",
        "representation."
      ))
    }

    ## Fixed-basis smooths, no penalty matrices.
    if(!length(S))
      return(.ridge(if(.linear.only) vcov_local_zero(q) else matrix(0, q, q)))

    if(is.matrix(S) || inherits(S, "Matrix"))
      S <- list(S)

    if(!is.list(S) || !length(S))
      .stop(paste0(
        "invalid penalty representation for special term '", term, "'."
      ))

    for(j in seq_along(S)) {
      S[[j]] <- .matrix(S[[j]])

      if(is.null(S[[j]]) || any(dim(S[[j]]) != q) ||
        (if(.linear.only) !vcov_local_finite(S[[j]]) else any(!is.finite(S[[j]]))))
        .stop(paste0(
          "invalid penalty matrix for special term '", term, "'."
        ))

      if(.linear.only) {
        S[[j]] <- vcov_local_penalty(S[[j]], term)
        next
      }
      S[[j]] <- 0.5 * (S[[j]] + t(S[[j]]))
      ev <- eigen(S[[j]], symmetric = TRUE, only.values = TRUE)$values
      cut <- 1e-9 * max(1, max(abs(ev)))

      if(any(ev < -cut))
        .stop(paste0(
          "penalty matrix for special term '", term,
          "' is not positive semidefinite."
        ))
    }

    lambda <- fit$lambdas
    if(is.null(lambda))
      lambda <- fit$lambda

    ## For a fixed smooth, the constructor value can be used.
    if(is.null(lambda) && is.list(source) && !is.null(source$sp)) {
      z <- as.numeric(source$sp)
      if(length(z) == length(S) && all(is.finite(z)) && all(z >= 0))
        lambda <- z
    }

    if(is.null(lambda)) {
      .stop(paste0(
        "cannot find the fitted smoothing parameter(s) for special term '",
        term, "' in parameter '", name, "'."
      ))
    }

    lambda <- as.numeric(lambda)

    if(length(lambda) != length(S) ||
      any(!is.finite(lambda)) || any(lambda < 0))
      .stop(paste0(
        "smoothing parameter(s) and penalty matrices do not match for ",
        "special term '", term, "'."
      ))

    P <- if(.linear.only) lambda[1L] * S[[1L]] else matrix(0, q, q)
    for(j in if(.linear.only) seq_along(S)[-1L] else seq_along(S))
      P <- P + lambda[j] * S[[j]]
    if(q <= 128L) {
      ## Preserve the common penalty null space before very different
      ## smoothing parameters can obscure it through cancellation.
      reference <- matrix(0, q, q)
      ranks <- if(is.list(source)) source$rank else NULL
      if(is.null(ranks) && is.list(fit)) ranks <- fit$rank
      for(j in which(lambda > 0)) {
        Sj <- as.matrix(S[[j]])
        rank <- if(length(ranks) >= j) ranks[[j]] else NA_real_
        if(is.numeric(rank) && length(rank) == 1L && is.finite(rank) &&
            rank >= 0 && rank <= q && rank == floor(rank)) {
          decomposition <- eigen(Sj, symmetric = TRUE)
          cutoff <- 8 * q * .Machine$double.eps *
            max(.Machine$double.xmin, abs(decomposition$values))
          if(rank < q && any(abs(decomposition$values[seq_len(q) > rank]) > cutoff)) {
            ## A custom term's rank field need not describe its penalty.
            ## Inconsistent metadata must never remove a real penalty.
            reference <- NULL
            break
          }
          if(rank) {
            U <- decomposition$vectors[, seq_len(rank), drop = FALSE]
            reference <- reference + tcrossprod(U)
          }
        } else if(requireNamespace("Matrix", quietly = TRUE) && Matrix::isDiagonal(Sj)) {
          diag(reference) <- diag(reference) + as.numeric(diag(Sj) > 0)
        } else {
          ## Without a declared rank, a tiny positive eigenvalue cannot
          ## safely be distinguished from a structural zero.
          reference <- NULL
          break
        }
      }
      attr(P, "local.reference") <- reference
    }

    return(.ridge(P))
  }

  .special_constraints <- function(name, term, fit, X, b)
  {
    q <- length(b)
    if(inherits(fit, "fk.fitted")) {
      ## fk_wfit() fits the centered basis with its last column removed,
      ## then pads the coefficient vector with a deterministic zero.
      tol <- sqrt(.Machine$double.eps) * (1 + max(abs(b)))
      if(length(fit$basis.center) != q || abs(b[q]) > tol)
        .stop(paste0("invalid identifying constraint for free-knot term '",
          term, "' in parameter '", name, "'."))
      C <- matrix(0, 1L, q)
      C[1L, q] <- 1
      return(C)
    }
    if(!inherits(fit, "ms.fitted"))
      return(matrix(0, 0L, q))

    center <- attr(X, "ms.center", exact = TRUE)
    active <- fit$active
    if(length(center) != q || any(!is.finite(center)) ||
        !is.numeric(active) || any(!is.finite(active)) ||
        any(active != floor(active)) || any(active < 1L | active >= q))
      .stop(paste0("invalid active constraints for special term '", term,
        "' in parameter '", name, "'."))

    ## Damped updates can retain an active-set warm start before those
    ## equalities bind at the accepted coefficients. Use only binding rows.
    tol <- sqrt(.Machine$double.eps) * (1 + max(abs(b)))
    active <- unique(as.integer(active[abs(diff(b)[active]) <= tol]))
    C <- matrix(0, length(active), q)
    if(length(active)) {
      C[cbind(seq_along(active), active)] <- -1
      C[cbind(seq_along(active), active + 1L)] <- 1
    }
    ## Centering removes the otherwise unidentified constant B-spline
    ## direction. All equalities concern perturbations around the fitted b.
    rbind(center, C)
  }

  .parameter_block <- function(name, pos, n)
  {
    b <- .get_named(object$coefficients, name, pos)
    if(is.null(b))
      b <- numeric()
    b <- as.numeric(b)
    names(b) <- names(.get_named(object$coefficients, name, pos))

    X <- .linear_matrix(name, b, n)
    fl <- .get_named(object$fitted.linear, name, pos)
    p0 <- length(b)

    cn <- if(p0) {
      z <- names(b)
      if(is.null(z) || any(!nzchar(z)))
        z <- paste0("linear", seq_len(p0))
      paste0(name, ".", z)
    } else character()

    P <- matrix(0, p0, p0)
    if(isTRUE(object$control$ridge) && p0) {
      lambda <- if(is.list(fl)) fl$penalty else NULL
      if(is.null(lambda))
        .stop(paste0(
          "final linear ridge penalty is unavailable for parameter '",
          name, "'."
        ))
      lambda <- as.numeric(lambda)
      if(length(lambda) != 1L || !is.finite(lambda) || lambda < 0)
        .stop(paste0(
          "invalid final linear ridge penalty for parameter '", name, "'."
        ))
      penalized <- if(is.null(names(b))) rep(TRUE, p0) else
        names(b) != "(Intercept)"
      P <- diag(lambda * penalized, p0)
    }
    ridge <- if(is.list(fl)) fl$ridge else NULL
    if(is.null(ridge) && isTRUE(object$control$ridge))
      .stop("the final linear ridge shift is unavailable; refit the model.")
    if(length(ridge)) {
      if(length(ridge) != 1L || !is.finite(ridge) || ridge < 0)
        .stop("invalid final linear ridge shift.")
      if(p0) diag(P) <- diag(P) + ridge
    }
    diagonal <- numeric(p0)
    linear <- seq_len(p0)
    term <- rep("linear", p0)
    reference <- diag(as.numeric(diag(P) > 0), p0)
    constraints <- matrix(0, 0L, p0)

    fs <- .get_named(object$fitted.specials, name, pos)

    if(!is.null(fs) && length(fs)) {
      if(is.null(names(fs)))
        .stop(paste0(
          "fitted special terms for parameter '", name,
          "' are not named."
        ))

      for(tt in names(fs)) {
        fit <- fs[[tt]]

        if(!is.list(fit) || is.null(fit$coefficients))
          .stop(paste0(
            "special term '", tt, "' in parameter '", name,
            "' has no coefficient-linear representation. Joint covariance ",
            "does not support this nonlinear special."
          ))

        bs <- .coef_vector(fit$coefficients)
        if(is.null(bs) || !length(bs))
          .stop(paste0(
            "invalid coefficient vector for special term '", tt, "'."
          ))

        source <- .special_source(name, tt)
        Xs <- .special_matrix(name, tt, fit, source, bs, n)
        Ps <- .special_penalty(name, tt, fit, source, length(bs))
        sr <- attr(Ps, "vcov.ridge", exact = TRUE)
        diagonal <- c(diagonal, rep(if(is.null(sr)) 0 else sr, length(bs)))
        Cs <- .special_constraints(name, tt, fit, Xs, bs)

        old <- ncol(X)
        X <- cbind(X, Xs)
        b <- c(b, bs)
        constraints <- cbind(constraints,
          matrix(0, nrow(constraints), length(bs)))
        if(nrow(Cs)) {
          C <- matrix(0, nrow(Cs), ncol(X))
          C[, old + seq_along(bs)] <- Cs
          constraints <- rbind(constraints, C)
        }

        sn <- names(bs)
        if(is.null(sn) || any(!nzchar(sn)))
          sn <- seq_along(bs)
        cn <- c(cn, paste0(name, ".", tt, ".", sn))
        term <- c(term, rep(tt, length(bs)))

        Q <- matrix(0, nrow(P) + nrow(Ps), ncol(P) + ncol(Ps))
        if(length(P))
          Q[seq_len(nrow(P)), seq_len(ncol(P))] <- P
        ii <- old + seq_len(nrow(Ps))
        Q[ii, ii] <- Ps
        P <- Q
        Q <- matrix(0, nrow(P), ncol(P))
        if(old) Q[seq_len(old), seq_len(old)] <- reference
        ref <- attr(Ps, "local.reference", exact = TRUE)
        if(is.null(ref)) ref <- diag(nrow(Ps))
        Q[ii, ii] <- ref
        reference <- Q
      }
    }

    if(!length(b))
      return(NULL)

    if(nrow(X) != n || ncol(X) != length(b))
      .stop(paste0(
        "coefficient/design dimension mismatch for parameter '", name, "'."
      ))

    colnames(X) <- cn
    rownames(P) <- colnames(P) <- cn

    attr(P, "local.reference") <- reference
    return(list(
      name = name,
      coefficients = b,
      X = X,
      P = P,
      linear = linear,
      term = term,
      names = cn,
      constraints = constraints,
      ridge = diagonal,
      fixed = rep(.fixed(name, pos), length(b))
    ))
  }

  .canonical_coef <- function(beta, full, linear)
  {
    z <- tryCatch(
      stats::coef(object, full = full, dropall = FALSE),
      error = function(e) NULL
    )
    z <- .coef_vector(z)

    target <- if(full) beta else beta[linear]

    if(!is.null(z) && length(z) == length(target) &&
      .same(as.numeric(z), as.numeric(target))) {
      if(!is.null(names(z)) && all(nzchar(names(z))))
        names(target) <- names(z)
    }

    return(target)
  }

  .eval_hessian <- function(family, par, y, a, b, n)
  {
    nm1 <- if(identical(a, b)) a else paste(a, b, sep = ":")
    nm2 <- if(identical(a, b)) a else paste(b, a, sep = ":")

    .eval <- function(nm)
    {
      if(is.function(family$hessian)) {
        z <- family$hessian(par = par, y = y, which = nm)
      } else {
        f <- if(is.list(family$hessian)) family$hessian[[nm]] else NULL
        if(!is.function(f)) return(NULL)
        z <- f(par = par, y = y)
      }

      if(length(z) == 1L)
        z <- rep(z, n)

      z <- as.numeric(z)

      if(length(z) != n || any(!is.finite(z)))
        .stop(paste0(
          "family Hessian component '", nm,
          "' returned invalid values."
        ))

      if(identical(a, b))
        z <- deriv_checks(z, is.weight = TRUE)

      return(z)
    }

    z1 <- .eval(nm1)
    z2 <- if(identical(nm1, nm2)) NULL else .eval(nm2)

    if(is.null(z1) && is.null(z2))
      .stop(paste0(
        "family Hessian component '", nm1,
        "' is not available. The fitted family must be completed before ",
        "joint covariance is computed."
      ))

    ## If complete_family() exposes both orientations, they must represent
    ## the same mixed derivative. Check this rather than choosing silently.
    if(!is.null(z1) && !is.null(z2)) {
      sc <- max(1, abs(z1), abs(z2))
      if(max(abs(z1 - z2)) > 1e-7 * sc)
        .stop(paste0(
          "family cross Hessians '", nm1, "' and '", nm2,
          "' disagree at the fitted values."
        ))
    }

    if(!is.null(z1))
      return(z1)

    return(z2)
  }

  .observed_curvature <- function(family, eta, y, a, b, n, step.factor = 1)
  {
    if(is.list(family$score)) {
      scores <- family$score
      family$score <- function(par, y, which) scores[[which]](par = par, y = y)
    }
    if(!is.function(family$map2par))
      .stop("the fitted family has no predictor-to-parameter map.")

    .differentiate <- function(score.name, predictor.name, factor = 1,
      refine = FALSE)
    {
      factor <- factor * step.factor
      step <- factor * .Machine$double.eps^(1 / 3) *
        pmax(1, abs(eta[[predictor.name]]))
      ## Power-exponential densities have a location cusp. Keep the
      ## difference on the fitted side of y = mu, as in the JR optimizer;
      ## crossing it can make valid mixed score derivatives disagree.
      if(predictor.name == "mu" &&
          isTRUE(family$family[1L] %in% "BCPE")) {
        par <- family$map2par(eta)
        link <- unname(family$links["mu"])
        distance <- if(identical(link, "log")) abs(log(y / par$mu)) else
          if(identical(link, "identity")) abs(y - par$mu) else NULL
        if(!is.null(distance)) {
          step <- pmin(step, pmax(1e-10 * pmax(1, abs(eta[[predictor.name]])),
            min(0.2, 0.01 * factor) * distance))
        }
      }
      .central <- function(step) {
        upper <- lower <- eta
        upper[[predictor.name]] <- eta[[predictor.name]] + step
        lower[[predictor.name]] <- eta[[predictor.name]] - step
        su <- family$score(par = family$map2par(upper), y = y, which = score.name)
        sl <- family$score(par = family$map2par(lower), y = y, which = score.name)
        -(as.numeric(su) - as.numeric(sl)) / (2 * step)
      }
      z <- .central(step)

      if(length(z) != n || any(!is.finite(z)))
        .stop(paste0(
          "cannot obtain finite observed curvature for parameters '",
          score.name, "' and '", predictor.name, "'."
        ))

      if(!refine) return(z)
      half <- .central(step / 2)
      if(length(half) != n || any(!is.finite(half)))
        .stop("cannot verify finite observed curvature at a smaller step.")
      value <- (4 * half - z) / 3
      list(value = value,
        change = abs(half - z) / pmax(1, abs(half), abs(z)))
    }

    z1 <- .differentiate(a, b)
    if(identical(a, b))
      return(z1)

    ## Both orientations are derivatives of the same scalar log likelihood.
    ## Averaging removes small finite-difference asymmetry, while a generous
    ## check catches incompatible custom family score functions.
    z2 <- .differentiate(b, a)
    sc <- pmax(1, abs(z1), abs(z2))
    err <- max(abs(z1 - z2) / sc)
    if(err > 1e-3) {
      ## Retry numerically difficult observations at smaller and larger
      ## steps. Richardson extrapolation reduces truncation error; requiring
      ## convergence of both orientations preserves the score check.
      bad <- abs(z1 - z2) / sc > 1e-3
      for(factor in c(0.25, 4, 16)) {
        r1 <- tryCatch(.differentiate(a, b, factor, refine = TRUE),
          error = function(e) NULL)
        r2 <- tryCatch(.differentiate(b, a, factor, refine = TRUE),
          error = function(e) NULL)
        if(is.null(r1) || is.null(r2)) next
        scale <- pmax(1, abs(r1$value), abs(r2$value))
        ok <- bad & is.finite(r1$value) & is.finite(r2$value) &
          is.finite(r1$change) & is.finite(r2$change) &
          r1$change <= 1e-3 & r2$change <= 1e-3 &
          abs(r1$value - r2$value) / scale <= 1e-3
        z1[ok] <- r1$value[ok]
        z2[ok] <- r2$value[ok]
        bad[ok] <- FALSE
        if(!any(bad)) break
      }
      sc <- pmax(1, abs(z1), abs(z2))
      err <- max(abs(z1 - z2) / sc)
    }
    if(err > 1e-3)
      .stop(paste0(
        "linked family scores give inconsistent mixed curvature for '",
        a, "' and '", b, "' (maximum relative discrepancy ",
        format(err, scientific = TRUE), ")."
      ))

    0.5 * (z1 + z2)
  }

  .working_weights <- function(family, par, y, eta, name, n)
  {
    f <- family$update
    if(is.list(f) && !is.null(f[[name]]))
      f <- f[[name]]

    if(is.function(f)) {
      z <- tryCatch(
        f(par = par, y = y, eta = eta, which = name),
        error = function(e) NULL
      )

      if(is.list(z) && !is.null(z$weights)) {
        w <- as.numeric(z$weights)
        if(length(w) == 1L)
          w <- rep(w, n)
        if(length(w) == n && all(is.finite(w)) && all(w >= 0))
          return(w)
      }
    }

    ## Completed families define the same working curvature through the
    ## diagonal Hessian when no optimized update method is available.
    w <- .eval_hessian(family, par, y, name, name, n)

    if(any(w < 0))
      .stop(paste0(
        "negative working curvature for parameter '", name,
        "'. No positive family working weights are available."
      ))

    return(w)
  }

  .block_diag <- function(blocks, what = c("X", "P"))
  {
    what <- match.arg(what)

    if(what == "X")
      .stop("internal misuse of '.block_diag'.")

    p <- sum(vapply(blocks, function(z) nrow(z$P), integer(1L)))
    out <- matrix(0, p, p)
    k <- 0L
    for(z in blocks) {
      q <- nrow(z$P)
      ii <- k + seq_len(q)
      out[ii, ii] <- z$P
      k <- k + q
    }
    return(out)
  }

  .cor <- function(V)
  {
    d <- diag(V)
    s <- sqrt(d)
    C <- V / outer(s, s)
    ok <- is.finite(d) & d > 0
    diag(C)[ok] <- 1
    diag(C)[!ok] <- NA_real_
    dimnames(C) <- dimnames(V)
    return(C)
  }

  ## Fitted state.
  if(!inherits(object, "gamlss2"))
    .stop("'object' must inherit from class \"gamlss2\".")

  if(!is.logical(full) || length(full) != 1L || is.na(full))
    .stop("'full' must be TRUE or FALSE.")

  if(type == "coef")
    return(stats::coef(object, full = full, dropall = FALSE))

  if(inherits(object, "bamlss2"))
    .stop(paste0(
      "'vcov()' is a penalized-likelihood covariance calculation and is ",
      "not intended for posterior-simulation objects."
    ))

  family <- tryCatch(stats::family(object), error = function(e) NULL)
  if(is.null(family) || is.null(family$names) || is.null(family$links))
    .stop("cannot obtain the fitted gamlss2 family.")

  family <- vcov_family(family)

  pn <- as.character(family$names)
  if(!length(pn))
    .stop("fitted family has no distributional parameter names.")

  if(is.null(object$fitted.values))
    .stop(paste0(
      "final additive predictors are not available. Models fitted with ",
      "'light = TRUE' must be refitted before joint covariance is computed."
    ))

  eta <- .eta_list(object$fitted.values, pn)
  n <- length(eta[[1L]])

  if(any(vapply(eta, length, integer(1L)) != n))
    .stop("fitted distributional predictors have incompatible lengths.")

  if(any(!vapply(eta, .finite, logical(1L))))
    .stop("fitted distributional predictors contain non-finite values.")

  y <- .response(n)
  prior <- .prior_weights(n)

  ## Parameter values at the fitted predictors. The family map is authoritative
  ## for custom and composite families; applying links one by one is not.
  if(!is.function(family$map2par))
    .stop("the fitted family has no predictor-to-parameter map.")
  par <- family$map2par(eta)
  if(!is.list(par))
    .stop("the fitted family returned an invalid parameter object.")
  for(j in seq_along(pn)) {
    z <- .get_named(par, pn[j], j)
    if(length(z) == 1L)
      z <- rep(z, n)
    if(length(z) != n || any(!is.finite(z)))
      .stop(paste0(
        "invalid fitted distributional parameter '", pn[j], "'."
      ))
    par[[pn[j]]] <- z
  }

  ## Local linear inference keeps term designs separate and solves only for
  ## the requested linear block. No complete design or inverse is assembled.
  if(.linear.only) {
    parameter <- names(object$coefficients)[lengths(object$coefficients) > 0L]
    if(length(parameter) != 1L)
      .stop("internal local covariance requires one linear predictor.")
    parameter <- parameter[1L]
    w <- prior * .working_weights(family, par, y, eta[[parameter]], parameter, n)
    return(vcov_working_linear(object, parameter, n, w,
      linear.matrix = .linear_matrix, special.source = .special_source,
      special.matrix = .special_matrix, special.penalty = .special_penalty,
      special.constraints = .special_constraints))
  }

  ## construct complete coefficient-linear predictor blocks
  blocks <- vector("list", length(pn))
  names(blocks) <- pn
  for(j in seq_along(pn))
    blocks[j] <- list(.parameter_block(pn[j], j, n))
  blocks <- blocks[!vapply(blocks, is.null, logical(1L))]

  if(!length(blocks))
    .stop("the fitted model contains no free coefficient-linear predictors.")

  if(method != "working")
    vcov_regular_family(family, bn = names(blocks)[!vapply(blocks,
      function(z) all(z$fixed), logical(1L))], par = par, y = y, prior = prior)

  bn <- names(blocks)
  pblock <- vapply(blocks, function(z) length(z$coefficients), integer(1L))
  starts <- cumsum(c(1L, head(pblock, -1L)))
  ends <- cumsum(pblock)
  index <- Map(seq.int, starts, ends)
  names(index) <- bn

  beta <- unlist(lapply(blocks, `[[`, "coefficients"),
    recursive = FALSE, use.names = FALSE)
  beta <- as.numeric(beta)

  coefficient.names <- unlist(lapply(blocks, `[[`, "names"),
    recursive = FALSE, use.names = FALSE)
  coefficient.names <- as.character(coefficient.names)

  linear <- unlist(Map(function(z, ii) {
    if(!length(z$linear))
      return(integer())
    ii[z$linear]
  }, blocks, index), use.names = FALSE)

  forced.na <- !is.finite(beta)
  fixed <- unlist(lapply(blocks, `[[`, "fixed"), use.names = FALSE)
  block.fixed <- vapply(blocks, function(z) all(z$fixed), logical(1L))
  beta0 <- beta
  beta0[forced.na] <- 0

  ## Verify that the assembled coefficient order agrees with coef.gamlss2().
  ## This catches accidental parameter or smooth-block reordering early.
  has.fixed <- any(fixed)
  cf0 <- tryCatch(
    .coef_vector(stats::coef(object, full = TRUE)),
    error = function(e) NULL
  )

  if(!is.null(cf0)) {
    if(!has.fixed && length(cf0) != length(beta))
      .stop(paste0(
        "assembled full coefficient vector has length ", length(beta),
        " but coef(object, full = TRUE) has length ", length(cf0), "."
      ))

    if(length(cf0) == length(beta) &&
      !.same(as.numeric(cf0), beta))
      .stop(paste0(
        "assembled coefficient order does not agree with ",
        "coef(object, full = TRUE)."
      ))
  }

  ## Use coef.gamlss2() only to adopt the public coefficient naming.
  cf <- .canonical_coef(beta, TRUE, linear)
  if(length(cf) == length(beta) && .same(cf, beta)) {
    if(!is.null(names(cf)) && all(nzchar(names(cf))))
      coefficient.names <- names(cf)
  }

  names(beta) <- coefficient.names
  names(beta0) <- coefficient.names

  ## Complete design and penalty matrices.
  X <- lapply(blocks, `[[`, "X")
  P <- .block_diag(blocks, "P")
  dimnames(P) <- list(coefficient.names, coefficient.names)
  constraints <- matrix(0, sum(vapply(blocks,
    function(z) nrow(z$constraints), integer(1L))), length(beta))
  row <- 0L
  for(a in seq_along(blocks)) {
    C <- blocks[[a]]$constraints
    if(!nrow(C)) next
    ii <- row + seq_len(nrow(C))
    constraints[ii, index[[a]]] <- C
    row <- row + nrow(C)
  }
  direct <- if(method == "joint" && !sandwich &&
      isTRUE(object$jr$converged))
    object$jr$coefficient.covariance else NULL

  ## Likelihood information.
  H <- matrix(0, length(beta), length(beta),
    dimnames = list(coefficient.names, coefficient.names))

  if(method == "joint" && is.null(direct)) {
    if(is.null(family$score) || !is.function(family$score))
      .stop("family does not provide score function")

    for(a in seq_along(blocks)) {
      if(block.fixed[a])
        next
      na <- bn[a]
      ia <- index[[a]]
      Xa <- X[[a]]

      for(b in a:length(blocks)) {
        if(block.fixed[b])
          next
        nb <- bn[b]
        ib <- index[[b]]
        Xb <- X[[b]]

        h <- .observed_curvature(family, eta, y, na, nb, n)
        wh <- prior * h

        Hab <- crossprod(Xa, Xb * wh)

        H[ia, ib] <- Hab
        if(a != b)
          H[ib, ia] <- t(Hab)
      }
    }
  }

  if(method == "working") {
    for(a in seq_along(blocks)) {
      if(block.fixed[a])
        next
      na <- bn[a]
      ia <- index[[a]]
      Xa <- X[[a]]

      w <- .working_weights(family, par, y, eta[[na]], na, n)
      H[ia, ia] <- crossprod(Xa, Xa * (prior * w))
    }
  }

  if(method == "numeric") {
    if(!is.function(family$pdf))
      .stop("the fitted family has no density function for numeric Hessian.")

    base <- beta0
    active.numeric <- which(!forced.na & !fixed)

    ## eta(beta) is represented relative to the fitted predictor, which
    ## automatically retains all fitted offsets and fixed contributions.
    nll <- function(b, ...)
    {
      theta <- base
      theta[active.numeric] <- b
      ee <- eta

      for(a in seq_along(blocks)) {
        nm <- bn[a]
        ii <- index[[a]]
        ee[[nm]] <- eta[[nm]] +
          drop(X[[a]] %*% (theta[ii] - base[ii]))
      }

      pp <- family$map2par(ee)
      ld <- family$pdf(par = pp, y = y, log = TRUE)
      ld <- as.numeric(ld)

      if(length(ld) == 1L && n == 1L)
        return(-prior * ld)

      if(length(ld) != n || any(!is.finite(ld)))
        return(Inf)

      return(-sum(prior * ld))
    }

    if(length(dots) && (is.null(names(dots)) || any(!nzchar(names(dots)))))
      .stop("all control arguments in '...' must be named.")

    bad <- intersect(names(dots), c("par", "fn", "gr"))
    if(length(bad))
      .stop(paste0(
        "arguments in '...' must not override: ",
        paste(bad, collapse = ", "), "."
      ))

    if(is.null(dots$control)) dots$control <- list()
    if(is.null(dots$control$parscale)) {
      units <- unlist(lapply(X, function(z) sqrt(colMeans(z^2))),
        use.names = FALSE)
      units[units == 0] <- 1
      dots$control$parscale <- 1 / units[active.numeric]
    }
    Hn <- if(length(active.numeric)) {
      tryCatch(
        do.call(stats::optimHess,
          c(list(par = base[active.numeric], fn = nll), dots)),
        error = function(e) e
      )
    } else {
      matrix(0, 0L, 0L)
    }

    if(inherits(Hn, "error"))
      .stop(paste0(
        "numerical coefficient Hessian failed: ",
        conditionMessage(Hn)
      ))

    Hn <- .matrix(Hn)
    if(is.null(Hn) || any(dim(Hn) != length(active.numeric)) ||
      any(!is.finite(Hn)))
      .stop("numerical coefficient Hessian returned invalid values.")

    H <- matrix(0, length(beta), length(beta),
      dimnames = list(coefficient.names, coefficient.names))
    if(length(active.numeric))
      H[active.numeric, active.numeric] <- 0.5 * (Hn + t(Hn))
  }

  ## Add complete fitted quadratic penalty.
  K <- H + P
  K <- 0.5 * (K + t(K))

  need.correction <- (unconditional || sandwich) && type != "coef"
  if(need.correction && nrow(constraints))
    .stop("unconditional and sandwich covariance do not support constrained special terms.")
  if(!is.null(direct)) {
    if(length(object$jr$rho)) {
      current <- unclass(coef(object, full = TRUE, lambdas = TRUE,
        dropall = FALSE))
      nm <- names(object$jr$rho)
      if(!all(nm %in% names(current)) ||
          any(current[nm] <= 0) ||
          max(abs(log(current[nm]) - object$jr$rho)) > 1e-08)
        .stop("stored JR coefficient covariance does not match the fitted smoothing parameters.")
    }
    if(!identical(dim(direct), dim(K)) ||
        !identical(rownames(direct), coefficient.names) ||
        any(!is.finite(direct)) ||
        !identical(names(object$jr$mode.coefficients),
          coefficient.names) ||
        max(abs(beta - object$jr$mode.coefficients)) >
          1e-08 * max(1, abs(beta)))
      .stop("stored JR coefficient covariance does not match the fitted model.")
    ## Direct JR fits supply covariance-factor derivatives themselves.
    ## Their full covariance can be singular when redundant unpenalized
    ## smooth directions have been constrained during fitting.
    inverse <- list(covariance = direct, factor = NULL, unmasked = direct,
      null = matrix(0, length(beta), 0L), aliased = forced.na & !fixed)
  } else {
    reference <- .block_diag(lapply(blocks, function(z) {
      z$P <- attr(z$P, "local.reference", exact = TRUE)
      if(is.null(z$P)) z$P <- diag(ncol(z$X))
      z
    }), "P")
    diagonal <- unlist(lapply(blocks, `[[`, "ridge"), use.names = FALSE)
    invert <- function(H) vcov_inverse(H + P, coefficient.names, forced.na,
      fixed, constraints = constraints, H = H + diag(diagonal, length(beta)),
      P = P - diag(diagonal, length(beta)), reference = reference)
    inverse <- tryCatch(invert(H), error = identity)
    suspect <- inherits(inverse, "error") ||
      any(is.na(diag(inverse$covariance)) & !forced.na & !fixed)
    if(suspect && method %in% c("joint", "numeric")) {
      for(factor in c(0.5, 2)) {
        Hr <- H * 0
        if(method == "joint") {
          for(a in seq_along(blocks)) for(b in a:length(blocks)) {
            if(block.fixed[a] || block.fixed[b]) next
            h <- .observed_curvature(family, eta, y, bn[a], bn[b], n,
              step.factor = factor)
            Hab <- crossprod(X[[a]], X[[b]] * (prior * h))
            Hr[index[[a]], index[[b]]] <- Hab
            Hr[index[[b]], index[[a]]] <- t(Hab)
          }
        } else if(length(active.numeric)) {
          control <- dots$control
          control$ndeps <- factor * if(is.null(control$ndeps))
            rep(1e-3, length(active.numeric)) else control$ndeps
          args <- dots
          args$control <- control
          Hr[active.numeric, active.numeric] <- do.call(stats::optimHess,
            c(list(par = base[active.numeric], fn = nll), args))
        }
        check <- tryCatch(invert(Hr), error = identity)
        failed <- inherits(inverse, "error")
        if(xor(failed, inherits(check, "error")) ||
            (!failed && (!identical(is.na(diag(inverse$covariance)),
              is.na(diag(check$covariance))) ||
              ncol(inverse$null) != ncol(check$null) ||
              !.same(inverse$unmasked, check$unmasked, tol = 1e-4))))
          .stop("unresolved numerical rank in observed information; curvature is not stable across step sizes.")
      }
    }
    if(inherits(inverse, "error")) stop(inverse)

  }
  V <- inverse$covariance
  if(need.correction) {
    if(sandwich) {
      V <- vcov_rs_sandwich(object, beta, V, P, blocks, index, X, eta, y,
        prior, family, inverse$factor, details = .details)
      if(.details) return(V)
    } else {
      V <- vcov_unconditional(object, beta, V, P, blocks, index,
        inverse$factor, details = .details)
      if(.details) return(V)
    }
  }
  if(.information || .details) {
    inverse$covariance <- V
    if(need.correction) inverse$unmasked <- V
    return(inverse)
  }

  keep <- if(full) seq_along(beta) else linear

  V <- V[keep, keep, drop = FALSE]
  b <- beta[keep]

  ## Use public coefficient names where available.
  bc <- .canonical_coef(beta, full, linear)
  if(length(bc) == length(b) && .same(bc, b) &&
    !is.null(names(bc)) && all(nzchar(names(bc)))) {
    names(b) <- names(bc)
    dimnames(V) <- list(names(bc), names(bc))
  } else {
    names(b) <- rownames(V)
  }

  ## Return requested representation.
  if(type == "se") {
    se <- sqrt(diag(V))
    names(se) <- rownames(V)
    return(se)
  }

  if(type == "cor")
    return(.cor(V))

  return(V)
}


## Smoothness correction for the complete joint covariance.
vcov_unconditional <- function(object, beta, V, P, blocks, index, R,
  details = FALSE, state = FALSE)
{
  mean.correction <- factor.correction <- matrix(0, nrow(V), ncol(V))
  result <- function(V, Vr = matrix(0, 0L, 0L), Vu = NULL)
  {
    if(!details) return(V)
    if(is.null(Vu)) Vu <- matrix(0, nrow(V), 0L)
    cross <- matrix(0, nrow(V), ncol(Vr),
      dimnames = list(rownames(V), colnames(Vr)))
    if(ncol(Vr)) cross[active, ] <- -Vu %*% Vr
    joint <- rbind(cbind(V, cross), cbind(t(cross), Vr))
    dimnames(joint) <- list(c(rownames(V), colnames(Vr)),
      c(colnames(V), colnames(Vr)))
    list(covariance = V, smoothing = Vr, cross = cross, joint = joint,
      mean.correction = mean.correction, factor.correction = factor.correction)
  }

  if(isTRUE(object$control$ridge))
    stop("unconditional covariance does not support selected ridge penalties.",
      call. = FALSE)
  if(any(!is.finite(diag(V))))
    stop("unconditional covariance requires estimable coefficients.",
      call. = FALSE)

  active <- which(diag(V) > 0)
  if(!length(active)) {
    if(state) return(list(active = active, components = list(),
      u = matrix(0, 0L, 0L)))
    return(result(V))
  }
  lookup <- integer(length(beta))
  lookup[active] <- seq_along(active)
  components <- list()
  ridge <- numeric(length(beta))

  for(a in seq_along(blocks)) {
    name <- names(blocks)[a]
    fitted <- object$fitted.specials[[name]]
    if(!length(fitted)) next

    for(term in names(fitted)) {
      source <- object$specials[[term]]
      if(is.null(source) && !is.null(object$specials[[name]]))
        source <- object$specials[[name]][[term]]
      fit <- fitted[[term]]
      ii <- index[[a]][blocks[[a]]$term == term]
      if(!length(ii) || is.null(source))
        stop("cannot recover the smooth penalty for unconditional covariance.",
          call. = FALSE)
      if(!is.null(fit$penalty))
        stop("unconditional covariance does not support adaptive smooth penalties.",
          call. = FALSE)
      ridge[ii] <- vcov_smooth_ridge(object, fit, source)
      if(isTRUE(source$fixed)) next

      S <- source[["S", exact = TRUE]]
      if(is.null(S)) S <- fit$S
      if(is.matrix(S) || inherits(S, "Matrix")) S <- list(S)
      lambda <- as.numeric(fit$lambdas)
      if(!is.list(S) || length(S) != length(lambda) ||
          !length(S) || any(!is.finite(lambda)) || any(lambda < 0))
        stop("unconditional covariance requires valid fitted smoothing parameters and their penalty matrices.",
          call. = FALSE)
      selected <- if(is.null(source$sp)) {
        rep(TRUE, length(S))
      } else {
        sp <- as.numeric(source$sp)
        if(length(sp) != length(S) || any(!is.finite(sp)))
          stop("invalid fixed smoothing parameter specification.",
            call. = FALSE)
        sp < 0
      }
      if(!any(selected)) next
      if(any(lambda[selected] <= 0))
        stop("selected smoothing parameters must be positive for unconditional covariance.",
          call. = FALSE)
      if(any(!ii %in% active))
        stop("unconditional covariance requires estimable smooth coefficients.",
          call. = FALSE)
      jj <- lookup[ii]
      fitted.penalty <- matrix(0, length(ii), length(ii))
      for(k in seq_along(S)) {
        Sk <- as.matrix(S[[k]]) * lambda[k]
        if(!identical(dim(Sk), c(length(ii), length(ii))) ||
            any(!is.finite(Sk)))
          stop("invalid smooth penalty in unconditional covariance.",
            call. = FALSE)
        Sk <- 0.5 * (Sk + t(Sk))
        fitted.penalty <- fitted.penalty + Sk
        if(selected[k])
          components[[length(components) + 1L]] <- list(index = jj,
            S = Sk, name = paste0(name, ".s.", term, ".lambda", k),
            parameter = name, term = term, penalty = k)
      }
      actual.penalty <- P[ii, ii, drop = FALSE]
      diag(actual.penalty) <- diag(actual.penalty) -
        vcov_smooth_ridge(object, fit, source)
      scale <- max(1, abs(actual.penalty))
      if(max(abs(fitted.penalty - actual.penalty)) > 1e-7 * scale)
        stop("the stored smooth penalty changed after fitting; unconditional covariance is unavailable.",
          call. = FALSE)
    }
  }
  if(!length(components)) {
    if(state) return(list(active = active, components = components,
      u = matrix(0, length(active), 0L)))
    return(result(V))
  }

  b <- beta[active]
  m <- length(components)
  u <- matrix(0, length(active), m)
  for(i in seq_len(m)) {
    z <- components[[i]]
    ii <- z$index
    u[ii, i] <- drop(z$S %*% b[ii])
  }
  if(state) return(list(active = active, components = components,
    u = u))
  V0 <- V[active, active, drop = FALSE]
  Vu <- V0 %*% u
  cn <- vapply(components, `[[`, character(1L), "name")
  if(!is.null(object$jr)) {
    ## JR stores the curvature of the profiled joint REML criterion.
    if(!isTRUE(object$jr$converged) || is.null(object$jr$covariance))
      stop("joint REML curvature is unavailable for unconditional covariance.",
        call. = FALSE)
    Vr <- object$jr$covariance[cn, cn, drop = FALSE]
    if(any(!is.finite(Vr)))
      stop("invalid joint REML smoothing covariance.", call. = FALSE)
    if(is.null(object$jr$factor.root))
      stop("joint REML covariance factor is unavailable.", call. = FALSE)
    Rr <- object$jr$factor.root[, cn, drop = FALSE]
    if(any(!is.finite(Rr)) || nrow(Rr) != m || ncol(Rr) != m)
      stop("invalid joint REML covariance factor.", call. = FALSE)
  } else {
    ## The penalty null space is left unpenalized in the Laplace term.
    P0 <- P[active, active, drop = FALSE]
    diag(P0) <- diag(P0) - ridge[active]
    ev <- eigen(P0, symmetric = TRUE)
    cut <- length(active) * .Machine$double.eps *
      max(1, max(abs(ev$values)))
    positive <- ev$values > cut
    if(!any(positive))
      stop("unconditional covariance requires a nonzero fitted penalty.",
        call. = FALSE)
    Q <- ev$vectors[, positive, drop = FALSE]
    Pplus <- tcrossprod(sweep(Q, 2L, sqrt(ev$values[positive]), "/"))

    curvature <- matrix(0, m, m)
    trace_pair <- function(M, i, j) {
      zi <- components[[i]]
      zj <- components[[j]]
      C <- M[zi$index, zj$index, drop = FALSE]
      sum((zi$S %*% C %*% zj$S) * C)
    }
    for(i in seq_len(m)) for(j in i:m) {
      z <- -sum(u[, i] * Vu[, j]) -
        0.5 * trace_pair(V0, i, j) +
        0.5 * trace_pair(Pplus, i, j)
      if(i == j) {
        zi <- components[[i]]
        ii <- zi$index
        z <- z + 0.5 * (sum(b * u[, i]) +
          sum(V0[ii, ii, drop = FALSE] * zi$S) -
          sum(Pplus[ii, ii, drop = FALSE] * zi$S))
      }
      curvature[i, j] <- z
      if(i != j) curvature[j, i] <- z
    }
    curvature <- 0.5 * (curvature + t(curvature))
    ## As in mgcv, use positive curvature for posterior mean variation,
    ## and regularize the separate covariance-factor variation. This bounds
    ## the latter when a smoothing parameter is effectively on the boundary.
    ev <- eigen(curvature, symmetric = TRUE)
    ## Discard curvature that cannot be distinguished from numerical zero.
    ## The covariance-factor term below still uses bounded regularization.
    cut <- length(ev$values) * .Machine$double.eps *
      max(1, max(abs(ev$values)))
    positive <- ev$values > cut
    if(any(positive)) {
      Q <- sweep(ev$vectors[, positive, drop = FALSE], 2L,
        sqrt(ev$values[positive]), "/")
      Vr <- tcrossprod(Q)
    } else {
      Vr <- matrix(0, m, m)
    }
    regularization <- if(length(object$family$names) > 1L) 1 / 50 else 1 / 10
    Rr <- t(sweep(ev$vectors, 2L,
      sqrt(pmax(ev$values, 0) + regularization), "/"))
  }
  dimnames(Vr) <- list(cn, cn)

  ## Variation of the posterior mean and of its covariance factor.
  ## Both additions are positive semidefinite, as in mgcv's Vc construction.
  correction <- Vu %*% Vr %*% t(Vu)
  mean.correction[active, active] <- correction
  if(!is.null(object$jr)) {
    dC <- object$jr$factor.derivative[cn]
    if(length(dC) != m || any(vapply(dC, is.null, logical(1L))))
      stop("joint REML covariance-factor derivatives are unavailable.",
        call. = FALSE)
  } else {
    C <- backsolve(R, diag(length(active)))
    dC <- vector("list", m)
    for(i in seq_len(m)) {
      z <- components[[i]]
      A <- crossprod(C[z$index, , drop = FALSE],
        z$S %*% C[z$index, , drop = FALSE])
      B <- A
      B[lower.tri(B)] <- 0
      diag(B) <- diag(B) / 2
      dC[[i]] <- -C %*% B
    }
  }
  for(k in seq_len(nrow(Rr))) {
    D <- matrix(0, length(active), length(active))
    for(i in seq_len(m)) D <- D + Rr[k, i] * dC[[i]]
    addition <- tcrossprod(D)
    factor.correction[active, active] <- factor.correction[active, active] + addition
    correction <- correction + addition
  }

  V[active, active] <- V0 + correction
  V[active, active] <- 0.5 *
    (V[active, active, drop = FALSE] + t(V[active, active, drop = FALSE]))
  result(V, Vr, Vu)
}


## Shared covariance.
vcov_coefficient_blocks <- function(object, coefficient.names = NULL)
{
  if(is.null(coefficient.names))
    coefficient.names <- names(coef(object, full = TRUE, dropall = FALSE))
  parameters <- object$family$names
  blocks <- indices <- setNames(vector("list", length(parameters)), parameters)

  for(j in parameters) {
    prefix <- paste0(j, ".p.")
    ind <- which(startsWith(coefficient.names, prefix))
    if(length(ind)) {
      local <- substring(coefficient.names[ind], nchar(prefix) + 1L)
      blocks[[j]][[1L]] <- list(type = "linear", label = NULL,
        names = local, index = ind, active = seq_along(ind), size = length(ind))
      indices[[j]] <- ind
    }

    for(term in names(object$fitted.specials[[j]])) {
      prefix <- paste0(j, ".s.", term, ".")
      ind <- which(startsWith(coefficient.names, prefix))
      if(!length(ind))
        next
      local <- substring(coefficient.names[ind], nchar(prefix) + 1L)
      blocks[[j]][[length(blocks[[j]]) + 1L]] <- list(
        type = "smooth", label = term, names = local, index = ind,
        active = seq_along(ind), size = length(ind))
      indices[[j]] <- c(indices[[j]], ind)
    }
  }
  list(blocks = blocks, indices = indices)
}

## A compact signature used only to reject stale reusable prediction caches.
vcov_state_signature <- function(object)
{
  list(
    coefficients = unclass(coef(object, full = TRUE, dropall = FALSE)),
    fitted.values = object$fitted.values,
    weights = object$weights,
    jr = if(is.null(object$jr)) NULL else
      list(converged = object$jr$converged,
        covariance = object$jr$covariance),
    linear.penalties = lapply(object$fitted.linear, function(x)
      list(penalty = x$penalty, ridge = x$ridge)),
    special.penalties = lapply(object$fitted.specials, function(x)
      lapply(x, function(z) list(lambdas = z$lambdas, penalty = z$penalty,
        ridge = z$ridge,
        active = z$active)))
  )
}

## A small common representation for consumers that require full joint
## covariance.  It is derived exclusively from the new vcov.gamlss2().
vcov_information <- function(object,
  method = c("joint", "working", "numeric"), .details = FALSE, ...)
{
  method <- match.arg(method)
  beta <- unclass(coef(object, full = TRUE, dropall = FALSE))
  V <- vcov.gamlss2(object, full = TRUE, method = method,
    .details = .details, .information = !.details, ...)
  details <- if(.details) V else NULL
  geometry <- if(.details) NULL else V
  V <- V$covariance
  if(!identical(names(beta), rownames(V)))
    stop("internal covariance and coefficient order do not agree", call. = FALSE)
  structure(c(list(coefficients = beta, covariance = V,
    dimension = length(beta), method = method,
    state = vcov_state_signature(object), geometry = geometry),
    if(.details) list(details = details),
    vcov_coefficient_blocks(object, names(beta))),
    class = "gamlss2.vcov.information")
}

## Row-wise diag(A V A') without allowing unused NA covariance rows to
## contaminate otherwise estimable predictions.
vcov_variance <- function(A, information)
{
  V <- if(inherits(information, "gamlss2.vcov.information"))
    information$covariance else information
  A <- as.matrix(A)
  if(ncol(A) != nrow(V))
    stop("prediction design and covariance dimensions do not agree", call. = FALSE)
  answer <- numeric(nrow(A))
  if(!nrow(A) || !ncol(A))
    return(answer)

  geometry <- if(inherits(information, "gamlss2.vcov.information"))
    information$geometry else NULL
  if(!is.null(geometry)) {
    V <- geometry$unmasked
    affected <- if(any(geometry$aliased))
      rowSums(abs(A[, geometry$aliased, drop = FALSE])) > 0 else
      rep(FALSE, nrow(A))
    if(ncol(geometry$null)) {
      residual <- sqrt(rowSums((A %*% geometry$null)^2))
      scale <- sqrt(rowSums((A %*% geometry$tangent)^2))
      affected <- affected | residual > sqrt(.Machine$double.eps) *
        pmax(scale, .Machine$double.xmin)
    }
    answer <- rowSums((A %*% V) * A)
    scale <- pmax(1, rowSums(abs(A))^2 * max(abs(V)))
    tiny <- answer < 0 & answer > -sqrt(.Machine$double.eps) * scale
    answer[tiny] <- 0
    answer[answer < 0 | affected] <- NA_real_
    return(answer)
  }
  bad <- !is.finite(diag(V))
  affected <- if(any(bad)) rowSums(abs(A[, bad, drop = FALSE])) > 0 else
    rep(FALSE, nrow(A))
  keep <- !bad & colSums(abs(A)) > 0
  if(any(keep)) {
    Vk <- V[keep, keep, drop = FALSE]
    if(any(!is.finite(Vk))) {
      answer[] <- NA_real_
      return(answer)
    }
    Ak <- A[, keep, drop = FALSE]
    answer <- rowSums((Ak %*% Vk) * Ak)
    scale <- pmax(1, rowSums(abs(Ak))^2 * max(abs(Vk)))
    tiny <- answer < 0 & answer > -sqrt(.Machine$double.eps) * scale
    answer[tiny] <- 0
    answer[answer < 0] <- NA_real_
  }
  answer[affected] <- NA_real_
  answer
}

## Gaussian draws from the full covariance. Fixed coefficient directions have
## exactly zero variance and remain at their fitted value.
vcov_draws <- function(information, R, antithetic = FALSE, center = FALSE)
{
  R <- as.integer(R)[1L]
  if(is.na(R) || R < 1L)
    stop("'R' must be a positive integer", call. = FALSE)
  V <- information$covariance
  beta <- information$coefficients
  if(any(!is.finite(diag(V))))
    stop("Gaussian coefficient draws are unavailable with non-estimable coefficients",
      call. = FALSE)
  if(any(diag(V) < 0))
    stop("Gaussian coefficient draws require nonnegative variances",
      call. = FALSE)
  active <- which(diag(V) > 0)
  D <- matrix(0, length(beta), R)
  if(length(active)) {
    C <- tryCatch(chol(V[active, active, drop = FALSE]),
      error = function(e) NULL)
    root <- if(!is.null(C)) t(C) else {
      ## Active constraints can produce a valid singular covariance. Draw
      ## only in its positive eigenspace instead of adding a ridge.
      scale <- sqrt(diag(V)[active])
      ee <- eigen(V[active, active, drop = FALSE] / outer(scale, scale),
        symmetric = TRUE)
      cut <- length(active) * .Machine$double.eps * max(1, abs(ee$values))
      if(any(ee$values < -cut))
        stop("Gaussian coefficient draws require positive semidefinite covariance",
          call. = FALSE)
      keep <- ee$values > cut
      sweep(sweep(ee$vectors[, keep, drop = FALSE], 2L,
        sqrt(ee$values[keep]), "*"), 1L, scale, "*")
    }
    if(isTRUE(antithetic)) {
      R0 <- ceiling(R / 2)
      Z <- matrix(rnorm(ncol(root) * R0), ncol(root), R0)
      Z <- cbind(Z, -Z)[, seq_len(R), drop = FALSE]
    } else {
      Z <- matrix(rnorm(ncol(root) * R), ncol(root), R)
    }
    D[active, ] <- root %*% Z
    if(isTRUE(center))
      D[active, ] <- sweep(D[active, , drop = FALSE], 1L,
        rowMeans(D[active, , drop = FALSE]), "-")
  }
  sweep(D, 1L, beta, "+")
}

## Optimizers can retain either named flags or the original scalar control.
vcov_parameter_fixed <- function(object, name)
{
  fixed <- object$control$fixed
  if(!is.null(names(fixed))) {
    fixed <- as.list(fixed)[[name]]
  } else {
    position <- match(name, object$family$names)
    fixed <- if(length(fixed) >= position) fixed[[position]] else FALSE
  }
  length(fixed) == 1L && !is.na(fixed) && isTRUE(as.logical(fixed))
}

## Compute linear inference once after the optimizer has finished. Within a
## predictor, all smooth coefficients participate in the penalized inverse;
## only the ordinary linear block is retained. Separate predictor systems
## avoid factoring a larger block-diagonal working-information matrix.
vcov_store_local <- function(object, x = object$x, y = object$y,
  model = object$model)
{
  if(inherits(object, "bamlss2") ||
      isTRUE(object$control$.stepwise_candidate) ||
      is.null(object$fitted.values))
    return(object)

  temporary <- object
  temporary$x <- x
  temporary$y <- y
  temporary$model <- model
  class(temporary) <- unique(c(class(temporary), "gamlss2"))
  direct <- if(isTRUE(object$jr$converged))
    object$jr$coefficient.covariance else NULL

  for(j in object$family$names) {
    b <- object$coefficients[[j]]
    if(!length(b)) next
    fixed <- vcov_parameter_fixed(object, j)
    method <- "working"
    if(fixed) {
      V <- matrix(0, length(b), length(b))
    } else if(!is.null(direct)) {
      ## Direct JR already stores the marginal blocks of its joint inverse.
      ii <- match(paste0(j, ".p.", names(b)), rownames(direct))
      if(anyNA(ii))
        stop("cannot match stored JR linear covariance.", call. = FALSE)
      V <- direct[ii, ii, drop = FALSE]
      method <- "joint"
    } else {
      parameter <- temporary
      parameter$coefficients <- temporary$coefficients[j]
      parameter$fitted.linear <- temporary$fitted.linear[j]
      parameter$fitted.specials <- temporary$fitted.specials[j]
      V <- tryCatch(vcov.gamlss2(parameter, full = FALSE, method = "working",
        .linear.only = TRUE),
        error = identity)
    }

    ## Unsupported nonlinear specials must not invalidate a successful fit
    ## or silently leave the old conditional linear standard errors behind.
    object$fitted.linear[[j]]$vcov.error <- NULL
    object$fitted.linear[[j]]$vcov.solver <- NULL
    if(inherits(V, "error")) {
      object$fitted.linear[[j]]$vcov.error <- conditionMessage(V)
      V <- matrix(NA_real_, length(b), length(b))
      method <- "unavailable"
    } else {
      object$fitted.linear[[j]]$vcov.solver <- attr(V, "local.solver", exact = TRUE)
      attr(V, "local.solver") <- NULL
    }
    dimnames(V) <- list(names(b), names(b))
    object$fitted.linear[[j]]$vcov <- V
    object$fitted.linear[[j]]$vcov.method <- method
  }
  object
}

## Fast extraction of covariance stored with fitted terms. Linear blocks
## have been marginalized over smooth coefficients at fitting time; smooth
## blocks retain their term-local covariance. No matrix is refactored here.
vcov_local <- function(object,
  type = c("vcov", "cor", "se", "coef"), full = FALSE)
{
  type <- match.arg(type)
  if(type == "coef")
    return(coef(object, full = full, dropall = FALSE))

  beta <- unclass(coef(object, full = full, dropall = FALSE))
  map <- vcov_coefficient_blocks(object, names(beta))$blocks
  V <- matrix(0, length(beta), length(beta),
    dimnames = list(names(beta), names(beta)))
  for(j in object$family$names) {
    fixed <- vcov_parameter_fixed(object, j)
    for(block in map[[j]]) {
      if(fixed || !length(block$index)) next
      source <- if(is.null(block$label)) object$fitted.linear[[j]] else
        object$fitted.specials[[j]][[block$label]]
      B <- source$vcov
      if(is.null(block$label) && !inherits(object, "bamlss2")) {
        if(!is.null(source$vcov.error)) {
#          warning("local linear covariance is unavailable for parameter '", j,
#            "': ", source$vcov.error, call. = FALSE)
        } else if(length(object$fitted.specials[[j]]) &&
            is.null(source$vcov.method)) {
#          warning("stored linear covariance for parameter '", j,
#            "' does not account for smooth uncertainty; refit the model.",
#            call. = FALSE)
          B <- NULL
        }
      }
      if(is.null(B) || !identical(dim(as.matrix(B)), c(block$size, block$size))) {
        V[block$index, ] <- V[, block$index] <- NA_real_
      } else {
        B <- as.matrix(B)
        if(all(block$names %in% rownames(B)) &&
            all(block$names %in% colnames(B)))
          B <- B[block$names, block$names, drop = FALSE]
        V[block$index, block$index] <- B
      }
    }
  }
  unavailable <- is.na(diag(V))
  if(any(unavailable))
    V[unavailable, ] <- V[, unavailable] <- NA_real_
  if(type == "se") {
    answer <- sqrt(diag(V))
    names(answer) <- rownames(V)
    return(answer)
  }
  if(type == "cor") {
    s <- sqrt(diag(V))
    V <- V / outer(s, s)
    diag(V) <- ifelse(is.finite(s) & s > 0, 1, NA_real_)
  }
  V
}

## Further helpers.
vcov_inverse <- function(K, names = colnames(K), forced.na = rep(FALSE, nrow(K)),
  fixed = rep(FALSE, nrow(K)), constraints = NULL, H = NULL, P = NULL,
  reference = NULL)
{
  K <- as.matrix(K)
  p <- nrow(K)
  if(!is.numeric(K) || ncol(K) != p || any(!is.finite(K)))
    stop("invalid joint penalized information matrix.", call. = FALSE)
  if(length(forced.na) != p || length(fixed) != p)
    stop("invalid coefficient status map.", call. = FALSE)
  scale <- sqrt(abs(diag(K)))
  scale[scale == 0] <- 1
  A <- K / outer(scale, scale)
  if(max(c(0, abs(A - t(A)))) > 1e-7 * max(c(1, abs(A))))
    stop("joint penalized information is not symmetric.", call. = FALSE)
  K <- 0.5 * (K + t(K))
  active <- which(!forced.na & !fixed)
  V <- matrix(0, p, p, dimnames = list(names, names))
  null <- matrix(0, p, 0L)
  tangent <- matrix(0, p, 0L)
  R <- NULL
  if(length(active)) {
    Q <- diag(length(active))
    Ka <- K[active, active, drop = FALSE]
    if(!is.null(reference) && !is.null(H) && !is.null(P) &&
        max(abs(P)) > 1e6) {
      E <- eigen(reference[active, active, drop = FALSE], symmetric = TRUE)
      keep <- E$values > length(active) * .Machine$double.eps *
        max(1, abs(E$values))
      Q <- E$vectors[, c(which(!keep), which(keep)), drop = FALSE]
      Pa <- matrix(0, length(active), length(active))
      if(any(keep)) {
        ii <- sum(!keep) + seq_len(sum(keep))
        U <- Q[, ii, drop = FALSE]
        Pr <- crossprod(U, P[active, active, drop = FALSE] %*% U)
        E <- eigen(0.5 * (Pr + t(Pr)), symmetric = TRUE)
        cut <- length(ii) * .Machine$double.eps * max(1, abs(E$values))
        if(any(E$values < -cut))
          stop("joint penalty is indefinite on its declared range.", call. = FALSE)
        Q[, ii] <- U %*% E$vectors
        Pa[ii, ii] <- diag(pmax(E$values, 0), length(ii))
      }
      Ka <- crossprod(Q, H[active, active, drop = FALSE] %*% Q) + Pa
    }
    scale <- sqrt(abs(diag(Ka)))
    scale[scale == 0] <- 1
    A <- Ka / outer(scale, scale)
    L <- sweep(Q, 2L, scale, "/")
    Z <- diag(length(active))
    if(!is.null(constraints) && nrow(constraints)) {
      C <- constraints[, active, drop = FALSE] %*% L
      norm <- sqrt(rowSums(C^2))
      C <- C[norm > 0, , drop = FALSE] / norm[norm > 0]
      if(nrow(C)) {
        decomposition <- qr(t(C), tol = 1e-10)
        Z <- qr.Q(decomposition, complete = TRUE)
        Z <- Z[, seq_len(ncol(Z)) > decomposition$rank, drop = FALSE]
      }
    }
    A <- crossprod(Z, A %*% Z)
    A <- 0.5 * (A + t(A))
    size <- sqrt(rowSums(L^2))
    L <- L %*% Z
    deterministic <- sqrt(rowSums(L^2)) <= 8 * p * .Machine$double.eps * size
    L[deterministic, ] <- 0
    if(ncol(A)) {
      d <- sqrt(abs(diag(A)))
      d[d == 0] <- 1
      A <- A / outer(d, d)
      L <- sweep(L, 2L, d, "/")
      tangent <- matrix(0, p, ncol(L))
      tangent[active, ] <- L
      R <- tryCatch(chol(A), error = function(e) NULL)
      if(!is.null(R) && rcond(R) > sqrt(ncol(A) * .Machine$double.eps)) {
        root <- L %*% backsolve(R, diag(ncol(A)))
      } else {
        E <- eigen(A, symmetric = TRUE)
        cut <- 8 * ncol(A) * .Machine$double.eps * max(1, abs(E$values))
        if(any(E$values < -cut))
          stop("joint penalized information is indefinite on the constraint tangent space. Use method = \"working\" only if that approximation is intended.",
            call. = FALSE)
        keep <- E$values > cut
        root <- L %*% sweep(E$vectors[, keep, drop = FALSE], 2L,
          sqrt(E$values[keep]), "/")
        if(any(!keep)) {
          null <- matrix(0, p, sum(!keep))
          null[active, ] <- L %*% E$vectors[, !keep, drop = FALSE]
        }
        R <- NULL
      }
      V[active, active] <- tcrossprod(root)
      if(ncol(L) == length(active) && !ncol(null)) {
        if(is.null(R)) R <- chol(A)
        R <- qr.R(qr(R %*% solve(L, tol = 0), tol = 0))
        R <- R * ifelse(diag(R) < 0, -1, 1)
      } else R <- NULL
    }
  }
  unmasked <- V
  bad <- forced.na & !fixed
  if(ncol(null)) {
    size <- sqrt(rowSums(null^2))
    bad <- bad | size > sqrt(.Machine$double.eps) *
      pmax(sqrt(rowSums(tangent^2)), .Machine$double.xmin)
  }
  V[bad, ] <- V[, bad] <- NA_real_
  list(covariance = V, factor = R, unmasked = unmasked, null = null,
    tangent = tangent, aliased = forced.na & !fixed)
}

vcov_regular_family <- function(family, bn, par = NULL, y = NULL, prior = NULL)
{
  nonregular <- family$nonregular
  if(family$family[1L] %in% "ALD") nonregular <- union(nonregular, "mu")
  bad <- intersect(bn, nonregular)
  if(length(bad))
    stop("observed-Hessian inference is unavailable for ", family$family[1L],
      " with free ", paste(bad, collapse = ", "),
      " coefficients; use method = 'working'.", call. = FALSE)
  if("mu" %in% bn && family$family[1L] %in% "BCPE" && !is.null(par) &&
      any(y == par$mu & par$tau < 2 & prior > 0))
    stop("observed-Hessian inference is unavailable at the BCPE location cusp; use method = 'working'.",
      call. = FALSE)
  invisible(NULL)
}

vcov_family <- function(family)
{
  if(is.list(family$score)) {
    scores <- family$score
    family$score <- function(par, y, which, ...)
      scores[[which]](par = par, y = y, ...)
  }
  family
}

vcov_smooth_ridge <- function(object, fit, source)
{
  if(!is.null(object$jr$coefficient.covariance)) return(0)
  if(!is.null(fit$ridge)) return(fit$ridge)
  if(!inherits(source, "mgcv.smooth") || !is.null(source$special.wfit))
    return(0)
  criterion <- source$control$criterion
  if(is.null(criterion)) criterion <- source$control$method
  if(is.null(criterion)) criterion <- object$control$criterion
  if(is.null(criterion))
    criterion <- if(isTRUE(object$control$logLik)) "aicc" else "reml"
  S <- source[["S", exact = TRUE]]
  fixed <- if(is.null(source$sp)) FALSE else all(source$sp >= 0)
  local <- !isTRUE(source$fixed) && !fixed && length(S) &&
    any(vapply(S, function(z) any(z != 0), logical(1L))) &&
    (tolower(criterion) == "reml" ||
      (isTRUE(source$localML) && length(S) == 1L && is.null(source$sp)))
  if(local) 0 else 1e-05
}

