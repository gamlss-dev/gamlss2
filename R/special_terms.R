## Special conditional inference tree constructor.
tree <- function(formula, ...)
{
  stopifnot(requireNamespace("rpart"))
  if(!inherits(formula, "formula")) {
    formula <- as.character(substitute(formula))
    formula <- as.formula(paste("~", formula))
    environment(formula) <- sys.frame(-1)
  }
  st <- list()
  ctr <- list(...)
  st$control <- do.call(rpart::rpart.control, ctr)
  st$formula <- formula
  st$term <- all.vars(formula)
  st$label <- paste0("tree(", paste0(gsub(" ", "", as.character(formula)), collapse = ""), ")")
  st$data <- model.frame(formula)
  class(st) <- c("special", "tree")
  return(st)
}

## tree fitting function for the backfitting algorithm.
special_fit.tree <- function(x, z, w, y, eta, j, family, control, ...)
{
  wscale <- mean(w, na.rm = TRUE)
  if(is.finite(wscale) && wscale > 0)
    w <- w / wscale
  f <- update(x$formula, response_z ~ .)
  x$data$response_z <- z
  x$data$w <- w
  rval <- list(
    "model" = rpart::rpart(formula = f, data = x$data, weights = w,
      control = x$control)
  )
  rval$fitted.values <- predict(rval$model)
  rval$shift <- mean(rval$fitted.values)
  rval$fitted.values <- rval$fitted.values - rval$shift
  frame <- rval$model$frame
  leaves <- frame$var == "<leaf>"
  size <- sum(leaves)
  edf <- 2 * size - 1
  rval$edf <- edf
  class(rval) <- "tree.fitted"
  return(rval)
}

## A ct predict method.
special_predict.tree.fitted <- function(x, data, ...)
{
  p <- predict(x$model, newdata = data, type = "vector")
  p <- p - x$shift
  return(p)
}

## Special conditional inference forest constructor.
cf <- function(formula, ...)
{
  stopifnot(requireNamespace("partykit"))
  if(!inherits(formula, "formula")) {
    formula <- as.character(substitute(formula))
    formula <- as.formula(paste("~", formula))
    environment(formula) <- sys.frame(-1)
  }
  st <- list()
  ctr <- list(...)
  ntree <- ctr$ntree
  if(is.null(ntree))
    ntree <- 100L
  ctr$ntree <- NULL
  st$control <- do.call(partykit::ctree_control, ctr)
  st$formula <- formula
  st$term <- all.vars(formula)
  st$label <- special_term_label(st$term, "cf")
  st$data <- model.frame(formula)
  st$ntree <- ntree
  class(st) <- c("special", "cf")
  return(st)
}

## The fitting function for the backfitting algorithm.
special_fit.cf <- function(x, z, w, y, eta, j, family, control, ...)
{
  wscale <- mean(w, na.rm = TRUE)
  if(is.finite(wscale) && wscale > 0)
    w <- w / wscale
  f <- update(x$formula, response_z ~ .)
  x$data$response_z <- z
  rval <- list(
    "model" = partykit::cforest(formula = f, data = x$data, weights = w,
      control = x$control, ntree = x$ntree)
  )
  rval$fitted.values <- predict(rval$model)
  rval$shift <- mean(rval$fitted.values)
  rval$fitted.values <- rval$fitted.values - rval$shift
  rval$edf <- x$ntree
  class(rval) <- "cf.fitted"
  return(rval)
}

## A predict method.
special_predict.cf.fitted <- function(x, data, se.fit = FALSE, ...)
{
  if(se.fit) {
    ct <- lapply(seq_along(x$model$nodes), function(i) partykit::as.constparty(
      partykit::party(x$model$nodes[[i]], data = x$model$data, terms = x$model$terms,
      fitted = data.frame(
        `(response)` = x$model$fitted[["(response)"]],
        `(weights)` = x$model$weights[[i]],
        check.names = FALSE))
    ))
    p <- sapply(ct, predict, newdata = data)
    p <- apply(p, 1, quantile, prob = c(0.05, 0.5, 0.95))
    p <- t(p)
    colnames(p) <- c("lower", "fit", "upper")
  } else {
    p <- predict(x$model, newdata = data, type = "response")
  }
  p <- p - x$shift
  return(p)
}

## Now ctree.
ct <- function(formula, ...)
{
  stopifnot(requireNamespace("partykit"))
  if(!inherits(formula, "formula")) {
    formula <- as.character(substitute(formula))
    formula <- as.formula(paste("~", formula))
    environment(formula) <- sys.frame(-1)
  }
  st <- list()
  ctr <- list(...)
  st$control <- do.call(partykit::ctree_control, ctr)
  st$formula <- formula
  st$term <- all.vars(formula)
  st$label <- special_term_label(st$term, "ct")
  st$data <- model.frame(formula)
  class(st) <- c("special", "ct")
  return(st)
}

special_fit.ct <- function(x, z, w, y, eta, j, family, control, ...)
{
  wscale <- mean(w, na.rm = TRUE)
  if(is.finite(wscale) && wscale > 0)
    w <- w / wscale
  f <- update(x$formula, response_z ~ .)
  x$data$response_z <- z
  x$data$w <- w
  rval <- list(
    "model" = partykit::ctree(formula = f, data = x$data, weights = w,
      control = x$control)
  )
  rval$fitted.values <- predict(rval$model)
  rval$shift <- mean(rval$fitted.values)
  rval$fitted.values <- rval$fitted.values - rval$shift
  rval$edf <- length(partykit::nodeids(rval$model, terminal = TRUE))
  class(rval) <- "ct.fitted"
  return(rval)
}

special_predict.ct.fitted <- function(x, data, ...)
{
  p <- predict(x$model, newdata = data, type = "response")
  p <- p - x$shift
  return(p)
}

## ps2() & pb2() wrapper function using s().
ps <- pb <- function(x, k = 20, ...)
{
  sx <- s(x, bs = "ps", k = k, ...)
  sx$term <- deparse(substitute(x))
  sx$label <- paste0("pb2(", sx$term, ")")
  sx$control <- list("criterion" = "ml")
  sx$localML <- TRUE
  return(sx)
}

## The constructor function is used in the formula
## when calling gamlss2().
n <- function(formula, ...)
{
  if(!inherits(formula, "formula")) {
    formula <- as.character(substitute(formula))
    formula <- as.formula(paste("~", formula))
    environment(formula) <- sys.frame(-1)
  }

  stopifnot(requireNamespace("nnet"))

  ## List for setting up the special model term.
  st <- list()

  ## List of control arguments.
  ctr <- list(...)
  if(is.null(ctr$size))
    ctr$size <- 50
  if(is.null(ctr$maxit))
    ctr$maxit <- 1000
  if(is.null(ctr[["decay"]]))
    ctr$decay <- 0.1
  if(is.null(ctr$trace))
    ctr$trace <- FALSE
  if(is.null(ctr$MaxNWts))
    ctr$MaxNWts <- 10000
  if(is.null(ctr$scale))
    ctr$scale <- TRUE

  ## Put all information together.
  st$control <- ctr
  st$formula <- formula
  st$term <- all.vars(formula)
  st$label <- special_term_label(st$term, "n")
  st$data <- model.frame(formula)

  ## Scale per default!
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

  ## Assign the "special" class and the new class "n".
  class(st) <- c("special", "n")

  return(st)
}

## Set up the special "n" model term fitting function
special_fit.n <- function(x, z, w, control, ...)
{
  ## Model formula needs to be updated.
  .fnns <- update(x$formula, response_z ~ .)

  ## Assign current working response.
  x$data$response_z <- z
  x$data$weights_w <- w

  ## Possible weights from last iteration.
  transfer <- list(...)$transfer
  Wts <- transfer$Wts

  ## Term controls override an explicitly supplied global selection criterion.
  criteria <- c("aic", "aicc", "bic", "gaic", "gcv")
  criterion <- x$control$criterion
  if(is.null(criterion)) {
    criterion <- control$criterion
    if(is.null(criterion) || length(x$control$decay) != 1L ||
      !tolower(criterion) %in% criteria)
      criterion <- "fixed"
  }
  criterion <- match.arg(tolower(criterion), c("fixed", criteria))

  ## Estimate model.
  nnc <- parse(text = paste0('nnet::nnet(formula = .fnns, data = x$data, weights = weights_w,',
      'size = x$control$size, maxit = x$control$maxit, decay = x$control$decay,',
      'trace = x$control$trace, MaxNWts = x$control$MaxNWts, linout = TRUE',
      if(!is.null(Wts)) ', Wts = Wts)' else ')'))

  if(criterion == "fixed") {
    rval <- list("model" = eval(nnc))
  } else {
    decay <- x$control$decay
    if(!is.numeric(decay) || length(decay) != 1L ||
      !is.finite(decay) || decay < 0)
      stop("decay selection in n() requires a nonnegative scalar decay")
    if(!is.null(transfer$decay))
      decay <- transfer$decay
    stopifnot(length(decay) == 1L, is.finite(decay), decay >= 0)

    grid <- x$control$decay.grid
    if(is.null(grid)) {
      center <- if(decay > 0) decay else 0.1
      grid <- pmin(1e8, pmax(1e-8, center * c(0.1, 1, 10)))
    }
    if(!is.numeric(grid) || !length(grid) || any(!is.finite(grid)) ||
      any(grid < 0))
      stop("decay.grid in n() must contain finite nonnegative values")
    ## Retain the current decay and evaluate it first, also as the reference
    ## for the RS safeguard. No candidate requires a final refit.
    grid <- unique(c(decay, grid))
    if(!any(w > 0))
      grid <- decay
    K <- x$control$K
    if(is.null(K))
      K <- if(is.null(control$K)) 2 else control$K
    stopifnot(is.numeric(K), length(K) == 1L, is.finite(K), K >= 0)

    ## Prepare the formula design once. Candidate fits and EDF calculations
    ## use the matrix interface; restore formula metadata on the selected fit.
    mf <- do.call(stats::model.frame, list(
      formula = .fnns,
      data = x$data,
      weights = x$data[["weights_w"]]
    ))
    Terms <- attr(mf, "terms")
    X <- model.matrix(Terms, mf)
    contrasts <- attr(X, "contrasts")
    X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
    response <- model.response(mf)
    weights <- model.weights(mf)
    stopifnot(nrow(X) == length(z), length(weights) == length(w))
    if(is.null(Wts)) {
      nw <- (ncol(X) + 1L) * x$control$size + x$control$size + 1L
      ## One common random initialization, matching nnet's default range.
      Wts <- runif(nw, -0.7, 0.7)
    }

    best <- NULL
    scores <- rep(Inf, length(grid))
    for(i in seq_along(grid)) {
      model <- nnet::nnet(x = X, y = response, weights = weights,
        size = x$control$size, Wts = Wts, decay = grid[i],
        maxit = x$control$maxit, trace = x$control$trace,
        MaxNWts = x$control$MaxNWts, linout = TRUE)
      fitted <- drop(model$fitted.values)
      shift <- mean(fitted)
      fitted <- fitted - shift
      edf <- get_nnet_edf(model, X, w)
      rss <- sum(w * (z - fitted)^2)
      ## nnet's model$value includes the decay penalty; selection uses only
      ## the unpenalized, centered working loss and the EDF penalty.
      if(is.finite(rss) && is.finite(edf) &&
        !(criterion == "aicc" && length(z) <= edf + 1) &&
        !(criterion == "gcv" && length(z) <= edf)) {
        score <- smooth.construct_score(rss, edf, length(z), K,
          criterion)$value
        if(is.finite(score))
          scores[i] <- score
      }
      if(is.null(best) || scores[i] < best$ic$value) {
        best <- list("model" = model, "fitted.values" = fitted,
          "shift" = shift, "edf" = edf, "decay" = grid[i],
          "ic" = list("criterion" = criterion, "value" = scores[i],
            "rss" = rss, "edf" = edf, "K" = K))
      }
    }
    rval <- best
    rval$model$terms <- Terms
    rval$model$coefnames <- colnames(X)
    rval$model$call <- nnc[[1L]]
    rval$model$call$decay <- rval$decay
    rval$model$na.action <- attr(mf, "na.action")
    rval$model$contrasts <- contrasts
    rval$model$xlevels <- .getXlevels(Terms, mf)
    class(rval$model) <- c("nnet.formula", "nnet")

    ## A nonlinear network cannot be reconstructed from an interpolation of
    ## fitted effects. Accept its selected weights and decay as one state,
    ## including coefficient updates that retain the same decay.
    changed <- is.null(transfer$Wts) ||
      !identical(rval$model$wts, transfer$Wts) ||
      (!is.null(transfer$decay) && rval$decay != transfer$decay)
    scored <- is.finite(scores[1L]) && is.finite(rval$ic$value)
    rval$.rs_smoothing <- list("changed" = changed, "scored" = scored,
      "improved" = scored && rval$ic$value <= scores[1L],
      "old" = scores[1L], "new" = rval$ic$value, "criterion" = criterion)
    rval$transfer <- list("Wts" = rval$model$wts, "decay" = rval$decay,
      "criterion.evaluations" = length(grid))
    rval$scalex <- x$scalex
    class(rval) <- "n.fitted"
    return(rval)
  }

  ## Get the fitted.values.
  ## nnet returns a one-column matrix for a scalar response.  A special term
  ## contributes one vector to the additive predictor; retaining that matrix
  ## turns the working response into a matrix and can break a following
  ## special fitter (notably partykit::ctree()).
  rval$fitted.values <- drop(predict(rval$model))

  ## Transferring the weights for the next backfitting iteration.
  ## Note, "transfer" can be used to transfer anything from one
  ## iteration to the next.
  rval$transfer <- list("Wts" = rval$model$wts)

  ## Center fitted values.
  rval$shift <- mean(rval$fitted.values)
  rval$fitted.values <- rval$fitted.values - rval$shift

  ## Degrees of freedom.
  ## rval$edf <- length(coef(rval$model))
  rval$edf <- get_nnet_edf(rval$model, x$data, w)

  ## Possible scaling.
  rval$scalex <- x$scalex

  ## Assign class for predict method.
  class(rval) <- "n.fitted"

  return(rval)
}

## Centered Gauss-Newton EDF for the scalar, linear-output network fitted by
## special_fit.n(). data must contain the inputs as used in fitting (scaled
## when n(scale = TRUE)); w contains the current working weights.
get_nnet_edf <- function(object, data, w = rep(1, nrow(data)))
{
  stopifnot(inherits(object, "nnet"), object$n[3L] == 1L,
    object$n[2L] > 0L, object$nsunits == 1L + sum(object$n[1:2]),
    !isTRUE(object$entropy), !isTRUE(object$softmax))

  ## Build the design only once, with the fitted factor contrasts. As in
  ## predict.nnet(), the network itself supplies its bias weights.
  if(inherits(object, "nnet.formula")) {
    Terms <- delete.response(object$terms)
    mf <- model.frame(Terms, data, na.action = na.pass, xlev = object$xlevels)
    X <- model.matrix(Terms, mf, contrasts.arg = object$contrasts)
    X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  } else {
    X <- as.matrix(data)
  }
  nobs <- nrow(X)
  p <- ncol(X)
  size <- object$n[2L]
  nw <- length(object$wts)
  nh <- (p + 1L) * size
  decay <- rep_len(object$decay, nw)
  stopifnot(nobs > 0L, p == object$n[1L], nw == nh + size + 1L,
    identical(as.numeric(object$conn),
      as.numeric(c(rep(c(0L, seq_len(p)), size), 0L, p + seq_len(size)))),
    length(w) == nobs, all(is.finite(w)), all(w >= 0),
    all(is.finite(X)), all(is.finite(object$wts)),
    length(object$decay) %in% c(1L, nw),
    all(is.finite(decay)), all(decay >= 0))
  active <- w > 0
  if(!any(active))
    return(0)

  ## Analytic Jacobian, in nnet's destination-unit weight order. Match its
  ## sigmoid saturation at +/-15, including zero derivatives outside it.
  X <- cbind(1, X)
  hidden <- X %*% matrix(object$wts[seq_len(nh)], nrow = p + 1L)
  H <- plogis(hidden)
  H[hidden < -15] <- 0
  H[hidden > 15] <- 1
  slopes <- sweep(H * (1 - H), 2L,
    object$wts[nh + 1L + seq_len(size)], "*")
  J <- matrix(0, nrow = nobs, ncol = nw)
  for(k in seq_len(size)) {
    ii <- (k - 1L) * (p + 1L) + seq_len(p + 1L)
    J[, ii] <- X * slopes[, k]
  }
  J[, nh + 1L] <- 1
  J[, nh + 1L + seq_len(size)] <- H

  ## Centering is unweighted, including observations with zero working
  ## weight. trace(C S) = trace(S) - colMeans(J)' A+ J' w, with
  ## A = J' W J + diag(decay); the SSE's common factor 2 cancels.
  u <- colMeans(J)
  sw <- sqrt(w[active])
  B <- J[active, , drop = FALSE] * sw
  m <- nrow(B)

  if(m < nw && all(decay > 0)) {
    ## Woodbury: factor an m x m system rather than an nw x nw system.
    sd <- sqrt(decay)
    B <- sweep(B, 2L, sd, "/")
    G <- tcrossprod(B)
    A <- G
    diag(A) <- diag(A) + 1
    R <- tryCatch(chol(A), error = function(e) NULL)
    if(!is.null(R)) {
      Ai <- chol2inv(R)
      correction <- sum(drop(B %*% (u / sd)) * drop(Ai %*% sw))
      return(as.numeric(sum(G * Ai) - correction))
    }
    ## If the scaled system is numerically singular, use the unscaled
    ## penalized system below with a pseudoinverse.
    B <- J[active, , drop = FALSE] * sw
  } else if(m < nw && all(decay == 0)) {
    ## The unpenalized pseudoinverse also admits a smaller system.
    eig <- eigen(tcrossprod(B), symmetric = TRUE)
    keep <- eig$values > nw * .Machine$double.eps * max(abs(eig$values))
    if(!any(keep))
      return(0)
    V <- eig$vectors[, keep, drop = FALSE]
    correction <- sum(drop(crossprod(V, B %*% u)) *
      drop(crossprod(V, sw)) / eig$values[keep])
    return(as.numeric(sum(keep) - correction))
  }

  G <- crossprod(B)
  A <- G
  diag(A) <- diag(A) + decay
  v <- drop(crossprod(B, sw))
  if(all(decay > 0)) {
    R <- tryCatch(chol(A), error = function(e) NULL)
    if(!is.null(R)) {
      Ai <- chol2inv(R)
      return(as.numeric(sum(G * Ai) - sum(u * drop(Ai %*% v))))
    }
  }

  ## Zero decay, redundant weights or a failed Cholesky factorization.
  eig <- eigen(A, symmetric = TRUE)
  keep <- eig$values > nw * .Machine$double.eps * max(abs(eig$values))
  if(!any(keep))
    return(0)
  V <- eig$vectors[, keep, drop = FALSE]
  JV <- B %*% V
  raw <- sum(colSums(JV^2) / eig$values[keep])
  correction <- sum(drop(crossprod(V, u)) *
    drop(crossprod(V, v)) / eig$values[keep])
  return(as.numeric(raw - correction))
}

## Finally, the predict method.
special_predict.n.fitted <- function(x, data, se.fit = FALSE, ...)
{
  if(!is.null(x$scalex)) {
    for(j in names(x$scalex)) {
      data[[j]] <- (data[[j]] - x$scalex[[j]][1]) / diff(x$scalex[[j]])
    }
  }
  p <- drop(predict(x$model, newdata = data, type = "raw"))
  p <- p - x$shift
  if(se.fit)
    p <- data.frame("fit" = p)
  return(p)
}

## Compact labels shared by special model terms.
special_term_label <- function(v, prefix = "lin", max_terms = 3)
{
  n <- length(v)
  if(n <= max_terms) {
    inside <- paste(v, collapse = "+")
  } else {
    inside <- paste0(
      paste0(v[1:(max_terms - 1)], collapse = "+"),
      "+... [", n, "]"
    )
  }
  paste0(prefix, "(", inside, ")")
}

## Linear model terms wrapper.
lin <- function(x, ..., ridge = FALSE, scale = FALSE)
{
  x_expr <- substitute(x)
  x_txt  <- deparse1(x_expr, backtick = TRUE)

  f <- try(as.formula(x_txt), silent = TRUE)
  is_f <- !inherits(f, "try-error")

  if(!is_f) {
    vdot <- as.list(substitute(list(...)))[-1]
    vars <- c(x_txt, vapply(vdot, deparse1, character(1), backtick = TRUE))
    f <- as.formula(paste("~", paste(vars, collapse = "+")))
  }

  v <- all.vars(f)

  label_terms <- v
  if(ridge && ":" %in% all.names(f, functions = TRUE)) {
    tl <- attr(terms(f), "term.labels")
    if(length(tl))
      label_terms <- tl
  }

  sx <- list(
    formula = f,
    term    = v,
    label   = special_term_label(label_terms, if(ridge) "ridge" else "lin"),
    by      = "NA",
    dim     = length(v),
    scale   = scale
  )

  if(!ridge) {
    sx$sp <- 1e-10
  }

  class(sx) <- "lin.smooth.spec"
  sx
}

ridge <- function(...)
{
  lin(..., ridge = TRUE, scale = TRUE)
}

smooth.construct.lin.smooth.spec <- function(object, data, knots)
{
  if(is.null(object$formula)) {
    object$formula <- as.formula(paste("~0+", paste(object$term, collapse = "+")))
    object$ridge <- TRUE
    object$scale <- TRUE
  }
  object$X <- model.matrix(object$formula, data = if(is.list(data)) 
    data[all.vars(reformulate(names(data))) %in% all.vars(object$formula)]
    else data)
  if(any(grepl("(Intercept)", colnames(object$X), fixed = TRUE))) {
    object$X <- object$X[, -1L, drop = FALSE]
  }
  if(object$scale || isTRUE(object$center)) {
    sx <- list()
    for(j in seq_len(ncol(object$X))) {
      xj <- object$X[, j]
      sdj <- sd(xj)
      if(is.finite(sdj) && sdj > 0) {
        if(!object$scale)
          sdj <- 1
        nm <- colnames(object$X)[j]
        muj <- mean(xj)
        sx[[as.character(j)]] <- list("mean" = muj, "sd" = sdj)
        object$X[, j] <- (xj - muj) / sdj
      }
    }
    object$scalex <- sx
  }
  object$bs.dim <- ncol(object$X)
  object$S <- list(diag(object$bs.dim))
  object$rank <- object$bs.dim
  object$null.space.dim <- 0
  object$C <- matrix(0, 0, ncol(object$X))
  object$side.constrain <- FALSE
  class(object) <- "lin.effect"
  return(object)
}

Predict.matrix.lin.effect <- function(object, data) 
{
  if(is.list(data)) 
    data <- data[all.vars(reformulate(names(data))) %in% all.vars(object$formula)]
  X <- model.matrix(object$formula, model.frame(object$formula, data, na.action = na.pass))
  if(any(grepl("(Intercept)", colnames(X), fixed = TRUE))) {
    X <- X[, -1L, drop = FALSE]
  }
  if(!is.null(object$scalex)) {
    for(j in as.integer(names(object$scalex))) {
      jc <- as.character(j)
      X[, j] <- (X[, j] - object$scalex[[jc]]$mean) / object$scalex[[jc]]$sd
    }
  }
  X[!is.finite(X)] <- 0
  return(X)
}

## Random effects.
re <- function(random, correlation = NULL, ...)
{
  stopifnot(requireNamespace("nlme"))

  call <- match.call(expand.dots = FALSE)

  ## List for setting up the special model term.
  st <- list()

  ## List of control arguments.
  ctr <- list(...)
  if(is.null(ctr$method))
    ctr$method <- "ML"

  fixed <- if(is.null(ctr$fixed)) ~1 else ctr$fixed
  ctr$fixed <- NULL

  ## Put all information together.
  st$fixed <- fixed
  ## Update fixed formula for working response z.
  st$fixed <- update(st$fixed, response_z ~ .)
  st$random <- random

  vr <- try(stats::formula(random), silent = TRUE)
  if(!inherits(vr, "try-error")) {
    vr <- all.vars(formula(as.Formula(random), lhs = 0, collapse = TRUE))
  } else {
    vr <- all.vars(call[[2L]])
  }

  st$term <- c(all.vars(stats::formula(fixed)), vr)

  if(!is.null(correlation)) {
    st$correlation <- correlation
    cf <- try(stats::formula(correlation), silent = TRUE)
    if(!inherits(cf, "try-error"))
      st$term <- c(st$term, all.vars(cf))
  }

  st$label <- gsub(" ", "", deparse(call))
  st$label <- gsub("re(", "re2(", st$label, fixed = TRUE)
  st$method <- ctr$method
  ctr$method <- NULL
  if(!is.null(ctr$control))
    st$control <- do.call(nlme::lmeControl, ctr$control)
  else
    st$control <- nlme::lmeControl()

  ## Assign data.
  env <- environment(random)
  if(is.null(env))
    env <- parent.frame()
  ff <- as.formula(paste("~", paste(st$term, collapse = "+")), env = env)
  st$data <- model.frame(ff)

  if(!all(i <- (st$term %in% names(st$data)))) {
    fi <- as.formula(paste("~", paste(st$term[!i], collapse = "+")), env = env)
    mf <- try(model.frame(fi), silent = TRUE)
    if(inherits(mf, "try-error")) {
      if(inherits(random, "formula")) {
        mf <- try(model.frame(fi), silent = TRUE)
      }
    } else {
      if(inherits(random, "formula")) {
        mf2 <- try(model.frame(fi), silent = TRUE)
        if(!inherits(mf2, "try-error"))
          mf <- cbind(mf, mf2)
      }
    }
    mf <- mf[, unique(names(mf)), drop = FALSE]
    st$data <- cbind(st$data, mf)
  }

  ## Assign the "special" class and the new class "n".
  class(st) <- c("special", "re")

  return(st)
}

re_fixed_matrix <- function(fit, data)
{
  terms <- delete.response(fit$terms)
  contrasts <- fit$contrasts[intersect(names(fit$contrasts), all.vars(terms))]
  data <- model.frame(terms, data = data, na.action = na.pass,
    xlev = lapply(contrasts, rownames))
  model.matrix(terms, data, contrasts.arg = contrasts)
}

re_design <- function(fit, data)
{
  re <- fit$modelStruct$reStruct
  groups <- nlme::getGroups(data, form = nlme::getGroupsFormula(fit),
    level = seq_along(re))
  if(is.factor(groups))
    groups <- data.frame(groups)
  names(groups) <- names(fit$groups)
  if(ncol(groups) > 1L) {
    for(j in 2:ncol(groups))
      groups[[j]] <- factor(paste(groups[[j - 1L]], groups[[j]], sep = "/"))
  }

  data <- model.frame(nlme::asOneFormula(formula(re), formula(fit)[-2L]),
    data = data, na.action = na.pass, xlev = lapply(fit$contrasts, rownames))
  for(nm in intersect(names(data), names(fit$contrasts)))
    attr(data[[nm]], "contrasts") <- fit$contrasts[[nm]]
  Z <- model.matrix(re, data, contrast = fit$contrasts)
  ncols <- attr(Z, "ncols")
  columns <- split(seq_len(ncol(Z)), rep(names(ncols), ncols))
  matrices <- lapply(names(groups), function(nm) {
    root <- t(nlme::pdMatrix(re[[nm]], factor = TRUE)) * fit$sigma
    root <- root[attr(Z, "nams")[[nm]], , drop = FALSE]
    Z[, columns[[nm]], drop = FALSE] %*% root
  })
  names(matrices) <- names(groups)
  list(groups = groups, matrices = matrices)
}

re_block_matrix <- function(design, rows, groups)
{
  sizes <- vapply(design$matrices, ncol, integer(1L))
  Z <- matrix(0, length(rows), sum(sizes * lengths(groups)))
  offset <- 0L
  for(nm in names(groups)) {
    index <- match(as.character(design$groups[[nm]][rows]), groups[[nm]])
    known <- which(!is.na(index))
    for(j in seq_len(sizes[[nm]])) {
      Z[cbind(known, offset + (index[known] - 1L) * sizes[[nm]] + j)] <-
        design$matrices[[nm]][rows[known], j]
    }
    offset <- offset + sizes[[nm]] * length(groups[[nm]])
  }
  Z
}

re_covariance <- function(fit, data, groups = NULL)
{
  design <- re_design(fit, data)
  X <- re_fixed_matrix(fit, data)
  order <- do.call(order, fit$groups)
  scale <- rep(1 / fit$sigma, nrow(data))
  if(!is.null(fit$modelStruct$varStruct))
    scale[order] <- nlme::varWeights(fit$modelStruct$varStruct) / fit$sigma

  correlation <- fit$modelStruct$corStruct
  matrices <- indices <- list()
  if(!is.null(correlation)) {
    matrices <- nlme::corMatrix(correlation)
    if(is.matrix(matrices)) {
      matrices <- list(matrices)
      indices <- list(order)
    } else {
      cg <- as.character(nlme::getGroups(correlation))
      indices <- lapply(names(matrices), function(g) order[cg == g])
    }
  }

  rows <- split(seq_len(nrow(data)), design$groups[[1L]], drop = TRUE)
  if(is.null(groups))
    groups <- design$groups
  all.rows <- split(seq_len(nrow(groups)), groups[[1L]], drop = TRUE)
  blocks <- list()
  information <- correction <- matrix(0, ncol(X), ncol(X))
  edf <- 0
  for(g in names(all.rows)) {
    i <- rows[[g]]
    if(is.null(i))
      i <- integer()
    levels <- lapply(groups, function(x) unique(as.character(x[all.rows[[g]]])))
    Z <- re_block_matrix(design, i, levels)
    A <- cbind(X[i, , drop = FALSE], Z) * scale[i]
    if(length(matrices)) {
      for(j in seq_along(matrices)) {
        if(!indices[[j]][1L] %in% i)
          next
        k <- match(indices[[j]], i)
        A[k, ] <- forwardsolve(t(chol(matrices[[j]])), A[k, , drop = FALSE])
      }
    }
    Xi <- A[, seq_len(ncol(X)), drop = FALSE]
    Zi <- A[, ncol(X) + seq_len(ncol(Z)), drop = FALSE]
    Q <- crossprod(Zi)
    C <- chol2inv(chol(diag(ncol(Z)) + Q))
    T <- C %*% crossprod(Zi, Xi)
    information <- information + crossprod(Xi - Zi %*% T) + crossprod(T)
    correction <- correction + crossprod(T)
    edf <- edf + sum(C * Q)
    blocks[[g]] <- list(groups = levels, covariance = C, fixed = T)
  }
  fixed <- if(ncol(X)) chol2inv(chol(information)) else information
  edf <- max(0, edf - sum(fixed * correction))
  for(g in names(blocks)) {
    T <- blocks[[g]]$fixed
    blocks[[g]]$covariance <- blocks[[g]]$covariance +
      T %*% fixed %*% t(T)
    blocks[[g]]$fixed <- NULL
  }
  list(edf = edf, blocks = blocks)
}

special_fit.re <- function(x, z, w, control, y = NULL, eta = NULL,
  j = NULL, family = NULL, ...)
{
  if(!length(w) || !length(w) %in% c(1L, nrow(x$data)) ||
      any(!is.finite(w)) || any(w < 0))
    stop("random effects require finite, nonnegative working weights")
  w <- rep_len(w, nrow(x$data))
  active <- w > 0
  if(!any(active))
    stop("random effects require at least one positive working weight")
  data <- x$data
  data$response_z <- z
  training <- data[active, , drop = FALSE]
  training$weights_w <- 1 / w[active]

  args <- list(
    "fixed" = x$fixed,
    "data" = training,
    "random" = x$random,
    "weights" = nlme::varFixed(~ weights_w),
    "method" = x$method,
    "control" = x$control,
    "keep.data" = FALSE
  )
  if(!is.null(x$correlation))
    args$correlation <- x$correlation
  if(!is.null(y) && !is.null(eta) && !is.null(j) && !is.null(family) &&
      (is.null(args$control$sigma) || args$control$sigma <= 0)) {
    response.dependent <- tryCatch({
      par <- family$map2par(eta)
      response <- y
      if(is.matrix(y))
        response[] <- y[rev(seq_len(nrow(y))), , drop = FALSE]
      else
        response[] <- rev(y)
      information <- function(value) {
        if(is.null(family$update))
          deriv_checks(family$hessian(par = par, y = value, which = j),
            is.weight = TRUE)
        else
          family$update(par = par, y = value, eta = eta[[j]], which = j)$weights
      }
      observed <- information(y)
      probe <- information(response)
      length(observed) == length(probe) && length(observed) > 0L &&
        all(is.finite(observed)) && all(is.finite(probe)) &&
        any(abs(observed - probe) > 1e-6 * pmax(1, abs(observed), abs(probe)))
    }, error = function(e) FALSE, warning = function(w) FALSE)
    if(isTRUE(response.dependent))
      args$control$sigma <- 1
  }
  rval <- list("model" = do.call(nlme::lme, args))
  rval$coefficients <- nlme::ranef(rval$model)
  groups <- if(any(!active)) re_design(rval$model, data)$groups else NULL
  rval$random.covariance <- re_covariance(rval$model, training, groups)
  rval$edf <- rval$random.covariance$edf
  rval$fitted.values <- special_predict.re.fitted(rval, data)
  class(rval) <- "re.fitted"
  return(rval)
}

special_predict.re.fitted <- function(x, data, se.fit = FALSE, alpha = 0.05, ...)
{
  fit <- x$model
  stopifnot(inherits(fit, "lme"))
  if(nrow(data) == 0) {
    if(!se.fit) return(numeric(0))
    return(data.frame(fit = numeric(0), lower = numeric(0), upper = numeric(0)))
  }
  lvl <- length(fit$modelStruct$reStruct)
  fixed <- drop(re_fixed_matrix(fit, data) %*% nlme::fixef(fit))
  p <- as.numeric(predict(fit, newdata = data, level = lvl, ...) - fixed)
  covariance <- x$random.covariance
  design <- NULL
  if(anyNA(p) && !is.null(covariance)) {
    design <- re_design(fit, data)
    for(g in names(covariance$blocks)) {
      i <- which(is.na(p) & as.character(design$groups[[1L]]) == g)
      block <- covariance$blocks[[g]]
      for(nm in names(block$groups))
        i <- i[as.character(design$groups[[nm]][i]) %in% block$groups[[nm]]]
      if(!length(i))
        next
      p[i] <- 0
      if(lvl > 1L) {
        for(j in seq_len(lvl - 1L)) {
          pj <- as.numeric(predict(fit, data[i, , drop = FALSE], level = j, ...)) - fixed[i]
          p[i[!is.na(pj)]] <- pj[!is.na(pj)]
        }
      }
    }
  }
  if(!se.fit) return(p)
  if(length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1)
    stop("alpha must be between zero and one")
  if(is.null(covariance)) {
    training <- nlme::getData(fit)
    if(is.null(training))
      training <- eval(fit$call$data, environment(formula(fit)))
    covariance <- re_covariance(fit, training)
  }
  if(is.null(design))
    design <- re_design(fit, data)
  rows <- split(seq_len(nrow(data)), design$groups[[1L]], drop = TRUE)
  se <- rep(NA_real_, nrow(data))
  for(g in intersect(names(rows), names(covariance$blocks))) {
    i <- rows[[g]]
    block <- covariance$blocks[[g]]
    Z <- re_block_matrix(design, i, block$groups)
    se[i] <- sqrt(pmax(0, rowSums((Z %*% block$covariance) * Z)))
  }
  z <- qnorm(1 - alpha / 2)
  data.frame(fit = p, lower = p - z * se, upper = p + z * se)
}


## Loess smoother.
lo <- function(formula, ...) 
{
  ## Ensure it's a formula.
  if(!inherits(formula, "formula")) {
    formula <- as.character(substitute(formula))
    formula <- as.formula(paste("~", formula))
    environment(formula) <- sys.frame(-1)
  }

  ## List for setting up the special model term. 
  st <- list()

  st$control <- list(...)
  st$term <- all.vars(formula) 
  st$label <- paste0("lo(", paste0(gsub(" ", "",
    as.character(formula)), collapse = ""), ")") 
  st$data <- model.frame(formula)

  ## New model formula used for fitting.
  st$formula <- update(formula, response_z ~ .)

  ## Assign the "special" class and the new class "n".
  class(st) <- c("special", "lo")

  return(st) 
}

special_fit.lo <- function(x, z, w, control, ...)
{
  ## Assign current working response.
  x$data$response_z <- z
  x$data$weights_w <- w

  ## Set up loess call.
  call <- "loess(formula = x$formula, data = x$data, weights = weights_w"

  ## Add optional control parameters.
  if(!is.null(x$control)) {
    for(j in names(x$control))
      call <- paste0(call, ", ", j, "= x$control$", j)
  }

  call <- paste0(call, ")")

  ## Estimate model.
  rval <- list("model" = eval(parse(text = call)))

  ## Get the fitted.values.
  rval$fitted.values <- fitted(rval$model) 

  ## Center fitted values. 
  rval$shift <- mean(rval$fitted.values)
  rval$fitted.values <- rval$fitted.values - rval$shift 

  ## Degrees of freedom.
  rval$edf <-  rval$model$trace.hat

  ## Assign class for predict method. 
  class(rval) <- "lo.fitted" 

  return(rval) 
}

## Loess predict method.
special_predict.lo.fitted <- function(x, data, se.fit = FALSE, ...) 
{
  p <- as.numeric(predict(x$model, newdata = data))
  p <- p - x$shift
  if(se.fit)
    p <- data.frame("fit" = p)
  return(p)
}

## glmnet-based model term.
gnet <- function(formula, ...)
{
  stopifnot(requireNamespace("glmnet"))

  ## Ensure it's a formula.
  if(inherits(formula, "matrix"))
    stop("only formulas are allowed!")

  if(!inherits(formula, "formula")) {
    formula <- as.character(substitute(formula))
    formula <- as.formula(paste("~", formula))
    environment(formula) <- sys.frame(-1)
  }

  ## List for setting up the special model term.
  st <- list()
  st$control <- list(...)
  if(is.null(st$control$criterion))
    st$control$criterion <- "bic"
  st$term <- all.vars(formula)
  st$label <- paste0("gnet(", paste0(gsub(" ", "",
    as.character(formula)), collapse = ""), ")")
  st$X <- model.matrix(formula)
  if(length(j <- grep("(Intercept)", colnames(st$X), fixed = TRUE))) {
    st$X <- st$X[, -j, drop = FALSE]
  }
  st$formula <- formula

  ## Assign the "special" class and the glmnet implementation class.
  class(st) <- c("special", "glmnet")

  return(st)
}

special_fit.glmnet <- function(x, z, w, control, ...)
{
  ## Set up glmnet call.
  call <- "glmnet::glmnet(x = x$X, y = z, weights = w"

  ## Add optional control parameters.
  if(!is.null(x$control)) {
    nc <- names(x$control)
    nc <- nc[nc != "criterion"]
    for(j in nc)
      call <- paste0(call, ", ", j, "= x$control$", j)
  }

  call <- paste0(call, ")")

  ## Estimate model.
  rval <- list("model" = eval(parse(text = call)))

  ## Get optimum lambda using IC.
  p <- predict(rval$model, newx = x$X)
  cm <- coef(rval$model)
  rss <- apply(p, 2, function(f) {
    sum(w * (z - f)^2)
  })
  edf <- apply(cm , 2, function(b) { sum(abs(b) >  1e-10) })
  n <- length(z)

  ## Penalty.
  K <- control$K
  if(is.null(K))
    K <- 2

  ic <- switch(tolower(x$control$criterion),
    "gcv" = rss * n / (n - edf)^2,
    "aic" = rss + 2 * edf,
    "gaic" = rss + K * edf,
    "aicc" = rss + 2 * edf + (2 * edf * (edf + 1)) / (n - edf - 1),
    "bic" = rss + log(n) * edf
  )
  i <- which.min(ic)

  ## Save optimum lambda.
  rval$lambda <- rval$model$lambda[i]

  ## Get the fitted.values.
  rval$fitted.values <- p[, i]

  ## Save coefficients.
  rval$coefficients <- cm[, i]

  ## Center fitted values. 
  rval$shift <- mean(rval$fitted.values)
  rval$fitted.values <- rval$fitted.values - rval$shift

  ## Degrees of freedom.
  rval$edf <-  edf[i]

  ## Formula, needed for prediction.
  rval$formula <- x$formula

  ## IC and full edfs for plotting.
  rval$ic <- list("criterion" = x$control$criterion, "value" = ic, "edf" = edf)

  ## Assign class for predict method. 
  class(rval) <- "glmnet.fitted" 

  return(rval) 
}

## glmnet predict method.
special_predict.glmnet.fitted <- function(x, data, se.fit = FALSE, ...) 
{
  X <- model.matrix(x$formula, data = data)
  if(length(j <- grep("(Intercept)", colnames(X), fixed = TRUE))) {
    X <- X[, -j, drop = FALSE]
  }
  p <- as.numeric(predict(x$model, newx = X, s = x$lambda))
  p <- p - x$shift
  if(se.fit)
    p <- data.frame("fit" = p)
  return(p)
}

## Normal Lasso scaling (center + per-column RMS scaling).
normal_scale <- function(X) {
  X <- as.matrix(X)
  n <- nrow(X)
  cn <- colnames(X)
  if(is.null(cn)) stop("normal_scale: X must have colnames")

  mu <- setNames(colMeans(X), cn)
  Xc <- sweep(X, 2, mu[cn], "-")
  cn2 <- setNames(colSums(Xc^2), cn)
  s <- setNames(sqrt(n / pmax(cn2, 1e-12)), cn)

  function(X) {
    X <- as.matrix(X)
    if(is.null(colnames(X))) stop("normal_scale: X must have colnames")
    X <- X[, cn, drop = FALSE]
    Xc <- sweep(X, 2, mu[cn], "-")
    Xs <- sweep(Xc, 2, s[cn], "*")
    colnames(Xs) <- cn
    rownames(Xs) <- rownames(X)
    Xs
  }
}

## Fused scaling (scale only, no centering).
fused_scale <- function(X) {
  X <- as.matrix(X)
  n <- nrow(X)
  cn <- colnames(X)
  if(is.null(cn)) stop("fused_scale: X must have colnames")

  cn2 <- colSums(X^2)
  s <- sqrt(n / pmax(mean(cn2), 1e-12))
  s <- as.numeric(s)

  function(X) {
    X <- as.matrix(X)
    if(is.null(colnames(X))) stop("fused_scale: X must have colnames")
    X <- X[, cn, drop = FALSE]
    Xs <- X * s
    colnames(Xs) <- cn
    rownames(Xs) <- rownames(X)
    Xs
  }
}

## Group scaling (center + QR-based orthonormalization).
group_scale <- function(X) {
  X <- as.matrix(X)
  n <- nrow(X)
  cn <- colnames(X)
  if(is.null(cn)) stop("group_scale: X must have colnames")

  mu <- setNames(colMeans(X), cn)
  Xc <- sweep(X, 2, mu[cn], "-")

  decomp <- qr(Xc)
  if(decomp$rank < ncol(Xc)) stop("group_scale: X not full rank after centering")

  R <- qr.R(decomp)
  Tmat <- solve(R) * sqrt(n)

  function(X) {
    X <- as.matrix(X)
    if(is.null(colnames(X))) stop("group_scale: X must have colnames")
    X <- X[, cn, drop = FALSE]
    Xc <- sweep(X, 2, mu[cn], "-")
    Xs <- Xc %*% Tmat
    colnames(Xs) <- cn
    rownames(Xs) <- rownames(X)
    Xs
  }
}

## Matrix block standardization.
blockstand <- function(x, n)
{
  cn <- colnames(x)
  decomp <- qr(x)
  if(decomp$rank < ncol(x))
    stop("block standardization cannot be computed, matrix is not of full rank!")
  scale <- qr.R(decomp) * 1 / sqrt(n)
  x <- qr.Q(decomp) * sqrt(n)
  attr(x, "blockscale") <- scale
  colnames(x) <- cn
  x
}

## Special lasso from Groll et al.
la <- function(x, type = 1, const = 1e-05, ...)
{
  call <- match.call()

  xn <- substitute(x)

  formula <- try(as.formula(xn), silent = TRUE)

  if(!inherits(formula, "try-error")) {
    xn <- all.vars(formula)
    environment(formula) <- environment(x)
  } else {
    xn <- as.character(xn)
    formula <- NULL
  }

  ## List for setting up the special model term. 
  st <- list()
  st$control <- list(...)
  if(is.null(st$control$criterion))
    st$control$criterion <- "bic"
  if(is.null(st$control$scale))
    st$control$scale <- TRUE
  st$term <- xn 
  st$label <- gsub(" ", "", paste0("la(", as.character(deparse(call[[2]])), ")"))

  if(!is.null(formula)) {
    st$X <- model.matrix(formula,
      contrasts.arg = st$control$contrasts.arg,
      xlev = st$control$xlev)
  } else {
    if(is.factor(x)) {
      st$lev <- levels(x)
      st$is_ordered <- inherits(x, "ordered")
      if(st$is_ordered) {
        x <- ordered(as.character(x), levels = st$lev)
      } else {
        x <- factor(as.character(x), levels = st$lev)
      }
      st$X <- model.matrix(~ x, contrasts.arg = st$control$contrasts.arg,
        xlev = st$control$xlev)
      colnames(st$X) <- gsub("x", "", colnames(st$X))
      st$is_factor <- TRUE
    } else {
      st$X <- x
    }
  }

  if(is.null(dim(st$X))) {
    st$X <- matrix(st$X, ncol = 1L)
  }
  if(is.null(colnames(st$X))) {
    colnames(st$X) <- if(length(st$term)) st$term[1L] else "x"
  }

  cn <- colnames(st$X)
  if(!is.null(cn) && length(j <- grep("(Intercept)", cn, fixed = TRUE))) {
    st$X <- st$X[, -j, drop = FALSE]
  }

  st$colnames <- colnames(st$X)
  st$formula <- formula
  st$control$const <- const

  lt <- c("normal", "group", "ordinal", "nominal")
  if(!is.character(type))
    type <- lt[type[1L]]
  st$lasso_type <- lt[match(type, lt)]

  if(st$control$scale && (st$lasso_type == "group")) {
    st$scale_fun <- group_scale(st$X)
  }

  if(st$control$scale && (st$lasso_type %in% c("ordinal", "nominal"))) {
    st$scale_fun <- fused_scale(st$X)
  }

  if(st$control$scale && is.null(st$scale_fun) && st$lasso_type == "normal") {
    st$scale_fun <- normal_scale(st$X)
  }

  if(!is.null(st$scale_fun)) {
    st$X <- st$scale_fun(st$X)
  }

  if(st$lasso_type %in% c("ordinal", "nominal")) {
    if(is.null(st$control$ridge)) {
      st$control$ridge <- TRUE
    }
  }

  ## Assign the "special" class and the new class "n".
  class(st) <- c("special", "lasso")

  return(st) 
}

special_fit.lasso <- function(x, z, w, control, transfer, ...)
{
  control$criterion <- if(is.null(control$lasso.criterion)) {
    x$control$criterion
  } else {
    control$lasso.criterion
  }

  ridge <- isTRUE(control$add_ridge) || isTRUE(x$control$ridge)

  K <- control$K
  if(is.null(K))
    K <- 2

  k <- ncol(x$X)
  XW <- x$X * w
  XWX <- crossprod(XW, x$X)
  XWz <- crossprod(XW, z)
  n <- length(z)
  logn <- log(n)

  bml <- try(solve(XWX + diag(1e-08, k), XWz), silent = TRUE)
  if(inherits(bml, "try-error"))
    bml <- try(solve(XWX + diag(1e-07, k), XWz), silent = TRUE)
  if(inherits(bml, "try-error"))
    bml <- try(solve(XWX + diag(1e-06, k), XWz), silent = TRUE)
  if(inherits(bml, "try-error"))
    bml <- try(solve(XWX + diag(1e-05, k), XWz), silent = TRUE)
  if(inherits(bml, "try-error"))
    bml <- try(solve(XWX + diag(1e-04, k), XWz), silent = TRUE)
  if(inherits(bml, "try-error"))
    stop("cannot compute the ML estimator for the lasso term!")

  bml[abs(bml) < 1e-08] <- 1e-08

  b0 <- transfer$coefficients

  if(is.null(b0))
    b0 <- bml

  ## Penalty function.
  if(x$lasso_type == "normal") {
    pen <- function(b) {
      A <- 1 / sqrt(b^2 + x$control$const)
      A <- A * 1 / abs(bml)
      A <- if(length(A) < 2L) matrix(A, 1, 1) else diag(A)
      A
    }
  }

  if(x$lasso_type == "group") {
    pen <- function(b) {
      df <- ncol(x$X)
      A <- 1 / rep(sqrt(sum(b^2)), df) * 1 / rep(sqrt(sum(bml^2)), df)
      A <- if(length(A) < 2L) matrix(A, 1, 1) else diag(A)
      A
    }
  }

  if(x$lasso_type == "nominal") {
    pen <- function(b) {
      k <- ncol(x$X)
      Af <- matrix(0, ncol = choose(k, 2), nrow = k)
      combis <- combn(k, 2)
      for(ff in 1:ncol(combis)){
        Af[combis[1, ff], ff] <- 1
        Af[combis[2, ff], ff] <- -1
      }
      Af <- cbind(diag(k), Af)
      w <- rep(0, length = ncol(Af))
      df <- colSums(abs(x$X) > 0)
      nref <- n - sum(df)
      for(k in 1:ncol(Af)) {
        if(nref < 0) {
          w[k] <- 1
        } else {
          ok <- which(Af[, k] != 0)
          w[k] <- if(length(ok) < 2) {
            2 / (k + 1) * sqrt((df[ok[1]] + nref) / n)
          } else {
            2 / (k + 1) * sqrt((df[ok[1]] + df[ok[2]]) / n)
          }
        }
        w[k] <- w[k] * 1 / abs(t(Af[, k]) %*% bml)
      }
      A <- 0
      for(k in 1:ncol(Af)) {
        tAf <- t(Af[, k])
        d <- drop(tAf %*% b)
        A <- A + w[k] / sqrt(d^2 + x$control$const) * Af[, k] %*% tAf
      }
      A
    }
  }

  if(x$lasso_type == "ordinal") {
    pen <- function(b) {
      k <- ncol(x$X)
      Af <- diff(diag(k + 1))
      Af[1, 1] <- 1
      Af <- Af[, -ncol(Af), drop = FALSE]
      w <- rep(0, length = ncol(Af))
      df <- colSums(abs(x$X) > 0)
      nref <- n - sum(df)
      for(k in 1:ncol(Af)) {
        if(nref < 0) {
          w[k] <- 1
        } else {
          ok <- which(Af[, k] != 0)
          w[k] <- if(length(ok) < 2) {
            sqrt((df[ok[1]] + nref) / n)
          } else {
            sqrt((df[ok[1]] + df[ok[2]]) / n)
          }
        }
        w[k] <- w[k] * 1 / abs(t(Af[, k]) %*% bml)
      }
      A <- 0
      for(k in 1:ncol(Af)) {
        tAf <- t(Af[, k])
        d <- drop(tAf %*% b)
        A <- A + w[k] / sqrt(d^2 + x$control$const) * Af[, k] %*% tAf
      }
      A
    }
  }

  S <- pen(b0)

  if(ridge)
    S <- list(S, diag(ncol(S)))

  fl <- function(l, rf = FALSE, coef = FALSE) {
    A <- if(ridge) {
      XWX + l[1] * S[[1]] + l[2] * S[[2]]
    } else {
      XWX + l * S
    }

    P <- try(chol2inv(chol(A)), silent = TRUE)

    if(inherits(P, "try-error")) {
      dj <- max(1e-10, 1e-12 * mean(diag(A)))
      P <- try(solve(A + diag(dj, nrow(A))), silent = TRUE)
      if(inherits(P, "try-error"))
        return(Inf)
    }

    b <- drop(P %*% XWz)

    fit <- drop(x$X %*% b)

    edf <- sum(diag(XWX %*% P))

    if(rf) {
      names(b) <- colnames(x$X)
      return(list("coefficients" = b, "fitted.values" = fit, "edf" = edf,
        "lambda" = l, "vcov" = P, "df" = n - edf))
    } else {
      rss <- sum(w * (z - fit)^2)

      rval <- switch(tolower(control$criterion),
        "gcv" = rss * n / (n - edf)^2,
        "aic" = rss + 2 * edf,
        "gaic" = rss + K * edf,
        "aicc" = rss + 2 * edf + (2 * edf * (edf + 1)) / (n - edf - 1),
        "bic" = rss + logn * edf
      )

      if(coef) {
        rval <- list("ic" = rval, "coefficients" = b)
        names(rval$coefficients) <- colnames(x$X)
      }

      return(rval)
    }
  }

  ## Set up smoothing parameters.
  lambda <- if(is.null(transfer$lambda)) 10 else transfer$lambda
  if(ridge)
    lambda <- rep(lambda, length.out = 2L)

  opt <- nlminb(lambda, objective = fl, lower = lambda / 100, upper = lambda * 100)

  rval <- fl(opt$par, rf = TRUE)

  ## Tranfer arguments.
  rval$transfer <- list("lambda" = rval$lambda, "coefficients" = rval$coefficients)

  ## Arguments needed for prediction and path plots.
  keep <- c("formula", "term", "blockscale", "X", "colnames",
    "scale_fun", "is_factor", "lev", "is_ordered", "control")
  rval[keep] <- x[keep]
  rval$z <- z
  rval$w <- w
  rval$XWX <- XWX
  rval$XWz <- XWz
  rval$S <- S
  rval$K <- K
  rval$criterion <- control$criterion
  rval$label <- x$label

  names(rval$coefficients) <- colnames(rval$X)

  ## Assign class for predict method. 
  class(rval) <- "lasso.fitted"

  return(rval)
}

## Lasso predict method.
special_predict.lasso.fitted <- function(x, data, se.fit = FALSE, ...) 
{
  ## Build design matrix.
  if(!is.null(x$formula)) {
    X <- model.matrix(x$formula, data = data, na.action = na.pass,
      contrasts.arg = x$control$contrasts.arg,
      xlev = x$control$xlev)
  } else {
    if(isTRUE(x$is_factor)) {
      vals <- as.character(data[[x$term]])
      bad <- which(!is.na(vals) & !(vals %in% x$lev))
      if(length(bad)) {
        print(head(unique(vals[bad]), 20))
        stop("Found values not in training levels")
      }
      lev <- x$lev
      if(is.null(lev))
        lev <- levels(data[[x$term]])
      if(isTRUE(x$is_ordered)) {
        data[[x$term]] <- ordered(as.character(data[[x$term]]), levels = lev)
      } else {
        data[[x$term]] <- factor(as.character(data[[x$term]]), levels = lev)
      }
      X <- model.matrix(~ data[[x$term]], na.action = na.pass)
      colnames(X) <- gsub("data[[x$term]]", "", colnames(X), fixed = TRUE)
    } else {
      X <- data[[x$term]]
    }
  }

  if(is.null(dim(X))) {
    X <- matrix(X, ncol = 1L)
  }
  if(is.null(colnames(X))) {
    colnames(X) <- if(length(x$term)) x$term[1L] else "x"
  }

  if(length(j <- grep("(Intercept)", colnames(X), fixed = TRUE))) {
    X <- X[, -j, drop = FALSE]
  }

  if(!is.null(x$colnames)) {
    X <- X[, x$colnames, drop = FALSE]
  }

  ## Scale.
  if(!is.null(x$scale_fun)) {
    X <- x$scale_fun(X)
  } else if(!is.null(x$blockscale)) {
    X <- X %*% x$blockscale
  }

  fit <- drop(X %*% x$coefficients)

  if(se.fit) {
    se <- rowSums((X %*% x$vcov) * X)
    se <- 2 * sqrt(se)
    fit <- cbind("fit" = fit, "lower" = fit - se, "upper" = fit + se)
  }

  return(fit)
}

## Lasso plotting function.
plot_lasso <- function(x, terms = NULL,
  which = c("criterion", "coefficients"),
  zoom = c(3, 4), spar = TRUE, ...)
{
  which <- match.arg(which)

  lwd <- list(...)$lwd
  col <- list(...)$col
  if(is.null(lwd))
    lwd <- 1.5
  if(is.null(col))
    col = 1

  if(inherits(x, "gamlss2")) {
    x <- specials(x, drop = FALSE)
    cx <- sapply(x, class)

    if(!any(j <- cx %in% c("lasso.fitted", "glmnet.fitted")))
      return(invisible(NULL))

    if(!is.null(terms)) {
      if(is.character(terms))
        terms <- grep2(terms, names(x), fixed = TRUE)
      x <- x[terms]
    }
 
    cx <- sapply(x, class)

    lmbd <- NULL
    if(any(jj <- cx == "lasso.fitted")) {
      x <- x[jj]
      lmbd <- sapply(x, function(z) z$lambda[1L])
    } else {
      return(invisible(NULL))
    }

    if(!is.null(lmbd)) {
      lambdas <- NULL
      if(is.null(zoom))
        zoom <- c(3, 4)
      zoom <- rep(zoom, length.out = 2L)
      zoom <- rev(zoom)
      grid <- list(...)$grid
      if(is.null(grid))
        grid <- 50
      for(l in lmbd) {
        lambdas <- c(lambdas, c(seq(log(l) - abs(log(l)) * zoom[1L], log(l), length = grid), log(l),
          seq(log(l), log(l) + abs(log(l)) * zoom[2L], length = grid)))
      }
      lambdas <- exp(sort(unique(lambdas)))
    }

    nx <- names(x)

    if(spar) {
      opar <- par(no.readonly = TRUE)
      par(mfrow = n2mfrow(length(nx)))
      if(which == "coefficients")
        par(mar = c(4, 4, 4, 8))
      on.exit(par(opar))
    }

    for(i in 1:length(nx))
      plot_lasso(x[[i]], which = which, lambdas = lambdas, label = nx[i], ...)
  } else {
    if(!is.null(x$model)) {
      lambdas <- log(x$model$lambda)
      i <- which.min(x$ic$value)
      if(which == "criterion") {
        plot(lambdas, x$ic$value, type = "l",
          xlab = expression(log(lambda)), ylab = toupper(x$ic$criterion),
          lwd = lwd, col = col, ...)
      } else {
        cm <- as.matrix(coef(x$model))
        matplot(lambdas, t(cm), type = "l", lty = 1,
          lwd = lwd, col = col,
          xlab = expression(log(lambda)), ylab = "Coefficients")
      }

      abline(v = lambdas[i], lty = 2, col = "lightgray")

      axis(3, at = lambdas[i], labels = bquote(lambda == .(round(exp(lambdas[i]), 4)) ~ ", edf =" ~ .(x$ic$edf[i])))
    } else {
      lambdas <- list(...)$lambdas
      n <- length(x$z)
      logn <- log(n)

      cm <- ic <- edfs <- NULL

      for(l in lambdas) {
        if(is.list(x$S)) {
          P <- try(chol2inv(chol(x$XWX + l*x$S[[1]] + x$lambda[2]*x$S[[2]])),
            silent = TRUE)
        } else {
          P <- try(chol2inv(chol(x$XWX + l*x$S)), silent = TRUE)
        }

        if(inherits(P, "try-error"))
          P <- solve(x$XWX + x$S)

        b <- drop(P %*% x$XWz)

        fit <- drop(x$X %*% b)

        edf <- sum(diag(x$XWX %*% P))

        rss <- sum(x$w * (x$z - fit)^2)

        icl <- switch(tolower(x$criterion),
          "gcv" = rss * n / (n - edf)^2,
          "aic" = rss + 2 * edf,
          "gaic" = rss + x$K * edf,
          "aicc" = rss + 2 * edf + (2 * edf * (edf + 1)) / (n - edf - 1),
          "bic" = rss + logn * edf
        )

        ic <- c(ic, icl)
        edfs <- c(edfs, edf)
        cm <- rbind(cm, b)
      }

      lab <- list(...)$label

      rind <- rev(1:length(ic))
      xlim <- rev(range(log(lambdas)))

      xlab <- list(...)$xlab
      if(is.null(xlab))
        xlab <- expression(log(lambda))

      ylab <- list(...)$ylab
      if(is.null(ylab))
        ylab <- if(which == "criterion") toupper(x$criterion) else "Coefficients"

      ylim <- list(...)$ylim

      if(which == "criterion") {
        plot(log(lambdas), ic, type = "l", lwd = lwd, col = col,
          xlab = xlab, ylab = ylab,
          main = "", axes = FALSE, xlim = xlim, ylim = ylim)
      } else {
        matplot(log(lambdas), cm,
          type = "l", lty = 1, lwd = lwd, col = col,
          xlab = xlab, ylab = ylab,
          main = "", axes = FALSE, xlim = xlim, ylim = ylim)

        names <- list(...)$names
        if(is.null(names))
          names <- TRUE
        if(isFALSE(names))
          names <- NULL
        if(!is.null(names)) {
          if(!is.character(names)) {
            names <- colnames(x$X)
            if(is.null(names))
              names <- paste0("x", 1:ncol(x$X))
          }

          if(length(names) < ncol(x$X))
            names <- rep(names, length.out = ncol(x$X))
          names <- names[1:ncol(x$X)]

          if(!all(names == "")) {
            at <- cm[1, ]

            ## Sort coefficient endpoints from top to bottom.
            o <- order(at, decreasing = TRUE)
            plab <- at[o]
            labs <- names[o]

            ## Minimum vertical separation needed for one line of text,
            ## expressed in the coordinates of the current plotting window.
            cex.axis <- par("cex.axis")

            label.spacing <- list(...)$label.spacing
            if(is.null(label.spacing))
              label.spacing <- 1.2

            minsep <- label.spacing * strheight(
              "M",
              units = "user",
              cex = cex.axis
            )

            ## Form groups of labels that are too close vertically.
            grp <- integer(length(plab))
            grp[1L] <- 1L

            if(length(plab) > 1L) {
              for(i in 2:length(plab)) {
                grp[i] <- grp[i - 1L] +
                  as.integer(abs(plab[i - 1L] - plab[i]) > minsep)
              }
            }

            ii <- split(seq_along(plab), grp)

            ## Combine labels within a group and center the resulting
            ## multiline label on the corresponding coefficient endpoints.
            labs2 <- vapply(ii, function(j) {
                lj <- labs[j][!is.na(labs[j])]
                paste(lj, collapse = ",")
              }, character(1L))

            at2 <- vapply(ii, function(j)
              mean(plab[j]),
              numeric(1L))

            ## Keep ticks at the actual coefficient endpoints.
            axis(4,
              at = at,
              labels = FALSE
            )

            ## Draw labels separately, with merged labels centered on their group.
            axis(4,
              at = at2,
              labels = labs2,
              tick = FALSE,
              las = 1,
              gap.axis = -1
            )
          }
        }
      }

      box()
      axis(1)
      axis(2)

      i <- which.min(ic[rind])
      lo <- log(lambdas)[rind][i]

      abline(v = log(x$lambda[1L]), lty = 2, col = "lightgray")

      main <- list(...)$main
      if(is.null(main))
        main <- TRUE
      if(isTRUE(main) | is.character(main)) {
        if(is.character(main)) {
          mtext(main, side = 3, line = 1.5, font = 2, cex = 1.2)
        } else {
          mtext(bquote(log(lambda) == .(round(log(x$lambda), 3)) ~ " edf =" ~ .(round(x$edf, 2))), side = 3, line = 0.3, cex = 0.8)
          mtext(lab, side = 3, line = 1.5, font = 2, cex = 1.2)
        }
      }
      if(isTRUE(list(...)$info)) {
        cex.info <- list(...)$cex.info
        if(is.null(cex.info))
          cex.info <- 1
        mtext(bquote(log(lambda) == .(round(log(x$lambda), 3)) ~ " edf =" ~ .(round(x$edf, 2))), side = 3, line = 0.3, cex = cex.info)
      }
    }
  }
  return(invisible(NULL))
}

## Information criterion used by the free-knot term.
fk_ic <- function(rss, n, edf, criterion = "bic", K = 2)
{
  if(!is.finite(rss) || !is.finite(edf) || n < 1L)
    return(Inf)

  switch(criterion,
    "gcv" = if(n > edf) rss * n / (n - edf)^2 else Inf,
    "aic" = rss + 2 * edf,
    "gaic" = rss + K * edf,
    "aicc" = if(n > edf + 1) {
      rss + 2 * edf + (2 * edf * (edf + 1)) / (n - edf - 1)
    } else Inf,
    "bic" = rss + log(n) * edf,
    stop("unknown free-knot selection criterion: ", criterion, call. = FALSE)
  )
}

## Map log gaps to ordered interior knots. Fixing the final log gap at zero
## makes the parameterization identifiable and prevents knot crossings.
fk_theta2knots <- function(theta, boundary)
{
  if(!length(theta))
    return(numeric())

  loggaps <- c(theta, 0)
  loggaps <- loggaps - max(loggaps)
  gaps <- exp(loggaps)
  gaps <- gaps / sum(gaps)
  boundary[1L] + diff(boundary) * cumsum(gaps)[seq_along(theta)]
}

## Inverse transformation, used for supplied and warm-start knot locations.
fk_knots2theta <- function(knots, boundary)
{
  if(!length(knots))
    return(numeric())

  gaps <- diff(c(boundary[1L], knots, boundary[2L])) / diff(boundary)
  if(any(!is.finite(gaps)) || any(gaps <= 0))
    stop("interior knots must be distinct and strictly inside the data range",
      call. = FALSE)
  log(gaps[-length(gaps)]) - log(gaps[length(gaps)])
}

## Construct a centered B-spline basis. Because the rows of the uncentered
## basis sum to one, the final centered column is redundant and is omitted
## during fitting.
fk_basis <- function(x, interior, boundary, degree, center = NULL)
{
  order <- degree + 1L
  knots <- c(rep(boundary[1L], order), interior, rep(boundary[2L], order))
  finite <- is.finite(x)
  if(all(finite)) {
    X <- splines::splineDesign(knots, x, ord = order, outer.ok = FALSE)
  } else {
    if(is.null(center))
      stop("non-finite covariate values in free-knot basis construction",
        call. = FALSE)
    X <- matrix(NA_real_, length(x), length(knots) - order)
    if(any(finite))
      X[finite, ] <- splines::splineDesign(knots, x[finite],
        ord = order, outer.ok = FALSE)
  }
  if(is.null(center))
    center <- colMeans(X)
  X <- sweep(X, 2L, center, FUN = "-")
  keep <- if(ncol(X) > 1L) seq_len(ncol(X) - 1L) else integer()
  list(X = X[, keep, drop = FALSE], X.full = X, center = center,
    knots = knots, keep = keep)
}

## Weighted least-squares fit conditional on a set of interior knots.
fk_wfit <- function(x, y, w, interior, boundary, degree, final = FALSE,
  knot.edf = length(interior), criterion = "bic", K = 2)
{
  bs <- fk_basis(x, interior, boundary, degree)
  X <- bs$X
  n <- sum(w > 0)

  if(!ncol(X)) {
    coefficients <- numeric(ncol(bs$X.full))
    vcov <- matrix(0, ncol(bs$X.full), ncol(bs$X.full))
    fit <- rep(0, length(y))
    basis.edf <- 0
  } else {
    XWX <- crossprod(X * w, X)
    XWy <- crossprod(X, w * y)
    ridge <- max(1e-12, 1e-10 * mean(diag(XWX)))
    A <- XWX + diag(ridge, ncol(X))
    R <- try(chol(A), silent = TRUE)
    if(inherits(R, "try-error"))
      return(NULL)

    coefficients.reduced <- drop(backsolve(R,
      forwardsolve(t(R), XWy)))
    fit <- drop(X %*% coefficients.reduced)

    ## The inverse and conditional EDF are needed only for the final fit.
    if(final) {
      P <- chol2inv(R)
      basis.edf <- sum(diag(XWX %*% P))
      coefficients <- c(coefficients.reduced, 0)
      vcov <- matrix(0, ncol(bs$X.full), ncol(bs$X.full))
      vcov[bs$keep, bs$keep] <- P
    } else {
      basis.edf <- ncol(X)
      coefficients <- vcov <- NULL
    }
  }

  rss <- sum(w * (y - fit)^2)
  edf <- basis.edf + knot.edf
  rval <- list(rss = rss, edf = edf,
    ic = fk_ic(rss, n, edf, criterion = criterion, K = K))

  if(final) {
    rval <- c(rval, list(
      coefficients = coefficients,
      fitted.values = fit,
      basis.edf = basis.edf,
      knot.edf = knot.edf,
      lambdas = 0,
      vcov = vcov,
      df = n - edf,
      knots = bs$knots,
      interior.knots = interior,
      boundary = boundary,
      basis.center = bs$center,
      degree = degree
    ))
  }
  rval
}

## Fit a fixed number of free interior knots. Supplying 'knots' fixes their
## locations; 'start' supplies warm-start locations that remain free.
free_knots <- function(x, y, w = NULL, k = 0L, degree = 1L,
  criterion = "bic", knots = NULL, K = 2, start = NULL,
  optim.control = list(), ...)
{
  x <- as.numeric(x)
  y <- as.numeric(y)
  if(is.null(w))
    w <- rep(1, length(y))
  w <- as.numeric(w)

  if(length(x) != length(y) || length(w) != length(y))
    stop("'x', 'y', and 'w' must have equal lengths", call. = FALSE)
  if(any(!is.finite(x)) || any(!is.finite(y)) || any(!is.finite(w)) ||
      any(w < 0) || !any(w > 0))
    stop("free-knot inputs must be finite with nonnegative, nonzero weights",
      call. = FALSE)

  degree <- as.integer(degree)[1L]
  if(is.na(degree) || degree < 0L)
    stop("'degree' must be a nonnegative integer", call. = FALSE)
  criterion <- match.arg(tolower(criterion),
    c("gcv", "aic", "gaic", "aicc", "bic"))
  K <- as.numeric(K)[1L]
  if(!is.finite(K) || K < 0)
    stop("'K' must be a nonnegative finite number", call. = FALSE)

  xr <- range(x)
  if(diff(xr) <= 0)
    stop("fk() needs at least two distinct covariate values", call. = FALSE)
  boundary <- xr + c(-1, 1) * diff(xr) * 1e-07

  fixed <- !is.null(knots)
  if(fixed) {
    interior <- sort(as.numeric(knots))
    if(any(!is.finite(interior)) || anyDuplicated(interior) ||
        any(interior <= xr[1L]) || any(interior >= xr[2L]))
      stop("'knots' must be distinct, finite, and strictly inside the data range",
        call. = FALSE)
    k <- length(interior)
  } else {
    k <- as.integer(k)[1L]
    if(is.na(k) || k < 0L)
      stop("'k' must be a nonnegative integer", call. = FALSE)
    interior <- NULL
  }

  max.k <- max(0L, length(unique(x[w > 0])) - degree - 1L)
  if(k > max.k)
    stop("too many interior knots for the distinct covariate values",
      call. = FALSE)

  opt <- list(par = numeric(), value = NA_real_, counts = integer(),
    convergence = 0L, message = NULL)
  if(!fixed && k > 0L) {
    valid.start <- !is.null(start) && length(start) == k &&
      all(is.finite(start)) && all(start > xr[1L]) && all(start < xr[2L]) &&
      !anyDuplicated(start)
    if(!valid.start) {
      start <- as.numeric(quantile(x, probs = seq_len(k) / (k + 1),
        names = FALSE, type = 8))
      if(anyDuplicated(start) || any(start <= xr[1L]) || any(start >= xr[2L]))
        start <- seq(xr[1L], xr[2L],
          length.out = k + 2L)[-c(1L, k + 2L)]
    } else {
      start <- sort(start)
    }

    theta <- fk_knots2theta(start, xr)
    objective <- function(theta) {
      interior <- fk_theta2knots(theta, xr)
      fit <- fk_wfit(x, y, w, interior, boundary, degree,
        final = FALSE, knot.edf = k, criterion = criterion, K = K)
      if(is.null(fit)) Inf else fit$rss
    }
    ocontrol <- utils::modifyList(list(maxit = 100L, factr = 1e7),
      optim.control)
    opt <- optim(theta, fn = objective, method = "L-BFGS-B",
      lower = rep(-20, k), upper = rep(20, k), control = ocontrol)

    ## A B-spline objective is only piecewise smooth when a free knot passes an
    ## observed x value. Retry line-search failures with a derivative-free
    ## method while retaining L-BFGS-B as the fast path.
    if(opt$convergence != 0L) {
      retry.control <- list(
        maxit = max(200L, if(is.null(ocontrol$maxit)) 0L else ocontrol$maxit),
        reltol = 1e-08
      )
      retry <- if(k == 1L) {
        optim(opt$par, fn = objective, method = "Brent",
          lower = -20, upper = 20, control = retry.control)
      } else {
        optim(opt$par, fn = objective, method = "Nelder-Mead",
          control = retry.control)
      }
      if(retry$convergence == 0L || retry$value < opt$value)
        opt <- retry
    }
    interior <- fk_theta2knots(opt$par, xr)
  }

  knot.edf <- if(fixed) 0L else k
  rval <- fk_wfit(x, y, w, interior, boundary, degree, final = TRUE,
    knot.edf = knot.edf, criterion = criterion, K = K)
  if(is.null(rval))
    stop("free-knot weighted least-squares fit is singular", call. = FALSE)

  rval$nk <- k
  rval$criterion <- criterion
  rval$K <- K
  rval$fixed.knots <- fixed
  rval$convergence <- opt$convergence
  rval$message <- opt$message
  rval$counts <- opt$counts
  if(opt$convergence != 0L)
    warning("free-knot optimization did not converge",
      if(!is.null(opt$message)) paste0(": ", opt$message), call. = FALSE)
  rval
}

## Search for the optimum number of free interior knots.
n_free_knots <- function(..., nk = 10L, start = NULL)
{
  nk <- as.integer(nk)[1L]
  if(is.na(nk) || nk < 0L)
    stop("'nk' must be a nonnegative integer", call. = FALSE)

  best <- NULL
  search <- vector("list", nk + 1L)
  errors <- character()
  for(k in 0:nk) {
    start.k <- if(!is.null(start) && length(start) == k) start else NULL
    fit <- suppressWarnings(try(
      free_knots(..., k = k, start = start.k), silent = TRUE))
    if(inherits(fit, "try-error")) {
      errors <- c(errors, paste0("k = ", k, ": ",
        conditionMessage(attr(fit, "condition"))))
      next
    }
    if(fit$convergence != 0L) {
      errors <- c(errors, paste0("k = ", k, ": optimization did not converge"))
      next
    }

    search[[k + 1L]] <- data.frame(nk = k, ic = fit$ic,
      convergence = fit$convergence)
    if(is.null(best) || fit$ic < best$ic)
      best <- fit
  }

  if(is.null(best))
    stop("all free-knot candidate fits failed: ", paste(errors, collapse = "; "),
      call. = FALSE)
  best$search <- do.call(rbind, search)
  best$search.errors <- errors
  best
}

## Free-knots model term constructor.
fk <- function(x, k = 10L, nk = NULL, degree = 1L,
  criterion = "bic", knots = NULL, K = NULL, reselect = FALSE,
  optim.control = list(), ...)
{
  xexpr <- substitute(x)
  expr <- deparse1(xexpr, backtick = TRUE)
  term <- all.vars(xexpr)
  if(length(term) != 1L)
    stop("fk() requires an expression involving one numeric covariate",
      call. = FALSE)
  f <- as.formula(paste("~", expr), env = parent.frame())

  ## special_terms() evaluates constructors in the model-frame data mask.
  ## For transformed terms that mask contains a column named by the complete
  ## expression rather than the original variable.
  penv <- parent.frame()
  xv <- if(exists(expr, envir = penv, inherits = FALSE)) {
    get(expr, envir = penv, inherits = FALSE)
  } else x
  if(!is.numeric(xv) || is.matrix(xv))
    stop("fk() requires a numeric covariate", call. = FALSE)

  degree <- as.integer(degree)[1L]
  k <- as.integer(k)[1L]
  if(!is.null(nk))
    nk <- as.integer(nk)[1L]
  if(is.na(k) || k < 0L || (!is.null(nk) && (is.na(nk) || nk < 0L)))
    stop("'k' and 'nk' must be nonnegative integers", call. = FALSE)
  if(is.na(degree) || degree < 0L)
    stop("'degree' must be a nonnegative integer", call. = FALSE)
  criterion <- match.arg(tolower(criterion),
    c("gcv", "aic", "gaic", "aicc", "bic"))
  if(!is.null(K)) {
    K <- as.numeric(K)[1L]
    if(!is.finite(K) || K < 0)
      stop("'K' must be a nonnegative finite number", call. = FALSE)
  }
  if(!is.list(optim.control))
    stop("'optim.control' must be a list", call. = FALSE)
  optim.control <- utils::modifyList(optim.control, list(...))

  if(!is.null(knots)) {
    knots <- as.numeric(knots)
    if(!is.null(nk) && nk != length(knots))
      stop("'nk' must equal length(knots) when both are supplied",
        call. = FALSE)
    nk <- length(knots)
  }

  sx <- list(
    term = if(is.symbol(xexpr)) term else expr,
    label = paste0("fk(", expr, ")"),
    expression = expr,
    formula = f,
    x = as.numeric(xv),
    control = list(k = k, nk = nk, degree = degree,
      criterion = criterion, knots = knots, K = K,
      reselect = isTRUE(reselect), optim.control = optim.control)
  )
  class(sx) <- c("special", "fk")
  sx
}

## Free-knots fit function.
special_fit.fk <- function(x, z, w, y, eta, j, family, control,
  transfer = NULL, ...)
{
  ctr <- x$control
  K <- if(is.null(ctr$K)) {
    if(is.null(control$K)) 2 else control$K
  } else ctr$K
  criterion <- if(is.null(ctr$criterion)) {
    if(is.null(control$criterion)) "bic" else control$criterion
  } else ctr$criterion

  start <- NULL
  if(!is.null(transfer$interior.knots))
    start <- transfer$interior.knots

  if(!is.null(ctr$knots)) {
    sx <- free_knots(x$x, z, w, degree = ctr$degree,
      criterion = criterion, knots = ctr$knots, K = K,
      optim.control = ctr$optim.control)
  } else if(!is.null(ctr$nk)) {
    sx <- free_knots(x$x, z, w, k = ctr$nk, degree = ctr$degree,
      criterion = criterion, K = K, start = start,
      optim.control = ctr$optim.control)
  } else if(!isTRUE(ctr$reselect) && !is.null(transfer$nk)) {
    sx <- free_knots(x$x, z, w, k = transfer$nk, degree = ctr$degree,
      criterion = criterion, K = K, start = start,
      optim.control = ctr$optim.control)
  } else {
    sx <- n_free_knots(x$x, z, w, nk = ctr$k, degree = ctr$degree,
      criterion = criterion, K = K, start = start,
      optim.control = ctr$optim.control)
  }

  if(is.null(sx$search) && !is.null(transfer$search))
    sx$search <- transfer$search
  if(is.null(sx$search.errors) && !is.null(transfer$search.errors))
    sx$search.errors <- transfer$search.errors
  sx$shift <- 0
  sx$term <- x$term
  sx$formula <- x$formula
  sx$transfer <- list(
    nk = sx$nk,
    interior.knots = sx$interior.knots,
    search = sx$search,
    search.errors = sx$search.errors
  )
  class(sx) <- "fk.fitted"
  sx
}

## Free-knots predict function. Intervals are conditional on the selected knot
## locations; uncertainty from knot search is not included.
special_predict.fk.fitted <- function(x, data, se.fit = FALSE,
  alpha = 0.05, ...)
{
  expr <- deparse1(x$formula[[2L]], backtick = TRUE)
  xv <- if(expr %in% names(data)) {
    data[[expr]]
  } else {
    f <- x$formula
    model.frame(f, data = data, na.action = na.pass)[[1L]]
  }
  bs <- fk_basis(as.numeric(xv), x$interior.knots, x$boundary,
    x$degree, center = x$basis.center)
  X <- bs$X.full
  p <- drop(X %*% coef(x))

  if(se.fit) {
    se <- sqrt(pmax(0, rowSums((X %*% x$vcov) * X)))
    crit <- qnorm(1 - alpha / 2)
    p <- data.frame(
      fit = p,
      lower = p - crit * se,
      upper = p + crit * se
    )
  }
  p
}

## Monotonic P-spline.
ms <- function(x, mono = c("up", "down"), k = 10,
  criterion = "aicc", lambda = NULL,
  lambda.min = 1e-8, lambda.max = 1e8, lambda.tol = 1e-4,
  ...)
{
  mono <- match.arg(mono)

  xexpr <- substitute(x)
  term <- deparse1(xexpr, backtick = TRUE)

  f <- as.formula(paste("~", term), env = parent.frame())
  xv <- model.frame(f, na.action = na.pass)[[1L]]

  if(!is.numeric(xv))
    stop("ms() currently requires a numeric covariate")

  if(length(unique(xv[is.finite(xv)])) < 4L)
    stop("ms() needs at least four distinct finite covariate values")

  sc <- s(x, bs = "ps", k = k, ...)

  sm <- smoothCon(
    sc,
    data = data.frame(x = xv),
    absorb.cons = FALSE
  )[[1L]]

  sx <- list(
    term = term,
    label = paste0("ms(", term, ")"),
    formula = f,
    X = sm$X,
    S = sm$S[[1L]],
    smooth = sm,
    mono = mono,
    control = list(
      criterion = criterion,
      lambda = lambda,
      lambda.min = lambda.min,
      lambda.max = lambda.max,
      lambda.tol = lambda.tol
    )
  )

  class(sx) <- c("special", "ms")
  sx
}

special_fit.ms <- function(x, z, w, y, eta, j, family, control,
  transfer = NULL, iter = NULL, ...)
{
  n <- length(z)
  X <- x$X
  p <- ncol(X)

  if(p < 2L)
    stop("ms() needs at least two spline coefficients")

  if(length(w) != n || any(!is.finite(w)) || any(w < 0))
    stop("invalid working weights in ms()")

  if(is.null(transfer))
    transfer <- list()

  if(!is.null(x$control)) {
    control[names(x$control)] <- x$control
    if(!is.null(control$method))
      control$criterion <- tolower(control$method)
  }

  if(is.null(control$criterion))
    control$criterion <- "aicc"

  criterion <- tolower(control$criterion)

  if(criterion == "ml")
    criterion <- "aicc"

  K <- if(is.null(control$K)) 2 else control$K

  if(!is.null(x$binning)) {
    rw <- numeric(length(x$binning$nodups))
    rz <- numeric(length(x$binning$nodups))

    calc_Xe(
      x$binning$sorted.index,
      w, z, rw, rz,
      x$binning$order
    )

    XWX <- crossprod(X * rw, X)
    XWz <- drop(crossprod(X, rz))
  } else {
    XW <- X * w
    XWX <- crossprod(XW, X)
    XWz <- drop(crossprod(XW, z))
  }

  zWz <- sum(w * z^2)

  ## P-spline penalty.
  S <- if(is.list(x$S)) x$S[[1L]] else x$S
  S <- 0.5 * (S + t(S))

  ## Monotonicity matrix G:
  ##
  ##     G %*% b >= 0.
  ##
  ## For an increasing B-spline, adjacent coefficients are constrained
  ## to be non-decreasing. For decreasing, reverse the sign.
  D <- matrix(0, p - 1L, p)
  ii <- seq_len(p - 1L)

  D[cbind(ii, ii)] <- -1
  D[cbind(ii, ii + 1L)] <- 1

  mono <- if(is.null(x$mono)) "up" else tolower(x$mono[1L])

  if(mono %in% c("up", "increasing", "increase", "+", "1")) {
    G <- D
  } else if(mono %in% c("down", "decreasing", "decrease", "-", "-1")) {
    G <- -D
  } else {
    stop("unknown 'mono' specification in ms(): ", mono)
  }

  warm.active <- transfer$active
  if(is.null(warm.active))
    warm.active <- integer(0L)

  warm.active <- intersect(
    as.integer(warm.active),
    seq_len(nrow(G))
  )

  solve_lambda <- function(lambda, active0 = integer(0L))
  {
    A <- XWX + lambda * S

    ridge <- 0
    R <- try(chol(A), silent = TRUE)

    if(inherits(R, "try-error")) {
      ridge <- max(
        1e-10,
        max(abs(diag(A)), na.rm = TRUE) * 1e-10
      )
      R <- chol(A + diag(ridge, p))
    }

    H <- chol2inv(R)
    b0 <- drop(H %*% XWz)

    active <- active0

    tol <- sqrt(.Machine$double.eps) *
      (1 + max(abs(b0)))

    eqsolve <- function(active)
    {
      if(!length(active)) {
        return(list(
          b = b0,
          mu = numeric(0L),
          P = H
        ))
      }

      C <- G[active, , drop = FALSE]
      HC <- H %*% t(C)
      M <- C %*% HC

      RM <- chol(M)

      mu <- -drop(
        backsolve(
          RM,
          forwardsolve(
            t(RM),
            drop(C %*% b0)
          )
        )
      )

      b <- drop(b0 + HC %*% mu)

      Q <- backsolve(
        RM,
        forwardsolve(
          t(RM),
          t(HC)
        )
      )

      P <- H - HC %*% Q
      P <- 0.5 * (P + t(P))

      list(
        b = b,
        mu = mu,
        P = P
      )
    }


    ans <- eqsolve(active)

    maxit <- max(20L, 4L * p)

    for(it in seq_len(maxit)) {
      gb <- drop(G %*% ans$b)

      bad <- which(gb < -tol)

      if(length(bad)) {
        add <- bad[which.min(gb[bad])]

        if(!(add %in% active))
          active <- c(active, add)

        ## Restore dual feasibility after adding a constraint.
        repeat {
          ans <- eqsolve(active)

          neg <- which(ans$mu < -tol)
          if(!length(neg))
            break

          rem <- neg[which.min(ans$mu[neg])]
          active <- active[-rem]
        }

        next
      }

      ## Primal feasible; verify dual feasibility.
      if(length(active)) {
        ans <- eqsolve(active)

        neg <- which(ans$mu < -tol)

        if(length(neg)) {
          rem <- neg[which.min(ans$mu[neg])]
          active <- active[-rem]
          ans <- eqsolve(active)
          next
        }
      }

      ## tr(X'WX P), using sum(A * t(B)) with symmetric matrices.
      edf <- sum(XWX * ans$P)

      return(list(
        coefficients = ans$b,
        edf = edf,
        vcov = ans$P,
        active = sort(active),
        ridge = ridge
      ))
    }

    stop("active-set algorithm did not converge in special_fit.ms()")
  }

  ## Fast smoothing-parameter criterion.
  ## RSS = z'Wz - 2 b'X'Wz + b'X'WX b.
  objective <- function(rho)
  {
    l <- exp(rho)

    qf <- solve_lambda(
      l,
      active0 = warm.active
    )

    b <- qf$coefficients
    edf <- qf$edf

    rss <- zWz -
      2 * sum(b * XWz) +
      sum(b * (XWX %*% b))

    rss <- max(rss, 0)

    switch(
      criterion,

      "gcv" =
        rss * n / (n - edf)^2,

      "aic" =
        rss + 2 * edf,

      "gaic" =
        rss + K * edf,

      "aicc" = {
        den <- n - edf - 1
        if(den <= 0)
          Inf
        else
          rss + 2 * edf +
            (2 * edf * (edf + 1)) / den
      },

      "bic" =
        rss + log(n) * edf,

      stop(
        "unknown smoothing criterion for ms(): ",
        criterion
      )
    )
  }

  ## Select lambda.
  fixed.lambda <- control$lambda

  if(!is.null(fixed.lambda)) {
    l <- as.numeric(fixed.lambda[1L])

    if(!is.finite(l) || l <= 0)
      stop("'lambda' in ms() must be a positive finite number")
  } else {
    lambda.min <- if(is.null(control$lambda.min))
      1e-8 else as.numeric(control$lambda.min[1L])

    lambda.max <- if(is.null(control$lambda.max))
      1e8 else as.numeric(control$lambda.max[1L])

    lambda.tol <- if(is.null(control$lambda.tol))
      1e-4 else as.numeric(control$lambda.tol[1L])

    if(!is.finite(lambda.min) || !is.finite(lambda.max) ||
       lambda.min <= 0 || lambda.max <= lambda.min)
      stop("invalid lambda search interval in ms()")

    lower <- log(lambda.min)
    upper <- log(lambda.max)

    ## Warm-start the lambda search from the previous backfitting fit.
    lold <- transfer$lambdas

    if(length(lold) && is.finite(lold[1L]) && lold[1L] > 0) {
      r0 <- log(lold[1L])

      lower <- max(lower, r0 - log(10))
      upper <- min(upper, r0 + log(10))

      ## Defensive guard for a degenerate clipped interval.
      if(lower >= upper) {
        lower <- log(lambda.min)
        upper <- log(lambda.max)
      }
    }

    opt <- optimize(
      objective,
      interval = c(lower, upper),
      tol = lambda.tol
    )

    l <- exp(opt$minimum)
  }

  ## Final fit for selected lambda.
  qf <- solve_lambda(
    l,
    active0 = warm.active
  )

  b <- qf$coefficients
  P <- qf$vcov
  edf <- qf$edf

  fit <- drop(X %*% b)

  if(!is.null(x$binning))
    fit <- fit[x$binning$match.index]


  ## Center term for identifiability in additive backfitting.
  shift <- mean(fit)
  fit <- fit - shift

  ## Return the same essential contract as smooth.construct_wfit().
  rval <- list(
    "coefficients" = b,
    "fitted.values" = fit,
    "edf" = edf,
    "lambdas" = l,
    "vcov" = P,
    "df" = n - edf,

    ## ms-specific bookkeeping.
    "shift" = shift,
    "ridge" = qf$ridge,
    "term" = x$term,
    "formula" = x$formula,
    "smooth" = x$smooth,
    "mono" = x$mono,
    "active" = qf$active,

    ## Warm starts for the next gamlss2 backfitting iteration.
    "transfer" = list(
      "lambdas" = l,
      "coefficients" = b,
      "active" = qf$active
    )
  )

  class(rval) <- "ms.fitted"
  rval
}

## Prediction method.
special_predict.ms.fitted <- function(x, data, se.fit = FALSE,
  alpha = 0.05, ...)
{
  if(nrow(data) == 0L) {
    if(!se.fit)
      return(numeric(0L))

    return(data.frame(
      fit = numeric(0L),
      lower = numeric(0L),
      upper = numeric(0L)
    ))
  }

  mf <- model.frame(
    x$formula,
    data = data,
    na.action = na.pass
  )

  xv <- mf[[1L]]

  Xp <- PredictMat(
    x$smooth,
    data.frame(x = xv)
  )

  fit <- drop(Xp %*% x$coefficients) - x$shift

  if(!se.fit)
    return(fit)

  XP <- Xp %*% x$vcov
  se <- sqrt(pmax(0, rowSums(XP * Xp)))

  za <- qnorm(1 - alpha / 2)

  data.frame(
    fit = fit,
    lower = fit - za * se,
    upper = fit + za * se
  )
}
