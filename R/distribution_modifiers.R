## Utilities for composing gamlss2 families without changing the base family.

.modifier_complete_family <- function(family)
{
  if(is.character(family)) {
    name <- family
    family <- get0(name, mode = "function", inherits = TRUE)
    if(is.null(family)) {
      for(package in c("distributions3", "gamlss.dist", "bamlss")) {
        if(requireNamespace(package, quietly = TRUE))
          family <- get0(name, envir = asNamespace(package),
            mode = "function", inherits = FALSE)
        if(!is.null(family)) break
      }
    }
    if(is.null(family))
      stop("unknown family '", name, "'", call. = FALSE)
  }
  if(is.function(family)) family <- family()
  if(inherits(family, "multivariate"))
    stop("modifiers require a univariate response distribution", call. = FALSE)
  if(inherits(family, "distribution") &&
      !inherits(family, c("GAMLSS", "GAMLSS2"))) {
    classes <- setdiff(class(family), "distribution")
    methods <- vapply(classes, function(name)
      is.function(getS3method("family", name, optional = TRUE)), logical(1L))
    if(!any(methods)) {
      names <- names(unclass(family))
      links <- setNames(rep("log", length(names)), names)
      links[names %in% c("mu", "location", "meanlog", "a", "b", "xi",
        "min", "max", "g", "h")] <- "identity"
      links[names %in% c("p", "prob")] <- "logit"
      type <- if(isTRUE(distributions3::is_discrete(family)))
        "discrete" else "continuous"
      constructor <- getExportedValue("distributions3", classes[1L])
      parameters <- unclass(family)
      fixed <- list()
      if(length(family) && anyNA(parameters) &&
          any(!vapply(parameters, anyNA, logical(1L)))) {
        fixed <- parameters[!vapply(parameters, anyNA, logical(1L))]
        links <- links[setdiff(names, names(fixed))]
      }
      create <- function(par) do.call(constructor, c(par, fixed))
      family <- distributions3_family(classes[1L], links = links,
        type = type, create_distribution = create)
    }
  }
  if(inherits(family, "gamlss.family")) {
    name <- family$family[1L]
    namespace <- asNamespace("gamlss.dist")
    bindings <- lapply(paste0(c("d", "p", "q", "r"), name), function(n)
      get0(n, envir = namespace, inherits = FALSE))
    names(bindings) <- paste0(c("d", "p", "q", "r"), name)
    bindings <- bindings[!vapply(bindings, is.null, logical(1L))]
    for(n in names(bindings)[startsWith(names(bindings), "d") |
        startsWith(names(bindings), "p")]) {
      if("bd" %in% names(formals(bindings[[n]]))) {
        bindings[[n]] <- local({
          fun <- bindings[[n]]
          body(fun) <- substitute({
            if(is.null(bd)) bd <- 1
            original
          }, list(original = body(fun)))
          fun
        })
      }
    }
    convert <- tF
    environment(convert) <- list2env(bindings, parent = environment(tF))
    family <- convert(family)
    if(tolower(family$type[1L]) == "mixed") {
      endpoints <- if(startsWith(name, "BE")) c(0, 1) else c(0, Inf)
      family$support <- endpoints
    }
  }
  if(inherits(family, "family.bamlss")) {
    name <- tolower(family$family[1L])
    if(name %in% c("mvnorm", "mvnchol", "dirichlet", "multinomial",
        "mvt", "bivlogit", "bivprobit", "ar1", "jm", "cox", "coxph",
        "quant", "quant2"))
      stop("modifiers require a univariate response distribution",
        call. = FALSE)
    if(is.null(family$type))
      family$type <- if(name %in% c("poisson", "binomial", "cloglog",
        "nbinom", "negbin", "dw", "dpareto", "hurdle", "hurdlenb",
        "zinb", "zip", "ztnbinom", "zanbi"))
        "discrete" else "continuous"
    if(name == "zanbi") {
      family$q <- function(p, par, ...)
        gamlss.dist::qZANBI(p, mu = par$mu, sigma = par$sigma,
          nu = par$nu, ...)
    }
  }
  family <- complete_family(family)
  family$type <- tolower(family$type[1L])
  family <- complete_family_cdf(family)
  family <- complete_family_quantile(family)
  family <- complete_family_moments(family)
  family <- complete_family_random(family)
  name <- if(is.null(family$gamlss.dist)) family$family[1L] else
    family$gamlss.dist[1L]
  if(name %in% c("NBI", "NBII")) {
    family$cdf <- function(par, y, lower.tail = TRUE, log.p = FALSE, ...) {
      size <- if(name == "NBI") 1 / par$sigma else par$mu / par$sigma
      value <- stats::pnbinom(y, size = size, mu = par$mu,
        lower.tail = lower.tail, log.p = log.p)
      poisson <- which(par$sigma <= 1e-4)
      if(length(poisson))
        value[poisson] <- stats::ppois(y[poisson], par$mu[poisson],
          lower.tail = lower.tail, log.p = log.p)
      value
    }
  }
  density <- family$pdf
  family$pdf <- function(par, y, log = FALSE, ...) {
    n <- max(length(y), .modifier_rows(par))
    yy <- .modifier_recycle(y, n)
    value <- rep.int(if(log) -Inf else 0, n)
    keep <- !is.na(yy)
    if(is.function(family$support) &&
        !identical(attr(family$support, "inferred"), "density")) {
      bounds <- family$support(.modifier_subset(par, seq_len(n), n))
      keep <- keep & yy >= bounds[, 1L] & yy <= bounds[, 2L]
    }
    keep <- which(keep)
    if(length(keep))
      value[keep] <- density(par = .modifier_subset(par, keep, n),
        y = yy[keep], log = log, ...)
    value[is.na(yy)] <- NA_real_
    value
  }
  family
}

.modifier_logadd <- function(x, y)
{
  n <- max(length(x), length(y))
  x <- .modifier_recycle(x, n)
  y <- .modifier_recycle(y, n)
  value <- pmax(x, y)
  finite <- is.finite(value)
  value[finite] <- value[finite] + log1p(exp(-abs(x[finite] - y[finite])))
  value
}

.modifier_probability <- function(p, lower.tail = TRUE, log.p = FALSE)
{
  if(!is.logical(lower.tail) || length(lower.tail) != 1L || is.na(lower.tail) ||
      !is.logical(log.p) || length(log.p) != 1L || is.na(log.p))
    stop("'lower.tail' and 'log.p' must be TRUE or FALSE", call. = FALSE)
  if(!is.numeric(p) || any(if(log.p) p > 0 else p < 0 | p > 1,
      na.rm = TRUE))
    stop("'p' must contain probabilities in [0, 1]", call. = FALSE)
  if(log.p) {
    if(lower.tail) exp(p) else -expm1(p)
  } else if(lower.tail) p else 1 - p
}

.modifier_log_probability <- function(p, lower.tail = TRUE, log.p = FALSE)
{
  .modifier_probability(p, lower.tail, log.p)
  a <- if(log.p) p else log(p)
  b <- if(log.p) log(-expm1(p)) else log1p(-p)
  if(lower.tail) list(lower = a, upper = b) else list(lower = b, upper = a)
}

.modifier_rows <- function(par, n = NULL)
{
  if(is.matrix(par)) par <- as.data.frame(par)
  par <- as.list(par)
  sizes <- lengths(par)
  lengths <- sizes[sizes > 1L]
  nr <- if(length(lengths)) max(lengths) else
    if(length(par) && all(sizes == 0L)) 0L else 1L
  if(!is.null(n)) nr <- max(nr, n)
  nr
}

.modifier_recycle <- function(x, n)
{
  if(length(x) == n) x else rep(x, length.out = n)
}

.modifier_subset <- function(par, i, n)
{
  rows <- attr(par, ".modifier.rows", exact = TRUE)
  if(is.null(rows)) rows <- seq_len(n)
  rows <- .modifier_recycle(rows, n)
  if(is.matrix(par)) par <- as.data.frame(par)
  par <- as.list(par)
  value <- lapply(par, function(x) {
    x <- .modifier_recycle(x, n)
    x[i]
  })
  attr(value, ".modifier.rows") <- rows[i]
  value
}

.modifier_call_cdf <- function(family, par, y, lower.tail = TRUE,
  log.p = FALSE, ...)
{
  if(!length(y)) return(numeric())
  cdf <- family$cdf
  if(!is.function(cdf))
    stop("the base family needs a $cdf() function", call. = FALSE)

  ## A CDF has exact values at infinite boundaries.  Avoid delegating those
  ## values to legacy wrappers, some of which return a rounded probability
  ## outside [0, 1] and hence NaN for its logarithm.
  n <- max(length(y), .modifier_rows(par))
  y <- .modifier_recycle(y, n)
  par <- .modifier_subset(par, seq_len(n), n)
  if(anyNA(y)) {
    value <- rep.int(NA_real_, n)
    keep <- which(!is.na(y))
    if(length(keep))
      value[keep] <- .modifier_call_cdf(family,
        .modifier_subset(par, keep, n), y[keep],
        lower.tail = lower.tail, log.p = log.p, ...)
    return(value)
  }
  infinite <- is.infinite(y)
  if(any(infinite)) {
    value <- rep.int(NA_real_, n)
    probability <- if(lower.tail) y[infinite] > 0 else y[infinite] < 0
    value[infinite] <- if(log.p) log(as.numeric(probability)) else
      as.numeric(probability)
    finite <- !infinite
    if(any(finite)) {
      value[finite] <- .modifier_call_cdf(
        family, .modifier_subset(par, finite, n), y[finite],
        lower.tail = lower.tail, log.p = log.p, ...
      )
    }
    return(value)
  }
  if(is.function(family$support) && !isTRUE(attr(cdf, "pnum"))) {
    bounds <- family$support(par)
    below <- if(identical(family$type, "continuous")) y <= bounds[, 1L] else
      y < bounds[, 1L]
    above <- y >= bounds[, 2L]
    if(any(below | above, na.rm = TRUE)) {
      limits <- if(lower.tail) c(0, 1) else c(1, 0)
      if(log.p) limits <- log(limits)
      value <- rep.int(NA_real_, n)
      value[which(below)] <- limits[1L]
      value[which(above)] <- limits[2L]
      inside <- which(!below & !above)
      if(length(inside))
        value[inside] <- .modifier_call_cdf(family,
          .modifier_subset(par, inside, n), y[inside],
          lower.tail = lower.tail, log.p = log.p, ...)
      return(value)
    }
  }
  fml <- names(formals(cdf))
  used <- all.names(body(cdf))
  args <- list(par = par, y = y)
  dots.used <- "..." %in% fml && "..." %in% used
  direct.tail <- ("lower.tail" %in% fml && "lower.tail" %in% used) || dots.used
  ## Prefer explicit log arguments: legacy wrappers translate log to log.p
  ## themselves. Other wrappers can forward log.p through their dots.
  log.arg <- if("log.p" %in% fml && "log.p" %in% used) "log.p" else
    if("log" %in% fml && "log" %in% used) "log" else
      if(dots.used) "log.p" else NULL
  direct.log <- !is.null(log.arg)

  if(direct.tail)
    args$lower.tail <- lower.tail
  if(direct.log)
    args[[log.arg]] <- log.p && (lower.tail || direct.tail)

  dots <- list(...)
  dots[c("par", "y", "lower.tail", "log.p", "log")] <- NULL
  value <- as.numeric(do.call(cdf, c(args, dots)))

  if(!direct.tail && !lower.tail) {
    if(direct.log && log.p) {
      args[[log.arg]] <- FALSE
      value <- as.numeric(do.call(cdf, c(args, dots)))
    }
    value <- pmin(pmax(value, 0), 1)
    value <- if(log.p) log1p(-value) else 1 - value
  } else if(log.p && !direct.log) {
    value <- log(value)
  }

  if(log.p) pmin(value, 0) else pmin(pmax(value, 0), 1)
}

.modifier_call_quantile <- function(family, par, p, lower.tail = TRUE,
  log.p = FALSE, ...)
{
  if(!length(p)) return(numeric())
  if(!is.function(family$support)) family <- complete_family_support(family)
  quantile <- family$quantile
  if(!is.function(quantile))
    stop("the base family needs a $quantile() function", call. = FALSE)

  fml <- names(formals(quantile))
  dots.used <- "..." %in% fml && "..." %in% all.names(body(quantile))
  direct.tail <- "lower.tail" %in% fml || dots.used
  n <- max(length(p), .modifier_rows(par))
  args <- list(par = .modifier_subset(par, seq_len(n), n),
    p = .modifier_recycle(p, n))
  if(anyNA(args$p)) {
    value <- rep.int(NA_real_, n)
    keep <- which(!is.na(args$p))
    if(length(keep))
      value[keep] <- .modifier_call_quantile(family,
        .modifier_subset(args$par, keep, n), args$p[keep],
        lower.tail = lower.tail, log.p = log.p, ...)
    return(value)
  }
  if(direct.tail)
    args$lower.tail <- lower.tail
  if("log.p" %in% fml)
    args$log.p <- log.p
  else if("log" %in% fml)
    args$log <- log.p

  direct.log <- "log.p" %in% fml || "log" %in% fml
  if(log.p && !direct.log) args$p <- exp(p)
  if(!lower.tail && !direct.tail) {
    args$p <- .modifier_probability(p, lower.tail = FALSE, log.p = log.p)
    args$log.p <- args$log <- NULL
  }
  dots <- list(...)
  dots[c("par", "p", "lower.tail", "log.p", "log")] <- NULL
  probability <- .modifier_probability(p, lower.tail, log.p)
  probability <- .modifier_recycle(probability, n)
  exact <- .modifier_recycle(if(log.p) p == -Inf | p == 0 else
    p == 0 | p == 1, n)
  boundary <- which(exact)
  keep <- which(!exact)
  value <- rep.int(NA_real_, n)
  if(length(keep)) {
    native <- args
    native$par <- .modifier_subset(args$par, keep, n)
    native$p <- .modifier_recycle(args$p, n)[keep]
    value[keep] <- tryCatch(as.numeric(do.call(quantile, c(native, dots))),
      error = function(e) {
        if(!is.function(family$support)) stop(e)
        rep.int(NA_real_, length(keep))
      })
  }
  if(length(boundary) && is.function(family$support)) {
    bounds <- family$support(.modifier_subset(args$par, boundary, n))
    value[boundary] <- bounds[cbind(seq_along(boundary),
      ifelse(probability[boundary] == 0, 1L, 2L))]
  }
  log.lower <- if(log.p) {
    if(lower.tail) p else log(-expm1(p))
  } else if(lower.tail) log(p) else log1p(-p)
  log.upper <- if(log.p) {
    if(lower.tail) log(-expm1(p)) else p
  } else if(lower.tail) log1p(-p) else log(p)
  log.lower <- .modifier_recycle(log.lower, n)
  log.upper <- .modifier_recycle(log.upper, n)
  lower <- log.lower <= log.upper
  target <- ifelse(lower, log.lower, log.upper)
  interior <- which(is.finite(log.lower) & is.finite(log.upper))
  bad <- rep.int(FALSE, n)
  for(tail in c(TRUE, FALSE)) {
    i <- interior[lower[interior] == tail]
    if(!length(i)) next
    pp <- .modifier_subset(args$par, i, n)
    actual <- .modifier_call_cdf(family, pp, value[i],
      lower.tail = tail, log.p = TRUE, ...)
    tolerance <- 1e-7 * pmax(1, abs(target[i]))
    if(identical(family$type, "continuous")) {
      bad[i] <- is.na(actual) | abs(actual - target[i]) > tolerance
    } else {
      left <- .modifier_cdf_left(family, pp, value[i],
        lower.tail = tail, log.p = TRUE, ...)
      bad[i] <- is.na(actual) | is.na(left) | if(tail)
        actual < target[i] - tolerance | left > target[i] + tolerance else
        actual > target[i] + tolerance | left < target[i] - tolerance
    }
    bad[i] <- bad[i] | !is.finite(value[i])
  }
  if(any(bad))
    value[bad] <- .modifier_numeric_quantile(family,
      .modifier_subset(args$par, bad, n), target[bad], lower[bad], ...)
  value
}

.modifier_numeric_quantile <- function(family, par, target, lower, ...)
{
  par[[".modifier.target"]] <- target
  par[[".modifier.lower"]] <- lower
  parameters <- function(par) {
    value <- par[setdiff(names(par), c(".modifier.target", ".modifier.lower"))]
    attr(value, ".modifier.rows") <- attr(par, ".modifier.rows", exact = TRUE)
    value
  }
  cdf <- function(par, y, ...) {
    n <- max(length(y), .modifier_rows(par))
    yy <- .modifier_recycle(y, n)
    value <- rep.int(NA_real_, n)
    for(tail in c(TRUE, FALSE)) {
      i <- which(par[[".modifier.lower"]] == tail)
      if(!length(i)) next
      pp <- .modifier_subset(parameters(par), i, n)
      actual <- .modifier_call_cdf(family, pp, yy[i],
        lower.tail = tail, log.p = TRUE, ...)
      difference <- actual - par[[".modifier.target"]][i]
      value[i] <- stats::plogis(if(tail) difference else -difference)
    }
    value
  }
  support <- function(par, ...) family$support(parameters(par), ...)
  type <- if(identical(family$type, "discrete")) "discrete" else "continuous"
  quantile <- make_numeric_quantile(cdf, support, type = type)
  dots <- list(...)
  if(is.null(dots$tol)) dots$tol <- 1e-12
  do.call(quantile, c(list(par = par, p = rep.int(0.5, length(target))), dots))
}

.modifier_call_random <- function(family, par, n, ...)
{
  if(!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 0 ||
      n != floor(n) || n > .Machine$integer.max)
    stop("'n' must be a nonnegative integer", call. = FALSE)
  n <- as.integer(n)
  if(!n) return(numeric())

  ## Family RNGs can return n draws per parameter row. Match parameters to
  ## probabilities instead, so modifiers return n elementwise draws.
  par <- .modifier_subset(par, seq_len(n), n)
  value <- if(is.function(family$quantile)) {
    .modifier_call_quantile(family, par, stats::runif(n), ...)
  } else {
    as.numeric(family$random(par = par, n = n, ...))
  }
  if(length(value) != n)
    stop("the base family must return one value per observation", call. = FALSE)
  value
}

.modifier_mass <- function(family, par, y, log = FALSE, ...)
{
  if(is.function(family$mass))
    return(family$mass(par = par, y = y, log = log, ...))

  if(identical(tolower(family$type[1L]), "mixed")) {
    n <- max(length(y), .modifier_rows(par))
    yy <- .modifier_recycle(y, n)
    lower <- .modifier_call_quantile(family, par, 0)
    upper <- .modifier_call_quantile(family, par, 1)
    atoms <- which(is.finite(yy) & (yy == lower | yy == upper))
    value <- rep.int(if(log) -Inf else 0, n)
    if(length(atoms))
      value[atoms] <- family$pdf(par = .modifier_subset(par, atoms, n),
        y = yy[atoms], log = log, ...)
    value[is.na(yy)] <- NA_real_
    return(value)
  }
  if(!identical(tolower(family$type[1L]), "discrete")) {
    n <- max(length(y), .modifier_rows(par))
    value <- rep.int(if(log) -Inf else 0, n)
    value[is.na(.modifier_recycle(y, n))] <- NA_real_
    return(value)
  }

  n <- max(length(y), .modifier_rows(par))
  yy <- .modifier_recycle(y, n)
  unit <- if(is.null(family$.modifier_unit)) 1 else family$.modifier_unit
  keep <- which(is.finite(yy) & abs(yy - round(yy / unit) * unit) <=
    8 * .Machine$double.eps * pmax(unit, abs(yy)))
  value <- rep.int(if(log) -Inf else 0, n)
  if(length(keep))
    value[keep] <- family$pdf(par = .modifier_subset(par, keep, n),
      y = yy[keep], log = log, ...)
  value[is.na(yy)] <- NA_real_
  value
}

.modifier_cdf_left <- function(family, par, y, log.p = FALSE,
  lower.tail = TRUE, ...)
{
  if(lower.tail && is.function(family$cdf_left))
    return(family$cdf_left(par = par, y = y, log.p = log.p, ...))

  if(identical(tolower(family$type[1L]), "continuous"))
    return(.modifier_call_cdf(family, par, y,
      lower.tail = lower.tail, log.p = log.p, ...))

  distribution <- .modifier_call_cdf(family, par, y,
    lower.tail = lower.tail, log.p = TRUE, ...)
  mass <- .modifier_mass(family, par, y, log = TRUE, ...)
  value <- if(lower.tail) .modifier_logdiff(distribution, mass) else
    .modifier_logadd(distribution, mass)
  value <- pmin(value, 0)
  if(log.p) value else exp(value)
}

.modifier_logdiff <- function(a, b)
{
  value <- rep.int(-Inf, max(length(a), length(b)))
  a <- .modifier_recycle(a, length(value))
  b <- .modifier_recycle(b, length(value))
  ## Some legacy CDFs return NaN for a logged zero tail probability (for
  ## example pBCT(Inf, lower.tail = FALSE, log.p = TRUE)).  Keep that
  ## representation unavailable so that callers can use the opposite tail,
  ## rather than allowing NA logical indices to fail the assignment below.
  ok <- is.finite(a) & !is.na(b) & (b == -Inf | b <= a)
  value[ok] <- a[ok] + log(-expm1(b[ok] - a[ok]))
  equal <- !is.na(a) & !is.na(b) & a == b
  whole <- !is.na(a) & !is.na(b) & a == 0 & b == -Inf
  value[equal] <- -Inf
  value[whole] <- 0
  value[is.na(a) | is.na(b)] <- NA_real_
  value
}

.modifier_log_interval <- function(family, par, lower, upper,
  lower.left = FALSE, upper.left = FALSE, ...)
{
  lower.log <- if(lower.left) {
    .modifier_cdf_left(family, par, lower, log.p = TRUE, ...)
  } else {
    .modifier_call_cdf(family, par, lower, log.p = TRUE, ...)
  }
  upper.log <- if(upper.left) {
    .modifier_cdf_left(family, par, upper, log.p = TRUE, ...)
  } else {
    .modifier_call_cdf(family, par, upper, log.p = TRUE, ...)
  }

  lower.log <- pmin(lower.log, 0)
  upper.log <- pmin(upper.log, 0)
  from.cdf <- .modifier_logdiff(upper.log, lower.log)
  lower.survival <- if(!lower.left) {
    .modifier_call_cdf(
      family, par, lower, lower.tail = FALSE, log.p = TRUE, ...
    )
  } else {
    .modifier_cdf_left(family, par, lower, lower.tail = FALSE,
      log.p = TRUE, ...)
  }
  upper.survival <- if(!upper.left) {
    .modifier_call_cdf(
      family, par, upper, lower.tail = FALSE, log.p = TRUE, ...
    )
  } else {
    .modifier_cdf_left(family, par, upper, lower.tail = FALSE,
      log.p = TRUE, ...)
  }
  from.survival <- .modifier_logdiff(lower.survival, upper.survival)

  use.survival <- which(is.finite(from.survival) &
    (is.na(from.cdf) | from.cdf == -Inf | upper.log > log(0.5)))
  from.cdf[use.survival] <- from.survival[use.survival]
  if(identical(family$type, "continuous")) {
    n <- length(from.cdf)
    lo <- .modifier_recycle(lower, n)
    hi <- .modifier_recycle(upper, n)
    width <- hi - lo
    narrow <- which(is.finite(width) & width > 0 &
      (is.na(from.cdf) | from.cdf == -Inf |
        from.cdf < pmin(upper.log, lower.survival) + log(sqrt(.Machine$double.eps))))
    for(i in narrow) {
      pp <- .modifier_subset(par, i, n)
      scale <- family$pdf(pp, lo[i] / 2 + hi[i] / 2, log = TRUE, ...)
      if(length(scale) != 1L || !is.finite(scale)) next
      value <- stats::integrate(function(p)
        exp(family$pdf(pp, lo[i] + width[i] * p, log = TRUE, ...) - scale),
        0, 1, rel.tol = 1e-10)$value
      from.cdf[i] <- pmin(scale + log(width[i]) + log(value), 0)
    }
  }
  from.cdf
}

.modifier_links <- function(family)
{
  links <- lapply(family$links, make.link2)
  names(links) <- family$names
  links
}

.modifier_fd_score <- function(fun, par, parameter, link,
  step = .Machine$double.eps^(1 / 3))
{
  eta <- link$linkfun(par[[parameter]])
  plus <- minus <- par
  plus[[parameter]] <- link$linkinv(eta + step)
  minus[[parameter]] <- link$linkinv(eta - step)
  (fun(plus) - fun(minus)) / (2 * step)
}

.modifier_initialize <- function(family, response)
{
  if(is.null(family$initialize))
    return(NULL)
  initialize <- lapply(family$initialize, function(fun) {
    if(!is.function(fun)) return(fun)
    local({
      initialize <- fun
      function(y, ...) initialize(response(y), ...)
    })
  })
  names(initialize) <- names(family$initialize)
  initialize
}

.modifier_family <- function(base, name, type = base$type)
{
  list(
    family = name,
    names = base$names,
    links = base$links,
    type = type,
    map2par = base$map2par,
    base_family = base
  )
}

.modifier_no_moment <- function(label)
{
  force(label)
  function(...)
    stop(label, " is not available for this modified family", call. = FALSE)
}

.modifier_finish <- function(family)
{
  numerical <- is.null(family$hessian)
  family <- complete_family(family)
  if(numerical) {
    hessian <- family$hessian
    family$hessian <- function(par, y, which, ...)
      -hessian(par = par, y = y, which = which, ...)
  }
  family
}

.modifier_rqres <- function(lower, upper)
{
  n <- max(length(lower), length(upper))
  lower <- .modifier_recycle(lower, n)
  upper <- .modifier_recycle(upper, n)
  value <- rep.int(NA_real_, n)
  keep <- which(!is.na(lower) & !is.na(upper))
  if(length(keep))
    value[keep] <- stats::qnorm(stats::runif(length(keep), lower[keep], upper[keep]))
  value
}

## Construct the push-forward by a fixed monotone transformation.
transform_family <- function(family = Normal, transform, inverse,
  log_jacobian, increasing = TRUE, support = c(-Inf, Inf),
  valid_response = NULL, name = NULL)
{
  family <- .modifier_complete_family(family)
  if(!identical(tolower(family$type[1L]), "continuous"))
    stop("transform_family() currently requires a continuous base family",
      call. = FALSE)
  if(!is.function(transform) || !is.function(inverse) ||
      !is.function(log_jacobian)) {
    stop("'transform', 'inverse', and 'log_jacobian' must be functions",
      call. = FALSE)
  }
  if(!is.logical(increasing) || length(increasing) != 1L ||
      is.na(increasing))
    stop("'increasing' must be TRUE or FALSE", call. = FALSE)
  if(!is.numeric(support) || length(support) != 2L || anyNA(support) ||
      support[1L] >= support[2L])
    stop("'support' must contain increasing response bounds",
      call. = FALSE)
  if(is.null(valid_response))
    valid_response <- function(y) is.na(y) | (y >= support[1L] &
      y <= support[2L] & is.finite(suppressWarnings(inverse(y))))
  if(!is.function(valid_response))
    stop("'valid_response' must be a function", call. = FALSE)

  label <- if(is.null(name)) paste0("Transform(",
    if (is.null(family$gamlss.dist)) family$family[1L] else family$gamlss.dist[1L], ")")
    else as.character(name)[1L]
  fam <- .modifier_family(family, label, "continuous")

  fam$pdf <- function(par, y, log = FALSE, ...) {
    if(!length(y)) return(numeric())
    n <- max(length(y), .modifier_rows(par))
    yy0 <- .modifier_recycle(y, n)
    x <- suppressWarnings(inverse(yy0))
    valid <- valid_response(yy0)
    value <- rep.int(-Inf, n)
    value[is.na(yy0)] <- NA_real_
    if(any(valid & !is.na(valid))) {
      i <- which(valid & !is.na(valid))
      pp <- .modifier_subset(par, i, n)
      yy <- x[i]
      jacobian <- .modifier_recycle(log_jacobian(
        yy0[i]
      ), length(i))
      value[i] <- family$pdf(par = pp, y = yy, log = TRUE, ...) + jacobian
    }
    if(log) value else exp(value)
  }

  fam$cdf <- function(par, y, lower.tail = TRUE, log.p = FALSE, ...) {
    if(!length(y)) return(numeric())
    n <- max(length(y), .modifier_rows(par))
    yy <- .modifier_recycle(y, n)
    limits <- if(lower.tail) c(0, 1) else c(1, 0)
    if(log.p) limits <- log(limits)
    value <- rep.int(limits[1L], n)
    inside <- which(!is.na(yy) & yy > support[1L] & yy < support[2L])
    if(length(inside)) {
      pp <- .modifier_subset(par, inside, n)
      x <- suppressWarnings(inverse(yy[inside]))
      value[inside] <- .modifier_call_cdf(
        family, pp, x, lower.tail = if(increasing) lower.tail else !lower.tail,
        log.p = log.p, ...
      )
    }
    value[which(yy >= support[2L])] <- limits[2L]
    value[is.na(yy)] <- NA_real_
    value
  }

  fam$quantile <- function(par, p, lower.tail = TRUE, log.p = FALSE, ...) {
    if(!length(p)) return(numeric())
    .modifier_probability(p, lower.tail, log.p)
    transform(.modifier_call_quantile(family, par, p,
      lower.tail = if(increasing) lower.tail else !lower.tail,
      log.p = log.p, ...))
  }

  fam$random <- function(par, n, ...)
    transform(.modifier_call_random(family, par, n, ...))
  fam$valid_response <- function(y) {
    if(!all(is.na(y) | valid_response(y))) return(FALSE)
    x <- suppressWarnings(inverse(y[!is.na(y)]))
    !is.function(family$valid_response) || !length(x) || family$valid_response(x)
  }
  fam$initialize <- .modifier_initialize(family, inverse)
  if(is.function(family$score))
    fam$score <- function(par, y, which, ...)
      family$score(par = par, y = inverse(y), which = which, ...)
  fam$log_likelihood <- function(par, y, ...)
    sum(fam$pdf(par = par, y = y, log = TRUE, ...), na.rm = TRUE)
  fam$rqres <- NULL
  fam$support <- NULL
  fam$mean <- fam$variance <- NULL
  class(fam) <- "gamlss2.family"
  .modifier_finish(fam)
}

## Logistic push-forward of a continuous family.
logit_family <- function(family = Normal)
{
  transform_family(
    family = family,
    transform = stats::plogis,
    inverse = stats::qlogis,
    log_jacobian = function(y) -log(y) - log1p(-y),
    support = c(0, 1),
    valid_response = function(y) is.na(y) | (is.finite(y) & y > 0 & y < 1),
    name = paste0("Logit(", .modifier_complete_family(family)$family[1L], ")")
  )
}

## Construct a family conditioned to fixed, possibly observation-specific intervals.
truncate_family <- function(family = Normal, lower = -Inf, upper = Inf,
  include = c(FALSE, TRUE), numhessian = FALSE)
{
  family <- .modifier_complete_family(family)
  family$score <- family$hessian <- family$update <- NULL
  if(!is.numeric(lower) || !is.numeric(upper) ||
      !is.null(dim(lower)) || !is.null(dim(upper)) ||
      !length(lower) || !length(upper) || anyNA(lower) || anyNA(upper))
    stop("'lower' and 'upper' must be nonempty numeric vectors without missing values",
      call. = FALSE)
  nb <- max(length(lower), length(upper))
  if(!length(lower) %in% c(1L, nb) || !length(upper) %in% c(1L, nb))
    stop("'lower' and 'upper' must have length one or the same length",
      call. = FALSE)
  if(any(lower >= upper))
    stop("'lower' and 'upper' must define nonempty intervals",
      call. = FALSE)
  if(!is.logical(include) || length(include) != 2L || anyNA(include))
    stop("'include' must contain two logical values", call. = FALSE)

  lower.left <- isTRUE(include[1L])
  upper.left <- !isTRUE(include[2L])
  boundary <- function(bound, par, n) {
    index <- attr(par, ".modifier.rows", exact = TRUE)
    if(nb > 1L && !is.null(index)) {
      if(anyNA(index) || any(index < 1L | index > nb))
        stop("vector bounds require one parameter row per truncation interval",
          call. = FALSE)
      bound <- .modifier_recycle(bound, nb)[index]
    }
    .modifier_recycle(bound, n)
  }
  rows <- function(par, y = NULL) {
    index <- attr(par, ".modifier.rows", exact = TRUE)
    sizes <- c(lengths(as.list(par)), if(!is.null(y)) length(y),
      if(nb > 1L && !is.null(index)) length(index) else nb)
    n <- max(sizes)
    if(nb > 1L && any(!sizes %in% c(1L, n)))
      stop("vector bounds, parameters, and evaluation points must have length one or the same length",
        call. = FALSE)
    n
  }
  inside <- function(y, par = NULL) {
    lower <- boundary(lower, par, length(y))
    upper <- boundary(upper, par, length(y))
    lo <- if(include[1L]) y >= lower else y > lower
    hi <- if(include[2L]) y <= upper else y < upper
    lo & hi
  }
  log.normalizer <- function(par, n,
    lo = boundary(lower, par, n), hi = boundary(upper, par, n)) {
    value <- .modifier_log_interval(
      family, par, lo, hi,
      lower.left = lower.left, upper.left = upper.left
    )
    if(any(!is.finite(value)))
      stop("the truncation interval must have positive base probability",
        call. = FALSE)
    value
  }
  adjustment <- function(par, y)
    -log.normalizer(par, rows(par, y))

  fam <- .modifier_family(
    family,
    paste0("Truncated(", if (is.null(family$gamlss.dist)) family$family[1L] else family$gamlss.dist[1L], ")")
  )
  fam$pdf <- function(par, y, log = FALSE, ...) {
    if(!length(y)) return(numeric())
    n <- rows(par, y)
    yy <- .modifier_recycle(y, n)
    value <- family$pdf(par = par, y = yy, log = TRUE, ...) -
      log.normalizer(par, n)
    value[!inside(yy, par)] <- -Inf
    if(log) value else exp(value)
  }
  cdf <- function(par, y, lo, hi, lower.tail = TRUE, log.p = FALSE, ...) {
    n <- max(length(y), .modifier_rows(par))
    yy <- .modifier_recycle(y, n)
    numerator <- if(lower.tail) .modifier_log_interval(
      family, par, lo, yy,
      lower.left = lower.left, upper.left = FALSE, ...
    ) else .modifier_log_interval(
      family, par, yy, hi,
      lower.left = FALSE, upper.left = upper.left, ...
    )
    value <- pmin(numerator - log.normalizer(par, n, lo, hi), 0)
    limits <- if(lower.tail) c(-Inf, 0) else c(0, -Inf)
    value[which(yy < lo | (yy == lo & !include[1L]))] <- limits[1L]
    value[which(yy >= hi)] <- limits[2L]
    value[is.na(yy)] <- NA_real_
    if(log.p) value else exp(value)
  }
  fam$cdf <- function(par, y, lower.tail = TRUE, log.p = FALSE, ...) {
    if(!length(y)) return(numeric())
    n <- rows(par, y)
    cdf(par, .modifier_recycle(y, n),
      boundary(lower, par, n), boundary(upper, par, n),
      lower.tail = lower.tail, log.p = log.p, ...)
  }
  fam$quantile <- function(par, p, lower.tail = TRUE, log.p = FALSE, ...) {
    if(!length(p)) return(numeric())
    probability <- .modifier_log_probability(p, lower.tail, log.p)
    n <- rows(par, p)
    probability <- lapply(probability, .modifier_recycle, n = n)
    lo <- boundary(lower, par, n)
    hi <- boundary(upper, par, n)
    a <- if(lower.left) {
      .modifier_cdf_left(family, par, lo, log.p = TRUE)
    } else {
      .modifier_call_cdf(family, par, lo, log.p = TRUE)
    }
    b <- if(upper.left) .modifier_cdf_left(family, par, hi,
      lower.tail = FALSE, log.p = TRUE) else .modifier_call_cdf(
      family, par, hi, lower.tail = FALSE, log.p = TRUE)
    log.z <- log.normalizer(par, n)
    value <- rep.int(NA_real_, n)
    targets <- list(lower = .modifier_logadd(a, probability$lower + log.z),
      upper = .modifier_logadd(b, probability$upper + log.z))
    use.lower <- targets$lower <= targets$upper
    for(tail in c(TRUE, FALSE)) {
      i <- which(!is.na(use.lower) & use.lower == tail)
      if(length(i))
        value[i] <- .modifier_call_quantile(family,
          .modifier_subset(par, i, n),
          if(tail) targets$lower[i] else targets$upper[i],
          lower.tail = tail, log.p = TRUE, ...)
    }
    bounds <- fam$support(.modifier_subset(par, seq_len(n), n))
    value <- pmin(pmax(value, bounds[, 1L]), bounds[, 2L])

    ## Some legacy quantile wrappers clip tail probabilities.  Fall back to
    ## vectorized inversion only for candidates that fail their CDF check.
    if(identical(tolower(family$type[1L]), "continuous")) {
      tail <- probability$lower <= probability$upper
      target <- pmin(probability$lower, probability$upper)
      fitted.probability <- cdf(par, value, lo, hi, log.p = TRUE)
      survival <- which(!is.na(tail) & !tail)
      if(length(survival))
        fitted.probability[survival] <- cdf(
          .modifier_subset(par, survival, n), value[survival],
          lo[survival], hi[survival], lower.tail = FALSE, log.p = TRUE)
      bad <- which(is.finite(probability$lower) & is.finite(probability$upper) &
        (is.na(fitted.probability) | !is.finite(value) |
          abs(fitted.probability - target) > 1e-7 * pmax(1, abs(target))))
      if(length(bad)) {
        pp <- .modifier_subset(par, bad, n)
        lo <- lo[bad]
        hi <- hi[bad]
        target <- target[bad]
        tail <- tail[bad]
        evaluate <- function(y) {
          value <- cdf(pp, y, lo, hi, log.p = TRUE)
          if(any(!tail)) {
            i <- which(!tail)
            value[i] <- cdf(.modifier_subset(pp, i, length(tail)),
              y[i], lo[i], hi[i], lower.tail = FALSE, log.p = TRUE)
          }
          ifelse(tail, value < target, value > target)
        }
        candidate <- value[bad]
        candidate[!is.finite(candidate)] <- 0
        left <- ifelse(is.finite(lo), lo, candidate - 1)
        right <- ifelse(is.finite(hi), hi, candidate + 1)
        width <- rep.int(1, length(bad))
        if(any(!is.finite(lo))) {
          for(iteration in seq_len(60L)) {
            active <- !is.finite(lo) & !evaluate(left)
            if(!any(active)) break
            left[active] <- left[active] - width[active]
            width[active] <- 2 * width[active]
          }
        }
        width[] <- 1
        if(any(!is.finite(hi))) {
          for(iteration in seq_len(60L)) {
            active <- !is.finite(hi) & evaluate(right)
            if(!any(active)) break
            right[active] <- right[active] + width[active]
            width[active] <- 2 * width[active]
          }
        }
        for(iteration in seq_len(80L)) {
          midpoint <- left / 2 + right / 2
          move <- evaluate(midpoint)
          left[move] <- midpoint[move]
          right[!move] <- midpoint[!move]
        }
        value[bad] <- left / 2 + right / 2
      }
    }
    value[which(probability$lower == -Inf)] <- bounds[which(
      probability$lower == -Inf), 1L]
    value[which(probability$upper == -Inf)] <- bounds[which(
      probability$upper == -Inf), 2L]
    value
  }
  fam$random <- function(par, n, ...) {
    if(nb > 1L && (length(n) != 1L || is.na(n) || n != nb))
      stop("'n' must equal the number of truncation intervals",
        call. = FALSE)
    .modifier_call_random(fam, par, n, ...)
  }
  fam$mass <- function(par, y, log = FALSE, ...) {
    if(!length(y)) return(numeric())
    value <- .modifier_mass(family, par, y, log = TRUE, ...) -
      log.normalizer(par, rows(par, y))
    value[!inside(.modifier_recycle(y, length(value)), par)] <- -Inf
    if(log) value else exp(value)
  }
  fam$cdf_left <- function(par, y, log.p = FALSE, ...) {
    if(!length(y)) return(numeric())
    value <- .modifier_logdiff(fam$cdf(par, y, log.p = TRUE, ...),
      fam$mass(par, y, log = TRUE, ...))
    if(log.p) value else exp(value)
  }

  fam$log_likelihood <- function(par, y, ...)
    sum(fam$pdf(par = par, y = y, log = TRUE, ...), na.rm = TRUE)
  fam$valid_response <- function(y) {
    if(nb > 1L && length(y) != nb)
      stop("the response must have one observation per truncation interval",
        call. = FALSE)
    all(is.na(y) | inside(y)) &&
      (!is.function(family$valid_response) || !any(!is.na(y)) ||
        family$valid_response(y[!is.na(y)]))
  }
  fam$initialize <- family$initialize
  fam$rqres <- NULL
  fam$support <- function(par, ...) {
    n <- rows(par)
    bounds <- family$support(.modifier_subset(par, seq_len(n), n))
    lower <- boundary(lower, par, n)
    upper <- boundary(upper, par, n)
    lo <- pmax(bounds[, 1L], lower)
    hi <- pmin(bounds[, 2L], upper)
    if(identical(family$type, "discrete")) {
      unit <- if(is.null(family$.modifier_unit)) 1 else family$.modifier_unit
      if(is.null(family$.modifier_values)) {
        lo <- ceiling(lo / unit) * unit
        hi <- floor(hi / unit) * unit
        lo <- lo + ifelse(is.finite(lo) & lo == lower & !include[1L], unit, 0)
        hi <- hi - ifelse(is.finite(hi) & hi == upper & !include[2L], unit, 0)
        if(length(family$.modifier_atoms)) {
          for(point in family$.modifier_atoms) {
            keep <- (point > lower | (include[1L] & point == lower)) &
              (point < upper | (include[2L] & point == upper)) &
              point >= bounds[, 1L] & point <= bounds[, 2L]
            lo[keep] <- pmin(lo[keep], point)
            hi[keep] <- pmax(hi[keep], point)
          }
        }
      } else {
        points <- family$.modifier_values
        lo <- vapply(seq_len(n), function(i) {
          keep <- points >= lo[i] & (points > lower[(i - 1L) %% length(lower) + 1L] |
            include[1L])
          if(any(keep)) min(points[keep]) else Inf
        }, numeric(1L))
        hi <- vapply(seq_len(n), function(i) {
          keep <- points <= hi[i] & (points < upper[(i - 1L) %% length(upper) + 1L] |
            include[2L])
          if(any(keep)) max(points[keep]) else -Inf
        }, numeric(1L))
      }
    }
    if(any(lo > hi)) stop("the truncation support is empty", call. = FALSE)
    cbind(min = lo, max = hi)
  }
  attr(fam$support, "gamlss2.normalized") <- TRUE
  fam$.modifier_unit <- family$.modifier_unit
  fam$.modifier_values <- family$.modifier_values
  fam$.modifier_atoms <- family$.modifier_atoms
  fam$mean <- fam$variance <- NULL
  if(nb > 1L) {
    ## Numerical moment integration evaluates one distribution at a time.
    ## Give each such evaluation its corresponding scalar boundaries.
    moment <- function(par, which, ...) {
      n <- rows(par)
      lo <- boundary(lower, par, n)
      hi <- boundary(upper, par, n)
      vapply(seq_len(n), function(i) {
        f <- complete_family(truncate_family(family, lo[i], hi[i], include))
        f[[which]](.modifier_subset(par, i, n), ...)
      }, numeric(1L))
    }
    fam$mean <- function(par, ...) moment(par, "mean", ...)
    fam$variance <- function(par, ...) moment(par, "variance", ...)
  }
  class(fam) <- "gamlss2.family"
  .modifier_finish(fam)
}

## Construct the observed law after fixed-boundary or right censoring.
censor_family <- function(family = Normal, lower = -Inf, upper = Inf)
{
  family <- .modifier_complete_family(family)
  family$score <- family$hessian <- family$update <- NULL
  if(!is.numeric(lower) || !is.numeric(upper) ||
      length(lower) != 1L || length(upper) != 1L || is.na(lower) ||
      is.na(upper) || lower >= upper)
    stop("'lower' and 'upper' must define a nonempty fixed interval",
      call. = FALSE)
  if(!is.finite(lower) && !is.finite(upper))
    return(.right_censor_family(family))

  lower.logprob <- function(par, n) {
    if(!is.finite(lower)) return(rep.int(-Inf, n))
    .modifier_call_cdf(
      family, par, rep.int(lower, n), log.p = TRUE
    )
  }
  upper.logprob <- function(par, n) {
    if(!is.finite(upper)) return(rep.int(-Inf, n))
    .modifier_cdf_left(family, par, rep.int(upper, n),
      lower.tail = FALSE, log.p = TRUE)
  }

  fam <- .modifier_family(
    family,
    paste0("Censored(", if (is.null(family$gamlss.dist)) family$family[1L] else family$gamlss.dist[1L], ")"),
    if(identical(family$type, "continuous")) "mixed" else family$type
  )
  fam$.modifier_unit <- family$.modifier_unit
  fam$.modifier_atoms <- sort(unique(c(family$.modifier_atoms,
    c(lower, upper)[is.finite(c(lower, upper))])))
  if(!is.null(family$.modifier_values))
    fam$.modifier_values <- sort(unique(pmin(pmax(family$.modifier_values,
      lower), upper)))
  fam$pdf <- function(par, y, log = FALSE, ...) {
    if(!length(y)) return(numeric())
    n <- max(length(y), .modifier_rows(par))
    yy <- .modifier_recycle(y, n)
    value <- rep.int(-Inf, n)
    interior <- which(!is.na(yy) & yy > lower & yy < upper)
    if(length(interior))
      value[interior] <- family$pdf(par = .modifier_subset(par, interior, n),
        y = yy[interior], log = TRUE, ...)
    if(is.finite(lower)) {
      i <- which(yy == lower)
      if(length(i)) value[i] <- lower.logprob(.modifier_subset(par, i, n), length(i))
    }
    if(is.finite(upper)) {
      i <- which(yy == upper)
      if(length(i)) value[i] <- upper.logprob(.modifier_subset(par, i, n), length(i))
    }
    value[is.na(yy)] <- NA_real_
    if(log) value else exp(value)
  }
  fam$cdf <- function(par, y, lower.tail = TRUE, log.p = FALSE, ...) {
    if(!length(y)) return(numeric())
    yy <- .modifier_recycle(y, max(length(y), .modifier_rows(par)))
    value <- .modifier_call_cdf(family, par, yy,
      lower.tail = lower.tail, log.p = log.p, ...)
    limits <- if(lower.tail) c(0, 1) else c(1, 0)
    if(log.p) limits <- log(limits)
    value[which(yy < lower)] <- limits[1L]
    value[which(yy >= upper)] <- limits[2L]
    value[is.na(yy)] <- NA_real_
    value
  }
  fam$quantile <- function(par, p, lower.tail = TRUE, log.p = FALSE, ...) {
    if(!length(p)) return(numeric())
    .modifier_probability(p, lower.tail, log.p)
    pmin(pmax(.modifier_call_quantile(family, par, p,
      lower.tail = lower.tail, log.p = log.p, ...), lower), upper)
  }
  fam$random <- function(par, n, ...)
    pmin(pmax(.modifier_call_random(family, par, n, ...), lower), upper)
  fam$mass <- function(par, y, log = FALSE, ...) {
    if(!length(y)) return(numeric())
    n <- max(length(y), .modifier_rows(par))
    yy <- .modifier_recycle(y, n)
    value <- rep.int(-Inf, n)
    interior <- which(!is.na(yy) & yy > lower & yy < upper)
    if(length(interior))
      value[interior] <- .modifier_mass(family,
        par = .modifier_subset(par, interior, n), y = yy[interior],
        log = TRUE, ...)
    if(is.finite(lower)) {
      i <- which(yy == lower)
      if(length(i)) value[i] <- lower.logprob(.modifier_subset(par, i, n), length(i))
    }
    if(is.finite(upper)) {
      i <- which(yy == upper)
      if(length(i)) value[i] <- upper.logprob(.modifier_subset(par, i, n), length(i))
    }
    value[is.na(yy)] <- NA_real_
    if(log) value else exp(value)
  }
  fam$cdf_left <- function(par, y, log.p = FALSE, ...) {
    if(!length(y)) return(numeric())
    yy <- .modifier_recycle(y, max(length(y), .modifier_rows(par)))
    value <- .modifier_cdf_left(family, par, yy, log.p = log.p, ...)
    value[which(yy <= lower)] <- if(log.p) -Inf else 0
    value[which(yy > upper)] <- if(log.p) 0 else 1
    value[is.na(yy)] <- NA_real_
    value
  }

  links <- .modifier_links(family)
  fam$update <- NULL
  fam$log_likelihood <- function(par, y, ...)
    sum(fam$pdf(par = par, y = y, log = TRUE, ...), na.rm = TRUE)
  fam$valid_response <- function(y) {
    inside <- which(!is.na(y) & y > lower & y < upper)
    all(is.na(y) | (y >= lower & y <= upper)) &&
      (!is.function(family$valid_response) || !length(inside) ||
        family$valid_response(y[inside]))
  }
  fam$rqres <- function(par, y, ...) {
    lower.cdf <- fam$cdf_left(par, y)
    upper.cdf <- fam$cdf(par, y)
    .modifier_rqres(lower.cdf, upper.cdf)
  }
  fam$support <- NULL
  fam$mean <- .modifier_no_moment("the censored mean")
  fam$variance <- .modifier_no_moment("the censored variance")
  class(fam) <- "gamlss2.family"
  .modifier_finish(fam)
}

## Construct a family for observation-specific right censoring. The response
## is survival::Surv(time, status), with status equal to one for an event.
.right_censor_family <- function(family)
{
  response <- function(y) {
    if(!inherits(y, "Surv") || !identical(attr(y, "type"), "right"))
      stop("the response must be a right-censored 'Surv' object",
        call. = FALSE)
    list(time = as.numeric(y[, "time"]), status = as.numeric(y[, "status"]))
  }
  log_survival <- function(par, time)
    .modifier_call_cdf(
      family, par, time, lower.tail = FALSE, log.p = TRUE
    )

  fam <- .modifier_family(
    family,
    paste0("RightCensored(", if (is.null(family$gamlss.dist)) family$family[1L] else family$gamlss.dist[1L], ")"),
    family$type
  )
  fam$pdf <- function(par, y, log = FALSE, ...) {
    if(!length(y)) return(numeric())
    yy <- response(y)
    value <- family$pdf(par = par, y = yy$time, log = TRUE, ...)
    censored <- which(!is.na(yy$status) & yy$status == 0)
    if(length(censored)) {
      n <- length(yy$time)
      value[censored] <- log_survival(
        .modifier_subset(par, censored, n), yy$time[censored]
      )
    }
    value[is.na(yy$time) | is.na(yy$status)] <- NA_real_
    if(log) value else exp(value)
  }
  fam$cdf <- function(par, y, lower.tail = TRUE, log.p = FALSE, ...)
    .modifier_call_cdf(
      family, par, y, lower.tail = lower.tail, log.p = log.p, ...
    )
  fam$quantile <- function(par, p, lower.tail = TRUE, log.p = FALSE, ...)
    .modifier_call_quantile(
      family, par, p, lower.tail = lower.tail, log.p = log.p, ...
    )
  fam$random <- function(par, n, ...)
    .modifier_call_random(family, par, n, ...)

  links <- .modifier_links(family)
  fam$update <- NULL
  fam$log_likelihood <- function(par, y, ...)
    sum(fam$pdf(par = par, y = y, log = TRUE, ...), na.rm = TRUE)
  fam$valid_response <- function(y) {
    if(!length(y)) return(numeric())
    yy <- response(y)
    all(is.na(yy$status) | yy$status %in% 0:1) &&
      (!is.function(family$valid_response) || family$valid_response(yy$time))
  }
  fam$rqres <- function(par, y, ...) {
    yy <- response(y)
    upper <- .modifier_call_cdf(family, par, yy$time, ...)
    lower <- .modifier_cdf_left(family, par, yy$time, ...)
    censored <- which(!is.na(yy$status) & yy$status == 0)
    lower[censored] <- upper[censored]
    upper[censored] <- 1
    lower[is.na(yy$time) | is.na(yy$status)] <- NA_real_
    upper[is.na(yy$time) | is.na(yy$status)] <- NA_real_
    .modifier_rqres(lower, upper)
  }
  if(!is.null(family$initialize)) {
    fam$initialize <- lapply(family$initialize, function(initialize) {
      if(!is.function(initialize)) return(initialize)
      function(y, ...) initialize(response(y)$time, ...)
    })
  }
  fam$mean <- family$mean
  fam$variance <- family$variance
  class(fam) <- "gamlss2.family"
  .modifier_finish(fam)
}

## Add one or more explicit point masses to a base family.
inflate_family <- function(family = Normal, at = 0)
{
  family <- .modifier_complete_family(family)
  family$score <- family$hessian <- family$update <- NULL
  if(!is.numeric(at) || !length(at) || anyNA(at) ||
      any(!is.finite(at)) || anyDuplicated(at))
    stop("'at' must contain unique finite numeric values", call. = FALSE)
  at <- sort(as.numeric(at))
  k <- length(at)
  mixing.names <- paste0("pi", seq_len(k))
  if(any(mixing.names %in% family$names))
    stop("base and inflation parameter names overlap", call. = FALSE)

  parameter.rows <- function(par, n = NULL)
    .modifier_rows(as.list(par)[c(family$names, mixing.names)], n)
  probabilities <- function(par, n = NULL, log = FALSE) {
    n <- parameter.rows(par, n)
    odds <- matrix(NA_real_, nrow = n, ncol = k)
    for(j in seq_len(k)) {
      value <- par[[mixing.names[j]]]
      if(is.null(value))
        stop("inflation parameter '", mixing.names[j], "' is missing",
          call. = FALSE)
      odds[, j] <- .modifier_recycle(value, n)
    }
    if(any(!is.finite(odds)) || any(odds < 0))
      stop("inflation odds must be finite and nonnegative", call. = FALSE)
    value <- cbind(base = 0, log(odds))
    scale <- apply(value, 1L, max)
    value <- value - scale
    value <- value - log(rowSums(exp(value)))
    if(log) value else exp(value)
  }
  base.parameters <- function(par) {
    value <- as.list(par)[family$names]
    attr(value, ".modifier.rows") <- attr(par, ".modifier.rows", exact = TRUE)
    value
  }
  atom.index <- function(y) match(y, at)
  log.add <- function(x, y) {
    value <- pmax(x, y)
    finite <- is.finite(value)
    value[finite] <- value[finite] +
      log1p(exp(-abs(x[finite] - y[finite])))
    value
  }
  base.cdf <- function(par, y, lower.tail = TRUE, log.p = FALSE,
    left = FALSE, ...)
  {
    value <- if(left) .modifier_cdf_left(family, par, y,
      lower.tail = lower.tail, log.p = log.p, ...) else .modifier_call_cdf(family, par, y,
      lower.tail = lower.tail, log.p = log.p, ...)
    ## Some base CDFs ignore tail and log arguments outside their support.
    if((log.p || !lower.tail) && is.function(family$quantile)) {
      n <- max(length(y), .modifier_rows(par))
      yy <- .modifier_recycle(y, n)
      pp <- .modifier_subset(par, seq_len(n), n)
      lower <- .modifier_call_quantile(family, pp, 0)
      upper <- .modifier_call_quantile(family, pp, 1)
      below <- which(if(left) yy <= lower else yy < lower)
      above <- which(if(left) yy > upper else yy >= upper)
      limits <- if(lower.tail) c(0, 1) else c(1, 0)
      if(log.p) limits <- log(limits)
      value[below] <- limits[1L]
      value[above] <- limits[2L]
    }
    value
  }

  fam <- .modifier_family(
    family,
    paste0("Inflated(", if (is.null(family$gamlss.dist)) family$family[1L] else family$gamlss.dist[1L], ")"),
    if(identical(family$type, "continuous")) "mixed" else family$type
  )
  fam$names <- c(family$names, mixing.names)
  fam$.modifier_unit <- family$.modifier_unit
  fam$.modifier_atoms <- sort(unique(c(family$.modifier_atoms, at)))
  if(!is.null(family$.modifier_values))
    fam$.modifier_values <- sort(unique(c(family$.modifier_values, at)))
  fam$links <- c(as.list(family$links),
    setNames(rep(list("log"), k), mixing.names))
  fam$map2par <- NULL

  fam$pdf <- function(par, y, log = FALSE, ...) {
    if(!length(y)) return(numeric())
    n <- parameter.rows(par, length(y))
    yy <- .modifier_recycle(y, n)
    pp <- base.parameters(par)
    probability <- probabilities(par, n, log = TRUE)
    index <- atom.index(yy)
    value <- probability[, 1L] +
      family$pdf(par = pp, y = yy, log = TRUE, ...)
    atoms <- !is.na(index)
    if(any(atoms)) {
      base.mass <- .modifier_mass(
        family, pp, yy, log = TRUE, ...
      )
      atom.probability <- probability[cbind(seq_len(n), index + 1L)]
      value[atoms] <- .modifier_logadd(
        probability[atoms, 1L] + base.mass[atoms], atom.probability[atoms])
    }
    value <- as.numeric(value)
    value[is.na(yy)] <- NA_real_
    if(log) value else exp(value)
  }
  fam$mass <- function(par, y, log = FALSE, ...) {
    if(!length(y)) return(numeric())
    n <- parameter.rows(par, length(y))
    yy <- .modifier_recycle(y, n)
    pp <- base.parameters(par)
    probability <- probabilities(par, n, log = TRUE)
    value <- probability[, 1L] +
      .modifier_mass(family, pp, yy, log = TRUE, ...)
    index <- atom.index(yy)
    atoms <- !is.na(index)
    if(any(atoms))
      value[atoms] <- .modifier_logadd(value[atoms],
        probability[cbind(which(atoms), index[atoms] + 1L)])
    value <- as.numeric(value)
    value[is.na(yy)] <- NA_real_
    if(log) value else exp(value)
  }
  fam$cdf <- function(par, y, lower.tail = TRUE, log.p = FALSE, ...) {
    if(!length(y)) return(numeric())
    n <- parameter.rows(par, length(y))
    yy <- .modifier_recycle(y, n)
    probability <- probabilities(par, n, log = TRUE)
    value <- base.cdf(
      base.parameters(par), yy,
      lower.tail = lower.tail, log.p = TRUE, ...
    )
    atoms <- rep.int(-Inf, n)
    for(j in seq_len(k)) {
      inside <- if(lower.tail) yy >= at[j] else yy < at[j]
      atoms <- .modifier_logadd(atoms,
        ifelse(inside, probability[, j + 1L], -Inf))
    }
    value <- as.numeric(pmin(.modifier_logadd(probability[, 1L] + value,
      atoms), 0))
    if(log.p) value else exp(value)
  }
  fam$cdf_left <- function(par, y, log.p = FALSE, ...) {
    if(!length(y)) return(numeric())
    n <- parameter.rows(par, length(y))
    yy <- .modifier_recycle(y, n)
    probability <- probabilities(par, n, log = TRUE)
    value <- base.cdf(
      base.parameters(par), yy, log.p = TRUE, left = TRUE, ...
    )
    atoms <- rep.int(-Inf, n)
    for(j in seq_len(k))
      atoms <- .modifier_logadd(atoms,
        ifelse(yy > at[j], probability[, j + 1L], -Inf))
    value <- as.numeric(pmin(.modifier_logadd(probability[, 1L] + value,
      atoms), 0))
    if(log.p) value else exp(value)
  }
  fam$quantile <- function(par, p, lower.tail = TRUE, log.p = FALSE, ...) {
    if(!length(p)) return(numeric())
    probability <- .modifier_log_probability(p, lower.tail, log.p)
    n <- parameter.rows(par, length(p))
    probability <- lapply(probability, .modifier_recycle, n = n)
    component.probability <- probabilities(par, n, log = TRUE)
    pp <- base.parameters(par)
    passed <- future <- rep.int(-Inf, n)
    value <- rep.int(NA_real_, n)
    use.lower <- probability$lower <= probability$upper

    for(j in seq_len(k)) {
      yy <- rep.int(at[j], n)
      left <- fam$cdf_left(par, yy, log.p = TRUE)
      right <- fam$cdf(par, yy, log.p = TRUE)
      right.survival <- fam$cdf(par, yy, lower.tail = FALSE, log.p = TRUE)
      left.survival <- .modifier_logadd(right.survival,
        fam$mass(par, yy, log = TRUE))
      above.left <- ifelse(use.lower, probability$lower > left,
        probability$upper < left.survival)
      above.right <- ifelse(use.lower, probability$lower > right,
        probability$upper < right.survival)
      jump <- which(is.na(value) & above.left & !above.right)
      value[jump] <- at[j]
      passed <- .modifier_logadd(passed,
        ifelse(above.right, component.probability[, j + 1L], -Inf))
      future <- .modifier_logadd(future,
        ifelse(above.right, -Inf, component.probability[, j + 1L]))
    }

    targets <- list(
      lower = .modifier_logdiff(probability$lower, passed) - component.probability[, 1L],
      upper = .modifier_logdiff(probability$upper, future) - component.probability[, 1L]
    )
    use.lower <- targets$lower <= targets$upper
    for(tail in c(TRUE, FALSE)) {
      i <- which(is.na(value) & !is.na(use.lower) & use.lower == tail)
      if(length(i))
        value[i] <- .modifier_call_quantile(family,
          par = .modifier_subset(pp, i, n),
          p = pmin(if(tail) targets$lower[i] else targets$upper[i], 0),
          lower.tail = tail, log.p = TRUE, ...)
    }
    for(tail in c(TRUE, FALSE)) {
      i <- which(if(tail) probability$lower == -Inf else probability$upper == -Inf)
      if(!length(i)) next
      value[i] <- .modifier_call_quantile(family,
        par = .modifier_subset(pp, i, n), p = if(tail) 0 else 1, ...)
      for(j in seq_len(k)) {
        keep <- component.probability[i, j + 1L] > -Inf
        value[i[keep]] <- if(tail) pmin(value[i[keep]], at[j]) else
          pmax(value[i[keep]], at[j])
      }
    }
    value
  }
  fam$random <- function(par, n, ...) {
    if(!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 0 ||
        n != floor(n) || n > .Machine$integer.max)
      stop("'n' must be a nonnegative integer", call. = FALSE)
    n <- as.integer(n)
    if(!n) return(numeric())
    par <- .modifier_subset(par, seq_len(n), n)
    probability <- probabilities(par, n)
    u <- stats::runif(n)
    component <- rowSums(u > t(apply(probability, 1L, cumsum)))
    value <- rep.int(NA_real_, n)
    base <- component == 0L
    if(any(base))
      value[base] <- .modifier_call_random(family,
        par = .modifier_subset(base.parameters(par), base, n),
        n = sum(base), ...
      )
    for(j in seq_len(k))
      value[component == j] <- at[j]
    value
  }
  fam$probabilities <- function(par, n = NULL)
    as.data.frame(probabilities(par, n))
  if(is.function(family$mean)) {
    fam$mean <- function(par, ...) {
      n <- parameter.rows(par)
      probability <- probabilities(par, n)
      base.mean <- .modifier_recycle(family$mean(
        base.parameters(par), ...
      ), n)
      value <- probability[, 1L] * base.mean
      for(j in seq_len(k))
        value <- value + probability[, j + 1L] * at[j]
      finite <- which(is.finite(base.mean))
      value[finite] <- base.mean[finite]
      for(j in seq_len(k))
        value[finite] <- value[finite] +
          probability[finite, j + 1L] * (at[j] - base.mean[finite])
      as.numeric(value)
    }
  }
  if(is.function(family$mean) && is.function(family$variance)) {
    fam$variance <- function(par, ...) {
      n <- parameter.rows(par)
      probability <- probabilities(par, n)
      pp <- base.parameters(par)
      base.mean <- .modifier_recycle(family$mean(pp, ...), n)
      base.variance <- .modifier_recycle(family$variance(pp, ...), n)
      mixture.mean <- fam$mean(par, ...)
      value <- probability[, 1L] *
        (base.variance + (base.mean - mixture.mean)^2)
      for(j in seq_len(k))
        value <- value + probability[, j + 1L] * (at[j] - mixture.mean)^2
      as.numeric(pmax(value, 0))
    }
  }

  base.initializers <- family$initialize
  fam$initialize <- list()
  for(parameter in family$names) {
    initialize <- base.initializers[[parameter]]
    if(is.function(initialize)) {
      fam$initialize[[parameter]] <- local({
        fun <- initialize
        function(y, ...) {
          keep <- !is.na(y) & !(y %in% at)
          value <- if(any(keep)) fun(y[keep], ...) else fun(y, ...)
          if(length(value) > 1L && length(value) == sum(keep)) {
            full <- rep.int(mean(value), length(y))
            full[keep] <- value
            value <- full
          }
          value
        }
      })
    }
  }
  for(j in seq_len(k)) {
    fam$initialize[[mixing.names[j]]] <- local({
      atom <- at[j]
      function(y, ...) {
        observed <- sum(y == atom, na.rm = TRUE)
        other <- sum(!is.na(y) & !(y %in% at))
        (observed + 0.5) / (other + 0.5)
      }
    })
  }

  responsibility <- function(par, y) {
    n <- parameter.rows(par, length(y))
    yy <- .modifier_recycle(y, n)
    probability <- probabilities(par, n)
    index <- atom.index(yy)
    base.responsibility <- rep.int(1, n)
    atom.responsibility <- matrix(0, nrow = n, ncol = k)
    atoms <- !is.na(index)
    if(any(atoms)) {
      base.mass <- .modifier_mass(
        family, base.parameters(par), yy, log = FALSE
      )
      atom.probability <- probability[cbind(seq_len(n), index + 1L)]
      total <- probability[, 1L] * base.mass + atom.probability
      base.responsibility[atoms] <-
        probability[atoms, 1L] * base.mass[atoms] / total[atoms]
      atom.responsibility[cbind(which(atoms), index[atoms])] <-
        atom.probability[atoms] / total[atoms]
    }
    list(base = base.responsibility, atom = atom.responsibility,
      probability = probability)
  }

  fam$update <- NULL
  fam$log_likelihood <- function(par, y, ...)
    sum(fam$pdf(par = par, y = y, log = TRUE, ...), na.rm = TRUE)
  fam$valid_response <- function(y) {
    keep <- is.na(y) | y %in% at
    if(all(keep)) return(TRUE)
    if(is.function(family$valid_response))
      family$valid_response(y[!keep])
    else TRUE
  }
  fam$rqres <- function(par, y, ...) {
    lower.cdf <- fam$cdf_left(par, y)
    upper.cdf <- fam$cdf(par, y)
    .modifier_rqres(lower.cdf, upper.cdf)
  }
  fam$support <- NULL
  if(!is.function(fam$mean))
    fam$mean <- .modifier_no_moment("the inflated mean")
  if(!is.function(fam$variance))
    fam$variance <- .modifier_no_moment("the inflated variance")
  class(fam) <- "gamlss2.family"
  .modifier_finish(fam)
}

## Add a hurdle and condition the base component away from that point.
hurdle_family <- function(family = Poisson, at = 0)
{
  family <- .modifier_complete_family(family)
  family$score <- family$hessian <- family$update <- NULL
  if(!is.numeric(at) || length(at) != 1L || is.na(at) || !is.finite(at))
    stop("'at' must be one finite numeric value", call. = FALSE)

  log.normalizer <- function(par, n) {
    mass <- .modifier_mass(
      family, par, rep.int(at, n), log = TRUE
    )
    value <- log(-expm1(mass))
    if(any(!is.finite(value))) {
      value <- .modifier_logadd(
        .modifier_cdf_left(family, par, rep.int(at, n), log.p = TRUE),
        .modifier_call_cdf(family, par, rep.int(at, n),
          lower.tail = FALSE, log.p = TRUE))
    }
    if(any(!is.finite(value)))
      stop("the base family is concentrated at the hurdle point",
        call. = FALSE)
    pmin(value, 0)
  }
  adjustment <- function(par, y)
    -log.normalizer(par, max(length(y), .modifier_rows(par)))
  component <- .modifier_family(
    family,
    paste0("Excluded(", if (is.null(family$gamlss.dist)) family$family[1L] else family$gamlss.dist[1L], ")")
  )
  component$pdf <- function(par, y, log = FALSE, ...) {
    if(!length(y)) return(numeric())
    n <- max(length(y), .modifier_rows(par))
    yy <- .modifier_recycle(y, n)
    value <- family$pdf(par = par, y = yy, log = TRUE, ...) -
      log.normalizer(par, n)
    value[yy == at] <- -Inf
    if(log) value else exp(value)
  }
  component$mass <- function(par, y, log = FALSE, ...) {
    if(!length(y)) return(numeric())
    n <- max(length(y), .modifier_rows(par))
    yy <- .modifier_recycle(y, n)
    value <- .modifier_mass(family, par, yy, log = TRUE, ...) -
      log.normalizer(par, n)
    value[yy == at] <- -Inf
    if(log) value else exp(value)
  }
  conditional.cdf <- function(par, y, lower.tail = TRUE, log.p = FALSE,
    left = FALSE, ...) {
    if(!length(y)) return(numeric())
    n <- max(length(y), .modifier_rows(par))
    yy <- .modifier_recycle(y, n)
    value <- if(left) .modifier_cdf_left(family, par, yy,
      lower.tail = lower.tail, log.p = TRUE, ...) else
      .modifier_call_cdf(family, par, yy,
        lower.tail = lower.tail, log.p = TRUE, ...)
    remove <- which(if(lower.tail) {
      if(left) yy > at else yy >= at
    } else if(left) yy <= at else yy < at)
    if(length(remove)) {
      pp <- .modifier_subset(par, remove, n)
      point <- rep.int(at, length(remove))
      value[remove] <- if(lower.tail) .modifier_logadd(
        .modifier_cdf_left(family, pp, point, log.p = TRUE, ...),
        .modifier_log_interval(family, pp, point, yy[remove],
          upper.left = left, ...)) else .modifier_logadd(
        .modifier_call_cdf(family, pp, point,
          lower.tail = FALSE, log.p = TRUE, ...),
        .modifier_log_interval(family, pp, yy[remove], point,
          lower.left = left, upper.left = TRUE, ...))
    }
    value <- pmin(value - log.normalizer(par, n), 0)
    if(log.p) value else exp(value)
  }
  component$cdf <- function(par, y, lower.tail = TRUE, log.p = FALSE, ...)
    conditional.cdf(par, y, lower.tail = lower.tail, log.p = log.p, ...)
  component$cdf_left <- function(par, y, log.p = FALSE, ...) {
    if(!length(y)) return(numeric())
    conditional.cdf(par, y, log.p = log.p, left = TRUE, ...)
  }
  component$quantile <- function(par, p, lower.tail = TRUE,
    log.p = FALSE, ...)
  {
    if(!length(p)) return(numeric())
    probability <- .modifier_log_probability(p, lower.tail, log.p)
    n <- max(length(p), .modifier_rows(par))
    probability <- lapply(probability, .modifier_recycle, n = n)
    log.z <- log.normalizer(par, n)
    split <- .modifier_cdf_left(family, par, rep.int(at, n), log.p = TRUE) - log.z
    below <- probability$lower <= split
    value <- rep.int(NA_real_, n)
    for(tail in c(TRUE, FALSE)) {
      i <- which(!is.na(below) & below == tail)
      if(length(i))
        value[i] <- .modifier_call_quantile(family,
          .modifier_subset(par, i, n),
          pmin((if(tail) probability$lower[i] else probability$upper[i]) + log.z[i], 0),
          lower.tail = tail, log.p = TRUE, ...)
    }
    bounds <- component$support(.modifier_subset(par, seq_len(n), n))
    pmin(pmax(value, bounds[, 1L]), bounds[, 2L])
  }
  component$random <- function(par, n, ...)
    .modifier_call_random(component, par, n, ...)
  if(is.function(family$mean)) {
    component$mean <- function(par, ...) {
      n <- .modifier_rows(par)
      mass <- .modifier_mass(
        family, par, rep.int(at, n), log = FALSE
      )
      center <- .modifier_recycle(family$mean(par, ...), n)
      center + (center - at) * mass / exp(log.normalizer(par, n))
    }
  }
  if(is.function(family$mean) && is.function(family$variance)) {
    component$variance <- function(par, ...) {
      n <- .modifier_rows(par)
      mass <- .modifier_mass(
        family, par, rep.int(at, n), log = FALSE
      )
      base.mean <- .modifier_recycle(family$mean(par, ...), n)
      base.variance <- .modifier_recycle(family$variance(par, ...), n)
      z <- exp(log.normalizer(par, n))
      pmax((base.variance - mass / z * (at - base.mean)^2) / z, 0)
    }
  }
  component$initialize <- family$initialize
  component$log_likelihood <- function(par, y, ...)
    sum(component$pdf(par = par, y = y, log = TRUE, ...), na.rm = TRUE)
  component$rqres <- NULL
  component$support <- function(par, ...) {
    bounds <- family$support(par, ...)
    if(identical(family$type, "discrete")) {
      unit <- if(is.null(family$.modifier_unit)) 1 else family$.modifier_unit
      if(is.null(family$.modifier_values)) {
        lo <- which(bounds[, 1L] == at)
        hi <- which(bounds[, 2L] == at)
        bounds[lo, 1L] <- (floor(at / unit) + 1) * unit
        bounds[hi, 2L] <- (ceiling(at / unit) - 1) * unit
        for(point in family$.modifier_atoms) {
          if(point > at) bounds[lo, 1L] <- pmin(bounds[lo, 1L], point)
          if(point < at) bounds[hi, 2L] <- pmax(bounds[hi, 2L], point)
        }
      } else {
        points <- family$.modifier_values[family$.modifier_values != at]
        if(!length(points)) stop("the base family is concentrated at the hurdle point",
          call. = FALSE)
        bounds[, 1L] <- pmax(bounds[, 1L], min(points))
        bounds[, 2L] <- pmin(bounds[, 2L], max(points))
      }
    }
    bounds
  }
  component$.modifier_unit <- family$.modifier_unit
  component$.modifier_values <- family$.modifier_values[
    family$.modifier_values != at]
  component$.modifier_atoms <- family$.modifier_atoms[
    family$.modifier_atoms != at]
  if(!is.function(component$mean))
    component$mean <- .modifier_no_moment("the hurdle-component mean")
  if(!is.function(component$variance))
    component$variance <- .modifier_no_moment(
      "the hurdle-component variance"
    )
  class(component) <- "gamlss2.family"

  fam <- inflate_family(component, at = at)
  fam$family <- paste0("Hurdle(", if (is.null(family$gamlss.dist)) family$family[1L] else family$gamlss.dist[1L], ")")
  fam$full.name <- "Hurdle distribution"
  fam
}

## Coarsen a base law into fixed adjacent intervals.
discretize_family <- function(family = Normal, breaks,
  values = seq_len(length(breaks) - 1L), right = TRUE)
{
  family <- .modifier_complete_family(family)
  family$score <- family$hessian <- family$update <- NULL
  if(!is.numeric(breaks) || length(breaks) < 2L || anyNA(breaks) ||
      is.unsorted(breaks, strictly = TRUE) ||
      breaks[1L] != -Inf || breaks[length(breaks)] != Inf) {
    stop("'breaks' must increase strictly from -Inf to Inf",
      call. = FALSE)
  }
  bins <- length(breaks) - 1L
  if(!is.numeric(values) || length(values) != bins || anyNA(values) ||
      any(!is.finite(values)) || is.unsorted(values, strictly = TRUE))
    stop("'values' must be finite, strictly increasing, and match the bins",
      call. = FALSE)
  if(!is.logical(right) || length(right) != 1L || is.na(right))
    stop("'right' must be TRUE or FALSE", call. = FALSE)

  bin.index <- function(y) match(y, values)
  interval.logprob <- function(par, index) {
    .modifier_log_interval(
      family, par, breaks[index], breaks[index + 1L],
      lower.left = !right, upper.left = !right
    )
  }
  fam <- .modifier_family(
    family, paste0("Discretized(", if (is.null(family$gamlss.dist)) family$family[1L] else family$gamlss.dist[1L], ")"), "discrete"
  )
  fam$pdf <- function(par, y, log = FALSE, ...) {
    if(!length(y)) return(numeric())
    n <- max(length(y), .modifier_rows(par))
    yy <- .modifier_recycle(y, n)
    index <- bin.index(yy)
    value <- rep.int(-Inf, n)
    ok <- !is.na(index)
    if(any(ok))
      value[ok] <- interval.logprob(
        .modifier_subset(par, ok, n), index[ok]
      )
    value[is.na(yy)] <- NA_real_
    if(log) value else exp(value)
  }
  fam$mass <- fam$pdf
  fam$cdf <- function(par, y, lower.tail = TRUE, log.p = FALSE, ...) {
    if(!length(y)) return(numeric())
    n <- max(length(y), .modifier_rows(par))
    yy <- .modifier_recycle(y, n)
    index <- findInterval(yy, values)
    limits <- if(lower.tail) c(0, 1) else c(1, 0)
    if(log.p) limits <- log(limits)
    value <- rep.int(limits[1L], n)
    inside <- which(index > 0L & index < bins)
    if(length(inside)) {
      pp <- .modifier_subset(par, inside, n)
      boundary <- breaks[index[inside] + 1L]
      value[inside] <- if(right) {
        .modifier_call_cdf(family, pp, boundary,
          lower.tail = lower.tail, log.p = log.p, ...)
      } else {
        .modifier_cdf_left(family, pp, boundary,
          lower.tail = lower.tail, log.p = log.p, ...)
      }
    }
    value[which(index >= bins)] <- limits[2L]
    value[is.na(yy)] <- NA_real_
    value
  }
  fam$cdf_left <- function(par, y, log.p = FALSE, ...) {
    if(!length(y)) return(numeric())
    n <- max(length(y), .modifier_rows(par))
    yy <- .modifier_recycle(y, n)
    index <- findInterval(yy, values, left.open = TRUE)
    value <- rep.int(if(log.p) -Inf else 0, n)
    inside <- which(index > 0L & index < bins)
    if(length(inside)) {
      pp <- .modifier_subset(par, inside, n)
      boundary <- breaks[index[inside] + 1L]
      value[inside] <- if(right) .modifier_call_cdf(family, pp, boundary,
        log.p = log.p, ...) else .modifier_cdf_left(family, pp, boundary,
        log.p = log.p, ...)
    }
    value[which(index >= bins)] <- if(log.p) 0 else 1
    value[is.na(yy)] <- NA_real_
    value
  }
  fam$quantile <- function(par, p, lower.tail = TRUE, log.p = FALSE, ...) {
    if(!length(p)) return(numeric())
    probability <- .modifier_log_probability(p, lower.tail, log.p)
    n <- max(length(p), .modifier_rows(par))
    probability <- lapply(probability, .modifier_recycle, n = n)
    use.lower <- probability$lower <= probability$upper
    value <- rep.int(values[bins], n)
    pending <- !is.na(use.lower)
    for(j in seq_len(bins)) {
      if(!any(pending)) break
      boundary <- rep.int(breaks[j + 1L], sum(pending))
      pp <- .modifier_subset(par, pending, n)
      distribution <- rep.int(NA_real_, sum(pending))
      tail <- use.lower[pending]
      for(lower in c(TRUE, FALSE)) {
        i <- which(tail == lower)
        if(!length(i)) next
        parameters <- .modifier_subset(pp, i, length(tail))
        distribution[i] <- if(right) {
          .modifier_call_cdf(family, parameters, boundary[i],
            lower.tail = lower, log.p = TRUE)
        } else {
          .modifier_cdf_left(family, parameters, boundary[i],
            lower.tail = lower, log.p = TRUE)
        }
      }
      take <- pending
      take[pending] <- ifelse(tail, probability$lower[pending] <= distribution,
        probability$upper[pending] >= distribution)
      value[take] <- values[j]
      pending[take] <- FALSE
    }
    value[which(probability$lower == -Inf)] <- values[1L]
    value[which(probability$upper == -Inf)] <- values[bins]
    value[is.na(use.lower)] <- NA_real_
    value
  }
  fam$random <- function(par, n, ...)
    .modifier_call_random(fam, par, n, ...)
  bin.probabilities <- function(par, n) {
    value <- matrix(NA_real_, nrow = n, ncol = bins)
    for(j in seq_len(bins))
      value[, j] <- exp(interval.logprob(par, rep.int(j, n)))
    value
  }
  fam$mean <- function(par, ...) {
    n <- .modifier_rows(par)
    as.numeric(values[1L] + bin.probabilities(par, n) %*% (values - values[1L]))
  }
  fam$variance <- function(par, ...) {
    n <- .modifier_rows(par)
    probability <- bin.probabilities(par, n)
    offsets <- values - values[1L]
    center <- as.numeric(probability %*% offsets)
    as.numeric(rowSums(probability *
      (matrix(offsets, nrow = n, ncol = bins, byrow = TRUE) - center)^2))
  }
  fam$map2par <- family$map2par
  fam$log_likelihood <- function(par, y, ...)
    sum(fam$pdf(par = par, y = y, log = TRUE, ...), na.rm = TRUE)
  fam$valid_response <- function(y)
    all(is.na(y) | y %in% values)
  fam$rqres <- function(par, y, ...) {
    lower.cdf <- fam$cdf_left(par, y)
    upper.cdf <- fam$cdf(par, y)
    .modifier_rqres(lower.cdf, upper.cdf)
  }
  fam$support <- c(values[1L], values[bins])
  fam$.modifier_values <- values
  class(fam) <- "gamlss2.family"
  .modifier_finish(fam)
}

## Round a continuous base law to a fixed number of decimal digits.
round_family <- function(family = Normal, digits = 0L)
{
  family <- .modifier_complete_family(family)
  family$score <- family$hessian <- family$update <- NULL
  if(!identical(tolower(family$type[1L]), "continuous"))
    stop("round_family() currently requires a continuous base family",
      call. = FALSE)
  if(!is.numeric(digits) || length(digits) != 1L || !is.finite(digits) ||
      digits != floor(digits) || abs(digits) > .Machine$integer.max)
    stop("'digits' must be one integer", call. = FALSE)
  digits <- as.integer(digits)
  unit <- 10^(-digits)
  if(!is.finite(unit) || unit <= 0)
    stop("'digits' is outside the supported numeric range", call. = FALSE)
  on.grid <- function(y) {
    rounded <- round(y, digits)
    is.na(y) | (is.finite(y) & abs(y - rounded) <=
      8 * .Machine$double.eps * pmax(unit, abs(y)))
  }

  fam <- .modifier_family(
    family, paste0("Rounded(", if (is.null(family$gamlss.dist)) family$family[1L] else family$gamlss.dist[1L], ")"), "discrete"
  )
  fam$pdf <- function(par, y, log = FALSE, ...) {
    if(!length(y)) return(numeric())
    n <- max(length(y), .modifier_rows(par))
    yy <- .modifier_recycle(y, n)
    value <- .modifier_log_interval(
      family, par, yy - unit / 2, yy + unit / 2
    )
    value[!on.grid(yy)] <- -Inf
    if(log) value else exp(value)
  }
  fam$mass <- fam$pdf
  fam$cdf <- function(par, y, lower.tail = TRUE, log.p = FALSE, ...) {
    if(!length(y)) return(numeric())
    n <- max(length(y), .modifier_rows(par))
    yy <- .modifier_recycle(y, n)
    grid <- round(yy, digits)
    grid <- ifelse(yy >= grid, grid, grid - unit)
    .modifier_call_cdf(family, par, grid + unit / 2,
      lower.tail = lower.tail, log.p = log.p, ...)
  }
  fam$cdf_left <- function(par, y, log.p = FALSE, ...) {
    if(!length(y)) return(numeric())
    n <- max(length(y), .modifier_rows(par))
    yy <- .modifier_recycle(y, n)
    grid <- round(yy, digits)
    grid <- ifelse(yy > grid, grid, grid - unit)
    .modifier_call_cdf(family, par, grid + unit / 2, log.p = log.p, ...)
  }
  fam$quantile <- function(par, p, lower.tail = TRUE, log.p = FALSE, ...) {
    if(!length(p)) return(numeric())
    probability <- .modifier_log_probability(p, lower.tail, log.p)
    x <- .modifier_call_quantile(family, par, p,
      lower.tail = lower.tail, log.p = log.p, ...)
    value <- round(x, digits)
    boundary <- which(is.finite(x) & x == value - unit / 2)
    value[boundary] <- round(value[boundary] - unit, digits)
    n <- length(value)
    bounds <- fam$support(.modifier_subset(par, seq_len(n), n))
    value <- pmin(pmax(value, bounds[, 1L]), bounds[, 2L])
    lower <- which(.modifier_recycle(probability$lower, n) == -Inf)
    upper <- which(.modifier_recycle(probability$upper, n) == -Inf)
    value[lower] <- bounds[lower, 1L]
    value[upper] <- bounds[upper, 2L]
    value
  }
  fam$random <- function(par, n, ...)
    round(.modifier_call_random(family, par, n, ...), digits)
  fam$map2par <- family$map2par
  fam$log_likelihood <- function(par, y, ...)
    sum(fam$pdf(par = par, y = y, log = TRUE, ...), na.rm = TRUE)
  fam$valid_response <- function(y) all(on.grid(y))
  fam$rqres <- function(par, y, ...) {
    lower.cdf <- fam$cdf_left(par, y)
    upper.cdf <- fam$cdf(par, y)
    .modifier_rqres(lower.cdf, upper.cdf)
  }
  fam$support <- function(par, ...) {
    bounds <- family$support(par, ...)
    bounds[, 1L] <- round(floor(bounds[, 1L] / unit + 0.5) * unit, digits)
    bounds[, 2L] <- round(ceiling(bounds[, 2L] / unit - 0.5) * unit, digits)
    bounds
  }
  fam$mean <- .modifier_no_moment("the rounded mean")
  fam$variance <- .modifier_no_moment("the rounded variance")
  fam$.modifier_unit <- unit
  class(fam) <- "gamlss2.family"
  .modifier_finish(fam)
}
