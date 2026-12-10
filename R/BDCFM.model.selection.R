#' @title Prepare long-format panel data for BDCFM
#' @description Turns a long data frame (one row per subject per timepoint) into
#'   the inputs BDCFM needs: subjects stacked by timepoint, with the same subject
#'   order in every block. Subjects without every timepoint (or with missing
#'   answers) are dropped and reported, because BDCFM needs a complete panel.
#'
#' @param data A data frame in long format.
#' @param id Name of the subject id column.
#' @param time Name of the timepoint column.
#' @param vars Names of the columns used for the factor model (the y matrix).
#' @param scale Standardize each variable (mean 0, sd 1) over all rows. Default TRUE.
#'
#' @return An object of class \code{bdcfm_data}: a list with \code{Y} (stacked
#'   matrix, S*times x R), \code{array} (S x R x times), \code{S}, \code{times},
#'   \code{R}, \code{vars}, \code{ids}, \code{time.points}, \code{order}
#'   (variable order, identity until \code{BDCFM.order.variables} is run) and
#'   \code{dropped} (a table of dropped subjects and why).
#' @export
BDCFM.prepare.data <- function(data, id, time, vars, scale = TRUE){
  data <- as.data.frame(data)
  missing.cols <- setdiff(c(id, time, vars), names(data))
  if(length(missing.cols) > 0){
    stop("Columns not found in data: ", paste(missing.cols, collapse = ", "))
  }
  not.num <- vars[!vapply(data[vars], is.numeric, logical(1))]
  if(length(not.num) > 0){
    stop("These variables are not numeric (recode them first): ", paste(not.num, collapse = ", "))
  }
  if(anyDuplicated(data[, c(id, time)])){
    stop("Some subjects have more than one row for the same timepoint.")
  }

  time.points <- sort(unique(data[[time]]))
  times <- length(time.points)
  if(times < 2){stop("BDCFM needs at least 2 timepoints; use BCFM for one timepoint.")}

  ids.all <- unique(data[[id]])
  n.rows <- table(factor(data[[id]], levels = ids.all))
  has.na <- tapply(!stats::complete.cases(data[vars]), factor(data[[id]], levels = ids.all), any)
  reason <- ifelse(n.rows < times, "missing timepoints", ifelse(has.na, "missing answers", "kept"))
  ids <- ids.all[reason == "kept"]
  if(length(ids) < 2){stop("Fewer than 2 subjects have complete data at every timepoint.")}

  d <- data[data[[id]] %in% ids, ]
  d <- d[order(match(d[[time]], time.points), match(d[[id]], ids)), ]
  Y <- as.matrix(d[vars])
  center <- scl <- NULL
  if(scale){
    center <- colMeans(Y); scl <- apply(Y, 2, stats::sd)
    if(any(scl == 0)){stop("These variables have no variation: ", paste(vars[scl == 0], collapse = ", "))}
    Y <- sweep(sweep(Y, 2, center), 2, scl, "/")
  }
  colnames(Y) <- vars

  S <- length(ids); R <- length(vars)
  out <- list(Y = Y, array = stack_to_array(Y, S, times), S = S, times = times, R = R,
              vars = vars, ids = ids, time.points = time.points, order = seq_len(R),
              scaled = scale, center = center, sd = scl,
              dropped = as.data.frame(table(reason = reason[reason != "kept"]), responseName = "subjects"))
  class(out) <- "bdcfm_data"
  out
}

#' @export
print.bdcfm_data <- function(x, ...){
  cat(sprintf("BDCFM data: %d subjects x %d timepoints x %d variables%s\n",
              x$S, x$times, x$R, if(x$scaled) " (standardized)" else ""))
  cat("Variable order:", paste(x$vars, collapse = ", "), "\n")
  if(nrow(x$dropped) > 0){
    cat("Dropped:", paste(sprintf("%d (%s)", x$dropped$subjects, x$dropped$reason), collapse = ", "), "\n")
  }
  invisible(x)
}

#' @title Largest number of factors the data can identify
#' @description With R variables, a factor model can identify at most
#'   \code{round(R + 0.5 - 0.5 * sqrt(1 + 8 * R))} factors (the Ledermann bound).
#'   This is the same limit BDCFM checks inside its initialization.
#' @param R Number of variables.
#' @return Integer.
#' @export
BDCFM.max.factors <- function(R){
  as.integer(round(R + 0.5 - 0.5 * sqrt(1 + 8 * R)))
}

#' @title Order the variables once, before any model is fit
#' @description Puts the variables in the order the lower-triangular loading
#'   matrix needs: for each of the first \code{L} factors, the variable with the
#'   largest loading goes first. Run this once (with \code{L} = the largest
#'   number of factors you will try) and keep the result, so every model in the
#'   grid uses the same order.
#'
#' @param prep A \code{bdcfm_data} object from \code{BDCFM.prepare.data}.
#' @param L Number of factors used to pick the order (use the largest you will fit).
#'   Ignored for \code{rule = "pca"}, whose order does not depend on L.
#' @param covariance Use the covariance (TRUE) or correlation (FALSE) matrix.
#' @param rule "pca" (default) uses all principal components, as BDCFM's
#'   \code{variable.reorder(fa = FALSE)} does, so one order fits every L;
#'   "factanal" uses the same rule as \code{BCFM::permutation.order};
#'   "fa" uses unrotated \code{psych::fa} loadings, as \code{variable.reorder(fa = TRUE)} does.
#' @param order Optional: a saved order (variable names or indices) to apply instead of computing one.
#'
#' @return The same object with variables reordered and \code{order} set.
#' @export
BDCFM.order.variables <- function(prep, L = 1, covariance = TRUE, rule = c("pca", "factanal", "fa"), order = NULL){
  rule <- match.arg(rule)
  stopifnot(inherits(prep, "bdcfm_data"))
  if(!identical(prep$order, seq_len(prep$R)) && is.null(order)){
    stop("Variables are already reordered; reorder from the original prepared data.")
  }
  if(is.null(order)){
    if(L > BDCFM.max.factors(prep$R)){
      stop(sprintf("%d factors are too many for %d variables (max %d).", L, prep$R, BDCFM.max.factors(prep$R)))
    }
    order <- fa_order(prep$Y, L = L, covariance = covariance, rule = rule)
  }
  if(is.character(order)){order <- match(order, prep$vars)}
  if(anyNA(order) || !setequal(order, seq_len(prep$R))){stop("`order` must list every variable exactly once.")}

  prep$Y <- prep$Y[, order, drop = FALSE]
  prep$array <- prep$array[, order, , drop = FALSE]
  prep$vars <- prep$vars[order]
  if(!is.null(prep$center)){prep$center <- prep$center[order]; prep$sd <- prep$sd[order]}
  prep$order <- order
  prep
}

#' @title Fit one BDCFM model (any number of subgroups, including 1)
#' @description Fits BDCFM for \code{G} subgroups and \code{L} factors. With
#'   \code{G = 1} there are no transitions, so the model is BCFM with one cluster
#'   on the stacked data; that fit uses the BCFM package and its IC is on the
#'   same scale as the BDCFM IC (same likelihood and parameter count when G = 1).
#'
#' @param prep A \code{bdcfm_data} object (ideally after \code{BDCFM.order.variables}).
#' @param G Number of subgroups.
#' @param L Number of factors.
#' @param n.iter Number of MCMC iterations.
#' @param thin Keep every \code{thin}-th draw.
#' @param covariance Use the covariance (TRUE) or correlation (FALSE) matrix.
#' @param method "pca" (default) or "fa" starting values (G >= 2 only).
#' @param seed Optional random seed.
#' @param verbose Print progress.
#'
#' @return An object of class \code{bdcfm_fit}: \code{Gibbs} (the draws),
#'   \code{G}, \code{L}, \code{engine} ("BDCFM" or "BCFM"), \code{run.time},
#'   \code{vars} (variable order used) and \code{settings}.
#' @export
BDCFM.fit.model <- function(prep, G, L, n.iter = 50000, thin = 10, covariance = TRUE,
                            method = "pca", seed = NULL, verbose = TRUE){
  stopifnot(inherits(prep, "bdcfm_data"))
  if(L < 1 || G < 1){stop("G and L must be at least 1.")}
  if(L > BDCFM.max.factors(prep$R)){
    stop(sprintf("%d factors are too many for %d variables (max %d).", L, prep$R, BDCFM.max.factors(prep$R)))
  }
  if(!is.null(seed)){set.seed(seed)}
  tic <- Sys.time()

  if(G == 1){
    if(!requireNamespace("BCFM", quietly = TRUE)){
      stop("G = 1 needs the BCFM package: install.packages('BCFM')")
    }
    arr1 <- array(prep$Y, dim = c(nrow(prep$Y), prep$R, 1))
    ma <- BCFM::initialize.model.attributes(S = nrow(prep$Y), times = 1, R = prep$R, L = L, G = 1)
    ch <- BCFM::initialize.cluster.hyperparms(arr1, ma, covariance = covariance, seed = seed)
    hp <- BCFM::initialize.hyp.parm(ma, ch)
    Gibbs <- BCFM::BCFM.fit(arr1, ma, hp, n.iter = n.iter, covariance = covariance, every = thin)$Result
    engine <- "BCFM"
  }else{
    Gibbs <- BDCFM_cpp(prep$array, S = prep$S, times = prep$times, R = prep$R, L = L, G = G,
                       n.iter = n.iter, verbose = verbose, thin = thin,
                       covariance = covariance, method = method)
    engine <- "BDCFM"
  }

  out <- list(Gibbs = Gibbs, G = G, L = L, engine = engine, run.time = Sys.time() - tic,
              vars = prep$vars,
              settings = list(n.iter = n.iter, thin = thin, covariance = covariance,
                              method = method, seed = seed, S = prep$S, times = prep$times))
  class(out) <- "bdcfm_fit"
  out
}

#' @title Score a fitted model
#' @description Returns the information criterion (lower is better) with and
#'   without the subgroup-size check, plus the smallest subgroup share, so a
#'   model that fails the size check still gets a number you can look at.
#'
#' @param fit A \code{bdcfm_fit} from \code{BDCFM.fit.model}.
#' @param prep The \code{bdcfm_data} used for the fit.
#' @param size.rule How the size check counts a subgroup. "total" (default): its
#'   person-timepoints over all timepoints together must be at least
#'   \code{threshold} of S x times (Rousseau & Mengersen's n^(-1/2) rule).
#'   "per.time": its share of subjects must reach \code{threshold} at every timepoint.
#' @param threshold Smallest share allowed. Default: 1/sqrt(S x times) for "total", 0.05 for "per.time".
#' @param burnin Draws (after thinning) to discard; default is the first 10\%.
#'
#' @return A one-row data frame: G, L, IC, IC.passes.size (IC, or Inf when a
#'   subgroup fails the size check), min.share (smallest subgroup share at any
#'   timepoint), min.total (person-timepoints in the smallest subgroup),
#'   size.rule, size.threshold, engine and run.time.minutes.
#' @export
BDCFM.score <- function(fit, prep, size.rule = c("total", "per.time"), threshold = NULL, burnin = NA){
  size.rule <- match.arg(size.rule)
  if(is.null(threshold)){threshold <- if(size.rule == "total") 1 / sqrt(prep$S * prep$times) else 0.05}
  stopifnot(inherits(fit, "bdcfm_fit"), inherits(prep, "bdcfm_data"))
  if(!identical(fit$vars, prep$vars)){stop("The fit and the data use different variable orders.")}
  G <- fit$G
  if(G == 1){
    arr1 <- array(prep$Y, dim = c(nrow(prep$Y), prep$R, 1))
    ma <- BCFM::initialize.model.attributes(S = nrow(prep$Y), times = 1, R = prep$R, L = fit$L, G = 1)
    ic <- BCFM::IC(arr1, fit$Gibbs, ma, cluster.size = 0, burnin = burnin)
    min.share <- 1; min.total <- prep$S * prep$times
  }else{
    ic <- Infc(prep$array, fit$Gibbs, threshold = 0, burnin = burnin, covariance = fit$settings$covariance)
    z <- fit$Gibbs$Zit
    n.save <- dim(z)[1]
    if(is.na(burnin)){burnin <- round(n.save / 10)}
    zmode <- apply(z[(burnin + 1):n.save, , , drop = FALSE], c(2, 3), getmode)
    min.share <- min(apply(zmode, 2, function(zt) table(factor(zt, levels = 1:G)) / length(zt)))
    min.total <- min(tabulate(zmode, G))
  }
  passes <- if(size.rule == "total") min.total / (prep$S * prep$times) >= threshold else min.share >= threshold
  data.frame(G = G, L = fit$L, IC = ic,
             IC.passes.size = if(passes) ic else Inf,
             min.share = round(min.share, 4), min.total = min.total,
             size.rule = size.rule, size.threshold = round(threshold, 4), engine = fit$engine,
             run.time.minutes = round(as.numeric(fit$run.time, units = "mins"), 1))
}

#' @title Choose the number of subgroups and factors
#' @description Fits BDCFM for every combination of \code{grouplist} and
#'   \code{factorlist}, saves each fit, and returns the IC table. Each model is
#'   saved as soon as it finishes and finished models are skipped on rerun, so
#'   a long grid can be stopped and resumed, or split across several R sessions
#'   with \code{cells}. A saved model only counts as done if it used the same
#'   \code{n.iter}, \code{thin} and \code{method}; otherwise it is refit.
#'
#' @param prep A \code{bdcfm_data} object, already ordered with \code{BDCFM.order.variables}.
#' @param grouplist Numbers of subgroups to try (1 allowed).
#' @param factorlist Numbers of factors to try.
#' @param output_dir Folder for results (created if needed). Keep it on secure storage.
#' @param n.iter,thin,covariance,method Passed to \code{BDCFM.fit.model}.
#' @param size.rule,threshold Passed to \code{BDCFM.score}.
#' @param seed Base seed; each model uses \code{seed + 100*G + L}.
#' @param cells Optional data frame with columns G and L: fit only these combinations.
#' @param overwrite Refit models that already have saved results.
#' @param collect Rebuild the combined tables at the end (set FALSE when several
#'   R sessions write to the same folder at once, then run \code{BDCFM.collect}).
#'
#' @return Invisibly, the IC table (one row per model). Files in \code{output_dir}:
#'   \code{fit-g<G>-f<L>.rds} (the fit), \code{ic-g<G>-f<L>.csv} (its score),
#'   \code{ic_table.csv} and \code{ic_matrix.csv} (all scores so far).
#' @export
BDCFM.model.selection <- function(prep, grouplist = 1:5, factorlist = 1:3, output_dir,
                                  n.iter = 50000, thin = 10, covariance = TRUE, method = "pca",
                                  size.rule = c("total", "per.time"), threshold = NULL,
                                  seed = NULL, cells = NULL, overwrite = FALSE,
                                  collect = TRUE){
  stopifnot(inherits(prep, "bdcfm_data"))
  size.rule <- match.arg(size.rule)
  if(missing(output_dir)){stop("Set output_dir to a folder on secure storage.")}
  too.many <- factorlist[factorlist > BDCFM.max.factors(prep$R)]
  if(length(too.many) > 0){
    stop(sprintf("Factors %s are too many for %d variables (max %d). Shorten factorlist.",
                 paste(too.many, collapse = ", "), prep$R, BDCFM.max.factors(prep$R)))
  }
  if(identical(prep$order, seq_len(prep$R))){
    message("Note: variables are in their original order. Run BDCFM.order.variables() first unless that order is intended.")
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  if(is.null(cells)){cells <- expand.grid(L = factorlist, G = grouplist)[, c("G", "L")]}

  for(k in seq_len(nrow(cells))){
    G <- cells$G[k]; L <- cells$L[k]
    fit.file <- file.path(output_dir, sprintf("fit-g%d-f%d.rds", G, L))
    ic.file <- file.path(output_dir, sprintf("ic-g%d-f%d.csv", G, L))
    if(file.exists(ic.file) && !overwrite){
      prev <- utils::read.csv(ic.file)
      prev.method <- if(is.null(prev$method)) "fa" else prev$method   # results from before this column existed used "fa"
      same <- identical(prev$status, "ok") && isTRUE(prev$n.iter == n.iter) && isTRUE(prev$thin == thin) &&
        identical(prev.method, method)
      if(same){message(sprintf("G = %d, L = %d: already done, skipping.", G, L)); next}
      message(sprintf("G = %d, L = %d: saved result used different settings (or failed); refitting.", G, L))
    }
    message(sprintf("[%s] Fitting G = %d, L = %d", format(Sys.time(), "%H:%M"), G, L))
    row <- tryCatch({
      fit <- BDCFM.fit.model(prep, G, L, n.iter = n.iter, thin = thin, covariance = covariance,
                             method = method, seed = if(is.null(seed)) NULL else seed + 100 * G + L)
      saveRDS(fit, fit.file)
      r <- BDCFM.score(fit, prep, size.rule = size.rule, threshold = threshold)
      r$n.iter <- n.iter; r$thin <- thin; r$method <- method
      message(sprintf("[%s] Finished G = %d, L = %d (%.1f min)", format(Sys.time(), "%H:%M"), G, L, r$run.time.minutes))
      r$status <- "ok"; r
    }, error = function(e){
      message(sprintf("G = %d, L = %d failed: %s", G, L, conditionMessage(e)))
      data.frame(G = G, L = L, IC = NA_real_, IC.passes.size = NA_real_, min.share = NA_real_,
                 min.total = NA_real_, size.rule = size.rule, size.threshold = NA_real_,
                 engine = NA_character_, run.time.minutes = NA_real_,
                 status = paste("error:", conditionMessage(e)), n.iter = n.iter, thin = thin, method = method)
    })
    utils::write.csv(row, ic.file, row.names = FALSE)
    print(row, row.names = FALSE)
  }

  if(collect){invisible(BDCFM.collect(output_dir))}else{invisible(NULL)}
}

#' @title Gather the scores from a model-selection folder
#' @description Reads every \code{ic-g<G>-f<L>.csv} in \code{output_dir} and writes
#'   \code{ic_table.csv} (one row per model, best first) and \code{ic_matrix.csv}
#'   (subgroups as rows, factors as columns; size check applied).
#' @param output_dir The folder used in \code{BDCFM.model.selection}.
#' @return Invisibly, the IC table.
#' @export
BDCFM.collect <- function(output_dir){
  files <- list.files(output_dir, pattern = "^ic-g\\d+-f\\d+\\.csv$", full.names = TRUE)
  if(length(files) == 0){stop("No results found in ", output_dir)}
  rows <- lapply(files, utils::read.csv)
  cols <- unique(unlist(lapply(rows, names)))
  tab <- do.call(rbind, lapply(rows, function(r){r[setdiff(cols, names(r))] <- NA; r[cols]}))
  if(length(unique(stats::na.omit(tab$n.iter))) > 1){warning("Models in this folder were run with different n.iter.")}
  tab <- tab[order(tab$IC.passes.size, tab$IC, na.last = TRUE), ]
  utils::write.csv(tab, file.path(output_dir, "ic_table.csv"), row.names = FALSE)

  gs <- sort(unique(tab$G)); ls <- sort(unique(tab$L))
  mat <- matrix(NA_real_, length(gs), length(ls), dimnames = list(paste0("G", gs), paste0("F", ls)))
  for(k in seq_len(nrow(tab))){mat[paste0("G", tab$G[k]), paste0("F", tab$L[k])] <- tab$IC.passes.size[k]}
  utils::write.csv(mat, file.path(output_dir, "ic_matrix.csv"))
  invisible(tab)
}

# ---- internal helpers -------------------------------------------------------

# Stacked matrix (S*times x R, all subjects at time 1, then time 2, ...) -> S x R x times array.
stack_to_array <- function(Y, S, times){
  arr <- array(NA_real_, dim = c(S, ncol(Y), times))
  for(tt in seq_len(times)){arr[, , tt] <- Y[(S * (tt - 1) + 1):(S * tt), , drop = FALSE]}
  arr
}

# Variable order for the lower-triangular loadings.
# "factanal" reproduces BCFM::permutation.order(fa = TRUE) (CRAN BCFM 1.0.0);
# "fa" uses unrotated psych::fa loadings, as BDCFM's variable.reorder does;
# "pca" uses all eigenvectors, as variable.reorder(fa = FALSE) does.
fa_order <- function(Y, L, covariance = TRUE, rule = c("pca", "factanal", "fa")){
  rule <- match.arg(rule)
  r <- ncol(Y)
  if(rule == "pca"){
    A <- eigen(if(covariance) stats::cov(Y) else stats::cor(Y))$vectors
    L <- r - 1                                         # walk every component, so the order is the same for any L
  }else if(rule == "factanal"){
    if(!covariance){Y <- scale(Y)}
    A <- unclass(stats::factanal(Y, factors = L, nstart = 4, lower = 0.05)$loadings)
  }else{
    A <- unclass(psych::fa(Y, nfactors = L, fm = "minres", rotate = "none", covar = covariance)$loadings)
  }
  A <- matrix(A, nrow = r)
  perm <- seq_len(r)
  for(i in seq_len(L)){
    idx <- which.max(abs(A[i:r, i])) + i - 1        # rows before i are already zero in column i
    new <- c(seq_len(i - 1), idx, setdiff(i:r, idx))  # move it to position i, keep the rest in order
    perm <- perm[new]
    A <- A[new, , drop = FALSE]
    A[, i] <- A[, i] / A[i, i]
    if(i < L){for(j in (i + 1):L){A[, j] <- A[, j] - A[i, j] * A[, i]}}
  }
  perm
}
