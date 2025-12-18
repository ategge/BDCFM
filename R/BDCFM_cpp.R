#' @title  Gibbs sampler of BDCFM using cpp
#' @description  It runs Basic setting and information of the dataset:
#'  number of subjects, timepoints, variables, factors and groups. Then it gets a
#'  list of hyperparameters of \eqn{\Omega}, \eqn{\sigma^2} and \eqn{mu} using k-means clustering and
#'  factor analysis. It finally gets a Gibbs sampler for common factors \eqn{X}, factor loadings \eqn{B},
#'  group mean \eqn{\mu}, group covariate \eqn{\Omega}, uniquenesses \eqn{\sigma^2}, transition probability matrix \eqn{Q},
#'  group assignment \eqn{Z} and group initial probabilities \eqn{p}.
#'
#' @param data  The dataset
#' @param S The number of subjects
#' @param times  The number of timepoints in the dataset
#' @param R The number of variables
#' @param L The number of factors
#' @param G The number of clusters
#' @param n.iter  Total number of iterations
#' @param verbose  Print the results \code{every} iteration
#' @param thin The iteration that would be saved \code{every} iteration
#' @param covariance Whether the analysis uses covariance or correlation matrix.
#' @param method Finds latent factor in the dataset using factor analysis (fa) or principal component analysis (pca)
#' @param withX Boolean valued indicator of whether to return X estimate from MCMC. Default setting is FALSE.
#'
#' @return  List of Gibbs sampler of parameters described in description
#' @export
#'
BDCFM_cpp <- function(data, S, times, R, L, G, n.iter, verbose= TRUE, thin, covariance, method, withX=F){

  if(G==1 | times==1){
    stop("Use BCFM for your data.")
  }

  # Check if the method is either "fa" or "pca" (case-insensitive)
  if (!(tolower(method) %in% c("fa", "pca"))) {
    stop("Choose a valid method")
  }

  if(length(dim(data)) > 3){
    stop("Your dataset can be 2-dimensional or have a 3rd dimension for time.")
  }

  model.attributes <- initialize.model.attributes(S = S, times = times,
                                                  R = R, L = L, G = G)

  if(tolower(method) == "fa"){
    hyp.parm <- initialize.hmm.hyp.parm(data, model.attributes, n.sigma = 2.2, n.s2.sigma = 0.1, n.tau = 1, n.s2.tau = 1, exponent.stay = 2, exponent.move = 2, init.prob.exponent=2, covariance = covariance)
  }else{
    hyp.parm <- initialize.hmm.hyp.parm.pca(data, model.attributes, n.sigma = 2.2, n.s2.sigma = 0.1, n.tau = 1, n.s2.tau = 1, exponent.stay = 2, exponent.move = 2, init.prob.exponent=2, covariance = covariance)
  }

  c.num <- n.iter/thin

  Gibbs <- BDCFMcpp_terminal(data, model.attributes, hyp.parm, n.iter, verbose = verbose, every = thin, covariance = covariance, withX = withX)

  return(Gibbs)
}
