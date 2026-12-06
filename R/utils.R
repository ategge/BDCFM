
# #' Reorder the sequence of variables
# #'
# #' @keywords internal
# #' @noRd
# #'
# variable.reorder <- function(data, S, times, R, L, G, covariance = FALSE, fa = TRUE, scale = F, permutation.out = F){
#
#   if(is.data.frame(data)){data.return <- as.matrix(data)}
#   else if(is.matrix(data)){data.return <- data
#   }else{
#     data.return = c()
#     for(tt in 1:times){
#       data.return = rbind(data.return,as.matrix(data[,,tt]))
#     }
#   }
#
#   if(scale)data.return <- apply(data.return, 2, scale)
#
#
#   if(!fa){
#
#     r <- dim(data.return)[2]
#     permutation = 1:r
#
#     if(covariance){ # covariance
#       A <- eigen(stats::cov(data.return))$vectors
#     } else{ # correlation
#       A <- eigen(stats::cor(data.return))$vectors
#     }
#
#     for(i in 1:(r-1))
#     {
#       indice = which.max(abs(A[,i]))
#       if(i == 1)
#       {
#         permutation = c(permutation[indice],permutation[-indice])
#         A = A[permutation,]
#       }else
#       {
#         permutation = c(permutation[1:(i-1)], permutation[indice], permutation[-c(1:(i-1),indice)])
#         remaining = i:r
#         rem = which(remaining == indice)
#         A[i:r,] = A[c(indice,remaining[-rem]),]
#       }
#       A[,i] = A[,i] / A[i,i]
#       for(j in (i+1):r) A[,j] = A[,j] - A[i,j] * A[,i]
#     }
#   }
#
#   if(fa){
#
#     r <- dim(data.return)[2]
#     permutation = 1:r
#
#     if(covariance){
#       A <- (psych::fa(data.return, nfactors = r, fm = "minres", rotate="none",covar=T)$loadings)
#     }else{
#       A <- (psych::fa(data.return, nfactors = r, fm = "minres", rotate="none",covar=F)$loadings)
#     }
#
#     for(i in 1:(r-1)){
#       indice = which.max(abs(A[,i]))
#       if(i == 1){
#         permutation = c(permutation[indice],permutation[-indice])
#         A = A[permutation,]
#       }else{
#         permutation = c(permutation[1:(i-1)], permutation[indice], permutation[-c(1:(i-1),indice)])
#         remaining = i:r
#         rem = which(remaining == indice)
#         A[i:r,] = A[c(indice,remaining[-rem]),]
#       }
#       A[,i] = A[,i] / A[i,i]
#       for(j in (i+1):r) A[,j] = A[,j] - A[i,j] * A[,i]
#     }
#   }
#
#   data.return <- data.return[,permutation]
#
#   data.2d <- data.return
#   data.return <- array(0, dim = c(model.attributes$S, model.attributes$R, model.attributes$times))
#   for(tt in 1:model.attributes$times){
#     data.return[,,tt] <- matrix(as.vector(t(data.2d[(model.attributes$S*(tt-1)+1):(model.attributes$S*tt),])),
#                                 nrow=model.attributes$S, byrow=TRUE)
#   }
#
#   if(permutation.out){
#     data.3d <- data.return
#     data.return <- list()
#     data.return[[1]] <- data.3d
#     data.return[[2]] <- permutation
#     names(data.return) <- c("data", "sequence")
#   }
#
#   return(data.return)
# }
#
# #' Information criterior of BDCFM that uses a combination of hidden Markov model and factor model
# #'
# #' @keywords internal
# #' @noRd
# #'
# Infc <- function(data, Gibbs, threshold=0.05, burnin = NA, covariance = FALSE){
#
#   if(length(dim(data)) > 3){
#     stop("Your dataset can be 2-dimensional or have a 3rd dimension for time.")
#   }
#
#   n.iter <- dim(Gibbs$B)[1]
#   S <- dim(Gibbs$X)[2]
#   times <- dim(Gibbs$X)[4]
#   n <- S * times
#   r <- dim(Gibbs$B)[2]
#   k <- dim(Gibbs$X)[3]
#   G <- dim(Gibbs$mu)[2]
#
#   model.attributes <- NULL
#   model.attributes$S <- S
#   model.attributes$times <- times
#   model.attributes$R <- r
#   model.attributes$L <- k
#   model.attributes$G <- G
#
#
#   data.3d <- array(NA, dim = c(model.attributes$S, model.attributes$R, model.attributes$times))
#   if(is.data.frame(data)){data<- as.matrix(data)}
#   if(is.matrix(data)){
#     for(tt in 1:model.attributes$times){
#       data.3d[,,tt] <- matrix(as.vector(t(data[(model.attributes$S*(tt-1)+1):(model.attributes$S*tt),])),
#                               nrow=model.attributes$S, byrow=TRUE)
#     }
#     data <- array(0, dim = c(model.attributes$S, model.attributes$R, model.attributes$times))
#     data <- data.3d
#   }
#
#   npars <- (r*k-sum(seq(1,k))) + G*k + (k+(G-1)*k*(k+1)/2) + r + k +  (G-1) + (G*G-G)
#
#   if(is.na(burnin)){burnin <- round(n.iter / 10)}
#   turns <- seq(burnin + 1, n.iter)
#
#   parm<-NULL
#
#   if(G > 2 & k > 1){
#     parm$init.prob <- apply(Gibbs$init.prob[turns,], 2, mean)
#     mu <- apply(Gibbs$mu[turns,,], c(2,3), mean)
#     omega <-apply(Gibbs$Omega[turns,,,],c(2,3,4), mean)
#     B <- apply(Gibbs$B[turns,,], c(2,3), mean)
#     sigma2 <- apply(Gibbs$sigma2[turns,], 2, mean)
#     parm$Q<-apply(Gibbs$Q[turns,,],c(2,3),mean)
#     parm$y.mean <- mu %*% t(B)
#     parm$y.var <- array(NA, dim = c(G,r,r))
#     for(j in 1:G){
#       parm$y.var[j,,] <- B %*% omega[j,,] %*% t(B) + diag(sigma2)
#     }
#   }else if(G == 2 & k > 1){
#     parm$init.prob <- apply(Gibbs$init.prob[turns,], 2, mean)
#     parm$Q<-apply(Gibbs$Q[turns,,],c(2,3),mean)
#     mu <- apply(Gibbs$mu[turns,,], c(2,3), mean)
#     omega <-apply(Gibbs$Omega[turns,,,],c(2,3,4), mean)
#     B <- apply(Gibbs$B[turns,,], c(2,3), mean)
#     sigma2 <- apply(Gibbs$sigma2[turns,], 2, mean)
#     parm$y.mean <- mu %*% t(B)
#     parm$y.var <- array(NA, dim = c(G,r,r))
#     for(j in 1:G){
#       parm$y.var[j,,] <- B %*% omega[j,,] %*% t(B) + diag(sigma2)
#     }
#   }else if(G == 2 & k == 1){
#     parm$init.prob <- apply(Gibbs$init.prob[turns,], 2, mean)
#     parm$Q<-apply(Gibbs$Q[turns,,],c(2,3),mean)
#     mu <- apply(Gibbs$mu[turns,,], 2, mean)
#     omega <- array(as.vector(apply(Gibbs$Omega[turns,,,],2, mean)),dim=c(G,k,k))
#     B <- cbind(apply(Gibbs$B[turns,,], 2, mean))
#     sigma2 <- apply(Gibbs$sigma2[turns,], 2, mean)
#     parm$y.mean <- mu %*% t(B)
#     parm$y.var <- array(NA, dim = c(G,r,r))
#     for(j in 1:G){
#       parm$y.var[j,,] <- omega[j,,] * B %*% t(B) + diag(sigma2)
#     }
#   }else if(G > 2 & k == 1){
#     parm$init.prob <- apply(Gibbs$init.prob[turns,], 2, mean)
#     parm$Q<-apply(Gibbs$Q[turns,,],c(2,3),mean)
#     mu <- apply(Gibbs$mu[turns,,], 2, mean)
#     omega <- array(as.vector(apply(Gibbs$Omega[turns,,,],2, mean)),dim=c(G,k,k))
#     B <- cbind(apply(Gibbs$B[turns,,], 2, mean))
#     sigma2 <- apply(Gibbs$sigma2[turns,], 2, mean)
#     parm$y.mean <- mu %*% t(B)
#     parm$y.var <- array(NA, dim = c(G,r,r))
#     for(j in 1:G){
#       parm$y.var[j,,] <- omega[j,,] * B %*% t(B) + diag(sigma2)
#     }
#   }
#   log.like<-loglik.recur.hmm(data, model.attributes, parm)
#   log.like.tot <- sum(log.like)
#
#   # check mode of Zit over n.iter
#   sim.Z.mode <- matrix(NA,model.attributes$S,model.attributes$times)
#   # run each time for BCFM and BDCFM:
#   for(s in 1:model.attributes$S){
#     for(t in 1:model.attributes$times){
#       sim.Z.mode[s,t] <- getmode(Gibbs$Zit[,s,t])
#     }
#   }
#
#   result <- NA
#
#   # Calculate proportion of each cluster
#   for(tt in 1:model.attributes$times){
#     cluster_counts <- table(sim.Z.mode[,tt])
#     cluster_proportions <- cluster_counts / model.attributes$S
#
#     if(sum(cluster_proportions >= threshold) != G) {
#       result <- Inf
#     }
#   }
#
#   if(is.na(result)){
#     result <- npars*log(n) - 2*log.like.tot
#   }
#
#   return(result)
# }

#' Get the mode of a vector
#'
#' @keywords internal
#' @noRd
getmode <- function(v){
  uniqv <- unique(v)
  uniqv[which.max(tabulate(match(v,uniqv)))]
}

#' A transformation matrix that turns a matrix satisfying Bayesian hierarchical constraint
#'
#' @keywords internal
#' @noRd
leading.one <- function(X){

  Xmat <- X
  k <- ncol(X)
  l <- 1
  # diag matrix of 1s. dim ncol(X) by ncol(X)
  Imat <- diag(ncol(X))
  Imat.list <- vector("list", length = sum(1:ncol(X)))
  for(i in 1:k){
    for(j in 1:i){
      if(j == i){Imat.list[[l]] <- Imat
      Imat.list[[l]][j,j] <- 1/Xmat[j,j]
      Xmat <- Xmat %*% Imat.list[[l]]
      l <- l + 1
      }
      if(j < i){
        Imat.list[[l]] <- Imat
        Imat.list[[l]][j,i] <- -Xmat[j,i]
        Xmat <- Xmat %*% Imat.list[[l]]
        l <- l + 1
      }
    }
  }

  result <- Imat
  for(i in 1:length(Imat.list)){result <- result %*% Imat.list[[i]]}
  return(result)
}


#' identity of Z matrix
#'
#' @keywords internal
#' @noRd
identity<-function(Z.it, g=NULL, l, i, t){
  if(t != 1){
    if(!is.null(g)){
      if(Z.it[i,t] == g & Z.it[i,t-1] == l)return(1)else{return(0)}
    }else{
      if(Z.it[i,t-1] == l)return(1)else{return(0)}}
  }else{
    # the case where t=1; then can't check for t-1
    if(!is.null(g)){
      if(Z.it[i,t] == g)return(1)else{return(0)}
    }else{return(1)}
  }
}

#' Build model attributes from the dataset
#'
#' @keywords internal
#' @noRd
initialize.model.attributes <- function(S=216,times=5,R=9,L=3,G=4){

  model.attributes = NULL

  # number of participants
  model.attributes$S = S
  # number of timepoints
  model.attributes$times = times
  # number of variables
  model.attributes$R = R
  # Number of factors
  model.attributes$L = L
  # Number of groups
  model.attributes$G = G
  # Number of regressors
  # model.attributes$n.reg = n.reg

  return(model.attributes)
}

#' Basic model parameters of initial probs, mus, Omegas, uniquenesses, factor loadings, and Qs to generate a sample dataset
#'
#' @keywords internal
#' @noRd
initialize.hmm.model.parameters <- function(model.attributes,init.prob,model.means,model.omega, model.sigmaV, model.taus=NA, model.B=NA, model.Q=NA){
  model.parm = NULL

  model.parm$init.prob = init.prob
  model.parm$model.means = model.means
  model.parm$model.omega = model.omega
  model.parm$model.sigmaV =  model.sigmaV
  model.parm$model.taus = model.taus
  model.parm$model.B = model.B
  model.parm$model.Q = model.Q

  # ?NaNs produced in the matrix. Is this supposed to happen?
  if (is.na(model.B)){

    Bsim<-matrix(0,model.attributes$R,model.attributes$L)
    for (j in 1:model.attributes$L){ Bsim[j,j]<-1 }
    for(l in 1:model.attributes$L){ # columns
      Bsim[(l+1):model.attributes$R,l] = stats::rnorm(model.attributes$R-l, 0,sqrt(model.taus[l]))
    }
    model.parm$model.B = Bsim
  }
  if(all(is.na(model.Q))){
    # estimated from the RECOVER data set
    Q <- matrix(c(0.75,0.15,0.07,0.03,
                  0.23,0.57,0.09,0.11,
                  0.26,0.13,0.47,0.14,
                  0.09,0.19,0.20,0.52), byrow = T, nrow = 4)
    Qsim <- matrix(NA, nrow = model.attributes$G, ncol=model.attributes$G)

    for(j in 1:model.attributes$G){
      Qsim[j,] <- Q[j,1:model.attributes$G]/sum(Q[j,1:model.attributes$G])
    }

    model.parm$model.Q = Qsim
  }

  return(model.parm)
}


#' Initialize hyperparmeters for BDCFM model using pca and k-means
#'
#' @keywords internal
#' @noRd
initialize.hmm.hyp.parm.pca = function(data, model.attributes,cluster.hyperparms, n.sigma = 2.2, n.s2.sigma = 0.1, n.tau = 1, n.s2.tau = 1,omega.diag.nu = 2, exponent.stay = 4, exponent.move = 0.5, init.prob.exponent=2, covariance=FALSE, diag.Psi = FALSE, vague.mu = FALSE, zero.mu = FALSE){

  threshold <- round(model.attributes$R + 0.5 - 0.5 * sqrt( 1 + 8 * model.attributes$R))
  if(model.attributes$L > threshold){
    stop(paste0(model.attributes$L, " factors are too many for ", model.attributes$R, " variables"))
  }

  # reformat data to long (2 dimensions) form instead of 3 dimension,i.e 200,20,5 to 1000,20
  # wide form
  if(is.data.frame(data)){data.matrix <- as.matrix(data)}
  else if(is.matrix(data)){data.matrix <- data
  }else{
    data.matrix = c()
    for(tt in 1:model.attributes$times){
      data.matrix = rbind(data.matrix,as.matrix(data[,,tt]))
    }
  }


  ##### --- Run PCA of data.matrix --- #####

  # eigen(cov(data.matrix))$vectors:eigen mat of 20X20 and model.attributes$L(no. of factors) is 3.
  if(covariance){ # covariance
    eigstacked <- eigen(stats::cov(data.matrix))$vectors[,1:model.attributes$L]
  } else{ # correlation
    eigstacked <- eigen(stats::cor(data.matrix))$vectors[,1:model.attributes$L]
  }

  # PC "common factors", get through covariance/correlation
  data.PCX <- data.matrix %*% eigstacked

  # create trasformation matrix
  if(model.attributes$L > 1){transM <- leading.one(eigstacked)}
  if(model.attributes$L == 1){transM <- leading.one(cbind(eigstacked))}
  # save(transM,file = "questions.RData")

  # get "common factors" corresponding to lower trapezoid factor loadings matrix
  data.PCX.transformed <- data.PCX %*% solve(t(transM))

  ##### --- Separate the common factors by assigned groups --- #####
  # kmeans clustering on the FA "common factors"

  n.iter <- 50
  kclust.assigned <- matrix(NA, nrow(data.matrix), n.iter)
  kclust.sse <- matrix(NA, nrow(data.matrix), n.iter)

  for(i in 1:n.iter){
    set.seed(round(stats::runif(1)*1000))
    # model.attributes$G: groups=4
    # centers is the number of clusters
    currentkmeans <- stats::kmeans(data.PCX.transformed, centers = model.attributes$G)
    for(j in 1:nrow(data.matrix)){
      kclust.sse[j,i] <- sum((data.PCX.transformed[j,] - currentkmeans$centers[currentkmeans$cluster[j],])^2)
    }
    kclust.assigned[,i] <- currentkmeans$cluster
  }
  # kclust.sse dim is 1000X50. kclust.dist is vector of length 50
  kclust.dist <- apply(kclust.sse, 2, sum)
  # which.min: Determines the location, i.e., index of the (first) minimum or maximum of a numeric (or logical) vector.
  # finds the cluster with min dist and chooses that col of cluster
  data.clust <- kclust.assigned[,which.min(kclust.dist)]
  # order the frequency of cluster:1,2,3,4 occurence is decreasing order
  data.clust.order = order(table(data.clust), decreasing=TRUE)
  data.clust.new = rep(NA,nrow(data.matrix))

  # c(1,2,3,4)[FALSE  TRUE FALSE FALSE]
  for(i in 1:nrow(data.matrix)){
    data.clust.new[i] = (1:model.attributes$G)[data.clust[i] == data.clust.order]
  }
  data.clust = data.clust.new

  # prior parameter estimates for the Inverse Wishart Distribution
  Omega.Psi <- array(NA,c(model.attributes$G,model.attributes$L,model.attributes$L))
  mu.m <- array(NA,c(model.attributes$G,model.attributes$L))
  mu.C <- array(NA,c(model.attributes$G,model.attributes$L,model.attributes$L))

  if(diag.Psi){
    # the omega_1 est.
    # A = LDL*
    Omega.Psi[1,,] <- stats::cov(data.PCX.transformed[data.clust == 1,])
    # lower triangular matrix
    Omega.L1 <- fastmatrix::ldl(Omega.Psi[1,,])$lower
    # diagonal matrix
    Omega.d1 <- fastmatrix::ldl(Omega.Psi[1,,])$d
    Omega.Psi[1,,] <- diag(Omega.d1)
    mu.m[1,] <- solve(Omega.L1) %*% apply(data.PCX.transformed[data.clust == 1,], 2, mean)
    mu.C[1,,] <- Omega.Psi[1,,]
    if(vague.mu){mu.C[1,,] <- mu.C[1,,] * model.attributes$S * model.attributes$times}
    for (g in 2:model.attributes$G){
      if(model.attributes$L > 1){Omega.Psi[g,,] <- diag(model.attributes$L)}
      if(model.attributes$L == 1){Omega.Psi[g,,] <- 1}
      mu.m[g,] <- apply(data.PCX.transformed[data.clust == g,], 2, mean)
      mu.C[g,,] <- Omega.Psi[g,,]
      if(vague.mu){mu.C[g,,] <- mu.C[g,,] * model.attributes$S * model.attributes$times}
    }
  }

  if(!diag.Psi){
    for (g in 1:model.attributes$G){
      if(model.attributes$L > 1){
        if(g == 1){
          Omega.Psi[1,,] <- stats::cov(data.PCX.transformed[data.clust == 1,])
          Omega.L1 <- fastmatrix::ldl(Omega.Psi[1,,])$lower
          Omega.d1 <- fastmatrix::ldl(Omega.Psi[1,,])$d
          Omega.Psi[1,,] <- diag(Omega.d1)
          mu.m[1,] <- solve(Omega.L1) %*% apply(data.PCX.transformed[data.clust == 1,], 2, mean)
          mu.C[1,,] <- Omega.Psi[1,,]
          if(vague.mu){mu.C[1,,] <- mu.C[1,,] * model.attributes$S * model.attributes$times}
        }
        if(g > 1){
          Omega.Psi[g,,] <- stats::cov(data.PCX.transformed[data.clust == g,])
          Omega.Psi[g,,] <- solve(Omega.L1) %*% Omega.Psi[g,,] %*% t(solve(Omega.L1))
          mu.m[g,] <- solve(Omega.L1) %*% apply(data.PCX.transformed[data.clust == g,], 2, mean)
          mu.C[g,,] <- Omega.Psi[g,,]
          if(vague.mu){mu.C[g,,] <- mu.C[g,,] * model.attributes$S * model.attributes$times}
        }
      }
      if(model.attributes$L == 1){
        Omega.Psi[g,,] <- stats::var(data.PCX.transformed[data.clust == g,])
        mu.m[g,] <- mean(data.PCX.transformed[data.clust==g,])
        mu.C[g,,] <- Omega.Psi[g,,]
        if(vague.mu){mu.C[g,,] <- mu.C[g,,] * model.attributes$S * model.attributes$times}
      }
    }
  }

  if(model.attributes$G > 1 & model.attributes$L > 1){
    for(g in 2:model.attributes$G){
      if(!isSymmetric(Omega.Psi[g,,])){Omega.Psi[g,,][lower.tri(Omega.Psi[g,,])] = t(Omega.Psi[g,,])[lower.tri(Omega.Psi[g,,])]}
    }
  }

  if(zero.mu){
    mu.m <- matrix(0, model.attributes$G, model.attributes$L)
  }

  data.clust<- matrix(data.clust,nrow=model.attributes$S,byrow = F)

  cluster.hyperparms <- list(Omega.Psi=Omega.Psi,mu.m=mu.m,mu.C=mu.C,data.clust=data.clust)

  hyp.parm = NULL

  hyp.parm$omega.nu = model.attributes$L + 2 # With (sort of) non-informative priors, replace Psis with diag(3)
  # Note that with this choice, the expected value of Omega exists. (Psi)
  hyp.parm$omega.diag.nu <- omega.diag.nu
  hyp.parm$n.sigma <- n.sigma
  hyp.parm$n.s2.sigma <- n.s2.sigma
  hyp.parm$n.tau <- n.tau
  hyp.parm$n.s2.tau <- n.s2.tau
  hyp.parm$omega.psi = cluster.hyperparms$Omega.Psi
  hyp.parm$mu.m = cluster.hyperparms$mu.m
  hyp.parm$mu.C = cluster.hyperparms$mu.C
  hyp.parm$data.clust = cluster.hyperparms$data.clust
  # need two types of Q.exponent
  hyp.parm$exponent.stay <- exponent.stay
  hyp.parm$exponent.move <- exponent.move
  hyp.parm$init.prob.exponent <- init.prob.exponent
  # add sigma lj for beta lj
  # hyp.parm$sigma.lj <- sigma.lj

  return(hyp.parm)
}

#'  Matrix Moore Penrose Matrix
#'
#' @keywords internal
#' @noRd
matrix.Moore.Penrose <- function(H){
  # Computes Moore Penrose generalized inverse of symmetric matrix using spectral decomposition
  if (nrow(H) == 1) {
    H.MP <- matrix(1 / H, nrow = 1, ncol = 1)
  } else{
    H.eigen = eigen(H)
    inverse.values = rep(0,nrow(H))
    inverse.values[abs(H.eigen$values) > 10^(-10)] = 1 / H.eigen$values[abs(H.eigen$values) > 10^(-10)]
    H.MP = H.eigen$vectors %*% diag(inverse.values) %*% t(H.eigen$vectors)
  }
  H.MP
}

#'  Matrix Moore Penrose Matrix square root
#'
#' @keywords internal
#' @noRd
matrix.MP.sqrt <- function(H)
{
  # Computes symmetric square root of nonnegative definite symmetric matrix using spectral decomposition

  if (nrow(H) == 1) {
    H.MP.sqrt <- matrix(1 / sqrt(H), nrow=1, ncol=1)
  }else{
    H.eigen = eigen(H)
    H.eigen.values = H.eigen$values

    inverse.values = rep(0,nrow(H))
    inverse.values[abs(H.eigen$values) > 10^(-10)] = 1/H.eigen$values[abs(H.eigen$values) > 10^(-10)]
    H.MP.sqrt = H.eigen$vectors %*% diag(sqrt(inverse.values)) %*% t(H.eigen$vectors)
  }

  H.MP.sqrt
}
# matrix.MP.sqrt <- function(H)
# {
#   # Computes symmetric square root of nonnegative definite symmetric matrix using spectral decomposition
#
#   if(nrow(H)==1) {H.MP.sqrt = matrix(sqrt(H),nrow=1,ncol=1)} else
#   {
#     H.eigen = eigen(H)
#     H.eigen.values = H.eigen$values
#
#     inverse.values = rep(0,nrow(H))
#     inverse.values[abs(H.eigen$values) > 10^(-10)] = 1/H.eigen$values[abs(H.eigen$values) > 10^(-10)]
#     H.MP.sqrt = H.eigen$vectors %*% diag(sqrt(inverse.values)) %*% t(H.eigen$vectors)
#   }
#
#   H.MP.sqrt
# }

#' Initialize hyperparmeters for BDCFM model using fa and k-means
#'
#' @keywords internal
#' @noRd
initialize.hmm.hyp.parm = function(data, model.attributes, n.sigma = 2.2, n.s2.sigma = 0.1, n.tau = 1, n.s2.tau = 1,omega.diag.nu = 2, exponent.stay = 4, exponent.move = 0.5, init.prob.exponent=2, covariance=FALSE, diag.Psi = FALSE, vague.mu = FALSE, zero.mu = FALSE){

  threshold <- round(model.attributes$R + 0.5 - 0.5 * sqrt( 1 + 8 * model.attributes$R))
  if(model.attributes$L > threshold){
    stop(paste0(model.attributes$L, " factors are too many for ", model.attributes$R, " variables"))
  }

  # if(length(dim(data)) == 3){data <- apply(data, 2, c)}
  # if(length(dim(data)) == 2){data <- as.matrix(data)}
  #
  # if(covariance){
  #   data <- variable.reorder(data, model.attributes, covariance = covariance, fa = T)
  # }else{
  #   # Check if data is approximately centered and scaled
  #   is_centered <- all(abs(colMeans(data)) < .Machine$double.eps)
  #   is_scaled <- all(abs(apply(data, 2, stats::sd) - 1) < .Machine$double.eps)
  #
  #   # Scale data if not already centered and scaled
  #   if (!is_centered || !is_scaled) {
  #     scale_status <- T
  #   }
  #   data <- variable.reorder(data, model.attributes, covariance = covariance, fa = T, scale = scale_status)
  # }

  # reformat data to long (2 dimensions) form instead of 3 dimension,i.e 200,20,5 to 1000,20
  # wide form
  if(is.data.frame(data)){data.matrix <- as.matrix(data)}
  else if(is.matrix(data)){data.matrix <- data
  }else{
    data.matrix = c()
    for(tt in 1:model.attributes$times){
      data.matrix = rbind(data.matrix,as.matrix(data[,,tt]))
    }
  }

  ##### --- Run Factor Analysis of data.matrix --- #####
  # maximizing the log likelihood using numerical optimization procedure from different starting values.

  if(covariance){ # covariance
    fa_result <- psych::fa(data.matrix, nfactors = model.attributes$L, fm="minres", rotate = "none", covar=TRUE)
  } else{ # correlation
    fa_result <- psych::fa(data.matrix, nfactors = model.attributes$L, fm="minres", rotate = "none", covar=FALSE)
  }
  eigstacked <- matrix(fa_result$loadings, ncol=model.attributes$L)


  # put error message for L > threshold. round down from threshold formula
  # Factor Analysis "common factors", get through covariance/correlation
  # data.PCX <- data.matrix %*% solve(eigstacked %*% t(eigstacked) + diag(apply(data.matrix, 2, var) * fa_result$uniquenesses)) %*% eigstacked

  # create trasformation matrix
  if(model.attributes$L > 1){transM <- leading.one(eigstacked)}
  if(model.attributes$L == 1){transM <- leading.one(cbind(eigstacked))}

  # apply structural constraint on the factor loading matrix from factanal
  B.transformed <- eigstacked %*% transM

  # 2 assumptions: FA: covariance matrix can bb' + psi PCA: no such assumption,  matrix of PCA factor loading is a lot noisier
  # factanal: 2 problem: 1. function was standardizing the data before analysis. each var centered at 0 and with var 1 and
  # this messes with our common factor estimate but not with factor loading matrix
  # therefore,  we took factor loading and applying our structural constraint
  # this also doesn't account for the fact that the means have been subtracted.
  # the line below: var is correct and mean is not 0. it also uses the uniqueness * var of data because the uniquenesses is for data with variance 1.
  # get "common factors" corresponding to lower trapezoid factor loadings matrix

  # Estimate common factors
  if(covariance){ # covariance
    uniqueness <- diag(stats::var(data.matrix)) - fa_result$communality
    # aux.matrix = solve(t(B.transformed) %*% diag(1/uniqueness) %*% B.transformed) %*% t(B.transformed) %*% diag(1/uniqueness)
    aux.matrix = matrix.Moore.Penrose(t(B.transformed) %*% diag(1/uniqueness) %*% B.transformed) %*% t(B.transformed) %*% diag(1/uniqueness)
    data.PCX.transformed = data.matrix %*% t(aux.matrix)
  } else{ # correlation
    uniqueness <- 1 - fa_result$communality
    # aux.matrix = solve(t(B.transformed) %*% diag(1/uniqueness) %*% B.transformed) %*% t(B.transformed) %*% diag(1/uniqueness)
    aux.matrix = matrix.Moore.Penrose(t(B.transformed) %*% diag(1/uniqueness) %*% B.transformed) %*% t(B.transformed) %*% diag(1/uniqueness)
    data.PCX.transformed = scale(data.matrix) %*% t(aux.matrix)
  }

  # aux.matrix = solve(t(B.transformed) %*% diag(1/fa_result$communalities) %*% B.transformed) %*% t(B.transformed) %*% diag(1/fa_result$communalities)
  # if(covariance){
  #   data.PCX.transformed = data.matrix %*% t(aux.matrix)
  # }else{
  #   data.PCX.transformed = scale(data.matrix) %*% t(aux.matrix)
  # }

  ##### --- Separate the common factors by assigned groups --- #####
  # kmeans clustering on the FA "common factors"

  n.iter <- 50
  kclust.assigned <- matrix(NA, nrow(data.matrix), n.iter)
  kclust.sse <- matrix(NA, nrow(data.matrix), n.iter)

  for(i in 1:n.iter){
    set.seed(round(stats::runif(1)*1000))
    # model.attributes$G: groups=4
    # centers is the number of clusters
    currentkmeans <- stats::kmeans(data.PCX.transformed, centers = model.attributes$G)
    for(j in 1:nrow(data.matrix)){
      kclust.sse[j,i] <- sum((data.PCX.transformed[j,] - currentkmeans$centers[currentkmeans$cluster[j],])^2)
    }
    kclust.assigned[,i] <- currentkmeans$cluster
  }
  # kclust.sse dim is 1000X50. kclust.dist is vector of length 50
  kclust.dist <- apply(kclust.sse, 2, sum)
  # which.min: Determines the location, i.e., index of the (first) minimum or maximum of a numeric (or logical) vector.
  # finds the cluster with min dist and chooses that col of cluster
  data.clust <- kclust.assigned[,which.min(kclust.dist)]
  # order the frequency of cluster:1,2,3,4 occurence is decreasing order
  data.clust.order = order(table(data.clust), decreasing=TRUE)
  data.clust.new = rep(NA,nrow(data.matrix))

  # c(1,2,3,4)[FALSE  TRUE FALSE FALSE]
  for(i in 1:nrow(data.matrix)){
    data.clust.new[i] = (1:model.attributes$G)[data.clust[i] == data.clust.order]
  }
  data.clust = data.clust.new

  # prior parameter estimates for the Inverse Wishart Distribution
  Omega.Psi <- array(NA,c(model.attributes$G,model.attributes$L,model.attributes$L))
  mu.m <- array(NA,c(model.attributes$G,model.attributes$L))
  mu.C <- array(NA,c(model.attributes$G,model.attributes$L,model.attributes$L))

  if(diag.Psi){
    # the omega_1 est.
    # A = LDL*
    Omega.Psi[1,,] <- stats::cov(data.PCX.transformed[data.clust == 1,])
    # lower triangular matrix
    Omega.L1 <- fastmatrix::ldl(Omega.Psi[1,,])$lower
    # diagonal matrix
    Omega.d1 <- fastmatrix::ldl(Omega.Psi[1,,])$d
    Omega.Psi[1,,] <- diag(Omega.d1)
    mu.m[1,] <- solve(Omega.L1) %*% apply(data.PCX.transformed[data.clust == 1,], 2, mean)
    mu.C[1,,] <- Omega.Psi[1,,]
    if(vague.mu){mu.C[1,,] <- mu.C[1,,] * model.attributes$S * model.attributes$times}
    for (g in 2:model.attributes$G){
      if(model.attributes$L > 1){Omega.Psi[g,,] <- diag(model.attributes$L)}
      if(model.attributes$L == 1){Omega.Psi[g,,] <- 1}
      mu.m[g,] <- apply(data.PCX.transformed[data.clust == g,], 2, mean)
      mu.C[g,,] <- Omega.Psi[g,,]
      if(vague.mu){mu.C[g,,] <- mu.C[g,,] * model.attributes$S * model.attributes$times}
    }
  }

  if(!diag.Psi){
    for (g in 1:model.attributes$G){
      if(model.attributes$L > 1){
        if(g == 1){
          Omega.Psi[1,,] <- stats::cov(data.PCX.transformed[data.clust == 1,])
          Omega.L1 <- fastmatrix::ldl(Omega.Psi[1,,])$lower
          Omega.d1 <- fastmatrix::ldl(Omega.Psi[1,,])$d
          Omega.Psi[1,,] <- diag(Omega.d1)
          mu.m[1,] <- solve(Omega.L1) %*% apply(data.PCX.transformed[data.clust == 1,], 2, mean)
          mu.C[1,,] <- Omega.Psi[1,,]
          if(vague.mu){mu.C[1,,] <- mu.C[1,,] * model.attributes$S * model.attributes$times}
        }
        if(g > 1){
          Omega.Psi[g,,] <- stats::cov(data.PCX.transformed[data.clust == g,])
          Omega.Psi[g,,] <- solve(Omega.L1) %*% Omega.Psi[g,,] %*% t(solve(Omega.L1))
          mu.m[g,] <- solve(Omega.L1) %*% apply(data.PCX.transformed[data.clust == g,], 2, mean)
          mu.C[g,,] <- Omega.Psi[g,,]
          if(vague.mu){mu.C[g,,] <- mu.C[g,,] * model.attributes$S * model.attributes$times}
        }
      }
      if(model.attributes$L == 1){
        Omega.Psi[g,,] <- stats::var(data.PCX.transformed[data.clust == g,])
        mu.m[g,] <- mean(data.PCX.transformed[data.clust==g,])
        mu.C[g,,] <- Omega.Psi[g,,]
        if(vague.mu){mu.C[g,,] <- mu.C[g,,] * model.attributes$S * model.attributes$times}
      }
    }
  }

  if(model.attributes$G > 1 & model.attributes$L > 1){
    for(g in 2:model.attributes$G){
      if(!isSymmetric(Omega.Psi[g,,])){Omega.Psi[g,,][lower.tri(Omega.Psi[g,,])] = t(Omega.Psi[g,,])[lower.tri(Omega.Psi[g,,])]}
    }
  }

  if(zero.mu){
    mu.m <- matrix(0, model.attributes$G, model.attributes$L)
  }

  data.clust<- matrix(data.clust,nrow=model.attributes$S,byrow = F)

  cluster.hyperparms <- list(Omega.Psi=Omega.Psi,mu.m=mu.m,mu.C=mu.C,data.clust=data.clust)

  hyp.parm = NULL

  hyp.parm$omega.nu = model.attributes$L + 2 # With (sort of) non-informative priors, replace Psis with diag(3)
  # Note that with this choice, the expected value of Omega exists. (Psi)
  hyp.parm$omega.diag.nu <- omega.diag.nu
  hyp.parm$n.sigma <- n.sigma
  hyp.parm$n.s2.sigma <- n.s2.sigma
  hyp.parm$n.tau <- n.tau
  hyp.parm$n.s2.tau <- n.s2.tau
  hyp.parm$omega.psi = cluster.hyperparms$Omega.Psi
  hyp.parm$mu.m = cluster.hyperparms$mu.m
  hyp.parm$mu.C = cluster.hyperparms$mu.C
  hyp.parm$data.clust = cluster.hyperparms$data.clust
  # need two types of Q.exponent
  hyp.parm$exponent.stay <- exponent.stay
  hyp.parm$exponent.move <- exponent.move
  hyp.parm$init.prob.exponent <- init.prob.exponent

  return(hyp.parm)
}


#' Initialize parameters to run BDCFM
#'
#' @keywords internal
#' @noRd
initialize.hmm.gibbs.bdcfm <- function(model.attributes, hyp.parm){
  # init parm with X and B matrix of 0s.


  parm <- NULL

  parm$X <- array(0,c(model.attributes$S,model.attributes$L,model.attributes$times))
  parm$B<-matrix(0,model.attributes$R,model.attributes$L)

  # init Q matrix of 0s.
  parm$Q<-matrix(0,model.attributes$G,model.attributes$G)

  # assign values to factor loading matrix.
  for(i in 1:model.attributes$L){
    parm$B[i,i] <-1
    parm$B[(i+1):model.attributes$R,i] <- stats::rnorm(model.attributes$R - i,mean = 0,sd = .1)
  }

  # assign values to Q: transition matrix
  # prob.aux11 <- stats::runif(1, 0.7, 0.8)
  for(g in 1:model.attributes$G){
    alpha <- rep(1,model.attributes$G)
    # if(g != 1){
    #   prob.aux <- stats::runif(1, 0.4, 0.6);
    #   alpha.aux <- prob.aux*sum(alpha[-1])/(1 - prob.aux)
    # }else{
    #   alpha.aux11 <- prob.aux11*sum(alpha[-1])/(1 - prob.aux11)
    # }
    # ifelse(g == 1, alpha[g] <- alpha.aux11 ,alpha[g] <- alpha.aux)
    ifelse(g == 1, alpha[g] <- 10,alpha[g] <- 5)
    parm$Q[g,] <- LaplacesDemon::rdirichlet(1,alpha)
  }

  # mu.m and omega.psi from initialize.cluster.hyperparms
  parm$mu <- hyp.parm$mu.m
  parm$omega <- hyp.parm$omega.psi # empirical Bayes procedure
  # ?why do this? first diag takes the diagonal values and second diag makes a diagonal matrix again?
  # done in case the parm omega is not a diagonal matrix?
  if(model.attributes$L > 1){
    parm$omega[1,,] <- diag(diag(parm$omega[1,,]))
  }
  # old code:
  # rep(1/4, 4)
  # parm$init.prob <- rep(1/model.attributes$G, model.attributes$G)
  probs.aux<-table(hyp.parm$data.clust)
  if (model.attributes$G>1)
  {
    aux.condition <- TRUE
    while (aux.condition)
    {
      parm$init.prob <- LaplacesDemon::rdirichlet(1,probs.aux + hyp.parm$init.prob.exponent)
      aux <- TRUE
      for (i in 2:length(parm$init.prob)) aux <- aux & (parm$init.prob[i-1] > parm$init.prob[i])
      aux.condition <- !aux
    }
  } else {parm$init.prob <- c(1)}



  # old code:
  # sample from 1:4 groups with given size and prob: parm probs(a vector of prob weights for obtaining the elements of the vector being sampled)
  # parm$Z <- matrix(sample(1:model.attributes$G,model.attributes$S*model.attributes$times,
  #                         prob=parm$probs,replace=TRUE),nrow=model.attributes$S,
  #                  ncol=model.attributes$times)

  parm$Z <- hyp.parm$data.clust
  # replicate 1s the no. of covariates times ?can this init val be anything other than 1?
  parm$sigma2 <- rep(1,model.attributes$R)
  # replicate 1s the no. of factors times
  parm$tau2 <- rep(1, model.attributes$L)

  return(parm)

}

#' Initialize arrays and matrices to store sample of parameters
#'
#' @keywords internal
#' @noRd
initialize.hmm.gibbs.results <- function(model.attributes, parm, n.iter){
  # init empty gibbs.results
  gibbs.results = NULL
  gibbs.results$B <-array(NA,c(n.iter,model.attributes$R,model.attributes$L))

  # new Q
  gibbs.results$Q <-array(NA,c(n.iter,model.attributes$G,model.attributes$G))
  # gibbs.results$beta.lj <- array(NA,c(n.iter,model.attributes$G,model.attributes$G,(model.attributes$n.reg+1)))

  gibbs.results$X <-array(NA,c(n.iter,model.attributes$S,model.attributes$L,model.attributes$times))
  gibbs.results$mu <-array(NA,c(n.iter,model.attributes$G,model.attributes$L))
  gibbs.results$Omega <- array(NA,c(n.iter,model.attributes$G,model.attributes$L,model.attributes$L))
  gibbs.results$init.prob <-matrix(NA,n.iter,model.attributes$G)
  gibbs.results$Zit <- array(NA, c(n.iter, model.attributes$S, model.attributes$times))
  gibbs.results$sigma2 <- matrix(NA, n.iter, model.attributes$R)
  gibbs.results$tau2 <- matrix(NA, n.iter, model.attributes$L)


  gibbs.results$B[1,,]<-parm$B

  # new change
  gibbs.results$Q[1,,]<-parm$Q
  # gibbs.results$beta.lj[1,,,]<-parm$beta.lj

  gibbs.results$X[1,,,]<-parm$X
  gibbs.results$mu[1,,]<-parm$mu
  gibbs.results$Omega[1,,,] <- parm$omega

  # new change
  gibbs.results$init.prob[1,]<- parm$init.prob
  # if times=1, parm Z is 1 col.

  if(model.attributes$times > 1){gibbs.results$Zit[1,,]<- parm$Z}else{
    gibbs.results$Zit[1,,1] <- as.numeric(parm$Z)
  }
  gibbs.results$sigma2[1,] <- parm$sigma2
  gibbs.results$tau2[1,] <- parm$tau2

  return(gibbs.results)

}

#' Update the current Gibbs sample to the list
#'
#' @keywords internal
#' @noRd
updated.hmm.gibbs.iteration <- function(gibbs.results, parm,g, withX=F){
  # save current values
  if(withX){
    gibbs.results$X[g,,,]<-parm$X
  }
  gibbs.results$mu[g,,]<-parm$mu
  gibbs.results$Omega[g,,,]<-parm$omega
  gibbs.results$B[g,,]<-parm$B
  # new
  # gibbs.results$beta.lj[g,,,] <- parm$beta.lj
  gibbs.results$Q[g,,]<-parm$Q

  gibbs.results$Zit[g,,]<-parm$Z

  # new
  gibbs.results$init.prob[g,]<-parm$init.prob

  gibbs.results$sigma2[g,] <- parm$sigma2
  gibbs.results$tau2[g,] <- parm$tau2

  return(gibbs.results)

}


#' Simulate a sample of initial probabilities parameter
#'
#' @keywords internal
#' @noRd
simulate.hmm.init.prob = function(model.attributes, parm, hyp.parm){
  # probs.aux<-as.numeric(table(factor(parm$Z,levels=1:model.attributes$G)))

  probs.aux<-as.numeric(table(factor(parm$Z[,1],levels=1:model.attributes$G)))

  if (model.attributes$G>1)
  {
    aux.condition <- TRUE
    while (aux.condition)
    {
      parm$init.prob <- LaplacesDemon::rdirichlet(1,probs.aux + hyp.parm$init.prob.exponent)
      aux <- TRUE
      for (i in 2:length(parm$init.prob)) aux <- aux & (parm$init.prob[i-1] > parm$init.prob[i])
      aux.condition <- !aux
    }
  } else {parm$init.prob <- c(1)}

  # parm$init.prob<-LaplacesDemon::rdirichlet(1,probs.aux + rep(hyp.parm$init.prob.exponent, model.attributes$G))
  return(parm)
}


#' Simulate sample of factor loadings, B
#'
#' @keywords internal
#' @noRd
simulate.B = function(model.attributes, parm, data){
  # Simulate b_j, j = k+1, ..., r
  XtX = matrix(0,model.attributes$L,model.attributes$L)
  XtY = matrix(0,model.attributes$L,model.attributes$R)
  for(tt in 1:model.attributes$times){
    XtX = XtX + t(parm$X[,,tt]) %*% parm$X[,,tt]
    XtY = XtY + t(parm$X[,,tt]) %*% data[,,tt]
  }

  identity.k = diag(model.attributes$L)
  # Simulate values from k + 1th row
  for(j in (model.attributes$L+1):model.attributes$R)
  {
    var.aux = solve( XtX / parm$sigma2[j] + identity.k*(1/parm$tau2))
    mean.aux = var.aux %*% XtY[,j] / parm$sigma2[j]
    chol.var.aux = chol(var.aux)
    parm$B[j,] = mean.aux + t(chol.var.aux) %*% stats::rnorm(model.attributes$L)
  }

  # Simulate values from 2nd to kth rows
  if(model.attributes$L > 1){
    for(j in 2:model.attributes$L)
    {
      XtX = matrix(0,j-1,j-1)
      XtY = matrix(0,j-1,1)
      for(tt in 1:model.attributes$times){
        XtX = XtX + t(parm$X[,1:(j-1),tt]) %*% parm$X[,1:(j-1),tt]
        XtY = XtY + t(parm$X[,1:(j-1),tt]) %*% (data[,j,tt] - parm$X[,j,tt])
      }
      var.aux = solve( XtX / parm$sigma2[j] + diag(j-1)*(1/parm$tau2[1:(j-1)]))
      mean.aux = var.aux %*% XtY / parm$sigma2[j]
      chol.var.aux = chol(var.aux)
      parm$B[j,1:(j-1)] = mean.aux + t(chol.var.aux) %*% stats::rnorm(j-1)
    }
  }


  return(parm)
}

#' Simulate sample of transition matrix, Q
#'
#' @keywords internal
#' @noRd
simulate.hmm.Q = function(model.attributes, hyp.parm, parm){
  alpha <- vector()
  for(l in 1:model.attributes$G){
    for(j in 1:model.attributes$G){
      m.lj <- 0
      for(t in 2:model.attributes$times){
        m.lj = m.lj+sum(parm$Z[,t] == j & parm$Z[,t-1] == l)
      }
      if(l == j){
        alpha[j] <- m.lj + hyp.parm$exponent.stay
      }else{
        alpha[j] <- m.lj + hyp.parm$exponent.move
      }
    }
    parm$Q[l,] <- LaplacesDemon::rdirichlet(1, alpha)
  }

  return(parm)
}

#' Simulate a sample of group assignments, Z
#'
#' @keywords internal
#' @noRd
simulate.hmm.Z = function(model.attributes, parm){

  logdx <- rep(NA, model.attributes$G)
  # simulate Zit at time t=1;
  t=1
  for(i in 1:model.attributes$S){
    # Assign group based on the density
    for(l in 1:model.attributes$G){
      if(model.attributes$L > 1){logdx[l] <- mvtnorm::dmvnorm(parm$X[i,,t],parm$mu[l,],parm$omega[l,,], log = T)}else{
        logdx[l] <- stats::dnorm(parm$X[i,,t],parm$mu[l,],sqrt(parm$omega[l,,]), log = T)}
    }
    logZit.aux <- logdx + log(parm$init.prob) + log(parm$Q[,parm$Z[i,t+1]])
    maxlogZit.aux <- max(logZit.aux)
    Zit.aux <- exp(logZit.aux-maxlogZit.aux)
    Zit.aux <- Zit.aux/sum(Zit.aux, na.rm = T)
    parm$Z[i,t] <- sample(x=seq(1,model.attributes$G),size=1,prob=Zit.aux)
  }
  for(t in 2:(model.attributes$times-1)){
    for(i in 1:model.attributes$S){
      # Assign group based on the density
      for(l in 1:model.attributes$G){
        if(model.attributes$L > 1){logdx[l] <- mvtnorm::dmvnorm(parm$X[i,,t],parm$mu[l,],parm$omega[l,,], log = T)}else{
          logdx[l] <- stats::dnorm(parm$X[i,,t],parm$mu[l,],sqrt(parm$omega[l,,]), log=T)}
      }
      logZit.aux <- logdx + log(parm$Q[parm$Z[i,t-1],]) + log(parm$Q[,parm$Z[i,t+1]])
      maxlogZit.aux <- max(logZit.aux)
      Zit.aux <- exp(logZit.aux-maxlogZit.aux)
      Zit.aux <- Zit.aux/sum(Zit.aux, na.rm = T)
      parm$Z[i,t] <- sample(x=seq(1,model.attributes$G),size=1,prob=Zit.aux)
    }
  }
  t=model.attributes$times
  for(i in 1:model.attributes$S){
    for(l in 1:model.attributes$G){
      if(model.attributes$L > 1){logdx[l] <- mvtnorm::dmvnorm(parm$X[i,,t],parm$mu[l,],parm$omega[l,,], log = T)}else{
        logdx[l] <- stats::dnorm(parm$X[i,,t],parm$mu[l,],sqrt(parm$omega[l,,]), log=T)}
    }
    logZit.aux <- logdx + log(parm$Q[parm$Z[i,t-1],])
    maxlogZit.aux <- max(logZit.aux)
    Zit.aux <- exp(logZit.aux-maxlogZit.aux)
    Zit.aux <- Zit.aux/sum(Zit.aux, na.rm = T)
    parm$Z[i,t] <- sample(x=seq(1,model.attributes$G),size=1,prob=Zit.aux)
  }
  return(parm)
}

#' Simulate sample of group mean, mu
#'
#' @keywords internal
#' @noRd
simulate.mu = function(model.attributes,hyp.parm, parm) {
  for(l in 1:model.attributes$G){
    n.assigned<-sum(parm$Z==l)
    if(n.assigned > 0){
      ind <- seq(1,model.attributes$S)[parm$Z[,1]==l]
      if(length(ind)>0){
        # len <- length(parm$X[seq(1,model.attributes$S)[parm$Z[,1]==l],,1])
        # ext.len <- len %% model.attributes$L
        # parm.X <- sample(parm$X[seq(1,model.attributes$S)[parm$Z[,1]==l],,1],(len+ext.len),replace=T)
        x.selected <- matrix(parm$X[seq(1,model.attributes$S)[parm$Z[,1]==l],,1],ncol=model.attributes$L)
      }else{
        x.selected <- c()
      }
      if(model.attributes$times > 1){
        for(tt in 2:model.attributes$times){
          ind <- seq(1,model.attributes$S)[parm$Z[,tt]==l]
          if(length(ind)>0){
            x.selected <- rbind(x.selected, matrix(parm$X[seq(1,model.attributes$S)[parm$Z[,tt]==l],,tt],ncol=model.attributes$L))
          }
        }
      }

      # update mu
      mu.solve = solve(hyp.parm$mu.C[l,,])
      omega.solve = solve(parm$omega[l,,])
      mu.C.star = solve(mu.solve + n.assigned*omega.solve)
      if(model.attributes$L > 1){
        mu.m.star = mu.C.star %*% (mu.solve%*%hyp.parm$mu.m[l,] + n.assigned*omega.solve%*%apply(x.selected,2,mean))
      }
      if(model.attributes$L == 1){
        mu.m.star = mu.C.star %*% (mu.solve%*%hyp.parm$mu.m[l,] + n.assigned*omega.solve%*%mean(x.selected))
      }
    }else{
      mu.C.star = hyp.parm$mu.C[l,,]
      mu.m.star = hyp.parm$mu.m[l,]
    }

    # parm$mu[l,] <- rmvnorm(1,mu.m.star,mu.C.star) CHANGE i made
    if(model.attributes$L>1){
      parm$mu[l,] <- mvtnorm::rmvnorm(1,mu.m.star,mu.C.star)
    }else{
      parm$mu[l,] <- stats::rnorm(1,mu.m.star,sqrt(mu.C.star))
    }

  }
  return(parm)
}

#' Simulate a sample of group covariance, Omega
#'
#' @keywords internal
#' @noRd
simulate.omega = function(model.attributes, hyp.parm, parm){

  X.matrix = apply(parm$X, 2, c)
  Z.vector = as.vector(parm$Z)
  Omegasum = array(0,c(model.attributes$G,model.attributes$L,model.attributes$L))

  # Simulate the Omega matrix for the first group. This is a diagonal matrix
  g = 1
  t.difference = t(X.matrix[Z.vector == g,]) - parm$mu[g,]
  sum.squares = apply(t.difference^2,1,sum)
  # if(l>1), and if(L=1), change the following line.
  if(model.attributes$L==1){
    parm$omega[g,,]<- 1 / stats::rgamma(model.attributes$L,
                                        shape=hyp.parm$omega.diag.nu + sum(Z.vector == g)/2,
                                        rate=hyp.parm$omega.diag.nu*hyp.parm$omega.psi[g,,] + sum.squares/2)
  }else{diag(parm$omega[g,,]) <- 1 / stats::rgamma(model.attributes$L,
                                                   shape=hyp.parm$omega.diag.nu + sum(Z.vector == g)/2,
                                                   rate=hyp.parm$omega.diag.nu*diag(hyp.parm$omega.psi[g,,]) + sum.squares/2)
  }

  # If there are 2 or more groups and more than 1 factor, simulate the Omega matrix for those groups
  if(model.attributes$G > 1 & model.attributes$L>1) for(g in 2:model.attributes$G){
    t.difference = t(X.matrix[Z.vector == g,]) - parm$mu[g,]
    Omegasum[g,,] = t.difference %*% t(t.difference)
    parm$omega[g,,] <- LaplacesDemon::rinvwishart(sum(Z.vector == g) + hyp.parm$omega.nu,
                                                  hyp.parm$omega.psi[g,,] + Omegasum[g,,])
  }
  if(model.attributes$G > 1 & model.attributes$L==1) for(g in 2:model.attributes$G){
    t.difference = t(X.matrix[Z.vector == g,]) - parm$mu[g,]
    Omegasum[g,,] = t.difference %*% t(t.difference)
    parm$omega[g,,] <- 1/stats::rgamma(model.attributes$L,
                                       shape=sum(Z.vector == g)/2 + hyp.parm$omega.nu,
                                       rate=hyp.parm$omega.nu*hyp.parm$omega.psi[g,,] + Omegasum[g,,]/2)
  }
  return(parm)
}

# simulate.omega = function(model.attributes, hyp.parm, parm){
#
#   X.matrix = apply(parm$X, 2, c)
#   Z.vector = as.vector(parm$Z)
#   Omegasum = array(0,c(model.attributes$G,model.attributes$L,model.attributes$L))
#
#   # Simulate the Omega matrix for the first group. This is a diagonal matrix
#   g = 1
#   t.difference = t(X.matrix[Z.vector == g,]) - parm$mu[g,]
#   sum.squares = apply(t.difference^2,1,sum)
#   # if(l>1), and if(L=1), change the following line.
#   if(model.attributes$L==1){
#     parm$omega[g,,]<- 1 / stats::rgamma(model.attributes$L,
#                                         shape=hyp.parm$omega.diag.nu + sum(Z.vector == g)/2,
#                                         rate=hyp.parm$omega.psi[g,,] + sum.squares/2)
#   }else{diag(parm$omega[g,,]) <- 1 / stats::rgamma(model.attributes$L,
#                                                    shape=hyp.parm$omega.diag.nu + sum(Z.vector == g)/2,
#                                                    rate=diag(hyp.parm$omega.psi[g,,]) + sum.squares/2)
#   }
#
#   # If there are 2 or more groups and more than 1 factor, simulate the Omega matrix for those groups
#   if(model.attributes$G > 1 & model.attributes$L>1) for(g in 2:model.attributes$G){
#     t.difference = t(X.matrix[Z.vector == g,]) - parm$mu[g,]
#     Omegasum[g,,] = t.difference %*% t(t.difference)
#     parm$omega[g,,] <- LaplacesDemon::rinvwishart(sum(Z.vector == g) + hyp.parm$omega.nu,
#                                                   hyp.parm$omega.psi[g,,] + Omegasum[g,,])
#   }
#   if(model.attributes$G > 1 & model.attributes$L==1) for(g in 2:model.attributes$G){
#     t.difference = t(X.matrix[Z.vector == g,]) - parm$mu[g,]
#     Omegasum[g,,] = t.difference %*% t(t.difference)
#     parm$omega[g,,] <- 1/stats::rgamma(model.attributes$L,
#                                        shape=sum(Z.vector == g)/2 + hyp.parm$omega.nu,
#                                        rate=hyp.parm$omega.psi[g,,] + Omegasum[g,,]/2)
#   }
#   return(parm)
# }

#' Simulate a sample of uniquenesses, sigma squared
#'
#' @keywords internal
#' @noRd
simulate.sigma <- function(model.attributes, hyp.parm, parm, data){
  X.matrix = apply(parm$X, 2, c)
  data.matrix = apply(data, 2, c)
  n.aux = hyp.parm$n.sigma + model.attributes$S * model.attributes$times
  difference = data.matrix - X.matrix %*% t(parm$B)
  n.s2.aux = hyp.parm$n.s2.sigma + colSums(difference^2)
  parm$sigma2 = 1 / stats::rgamma(model.attributes$R,shape=n.aux/2,rate = n.s2.aux/2)

  return(parm)
}


#' Simulate tau squared, variance of factor loadings
#'
#' @keywords internal
#' @noRd
simulate.tau <- function(model.attributes, hyp.parm, parm){
  n.aux = hyp.parm$n.tau + model.attributes$R - c(1:model.attributes$L)
  # the minus 1 is to remove the main diagonal elements that are fixed at 1
  n.s2.aux = hyp.parm$n.s2.tau + colSums(parm$B^2) - 1
  parm$tau2 = 1 / stats::rgamma(model.attributes$L,shape=n.aux/2,rate = n.s2.aux/2)
  return(parm)
}

#' Simulate a sample of common factors, X
#'
#' @keywords internal
#' @noRd
simulate.X = function(model.attributes, parm, data){

  SigmaV.inv <- diag(1/parm$sigma2)
  Omega.inv <- parm$omega
  var.aux <- parm$omega
  chol.var.aux <- parm$omega

  for(j in 1:model.attributes$G){
    Omega.inv[j,,] <- solve(parm$omega[j,,])
    var.aux[j,,] <- solve(Omega.inv[j,,] + t(parm$B) %*% SigmaV.inv %*% parm$B)
    chol.var.aux[j,,] = chol(var.aux[j,,])
  }

  for(t in 1:model.attributes$times){
    for(i in 1:model.attributes$S){
      muselect <- parm$mu[parm$Z[i,t],]
      mean.aux = var.aux[parm$Z[i,t],,] %*% (t(parm$B) %*% SigmaV.inv%*% data[i,,t] + Omega.inv[parm$Z[i,t],,]%*%muselect)
      parm$X[i,,t] = mean.aux + t(chol.var.aux[parm$Z[i,t],,]) %*% stats::rnorm(model.attributes$L)
    }
  }
  return (parm)
}

#' Gibbs sampler of BDCFM using cpp
#'
#' @useDynLib BDCFM, .registration = TRUE
#' @importFrom Rcpp evalCpp
#'
#' @keywords internal
#' @noRd
BDCFMcpp_terminal <- function(data, model.attributes, hyp.parm, n.iter, verbose=FALSE, every=1, covariance = FALSE, withX=F){

  n.save <- floor(n.iter / every)

  data.3d <- array(NA, dim = c(model.attributes$S, model.attributes$R, model.attributes$times))
  if(is.data.frame(data)){data<- as.matrix(data)}
  if(is.matrix(data)){
    for(tt in 1:model.attributes$times){
      data.3d[,,tt] <- matrix(as.vector(t(data[(model.attributes$S*(tt-1)+1):(model.attributes$S*tt),])),
                              nrow=model.attributes$S, byrow=TRUE)
    }
    data <- array(0, dim = c(model.attributes$S, model.attributes$R, model.attributes$times))
    data <- data.3d
  }

  parm <- NULL
  parm$X <- array(0,c(model.attributes$S,model.attributes$L,model.attributes$times))
  parm$B<-matrix(0,model.attributes$R,model.attributes$L)

  for(i in 1:model.attributes$L){
    parm$B[i,i] <-1
    parm$B[(i+1):model.attributes$R,i] <- stats::rnorm(model.attributes$R - i,mean = 0,sd = .1)
  }
  parm$mu <- hyp.parm$mu.m
  parm$omega <- hyp.parm$omega.psi # empirical Bayes procedure
  if(model.attributes$L > 1){
    parm$omega[1,,] <- diag(diag(parm$omega[1,,]))
  }
  parm$init.prob <- sort(LaplacesDemon::rdirichlet(1, rep(1,model.attributes$G)), decreasing = TRUE)
  parm$Z <- hyp.parm$data.clust
  parm$sigma2 <- rep(1,model.attributes$R)
  parm$tau <- rep(1, model.attributes$L)

  parm$Q<-matrix(0,model.attributes$G,model.attributes$G)
  for(g in 1:model.attributes$G){
    alpha <- rep(1,model.attributes$G)
    ifelse(g == 1, alpha[g] <- 10,alpha[g] <- 5)
    parm$Q[g,] <- LaplacesDemon::rdirichlet(1,alpha)
  }

  if(withX){
    X.Gibbs <- array(NA, c(n.save, model.attributes$S, model.attributes$L, model.attributes$times))
  }
  B.Gibbs <- array(NA, c(n.save, model.attributes$R, model.attributes$L))
  mu.Gibbs <- array(NA, c(n.save, model.attributes$G, model.attributes$L))
  Omega.Gibbs <- array(NA, c(n.save, model.attributes$G, model.attributes$L, model.attributes$L))
  probs.Gibbs <- matrix(NA, n.save, model.attributes$G)
  Z.Gibbs <- array(NA, c(n.save, model.attributes$S, model.attributes$times))
  sigma2.Gibbs <- matrix(NA, n.save, model.attributes$R)
  tau.Gibbs <- matrix(NA, n.save, model.attributes$L)
  Q.Gibbs <- array(NA, c(n.save, model.attributes$G, model.attributes$G))

  g.save <- 1

  for(g in 2:n.iter){
    parm$X <- simulate_X(model.attributes, parm, data)
    parm$mu <- simulate_mu(model.attributes,hyp.parm, parm)
    parm$omega <-  simulate_omega(model.attributes, hyp.parm, parm)
    parm$B <- simulate_B(model.attributes, parm, data)
    parm$sigma2 <- simulate_sigma(model.attributes, hyp.parm, parm, data)
    parm$tau <- simulate_tau(model.attributes, hyp.parm, parm)
    parm$Q = simulate_hmm_Q(model.attributes, hyp.parm, parm)
    if(model.attributes$G > 1){
      parm$Z <- simulate_hmm_Z(model.attributes, parm)
      parm$init.prob <- simulate_hmm_init_prob(model.attributes, parm, hyp.parm)
    }

    if(every == 1 & g.save == 1){
      if(withX){
        X.Gibbs[g.save,,,] <- parm$X
      }
      B.Gibbs[g.save,,] <- parm$B
      mu.Gibbs[g.save,,] <- parm$mu
      Omega.Gibbs[g.save,,,] <- parm$omega
      probs.Gibbs[g.save,] <- parm$init.prob
      Z.Gibbs[g.save,,] <- parm$Z
      sigma2.Gibbs[g.save,] <- parm$sigma2
      tau.Gibbs[g.save,] <- parm$tau
      Q.Gibbs[g.save,,] <- parm$Q
      g.save <- g.save + 1
    }
    if(g %% every == 0){
      if(withX){
        X.Gibbs[g.save,,,] <- parm$X
      }
      B.Gibbs[g.save,,] <- parm$B
      mu.Gibbs[g.save,,] <- parm$mu
      Omega.Gibbs[g.save,,,] <- parm$omega
      probs.Gibbs[g.save,] <- parm$init.prob
      Z.Gibbs[g.save,,] <- parm$Z
      sigma2.Gibbs[g.save,] <- parm$sigma2
      tau.Gibbs[g.save,] <- parm$tau
      Q.Gibbs[g.save,,] <- parm$Q
      g.save <- g.save + 1
    }
    if(verbose){
      if (g %% max(1, round(n.iter / 20)) == 0){   # every 5%
        cat(sprintf("[%s] G = %d, L = %d: iteration %d of %d\n", format(Sys.time(), "%H:%M"),
                    model.attributes$G, model.attributes$L, g, n.iter))
      }
    }
  }

  if(model.attributes$G == 1){
    Z.Gibbs <- array(1, c(n.save, model.attributes$S, model.attributes$times))
    probs.Gibbs <- matrix(1, n.save, 1)
  }

  if(withX){
    all.Gibbs <- list(X.Gibbs, mu.Gibbs, Omega.Gibbs, B.Gibbs, sigma2.Gibbs, tau.Gibbs, Q.Gibbs, Z.Gibbs, probs.Gibbs)
    names(all.Gibbs) <- c("X", "mu", "Omega", "B", "sigma2", "tau", "Q", "Zit", "init.prob")
  }else{
    all.Gibbs <- list(mu.Gibbs, Omega.Gibbs, B.Gibbs, sigma2.Gibbs, tau.Gibbs, Q.Gibbs, Z.Gibbs, probs.Gibbs)
    names(all.Gibbs) <- c("mu", "Omega", "B", "sigma2", "tau", "Q", "Zit", "init.prob")
  }
  return(all.Gibbs)
}

#' Internal Gibbs sampler of BDCFM using R
#'
#' @keywords internals
#' @noRd
BDCFMR_terminal <- function(data, model.attributes, hyp.parm, n.iter, verbose=FALSE, every=1, covariance = FALSE, withX=F){

  # if(length(dim(data.temp)) == 3){data.temp <- apply(data.temp, 2, c)}
  # if(length(dim(data.temp)) == 2){data.temp <- as.matrix(data.temp)}
  #
  # if(covariance){
  #   if(tolower(method) == "fa"){
  #     data <- variable.reorder(data.temp, model.attributes, covariance = covariance, fa = T)
  #   }else{
  #     data <- variable.reorder(data.temp, model.attributes, covariance = covariance, fa = F)
  #   }
  # }else{
  #
  #   # Check if data is approximately centered and scaled
  #   is_centered <- all(abs(colMeans(data.temp)) < .Machine$double.eps)
  #   is_scaled <- all(abs(apply(data.temp, 2, stats::sd) - 1) < .Machine$double.eps)
  #
  #   # Scale data if not already centered and scaled
  #   if (!is_centered || !is_scaled) {
  #     scale_status <- T
  #   }
  #
  #   if(tolower(method) == "fa"){
  #     data <- variable.reorder(data.temp, model.attributes, covariance = covariance, fa = T, scale = scale_status)
  #   }else{
  #     data <- variable.reorder(data.temp, model.attributes, covariance = covariance, fa = F, scale = scale_status)
  #   }
  # }
  data.3d <- array(NA, dim = c(model.attributes$S, model.attributes$R, model.attributes$times))
  if(is.data.frame(data)){data<- as.matrix(data)}
  if(is.matrix(data)){
    for(tt in 1:model.attributes$times){
      data.3d[,,tt] <- matrix(as.vector(t(data[(model.attributes$S*(tt-1)+1):(model.attributes$S*tt),])),
                              nrow=model.attributes$S, byrow=TRUE)
    }
    data <- array(0, dim = c(model.attributes$S, model.attributes$R, model.attributes$times))
    data <- data.3d
  }

  parm = initialize.hmm.gibbs.bdcfm(model.attributes, hyp.parm)
  n.save <- floor(n.iter / every)
  gibbs.results = initialize.hmm.gibbs.results(model.attributes, parm, n.save)

  g.save <- 1
  if(every == 1){
    gibbs.results = updated.hmm.gibbs.iteration(gibbs.results, parm, 1, withX)
    g.save <- g.save + 1
  }

  for(g in 2:n.iter){
    ##### simulate Xs
    parm = simulate.X(model.attributes, parm, data)
    ##### Simulate mu's ####
    parm = simulate.mu(model.attributes,hyp.parm, parm)
    ##### Simulate Omega's #####
    parm = simulate.omega(model.attributes, hyp.parm, parm)
    ##### Simulate B  #####
    parm = simulate.B(model.attributes, parm, data)
    ##### Simulate sigma2's #####
    parm = simulate.sigma(model.attributes,hyp.parm, parm, data)
    ##### Simulate tau's #####
    parm = simulate.tau(model.attributes, hyp.parm, parm)
    ##### Simulate Q  #####
    parm = simulate.hmm.Q(model.attributes, hyp.parm, parm)
    ##### Simulate Zit's and mixture probabilities #####
    if(model.attributes$G > 1){
      parm = simulate.hmm.Z(model.attributes, parm)
      ##### Simulate initial probabilities #####
      parm = simulate.hmm.init.prob(model.attributes,parm, hyp.parm)
    }

    if(g %% every == 0){
      gibbs.results = updated.hmm.gibbs.iteration(gibbs.results, parm, g.save, withX)
      g.save <- g.save + 1
      if(verbose){
        cat("Done G = ", model.attributes$G, ", K = ", model.attributes$L, ", ",g,"th step\n")
      }}
  }
  return(gibbs.results)
}


# Stable log(sum(exp(x))): avoids underflow to -Inf when every term is very negative.
log_sum_exp <- function(x){ m <- max(x); if(!is.finite(m)) return(m); m + log(sum(exp(x - m))) }

#' Recursive log-likelihood of hidden Markov model
#'
#' @keywords internal
loglik.recur.hmm<-function(data, model.attributes, parm){

  # need loglstar.it instead? lstar.it value too small.
  logl.itj<-array(0,dim = c(model.attributes$S, model.attributes$times, model.attributes$G))
  # lstar.it <- matrix(NA,nrow=model.attributes$S, ncol=model.attributes$times)
  loglstar.it <- matrix(NA,nrow=model.attributes$S, ncol=model.attributes$times)
  # pi.itj<- array(0,dim = c(model.attributes$S, model.attributes$times, model.attributes$G))
  if(model.attributes$R>1){
    for(i in 1:model.attributes$S){
      for(j in 1:model.attributes$G){
        logl.itj[i,1,j] <- mvtnorm::dmvnorm(t(data[i,,1]),parm$y.mean[j,],parm$y.var[j,,],log=T)+log(parm$init.prob[j])
      }

      # Try 2
      # log version
      loglstar.it[i,1]<-log_sum_exp(logl.itj[i,1,])
      # pi.itj[i,1,]<-exp(logl.itj[i,1,]-loglstar.it[i,1])

      # REAL CODE: problem lstar.it too small. almost 0.
      # M.it <- max(logl.itj[i,1,])
      # lstar.it[i,1] <- sum(exp(logl.itj[i,1,]-M.it))
      # pi.itj[i,1,] <- exp(logl.itj[i,1,]-M.it)/lstar.it[i,1]
    }
    if(model.attributes$times>1){
      for(tt in 2:model.attributes$times){
        for(i in 1:model.attributes$S){
          for(j in 1:model.attributes$G){
            # calculate part of equation first to simplify.
            A<-log_sum_exp(logl.itj[i,tt-1,]+log(parm$Q[,j]))
            # for(l in 1:model.attributes$G){
            # sum over l.
            logl.itj[i,tt,j] <- A + mvtnorm::dmvnorm(t(data[i,,tt]),parm$y.mean[j,],parm$y.var[j,,],log = T)
            # }
          }

          # try 2
          # log version
          M.it<-max(logl.itj[i,tt,]-loglstar.it[i,tt-1])
          A2<-log(sum(exp(logl.itj[i,tt,]-loglstar.it[i,tt-1]-M.it)))
          loglstar.it[i,tt]<-loglstar.it[i,tt-1]+M.it+A2
          # pi.itj[i,t,]<-exp(logl.itj[i,t,]-loglstar.it[i,t])

          # REAL CODE: problem lstar.it too small. almost 0.
          # M.it <- max(logl.itj[i,t,])
          # lstar.it[i,t] <- sum(exp(logl.itj[i,t,]-M.it))
          # pi.itj[i,t,] <- exp(logl.itj[i,t,]-M.it)/lstar.it[i,t]
        }
      }
    }
  }else{
    for(i in 1:model.attributes$S){
      for(j in 1:model.attributes$G){
        logl.itj[i,1,j] <- stats::dnorm(data[i,,1],parm$y.mean[j,],sqrt(parm$y.var[j,,]),log = T)+log(parm$init.prob[j])
      }
      # Try 2
      # log version
      loglstar.it[i,1]<-log(sum(exp(logl.itj[i,1,])))
      pi.itj[i,1,]<-exp(logl.itj[i,1,]-loglstar.it[i,1])

      # M.it <- max(logl.itj[i,1,])
      # lstar.it[i,1] <- sum(exp(logl.itj[i,1,]-M.it))
      # pi.itj[i,1,] <- exp(logl.itj[i,1,]-M.it)/lstar.it[i,1]
    }
    if(times>1){
      for(tt in 2:model.attributes$times){
        for(i in 1:model.attributes$S){
          for(j in 1:model.attributes$G){
            A<-log(sum(exp(logl.itj[i,tt-1,]+log(parm$Q[,j]))))
            # for(l in 1:model.attributes$G){
            # logl.itj[i,t,j] <- logl.itj[i,t,j] + logl.itj[i,t-1,l]*log(parm$Q[l,j])+dnorm(data[i,,t],parm$y.mean[j,],sqrt(parm$y.var[j,,]),log = T)
            # }
            logl.itj[i,tt,j] <- A + stats::dnorm(data[i,,tt],parm$y.mean[j,],parm$y.var[j,,],log = T)
          }
          # try 2
          # log version
          M.it<-max(logl.itj[i,tt,]-loglstar.it[i,tt-1])
          A2<-log(sum(exp(logl.itj[i,tt,]-loglstar.it[i,tt-1]-M.it)))
          loglstar.it[i,tt]<-loglstar.it[i,tt-1]+M.it+A2
          pi.itj[i,tt,]<-exp(logl.itj[i,tt,]-loglstar.it[i,tt])

          # M.it <- max(logl.itj[i,t,])
          # lstar.it[i,t] <- sum(exp(logl.itj[i,t,]-M.it))
          # pi.itj[i,t,] <- exp(logl.itj[i,t,]-M.it)/(lstar.it[i,t])
        }
      }
    }
  }
  # change this when switching between loglstar.it vs lstar.it

  return(loglstar.it=loglstar.it[,model.attributes$times])
}


