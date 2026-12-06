#' @title Information criterior of BDCFM that uses a combination of hidden Markov model and factor model
#' @description It uses recursive log-likelihood of a hidden Markov model to calculate the information criterior for BDCFM.
#'
#' @param data Dataset you want to use BDCFM model on.
#' @param Gibbs  Gibbs sample from \code{BDCFM} function
#' @param threshold  The minimum share of subjects each cluster needs at every timepoint (default 0.05).
#'  Set to 0 to skip this check and always return the finite IC.
#' @param burnin  Number of burn-in period. If not specified, it uses the first tenths sample as burn-in.
#' @param covariance Whether the analysis uses covariance or correlation matrix. Keep it consistent with what was use for \code{BDCFM}.
#' param method Finds latent factor in the dataset using factor analysis (fa) or principal component analysis (pca)
#'
#' @return  Information criterion of the model
#' @export
#'
Infc <- function(data, Gibbs, threshold=0.05, burnin = NA, covariance = FALSE){

  # # Check if the method is either "fa" or "pca" (case-insensitive)
  # if (!(tolower(method) %in% c("fa", "pca"))) {
  #   stop("Choose a valid method")
  # }

  if(length(dim(data)) > 3){
    stop("Your dataset can be 2-dimensional or have a 3rd dimension for time.")
  }

  n.iter <- dim(Gibbs$B)[1]
  S <- dim(Gibbs$Zit)[2]
  times <- dim(Gibbs$Zit)[3]
  n <- S * times
  r <- dim(Gibbs$B)[2]
  k <- dim(Gibbs$B)[3]
  G <- dim(Gibbs$mu)[2]

  model.attributes <- NULL
  model.attributes$S <- S
  model.attributes$times <- times
  model.attributes$R <- r
  model.attributes$L <- k
  model.attributes$G <- G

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

  npars <- (r*k-sum(seq(1,k))) + G*k + (k+(G-1)*k*(k+1)/2) + r + (G-1) + (G*G-G)
  # npars <- (r*k-sum(seq(1,k))) + G*k + (k+(G-1)*k*(k+1)/2) + r +  (G-1) + (G*G-G)

  # if(is.null(Gibbs$tau2)){Gibbs$tau2 <- Gibbs$tau}


  if(is.na(burnin)){burnin <- round(n.iter / 10)}
  # if(length(dim(data.row)) == 3){data.row <- apply(data.row, 2, c)}
  turns <- seq(burnin + 1, n.iter)

  parm<-NULL

  if(G > 2 & k > 1){
    parm$init.prob <- apply(Gibbs$init.prob[turns,], 2, mean)
    mu <- apply(Gibbs$mu[turns,,], c(2,3), mean)
    omega <-apply(Gibbs$Omega[turns,,,],c(2,3,4), mean)
    B <- apply(Gibbs$B[turns,,], c(2,3), mean)
    sigma2 <- apply(Gibbs$sigma2[turns,], 2, mean)
    # parm$tau2 <- apply(Gibbs$tau2[turns,], 2, mean)
    parm$Q<-apply(Gibbs$Q[turns,,],c(2,3),mean)
    parm$y.mean <- mu %*% t(B)
    parm$y.var <- array(NA, dim = c(G,r,r))
    for(j in 1:G){
      parm$y.var[j,,] <- B %*% omega[j,,] %*% t(B) + diag(sigma2)
    }
  }else if(G == 2 & k > 1){
    parm$init.prob <- apply(Gibbs$init.prob[turns,], 2, mean)
    parm$Q<-apply(Gibbs$Q[turns,,],c(2,3),mean)
    mu <- apply(Gibbs$mu[turns,,], c(2,3), mean)
    omega <-apply(Gibbs$Omega[turns,,,],c(2,3,4), mean)
    B <- apply(Gibbs$B[turns,,], c(2,3), mean)
    sigma2 <- apply(Gibbs$sigma2[turns,], 2, mean)
    # parm$tau2 <- apply(Gibbs$tau2[turns,], 2, mean)
    parm$y.mean <- mu %*% t(B)
    parm$y.var <- array(NA, dim = c(G,r,r))
    for(j in 1:G){
      parm$y.var[j,,] <- B %*% omega[j,,] %*% t(B) + diag(sigma2)
    }
  }else if(G == 2 & k == 1){
    parm$init.prob <- apply(Gibbs$init.prob[turns,], 2, mean)
    parm$Q<-apply(Gibbs$Q[turns,,],c(2,3),mean)
    mu <- apply(Gibbs$mu[turns,,], 2, mean)
    omega <- array(as.vector(apply(Gibbs$Omega[turns,,,],2, mean)),dim=c(G,k,k))
    B <- cbind(apply(Gibbs$B[turns,,], 2, mean))
    sigma2 <- apply(Gibbs$sigma2[turns,], 2, mean)
    # parm$tau2 <- as.matrix(mean(Gibbs$tau2[turns,]))
    parm$y.mean <- mu %*% t(B)
    parm$y.var <- array(NA, dim = c(G,r,r))
    for(j in 1:G){
      parm$y.var[j,,] <- omega[j,,] * B %*% t(B) + diag(sigma2)
    }
  }else if(G > 2 & k == 1){
    parm$init.prob <- apply(Gibbs$init.prob[turns,], 2, mean)
    parm$Q<-apply(Gibbs$Q[turns,,],c(2,3),mean)
    mu <- apply(Gibbs$mu[turns,,], 2, mean)
    omega <- array(as.vector(apply(Gibbs$Omega[turns,,,],2, mean)),dim=c(G,k,k))
    B <- cbind(apply(Gibbs$B[turns,,], 2, mean))
    sigma2 <- apply(Gibbs$sigma2[turns,], 2, mean)
    # parm$tau2 <- as.matrix(mean(Gibbs$tau2[turns,]))
    parm$y.mean <- mu %*% t(B)
    parm$y.var <- array(NA, dim = c(G,r,r))
    for(j in 1:G){
      parm$y.var[j,,] <- omega[j,,] * B %*% t(B) + diag(sigma2)
    }
  }
  log.like<-loglik.recur.hmm(data, model.attributes, parm)
  log.like.tot <- sum(log.like)
  # log.like.tot<-sum(log(rowSums(exp(log.like))))

  # check mode of Zit over n.iter
  sim.Z.mode <- matrix(NA,model.attributes$S,model.attributes$times)
  # run each time for BCFM and BDCFM:
  for(s in 1:model.attributes$S){
    for(t in 1:model.attributes$times){
      sim.Z.mode[s,t] <- getmode(Gibbs$Zit[,s,t])
    }
  }

  # Flatten Zit matrix to a vector of cluster assignments
  # Z.mode.vec <- as.vector(sim.Z.mode)

  result <- NA

  # Size gate: Inf if any subgroup holds less than `threshold` of subjects at any timepoint.
  # threshold = 0 turns the gate off. Empty subgroups now count as 0 instead of being skipped.
  if(threshold > 0){
    for(tt in 1:model.attributes$times){
      cluster_counts <- table(factor(sim.Z.mode[,tt], levels = 1:G))
      cluster_proportions <- cluster_counts / model.attributes$S

      if(sum(cluster_proportions >= threshold) != G) {
        result <- Inf
      }
    }
  }

  if(is.na(result)){
    # log.like.tot<-sum(rowSums(log.like))
    result <- npars*log(n) - 2*log.like.tot
  }

  return(result)
}



