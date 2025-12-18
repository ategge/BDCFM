#' @title Finds the relabeling of cluster assignment
#' @description It takes the latent clusters classified by \code{BDCFM}, and relabels the cluster to closely match the true value.
#'
#' @param Gibbs  Gibbs sample from \code{BDCFM} function
#' @param true.mean True mean of clusters in the dataset, if available.
#' @param burnin Number of burn-in period. If not specified, it uses the first tenths sample as burn-in.
#'
#' @return  relabeling of cluster assignment
#' @export
#'
label_swap <- function(Gibbs, true.mean, burnin = NA) {

  if(dim(Gibbs$mu)[1] == 1){

    G <- dim(Gibbs$Q)[1]
    L <- dim(Gibbs$B)[2]
    S <- dim(Gibbs$Zit)[1]
    times <- dim(Gibbs$Zit)[2]

    sim.Z.mode <- Gibbs$Zit

    clusterSizes <- as.vector(table(sim.Z.mode))
    largestCluster <- as.vector(which.max(table(sim.Z.mode)))
    cat("The largest cluster is Cluster", largestCluster, "with", clusterSizes[largestCluster], "elements.\n")

    # Permutation vector for label realignment
    est.means <- Gibbs$mu

    dist.matrix <- as.matrix(stats::dist(rbind(true.mean, est.means)))[(G+1):(2*G),1:G]

    permutation <- as.vector(apply(dist.matrix, 2, which.min))
  }else{

    if(is.na(burnin)){burnin <- round(dim(Gibbs$B)[1] / 10)}

    G <- dim(Gibbs$Q)[2]
    L <- dim(Gibbs$B)[3]
    S <- dim(Gibbs$Zit)[2]
    times <- dim(Gibbs$Zit)[3]
    n.iter <- dim(Gibbs$B)[1]

    turns <- seq(burnin + 1, n.iter)

    sim.Z.mode <- matrix(NA,S,times)
    # run each time for BCFM and BDCFM:
    for(s in 1:S){
      for(t in 1:times){
        sim.Z.mode[s,t] <- getmode(Gibbs$Zit[turns,s,t])
      }
    }
    clusterSizes <- as.vector(table(sim.Z.mode))
    largestCluster <- as.vector(which.max(table(sim.Z.mode)))
    cat("The largest cluster is Cluster", largestCluster, "with", clusterSizes[largestCluster], "elements.\n")

    # Permutation vector for label realignment
    est.means <- as.matrix(apply(Gibbs$mu[turns,,], c(2,3), mean))
    # permutation <- max.col(t(confusionMatrix), ties.method = "first")
    true.mean <- as.matrix(true.mean)

    dist.matrix <- as.matrix(stats::dist(rbind(true.mean, est.means)))[(G+1):(2*G),1:G]

    permutation <- as.vector(apply(dist.matrix, 2, which.min))
  }

  return(permutation)
}
