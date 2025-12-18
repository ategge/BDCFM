#' @title Mean and standard deviation exploration of each variable
#' @description It takes the latent clusters classified by \code{BDCFM}, analyzes the mean and sd of variables in the dataset under each cluster.
#'
#' @param Gibbs  Gibbs sample from \code{BDCFM} function
#' @param data Dataset you want to use BDCFM model on.
#' @param true.mean True mean of clusters in the dataset, if available.
#' @param burnin  Number of burn-in period. If not specified, it uses the first tenths sample as burn-in.
#'
#' @importFrom tidyr "%>%" pivot_wider
#' @importFrom dplyr group_by
#' @importFrom dplyr summarise n
#' @importFrom tableone CreateTableOne
#' @return  List of variable names in the dataset, cluster across timepoints, and variable means and standard deviation under clusters
#' @export
#'
data_model_exploration <- function(Gibbs, data, true.mean, burnin=NA){

  n.iter <- dim(Gibbs$B)[1]
  if(is.na(burnin)){burnin <- round(n.iter / 10)}
  turns <- seq(burnin + 1, n.iter)
  S <- dim(Gibbs$Zit)[2]
  times <- dim(Gibbs$Zit)[3]
  R <- dim(Gibbs$B)[2]
  G <- dim(Gibbs$mu)[2]
  L <- dim(Gibbs$B)[3]

  names <- NA
  if(class(data)[1] == "data.frame"){
    if(!is.null(names(data))){names <- names(data)}else{names <- paste0("V",1:R)}
    data.matrix <- as.matrix(data)}
  else if(class(data)[1] == "matrix"){
    names <- paste0("V",1:R)
    data.matrix <- data
  }else{
    names <- paste0("V",1:R)
    data.matrix = c()
    for(tt in 1:times){
      data.matrix = rbind(data.matrix,as.matrix(data[,,tt]))
    }
  }

  data <- data.frame(data.matrix, time=rep(1:times,each=S))


  sim.Z.mode <- matrix(NA,S,times)
  # run each time for BCFM and BDCFM:
  for(s in 1:S){
    for(t in 1:times){
      sim.Z.mode[s,t] <- getmode(Gibbs$Zit[turns,s,t])
    }
  }

  analysis <- NULL
  analysis$names <- names
  analysis$group_by_time <- apply(sim.Z.mode, 2, table)

  sim.Z.mode.vec <- c()
  for(tt in 1:times){
    sim.Z.mode.vec <- c(sim.Z.mode.vec, sim.Z.mode[,tt])
  }

  clusterSizes <- as.vector(table(sim.Z.mode))
  largestCluster <- as.vector(which.max(table(sim.Z.mode)))

  # Permutation vector for label realignment
  est.means <- apply(Gibbs$mu[turns,,,drop=F], c(2,3), mean)

  dist.matrix <- as.matrix(dist(rbind(true.mean, est.means)))[(G+1):(2*G),1:G]

  permutation <- as.vector(apply(dist.matrix, 2, which.min))

  old_values <- c(1, 2, 3, 4)
  sim.Z.mode.vec <- old_values[match(sim.Z.mode.vec, permutation)]

  data$cluster <- sim.Z.mode.vec

  table1 <- tableone::CreateTableOne(names(data), strata = "cluster",data=data)
  analysis$table1<- suppressMessages(
    as.data.frame(print(table1, showAllLevels = TRUE, quote = FALSE, noSpaces = TRUE))
  )

  timepoint_totals<- data %>%
    dplyr::group_by(time, cluster) %>%
    dplyr::summarise(Count = dplyr::n(), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = cluster, values_from = Count, values_fill = 0)

  timepoint_totals <- cbind("",timepoint_totals[,-1],"" ,"")
  colnames(timepoint_totals) <- colnames(analysis$table1)
  analysis_final <- rbind(analysis$table1, timepoint_totals)

  return(analysis_final)
}
