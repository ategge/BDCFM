#' @title  A heatmap of group assignments, Z using ggplot2
#' @description A heatmap of group assignments, Z using ggplot2. It first sorts by the largest group with the most assigned.
#'
#' @param Gibbs  Gibbs sample from \code{BDCFM} function
#' @param true.val  Table of true group assignments, if applicable
#' @param burnin  Number of burn-in period. If not specified, it uses the first tenths sample as burn-in.
#' @param permutation relabeling of cluster assignment
#' @param print.prop returns coverage proportion as a list with plots
#' @param add.legend Add legend to the plot or not.
#' @param add.fig  Boolean value to indicate if pdf of the plot should be generated or not. add.fig is FALSE by default.
#'
#' @importFrom grDevices dev.off pdf rgb
#' @importFrom ggplot2 element_text
#'
#' @return  credible interval of transition matrix Q
#' @export
ggplot_Q.CI <- function(Gibbs, true.val=NA, burnin = NA, permutation=NA, print.prop = F, add.legend = FALSE, add.fig = FALSE){

  n.iter <- dim(Gibbs$Q)[1]
  G <- dim(Gibbs$Q)[2]
  S <- dim(Gibbs$Zit)[2]
  k <- dim(Gibbs$B)[3]
  times <- dim(Gibbs$Zit)[3]

  if(is.na(burnin)[1]){burnin <- round(n.iter / 10)}

  jamacol <- c("#374E55FF", "#DF8F44FF", "#00A1D5FF", "#B24745FF", "#79AF97FF", "#6A6599FF", "#80796BFF")
  if(any(is.na(permutation))){permutation <- 1:G}
  turns <- seq(burnin + 1, n.iter)

  # Posterior means
  postmean <- vector(mode = "numeric", length = G*(G))
  # lb of credible interval of 95%
  cilower <- vector(mode = "numeric", length = G*(G))
  # ub of credible interval of 95%
  ciupper <- vector(mode = "numeric", length = G*(G))
  names <- vector(mode="character", length = G*(G))

  sim.Q <- Gibbs$Q[turns,permutation,permutation]
  trueval <- rep(NA, length = G*G)

  if(!is.na(true.val[1])){
    group <- paste("Cluster")
  }else{
    group <- paste("Subgroup")
  }

  i <- 1
  for(l in 1:G){
    for(j in 1:(G)){
      postmean[i] <- mean(sim.Q[,l,j])
      cilower[i] <- quantile(sim.Q[,l,j], 0.025)
      ciupper[i] <- quantile(sim.Q[,l,j], 0.975)
      names[i] <- paste(as.character(l),as.character(j))
      if(any(!is.na(true.val))){trueval[i] <- true.val[l,j]}
      i <- i+1
    }
  }

  df <- data.frame(lj=names, true=trueval, postmean=postmean, lb=cilower, ub=ciupper)

  # Convert category to a factor for proper ordering on the plot
  df$lj <- factor(df$lj, levels = unique(df$lj))
  # Create a new variable to indicate if the true value is within the error bars

  if(any(!is.na(true.val))){
    tot <- (G*(G))
    df$error_contains_true <- ifelse(df$lb < df$true & df$ub > df$true, TRUE, FALSE)

    # Calculate position for asterisks
    df$asterisk_position <- ifelse(!df$error_contains_true, df$ub + 0.05 * (df$ub - df$lb), NA)


    # Create the plot
    p <- ggplot2::ggplot(df, aes(x = lj, y = postmean)) +
      ggplot2::geom_point(size = 1) +
      ggplot2::geom_point(aes(y = true), shape = 17, color = 'blue', size = 3, alpha = 0.5) +
      ggplot2::geom_errorbar(aes(ymin = lb, ymax = ub), width = 0.2) +
      ggplot2::geom_text(data = subset(df, !is.na(asterisk_position)), aes(y = asterisk_position), label = "*", vjust = -0.01, color = "red") +
      ggplot2::labs(x = group, y = paste0(group," transition probability")) +
      ggplot2::theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 16),
                     axis.title.x = element_text(size = 18),
                     axis.text.y = element_text(size = 16),
                     axis.title.y = element_text(size = 18))

    # Add the legend if `add.legend` is TRUE
    if(add.legend){
      p <- p +
        ggplot2::scale_color_manual(name = "", values = c(postmean = 'black', true = 'blue'),
                                    labels = c("posterior mean", "true value"))
    } else {
      p <- p + ggplot2::theme(legend.position = "none")
    }

    if(add.fig){
      grDevices::pdf(paste0("Q_CI_g",G,"l",k,"s",S,"times",times,".pdf"))
      print(p)
      grDevices::dev.off()
    }

    if(print.prop){
      return(list(plots=p, error_fails_true=(tot-sum(df$error_contains_true))))
    }else{
      return(p)
    }

  }else{
    # Create the plot
    p <- ggplot2::ggplot(df, aes(x = lj, y = postmean)) +
      ggplot2::geom_point(size = 1) +
      ggplot2::geom_errorbar(aes(ymin = lb, ymax = ub), width = 0.2) +
      ggplot2::labs(x = group, y = paste0(group," transition probability")) +
      ggplot2::theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 16),
                     axis.title.x = element_text(size = 18),
                     axis.text.y = element_text(size = 16),
                     axis.title.y = element_text(size = 18))


    # Add the legend if `add.legend` is TRUE
    if(add.legend){
      p <- p +
        ggplot2::scale_color_manual(name = "", values = c(postmean = 'black'),
                                    labels = c("posterior mean"))
    } else{
      p <- p + ggplot2::theme(legend.position = "none")
    }

    if(add.fig){
      # grDevices::pdf(paste0("Q_CI_g",G,"l",k,"s",S,"times",times,".pdf"))
      # print(p)
      # grDevices::dev.off()
      ggplot2::ggsave(paste0("Q_CI_g",G,"l",k,"s",S,"times",times,".pdf"), plot = p, width = 7, height = 7)
    }
    return(p)
  }
}
