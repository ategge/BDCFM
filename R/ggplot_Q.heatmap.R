#' @title  A heatmap of group assignments, Z using ggplot2
#' @description A heatmap of group assignments, Z using ggplot2. It first sorts by the largest group with the most assigned.
#'
#' @param Gibbs  Gibbs sample from \code{BDCFM} function
#' @param true.val  Table of true group assignments, if applicable
#' @param burnin  Number of burn-in period. If not specified, it uses the first tenths sample as burn-in.
#' @param permutation relabeling of cluster assignment
#' @param add.fig output the figure as pdf
#'
#' @importFrom grDevices dev.off pdf
#'
#' @return  A heatmap of transition matrix Q
#' @export
ggplot_Q.heatmap <- function(Gibbs, true.val=NA, burnin = NA, permutation = NA, add.fig = FALSE){


  if(is.na(burnin)){burnin <- round(dim(Gibbs$B)[1] / 10)}

  G <- dim(Gibbs$Q)[2]
  L <- dim(Gibbs$B)[3]
  S <- dim(Gibbs$Zit)[2]
  times <- dim(Gibbs$Zit)[3]
  n.iter <- dim(Gibbs$B)[1]

  if(any(is.na(permutation))){permutation <- 1:G}
  turns <- seq(burnin + 1, n.iter)

  transition_matrix <- Gibbs$Q[turns,permutation,permutation]
  plot.row <- 3
  if(any(!is.na(true.val))){plot.row <- 4}
  layout.dim <- c(plot.row,1)
  layout.mat <- matrix(1:((layout.dim[1])*(layout.dim[2])), nrow = (layout.dim[1]), ncol = layout.dim[2], byrow = TRUE)

  jamacol <- c("#374E55FF", "#DF8F44FF", "#00A1D5FF", "#B24745FF", "#79AF97FF", "#6A6599FF", "#80796BFF")

  # Posterior means
  postmean.beta <- vector(mode = "numeric", length = G*G)
  # lb of credible interval of 95%
  cilower.beta <- vector(mode = "numeric", length = G*G)
  # ub of credible interval of 95%
  ciupper.beta <- vector(mode = "numeric", length = G*G)
  from <- vector(mode="numeric", length = G*G)
  to <- vector(mode="numeric", length = G*G)

  trueval <- rep(NA, length = G*G)
  if(any(!is.na(true.val))){trueval <- as.vector(true.val)}

  if(!is.na(true.val[1])){
    group <- paste("Cluster")
  }else{
    group <- paste("Subgroup")
  }

  i=1
  for(l in 1:G){
    for(j in 1:G){
      postmean.beta[i] <- mean(transition_matrix[,l,j])
      cilower.beta[i] <- quantile(transition_matrix[,l,j], 0.025)
      ciupper.beta[i] <- quantile(transition_matrix[,l,j], 0.975)
      from[i] <- l
      to[i] <- j
      i <- i+1
    }
  }
  df <- data.frame(from=from, to=to, true=trueval, postmean=postmean.beta, lb=cilower.beta, ub=ciupper.beta)
  plot_list <- list()

  # i <- 1
  # Add plot to the list
  # for(k in 1:4){
  # if(k==1){
  # if(any(!is.na(true.val))){
  #     # Create a Heatmap using ggplot2
  #     p <- ggplot(df, aes(from, to, fill = true)) +
  #       geom_tile() +
  #       scale_fill_gradient2(low = jamacol[5],mid="white",high = jamacol[1],midpoint=0,
  #                            limits = c(0, 1),  # Set limits to 0 and 1
  #                            breaks = seq(0, 1, by = 0.2),
  #                            labels = seq(0, 1, by = 0.2)) +
  #       labs(title = paste0(group, " Transition True Heatmap"),
  #            x = paste0("From ", group), y = paste0("To ", group),
  #            fill = "True value") +
  #       theme_minimal()
  #
  #     # Add plot to the list
  #     plot_list[[i]] <- p
  #     i <- i + 1
  #   }
  # }else if(k==2){
  # Create a Heatmap using ggplot2
  p <- ggplot2::ggplot(df, aes(to, from, fill = postmean)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradient2(low = jamacol[5],mid="white",high = jamacol[1],midpoint=0,
                                  limits = c(0, 1),  # Set limits to 0 and 1
                                  breaks = seq(0, 1, by = 0.2),
                                  labels = seq(0, 1, by = 0.2)) +
    ggplot2::scale_y_reverse() +  # Reverse the y-axis
    ggplot2::labs(
      # title = paste0(group, " Transition Mean Heatmap"),
      x = paste0("To ", group), y = paste0("From ",group),
      fill = "Posterior Mean") +
    ggplot2::theme(axis.text = element_text(size = 16),
                   # axis.title.x = element_text(size = 20),
                   # axis.text.y = element_text(size = 18),
                   axis.title = element_text(size = 18),
                   legend.text = element_text(size = 16),
                   legend.title = element_text(size = 18))

  # Add plot to the list
  # plot_list[[i]] <- p
  # i <- i + 1
  # }
  # else if(k==3){
  #   # Create a Heatmap using ggplot2
  #   p <- ggplot(df, aes(from, to, fill = lb)) +
  #     geom_tile() +
  #     scale_fill_gradient2(low = jamacol[5],mid="white",high = jamacol[1],midpoint=0,
  #                          limits = c(0, 1),  # Set limits to 0 and 1
  #                          breaks = seq(0, 1, by = 0.2),
  #                          labels = seq(0, 1, by = 0.2)) +
  #     labs(title = paste0(group, " Transition CI Lower Heatmap"),
  #          x = "From Subgroup", y = "To Subgroup",
  #          fill = "Lower bound") +
  #     theme_minimal()
  #
  #   # Add plot to the list
  #   plot_list[[i]] <- p
  #   i <- i + 1
  # }else{
  #   # Create a Heatmap using ggplot2
  #   p <- ggplot(df, aes(from, to, fill = ub)) +
  #     geom_tile() +
  #     scale_fill_gradient2(low = jamacol[5],mid="white",high = jamacol[1],midpoint=0,
  #                          limits = c(0, 1),  # Set limits to 0 and 1
  #                          breaks = seq(0, 1, by = 0.2),
  #                          labels = seq(0, 1, by = 0.2)) +
  #     labs(title = paste0(group, " Transition CI Upper Heatmap"),
  #          x = paste0("From ", group), y = paste0("To ",group),
  #          fill = "Upper bound") +
  #     theme_minimal()
  #
  #   # Add plot to the list
  #   plot_list[[i]] <- p
  #   i <- i + 1
  # }
  # }


  if(add.fig){

    # grDevices::pdf(paste0("Q_heatmap_g",G,"l",L,"s",S,"times",times,".pdf"))
    #
    # # arranged_plots <- gridExtra::grid.arrange(grobs= plot_list, layout_matrix = layout.mat)
    # print(p)
    # grDevices::dev.off()

    ggplot2::ggsave(paste0("Q_heatmap_g",G,"l",L,"s",S,"times",times,".pdf"), plot = p, width = 7, height = 7)
  }else{
    # arranged_plots <- gridExtra::grid.arrange(grobs= plot_list, layout_matrix = layout.mat)
    # return(arranged_plots)
    return(p)
  }
}
