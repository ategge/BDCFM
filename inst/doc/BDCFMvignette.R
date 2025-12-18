## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>"
)

## ----setup, echo=FALSE--------------------------------------------------------
library(knitr)

## -----------------------------------------------------------------------------
library(BDCFM)

## -----------------------------------------------------------------------------

S=200
times=5
R=20

L=2
G=2

model.init.prob = c(0.61, 0.39)

model.Q <- matrix(c(0.75,0.25,
                    0.10,0.90),byrow = T,nrow = 2)

model.means = matrix(c(7, 4, 
                       -7, -3), byrow=T,nrow=G)

model.omega = array(NA,dim=c(G,L,L))
for(g in 1:G) model.omega[g,,] = diag(L)
Omega1<-rbind(c(1.9,0),c(0,1.1))
Omega2<-diag(sqrt(c(2,2)))%*%matrix(c(1,0.2,0.2,1),L,L)%*%
  diag(sqrt(c(2,2)))
Omega12<-array(0,c(G, L, L))
Omega12[1,,]<-Omega1
Omega12[2,,]<-Omega2
model.omega = Omega12

model.taus <- c(0.25, 0.20)
model.sigmaV = rep(.1, R)
model.B = NA

set.seed(5432169)

sim.data = simulated.hmm.data(S,times,R,L,G,model.init.prob,model.means,
                              model.omega,model.sigmaV,model.taus,model.B,
                              model.Q)


## -----------------------------------------------------------------------------

seq <- variable.reorder(sim.data$data,S,times,R,L,G,covariance=F,fa=F,scale=T,
                        permutation.out = T)
seq$sequence

## -----------------------------------------------------------------------------

data <- seq$data

n.iter <- 10000
tic <- Sys.time()
simBDCFM <- BDCFM_cpp(data, S = S, times = times, R = R, L = L, G = G, 
                      n.iter = n.iter, verbose = F, thin = 10, covariance = T, 
                      method="fa")
toc <- Sys.time()
run.time <- toc - tic


## ----fig.width = 6, fig.height = 6, fig.align = "center"----------------------
ggplot_init.prob.trace(simBDCFM)

## ----fig.width = 6, fig.height = 6, fig.align = "center"----------------------
ggplot_B.trace(simBDCFM, variable = 6)

## ----fig.width = 6, fig.height = 6, fig.align = "center"----------------------
ggplot_Q.heatmap(simBDCFM)

## ----fig.width = 6, fig.height = 6, fig.align = "center"----------------------
ggplot_Q.CI(simBDCFM)

## ----fig.width = 6, fig.height = 6, fig.align = "center"----------------------
names <- paste0("V",seq$sequence)
ggplot_B.CI(simBDCFM, var.names = names)

## ----fig.width = 6, fig.height = 6, fig.align = "center"----------------------
ggplot_init.prob.density(simBDCFM,add.legend= T)

## ----fig.width = 6, fig.height = 6, fig.align = "center"----------------------
ggplot_mu.density(simBDCFM, add.legend = T)

## ----fig.width = 6, fig.height = 6, fig.align = "center"----------------------
ggplot_Omega.density(simBDCFM, group.select = 1)

## ----fig.width = 6, fig.height = 6, fig.align = "center"----------------------
ggplot_tau.CI(simBDCFM)

## ----fig.width = 6, fig.height = 6, fig.align = "center"----------------------
ggplot_sigma2.CI(simBDCFM)

## ----fig.width = 6, fig.height = 6, fig.align = "center"----------------------
ggplot_Zit.heatmap(simBDCFM)

## ----fig.width = 6, fig.height = 6, fig.align = "center"----------------------
ggplot_cluster.alluvial(simBDCFM)

