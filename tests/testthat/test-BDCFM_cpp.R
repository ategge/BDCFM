
# Load the required package
library(testthat)

# # Load the data from ws.RData
# data_path <- system.file("extdata", "ws-g4l3-rawdata.RData", package = "BDCFM")
# load(data_path)  # Assumes `data` is the variable name loaded from ws.RData
#
# data <- sim.data$data
# S <- S
# times <- times
# R <- R
# L <- L
# G <- G

S=200
times=5
R=20
L=3
G=4

model.init.prob = c(0.45, 0.26, 0.16, 0.13)

model.Q <- matrix(c(0.75,0.15,0.10,0.00,
                    0.20,0.55,0.15,0.10,
                    0.25,0.15,0.50,0.10,
                    0.10,0.15,0.20,0.55),byrow = T,nrow = 4)

model.means = matrix(c(7, 4, 5,
                       -7, 3,-3,
                       6, -3, -2,
                       -6,-4, 3), byrow=T,nrow=G)

model.omega = array(NA,dim=c(G,L,L))
for(g in 1:G) model.omega[g,,] = diag(L)
Omega1<-rbind(c(1.9,0,0),c(0,1.1,0),c(0,0,1.3))
Omega2 <- diag(sqrt(c(2,2,2))) %*% matrix(c(1,0.2,0.2,0.2,1,0.2,0.2,0.2,1),3,3) %*% diag(sqrt(c(2,2,2)))
v <- 3
c <- 0.2
Omega3 <- diag(sqrt(c(v,v,v))) %*% matrix(c(1,c,c,c,1,c,c,c,1),3,3) %*% diag(sqrt(c(v,v,v)))
v <- 4
c <- 0.25
Omega4 <- diag(sqrt(c(v,v,v))) %*% matrix(c(1,c,c,c,1,c,c,c,1),3,3) %*% diag(sqrt(c(v,v,v)))
Omega1234<-array(0,c(G, L, L))
Omega1234[1,,]<-Omega1
Omega1234[2,,]<-Omega2
Omega1234[3,,]<-Omega3
Omega1234[4,,]<-Omega4
model.omega = Omega1234

model.taus <- c(0.25, 0.20, 0.15)
model.sigmaV = rep(.1, R)
model.B = NA

set.seed(5432169)

sim.data = simulated.hmm.data(S,times,R,L,G,model.init.prob,model.means,model.omega,model.sigmaV,model.taus,model.B,model.Q)

data <- sim.data$data

test_that("BDCFM_cpp works as expected", {

  n.iter <- 500
  thin <- 10

  # Check that it stops with G == 1 or times == 1
  expect_error(BDCFM_cpp(data, times = 1, L = L, G = G, n.iter = n.iter, thin = thin),
               "Use BCFM for your data.")
  expect_error(BDCFM_cpp(data, times = times, L = L, G = 1, n.iter = n.iter, thin = thin),
               "Use BCFM for your data.")

  # Check that it returns an expected structure
  result1 <- BDCFM_cpp(data, S = S, times = times, R = R, L = L, G = G, n.iter = n.iter, thin = thin, covariance = T, method="fa")
  expect_true(is.list(result1))  # Assuming result should be a list


  Infc(data, result1, threshold = 0.05, covariance = T)

  # Check that it returns an expected structure
  data_model_exploration(result1, data, model.means)

  pairwise_cluster_comparison(result1, data)

  permutation <- label_swap(result1, model.means)

  misclassrate(result1, model.means, sim.data$pselected)

  ggplot_init.prob.trace(result1)

  ggplot_B.trace(result1, variable = 2)

  ggplot_Q.heatmap(result1, true.val=model.Q, permutation = permutation)

  ggplot_Q.CI(result1, true.val = model.Q, permutation = permutation)

  ggplot_B.CI(result1, true.val = sim.data$B)

  ggplot_init.prob.density(result1, model.init.prob, permutation = permutation, add.legend= T)

  ggplot_mu.density(result1, model.means, permutation = permutation, add.legend = T)

  ggplot_Omega.density(result1, group.select = 1, true.val = model.omega)

  ggplot_tau.CI(result1, true.val = model.taus)

  ggplot_sigma2.CI(result1, true.val=model.sigmaV)

  ggplot_Zit.heatmap(result1, true.val = sim.data$pselected, permutation = permutation)

  ggplot_cluster.alluvial(result1, true.val = sim.data$pselected, permutation = permutation)

})

test_that("BDCFM_cpp works as expected", {

  n.iter <- 100
  thin <- 10

  # Check that it stops with G == 1 or times == 1
  # expect_error(BDCFM_cpp(data, times = 1, L = L, G = G, n.iter = n.iter, thin = thin),
  #              "Use BCFM for your data.")
  # expect_error(BDCFM_cpp(data, times = times, L = L, G = 1, n.iter = n.iter, thin = thin),
  #              "Use BCFM for your data.")

  # Check that it returns an expected structure
  result2 <- BDCFM_R(data, S = S, times = times, R = R, L = L, G = G, n.iter = n.iter, thin = thin, covariance = T, method="fa")
  expect_true(is.list(result2))  # Assuming result should be a list
})


