
#include <RcppArmadillo.h>
#include <Rcpp.h>

#include "misc.h"

// [[Rcpp::depends(RcppArmadillo)]]
using namespace Rcpp;
using namespace arma;

//' @title Simulate Qs
//' @param attributes Attributes of the model and the data
//' @param hyp_parm Hyperparameters
//' @param parm Current estimated parameters
//' @noRd

// [[Rcpp::export]]
arma::mat simulate_hmm_Q(List attributes, List hyp_parm, List parm){

  int G = attributes["G"];
  int times = attributes["times"];
  double exponent_stay = hyp_parm["exponent.stay"];
  double exponent_move = hyp_parm["exponent.move"];
  mat Z = parm["Z"];
  mat Q = parm["Q"];
  mat newQ = mat(G,G);
  vec alpha(G);

  for(int l = 0; l < G; l++){
    for(int j = 0; j < G; j++){
      int m_lj = 0;
      for(int tt = 1; tt < times; tt++){   // includes the last transition (as in the R version)
        m_lj += sum(Z.col(tt) == j+1 && Z.col(tt-1) == l+1);
      }
      if(l == j){
        alpha(j) = m_lj + exponent_stay;
      }else{
        alpha(j) = m_lj + exponent_move;
      }
    }
    newQ.row(l) = rdirichlet_cpp(1, alpha);
  }

  return(newQ);

}


