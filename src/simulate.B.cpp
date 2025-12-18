
#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]
using namespace Rcpp;
using namespace arma;


//' @title Simulate Bs
//' @param attributes Attributes of the model and the data
//' @param parm Current estimated parameters
//' @param data Dataset of a 3-dimensional array
//' @noRd
// [[Rcpp::export]]

arma::mat simulate_B(List attributes, List parm, arma::cube data) {

  int R = attributes["R"];
  int L = attributes["L"];
  int times = attributes["times"];
  arma::cube X = parm["X"];
  arma::mat nextB(R,L);
  nextB.eye(R,L);
  arma::vec sigma2 = parm["sigma2"];
  arma::vec tau = parm["tau"];
  arma::mat XtX(L,L);
  arma::mat XtY(L,R);
  arma::mat identityL;
  identityL.eye(L,L);
  arma::mat temp;

  for(int tt = 0; tt < times; tt++){
    // arma::mat Xtt(S,L);
    arma::mat datat = data.slice(tt);
    arma::mat Xtt = X.slice(tt);
    XtX += Xtt.t() * Xtt;
    XtY += Xtt.t() * datat;
  }

  for(int j = L; j < R; j++){
    arma::mat var_aux = inv_sympd(XtX / sigma2(j) + diagmat(1/tau));
    arma::vec mean_aux = var_aux * XtY.col(j)/ sigma2(j);
    arma::mat chol_var_aux = trans(chol(var_aux));
    arma::vec randnorm = rnorm(L);
    nextB.row(j) = trans(mean_aux + chol_var_aux * randnorm);
  }

  // Simulate values from 2nd to Lth row
  if(L > 1){
    for(int j = 1; j < L; j++){

      arma::mat XtXlim(j,j);
      arma::mat XtYlim(j,1);
      arma::vec nseq = arma::linspace(0, j-1);
      for(int tt = 0; tt < times; tt++){
        arma::mat Xcurrent = X.slice(tt);
        arma::mat datat = data.slice(tt);
        XtXlim += trans(Xcurrent.cols(0, j-1)) * Xcurrent.cols(0, j-1);
        XtYlim += trans(Xcurrent.cols(0, j-1)) * (datat.col(j) - Xcurrent.col(j));
      }

      arma::mat var_aux = arma::inv_sympd(XtXlim/sigma2(j) + arma::diagmat(1/tau.subvec(0,j-1)));
      arma::mat mean_aux = var_aux * XtYlim / sigma2(j);
      arma::mat chol_var_aux = chol(var_aux);
      arma::vec randnorm = rnorm(j);
      nextB(j, arma::span(0,j-1)) = conv_to<rowvec>::from(mean_aux) + conv_to<rowvec>::from(chol_var_aux.t() * randnorm);
    }
  }

  // Simulate values from L+1th row to Rth row

  for(int j = L; j < R; j++){

    mat var_aux = inv_sympd(XtX / sigma2(j) + diagmat(1/tau));
    vec mean_aux = var_aux * XtY.col(j) / sigma2(j);
    mat chol_var_aux = chol(var_aux);
    vec randnorm = rnorm(L);
    nextB.row(j) = conv_to<rowvec>::from(mean_aux) + conv_to<rowvec>::from(chol_var_aux.t() * randnorm);
  }


  return nextB;

}

// arma::mat simulated_B(List attributes, List parm, arma::cube data) {
//
//   Rcpp::Rcout << "Start of function" << std::endl;
//
//   int R = attributes["R"];
//   int L = attributes["L"];
//   int times = attributes["times"];
//   // Rcpp::Rcout << "Attributes: R = " << R << ", L = " << L << ", times = " << times << std::endl;
//   //
//   arma::cube X = parm["X"];
//
//   arma::mat nextB(R, L, fill::zeros); // Initialize nextB as a zero matrix
//   for (int i = 0; i < std::min(R, L); ++i) {
//     nextB(i, i) = 1.0; // Set diagonal elements to 1
//   }
//
//   arma::vec sigma2 = parm["sigma2"];
//   arma::vec tau = parm["tau"];
//   arma::mat XtX(L, L, fill::zeros);
//   arma::mat XtY(L, R, fill::zeros);
//   arma::mat identityL(L, L, fill::eye);
//
//   // Accumulate XtX and XtY
//   // for(int tt = 0; tt < times; tt++){
//   //   arma::mat datat = data.slice(tt);
//   //   arma::mat Xtt = X.slice(tt);
//   //   XtX += Xtt.t() * Xtt;
//   //   // Rcpp::Rcout << "Xtt nrow= " << Xtt.n_rows << std::endl;
//   //   // Rcpp::Rcout << "datat nrow= " << datat.n_rows << std::endl;
//   //   // 3X20 7X20 -> 20*7 3
//   //   XtY += Xtt.t() * datat;
//   // }
//   //
//   // Rcpp::Rcout << "Accumulated XtX and XtY" << std::endl;
//
//   // // Simulate values for rows L+1 to R
//   // for(int j = L; j < R; j++){
//   //   arma::mat var_aux0 = XtX / sigma2(j) + diagmat(1/tau);
//   //   arma::mat var_aux = inv_sympd(symmatu(var_aux0)); // Ensure symmetry
//   //   arma::vec mean_aux = var_aux * XtY.col(j) / sigma2(j);
//   //   arma::mat chol_var_aux = trans(chol(var_aux));
//   //   arma::vec randnorm = rnorm(L);
//   //   nextB.row(j) = trans(mean_aux + chol_var_aux * randnorm);
//   // }
//   //
//   // // Simulate values from 2nd to Lth row
//   // if(L > 1){
//   //   for(int j = 1; j < L; j++){
//   //     arma::mat XtXlim(j, j, fill::zeros);
//   //     arma::mat XtYlim(j, 1, fill::zeros);
//   //     for(int tt = 0; tt < times; tt++){
//   //       arma::mat Xcurrent = X.slice(tt);
//   //       arma::mat datat = data.slice(tt);
//   //       XtXlim += trans(Xcurrent.cols(0, j-1)) * Xcurrent.cols(0, j-1);
//   //       XtYlim += trans(Xcurrent.cols(0, j-1)) * (datat.col(j) - Xcurrent.col(j));
//   //     }
//   //
//   //     arma::mat var_aux0 = XtXlim / sigma2(j) + diagmat(1/tau.subvec(0,j-1));
//   //     arma::mat var_aux = inv_sympd(symmatu(var_aux0)); // Ensure symmetry
//   //     arma::vec mean_aux = var_aux * XtYlim / sigma2(j);
//   //     arma::mat chol_var_aux = trans(chol(var_aux));
//   //     arma::vec randnorm = randn(j);
//   //     nextB(j, arma::span(0, j-1)) = trans(mean_aux + chol_var_aux * randnorm);
//   //   }
//   // }
//
//   Rcpp::Rcout << "End of function" << std::endl;
//   return nextB;
// }

