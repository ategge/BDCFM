#ifndef MISC_H
#define MISC_H

#include <RcppArmadillo.h>
using namespace Rcpp;   // Now List and NumericVector are recognized
using namespace arma;

RcppExport arma::vec table0(arma::vec v, arma::vec ctgry);

RcppExport arma::vec cmean(arma::mat X);

RcppExport arma::vec mattovec(arma::mat A);

RcppExport arma::vec csum(arma::mat X);

RcppExport arma::vec rsum(arma::mat X);

RcppExport arma::vec mult_rgamma(double a, arma::vec b);

RcppExport arma::mat rdirichlet_cpp(int num_samples, arma::vec alpha_m);

RcppExport double dmvnorm(arma::vec X, arma::vec mu, arma::mat Sigma);

RcppExport double logdmvnorm(arma::vec X, arma::vec mu, arma::mat Sigma);

arma::vec Qextract1(const List& attributes, const NumericVector& Q, int i);

arma::vec Qextract2(const List& attributes, const NumericVector& Q, int j);
#endif
