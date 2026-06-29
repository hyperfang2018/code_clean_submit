#include <math.h>
#include <omp.h>
#include <RcppArmadillo.h>
#include <vector>

using namespace std;
using namespace arma;
// [[Rcpp::depends(RcppArmadillo)]]



/*
This file contains the support functions for predicting the number of future events for 
proposed method (FMEM), DRPF, mmhp and other baslines.
*/


//[[Rcpp::export]]
double intesity_fmem(double t_current, double t_past, int i, int j, int j_past, 
	arma::mat theta, arma::mat alpha, arma::mat beta, arma::mat gamma){
	int k = 0;
	return alpha(j_past, k) * beta(j, k) * theta(i,k) + gamma(j,k)* (j_past == j);
}



//[[Rcpp::export]]
arma::mat predict_path_exp(int i_path, arma::rowvec tt, arma::rowvec yy, double t_start_pred, double t_end, int J, double radius,
	arma::vec mu, arma::mat theta, arma::mat alpha, arma::mat beta, arma::mat gamma, double lam0 = 1){
	/* 
	i_path-th path
	time sequences: tt
	event sequences: yy
	prediction starting from time stamp: t_start_pred
	prediction ending at time stamp: t_end
	number of event type: J
	Only events in [t - radius, t] can impact event at time t.
	*/

	int n = tt.n_elem;
	int n_intervals = (int) t_end - t_start_pred; // each time interval has length 1 (hour).
	arma::mat pred_mat(n_intervals, J, fill::zeros);
	int n_grids = 1; // the number of grids taken in each time interval.
	int i_start = 0;
	double t_start = t_start_pred;

	for(int nn = 0; nn < n_intervals; nn++){
		// for each time interval do prediction
		for(int i = i_start; i < n; i++){
			if(tt(i) > t_start){
				break;
			}
			i_start = i;
		}

		for(int i = i_start; i >= 0; i--){
			double t_past = tt(i);
			int j_past = yy(i) - 1;
			if(t_start - t_past > radius){
				break;
			}
			for(int j = 0; j < J; j++){
				double pred_intensity = 0.0;
				for(int grid = 0; grid < n_grids; grid++){
					double t_grid = t_start + R::runif(0,1);
					pred_intensity +=  intesity_fmem(t_grid, t_past, i_path, j, j_past, theta, alpha, beta, gamma) * exp(-lam0*(t_grid - t_past)); // compute intensity here based on different model
				}
				pred_mat(nn,j) += pred_intensity / n_grids;
			}
		}
		t_start += 1;
		for(int j = 0; j < J; j++){
			pred_mat(nn,j) += mu(j);
		}
	}
	return pred_mat;
}


