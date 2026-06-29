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
	arma::mat theta, arma::mat alpha, arma::mat beta, arma::mat gamma, int K, int type = 1){
	int k;
	if(type == 1){
		int x = (int) floor(t_current / K);
		k = ceil(t_current - x * K);
	}else{
		double dt = t_current - t_past;
		int x = (int) floor(dt / K);
		k = ceil(dt - x*K);
		// type 2
	}
	if(k == 0){
		k = K;
	}
	k = k - 1;
	return alpha(j_past, k) * beta(j, k) * theta(i,k) + gamma(j,k)* (j_past == j);
}



//[[Rcpp::export]]
arma::mat predict_path_fmem(int i_path, arma::rowvec tt, arma::rowvec yy, double t_start_pred, double t_end, int J, double radius,
	arma::vec mu, arma::mat theta, arma::mat alpha, arma::mat beta, arma::mat gamma, int K, int type = 1){
	/* 
	i_path-th path
	time sequences: tt
	event sequences: yy
	prediction starting from time stamp: t_start_pred
	prediction ending at time stamp: t_end
	number of event type: J
	Only events in [t - radius, t] can impact event at time t.
	*/

	double width = 1.0/24.0;

	int n = tt.n_elem;
	int n_intervals = (int) ((t_end - t_start_pred) * 24); // each time interval has length 1 (hour).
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
					double t_grid = t_start + R::runif(0,1) * width;
;
					pred_intensity +=  intesity_fmem(t_grid, t_past, i_path, j, j_past, theta, alpha, beta, gamma, K, type); // compute intensity here based on different model
				}
				pred_mat(nn,j) += pred_intensity / n_grids;
			}
		}
		t_start += width;
		for(int j = 0; j < J; j++){
			pred_mat(nn,j) += mu(j);
		}
	}
	return pred_mat;
}





//[[Rcpp::export]]
double intesity_mmhp(double t_current, double t_past, int i, int j, int j_past, 
	arma::mat mu, arma::mat Ai, arma::vec gval, int K){
	// without baseline intensity
	int k = (int) (t_current - t_past);
	if(k >= K){
		k = K - 1;
	}
	// Rcpp::Rcout << k << endl;
	// return A(j, j_past, i) * gval[k];
	return Ai(j, j_past) * gval[k];
}



//[[Rcpp::export]]
arma::mat predict_path_mmhp(int i_path, arma::rowvec tt, arma::rowvec yy, double t_start_pred, double t_end, int J, double radius,
	arma::mat mu, arma::mat Ai, arma::vec gval, int K){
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
	int n_grids = 6; // the number of grids taken in each time interval.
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
			// Rcpp::Rcout << t_past << "  " << t_start << endl;
			for(int j = 0; j < J; j++){
				double pred_intensity = 0.0;
				for(int grid = 0; grid < n_grids; grid++){
					double t_grid = t_start + 1 / n_grids * grid;
					pred_intensity +=  intesity_mmhp(t_grid, t_past, i_path, j, j_past, mu, Ai, gval, K); // compute intensity here based on different model
				}
				pred_mat(nn,j) += pred_intensity / n_grids;
			}
		}
		t_start += 1;
		for(int j = 0; j < J; j++){
			pred_mat(nn,j) += mu(j, i_path);
		}
	}
	return pred_mat;
}



//[[Rcpp::export]]
double intensity_drpf(double t_current, double t_past, int i, int j, int j_past,
	arma::mat theta, arma::mat alpha, arma::vec aval, double sigma, int K){
	double val = 0.0;
	if(j == j_past){
		val = aval(i) * exp(-sigma * (t_current - t_past));
	}

	// without baseline intensity
	return val;
}



//[[Rcpp::export]]
arma::mat predict_path_drpf(int i_path, arma::rowvec tt, arma::rowvec yy, double t_start_pred, double t_end, int J, double radius,
	arma::mat theta, arma::mat alpha, arma::vec aval, double sigma, int K){
	/* 
	i_path-th path
	time sequences: tt
	event sequences: yy
	prediction starting from time stamp: t_start_pred
	prediction ending at time stamp: t_end
	number of event type: J
	Only events in [t - radius, t] can impact event at time t.
	*/

	double width = 1.0/24.0;

	int n = tt.n_elem;
	int n_intervals = (int) ((t_end - t_start_pred) * 24); // each time interval has length 1 (hour).
	arma::mat pred_mat(n_intervals, J, fill::zeros);
	int n_grids = 6; // the number of grids taken in each time interval.
	double avg_factor = 0.0;
	for(int grid = 0; grid < n_grids; grid++){
		avg_factor += exp(- sigma * grid * width / n_grids);
	}
	avg_factor = avg_factor / (n_grids + 1e-12);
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
				double t_grid = t_start;
				pred_intensity +=  intensity_drpf(t_grid, t_past, i_path, j, j_past, theta, alpha, aval, sigma, K);
				// compute intensity here based on different model
				pred_mat(nn,j) += pred_intensity * avg_factor;
			}
		}
		int kn = int(t_start) % K; 
		for(int j = 0; j < J; j++){
			pred_mat(nn,j) += theta(i_path, kn) * alpha(j, kn);
		}
		t_start += width;
	}
	return pred_mat;
}



// ===================================================
// Empirical Counting
// ===================================================


//[[Rcpp::export]]
arma::mat empirical_count(arma::rowvec tt, arma::rowvec yy, double t_start_pred, double t_end, int J){
	/*
	Count the top event types within each interval
	*/
	int n = tt.n_elem;
	int n_intervals = (int) ((t_end - t_start_pred) * 24); // each time interval has length 1 (hour).
	arma::mat count_mat(n_intervals, J, fill::zeros);
	int i_start = 0;
	double t_start = t_start_pred;

	double width = 1.0/24.0;

	for(int nn = 0; nn < n_intervals; nn++){
		// for each time interval do prediction
		for(int i = i_start; i < n; i++){
			if(tt(i) > t_start){
				break;
			}
			i_start = i;
		}

		for(int i = i_start + 1; i < n; i++){
			if(tt(i) > t_start + width){
				break;
			}
			int ji = yy(i) - 1;
			count_mat(nn, ji) += 1;
			// printf("nn: %d, j: %d \n", nn, ji);
		}
		t_start += width;
	}
	return count_mat;
}

