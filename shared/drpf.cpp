#include <math.h>
#include <omp.h>
#include <RcppArmadillo.h>
#include <vector>
#include <ctime> 

using namespace std;
using namespace arma;
// [[Rcpp::depends(RcppArmadillo)]]


// support function


// We follow Hosseini et al. 2017, RPF paper and use their DRPF model;
// For the baseline, it is the indicator function of which hour the current time belongs to.

double Phi_int(double Ti, int k, int K) {
	int x = (int)floor(Ti / K);
	double t1 = x * K + k - 1;
	double t2 = x * K + k;
	double ans = 0;
	ans += x;
	ans += (min(Ti, t2) - min(Ti, t1));
	return ans;
}


double Phi_ga(double Ti, double t, double sigma) {
	double ans = 0;
	ans += (1 - exp(-sigma * (Ti - t))) / sigma;
	return ans;
}


//[[Rcpp::export]]
double binary_sigma(double coef_sig, arma::vec a, Rcpp::List tvec_list) {
	// bi-section for finding sigma parameter in impact function.
	// no-event type.
	double low = 0.00001, upper = 1000, eps = 0.001;
	double sigma, gr;
	int itermax = 20, iter = 0, N = a.n_elem;
	double gap = 1;
	while (iter < itermax) {
		if (gap < eps)
			break;
		sigma = 0.5*(low + upper);
		gr = -coef_sig * sigma;
		for (int i = 0; i < N; i++) {
			arma::rowvec tvec = tvec_list[i];
			int ni = tvec.n_elem;
			for (int u = 0; u < ni; u++) {
				double t = tvec(u);
				gr -= a(i)*(-1 / sigma / sigma * (1 - exp(-sigma * t)) + t * exp(-sigma * t) / sigma);
			}
		}
		if (gr > 0) {
			low = sigma;
		}
		else {
			upper = sigma;
		}	
		iter++;
		gap = upper - low;
		//printf("gap: %f \n", sigma);
	}
	return sigma;
}



//[[Rcpp::export]]
double binary_sigma_full(arma::mat theta, arma::mat alpha, arma::vec a, Rcpp::List YY, Rcpp::List TT, arma::vec T, int K) {
	// bi-section for finding sigma parameter in impact function.
	// considering event-type as well.
	double low = 0.1, upper = 5, eps = 0.001;
	double sigma, gr;
	int itermax = 25, iter = 0, N = a.n_elem;
	double gap = 1;
	int radius = K; // K = 24
	while (iter < itermax) {
		if (gap < eps)
			break;
		sigma = 0.5*(low + upper);
		gr = 0;
		//fn = 0;
		for (int i = 0; i < N; i++) {
			arma::rowvec tt = TT[i];
			arma::rowvec yy = YY[i];
			double ai = a(i);
			int ni = tt.n_elem;
			for (int u = 0; u < ni; u++) {
				double tu = tt(u);
				double t = T(i) - tu;
				int ju = yy(u);
				int x = (int)floor(tu / K);
				int ku = ceil(tu - x * K);
				if (ku == 0) {
					ku = K;
				}
				double numer = 0, denom = theta(i, ku - 1)*alpha(ju - 1, ku - 1);
				//double dtp = mu(ju - 1);
				for (int v = u; v >= 0; v--) {
					if (u - v > radius)
						break;
					double tv = tt(v);
					if (yy(v) == ju && v < u) {
						denom += ai * exp(-sigma * (tu - tv));
						numer -= ai * (tu - tv)*exp(-sigma * (tu - tv));
						//dtp += ai * exp(-sigma * (tu - tv));
					}

				}
				//fn += log(dtp);
				//fn -= ai / sigma * (1 - exp(-sigma * t));
				gr += numer / denom;
				gr -= a(i)*(-1 / sigma / sigma * (1 - exp(-sigma * t)) + t * exp(-sigma * t) / sigma);
			}
		}
		if (gr > 0) {
			low = sigma;
		}
		else {
			upper = sigma;
		}
		iter++;
		gap = upper - low;
		//printf("gap: %f \n", sigma);
	}
	return sigma;
}



//[[Rcpp::export]]
double binary_sigma_onestep(double sigma_current, arma::mat theta, arma::mat alpha, arma::vec a, Rcpp::List YY, Rcpp::List TT, arma::vec T, int K) {
	// bi-section for finding sigma parameter in impact function.
	// considering event-type as well.
	double low = 0.001, upper = 120;
	double sigma, gr;
	int  N = a.n_elem;
	int radius = K; // K = 24

	sigma = sigma_current;

	gr = 0;
		//fn = 0;
	for (int i = 0; i < N; i++) {
		arma::rowvec tt = TT[i];
		arma::rowvec yy = YY[i];
		double ai = a(i);
		int ni = tt.n_elem;
		for (int u = 0; u < ni; u++) {
			double tu = tt(u);
			double t = T(i) - tu;
			int ju = yy(u);
			int x = (int)floor(tu / K);
			int ku = ceil(tu - x * K);
			if (ku == 0) {
				ku = K;
			}
			double numer = 0, denom = theta(i, ku - 1)*alpha(ju - 1, ku - 1);
			//double dtp = mu(ju - 1);
			for (int v = u; v >= 0; v--) {
				if (u - v > radius)
					break;
				double tv = tt(v);
				if (yy(v) == ju && v < u) {
					denom += ai * exp(-sigma * (tu - tv));
					numer -= ai * (tu - tv)*exp(-sigma * (tu - tv));
					//dtp += ai * exp(-sigma * (tu - tv));
				}

			}
			//fn += log(dtp);
			//fn -= ai / sigma * (1 - exp(-sigma * t));
			gr += numer / denom;
			gr -= a(i)*(-1 / sigma / sigma * (1 - exp(-sigma * t)) + t * exp(-sigma * t) / sigma);
		}
	}

	if(gr > 0){
		sigma = (sigma + upper) / 2;
	}
	else{
		sigma = (sigma + low) / 2;
	}

	return sigma;
}



//[[Rcpp::export]]
Rcpp::List DRPF_real(
	Rcpp::List Time_list,
	Rcpp::List Event_list,
	arma::vec T,
	int K,
	int N,
	int J,
	int radius,
	double converged = 0.001,
	int itermax = 1000,
	double eta = 1,
	int est_type = 0
) {

	double gap = 1.0;
	arma::vec u_a(N, fill::ones);
	arma::mat u_alpha(J, K, fill::ones), u_theta(N, K, fill::ones);
	arma::vec u_a_old(N, fill::zeros);
	arma::mat u_alpha_old(J, K, fill::zeros), u_theta_old(N, K, fill::zeros);
	double prior_a = 0.02, prior_b = 2.0;
	double sigma = 1.0;
	//double coef_sig_old = 0;

	//pre-computation
	arma::mat Phi_mat(N, K, fill::zeros);
	for (int i = 0; i < N; i++) 
		for(int k = 0; k < K; k++)
			Phi_mat(i, k) = Phi_int(T(i), k, K);
		
	Rcpp::List tvec_list(N);
	for (int i = 0; i < N; i++) {
		arma::rowvec Ti = Time_list[i];
		arma::rowvec tvec = T(i) - Ti;
		tvec_list[i] = tvec;
	}

	//printf("check point 1: \n");

	// set an initial value
	sigma = 2.234;

	for (int iter = 0; iter < itermax; iter++) {
		arma::vec a_numer(N, fill::zeros); 
		arma::mat alpha_numer(J, K, fill::zeros), theta_numer(N, K, fill::zeros);
		arma::vec a_denom(N, fill::zeros);
		arma::mat alpha_denom(J, K, fill::zeros), theta_denom(N, K, fill::zeros);

		//double coef_sig = 0; //..............
		for (int i = 0; i < N; i++) {
			arma::rowvec Ei = Event_list[i];
			arma::rowvec Ti = Time_list[i]; // test time for it
			int ni = Ei.n_elem;			

			for (int u = 0; u < ni; u++) {
				double tu = Ti(u);
				int ju = Ei(u);
				arma::vec phi(K, fill::zeros);
				int x = (int)floor(tu / K);
				int ku = ceil(tu - x * K);
				if (ku == 0) {
					ku = K;
				}
				if (ku > 0) {
					phi(ku - 1) = 1.0 * u_theta(i, ku - 1)*u_alpha(ju - 1, ku - 1);
				}
				
				double phi0 = 0;
				/*
				if (u < radius) {
					arma::rowvec psi(u + 1, fill::zeros);
				}
				else {
					arma::rowvec psi(radius, fill::zeros);
				}
				*/
				//arma::rowvec psi(u + 1, fill::zeros); //.............
				// update phi_jk
				//double psi_sum = 0, psi_add = 0;
				//int pos = 0;
				//printf("check point 2, individual %d, event: %u . \n", i, u);
				for (int v = u; v >= 0; v--) { // may be too much time here, pre-processing it?
					double tv = Ti(v);
					if (u - v > radius)
						break;
					if (v < u && Ei(v) == ju) {
						phi0 += exp(-sigma * (tu - tv));
						//psi_add += exp(-sigma * (tu - tv)) * (tu - tv);
						//psi(pos) = exp(-sigma * (tu - tv));
						//psi_sum += exp(-sigma * (tu - tv));
						//psi(v) = exp(-sigma * (tu - Ti(v)));
						//pos++;
					}						
				}
				phi0 *= u_a(i);
				double phi_sum = sum(sum(phi)) + phi0 + 1e-6;
				/*
				if (i == N - 1 && iter == 0) {
					// only for debug
					//printf("phi0: %f \n, phisum: %f \n", phi0, phi_sum);
				}
				*/
				phi = phi / phi_sum;
				phi0 = phi0 / phi_sum;
				if (ku > 0) {
					theta_numer(i, ku - 1) += phi(ku - 1);
					alpha_numer(ju - 1, ku - 1) += phi(ku - 1);
					a_numer(i) += phi0;
				}		
				//double psi_sum = sum(psi);
				//psi /= (psi_sum + 0.0001);
				//coef_sig += phi0 * sum(psi % (tu - Ti.head(u + 1)));
				//coef_sig += phi0 * psi_add / (psi_sum + 0.0001);
			}
		}
		//theta_numer.print();
		//alpha_numer.print();

		for (int i = 0; i < N; i++) {
			for (int k = 0; k < K; k++) {
				double phitp = Phi_mat(i, k);
				theta_denom(i, k) = sum(u_alpha.col(k))*phitp;
			}
		}
		for (int j = 0; j < J; j++) {
			for (int k = 0; k < K; k++) {
				arma::vec phitp = Phi_mat.col(k);
				alpha_denom(j, k) = sum(u_theta.col(k) % phitp);
			}
		}
		for (int i = 0; i < N; i++) {
			double dtp = 0;
			arma::rowvec Ei = Event_list[i];
			arma::rowvec Ti = Time_list[i]; 
			int ni = Ei.n_elem;
			for (int u = 0; u < ni; u++) {
				dtp += Phi_ga(T(i), Ti(u), sigma);
			}
			a_denom(i) = dtp;
		}
		u_theta = (theta_numer + prior_a) / (theta_denom + prior_b);
		u_alpha = (alpha_numer + prior_a) / (alpha_denom + prior_b);
		u_a = (a_numer + prior_a) / (a_denom + prior_b);
		//scaling 
		for (int k = 0; k < K; k++) {
			double ftp = mean(u_alpha.col(k)) / mean(u_theta.col(k));
			u_alpha.col(k) /= sqrt(ftp);
			u_theta.col(k) *= sqrt(ftp);
		}



		// clock_t begin = clock();
		// update sigma
		
		// sigma = binary_sigma_full(u_theta, u_alpha, u_a, Event_list, Time_list, T, K); // full binary search
		if(est_type){
			sigma = binary_sigma_full(u_theta, u_alpha, u_a, Event_list, Time_list, T, K);
		}else{
			sigma = binary_sigma_onestep(sigma, u_theta, u_alpha, u_a, Event_list, Time_list, T, K); // one step search for accelerating code
		}
		

		if(sigma < 1e-3){
			sigma = 1e-3;
		}
		// sigma = 2.234;
		// clock_t end = clock();	

		// double elapsed_secs = double(end - begin) / CLOCKS_PER_SEC;
		// printf("time elapsed: %f \n", elapsed_secs);


		u_theta = u_theta_old * (1 - 1.0 / (iter / eta + 1.0)) + u_theta * 1.0 / (iter / eta + 1.0);
		u_alpha = u_alpha_old * (1 - 1.0 / (iter / eta + 1.0)) + u_alpha * 1.0 / (iter / eta + 1.0);
		u_a = u_a_old * (1 - 1.0 / (iter / eta + 1.0)) + u_a * 1.0 / (iter / eta + 1.0);

	
		//gap = abs(u_mu - u_mu_old).max();
		double gap2 = abs(u_alpha - u_alpha_old).max();
		double gap3 = abs(u_theta - u_theta_old).max();
		gap = max(gap2, gap3);
		//printf("coef_sig: %f", coef_sig);
		if (gap < converged) {
			break;
		}
		if(iter % 1 == 0){
			printf("Iteration: %d, gap: %f \n", iter, gap);
		}
		//u_mu.print();

		//assignment
		u_theta_old = u_theta;
		u_alpha_old = u_alpha;
		u_a_old = u_a;
	}

	// return parameters
	return Rcpp::List::create(Rcpp::Named("sigma") = sigma,
		Rcpp::Named("theta") = u_theta, Rcpp::Named("alpha") = u_alpha, Rcpp::Named("a") = u_a
	);
}




// ----- two functions below are used for DRPF simulation
//[[Rcpp::export]]
double intensity_DRPF_sim(
	double t,
	arma::rowvec yy,
	arma::rowvec tt,
	arma::mat theta,
	arma::mat alpha,
	arma::vec a,
	double sigma,
	int i,
	int j,
	int K
) {
	// for computing intensity
	double ans = 0;
	int ni = tt.n_elem;
	int x = (int)floor(t / K);
	int k = ceil(t - x * K);
	if (k == 0) {
		k = K;
	}
	ans += theta(i, k - 1)*alpha(j, k - 1);
	double ai = a(i);
	for (int u = 0; u < ni; u++) {
		double tu = tt(u);
		if (tu < t && yy(u) == (j + 1)) {
			ans += ai * exp(-sigma * (t - tu));
		}
	}
	return ans;
}


//[[Rcpp::export]]
double intensity_DRPF_base_sim(
	double t,
	arma::rowvec yy,
	arma::rowvec tt,
	arma::mat theta,
	arma::mat alpha,
	arma::vec a,
	double sigma,
	int i,
	int j,
	int K
) {
	// get max possible intensity
	double ans = 0;
	int ni = tt.n_elem;
	ans += (theta.row(i) % alpha.row(j)).max();
	double ai = a(i);
	for (int u = 0; u < ni; u++) {
		double tu = tt(u);
		if (tu < t && yy(u) == (j + 1)) {
			ans += ai * exp(-sigma * (t - tu));
		}
	}
	return ans;
}


//-------



/*
//[[Rcpp::export]]
double binary_sigma_full(arma::vec mu, arma::vec a, Rcpp::List YY, Rcpp::List TT, arma::vec T) {
double low = 0.1, upper = 5, eps = 0.001;
double sigma, gr, fn;
int itermax = 50, iter = 0, N = a.n_elem;
double gap = 1;
int radius = 20;
while (iter < itermax) {
if (gap < eps)
break;
sigma = 0.5*(low + upper);
gr = 0;
fn = 0;
for (int i = 0; i < N; i++) {
arma::rowvec tt = TT[i];
arma::rowvec yy = YY[i];
double ai = a(i);
int ni = tt.n_elem;
for (int u = 0; u < ni; u++) {
double tu = tt(u);
double t = T(i) - tu;
int ju = yy(u);
double numer = 0, denom = mu(ju - 1);
double dtp = mu(ju - 1);
for (int v = u; v >= 0; v--) {
if (u - v > radius)
break;
double tv = tt(v);
if (yy(v) == ju && v < u) {
denom += ai * exp(-sigma * (tu - tv));
numer -= ai * (tu - tv)*exp(-sigma * (tu - tv));
dtp += ai * exp(-sigma * (tu - tv));
}

}
fn += log(dtp);
fn -= ai / sigma * (1 - exp(-sigma * t));
gr += numer / denom;
gr -= a(i)*(-1 / sigma / sigma * (1 - exp(-sigma * t)) + t * exp(-sigma * t) / sigma);
}
}
if (gr > 0) {
low = sigma;
}
else {
upper = sigma;
}
iter++;
gap = upper - low;
//printf("gap: %f \n", sigma);
}
return sigma;
}
*/