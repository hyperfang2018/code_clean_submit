#include <math.h>
#include <omp.h>
#include <RcppArmadillo.h>
#include <vector>

using namespace std;
using namespace arma;
// [[Rcpp::depends(RcppArmadillo)]]



// impact function g is no longer fixed, it is updated according to Zhou et al. 2013.
// impact function g is supported on [0,K].
// we discrete g into K equally-spaced intervals.

//[[Rcpp::export]]
double fn_g(double dt, arma::vec gval, int K) {
	// K is equal to radius in the current specification.
	if (dt >= K){
		dt -= 1e-12;
	}
	int k = (int) dt;
	return gval[k];
}

//[[Rcpp::export]]
double fn_g_int(double Ti, double t, arma::vec gval, int K) {
	double dt = Ti - t;
	if (dt >= K){
		return sum(gval);
	}
	int k = (int) dt;
	double int_val = 0;
	for (int k1 = 0; k1 < k; k1++){
		int_val += gval[k1];
	}
	int_val += gval[k] * (dt - k);
	return int_val;
}


//[[Rcpp::export]]
Rcpp::List mmhp_real(
	Rcpp::List Time_list,
	Rcpp::List Event_list,
	arma::vec T,
	int K,
	int N,
	int J,
	double radius,
	double converged = 0.001,
	int itermax = 100,
	double lam = 0.02,
	double eta = 1
) {

	double gap = 1.0;
	arma::mat u_mu(J, N, fill::ones);
	arma::mat u_mu_old(J, N, fill::zeros);
    arma::cube u_A(J, J, N, fill::ones);
	arma::cube u_A_old(J, J, N, fill::zeros);
	double prior_a = 0.0002, prior_b = 0.1;
	arma::vec gval(K, fill::ones);
	gval = gval / K;


	//pre-computation
	arma::vec mu_denom = T;



	//estimation
	for (int iter = 0; iter < itermax; iter++) {
		arma::mat Phi_Arr(J, N, fill::zeros);
		for (int i = 0; i < N; i++) {
			arma::rowvec tt = Time_list[i];
			arma::rowvec yy = Event_list[i];
			int ni = tt.n_elem;
			for (int u = 0; u < ni; u++) {
				Phi_Arr(yy(u) - 1, i) += fn_g_int(T(i), tt(u), gval, K);
			}
		}

		arma::cube A_denom(J, J, N, fill::zeros);
		for (int i = 0; i < N; i++) {
			for (int l = 0; l < J; l++) {
				double tp = Phi_Arr(l, i);
				for (int j = 0; j < J; j++) {
					A_denom(j, l, i) += tp;
				}
			}
		}

		arma::mat mu_numer(J, N, fill::zeros);
		arma::cube A_numer(J, J, N, fill::zeros);

		arma::vec Cval(K, fill::zeros);
		arma::vec Dval(K, fill::zeros);




		for (int i = 0; i < N; i++) {
			arma::rowvec Ei = Event_list[i];
			arma::rowvec Ti = Time_list[i]; // test time for it
			int ni = Ei.n_elem;
			arma::mat A = u_A.slice(i);

			// update phi;

			for (int u = 0; u < ni; u++) {
				double phi0 = u_mu(Ei(u) - 1, i);
				arma::mat phi(J, J, fill::zeros);
				double tu = Ti(u);
				// update phi_jk
				int jc = Ei(u) - 1;
				for (int v = u; v >= 0; v--) { // may be too much time here, pre-processing it?
					double tv = Ti(v);
					if (tu - tv > radius)
						break;
					if (v < u) {
						int jv = Ei(v) - 1;
						phi(Ei(u) - 1, Ei(v) - 1) += A(jc, jv)*fn_g(tu - tv, gval, K);
					}

				}

				double phi_sum = sum(sum(phi)) + phi0 + 1e-6;
				phi = phi / phi_sum;
				phi0 = phi0 / phi_sum;

				

				
				// compute for A
				mu_numer(jc, i) += phi0;
				for (int j = 0; j < J; j++) {
					A_numer(jc, j, i) += phi(jc, j);
				}

				// compute C and D
				double dt = T(i) - tu;
				if (dt >= K){dt = K - 1e-6;}
				int ku = (int) dt;

				// printf("ku: %d \n", ku);
				for(int k1 = 0; k1 <= ku; k1++){
					for(int j = 0; j < J; j++){
						Cval(k1) += A(j, jc) / (gval(k1) + 1e-6);
					}
				}

				double prob = 0;
				for (int v = u; v >= 0; v--) { // may be too much time here, pre-processing it?
					double tv = Ti(v);
					if (tu - tv > radius)
						break;
					if (v < u) {
						dt = tu - tv;
						int kuv = (int) (dt - 1e-12);
						int jv = Ei(v) - 1;
						prob = A(jc, jv)*fn_g(tu - tv, gval, K) / phi_sum; // delta-t is 1
						Dval(kuv) += prob;
					}

				}

			}
		}


		// update mu and A
		for (int i = 0; i < N; i++) {
			u_mu.col(i) = mu_numer.col(i) / mu_denom(i);
		}
		u_A = (A_numer + prior_a) / (A_denom + prior_b);

		u_mu = u_mu_old * (1.0 - 1.0 / (iter / eta + 1.0)) + u_mu * 1.0 / (iter / eta + 1.0);	

		if (iter > 15) {
			u_A = (u_A <= lam)*0.0 + (u_A > lam) % u_A;
		}

		u_A = u_A_old * (1.0 - 1.0 / (iter / eta + 1.0)) + u_A * 1.0 / (iter / eta + 1.0);


		// solve g element-wisely
		double iter_g_max = 3; // update gval elementwisely for iter_g_max loops.
		double alpha = 0.0;

		double a1, b1, c1;
		for(int iter_g = 0; iter_g < iter_g_max; iter_g ++){
			for(int k1 = 0; k1 < K; k1++){
				//solve - D / x + C * x - 2 alpha*(g[k1-1] + g[k1+1] - 2x) = 0
				if(k1 == 0){
					a1 = Cval[k1];
					b1 = 0;
					c1 = - Dval[k1];
				} else if (k1 == K - 1){
					a1 = Cval[k1];
					b1 = 0;
					c1 = - Dval[k1];
				}else{
					a1 = Cval[k1] + 4 * alpha;
					b1 = - 2 * alpha * (gval[k1 - 1] + gval[k1 + 1]);
					c1 = - Dval[k1];
				}
				gval[k1] = (-b1 + sqrt(b1*b1 - 4 * a1 * c1))/2/(a1+1e-6);
			}
		}


		// identifiability issue.
		double g_sum = 0;
		for(int k1 = 0; k1 < K; k1++){
			g_sum += gval[k1];
		}
		for(int k1 = 0; k1 < K; k1++){
			gval[k1] /= (g_sum + 1e-6);
		}


		//gap = abs(u_mu - u_mu_old).max();
		double gap1 = abs(u_mu - u_mu_old).max();
		double gap2 = abs(u_A - u_A_old).max();
		gap = max(gap1, gap2);
		if (gap < converged) {
			break;
		}
		if(iter % 2 == 0){
			printf("Iteration: %d, gap: %f \n", iter, gap);
		}
		//u_mu.print();

		//assignment
		u_mu_old = u_mu;
		u_A_old = u_A;
	}

	// return parameters
	return Rcpp::List::create(Rcpp::Named("mu") = u_mu,
		Rcpp::Named("A") = u_A,
		Rcpp::Named("G") = gval
	);
}


// their algorithm