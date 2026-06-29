#include <math.h>
#include <omp.h>
#include <RcppArmadillo.h>
#include <vector>

using namespace std;
using namespace arma;
// [[Rcpp::depends(RcppArmadillo)]]



//[[Rcpp::export]]
double optimizer(
	double a,
	double b,
	double z,
	double u,
	double rho
) {
	double s = rho * (z - u) - b;
	return (s + sqrt(s*s + 4 * a*rho)) / 2 / rho;
}




//[[Rcpp::export]]
double fn_Phi_int_R_type1(double Ti, double t, int k, int K, double radius) {
	int x = (int)floor(t / K);
	int lR = (int)ceil(radius / K);
	double ans = 0;
	double t1, t2, t3, t4, t5;
	t5 = t + radius;
	for (int j = 0; j <= lR; j++) {
		t1 = x * K + k + j * K - 1;
		t2 = t1 + 1;
		t3 = min(t5, min(t1, Ti));
		t4 = min(t5, min(t2, Ti));
		ans += max(t4, t) - max(t3, t);
		//printf("t3: %f, t4: %f \n", t3, t4);
	}

	return ans;
}


//[[Rcpp::export]]
double fn_Phi_int_R_type2(double Ti, double t, int k, int K, double radius) {
	double tspan = min(Ti - t, radius);
	int lR = (int) ceil(tspan / K);
	double ans = 0;
	double t1, t2, t3, t4;
	for (int j = 0; j <= lR; j++) {
		t1 = k + j * K - 1;
		t2 = t1 + 1;
		t3 = min(tspan, t1);
		t4 = min(tspan, t2);
		ans += t4 - t3;
		//printf("t3: %f, t4: %f \n", t3, t4);
	}
	return ans;
}



//[[Rcpp::export]]
Rcpp::List FMEM_spa(
	Rcpp::List Time_list,
	Rcpp::List Event_list,
	arma::vec T,
	int K,
	int N,
	int J,
	double radius,
	double converged = 1e-5,
	int itermax = 1000,
	double rho = 100,
	double lam = 1,
	double eta = 1,
	int type = 1
) {

	double gap = 1.0;
	arma::vec u_mu(J, fill::ones);
	arma::mat u_theta(N, K, fill::ones), u_alpha(J, K, fill::ones), u_beta(J, K, fill::ones);
	arma::vec u_mu_old(J, fill::zeros);
	arma::mat u_theta_old(N, K, fill::zeros), u_alpha_old(J, K, fill::zeros), u_beta_old(J, K, fill::zeros);
	arma::mat u_gamma(J, K, fill::ones);
	arma::mat u_gamma_old(J, K, fill::zeros);
	double prior_a = 0.02, prior_b = 2.0;
	arma::mat z_theta(N, K, fill::zeros), z_alpha(J, K, fill::zeros), z_beta(J, K, fill::zeros);
	arma::mat dual_theta(N, K, fill::zeros), dual_alpha(J, K, fill::zeros), dual_beta(J, K, fill::zeros);

	//pre-computation
	double mu_denom = sum(T);
	arma::cube Phi_Arr(N, J, K, fill::zeros);
	for (int i = 0; i < N; i++) {
		arma::rowvec tt = Time_list[i];
		arma::rowvec yy = Event_list[i];
		int ni = tt.n_elem;
		for (int u = 0; u < ni; u++) {
			for (int k = 0; k < K; k++) {
				if(type == 1){
					Phi_Arr(i, yy(u) - 1, k) += fn_Phi_int_R_type1(T(i), tt(u), k + 1, K, radius);	
				}else{
					Phi_Arr(i, yy(u) - 1, k) += fn_Phi_int_R_type2(T(i), tt(u), k + 1, K, radius);	
				}	
			}
		}
	}

	for (int iter = 0; iter < itermax; iter++) {
		arma::vec mu_numer(J, fill::zeros);
		arma::mat theta_numer(N, K, fill::zeros), alpha_numer(J, K, fill::zeros), beta_numer(J, K, fill::zeros), gamma_numer(J, K, fill::zeros);
		arma::mat theta_denom(N, K, fill::zeros), alpha_denom(J, K, fill::zeros), beta_denom(J, K, fill::zeros), gamma_denom(J, K, fill::zeros);

		for (int i = 0; i < N; i++) {
			arma::rowvec Ei = Event_list[i];
			arma::rowvec Ti = Time_list[i];
			int ni = Ei.n_elem;
			arma::cube A(J, J, K, fill::zeros);
			// update phi; inside update u_mu, u_shp...
			for (int j1 = 0; j1 < J; j1++) {
				for (int j2 = 0; j2 < J; j2++) {
					for (int k = 0; k < K; k++) {
						A(j1, j2, k) = u_theta(i, k)*u_alpha(j1, k)*u_beta(j2, k);
					}
				}
			}
			arma::mat M(J, K, fill::zeros);
			for (int j = 0; j < J; j++) {
				for (int k = 0; k < K; k++) {
					M(j, k) = u_theta(i, k)*u_gamma(j, k);
				}
			}

			for (int u = 0; u < ni; u++) {
				double phi0 = u_mu(Ei(u) - 1);
				arma::mat phi(J, K, fill::zeros);
				arma::vec phim(K, fill::zeros);
				double tu = Ti(u);

				if(type == 1){
					int x = (int)floor(tu / K);
					int ku = ceil(tu - x * K);
					if (ku == 0) {
						ku = K;
					}
					// update phi_jk
					for (int v = u; v >= 0; v--) { // may be too much time here, pre-processing it?
						if (tu - Ti(v) > radius)
							break;
						if (ku > 0 && v < u) {
							phi(Ei(v) - 1, ku - 1) += 1;
							if (Ei(v) == Ei(u)) {
								phim(ku - 1) += 1.0;
							}
						}

					}

					int jc = Ei(u) - 1;
					if (ku > 0) {
						for (int j = 0; j < J; j++) {
							phi(j, ku - 1) *= A(j, jc, ku - 1);
						}
						phim(ku - 1) *= M(jc, ku - 1);

						// normalize phi
						double phi_sum = sum(sum(phi)) + phi0 + sum(phim) + 1e-5;
						phi = phi / phi_sum;
						phi0 = phi0 / phi_sum;
						phim = phim / phi_sum;
						// update u_mu, u_shp...	
						mu_numer(jc) += phi0;
						for (int j = 0; j < J; j++) {
							theta_numer(i, ku - 1) += phi(j, ku - 1);
							alpha_numer(j, ku - 1) += phi(j, ku - 1);
							beta_numer(jc, ku - 1) += phi(j, ku - 1);
						}
						theta_numer(i, ku - 1) += phim(ku - 1);
						gamma_numer(jc, ku - 1) += phim(ku - 1);
					}
				} else {
					int jc = Ei(u) - 1;
					for (int v = u; v >= 0; v--) { 
						double tdiff = tu - Ti(v);
						if (tdiff > radius)
							break;
						int x = (int)floor(tdiff / K);
						int kuv = ceil(tdiff - x * K);
						if(kuv == 0){kuv = K;}

						if (kuv > 0 && v < u) {
							phi(Ei(v) - 1, kuv - 1) += 1;
							if (Ei(v) == Ei(u)) {
								phim(kuv - 1) += 1.0;
							}
						}
					}
					for (int j = 0; j < J; j++) {
						for (int k = 0; k < K; k++){
							phi(j, k) *= A(j, jc, k);
						}
					}
					for(int k = 0; k < K; k++){
						phim(k) *= M(jc, k);
					}

					// normalize phi
					double phi_sum = sum(sum(phi)) + phi0 + sum(phim) + 1e-5;
					phi = phi / phi_sum;
					phi0 = phi0 / phi_sum;
					phim = phim / phi_sum;
					mu_numer(jc) += phi0;
					for (int j = 0; j < J; j++) {
						for(int k = 0; k < K; k++){
							theta_numer(i, k) += phi(j, k);
							alpha_numer(j, k) += phi(j, k);
							beta_numer(jc, k) += phi(j, k);
						}		
					}
					for(int k = 0; k < K; k++){
						theta_numer(i, k) += phim(k);
						gamma_numer(jc, k) += phim(k);
					}
				}
				

			}
		}

		//gamma_numer.print();

		//mu_numer.print();
		//theta_numer.print();
		//alpha_numer.print();
		//beta_numer.print();

		// update mu
		u_mu = mu_numer / mu_denom;
		for (int i = 0; i < N; i++) {
			for (int k = 0; k < K; k++) {
				arma::rowvec Phitp = Phi_Arr.slice(k).row(i);
				theta_denom(i, k) = sum(u_beta.col(k))*sum(Phitp*u_alpha.col(k));
				theta_denom(i, k) += sum(Phitp * u_gamma.col(k));
			}
		}
		for (int jtil = 0; jtil < J; jtil++) {
			for (int k = 0; k < K; k++) {
				arma::vec Phitp = Phi_Arr.slice(k).col(jtil);
				alpha_denom(jtil, k) = sum(u_beta.col(k))*sum(u_theta.col(k) % Phitp);
			}
		}
		for (int k = 0; k < K; k++) {
			arma::mat Phitp = Phi_Arr.slice(k);
			for (int j = 0; j < J; j++) {
				beta_denom(j, k) = sum((Phitp*u_alpha.col(k)) % u_theta.col(k));
			}
		}
		for (int k = 0; k < K; k++) {
			arma::mat Phitp = Phi_Arr.slice(k);
			for (int j = 0; j < J; j++) {
				gamma_denom(j, k) = sum(Phitp.col(j) % u_theta.col(k));
			}
		}

		u_gamma = (gamma_numer + prior_a) / (gamma_denom + prior_b);
		if (iter < 15) {
			u_theta = (theta_numer + prior_a) / (theta_denom + prior_b);
			u_alpha = (alpha_numer + prior_a) / (alpha_denom + prior_b);
			u_beta = (beta_numer + prior_a) / (beta_denom + prior_b);

			for (int k = 0; k < K; k++) {
				double l_al = mean(u_alpha.col(k)) + 0.0001;
				double l_be = mean(u_beta.col(k)) + 0.0001;
				double l_the = mean(u_theta.col(k));
				double ftp = cbrt(l_al*l_be*l_the);
				u_gamma.col(k) /= (ftp / l_the);
				u_theta.col(k) *= (ftp / l_the);
				u_alpha.col(k) *= (ftp / l_al);
				u_beta.col(k) *= (ftp) / l_be;
			}


			u_mu = u_mu_old * (1.0 - 1.0 / (iter / eta + 1.0)) + u_mu * 1.0 / (iter / eta + 1.0);
			// u_mu.print();
			u_theta = u_theta_old * (1 - 1.0 / (iter / eta + 1.0)) + u_theta * 1.0 / (iter / eta + 1.0);
			u_alpha = u_alpha_old * (1 - 1.0 / (iter / eta + 1.0)) + u_alpha * 1.0 / (iter / eta + 1.0);
			u_beta = u_beta_old * (1 - 1.0 / (iter / eta + 1.0)) + u_beta * 1.0 / (iter / eta + 1.0);
			u_gamma = u_gamma_old * (1 - 1.0 / (iter / eta + 1.0)) + u_gamma * 1.0 / (iter / eta + 1.0);
		}
		else {
			// update theta
			for (int i = 0; i < N; i++) {
				for (int k = 0; k < K; k++) {
					double atp = theta_numer(i, k);
					double btp = theta_denom(i, k);
					double ztp = z_theta(i, k);
					double utp = dual_theta(i, k);
					u_theta(i, k) = optimizer(atp, btp, ztp, utp, rho);
				}
			}
			// update alpha, beta
			for (int j = 0; j < J; j++) {
				for (int k = 0; k < K; k++) {
					double atp = alpha_numer(j, k);
					double btp = alpha_denom(j, k);
					double ztp = z_alpha(j, k);
					double utp = dual_alpha(j, k);
					u_alpha(j, k) = optimizer(atp, btp, ztp, utp, rho);
					atp = beta_numer(j, k);
					btp = beta_denom(j, k);
					ztp = z_beta(j, k);
					utp = dual_beta(j, k);
					u_beta(j, k) = optimizer(atp, btp, ztp, utp, rho);
				}
			}

			for (int k = 0; k < K; k++) {
				double l_al = mean(u_alpha.col(k)) + 0.0001;
				double l_be = mean(u_beta.col(k)) + 0.0001;
				double l_the = mean(u_theta.col(k));
				double ftp = cbrt(l_al*l_be*l_the);
				u_gamma.col(k) /= (ftp / l_the);
				u_theta.col(k) *= (ftp / l_the);
				u_alpha.col(k) *= (ftp / l_al);
				u_beta.col(k) *= (ftp) / l_be;
			}





			// update z
			double tune = lam / rho;
			for (int i = 0; i < N; i++) {
				for (int k = 0; k < K; k++) {
					double tp = u_theta(i, k) + dual_theta(i, k);
					if (tp > tune)
						z_theta(i, k) = tp - tune;
					else
						z_theta(i, k) = 0;
					
				}
			}
			// update alpha, beta
			for (int j = 0; j < J; j++) {
				for (int k = 0; k < K; k++) {
					double tp = u_alpha(j, k) + dual_alpha(j, k);
					if (tp > tune)
						z_alpha(j,k) = tp - tune;
					else
						z_alpha(j,k) = 0;
					tp = u_beta(j, k) + dual_beta(j, k);
					if (tp > tune)
						z_beta(j,k) = tp - tune;
					else
						z_beta(j, k) = 0;
				}
			}

			// update dual 
			dual_theta = dual_theta + (u_theta - z_theta)/rho;  // should be dual_theta = dual_theta + (u_theta - z_theta)?
			dual_alpha = dual_alpha + (u_alpha - z_alpha)/rho;
			dual_beta = dual_beta + (u_beta - z_beta)/rho;


			u_mu = u_mu_old * (1.0 - 1.0 / (iter / eta + 1.0)) + u_mu * 1.0 / (iter / eta + 1.0);
			// u_mu.print();
			u_theta = u_theta_old * (1 - 1.0 / (iter / eta + 1.0)) + u_theta * 1.0 / (iter / eta + 1.0);
			u_alpha = u_alpha_old * (1 - 1.0 / (iter / eta + 1.0)) + u_alpha * 1.0 / (iter / eta + 1.0);
			u_beta = u_beta_old * (1 - 1.0 / (iter / eta + 1.0)) + u_beta * 1.0 / (iter / eta + 1.0);
			u_gamma = u_gamma_old * (1 - 1.0 / (iter / eta + 1.0)) + u_gamma * 1.0 / (iter / eta + 1.0);
		}
		
		


		//gap = abs(u_mu - u_mu_old).max();
		double gap1 = abs(u_mu - u_mu_old).max();
		double gap2 = abs(u_alpha - u_alpha_old).max();
		double gap3 = abs(u_beta - u_beta_old).max();
		double gap4 = abs(u_gamma - u_gamma_old).max();
		gap = max(gap4, max(gap1, max(gap2, gap3)));
		if (gap < converged) {
			break;
		}
		if(iter % 1 == 0){
			printf("Iteration: %d, gap: %f \n", iter, gap);
		}
		
		//u_mu.print();

		//assignment
		u_mu_old = u_mu;
		u_theta_old = u_theta;
		u_alpha_old = u_alpha;
		u_beta_old = u_beta;
		u_gamma_old = u_gamma;
	}

	// return parameters
	return Rcpp::List::create(Rcpp::Named("mu") = u_mu,
		Rcpp::Named("theta") = u_theta, Rcpp::Named("alpha") = u_alpha, Rcpp::Named("beta") = u_beta, 
		Rcpp::Named("ztheta") = z_theta, Rcpp::Named("zalpha") = z_alpha, Rcpp::Named("zbeta") = z_beta,
		Rcpp::Named("dutheta") = dual_theta, Rcpp::Named("dualpha") = dual_alpha, Rcpp::Named("dubeta") = dual_beta,  Rcpp::Named("gamma") = u_gamma
	);
}
