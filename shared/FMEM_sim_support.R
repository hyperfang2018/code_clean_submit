LamMax <- function(t_current, tvec, yvec, A){
	# Function: compute the maximum possible intensity in [t_current, ...]
	# tvec: past event times
	# yvec: past event types
	# A: cofficients array, dim: J, J, K; first is beta-dim, second is alpha-dim
	J <- dim(A)[1]
	K <- dim(A)[3]
	res <- 0
  	ly <- length(yvec)
  	for(u in 1:ly){
  		# Assume that impact varphi has maximum possible value 1.
    	Au <- as.matrix(A[,yvec[u],],J,K)
    	res <- res + max(colSums(Au))
  	}
  	return(res)
}

ImpactValue <- function(t1, t2, jtype, A, Radius, type = 1){
	J <- dim(A)[1]
	K <- dim(A)[3]
	if(t1 - t2 >= Radius){
		return(rep(0,J))
	}
	# two possible choices
	if(type == 1){
		k <- ceiling(t1%%K)  # impact 1
	}else{
		k <- ceiling((t1 - t2)%%K)  # impact 2
	}
	return(A[,jtype,k])
}

LamValue <- function(t_current, tvec, yvec, A, Radius, type = 1){
	# Function: return a J-vector of intensity.
	J <- dim(A)[1]
	K <- dim(A)[3]
	res <- 0
  	ly <- length(tvec)
  	for(u in 1:ly){
  		tu <- tvec[u]
  		eu <- yvec[u]
    	res <- res + ImpactValue(t_current, tu, eu, A, Radius, type)
  	}
  	return(res)
}



GeneratePath <- function(T, mu, A, Radius, type = 1){
	# Function: generate event and time sequences for a single subject.
	# T: total time horizon
	# mu: baseline vector, J
	# A: cofficient array, J * J * K
	# Radius: support length of impact function

	# we first create empty event and time vectors.
	max_event_num <- ceiling(T*3) 
	yy <- rep(NA, max_event_num)
	tt <- rep(NA, max_event_num)
	event_count <- 0 # set event number to zero.
	t_current <- 0 # current event time, initial is zero.

	# generate the event one by one
	while(t_current < T){
		if(event_count %% 500 == 0){
			# print(paste0("current-time: ", t_current))
		}
		if(event_count == 0){
			# generate the first event.
			lam_base <- sum(mu)
		    t <- rexp(1,lam_base)
		    t_current <- t_current + t
		    event_count <- event_count + 1
		    tt[event_count] <- t_current
		    j <- which(rmultinom(1,1,mu) == 1)
		    yy[event_count] <- j
		}else{
			# generate the non-first event
			flag <- 0;
      		tp <- t_current;  # tp is used for recording next generated time, rejection sampling.
      		tgap <- tp - tt;
      		indu <- which(tgap <= Radius);
     	 	tvec <- tt[indu]
      		yvec <- yy[indu]
		    if(length(indu) == 0){
		    	lam_base <- sum(mu)
		    }else{
		    	lam_base <- LamMax(tp, tvec, yvec, A) + sum(mu)
		    }
		    while(flag == 0){
		    	# rejection sampling
		    	t <- rexp(1,lam_base);
		    	tp <- tp + t;
		    	tgap <- tp - tt;
		    	indu <- which(tgap <= Radius)
		    	yvec <- yy[indu];
		    	tvec <- tt[indu];
		        if(length(indu) == 0){
		        	lam_t <- sum(mu)
		        }else{
		        	lvec <- LamValue(tp, tvec, yvec, A, Radius, type)
		        	lam_t <- sum(mu) + sum(lvec);
		        }
		        u <- runif(1)
		        if(u < lam_t/lam_base){
		        	flag <- 1
		        	t_current <- tp
		        	event_count <- event_count + 1

		        	# generate event type
		        	if(length(tvec) == 0){
        				lam_t_vec <- mu
		      		}else{
		        		lvec <- LamValue(tp, tvec, yvec, A, Radius, type)
		        		lam_t_vec <- mu + lvec;
		      		}
		      		j <- which(rmultinom(1,1,lam_t_vec) == 1);
		      		yy[event_count] <- j
		      		tt[event_count] <- tp

		        }
		    }


		    # event_count <- event_count + 1

		    # # generate event type
		    # tgap <- tp - tt;
      # 		indu <- which(tgap <= K)
      # 		yvec <- yy[indu];
      # 		tvec <- tt[indu];
      # 		if(length(tvec) == 0){
      #   		lam_t_vec <- mu
      # 		}else{
      #   		lvec <- LamValue(tp, tvec, yvec, A, Radius, type)
      #   		lam_t_vec <- mu + lvec;
      # 		}
      # 		j <- which(rmultinom(1,1,lam_t_vec) == 1);
      # 		yy[event_count] <- j
      # 		tt[event_count] <- tp
		}
	}
	yy <- yy[1:(event_count-1)]
	tt <- tt[1:(event_count-1)]
	obs <- list("event" = yy, "time" = tt)
	print("number of events: ")
	print(event_count-1)
	return(obs)
}



DataGenerator <- function(T, m, J, K, Radius, type = 1, sparse = 0, random = 0){
	# Set your true parameter here
	if(!(random %in% c(0, 1))){
		stop("random must be either 0 or 1.")
	}

	mu <- rep(0.1, J)

	if(random == 1){
		# random
		theta <- matrix(runif(m*K)*0.8, m, K) / K^(1/2.5)
		alpha <- matrix(runif(J*K)*1/(2*J) + 1/(2*J), J, K) / K^(1/2.5)
		beta <- matrix(runif(J*K)*1/(2*J) + 1/(2*J), J, K) / K^(1/2.5)
		gamma <- matrix(runif(J*K)*0.1 + 0.05, J, K) 
	}else{
		# deterministic
		theta <- matrix(runif(m*K)*0.5 + 0.25, m, K) / K^(1/2.5)
		alpha <- matrix(rep(0.5/J, J*K), J, K) / K^(1/2.5)
		beta <- matrix(rep(0.5/J, J*K), J, K) / K^(1/2.5)
		# gamma <- matrix(0., J, K) 
		gamma <- matrix(runif(J*K)*0.1 + 0.1, J, K) 
	}

	# # sparse
	# if(sparse){
	# 	mu <- rep(0.1/sqrt(J), J)
	# 	theta <- matrix(rep(0.8, m*K), m, K) / K^(1/3)
	# 	alpha <- matrix(0,J,K)
	# 	alpha[1:5,] <- matrix(rep(0.2, 5*K), 5, K) / K^(1/3)
	# 	beta <- matrix(0,J,K)
	# 	beta[c((J-4):J),] <- matrix(rep(0.2, 5*K), 5, K) / K^(1/3)
	# 	gamma <- matrix(0.2, J, K) 
	# }


   # sparse
	if(sparse){
		mu <- rep(0.1/sqrt(J), J)
		if(random == 1){
			# random
			theta <- matrix(runif(m*K)*0.8, m, K) / K^(1/2.5)
			alpha <- matrix(runif(J*K)*1/(2*J) + 1/(2*J), J, K) / K^(1/2.5)
			beta <- matrix(runif(J*K)*1/(2*J) + 1/(2*J), J, K) / K^(1/2.5)
			gamma <- matrix(runif(J*K)*0.1 + 0.05, J, K) 
		}else{
			# deterministic
			theta <- matrix(rep(0.8, m*K), m, K) / K^(1/2.5)
			alpha <- matrix(0,J,K)
			alpha[1:5,] <- matrix(rep(0.2, 5*K), 5, K) / K^(1/2.5)
			beta <- matrix(0,J,K)
			beta[c((J-4):J),] <- matrix(rep(0.2, 5*K), 5, K) / K^(1/2.5)
			gamma <- matrix(0.2, J, K) 
		}
	}




	EventList <- list(m)
	TimeList <- list(m)

	for(i in 1:m){
		# compute cofficient A
		A <- array(0,c(J,J,K))
		Asum <- matrix(0,J,J)
  		for(j1 in 1:J){
    		for(j2 in 1:J){
      			for(k in 1:K){
        			A[j1,j2,k] <- (alpha[j2,k]*beta[j1,k] + (j1 == j2) * gamma[j1,k])*theta[i,k]
      			}
    		}
  		}
  		for(k in 1:K){
  			Asum <- Asum + A[,,k]
  		}
  		print(max(colSums(Asum)))
  		print(max(rowSums(Asum)))
  		
  		obs <- GeneratePath(T, mu, A, Radius, type)
  		EventList[[i]] <- obs$event
  		TimeList[[i]] <- obs$time
  		print("-----generation ID-----")
  		print(i)
	}

	# rescaling for true parameter

	for(k in 1:K){
		theta.norm <- mean(abs(theta[,k]))
		alpha.norm <- mean(abs(alpha[,k]))
		beta.norm <- mean(abs(beta[,k]))
		norm <- (theta.norm * alpha.norm * beta.norm)^(1/3)
		theta[,k] <- theta[,k] * norm / theta.norm
		alpha[,k] <- alpha[,k] * norm / alpha.norm
		beta[,k] <- beta[,k] * norm / beta.norm
		gamma[,k] <- gamma[,k] * theta.norm / norm
	}

	meta.data <- list("data" = list("event" = EventList, "time" = TimeList), 
		"parameter" = list("mu" = mu, "alpha" = alpha, "beta" = beta, "gamma" = gamma, "theta" = theta))
	return(meta.data)
}




EvalDiff <- function(T, J, mu1, A1, mu2, A2, Radius, type = 1){
	obs1 <- GeneratePath(T, mu1, A1, Radius, type)
	obs2 <- GeneratePath(T, mu2, A2, Radius, type)
	diff <- 0
	for(j in 1:J){
		tvec1 <- obs1$time[which(obs1$event == j)]
		tvec2 <- obs2$time[which(obs2$event == j)]
		Tnumber <- floor(T)
		count.vec1 <- rep(0,Tnumber)
		count.vec2 <- rep(0,Tnumber)
		for(t in 1:T){
			count.vec1[t] <- sum((tvec1 < (t+1))* (tvec1 >= t))
			count.vec2[t] <- sum((tvec2 < (t+1))* (tvec2 >= t))
		}
		diff <- diff + sum((sqrt(count.vec1) - sqrt(count.vec2))^2)
	}
	return(diff)
} 


LambdaDiff <- function(para1, para2, T, m, J, K, Radius, type = 1){
	# para1 (para2) is a list of mu, theta, alpha, beta, gamma
	diffvec <- rep(0,m)
	for(i in 1:m){
		A1 <- array(0,c(J,J,K))
  		for(j1 in 1:J){
    		for(j2 in 1:J){
      			for(k in 1:K){
        			A1[j1,j2,k] <- (para1$alpha[j2,k]*para1$beta[j1,k] + (j1 == j2) * para1$gamma[j1,k]) * para1$theta[i,k]
      			}
    		}
  		}
  		A2 <- array(0,c(J,J,K))
  		for(j1 in 1:J){
    		for(j2 in 1:J){
      			for(k in 1:K){
        			A2[j1,j2,k] <- (para2$alpha[j2,k]*para2$beta[j1,k] + (j1 == j2) * para2$gamma[j1,k]) * para2$theta[i,k]
      			}
    		}
  		}
  		diffvec[i] <- EvalDiff(T, J, para1$mu, A1, para2$mu, A2, Radius, type)
	} 
	diff.avg <- sum(diffvec) / m / J / T
	res <- list("diff" = diff.avg, "diffvec" = diffvec)
	return(res)
}