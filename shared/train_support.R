

# get the training set
TrainSplit <- function(data, percent){
	data.train <- list()
	data.train$time <- list()
	data.train$event <- list()
	m <- length(data$time)
	t_pred_start <- rep(0,m)
	t_end <- rep(0,m)
	for(i in 1:m){
		tt <- data$time[[i]]
		tmax.i <- max(tt)
		t_pred_start[i] <- floor(percent * tmax.i)
		t_end[i] <- ceiling(tmax.i)
		idx <- which(tt <= t_pred_start[i])
		data.train$time[[i]] <- tt[idx]
		data.train$event[[i]] <- data$event[[i]][idx]
	}
	data.train$t_pred_start <- t_pred_start
	data.train$t_end <- t_end
	return(data.train)
}



DataValidate <- function(data){
	data.val <- list()
	data.val$time <- list()
	data.val$event <- list()
	m <- length(data$time)
	for(i in 1:m){
		tt <- data$time[[i]]
		idx <- which(tt < 0)
		if(length(idx) > 0){
			tt <- tt[-idx]
			data.val$time[[i]] <- tt
			data.val$event[[i]] <- data$event[[i]][-idx]
		}else{
			data.val$time[[i]] <- tt
			data.val$event[[i]] <- data$event[[i]] 
		}
	}
	return(data.val)
}



# =========================
# didicate for last.fm
# =========================



# shift time of lastfm data set, since the starting time is different.
DataShift <- function(data){
	data.shift <- list()
	data.shift$time <- list()
	data.shift$event <- list()
	m <- length(data$time)
	for(i in 1:m){
		tt <- data$time[[i]]
		t.offset <- tt[1] - tt[1] %% 24
		data.shift$time[[i]] <- tt - t.offset
		data.shift$event[[i]] <- data$event[[i]]
	}
	return(data.shift)
}



# checking the maximum gap time to distinguish whether a user is inactive for some time.

CheckGapTime <- function(data){
	m <- length(data$time)
	gap.max.vec <- rep(0, m)
	time.max <- rep(0,m)
	event.num <- rep(0,m)
	for(i in 1:m){
		tt <- data$time[[i]]
		ni <- length(tt)
		tgap <- tt[2:ni] - tt[1:(ni-1)]
		gap.max.vec[i] <- max(tgap)
		time.max[i] <- tt[ni]
		event.num[i] <- ni
	}
	return(list("gap" = gap.max.vec, "tend" = time.max, "num" = event.num))
}




DataActive <- function(data, idx){
	m <- length(data$time)
	data.active <- list()
	data.active$time <- list()
	data.active$event <- list()
	count <- 0
	for(i in 1:m){
		if(length(intersect(idx,i))){
			count <- count + 1
			data.active$time[[count]] <- data$time[[i]]
			data.active$event[[count]] <- data$time[[i]]
		}
	}
	return(data.active)
}




# Transfer Time to week-based


# get the training set
Day2Week <- function(Time_list){
	Time_list2 <- list()
	m <- length(Time_list)
	for(i in 1:m){
		Time_list2[[i]] <- Time_list[[i]] / 24
	}
	return(Time_list2)
}