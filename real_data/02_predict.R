library(Rcpp)
library(RcppArmadillo)

{
	dir <- normalizePath(getwd())
	found <- FALSE
	for(i in 1:10) {
		load_path <- file.path(dir, "shared", "load_project.R")
		if(file.exists(load_path)) {
			source(load_path)
			found <- TRUE
			break
		}
		parent <- dirname(dir)
		if(parent == dir) break
		dir <- parent
	}
	if(!found) stop("Cannot find code_clean_submit root.", call. = FALSE)
}

paths <- init_project_paths("real_data")
source_shared_prediction(paths$shared_dir)

percent <- 0.8
datasets_to_run <- c("iptv", "lastfm")   # choices: "iptv", "lastfm"
n.top <- 5
resolution.vec <- c(1, 2, 4, 8, 24)
save_prediction_result <- TRUE
result_dir <- file.path(paths$script_dir, "results")
output_dir <- file.path(paths$script_dir, "results")

load_dataset_config <- function(dataset, percent) {
	if(dataset == "iptv") {
		data_path <- file.path(paths$data_dir, "iptv.rds")
		assert_path_exists(data_path, "IPTV data (iptv.rds)")
		data <- readRDS(data_path)
		data <- DataValidate(data)
		data.train <- TrainSplit(data, percent)

		return(list(
			"dataset" = dataset,
			"data" = data,
			"data.train" = data.train,
			"J" = 16,
			"K" = 24,
			"radius" = 24,
			"t_start_pred" = data.train$t_pred_start,
			"t_end" = sapply(data$time, max),
			"event_cols" = 1:16,
			"model_dir" = file.path(result_dir, "iptv"),
			"output_dir" = file.path(output_dir, "iptv"),
			"compare_mmhp" = TRUE
		))
	}

	if(dataset == "lastfm") {
		data_path <- file.path(paths$data_dir, "lasftm_pad.rds")
		artname_path <- file.path(paths$data_dir, "art_name.rds")
		assert_path_exists(data_path, "Last.fm data (lasftm_pad.rds)")
		assert_path_exists(artname_path, "Last.fm artist popularity (art_name.rds)")
		data <- readRDS(data_path)
		data <- DataValidate(data)
		data <- DataShift(data)
		data.train <- TrainSplit(data, percent)
		art_pop <- readRDS(artname_path)
		J <- sum(art_pop > 10000) + 1

		return(list(
			"dataset" = dataset,
			"data" = data,
			"data.train" = data.train,
			"J" = J,
			"K" = 24,
			"radius" = 24,
			"t_start_pred" = data.train$t_pred_start,
			"t_end" = data.train$t_pred_start + 120,
			"event_cols" = 1:(J - 1),
			"model_dir" = file.path(result_dir, "lastfm"),
			"output_dir" = file.path(output_dir, "lastfm"),
			"compare_mmhp" = FALSE
		))
	}

	stop("Unknown dataset: ", dataset)
}

load_model_results <- function(dataset, model_dir, percent, compare_mmhp = TRUE) {
	percent_name <- percent * 100

	if(dataset == "iptv") {
		model_path <- file.path(model_dir, paste0(percent_name, ".RDS"))
		assert_path_exists(model_path, paste0("IPTV trained models (", basename(model_path), ")"))
		res.save <- readRDS(model_path)
		models <- list(
			"fmem" = res.save$fmem2,
			"drpf" = res.save$drpf,
			"mmhp" = res.save$mmhp
		)
	}

	if(dataset == "lastfm") {
		fmem_path <- file.path(model_dir, paste0(percent_name, "-shift.RDS"))
		drpf_path <- file.path(model_dir, paste0(percent_name, "-drpf-shift.RDS"))
		assert_path_exists(fmem_path, paste0("Last.fm FMEM models (", basename(fmem_path), ")"))
		assert_path_exists(drpf_path, paste0("Last.fm DRPF models (", basename(drpf_path), ")"))
		res.fmem.save <- readRDS(fmem_path)
		res.drpf.save <- readRDS(drpf_path)
		models <- list(
			"fmem" = res.fmem.save$fmem2,
			"drpf" = res.drpf.save$drpf,
			"mmhp" = NULL
		)
	}

	required <- c("fmem", "drpf")
	if(compare_mmhp) {
		required <- c(required, "mmhp")
	}

	missing_models <- required[sapply(models[required], is.null)]
	if(length(missing_models) > 0) {
		stop(
			"Missing model(s) for ", dataset, ": ",
			paste(missing_models, collapse = ", "),
			". Run real_data/01_train.R first or copy trained RDS files into real_data/results/."
		)
	}

	models
}

count_top_matches <- function(pred_mat, count_mat, event_cols, resolution.vec, n.top) {
	match_count <- matrix(0, length(resolution.vec), n.top)
	valid_window <- rep(0, length(resolution.vec))

	for(res.id in seq_along(resolution.vec)) {
		resolution <- resolution.vec[res.id]
		n_interval <- nrow(count_mat)
		n_window <- floor(n_interval / resolution)

		if(n_window == 0) {
			next
		}

		match_tab <- matrix(0, n_window, n.top)
		n_zero_window <- 0

		for(nn in 1:n_window) {
			nns <- (resolution * (nn - 1) + 1):(resolution * nn)
			pred_top <- order(colSums(pred_mat[nns, event_cols, drop = FALSE]), decreasing = TRUE)
			counts <- colSums(count_mat[nns, event_cols, drop = FALSE])
			true_top <- which(counts == max(counts))

			for(top in 1:n.top) {
				match_tab[nn, top] <- length(intersect(pred_top[1:top], true_top)) > 0
			}

			if(max(counts) == 0) {
				n_zero_window <- n_zero_window + 1
			}
		}

		match_count[res.id, ] <- colSums(match_tab) - n_zero_window
		valid_window[res.id] <- n_window - n_zero_window
	}

	list("match_count" = match_count, "valid_window" = valid_window)
}

predict_one_user <- function(i, config, models, n.top, resolution.vec) {
	tt <- config$data$time[[i]]
	yy <- config$data$event[[i]]
	t_start <- config$t_start_pred[i]
	t_end <- config$t_end[i]
	J <- config$J
	K <- config$K
	radius <- config$radius

	count_mat <- empirical_count(tt, yy, t_start, t_end, J)

	pred_mat.fmem <- predict_path_fmem(
		i - 1, tt, yy, t_start, t_end, J, radius,
		models$fmem$mu, models$fmem$theta, models$fmem$alpha,
		models$fmem$beta, models$fmem$gamma, K, type = 2
	)
	pred_mat.drpf <- predict_path_drpf(
		i - 1, tt, yy, t_start, t_end, J, radius,
		models$drpf$theta, models$drpf$alpha, models$drpf$a,
		models$drpf$sigma, K
	)

	result <- list(
		"fmem" = count_top_matches(pred_mat.fmem, count_mat, config$event_cols, resolution.vec, n.top),
		"drpf" = count_top_matches(pred_mat.drpf, count_mat, config$event_cols, resolution.vec, n.top)
	)

	if(config$compare_mmhp) {
		pred_mat.mmhp <- predict_path_mmhp(
			i - 1, tt, yy, t_start, t_end, J, radius,
			models$mmhp$mu, models$mmhp$A[, , i], models$mmhp$G, K
		)
		result$mmhp <- count_top_matches(pred_mat.mmhp, count_mat, config$event_cols, resolution.vec, n.top)
	}

	result
}

run_prediction <- function(dataset, percent, n.top, resolution.vec) {
	config <- load_dataset_config(dataset, percent)
	models <- load_model_results(dataset, config$model_dir, percent, config$compare_mmhp)
	if(n.top > length(config$event_cols)) {
		stop("n.top cannot be larger than the number of evaluated event types.")
	}

	m <- length(config$data$time)
	method_names <- c("fmem", "drpf")
	if(config$compare_mmhp) {
		method_names <- c(method_names, "mmhp")
	}

	total_count <- setNames(
		lapply(method_names, function(x) matrix(0, length(resolution.vec), n.top)),
		method_names
	)
	total_window <- rep(0, length(resolution.vec))
	user_result <- vector("list", m)

	for(i in 1:m) {
		user_result[[i]] <- predict_one_user(i, config, models, n.top, resolution.vec)

		for(method in method_names) {
			total_count[[method]] <- total_count[[method]] + user_result[[i]][[method]]$match_count
		}
		total_window <- total_window + user_result[[i]]$fmem$valid_window

		cat(dataset, ": finished user", i, "/", m, "\n")
	}

	ratio <- lapply(method_names, function(method) {
		tab <- total_count[[method]] / total_window
		colnames(tab) <- paste0("top", 1:n.top)
		rownames(tab) <- paste0("resolution", resolution.vec)
		tab
	})
	names(ratio) <- method_names

	result <- list(
		"dataset" = dataset,
		"percent" = percent,
		"n.top" = n.top,
		"resolution.vec" = resolution.vec,
		"total_count" = total_count,
		"total_window" = total_window,
		"ratio" = ratio,
		"user_result" = user_result
	)

	cat("\nMain hourly prediction result for", dataset, "(resolution = 1 hour):\n")
	print(ratio$fmem)

	dir.create(config$output_dir, recursive = TRUE, showWarnings = FALSE)
	if(save_prediction_result) {
		save_path <- file.path(config$output_dir, paste0("pred-", percent * 100, "-clean.RDS"))
		saveRDS(result, save_path)
		cat("Saved prediction result to:", save_path, "\n")
	}

	result
}

prediction_results <- list()
for(dataset in datasets_to_run) {
	prediction_results[[dataset]] <- run_prediction(dataset, percent, n.top, resolution.vec)
}

cat("\nPrediction finished.\n")
