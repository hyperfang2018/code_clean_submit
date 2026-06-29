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
	if(!found) {
		stop(
			"Cannot find code_clean_submit root.\n",
			"Run: setwd('.../code_clean_submit'); source('real_data/01_train.R')",
			call. = FALSE
		)
	}
}

paths <- init_project_paths("real_data")
source_shared_training(paths$shared_dir)

# ------------------------------------------------------------------
# User settings
# ------------------------------------------------------------------
datasets_to_run <- c("iptv", "lastfm")   # choices: "iptv", "lastfm"
percent <- 0.8
itermax <- 200                           # paper setting; use 10 for a quick smoke test
K <- 24
Radius <- K
fmem_lam <- 0.01
fmem_type <- 2
converged <- 1e-5
result_dir <- file.path(paths$script_dir, "results")

train_one_dataset <- function(dataset) {
	if(dataset == "iptv") {
		data_path <- file.path(paths$data_dir, "iptv.rds")
		assert_path_exists(data_path, "IPTV data (iptv.rds)")
		data <- readRDS(data_path)
		data <- DataValidate(data)
		data.train <- TrainSplit(data, percent)
		J <- 16
		out_dir <- file.path(result_dir, "iptv")
		save_name <- paste0(percent * 100, ".RDS")
		fit_mmhp <- TRUE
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
		out_dir <- file.path(result_dir, "lastfm")
		save_name <- paste0(percent * 100, "-shift.RDS")
		fit_mmhp <- FALSE
	}

	if(!exists("out_dir")) {
		stop("Unknown dataset: ", dataset)
	}

	dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

	Tvec <- data.train$t_pred_start
	Time_list <- data.train$time
	Event_list <- data.train$event
	m <- length(Tvec)

	cat("\n===== Training ", dataset, " =====\n", sep = "")
	cat("Users:", m, " Event types J:", J, " K:", K, " itermax:", itermax, "\n")

	start_time <- Sys.time()
	res.fmem2 <- FMEM_spa(
		Time_list, Event_list, Tvec, K, m, J, Radius,
		converged = converged, lam = fmem_lam, type = fmem_type, itermax = itermax
	)
	time.fmem2 <- Sys.time() - start_time

	start_time <- Sys.time()
	res.drpf <- DRPF_real(
		Time_list, Event_list, Tvec, K, m, J, Radius,
		converged = converged, itermax = itermax, est_type = 0
	)
	time.drpf <- Sys.time() - start_time

	res.mmhp <- NULL
	time.mmhp <- NULL
	if(fit_mmhp) {
		start_time <- Sys.time()
		res.mmhp <- mmhp_real(
			Time_list, Event_list, Tvec, K, m, J, Radius,
			converged = converged, itermax = itermax
		)
		time.mmhp <- Sys.time() - start_time
	}

	if(dataset == "iptv") {
		res.save <- list(
			"fmem2" = res.fmem2,
			"drpf" = res.drpf,
			"mmhp" = res.mmhp
		)
		save_path <- file.path(out_dir, save_name)
		saveRDS(res.save, save_path)
	}

	if(dataset == "lastfm") {
		fmem_save <- list("fmem2" = res.fmem2)
		drpf_save <- list("drpf" = res.drpf)
		saveRDS(fmem_save, file.path(out_dir, save_name))
		saveRDS(drpf_save, file.path(out_dir, paste0(percent * 100, "-drpf-shift.RDS")))
		save_path <- file.path(out_dir, save_name)
	}

	cat("Saved training output to:", save_path, "\n")
	cat("FMEM time:", format(time.fmem2), " DRPF time:", format(time.drpf), "\n")
	if(!is.null(time.mmhp)) {
		cat("MMHP time:", format(time.mmhp), "\n")
	}

	invisible(list("dataset" = dataset, "save_path" = save_path))
}

for(dataset in datasets_to_run) {
	train_one_dataset(dataset)
}

cat("\nTraining finished.\n")
