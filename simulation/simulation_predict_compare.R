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

paths <- init_project_paths("simulation")
source_shared_simulation(paths$shared_dir)

# Compare FMEM, DRPF, and MMHP on simulated data by one-hour top-k matching.
percent <- 0.8
days <- 7 * 4 * 3
T <- 24 * days
m.fixed <- 30
J.grid <- c(8, 16, 32, 64)
K.grid <- c(6, 12, 24)
n.repeat <- 10
type.kernel <- 2
sparse <- 0
random <- 0
n.top <- 5
itermax <- 50
converged <- 1e-5
fmem_lam <- 0
save_result <- TRUE
save_dir <- file.path(paths$script_dir, "results")
base_seed <- 20260608

quick_test <- identical(tolower(Sys.getenv("QUICK_TEST", "false")), "true")
if(quick_test) {
	cat("QUICK_TEST=true: running a single small setting with one replicate.\n")
	J.grid <- c(8)
	K.grid <- c(6)
	n.repeat <- 1
	itermax <- 20
}

hourly_top_match <- function(pred_mat, count_mat, n.top) {
	n_interval <- nrow(count_mat)
	match_mat <- matrix(NA, n_interval, n.top)
	true_top <- rep(NA_integer_, n_interval)
	pred_top <- matrix(NA_integer_, n_interval, n.top)

	if(n_interval == 0) {
		return(list(
			"match" = match_mat,
			"true_top" = true_top,
			"pred_top" = pred_top,
			"n_valid" = rep(0, n.top),
			"n_match" = rep(0, n.top),
			"ratio" = rep(NA_real_, n.top)
		))
	}

	for(nn in 1:n_interval) {
		counts <- count_mat[nn, ]
		if(max(counts) == 0) {
			next
		}

		true_types <- which(counts == max(counts))
		pred_order <- order(pred_mat[nn, ], decreasing = TRUE)
		true_top[nn] <- true_types[1]

		for(top in 1:n.top) {
			pred_types <- pred_order[1:top]
			pred_top[nn, top] <- pred_types[top]
			match_mat[nn, top] <- length(intersect(pred_types, true_types)) > 0
		}
	}

	list(
		"match" = match_mat,
		"true_top" = true_top,
		"pred_top" = pred_top,
		"n_valid" = colSums(!is.na(match_mat)),
		"n_match" = colSums(match_mat, na.rm = TRUE),
		"ratio" = colMeans(match_mat, na.rm = TRUE)
	)
}

safe_ratio <- function(n_match, n_valid) {
	ifelse(n_valid > 0, n_match / n_valid, NA_real_)
}

evaluate_models <- function(data, data.train, res.fmem, res.drpf, res.mmhp, J, K, Radius, type.kernel, n.top) {
	m <- length(data$time)
	t_start_pred <- data.train$t_pred_start
	t_end <- data.train$t_end

	user_result <- vector("list", m)
	total_valid.fmem <- rep(0, n.top)
	total_valid.drpf <- rep(0, n.top)
	total_valid.mmhp <- rep(0, n.top)
	total_match.fmem <- rep(0, n.top)
	total_match.drpf <- rep(0, n.top)
	total_match.mmhp <- rep(0, n.top)

	for(i in 1:m) {
		tt <- data$time[[i]]
		yy <- data$event[[i]]

		if(t_end[i] <= t_start_pred[i]) {
			user_result[[i]] <- list("fmem" = NULL, "drpf" = NULL, "mmhp" = NULL)
			next
		}

		count_mat <- empirical_count(tt, yy, t_start_pred[i], t_end[i], J)
		pred_mat.fmem <- predict_path_fmem(
			i - 1, tt, yy, t_start_pred[i], t_end[i], J, Radius,
			res.fmem$mu, res.fmem$theta, res.fmem$alpha, res.fmem$beta,
			res.fmem$gamma, K, type = type.kernel
		)
		pred_mat.drpf <- predict_path_drpf(
			i - 1, tt, yy, t_start_pred[i], t_end[i], J, Radius,
			res.drpf$theta, res.drpf$alpha, res.drpf$a, res.drpf$sigma, K
		)
		pred_mat.mmhp <- predict_path_mmhp(
			i - 1, tt, yy, t_start_pred[i], t_end[i], J, Radius,
			res.mmhp$mu, res.mmhp$A[, , i], res.mmhp$G, K
		)

		fmem.eval <- hourly_top_match(pred_mat.fmem, count_mat, n.top)
		drpf.eval <- hourly_top_match(pred_mat.drpf, count_mat, n.top)
		mmhp.eval <- hourly_top_match(pred_mat.mmhp, count_mat, n.top)

		total_valid.fmem <- total_valid.fmem + fmem.eval$n_valid
		total_valid.drpf <- total_valid.drpf + drpf.eval$n_valid
		total_valid.mmhp <- total_valid.mmhp + mmhp.eval$n_valid
		total_match.fmem <- total_match.fmem + fmem.eval$n_match
		total_match.drpf <- total_match.drpf + drpf.eval$n_match
		total_match.mmhp <- total_match.mmhp + mmhp.eval$n_match

		user_result[[i]] <- list(
			"fmem" = fmem.eval,
			"drpf" = drpf.eval,
			"mmhp" = mmhp.eval
		)

		cat("Finished prediction evaluation for user", i, "/", m, "\n")
	}

	detail <- data.frame(
		"top" = rep(1:n.top, 3),
		"method" = rep(c("FMEM_spa", "DRPF_real", "MMHP_real"), each = n.top),
		"n_match" = c(total_match.fmem, total_match.drpf, total_match.mmhp),
		"n_valid_hour" = c(total_valid.fmem, total_valid.drpf, total_valid.mmhp),
		"match_ratio" = c(
			safe_ratio(total_match.fmem, total_valid.fmem),
			safe_ratio(total_match.drpf, total_valid.drpf),
			safe_ratio(total_match.mmhp, total_valid.mmhp)
		)
	)

	summary <- data.frame(
		"method" = c("FMEM_spa", "DRPF_real", "MMHP_real"),
		rbind(
			safe_ratio(total_match.fmem, total_valid.fmem),
			safe_ratio(total_match.drpf, total_valid.drpf),
			safe_ratio(total_match.mmhp, total_valid.mmhp)
		),
		check.names = FALSE
	)
	colnames(summary) <- c("method", paste0("match_ratio_", 1:n.top))

	list("summary" = summary, "detail" = detail, "user_result" = user_result)
}

run_one_experiment <- function(m, J, K, repeat_id, seed = NULL) {
	if(n.top > J) {
		stop("n.top cannot be larger than J.")
	}

	if(!is.null(seed)) {
		set.seed(seed)
	}

	Radius <- K
	meta.data <- DataGenerator(T, m, J, K, Radius, type = type.kernel, sparse = sparse, random = random)
	data <- meta.data$data
	data.train <- TrainSplit(data, percent)
	Tvec <- data.train$t_pred_start
	Time_list <- data.train$time
	Event_list <- data.train$event
	m.train <- length(Tvec)

	start_time <- Sys.time()
	res.fmem <- FMEM_spa(
		Time_list, Event_list, Tvec, K, m.train, J, Radius,
		converged = converged, lam = fmem_lam, type = type.kernel, itermax = itermax
	)
	time.fmem <- Sys.time() - start_time

	start_time <- Sys.time()
	res.drpf <- DRPF_real(
		Time_list, Event_list, Tvec, K, m.train, J, Radius,
		converged = converged, itermax = itermax, est_type = 0
	)
	time.drpf <- Sys.time() - start_time

	start_time <- Sys.time()
	res.mmhp <- mmhp_real(
		Time_list, Event_list, Tvec, K, m.train, J, Radius,
		converged = converged, itermax = itermax
	)
	time.mmhp <- Sys.time() - start_time

	eval.result <- evaluate_models(data, data.train, res.fmem, res.drpf, res.mmhp, J, K, Radius, type.kernel, n.top)
	eval.result$simulation <- list(
		"T" = T,
		"days" = days,
		"m" = m,
		"J" = J,
		"K" = K,
		"Radius" = Radius,
		"type.kernel" = type.kernel,
		"sparse" = sparse,
		"random" = random,
		"repeat_id" = repeat_id,
		"seed" = seed,
		"true_parameter" = meta.data$parameter
	)
	eval.result$percent <- percent
	eval.result$time <- list("fmem" = time.fmem, "drpf" = time.drpf, "mmhp" = time.mmhp)
	eval.result$model <- list("fmem" = res.fmem, "drpf" = res.drpf, "mmhp" = res.mmhp)
	eval.result
}

summarize_repeats <- function(repeat_results) {
	summary.list <- lapply(seq_along(repeat_results), function(rep_id) {
		tab <- repeat_results[[rep_id]]$summary
		tab$repeat_id <- rep_id
		tab
	})
	repeat_summary <- do.call(rbind, summary.list)
	ratio_cols <- grep("^match_ratio_", colnames(repeat_summary), value = TRUE)
	methods <- unique(repeat_summary$method)

	mean_summary <- data.frame("method" = methods, check.names = FALSE)
	sd_summary <- data.frame("method" = methods, check.names = FALSE)
	mean_sd_summary <- data.frame("method" = methods, check.names = FALSE)

	for(col in ratio_cols) {
		mean_vals <- sapply(methods, function(method) {
			mean(repeat_summary[repeat_summary$method == method, col], na.rm = TRUE)
		})
		sd_vals <- sapply(methods, function(method) {
			sd(repeat_summary[repeat_summary$method == method, col], na.rm = TRUE)
		})
		mean_summary[[col]] <- as.numeric(mean_vals)
		sd_summary[[col]] <- as.numeric(sd_vals)
		mean_sd_summary[[paste0(col, "_mean")]] <- as.numeric(mean_vals)
		mean_sd_summary[[paste0(col, "_sd")]] <- as.numeric(sd_vals)
	}

	list(
		"repeat_summary" = repeat_summary,
		"mean_summary" = mean_summary,
		"sd_summary" = sd_summary,
		"mean_sd_summary" = mean_sd_summary
	)
}

run_setting <- function(m, J, K) {
	setting_name <- paste0("m", m, "-J", J, "-K", K)
	cat("\n===== Start setting:", setting_name, "=====\n")

	repeat_results <- vector("list", n.repeat)
	for(rep_id in 1:n.repeat) {
		seed <- base_seed + J * 1000 + K * 100 + rep_id
		cat("Setting", setting_name, ", repeat", rep_id, "/", n.repeat, "\n")
		repeat_results[[rep_id]] <- run_one_experiment(m, J, K, repeat_id = rep_id, seed = seed)
		print(repeat_results[[rep_id]]$summary)
	}

	summary_result <- summarize_repeats(repeat_results)
	setting_result <- list(
		"setting" = list(
			"m" = m,
			"J" = J,
			"K" = K,
			"Radius" = K,
			"T" = T,
			"days" = days,
			"percent" = percent,
			"type.kernel" = type.kernel,
			"sparse" = sparse,
			"random" = random,
			"n.top" = n.top,
			"n.repeat" = n.repeat,
			"itermax" = itermax,
			"converged" = converged,
			"fmem_lam" = fmem_lam
		),
		"repeat_results" = repeat_results,
		"repeat_summary" = summary_result$repeat_summary,
		"mean_summary" = summary_result$mean_summary,
		"sd_summary" = summary_result$sd_summary,
		"mean_sd_summary" = summary_result$mean_sd_summary
	)

	if(save_result) {
		dir.create(save_dir, recursive = TRUE, showWarnings = FALSE)
		save_path <- file.path(save_dir, paste0("prediction-compare-sim-", setting_name, ".RDS"))
		saveRDS(setting_result, save_path)
		cat("Saved setting result to:", save_path, "\n")
	}

	print(setting_result$mean_sd_summary)
	setting_result
}

settings <- expand.grid("J" = J.grid, "K" = K.grid)
all_results <- vector("list", nrow(settings))

for(setting_id in 1:nrow(settings)) {
	J.current <- settings$J[setting_id]
	K.current <- settings$K[setting_id]
	all_results[[setting_id]] <- run_setting(m.fixed, J.current, K.current)
}

names(all_results) <- paste0("m", m.fixed, "-J", settings$J, "-K", settings$K)
overall_mean_sd <- do.call(rbind, lapply(seq_along(all_results), function(setting_id) {
	tab <- all_results[[setting_id]]$mean_sd_summary
	tab$m <- all_results[[setting_id]]$setting$m
	tab$J <- all_results[[setting_id]]$setting$J
	tab$K <- all_results[[setting_id]]$setting$K
	tab[, c("m", "J", "K", setdiff(colnames(tab), c("m", "J", "K")))]
}))

if(save_result) {
	saveRDS(
		list(
			"settings" = settings,
			"all_results" = all_results,
			"overall_mean_sd" = overall_mean_sd
		),
		file.path(save_dir, "prediction-compare-sim-all-settings.RDS")
	)
}

cat("\nOverall mean/sd summary:\n")
print(overall_mean_sd)
cat("\nSimulation prediction comparison finished.\n")
