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

existing_result_dir <- file.path(paths$script_dir, "existing_results")
n.top <- 5
top.row <- 1

get_user_counts <- function(res, method, top.row = 1, n.top = 5) {
	n.user <- length(res[[method]])
	count_mat <- matrix(NA_real_, n.user, n.top)
	window_vec <- rep(NA_real_, n.user)

	for(i in 1:n.user) {
		if(is.null(res[[method]][[i]]) || is.null(res$n_window[[i]])) {
			next
		}

		count_mat[i, ] <- res[[method]][[i]][top.row, 1:n.top]
		window_vec[i] <- res$n_window[[i]][top.row]
	}

	list("count" = count_mat, "window" = window_vec)
}

cluster_hit_se <- function(count_vec, window_vec) {
	valid <- !is.na(count_vec) & !is.na(window_vec) & window_vec > 0
	count_vec <- count_vec[valid]
	window_vec <- window_vec[valid]
	n.user <- length(count_vec)

	hit_rate <- sum(count_vec) / sum(window_vec)
	resid <- count_vec - hit_rate * window_vec
	se <- sqrt(n.user / (n.user - 1) * sum(resid^2)) / sum(window_vec)

	list(
		"hit_rate" = hit_rate,
		"se" = se,
		"n_user" = n.user,
		"n_window" = sum(window_vec),
		"n_match" = sum(count_vec)
	)
}

cluster_diff_test <- function(count_vec_a, count_vec_b, window_vec) {
	valid <- !is.na(count_vec_a) & !is.na(count_vec_b) & !is.na(window_vec) & window_vec > 0
	count_vec_a <- count_vec_a[valid]
	count_vec_b <- count_vec_b[valid]
	window_vec <- window_vec[valid]
	n.user <- length(window_vec)

	diff_count <- count_vec_a - count_vec_b
	diff_rate <- sum(diff_count) / sum(window_vec)
	resid <- diff_count - diff_rate * window_vec
	se <- sqrt(n.user / (n.user - 1) * sum(resid^2)) / sum(window_vec)
	z_value <- diff_rate / se
	p_value <- 2 * pnorm(abs(z_value), lower.tail = FALSE)

	list(
		"diff_rate" = diff_rate,
		"se" = se,
		"z_value" = z_value,
		"p_value" = p_value,
		"n_user" = n.user,
		"n_window" = sum(window_vec),
		"n_match_diff" = sum(diff_count)
	)
}

analyze_prediction_file <- function(dataset, result_path, method_keys, method_labels, n.top, top.row) {
	assert_path_exists(result_path, paste0(dataset, " prediction result"))
	res <- readRDS(result_path)

	missing_methods <- method_keys[!(method_keys %in% names(res))]
	if(length(missing_methods) > 0) {
		stop("Missing method(s) in result file ", result_path, ": ", paste(missing_methods, collapse = ", "))
	}

	method_counts <- list()
	for(idx in seq_along(method_keys)) {
		method_counts[[method_labels[idx]]] <- get_user_counts(res, method_keys[idx], top.row = top.row, n.top = n.top)
	}

	window_vec <- method_counts[[method_labels[1]]]$window

	hit_summary <- data.frame()
	for(method in method_labels) {
		for(top in 1:n.top) {
			stat <- cluster_hit_se(method_counts[[method]]$count[, top], method_counts[[method]]$window)
			hit_summary <- rbind(
				hit_summary,
				data.frame(
					"method" = method,
					"top" = top,
					"hit_rate" = stat$hit_rate,
					"se" = stat$se,
					"n_user" = stat$n_user,
					"n_window" = stat$n_window,
					"n_match" = stat$n_match
				)
			)
		}
	}

	paired_test <- data.frame()
	baseline_methods <- setdiff(method_labels, "fmem")
	for(baseline in baseline_methods) {
		for(top in 1:n.top) {
			stat <- cluster_diff_test(
				method_counts$fmem$count[, top],
				method_counts[[baseline]]$count[, top],
				window_vec
			)
			paired_test <- rbind(
				paired_test,
				data.frame(
					"comparison" = paste0("fmem - ", baseline),
					"top" = top,
					"diff_rate" = stat$diff_rate,
					"se" = stat$se,
					"z_value" = stat$z_value,
					"p_value" = stat$p_value,
					"n_user" = stat$n_user,
					"n_window" = stat$n_window,
					"n_match_diff" = stat$n_match_diff
				)
			)
		}
	}

	hit_wide <- reshape(
		hit_summary[, c("method", "top", "hit_rate")],
		idvar = "method",
		timevar = "top",
		direction = "wide"
	)
	se_wide <- reshape(
		hit_summary[, c("method", "top", "se")],
		idvar = "method",
		timevar = "top",
		direction = "wide"
	)
	colnames(hit_wide) <- sub("^hit_rate\\.", "hit_rate_top", colnames(hit_wide))
	colnames(se_wide) <- sub("^se\\.", "se_top", colnames(se_wide))

	list(
		"dataset" = dataset,
		"source_path" = result_path,
		"top.row" = top.row,
		"method_keys" = method_keys,
		"method_labels" = method_labels,
		"hit_summary" = hit_summary,
		"hit_wide" = hit_wide,
		"se_wide" = se_wide,
		"paired_test" = paired_test
	)
}

print_analysis <- function(result) {
	cat("\n============================================================\n")
	cat("Dataset:", result$dataset, "\n")
	cat("Source:", result$source_path, "\n")
	cat("Hit rates with user-cluster standard errors:\n")
	print(result$hit_summary)
	cat("Hit rates in wide format:\n")
	print(result$hit_wide)
	cat("Standard errors in wide format:\n")
	print(result$se_wide)
	cat("Paired user-cluster tests against fmem:\n")
	print(result$paired_test)
}

analysis_jobs <- list(
	list(
		"dataset" = "iptv",
		"result_path" = file.path(existing_result_dir, "iptv", "pred-80-short.RDS"),
		"method_keys" = c("fmem", "drpf", "mmhp"),
		"method_labels" = c("fmem", "drpf", "mmhp")
	),
	list(
		"dataset" = "lastfm-part1",
		"result_path" = file.path(existing_result_dir, "lastfm", "pred-80-part1-shift.RDS"),
		"method_keys" = c("fmem", "drpf"),
		"method_labels" = c("fmem", "drpf")
	),
	list(
		"dataset" = "lastfm-part2",
		"result_path" = file.path(existing_result_dir, "lastfm", "pred-80-part2-shift.RDS"),
		"method_keys" = c("fmem", "drpf"),
		"method_labels" = c("fmem", "drpf")
	),
	list(
		"dataset" = "lastfm-part3",
		"result_path" = file.path(existing_result_dir, "lastfm", "pred-80-part3-shift.RDS"),
		"method_keys" = c("fmem", "drpf"),
		"method_labels" = c("fmem", "drpf")
	)
)

all_results <- list()
for(job in analysis_jobs) {
	all_results[[job$dataset]] <- analyze_prediction_file(
		dataset = job$dataset,
		result_path = job$result_path,
		method_keys = job$method_keys,
		method_labels = job$method_labels,
		n.top = n.top,
		top.row = top.row
	)
	print_analysis(all_results[[job$dataset]])
}

cat("\nStandard error / paired-test analysis finished.\n")
