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

paths <- init_project_paths("root")
root_dir <- paths$root_dir

required_files <- c(
	file.path(paths$shared_dir, "bootstrap.R"),
	file.path(paths$shared_dir, "train_support.R"),
	file.path(paths$shared_dir, "FMEM_sim_support.R"),
	file.path(paths$shared_dir, "fmem.cpp"),
	file.path(paths$shared_dir, "drpf.cpp"),
	file.path(paths$shared_dir, "mmhp-g.cpp"),
	file.path(paths$shared_dir, "predict-fast.cpp"),
	file.path(paths$data_dir, "iptv.rds"),
	file.path(paths$data_dir, "lasftm_pad.rds"),
	file.path(paths$data_dir, "art_name.rds"),
	file.path(root_dir, "real_data", "01_train.R"),
	file.path(root_dir, "real_data", "02_predict.R"),
	file.path(root_dir, "real_data", "03_pred_sd.R"),
	file.path(root_dir, "real_data", "existing_results", "iptv", "pred-80-short.RDS"),
	file.path(root_dir, "real_data", "existing_results", "lastfm", "pred-80-part1-shift.RDS"),
	file.path(root_dir, "real_data", "existing_results", "lastfm", "pred-80-part2-shift.RDS"),
	file.path(root_dir, "real_data", "existing_results", "lastfm", "pred-80-part3-shift.RDS"),
	file.path(root_dir, "real_data", "results", "iptv", "80.RDS"),
	file.path(root_dir, "real_data", "results", "lastfm", "80-shift.RDS"),
	file.path(root_dir, "real_data", "results", "lastfm", "80-drpf-shift.RDS"),
	file.path(root_dir, "simulation", "simulation_predict_compare.R")
)

missing <- required_files[!file.exists(required_files)]
if(length(missing) > 0) {
	cat("Missing required files:\n")
	for(path in missing) {
		cat(" -", path, "\n")
	}
	stop("Path check failed.", call. = FALSE)
}

cat("All required files are present.\n")

r_files <- list.files(root_dir, pattern = "\\.[Rr]$", recursive = TRUE, full.names = TRUE)
parse_ok <- TRUE
for(path in r_files) {
	result <- tryCatch(parse(path), error = function(e) e)
	if(inherits(result, "error")) {
		parse_ok <- FALSE
		cat("Parse error in", path, ":", conditionMessage(result), "\n")
	}
}
if(!parse_ok) {
	stop("R syntax check failed.", call. = FALSE)
}

cat("R syntax check passed for", length(r_files), "files.\n")

if(!requireNamespace("Rcpp", quietly = TRUE)) {
	stop("Package 'Rcpp' is required.", call. = FALSE)
}
if(!requireNamespace("RcppArmadillo", quietly = TRUE)) {
	stop("Package 'RcppArmadillo' is required.", call. = FALSE)
}

cat("Required packages are installed.\n")
cat("Setup check completed successfully.\n")
