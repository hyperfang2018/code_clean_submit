# Shared path and source helpers for code_clean_submit scripts.

get_script_dir <- function() {
	args <- commandArgs(trailingOnly = FALSE)
	file_arg <- grep("^--file=", args, value = TRUE)
	if(length(file_arg) > 0) {
		return(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
	}
	if(interactive() &&
		requireNamespace("rstudioapi", quietly = TRUE) &&
		rstudioapi::isAvailable()) {
		path <- rstudioapi::getActiveDocumentContext()$path
		if(nzchar(path)) {
			return(dirname(normalizePath(path)))
		}
	}
	normalizePath(getwd())
}

init_project_paths <- function(module = c("real_data", "simulation", "root")) {
	module <- match.arg(module)

	if(exists("PROJECT_ROOT", envir = .GlobalEnv, inherits = FALSE)) {
		root_dir <- get("PROJECT_ROOT", envir = .GlobalEnv)
	} else {
		start_dir <- get_script_dir()
		if(file.exists(file.path(start_dir, "shared", "bootstrap.R"))) {
			root_dir <- normalizePath(start_dir)
		} else if(file.exists(file.path(start_dir, "..", "shared", "bootstrap.R"))) {
			root_dir <- normalizePath(file.path(start_dir, ".."))
		} else {
			stop(
				"Cannot locate code_clean_submit root. ",
				"Run source('shared/load_project.R') first, or use Rscript / RStudio Source.",
				call. = FALSE
			)
		}
	}

	module_dir <- switch(
		module,
		"root" = root_dir,
		"real_data" = file.path(root_dir, "real_data"),
		"simulation" = file.path(root_dir, "simulation")
	)

	list(
		"root_dir" = root_dir,
		"module_dir" = module_dir,
		"script_dir" = module_dir,
		"shared_dir" = file.path(root_dir, "shared"),
		"data_dir" = file.path(root_dir, "data")
	)
}

source_shared_training <- function(shared_dir) {
	source(file.path(shared_dir, "train_support.R"))
	Rcpp::sourceCpp(file.path(shared_dir, "fmem.cpp"))
	Rcpp::sourceCpp(file.path(shared_dir, "drpf.cpp"))
	Rcpp::sourceCpp(file.path(shared_dir, "mmhp-g.cpp"))
}

source_shared_prediction <- function(shared_dir) {
	source(file.path(shared_dir, "train_support.R"))
	Rcpp::sourceCpp(file.path(shared_dir, "predict-fast.cpp"))
}

source_shared_simulation <- function(shared_dir) {
	source(file.path(shared_dir, "train_support.R"))
	source(file.path(shared_dir, "FMEM_sim_support.R"))
	Rcpp::sourceCpp(file.path(shared_dir, "fmem.cpp"))
	Rcpp::sourceCpp(file.path(shared_dir, "drpf.cpp"))
	Rcpp::sourceCpp(file.path(shared_dir, "mmhp-g.cpp"))
	Rcpp::sourceCpp(file.path(shared_dir, "predict-fast.cpp"))
}

assert_path_exists <- function(path, label = path) {
	if(!file.exists(path)) {
		stop("Missing required file: ", label, "\n  Expected path: ", path, call. = FALSE)
	}
}
