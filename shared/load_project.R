# Locate code_clean_submit root and load shared/bootstrap.R.
# Works with:
#   setwd("<root>"); source("real_data/01_train.R")
#   Rscript real_data/01_train.R
#   RStudio Source button on a script under real_data/ or simulation/

find_project_root <- function() {
	start_dirs <- character(0)

	args <- commandArgs(trailingOnly = FALSE)
	file_arg <- grep("^--file=", args, value = TRUE)
	if(length(file_arg) > 0) {
		start_dirs <- c(start_dirs, dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
	}

	if(interactive() &&
		requireNamespace("rstudioapi", quietly = TRUE) &&
		rstudioapi::isAvailable()) {
		path <- rstudioapi::getActiveDocumentContext()$path
		if(nzchar(path)) {
			start_dirs <- c(start_dirs, dirname(normalizePath(path)))
		}
	}

	start_dirs <- c(start_dirs, normalizePath(getwd()))
	start_dirs <- unique(start_dirs[nzchar(start_dirs)])

	for(start_dir in start_dirs) {
		dir <- start_dir
		for(i in 1:10) {
			if(file.exists(file.path(dir, "shared", "bootstrap.R"))) {
				return(normalizePath(dir))
			}
			parent <- dirname(dir)
			if(parent == dir) {
				break
			}
			dir <- parent
		}
	}

	stop(
		"Cannot find code_clean_submit root (shared/bootstrap.R).\n",
		"Set working directory to the project root, e.g.\n",
		"  setwd('D:/Old_file/hawkes-factorization/code_clean_submit')\n",
		"Then run: source('real_data/01_train.R')",
		call. = FALSE
	)
}

PROJECT_ROOT <- find_project_root()

if(!exists("init_project_paths", mode = "function")) {
	source(file.path(PROJECT_ROOT, "shared", "bootstrap.R"))
}
