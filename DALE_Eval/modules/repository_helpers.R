## repository discovery and module loading ----

find_repo_root <- function(start = getwd()) {
  cur <- normalizePath(start, mustWork = TRUE)
  repeat {
    if (
      file.exists(file.path(cur, "DALE_Eval", "configs", "deconv_configs.txt")) &&
        dir.exists(file.path(cur, "Benchmarking_obj")) &&
        dir.exists(file.path(cur, "DALE_Eval"))
    ) {
      return(cur)
    }
    parent <- dirname(cur)
    if (identical(parent, cur)) {
      stop("Could not find repo root from: ", start)
    }
    cur <- parent
  }
}

# Directory of the Rscript entry point; interactive sessions use getwd().
# This does not identify the location of a file loaded with source().
script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[[1]]))))
  }
  getwd()
}

# module is a filename under DALE_Eval/modules/, including its .R extension.
# Definitions are loaded into the global environment by default, as with source().
# Supply envir explicitly when loading modules into another environment.
source_repository_module <- function(
  module,
  repo_root = find_repo_root(),
  envir = .GlobalEnv
) {
  if (length(module) != 1L || is.na(module) ||
      !grepl("^[A-Za-z][A-Za-z0-9_]*[.]R$", module)) {
    stop("module must be one R filename, for example config_helpers.R")
  }
  path <- file.path(repo_root, "DALE_Eval", "modules", module)
  if (!file.exists(path)) {
    stop("Repository module not found: ", path)
  }
  source(path, local = envir)
}


## delimited tables and numeric matrices ----

# Read metadata and source-data tables using base R row-name inference.
# Additional arguments use read.delim names, such as colClasses, na.strings,
# row.names, and nrows. Callers keep file-format choices explicit.
read_repository_table <- function(path, sep = "\t", quote = "\"", ...) {
  if (!file.exists(path)) {
    stop("Table not found: ", path)
  }
  read.delim(
    path,
    sep = sep,
    quote = quote,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    ...
  )
}

# sep = "," reads CSV matrices; quote = "" disables quoted-field interpretation.
# Nonnumeric fields follow base R's numeric-coercion behavior and warnings.
read_numeric_matrix <- function(path, sep = "\t", quote = "\"") {
  values <- as.matrix(read_repository_table(
    path, sep = sep, quote = quote, row.names = 1
  ))
  storage.mode(values) <- "numeric"
  values
}


## matrix identifiers ----

# Read the header and at most one data row to identify matrix columns.
read_matrix_sample_names <- function(path, sep = "\t", quote = "\"") {
  stub <- read_repository_table(
    path, sep = sep, quote = quote, row.names = 1, nrows = 1L
  )
  colnames(stub)
}

# Scan the first column while discarding expression columns during reading.
# The one-row header read supports explicit and implicit row-name headers.
read_matrix_gene_names <- function(path, sep = "\t", quote = "\"") {
  n_columns <- length(read_matrix_sample_names(path, sep = sep, quote = quote))
  genes <- read_repository_table(
    path,
    sep = sep,
    quote = quote,
    row.names = NULL,
    colClasses = c("character", rep("NULL", n_columns))
  )
  as.character(genes[[1L]])
}

# Read the AnnData var index without loading the expression matrix.
# hdf5r is required only when this reader is called.
read_h5ad_gene_names <- function(path) {
  if (!file.exists(path)) {
    stop("h5ad file not found: ", path)
  }
  if (!requireNamespace("hdf5r", quietly = TRUE)) {
    stop("The hdf5r package is required to read h5ad gene names")
  }
  h5 <- hdf5r::H5File$new(path, mode = "r")
  on.exit(h5$close_all(), add = TRUE)
  index_name <- hdf5r::h5attr(h5[["var"]], "_index")
  as.character(h5[[paste0("var/", index_name)]][])
}


## sample splits and CTSE file discovery ----

# Return the complete split table, retaining its row order and group labels.
# Callers select groups and decide how to normalize or deduplicate sample IDs.
read_sample_split <- function(path) {
  split <- read_repository_table(path)
  required <- c("group", "sampleIDs")
  missing <- setdiff(required, colnames(split))
  if (length(missing) > 0L) {
    stop("sample_split.txt missing columns: ", paste(missing, collapse = ", "))
  }
  split
}

# Return named .txt/.txt.gz paths sorted by cell type, with extensions removed.
# pattern selects the input format; duplicate cell-type names are retained.
find_ctse_files <- function(dir, pattern = "[.]txt([.]gz)?$") {
  if (!dir.exists(dir)) {
    stop("CTSE directory not found: ", dir)
  }
  paths <- list.files(dir, pattern = pattern, full.names = TRUE)
  cell_types <- sub("[.]txt([.]gz)?$", "", basename(paths))
  paths <- stats::setNames(paths, cell_types)
  paths[order(names(paths))]
}
