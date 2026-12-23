FILE_TYPES <- c("csv", "rds", "sas7bdat")

read_dataset <- function(path) {
  name <- basename(path)
  if (!file.exists(path)) stop(name, " can't be found.", call. = FALSE)
  type <- tolower(tools::file_ext(path))
  if (!type %in% FILE_TYPES) stop("Choose a CSV, RDS or SAS (.sas7bdat) file.", call. = FALSE)
  if (type == "sas7bdat" && !requireNamespace("haven", quietly = TRUE)) {
    stop("SAS files need the haven package. Run install.packages(\"haven\") in R.", call. = FALSE)
  }
  notes <- character()
  data <- tryCatch(
    withCallingHandlers(
      switch(type,
        csv = data.table::fread(path, integer64 = "double"),
        rds = readRDS(path),
        sas7bdat = haven::read_sas(path)
      ),
      warning = function(w) {
        notes <<- c(notes, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) stop(name, " could not be read: ", conditionMessage(e), call. = FALSE)
  )
  short <- grep("Stopped early", notes, value = TRUE)
  if (length(short)) stop(name, " could only be read in part, so it was not loaded. ", short[1], call. = FALSE)
  data <- as_dataset(data, name)
  if (length(notes)) data.table::setattr(data, "notes", notes)
  data
}

as_dataset <- function(data, name = "This object") {
  if (!is.data.frame(data)) stop(name, " does not contain a table.", call. = FALSE)
  data <- if (data.table::is.data.table(data)) data.table::copy(data) else data.table::as.data.table(data)
  for (x in names(data)) {
    if (inherits(data[[x]], "haven_labelled")) {
      value <- unclass(data[[x]])
      attributes(value) <- NULL
      data.table::set(data, j = x, value = value)
    }
    x_data <- data[[x]]
    if (is.character(x_data) || is.factor(x_data)) {
      blank <- which(x_data == "")
      if (length(blank)) {
        x_data[blank] <- NA
        data.table::set(data, j = x, value = if (is.factor(x_data)) droplevels(x_data) else x_data)
      }
    }
  }
  data
}

summarise_columns <- function(data) {
  range_text <- function(x, fun) {
    x <- x[!is.na(x)]
    if (length(x) == 0 || is.character(x) || is.factor(x)) return("")
    x <- fun(x)
    if (is.numeric(x)) format(x, digits = 6, trim = TRUE) else as.character(x)
  }
  data.frame(
    name = names(data),
    type = vapply(data, function(x) class(x)[1], ""),
    missing = vapply(data, function(x) sum(is.na(x)), 1L),
    min = vapply(data, range_text, "", fun = min),
    max = vapply(data, range_text, "", fun = max),
    unique = vapply(data, function(x) data.table::uniqueN(x, na.rm = TRUE), 1L),
    row.names = NULL
  )
}

list_dir <- function(path) {
  files <- list.files(path, full.names = TRUE)
  info <- file.info(files, extra_cols = FALSE)
  out <- data.frame(name = basename(files), is_dir = info$isdir %in% TRUE, size = info$size)
  out <- out[out$is_dir | tolower(tools::file_ext(out$name)) %in% FILE_TYPES, ]
  out <- out[order(!out$is_dir, tolower(out$name)), ]
  row.names(out) <- NULL
  out
}
