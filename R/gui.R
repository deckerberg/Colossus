gui_packages_missing <- function() {
  need <- c("shiny", "bslib", "jsonlite")
  need[!vapply(need, requireNamespace, NA, quietly = TRUE)]
}

#' Open the Colossus GUI
#'
#' Opens a window in your browser for fitting Cox and Poisson models without writing code.
#'
#' @param data optional data frame to start with. Files can also be opened from the GUI.
#' @param ... passed to \code{shiny::runApp()}
#'
#' @return no return value.
#' @export
#' @examples
#' if (interactive()) colossus_gui()
colossus_gui <- function(data = NULL, ...) {
  missing <- gui_packages_missing()
  if (length(missing) > 0) {
    list <- paste0("\"", missing, "\"", collapse = ", ")
    stop("Error: the GUI needs more packages. Run install.packages(c(", list, "))")
  }
  if (!is.null(data) && !is.data.frame(data)) {
    stop("Error: data must be a data frame")
  }
  name <- paste(deparse(substitute(data)), collapse = "")
  shiny::shinyOptions(colossus_gui_data = data, colossus_gui_name = if (make.names(name) == name) name else "data")
  shiny::runApp(system.file("shiny", package = "Colossus"), ...)
}
