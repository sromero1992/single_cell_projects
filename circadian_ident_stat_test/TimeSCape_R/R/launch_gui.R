#' Launch the TimeSCape graphical interface
#'
#' Opens the TimeSCape Shiny GUI in a browser. Works from the installed package
#' (\code{library(TimeSCapeR); TimeSCape_GUI()}) and from the development source
#' tree.
#'
#' @param ... passed to \code{shiny::runApp()} (e.g. \code{launch.browser}, \code{port}).
#' @return Invisibly; called for its side effect of running the app.
#' @export
launch_timescape_gui <- function(...) {
  app <- system.file("shiny", "app.R", package = "TimeSCapeR")
  if (!nzchar(app)) {
    cand <- c(file.path(getwd(), "app.R"),
              file.path(getwd(), "inst", "shiny", "app.R"))
    app  <- cand[file.exists(cand)][1]
    if (is.na(app))
      stop("Could not locate the GUI app. Install TimeSCapeR, or run from the ",
           "TimeSCape_R source directory.", call. = FALSE)
  }
  shiny::runApp(app, ...)
}

#' @rdname launch_timescape_gui
#' @export
TimeSCape_GUI <- function(...) launch_timescape_gui(...)
