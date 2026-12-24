MAX_BANDS <- 50

# Settings for a person-years table. Time comes from entry and exit columns, or from one person-years column.
as_cuts <- function(x) if (length(x)) as.numeric(x)
new_pyears <- function(event = NULL, entry = NULL, exit = NULL, pyr = NULL, mode = "whole", time_cuts = NULL, splits = list()) {
  list(
    event = event, entry = entry, exit = exit, pyr = pyr, mode = mode,
    time = list(cuts = as_cuts(time_cuts)), splits = splits
  )
}
band_split <- function(col, cuts, zero = FALSE) list(col = col, values = FALSE, cuts = as_cuts(cuts), zero = zero)
value_split <- function(col) list(col = col, values = TRUE, cuts = NULL, zero = FALSE)

pyears_columns <- function(py) {
  time <- if (length(py$pyr)) py$pyr else c(py$entry, py$exit)
  unique(c(time, py$event, vapply(py$splits, function(s) s$col, "")))
}
has_time <- function(py) length(py$pyr) == 0 && length(py$time$cuts) > 0
time_word <- function(py) if (grepl("age", py$entry, ignore.case = TRUE)) "age" else "time"

parse_cuts <- function(text) {
  parts <- strsplit(trimws(text), "[,;[:space:]]+")[[1]]
  value <- suppressWarnings(as.numeric(parts))
  if (length(value) == 0 || !all(is.finite(value)) || any(diff(value) <= 0)) return(NULL)
  value
}

# Suggestions
suggest_time <- function(entry, exit) {
  low <- min(entry, na.rm = TRUE)
  high <- max(exit, na.rm = TRUE)
  if (!is.finite(low) || !is.finite(high) || high <= low) return(NULL)
  cuts <- if (high - low > 20 && high - low <= 75) seq(5 * ceiling(low / 5), high, 5) else pretty(c(low, high), 8)
  cuts <- cuts[cuts > low & cuts < high]
  as_cuts(cuts)
}

suggest_split <- function(col, data, event) {
  x <- data[[col]]
  if (!is.numeric(x) || data.table::uniqueN(x, na.rm = TRUE) <= 10) return(value_split(col))
  zero <- min(x, na.rm = TRUE) >= 0 && mean(x == 0, na.rm = TRUE) > 0.05
  n <- if (length(event) && is.numeric(data[[event]])) data[[event]] else rep(0, length(x))
  used <- x[which(n > 0 & (x > 0 | !zero))]
  bands <- min(5, max(2, floor(length(used) / 20)))
  if (length(used) < 10) {
    used <- x[!is.na(x) & (x > 0 | !zero)]
    bands <- 4
  }
  cuts <- unique(signif(stats::quantile(used, seq_len(bands - 1) / bands, names = FALSE, na.rm = TRUE), 2))
  band_split(col, cuts[cuts > min(used)], zero)
}

record_length <- function(py, data) {
  x <- data[[py$exit]] - data[[py$entry]]
  x[!is.na(x) & x > 0]
}
default_mode <- function(py, data) {
  if (length(py$pyr) || !length(py$entry) || !length(py$exit)) return("whole")
  x <- record_length(py, data)
  if (length(x) && stats::quantile(x, 0.9) > 1.1) "split" else "whole"
}

check_pyears <- function(py, data) {
  found <- data.frame(level = character(), code = character(), message = character())
  add <- function(level, code, ...) found[nrow(found) + 1, ] <<- list(level, code, paste0(...))
  if (length(py$event) == 0 || (length(py$pyr) == 0 && (length(py$entry) == 0 || length(py$exit) == 0))) {
    add("block", "no_outcome", "Choose the event column and the time columns.")
    return(found)
  }
  for (x in setdiff(pyears_columns(py), names(data))) add("block", "no_file_column", x, " is not in this dataset.")
  if (nrow(found)) return(found)
  outcome <- c(if (length(py$pyr)) py$pyr else c(py$entry, py$exit), py$event)
  bands <- vapply(Filter(function(s) !s$values, py$splits), function(s) s$col, "")
  for (x in unique(c(outcome, bands))) {
    if (!is.numeric(data[[x]])) add("block", "not_numeric", x, " must be a number, but it is stored as ", class(data[[x]])[1], ".")
  }
  if (nrow(found)) return(found)
  for (x in unique(c(outcome, bands))) {
    if (any(is.infinite(data[[x]]))) add("block", "infinite", x, " has infinite values.")
  }
  if (nrow(found)) return(found)
  if (any(data[[py$event]] < 0, na.rm = TRUE)) add("block", "event_negative", py$event, " has negative values.")
  if (any(data[[py$event]] > 1, na.rm = TRUE)) {
    add("warn", "event_counts", py$event, " has values above 1. They are added up as numbers of cases.")
  }
  if (!has_time(py) && length(py$splits) == 0) add("block", "no_splits", "Add at least one split.")
  for (s in py$splits) {
    n <- if (s$values) data.table::uniqueN(data[[s$col]], na.rm = TRUE) else length(s$cuts)
    if (!s$values && n == 0) add("block", "no_cuts", "Enter cut points for ", s$col, ".")
    if (n > MAX_BANDS) add("block", "too_many_levels", s$col, " has ", format(n, big.mark = ","), " groups. Use ", MAX_BANDS, " or fewer.")
  }
  if (length(py$time$cuts) > MAX_BANDS) add("block", "too_many_levels", "Use ", MAX_BANDS, " or fewer time bands.")
  if (any(found$level == "block")) return(found)
  if (!any(usable_rows(py, data))) add("block", "no_rows", "No rows have all of these values and time at risk.")
  if (any(found$level == "block") || !has_time(py)) return(found)

  size <- record_length(py, data)
  if (py$mode == "whole" && stats::quantile(size, 0.9) > 1.1) {
    add(
      "warn", "long_whole", "Many records cover more than a year. Kept whole, all their time counts at the starting ",
      time_word(py), ". Splitting is safer."
    )
  }
  if (py$mode == "split" && stats::median(size) <= 1.1) {
    event <- which(data[[py$event]] > 0)
    full <- abs(data[[py$exit]][event] - data[[py$entry]][event] - stats::median(size)) < 1e-6
    if (length(event) && mean(full, na.rm = TRUE) > 0.5) {
      add("warn", "full_year_split", "Most records with an event run their full length. If they don't end at the event, splitting gives wrong rates. Keep them whole.")
    }
  }
  found
}

usable_rows <- function(py, data) {
  time <- if (length(py$pyr)) data[[py$pyr]] else data[[py$exit]] - data[[py$entry]]
  stats::complete.cases(as.data.frame(data)[pyears_columns(py)]) & !is.na(time) & time > 0
}

# Fix everything that depends on the data, so the script needs only these settings
finish_pyears <- function(py, data) {
  py$splits <- lapply(py$splits, function(s) {
    x <- data[[s$col]]
    s$text <- is.character(x) || is.factor(x)
    s
  })
  if (!has_time(py)) py$mode <- "whole"
  if (length(py$pyr) == 0) py$pyr_ready <- isTRUE(all.equal(data[["person_years"]], data[[py$exit]] - data[[py$entry]]))
  py$existing <- intersect(names(data), c("person_years", "person_years_1", paste0(c("age", "time", pyears_columns(py)), "_band")))
  py
}

df_col <- function(x) if (make.names(x) == x) paste0("df$", x) else paste0("df[[", r_value(x), "]]")

band_line <- function(target, col, cuts, zero = FALSE) {
  show <- vapply(cuts, function(x) format(x, digits = 15, trim = TRUE, scientific = FALSE), "")
  points <- vapply(cuts, r_value, "")
  if (isTRUE(zero)) {
    # A thin band that holds only 0
    x <- df_col(col)
    points <- points[cuts > 0]
    show <- show[cuts > 0]
    points <- c("0", paste0("min(", paste(c(paste0(x, "[", x, " > 0]"), points[1][length(points) > 0], "na.rm = TRUE"), collapse = ", "), ") / 2"), points)
    labels <- c("<0", "0", if (length(show)) c(paste0(">0-", show[1]), if (length(show) > 1) paste(show[-length(show)], show[-1], sep = "-"), paste0(show[length(show)], "+")) else ">0")
  } else {
    labels <- c(paste0("<", show[1]), if (length(show) > 1) paste(show[-length(show)], show[-1], sep = "-"), paste0(show[length(show)], "+"))
  }
  breaks <- paste0("c(-Inf, ", paste(points, collapse = ", "), ", Inf)")
  paste0(df_col(target), " <- cut(", df_col(col), ", ", breaks, ", right = FALSE, labels = ", r_value(labels), ")")
}

# Names of the new columns. Grouped tables start fresh, banded records must avoid columns already there.
pyears_names <- function(py, result) {
  cols <- vapply(py$splits, function(s) s$col, "")
  values <- vapply(py$splits, function(s) s$values, NA)
  time <- if (has_time(py)) time_word(py)
  if (result == "bands") {
    ready <- isTRUE(py$pyr_ready)
    new <- c(if (length(py$pyr) == 0 && !ready) "person_years", if (has_time(py)) paste0(time, "_band"), paste0(cols[!values], "_band"))
    new <- utils::tail(make.unique(c(py$existing, new), sep = "_"), length(new))
    n <- 0
    take <- function() new[n <<- n + 1]
    pyr <- if (length(py$pyr)) py$pyr else if (ready) "person_years" else take()
    time_band <- if (has_time(py)) take()
    split <- cols
    for (i in which(!values)) split[i] <- take()
    return(list(event = py$event, pyr = pyr, time = time_band, split = split))
  }
  want <- c("cases", "person_years", if (has_time(py)) paste0(time, "_band"), ifelse(values, cols, paste0(cols, "_band")), cols[!values], time)
  got <- make.unique(want, sep = "_")
  k <- 2 + has_time(py)
  list(
    event = "cases", pyr = "person_years", time = if (has_time(py)) got[3], split = got[k + seq_along(cols)],
    mean = got[k + length(cols) + seq_len(sum(!values))], time_mean = if (has_time(py)) got[length(got)]
  )
}

# The R code that makes the new dataset from `df`. The page runs these same lines.
pyears_lines <- function(py, result) {
  out <- pyears_names(py, result)
  cols <- vapply(py$splits, function(s) s$col, "")
  values <- vapply(py$splits, function(s) s$values, NA)
  text <- cols[vapply(py$splits, function(s) isTRUE(s$text), NA)]
  blanks <- vapply(text, function(x) paste0(df_col(x), "[", df_col(x), " %in% \"\"] <- NA"), "", USE.NAMES = FALSE)
  if (result == "bands") {
    return(c(
      blanks,
      if (length(py$pyr) == 0 && !isTRUE(py$pyr_ready)) paste0(df_col(out$pyr), " <- ", df_col(py$exit), " - ", df_col(py$entry)),
      if (has_time(py)) band_line(out$time, py$entry, py$time$cuts),
      unlist(lapply(which(!values), function(i) band_line(out$split[i], cols[i], py$splits[[i]]$cuts, py$splits[[i]]$zero))),
      paste0("keep <- which(is.na(", df_col(out$pyr), ") | ", df_col(out$pyr), " > 0)"),
      "df <- df[keep]"
    ))
  }

  # Simple working names: the columns may be called anything
  groups <- paste0("group", seq_along(cols))
  number <- paste0("x", seq_along(cols))
  time <- if (length(py$pyr)) paste0("years = ", df_col(py$pyr)) else paste0("start = ", df_col(py$entry), ", stop = ", df_col(py$exit))
  pull <- c(time, paste0("event = ", df_col(py$event)), vapply(seq_along(cols), function(i) paste0(number[i], " = ", df_col(cols[i])), ""))
  lines <- c(
    blanks, paste0("df <- data.table(", paste(pull, collapse = ", "), ")"),
    if (length(py$pyr) == 0) "df$years <- df$stop - df$start",
    "df <- df[complete.cases(df) & years > 0]",
    unlist(lapply(seq_along(cols), function(i) {
      if (values[i]) return(paste0("df$", groups[i], " <- df$", number[i]))
      band_line(groups[i], number[i], py$splits[[i]]$cuts, py$splits[[i]]$zero)
    }))
  )
  # Work under plain names and rename at the end, so a column's own name can't get in the way
  keys <- c(if (has_time(py)) "band", groups[seq_along(cols)])
  mean_of <- paste0("mean", which(!values))[seq_len(sum(!values))]
  finish <- c(
    paste0("df <- df[order(", paste(keys, collapse = ", "), ")]"),
    paste0("names(df) <- ", r_value(c(out$time, out$split, "cases", "person_years", out$mean, out$time_mean)))
  )
  pair <- function(new, old) if (length(new)) paste(new, "=", old)
  if (py$mode == "split") {
    cuts <- vapply(py$time$cuts, r_value, "")
    low <- r_value(py$time$cuts[1] - 1)
    high <- r_value(max(py$time$cuts))
    by <- if (length(cols)) paste0(", by = .(", paste(groups, collapse = ", "), ")")
    means <- paste0(c("when", number[!values]), " = \"weighted_mean AS mean_", c("when", number[!values]), "\"")
    band_text <- sub("^df\\$band <- cut\\(df\\$from", "cut(from", band_line("band", "from", py$time$cuts))
    lines <- c(
      lines,
      # Event_Time_Gen() would put a case at a cut point in the next band, where the person has no time
      paste0("df$stop <- df$stop - (df$stop %in% c(", paste(cuts, collapse = ", "), ")) * df$years * 1e-9"),
      paste0("ends <- c(min(floor(df$start), ", low, "), max(ceiling(df$stop), ", high, ") + 1)"),
      if (length(cols)) paste0("df[, cell := .GRP", by, "]") else "df$cell <- 1",
      paste0("cells <- unique(df[, .(", paste(c("cell", groups[seq_along(cols)]), collapse = ", "), ")])"),
      paste0(
        "df <- Event_Time_Gen(df, pyr = list(entry = \"start\", exit = \"stop\"), time_scale = list(\"when AS band\" = paste0(ends[1], \"/", paste(cuts, collapse = "/"), "/\", ends[2])), ",
        "categ = list(\"cell AS place\" = \"factor\"), summaries = list(", paste(means, collapse = ", "), "), events = list(\"event\"))$df"
      ),
      "df <- df[PYR > 0]",
      paste0("from <- c(ends[1], ", paste(cuts, collapse = ", "), ")[as.integer(df$band)]"),
      "cells <- cells[match(as.character(df$place), as.character(cells$cell))]",
      paste0("df <- data.table(", paste(c(
        pair("band", band_text), pair(groups[seq_along(cols)], paste0("cells$", groups[seq_along(cols)])),
        "cases = df$event", "person_years = df$PYR",
        pair(mean_of, paste0("df$mean_", number[!values])), pair("mean_time", "df$mean_when")
      ), collapse = ", "), ")")
    )
    return(c(lines, finish))
  }
  c(
    lines,
    if (has_time(py)) band_line("band", "start", py$time$cuts),
    paste0("df <- df[, .(", paste(c(
      "cases = sum(event)", "person_years = sum(years)",
      pair(mean_of, paste0("weighted.mean(", number[!values], ", years)")),
      if (has_time(py)) pair("mean_time", "weighted.mean((start + stop) / 2, years)")
    ), collapse = ", "), "), by = .(", paste(keys, collapse = ", "), ")]"),
    finish
  )
}

run_pyears <- function(py, data, result) run_lines(pyears_lines(finish_pyears(py, data), result), data, result)
run_lines <- function(lines, data, result) {
  env <- new.env(parent = globalenv())
  env$data.table <- data.table::data.table
  env$Event_Time_Gen <- Colossus::Event_Time_Gen
  env$df <- if (result == "bands") data.table::copy(data) else data
  eval(parse(text = lines), env)
  env$df[]
}
# Settings as chosen, without what finish_pyears() adds
plain_pyears <- function(py) {
  splits <- lapply(py$splits, function(s) s[c("col", "values", "cuts", "zero")])
  new_pyears(py$event, py$entry, py$exit, py$pyr, py$mode, py$time$cuts, splits)
}

# A dataset's source is a file path, or settings applied to another source. `loaded` finds tables already open.
is_made <- function(source) is.list(source)
open_source <- function(source, loaded = function(source) NULL) {
  ready <- loaded(source)
  if (!is.null(ready)) return(ready)
  if (!is_made(source)) return(read_dataset(source))
  run_lines(pyears_lines(source$pyears, source$result), open_source(source$from, loaded), source$result)
}

banded_data <- function(py, data) run_pyears(py, data, "bands")
grouped_data <- function(py, data) run_pyears(py, data, "grouped")

person_years <- function(py, data) {
  cells <- grouped_data(py, data)
  time <- if (length(py$pyr)) data[[py$pyr]] else data[[py$exit]] - data[[py$entry]]
  event <- data[[py$event]]
  used <- usable_rows(py, data)
  gone <- vapply(pyears_columns(py), function(x) sum(is.na(data[[x]])), 1L)
  gone <- gone[gone > 0]
  none <- sum(!is.na(time) & time <= 0)
  list(
    cells = cells, names = pyears_names(finish_pyears(py, data), "grouped"),
    totals = list(cases = sum(event, na.rm = TRUE), person_years = sum(time, na.rm = TRUE)),
    left_out = list(
      rows = sum(!used), cases = sum(event, na.rm = TRUE) - sum(cells$cases),
      person_years = sum(time, na.rm = TRUE) - sum(cells$person_years),
      why = c(
        if (length(gone)) paste0(names(gone), " missing in ", format(gone, big.mark = ",", trim = TRUE), ifelse(gone == 1, " row", " rows")),
        if (none) paste0("no time at risk in ", format(none, big.mark = ","), if (none == 1) " row" else " rows")
      )
    )
  )
}
