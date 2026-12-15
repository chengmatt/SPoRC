# Stage 1 of 3: model setup
#
# The generated half of the options documentation. t_model_options.Rmd says why a setting exists;
# this reads the package itself and lists every setting there is.

#' Find the package's Rd database
#'
#' Reads the help pages of the installed package. When these cannot be read (e.g., under
#' \code{pkgload::load_all}), the package source folder is used instead, searching up to
#' five folders above the working directory.
#'
#' @return A named list of parsed Rd pages, empty when none can be found.
#'
#' @keywords internal
rd_database <- function() {
  db <- tryCatch(tools::Rd_db("SPoRC"), error = function(e) NULL)
  if(!is.null(db) && length(db) > 0) return(db)

  dir <- normalizePath(getwd(), mustWork = FALSE)
  for(i in seq_len(5)) {
    if(file.exists(file.path(dir, "DESCRIPTION")) && dir.exists(file.path(dir, "man"))) {
      db <- tryCatch(tools::Rd_db(dir = dir), error = function(e) NULL)
      if(!is.null(db)) return(db)
    }
    parent <- dirname(dir)
    if(identical(parent, dir)) break
    dir <- parent
  }
  list()
}

#' Read argument descriptions from a help page
#'
#' Reads the arguments section of a function's Rd page. An item that documents several
#' arguments at once (e.g., \code{"a,b,c"}) gives the same text to each argument.
#'
#' @param topic Function name.
#' @param db Rd database, from \code{\link[tools]{Rd_db}}.
#'
#' @return Named character vector of descriptions, empty when the topic is not found.
#'
#' @keywords internal
rd_argument_text <- function(topic, db) {
  key <- paste0(topic, ".Rd")
  if(!key %in% names(db)) return(character(0))
  rd <- db[[key]]

  tags <- vapply(rd, function(x) {
    t <- attr(x, "Rd_tag")
    if(is.null(t)) NA else t
  }, character(1))
  i <- which(tags == "\\arguments")
  if(length(i) == 0) return(character(0))

  flat <- function(x) paste(rapply(x, as.character, how = "unlist"), collapse = "")
  items <- Filter(function(x) identical(attr(x, "Rd_tag"), "\\item"), rd[[i[1]]])

  out <- character(0)
  for(it in items) {
    if(length(it) < 2) next
    names_i <- trimws(strsplit(trimws(flat(it[[1]])), ",")[[1]])
    text_i <- gsub("[[:space:]]+", " ", trimws(flat(it[[2]])))
    for(arg_name in names_i[nzchar(names_i)]) out[arg_name] <- text_i
  }
  out
}

#' List every argument of the model setup functions
#'
#' Builds a table of every argument of the \code{Setup_Mod_*} functions (except
#' \code{input_list} and \code{verbose}), with its default and the description from its
#' help page. This table is used to generate the option reference vignette
#' (\code{ta_option_reference}).
#'
#' @param stages Character vector of setup functions to include (default = every
#'   \code{Setup_Mod_*} function, in the order a model is set up).
#' @param guide Path to the options vignette (e.g., \code{"t_model_options.Rmd"}), used to
#'   flag which arguments it mentions (default = \code{NULL}, no check).
#'
#' @return A data frame with one row per argument and columns \code{stage},
#'   \code{argument}, \code{default} (\code{"required"} when there is none),
#'   \code{description} and \code{in_guide} (\code{NA} when \code{guide} is not given).
#'
#' @examples
#' \dontrun{
#' ref <- option_reference()
#' subset(ref, stage == "Tagging")
#' }
#'
#' @export
option_reference <- function(stages = c("Setup_Mod_Dim", "Setup_Mod_Rec", "Setup_Mod_Biologicals", "Setup_Mod_Movement",
                                        "Setup_Mod_Tagging", "Setup_Mod_Catch_and_F", "Setup_Mod_FishIdx_and_Comps",
                                        "Setup_Mod_SrvIdx_and_Comps", "Setup_Mod_Fishsel_and_Q", "Setup_Mod_Srvsel_and_Q",
                                        "Setup_Mod_DSEM", "Setup_Mod_Weighting", "Setup_Mod_Projection"),
                             guide = NULL) {

  db <- rd_database()

  guide_text <- if(!is.null(guide) && file.exists(guide)) {
    paste(readLines(guide, warn = FALSE), collapse = "\n")
  } else NA

  rows <- lapply(stages, function(s) {
    f <- tryCatch(formals(get(s, envir = asNamespace("SPoRC"))), error = function(e) NULL)
    if(is.null(f)) return(NULL)
    desc <- rd_argument_text(s, db)
    args <- setdiff(names(f), c("input_list", "...", "verbose"))
    if(length(args) == 0) return(NULL)

    default <- vapply(args, function(a) {
      d <- tryCatch(paste(deparse(f[[a]]), collapse = " "), error = function(e) "")
      if(!nzchar(d)) "required" else d
    }, character(1))

    data.frame(
      stage = sub("^Setup_Mod_", "", s),
      argument = args,
      default = unname(default),
      description = unname(ifelse(args %in% names(desc), desc[args], "")),
      in_guide = if(is.na(guide_text)) NA else
        vapply(args, function(a) grepl(a, guide_text, fixed = TRUE), logical(1)),
      stringsAsFactors = FALSE,
      row.names = NULL
    )
  })

  out <- do.call(rbind, rows)
  out[order(match(out$stage, sub("^Setup_Mod_", "", stages))), ]
}
