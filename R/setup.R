## Single entry point: sources the pipeline and compiles the inner loop.
##
## Every script in R/ starts with source("R/setup.R") from the project root, so there is
## one place that decides what is loaded and in what order. Set QSP_NO_CPP=1 to force the
## pure-R simulator, which is how the two are compared.

if (!exists("QSP_ROOT")) {
  args <- commandArgs(FALSE)
  f <- grep("--file=", args, value = TRUE)
  QSP_ROOT <- if (length(f))
    normalizePath(file.path(dirname(sub("--file=", "", f[1])), ".."), winslash = "/",
                  mustWork = FALSE)
  else normalizePath(getwd(), winslash = "/")
  ## Allow being run from either the project root or R/
  if (!dir.exists(file.path(QSP_ROOT, "data", "analysis")) &&
      dir.exists(file.path(QSP_ROOT, "..", "data", "analysis")))
    QSP_ROOT <- normalizePath(file.path(QSP_ROOT, ".."), winslash = "/")
}
setwd(QSP_ROOT)

## A detached or non-interactive Rscript can start with the personal package library
## missing from .libPaths(), which hides every package installed there and fails with a bare
## "there is no package called ...". Re-derive it and put it back before loading anything,
## then say plainly what is missing if it still cannot be found.
local({
  cand <- Sys.getenv("R_LIBS_USER")
  la <- Sys.getenv("LOCALAPPDATA")
  ver <- paste(R.version$major,
               strsplit(R.version$minor, ".", fixed = TRUE)[[1]][1], sep = ".")
  if (nzchar(la)) cand <- c(cand, file.path(la, "R", "win-library", ver))
  hm <- Sys.getenv("HOME")
  if (nzchar(hm)) cand <- c(cand, file.path(hm, "AppData", "Local", "R", "win-library", ver),
                            file.path(hm, "R", paste0(R.version$platform, "-library"), ver))
  cand <- unique(normalizePath(cand[nzchar(cand)], winslash = "/", mustWork = FALSE))
  add <- setdiff(cand[dir.exists(cand)], normalizePath(.libPaths(), winslash = "/",
                                                       mustWork = FALSE))
  if (length(add)) .libPaths(c(add, .libPaths()))
})

need <- c("jsonlite")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss))
  stop("missing R package(s): ", paste(miss, collapse = ", "),
       "\n.libPaths() is:\n  ", paste(.libPaths(), collapse = "\n  "),
       "\nInstall with install.packages(c(\"", paste(miss, collapse = "\",\""), "\"))")
suppressWarnings(suppressMessages(library(jsonlite)))

source("R/00_common.R")
ROOT <- QSP_ROOT
source("R/02_qsp_model.R")
source("R/01_design.R")
source("R/03_sampler.R")

## A detached Rscript can inherit a TMPDIR it cannot write to, which makes the compiler
## fail with "Cannot create temporary file" and silently drops the run onto the slow
## pure-R path. Check writability and fall back to a directory inside the project.
local({
  probe <- function(d) {
    if (!nzchar(d) || !dir.exists(d)) return(FALSE)
    f <- file.path(d, paste0(".qsp_write_test_", Sys.getpid()))
    ok <- tryCatch({ cat("x", file = f); file.remove(f); TRUE }, error = function(e) FALSE,
                   warning = function(w) FALSE)
    isTRUE(ok)
  }
  ## Two different temporary directories matter here and they are not the same one.
  ## tempdir() is R's own; the compiler toolchain invoked by sourceCpp reads TMP and TEMP,
  ## which a detached Rscript on Windows can inherit pointing at a directory it may not
  ## write to. Checking only the first lets the second fail, and the run then drops onto
  ## the pure-R path with nothing but a line in the log to say so.
  ## R refuses a temporary directory whose path contains a space, so a replacement has to
  ## be both writable and space-free. On Windows the 8.3 short name of a directory inside
  ## the project satisfies both and keeps the fallback inside the deposit; where short
  ## names are disabled it comes back unchanged and the next candidate is tried.
  usable <- function(d) nzchar(d) && !grepl(" ", d, fixed = TRUE) && probe(d)
  if (!usable(tempdir()) || !usable(Sys.getenv("TEMP")) || !usable(Sys.getenv("TMP"))) {
    inproj <- file.path(QSP_ROOT, ".rtmp")
    dir.create(inproj, showWarnings = FALSE, recursive = TRUE)
    ## Candidates stay inside the project: a published pipeline should not write into a
    ## reader's home or system directories to work around its own environment.
    cands <- unique(c(utils::shortPathName(inproj), inproj))
    alt <- NA_character_
    for (cd in cands) {
      if (!nzchar(cd) || grepl(" ", cd, fixed = TRUE)) next
      dir.create(cd, showWarnings = FALSE, recursive = TRUE)
      if (probe(cd)) { alt <- cd; break }
    }
    if (is.na(alt)) {
      message("no writable, space-free temporary directory is available, so the compiled ",
              "simulator cannot be built; the pure-R simulator will be used instead. The ",
              "results are the same either way, and slower. To use the compiled path, set ",
              "TMPDIR, TMP and TEMP to a writable directory whose path has no space in it.")
    } else {
      Sys.setenv(TMPDIR = alt, TMP = alt, TEMP = alt)
      message("the inherited temporary directory was unusable; using ", alt)
    }
  }
})

## Where every stage writes. Defaults to results_R/ inside the project; set QSP_OUT to
## send a run somewhere else, which is how a clean verification run is kept from
## overwriting results that are already known good.
RESULTS_DIR <- local({
  o <- Sys.getenv("QSP_OUT")
  d <- if (nzchar(o)) o else file.path(QSP_ROOT, "results_R")
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  normalizePath(d, winslash = "/", mustWork = FALSE)
})

QSP_ENGINE <- "R"
if (!nzchar(Sys.getenv("QSP_NO_CPP"))) {
  ## Cached build: the inner loop is compiled on the first run and reused by every later
  ## one, so a queue of fits does not pay for the compiler twelve times over.
  cache <- file.path(QSP_ROOT, "R", ".rcpp_cache")
  dir.create(cache, showWarnings = FALSE, recursive = TRUE)
  ## Several fits launched at once all reach for the same cache, and the loser of that race
  ## gets an opaque failure and silently drops onto the pure-R path, which is about 140
  ## times slower. Retry with jitter so a queue of parallel fits all end up compiled.
  ok <- FALSE
  for (attempt in 1:4) {
    ok <- tryCatch({
      suppressWarnings(suppressMessages(
        Rcpp::sourceCpp(file.path(QSP_ROOT, "R", "src", "qsp_sim.cpp"),
                        cacheDir = cache)))
      TRUE
    }, error = function(e) {
      if (attempt == 4)
        message("compiled simulator unavailable after 4 attempts (",
                conditionMessage(e), "); falling back to the pure-R simulator")
      FALSE
    })
    if (ok) break
    Sys.sleep(runif(1, 2, 8))
  }
  if (ok) QSP_ENGINE <- "C++"
}

read_analysis <- function() {
  rd <- function(p) read.csv(file.path(QSP_ROOT, p), stringsAsFactors = FALSE,
                             check.names = FALSE, na.strings = c("", "NA"))
  list(arms   = rd("data/analysis/arms.csv"),
       trials = rd("data/analysis/trials.csv"),
       eng    = rd("data/analysis/receptor_engagement.csv"))
}
