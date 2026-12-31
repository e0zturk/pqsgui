# pqs_engine.R - the pqsfinder engine of pqsgui.
#   Rscript pqs_engine.R INPUT.fasta OUTPUT.tsv [name=value ...]
# Any pqsfinder parameter that is not given keeps pqsfinder's own default.

suppressPackageStartupMessages(library(pqsfinder))

# read_params: turns texts like "min_score=52" into a list of pqsfinder parameters.
# Each value gets the type of pqsfinder's own default value (TRUE/FALSE, whole number,
# decimal number or text), so no rules of our own are needed.
read_params <- function(pairs) {
  defaults <- formals(pqsfinder)
  params <- list()
  for (pair in pairs) {
    if (!grepl("=", pair)) stop("Expected name=value, got: ", pair)
    name  <- sub("=.*", "", pair)          # text before the first "="
    value <- sub("^[^=]*=", "", pair)      # text after the first "="
    if (!name %in% names(defaults) || name == "subject") {
      stop("Not a pqsfinder parameter: ", name)
    }
    default <- eval(defaults[[name]])
    if (is.logical(default)) {
      new <- as.logical(value)
    } else if (is.numeric(default)) {
      new <- suppressWarnings(as.numeric(value))   # our own message below is clearer
      if (is.integer(default) && !is.na(new)) {
        if (new != round(new)) stop("Whole number expected for ", name, ": '", value, "'")
        new <- as.integer(new)
      }
    } else {
      new <- value
    }
    if (is.na(new)) stop("Value cannot be read for ", name, ": '", value, "'")
    params[[name]] <- new
  }
  params
}

# run_one: runs pqsfinder on one sequence with the given parameters and returns its hits.
# pqsfinder writes its progress lines ("Searching on sense strand...") to the error channel
# (stderr), so that channel is sent to a bin while pqsfinder runs. pqsfinder's own error
# messages are caught and shown again after the bin is removed, so no real error is hidden.
# The harmless locale warning of Turkish Windows (from Sys.setlocale) is silenced; every
# other warning still shows.
run_one <- function(sequence, params) {
  bin <- file(nullfile(), open = "w")
  sink(bin, type = "message")
  result <- tryCatch(
    withCallingHandlers(
      do.call(pqsfinder, c(list(subject = sequence), params)),
      warning = function(w) {
        call <- conditionCall(w)
        if (!is.null(call) && identical(call[[1]], quote(Sys.setlocale))) {
          invokeRestart("muffleWarning")
        }
      }
    ),
    error = function(e) e
  )
  sink(type = "message")
  close(bin)
  if (inherits(result, "error")) stop("pqsfinder: ", conditionMessage(result), call. = FALSE)
  result
}

# hits_table: turns the hits of one FASTA record into a table, one row per candidate.
# The record name "SYMBOL|ENSG|ENST" (get_region's header) is split into three columns. A name
# in any other form is kept whole in "symbol", and "ensg" / "enst" are left empty (NA).
# Positions are inside the record (1 = first letter of the record, both ends included).
# All columns come from the same hits object, so every row's sequence belongs to that row.
# The sequence column shows the letters as written in the record; for "-" strand hits these
# are the C-rich letters of the written strand.
hits_table <- function(record, hits) {
  if (length(hits) == 0) return(NULL)
  ids <- strsplit(record, "|", fixed = TRUE)[[1]]
  if (length(ids) != 3) ids <- c(record, NA, NA)
  data.frame(
    symbol   = ids[1],
    ensg     = ids[2],
    enst     = ids[3],
    start    = start(hits),
    end      = end(hits),
    width    = width(hits),
    as.data.frame(elementMetadata(hits)),
    sequence = unname(as.character(hits)),
    stringsAsFactors = FALSE
  )
}

# --- Main part: every record of the FASTA file, one output table --------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript pqs_engine.R INPUT.fasta OUTPUT.tsv [name=value ...]", call. = FALSE)
}
fasta  <- args[1]
output <- args[2]
params <- read_params(args[-(1:2)])
seqs   <- Biostrings::readDNAStringSet(fasta)

cat("pqsfinder", as.character(packageVersion("pqsfinder")), "\n")
cat("Input:", fasta, "-", length(seqs), "records\n")
changed <- paste(names(params), unlist(params), sep = "=", collapse = " ")
if (length(params) == 0) changed <- "none (all pqsfinder defaults)"
cat("Changed parameters:", changed, "\n\n")

tables <- vector("list", length(seqs))          # one empty box per record
for (k in seq_along(seqs)) {
  record <- sub(" .*", "", names(seqs)[k])      # first word of the header: SYMBOL|ENSG|ENST
  hits   <- run_one(seqs[[k]], params)
  cat(sprintf("%3d/%d  %-45s %4d candidates\n", k, length(seqs), record, length(hits)))
  tables[k] <- list(hits_table(record, hits))   # list() keeps the box even when it is empty
}

all_hits <- do.call(rbind, tables)               # stack the boxes; empty ones are skipped
if (is.null(all_hits)) {                         # no candidate at all: write the header only
  all_hits <- data.frame(symbol = character(), ensg = character(), enst = character(),
                         start = integer(), end = integer(),
                         width = integer(), strand = character(), score = integer(),
                         nt = integer(), nb = integer(), nm = integer(),
                         rl1 = integer(), rl2 = integer(), rl3 = integer(),
                         ll1 = integer(), ll2 = integer(), ll3 = integer(),
                         sequence = character())
}
write.table(all_hits, output, sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nWritten:", output, "-", nrow(all_hits), "candidates\n")
