#!/usr/bin/env Rscript
# Subsample stage: draw n replicates per condition, reproducibly from --seed.
#
# Inputs:  --data.counts (counts.tsv.gz), --data.coldata (coldata.tsv)
# Params:  --n (replicates per condition), --seed
# Outputs (at --output ID=PATH, or in --output_dir):
#   counts.tsv.gz   same format as the input, restricted to the drawn samples
#   coldata.tsv     same format as the input, restricted to the drawn samples
#   subsample.json  n, seed, RNG settings and the drawn sample ids per condition
#
# All genes are kept, so every downstream DE result covers the same gene set.

suppressPackageStartupMessages({
  library(optparse)
  library(jsonlite)
})

opt <- parse_args(OptionParser(option_list = list(
  make_option("--data.counts", dest = "counts", type = "character"),
  make_option("--data.coldata", dest = "coldata", type = "character"),
  make_option("--n", type = "integer", help = "Replicates per condition"),
  make_option("--seed", type = "integer", help = "Random seed"),
  make_option("--output_dir", type = "character"),
  make_option("--output", type = "character", action = "append",
              help = "ID=PATH, one per stage output (omnibenchmark api >= 0.8.0)"),
  make_option("--name", type = "character", default = "random_replicates")
)))
for (a in c("counts", "coldata", "n", "seed", "output_dir")) {
  if (is.null(opt[[a]])) stop("Missing required argument: ", a)
}
if (opt$n < 1) stop("--n must be >= 1")
dir.create(opt$output_dir, recursive = TRUE, showWarnings = FALSE)

# Path for output `id`: the one given as --output id=path (api >= 0.8.0), else
# `file` in --output_dir. `--output` must stay declared: optparse would otherwise
# read it as an abbreviation of --output_dir.
output_path <- function(opt, id, file) {
  hit <- opt$output[startsWith(as.character(opt$output), paste0(id, "="))]
  if (length(hit) > 1) stop("--output given more than once for ", id)
  path <- if (length(hit)) substring(hit, nchar(id) + 2) else file.path(opt$output_dir, file)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  path
}

counts <- read.delim(gzfile(opt$counts), check.names = FALSE)
coldata <- read.delim(opt$coldata, colClasses = c(sample = "character", condition = "character"))
stopifnot(identical(colnames(counts)[1], "gene"),
          setequal(colnames(counts)[-1], coldata$sample))

conditions <- c("control", "case")
if (!all(coldata$condition %in% conditions)) stop("Unexpected condition labels in coldata")

# Fix the RNG explicitly so a seed gives the same draw on every R version.
RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
set.seed(opt$seed)

drawn <- list()
for (cond in conditions) {
  # Sort first so the draw does not depend on the input column order.
  pool <- sort(coldata$sample[coldata$condition == cond])
  if (opt$n > length(pool)) {
    stop(sprintf("--n %d exceeds the %d %s samples available", opt$n, length(pool), cond))
  }
  drawn[[cond]] <- sort(sample(pool, opt$n))
}
keep <- c(drawn$control, drawn$case)

sub_coldata <- coldata[match(keep, coldata$sample), , drop = FALSE]
sub_counts <- counts[, c("gene", keep), drop = FALSE]

con <- gzfile(output_path(opt, "sub.counts", "counts.tsv.gz"), "w")
write.table(sub_counts, con, sep = "\t", quote = FALSE, row.names = FALSE)
close(con)
write.table(sub_coldata, output_path(opt, "sub.coldata", "coldata.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write_json(list(n = opt$n, seed = opt$seed,
                rng = as.list(RNGkind()),
                samples = drawn),
           output_path(opt, "sub.info", "subsample.json"),
           auto_unbox = TRUE, pretty = TRUE)

message(sprintf("n=%d seed=%d: control {%s} case {%s}", opt$n, opt$seed,
                paste(drawn$control, collapse = ","), paste(drawn$case, collapse = ",")))
