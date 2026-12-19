# Convert the GEO merged raw-count object (an S4 dgCMatrix named `counts`) into
# raw CSC binaries that Python reads without R: p, i, x as int32, plus gene and
# barcode names. Usage: Rscript 00_rdata_to_binary.R <in.Rdata.gz> <out_dir>
suppressMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE)
inp <- args[1]; out <- args[2]
dir.create(out, showWarnings = FALSE, recursive = TRUE)

t0 <- Sys.time()
env <- new.env()
nm <- load(inp, envir = env)
cat("objects:", nm, "\n")
m <- env[[nm[1]]]
rm(env); invisible(gc())
cat("class:", class(m), " dim:", dim(m), " nnz:", length(m@x), "\n")
cat("head colnames:", head(colnames(m)), "\n")
cat("head rownames:", head(rownames(m)), "\n")
cat("loaded in", format(Sys.time() - t0), "\n")

stopifnot(inherits(m, "dgCMatrix"))
stopifnot(all(m@x[seq_len(min(1e6, length(m@x)))] == round(m@x[seq_len(min(1e6, length(m@x)))])))

writeLines(rownames(m), file.path(out, "genes.txt"))
writeLines(colnames(m), file.path(out, "barcodes.txt"))
writeLines(as.character(dim(m)), file.path(out, "dim.txt"))

con <- file(file.path(out, "p.bin"), "wb"); writeBin(as.integer(m@p), con, size = 4); close(con)
con <- file(file.path(out, "i.bin"), "wb"); writeBin(m@i, con, size = 4); close(con)
m@i <- integer(0); invisible(gc())
# write x in chunks so as.integer() never copies the whole vector at once
con <- file(file.path(out, "x.bin"), "wb")
n <- length(m@x); step <- 5e7
for (s in seq(1, n, by = step)) {
  e <- min(n, s + step - 1)
  writeBin(as.integer(m@x[s:e]), con, size = 4)
}
close(con)
cat("done in", format(Sys.time() - t0), "\n")
