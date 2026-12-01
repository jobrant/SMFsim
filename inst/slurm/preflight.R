# Checks that take seconds and would otherwise fail hours into a job.
# Run from the manuscript root: Rscript jobs/preflight.R

fail <- character(0)
note <- function(ok, what, fix = NULL) {
    cat(sprintf("  %-46s %s\n", what, if (ok) "OK" else "FAIL"))
    if (!ok) fail <<- c(fail, if (is.null(fix)) what else paste0(what, ": ", fix))
}

cat("=== pre-flight ===\n")
for (p in c("SMFnorm", "ComBatMet", "GenomicRanges", "IRanges", "S4Vectors",
            "data.table", "ggplot2", "devtools")) {
    note(requireNamespace(p, quietly = TRUE), paste("package", p))
}

# The installed SMFnorm must be the current one: SMFsim no longer passes the
# coverage-normalization arguments the old one expects, and the old one lacks
# the site-alignment check and the bin tie fix.
if (requireNamespace("SMFnorm", quietly = TRUE)) {
    f <- names(formals(SMFnorm::normalize_methylation_data))
    current <- !("do_coverage_norm" %in% f) &&
        exists(".check_sites_aligned", envir = asNamespace("SMFnorm"), inherits = FALSE) &&
        exists(".bin_digits", envir = asNamespace("SMFnorm"), inherits = FALSE)
    note(current, "installed SMFnorm is the current version",
         "reinstall with  R CMD INSTALL SMFnorm  from the manuscript root")
    d <- utils::packageDescription("SMFnorm")
    cat(sprintf("    SMFnorm %s, installed %s\n", d$Version, d$Packaged %||% d$Built))
}

note(file.exists("SMFsim/DESCRIPTION"), "SMFsim/ source present (loaded with load_all)",
     "submit from the manuscript root")

data_dir <- Sys.getenv("SMFSIM_DATA_DIR")
sheet    <- Sys.getenv("SMFSIM_SAMPLE_SHEET")
note(nzchar(data_dir) && dir.exists(data_dir), paste("data directory", data_dir))
note(nzchar(sheet) && file.exists(sheet), paste("sample sheet", sheet))
if (file.exists(sheet) && dir.exists(data_dir)) {
    ss <- data.table::fread(sheet)
    missing <- ss$file_name[!file.exists(file.path(data_dir, ss$file_name))]
    note(length(missing) == 0, sprintf("all %d files in the sample sheet exist", nrow(ss)),
         paste("missing", paste(missing, collapse = ", ")))
}

metilene <- "/apps/metilene/0.2.8/metilene"
note(file.access(metilene, 1) == 0, paste("metilene at", metilene))

if (length(fail)) {
    cat("\nPre-flight FAILED:\n", paste0("  - ", fail, "\n"), sep = "")
    quit(status = 1)
}
cat("Pre-flight passed.\n")
