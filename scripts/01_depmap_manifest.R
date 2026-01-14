#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(depmap)
  library(dplyr)
  library(readr)
})

# dmfiles can be either a function (dmfiles()) or a tibble object (dmfiles)
get_dmfiles <- function() {
  ns <- asNamespace("depmap")

  if (exists("dmfiles", envir = ns, mode = "function")) {
    return(get("dmfiles", envir = ns)())
  }

  if (exists("dmfiles", envir = ns, inherits = FALSE)) {
    obj <- get("dmfiles", envir = ns)
    return(obj)
  }

  stop("Neither dmfiles() nor dmfiles object found in depmap namespace.")
}

files <- get_dmfiles()

# Make sure we have expected columns (name/size/url-like column names vary slightly across versions)
# We'll keep it flexible and just write out the full table + a filtered view.
files2 <- files %>%
  mutate(size_gb = if ("size" %in% names(.)) size / 1024^3 else NA_real_) %>%
  arrange(desc(size_gb))

dir.create("data/cache", recursive = TRUE, showWarnings = FALSE)
write_csv(files2, "data/cache/depmap_manifest_all.csv")

# Filter candidates for large multi-omics (edit after you inspect names)
keep <- files2 %>%
  filter(grepl("expression|OmicsExpression|GenesExpectedCount|mutation|CNV|copy|sample_info|metadata|Model", name, ignore.case = TRUE)) %>%
  arrange(desc(size_gb))

write_csv(keep, "data/cache/depmap_manifest_filtered.csv")

cat("Wrote:\n")
cat(" - data/cache/depmap_manifest_all.csv\n")
cat(" - data/cache/depmap_manifest_filtered.csv\n\n")

cat("Top 20 largest (filtered):\n")
print(head(keep, 20))

cat("\nTotal size GB (filtered, where size available):\n")
print(sum(keep$size_gb, na.rm = TRUE))
