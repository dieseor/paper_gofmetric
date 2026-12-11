#!/usr/bin/env Rscript

source("scripts/paper_table3_batch.R", local = TRUE)

if (sys.nframe() == 0L) {
  run_paper_table3_batch("fast", "scripts/run_paper_fast_matched_batch.R")
}
