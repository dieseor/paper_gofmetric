#!/usr/bin/env Rscript

source("scripts/paper_table3_batch.R", local = TRUE)

if (sys.nframe() == 0L) {
  run_paper_table3_batch("reestimated", "scripts/run_paper_slow_reestimated_batch.R")
}
