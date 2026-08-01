# EpiNow2 Japan XBB — Rt estimation for three-way comparison (EpiRadar / Ho / EpiNow2)
#
# Prerequisites (run once):
#   install.packages(c("EpiNow2", "data.table"))
#
# Usage (from repo root):
#   Rscript R/epinow2_japan.R
#
# Output: results/epinow2_jpn_rt.csv

repo_root <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg)) {
    return(normalizePath(file.path(dirname(sub("^--file=", "", file_arg)), "..")))
  }
  normalizePath(getwd())
}

ROOT <- repo_root()
cases_path <- file.path(ROOT, "data", "public", "processed", "owid_jpn_xbb_2022W44_2023W26.csv")
out_path <- file.path(ROOT, "results", "epinow2_jpn_rt.csv")

if (!requireNamespace("EpiNow2", quietly = TRUE)) {
  stop("Install EpiNow2: install.packages('EpiNow2')")
}
if (!requireNamespace("data.table", quietly = TRUE)) {
  stop("Install data.table: install.packages('data.table')")
}

library(EpiNow2)
library(data.table)

df <- fread(cases_path)
reported <- data.table(
  date = as.Date(sprintf("%d-W%02d-1", df$year, df$week), format = "%Y-W%W-%w"),
  confirm = as.integer(df$new_cases)
)
# ISO week Monday anchor fallback
if (any(is.na(reported$date))) {
  reported[, date := seq(as.Date("2022-10-31"), by = "7 days", length.out = nrow(df))]
}

# Generation time: mean 5 d, sd 3 d (match EpiRadar)
generation_time <- dist_spec(
  mean = 5, sd = 3,
  dist = "gamma", sd_scale = TRUE
)

# Weekly reporting — aggregate to 7-day blocks if needed
reported[, confirm := pmax(confirm, 0L)]

est <- epinow(
  reported_cases = reported,
  generation_time = generation_time,
  delays = delay_opts(incubation_period = NULL),
  rt = rt_opts(prior = list(prior_mean = 1, prior_sd = 1)),
  CrIs = 0.95,
  verbose = TRUE,
  stan = stan_opts(cores = 1, chains = 2, iter = 2000, warmup = 1000)
)

rt <- as.data.table(est$estimates$Rt)
rt[, week_idx := .I - 1L]
fwrite(rt[, .(week_idx, date, rt_median = median, rt_lower = lower_95, rt_upper = upper_95)],
       out_path)
message("saved ", out_path, " (", nrow(rt), " rows)")
