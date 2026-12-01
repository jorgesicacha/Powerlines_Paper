# =============================================================================
# run_toy.R — run replicates of the toy study in parallel, one small RDS per fit
#
# Usage (from /workspace, with a large C stack):
#   ulimit -s unlimited
#   Rscript src_mee/toy/run_toy.R <scenario> <models,comma,sep> <seed_from> <seed_to> <n_workers> [cs_scale] [out_dir]
# cs_scale: "known" (CS detection scale c fixed at truth) or "estimated" (default)
# e.g.
#   Rscript src_mee/toy/run_toy.R preferential ps_cond,ps_pref,cs,fusion_nopref,fusion_pref 1 20 3
# Re-running skips fits whose result file already exists.
# =============================================================================

args <- commandArgs(TRUE)
scenario  <- args[1]
models    <- strsplit(args[2], ",")[[1]]
seeds     <- seq(as.integer(args[3]), as.integer(args[4]))
n_workers <- as.integer(args[5])
cs_scale  <- if (length(args) >= 6) args[6] else "estimated"
out_dir   <- if (length(args) >= 7) args[7] else "src_mee/toy/results_v1"
tag       <- paste0(scenario, "_c", cs_scale)

source("src_mee/toy/toy_dgp.R")
source("src_mee/toy/toy_models.R")
suppressPackageStartupMessages(library(parallel))

setup_file <- file.path(out_dir, "toy_setup.rds")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
if (!file.exists(setup_file)) toy_save_setup(toy_setup(), setup_file)

log_file <- file.path(out_dir, sprintf("log_%s.txt", tag))
logmsg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), sprintf(...), "\n",
                            file = log_file, append = TRUE)

one_seed <- function(seed) {
  S <- toy_load_setup(setup_file)
  M <- toy_meshes(S)
  dat <- toy_simulate(S, toy_pars(scenario), seed)
  for (m in models) {
    f <- file.path(out_dir, sprintf("%s__%s__%03d.rds", tag, m, seed))
    if (file.exists(f)) next
    res <- tryCatch({
      if (m %in% c("ps_pref", "fusion_pref")) {
        # zeta integrated over a grid (robust; see toy_fit_grid)
        gf <- toy_fit_grid(m, dat, S, M, threads = "2:1", cs_scale = cs_scale)
        s <- toy_summarise_grid(gf, dat, S)
        rm(gf)
      } else {
        fit <- toy_fit(m, dat, S, M, threads = "2:1", cs_scale = cs_scale)
        s <- toy_summarise(fit, m, dat, S)
        rm(fit)
      }
      gc(verbose = FALSE)
      s$cs_scale <- cs_scale
      s
    }, error = function(e) list(model = m, seed = seed, scenario = scenario,
                                error = conditionMessage(e), counts = dat$counts))
    saveRDS(res, f)
    logmsg("%s seed=%03d %-14s %s", tag, seed, m,
           if (is.null(res$error)) sprintf("OK %.0fs", res$time) else paste("FAILED:", res$error))
  }
  TRUE
}

logmsg("START %s models=%s seeds=%d-%d workers=%d", scenario, args[2], min(seeds), max(seeds), n_workers)
invisible(mclapply(seeds, one_seed, mc.cores = n_workers, mc.preschedule = FALSE))
logmsg("DONE %s", tag)
