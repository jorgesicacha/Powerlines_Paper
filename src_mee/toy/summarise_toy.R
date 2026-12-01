# =============================================================================
# summarise_toy.R — aggregate toy-study result files
#   Rscript src_mee/toy/summarise_toy.R [results_dir] [tag_pattern]
# =============================================================================
args <- commandArgs(TRUE)
res_dir <- if (length(args) >= 1) args[1] else "src_mee/toy/results"
pat     <- if (length(args) >= 2) args[2] else ""

files <- list.files(res_dir, pattern = paste0(pat, ".*__.*__[0-9]{3}\\.rds$"), full.names = TRUE)
files <- files[!grepl("toy_setup", files)]
R <- lapply(files, readRDS)
tag_of <- function(f) sub("__.*$", "", basename(f))

ok   <- vapply(R, function(r) is.null(r$error), logical(1))
cat(sprintf("%d result files, %d OK, %d failed\n", length(R), sum(ok), sum(!ok)))
if (any(!ok)) {
  fails <- do.call(rbind, lapply(which(!ok), function(i)
    data.frame(tag = tag_of(files[i]), model = R[[i]]$model, seed = R[[i]]$seed,
               error = substr(R[[i]]$error, 1, 80))))
  print(fails, row.names = FALSE)
}

P <- do.call(rbind, lapply(which(ok), function(i) {
  r <- R[[i]]; p <- as.data.frame(r$params); p$par <- rownames(r$params)
  p$tag <- tag_of(files[i]); p$model <- r$model; p$seed <- r$seed; p
}))
P <- P[!is.na(P$mean), ]
P$err <- P$mean - P$truth
P$cover <- P$truth >= P$q025 & P$truth <= P$q975

model_order <- c("old_naive_ps", "old_ps", "ps_cond", "ps_pref", "cs", "fusion_nopref", "fusion_pref")
P$model <- factor(P$model, levels = intersect(model_order, unique(P$model)))

agg <- aggregate(cbind(bias = err, rmse = err^2, cover, post_sd = sd) ~ tag + par + model, P,
                 function(v) mean(v))
agg$rmse <- sqrt(agg$rmse)
n <- aggregate(err ~ tag + par + model, P, length); names(n)[4] <- "n"
agg <- merge(agg, n)
agg <- agg[order(agg$tag, agg$par, agg$model), ]
num <- c("bias", "rmse", "cover", "post_sd")
agg[num] <- lapply(agg[num], round, 3)
for (pp in c("beta0", "beta_x", "zeta", "c_cs", "range1", "sigma1")) {
  a <- agg[agg$par == pp, ]
  if (nrow(a)) { cat("\n====", pp, "====\n"); print(a[, c("tag", "model", "n", num)], row.names = FALSE) }
}

Q <- do.call(rbind, lapply(which(ok), function(i) {
  r <- R[[i]]; data.frame(tag = tag_of(files[i]), model = r$model, seed = r$seed,
                          t(r$pred), time = r$time)
}))
Q$model <- factor(Q$model, levels = levels(P$model))
Q$logtot_err <- Q$logtot_mean - Q$logtot_truth
Q$logtot_cov <- Q$logtot_truth >= Q$logtot_q025 & Q$logtot_truth <= Q$logtot_q975
qa <- aggregate(cbind(eta_bias, eta_rmse, eta_cov, eta_width, eta_crps, logtot_err, logtot_cov, time) ~ tag + model,
                Q, mean)
qa[, -(1:2)] <- lapply(qa[, -(1:2)], round, 3)
cat("\n==== predictions (log-intensity on 0.5 km grid; log total abundance) ====\n")
print(qa[order(qa$tag, qa$model), ], row.names = FALSE)
