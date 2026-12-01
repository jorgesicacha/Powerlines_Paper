# =============================================================================
# toy_models.R — Model zoo for the toy verification study.
#
#   old_naive_ps  : (as in POW_Naive / naive_ps code) LGCP for PS points
#                   integrated over ALL units — unsurveyed units act as zeros.
#   old_ps        : (as in POW_PS_Model_new.R) intensity lambda * phi_i over ALL
#                   units, phi_i = ilogit(cell-mean covariates), + Bernoulli
#                   selection likelihood. No zeta.
#   ps_cond       : CORRECT conditional likelihood: LGCP on selected units only.
#                   Selection ignored (valid if selection is ignorable).
#   ps_pref       : ps_cond + selection likelihood with logit-average
#                   aggregation (Wang et al. 2021) and shared field zeta*w1.
#   cs            : thinned LGCP for CS records, cloglog retention driven by the
#                   CS observer process (second LGCP, field w2).
#   fusion_nopref : ps_cond + cs  (shared w1, no preferential term).
#   fusion_pref   : ps_pref + cs  (full model).
# =============================================================================

suppressPackageStartupMessages({
  library(INLA)
  library(inlabru)
  library(fmesher)
  library(sf)
  library(terra)
})

log_cloglog_p <- function(eta) log(-expm1(-exp(eta)))   # log(1 - exp(-exp(eta)))

toy_meshes <- function(S) {
  L <- S$L
  bnd <- cbind(c(0, L, L, 0), c(0, 0, L, L))
  mesh1 <- fm_mesh_2d_inla(loc.domain = bnd, max.edge = c(0.6, 4), offset = c(1, 5), cutoff = 0.2)
  mesh2 <- fm_mesh_2d_inla(loc.domain = bnd, max.edge = c(1.5, 5), offset = c(2, 6), cutoff = 0.5)
  # Integration points per sampling unit (.block = cell index) and the
  # block-averaging matrix B (M x n_ips, rows sum to 1). The selection
  # likelihood is written as sel ~ B %*% eta_sel(s) with is_rowwise = FALSE.
  # NOTE (inlabru 2.15.0): bru_obs(aggregate = "average"/"logitaverage") fails
  # (C stack / infinite recursion) when an SPDE component enters the predictor,
  # and copy components ignore custom mappers, hence this explicit construction.
  ips_cells <- fm_int(list(geometry = mesh1), samplers = S$cells)
  Bmat <- Matrix::sparseMatrix(i = ips_cells$.block, j = seq_len(nrow(ips_cells)),
                               x = ips_cells$weight)
  Bmat <- as(Matrix::Diagonal(x = 1 / Matrix::rowSums(Bmat)) %*% Bmat, "CsparseMatrix")
  list(mesh1 = mesh1, mesh2 = mesh2, ips_cells = ips_cells, Bmat = Bmat)
}

toy_fit <- function(model, dat, S, meshes,
                    priors = list(r1 = c(1, 0.5), s1 = c(1, 0.1),
                                  r2 = c(4, 0.5), s2 = c(1, 0.1),
                                  zeta = c(0, 0.25)),   # N(mean, precision)
                    threads = "2:1", verbose = 0,
                    sel_agg = dat$pars$sel_agg %||% "linear",
                    cs_scale = c("known", "estimated"),
                    exclude_surveyed = TRUE,
                    inla_mode = "compact",
                    zeta_param = c("fixed", "product", "copy"),
                    zeta_value = 0,
                    init = NULL) {
  # zeta_param: "fixed"   = zeta fixed at zeta_value (used by toy_fit_grid(), which
  #                         integrates over a grid of zeta values: robust default)
  #             "product" = zeta latent N(0, sd 2), zeta * w1 linearised by inlabru
  #                         (drifts to degenerate modes when zeta is weakly identified)
  #             "copy"    = INLA copy-component scaling hyperparameter (hyperparameter
  #                         Hessian gets a negative eigenvalue when zeta is weakly
  #                         identified; INLA then writes an empty configs.dat and the
  #                         result collection fails)
  zeta_param <- match.arg(zeta_param)
  # cs_scale: is the CS detection x reporting scale c (p = 1 - exp(-e^c mu)) known
  # (offset, as in the original code) or estimated (realistic; identified by PS)?
  cs_scale <- match.arg(cs_scale)

  mesh1 <- meshes$mesh1; mesh2 <- meshes$mesh2
  spde1 <- inla.spde2.pcmatern(mesh1, prior.range = priors$r1, prior.sigma = priors$s1)
  spde2 <- inla.spde2.pcmatern(mesh2, prior.range = priors$r2, prior.sigma = priors$s2)

  x_r <- S$x_r; z_r <- S$z_r; d_r <- S$d_r; xbar_r <- S$xbar_r; zbar_r <- S$zbar_r
  c_thin <- dat$pars$c_thin

  cmp <- ~ -1 +
    beta0(1) + beta_x(x_r, model = "linear") +
    w1(geometry, model = spde1) +
    zeta_w1(geometry, copy = "w1", fixed = FALSE,
            hyper = list(beta = list(prior = "normal", param = priors$zeta))) +
    g0(1) + g_x(x_r, model = "linear") + g_z(z_r, model = "linear") +
    g_xbar(xbar_r, model = "linear") + g_zbar(zbar_r, model = "linear") +
    a0(1) + a_d(d_r, model = "linear") + w2(geometry, model = spde2) +
    c_cs(1, mean.linear = 0, prec.linear = 1 / 9) +        # N(0, 3^2)
    zeta(1, mean.linear = priors$zeta[1], prec.linear = priors$zeta[2])

  dom <- S$dom
  sel_cells <- S$cells[dat$sel == 1, ]
  cells_resp <- data.frame(sel = dat$sel)

  # --- observation models -----------------------------------------------------
  L_old_naive <- function() bru_obs(formula = geometry ~ beta0 + beta_x + w1, family = "cp",
                                    data = dat$ps_pts, samplers = dom,
                                    domain = list(geometry = mesh1))
  L_old_ps <- function() list(
    bru_obs(formula = geometry ~ beta0 + beta_x + w1 + plogis(g0 + g_xbar + g_zbar, log.p = TRUE), family = "cp",
            data = dat$ps_pts, samplers = dom, domain = list(geometry = mesh1)),
    bru_obs(formula = sel ~ g0 + g_xbar + g_zbar, family = "binomial",
            data = st_centroid(S$cells) |> transform(sel = dat$sel))
  )
  L_ps_cond <- function() bru_obs(formula = geometry ~ beta0 + beta_x + w1, family = "cp",
                                  data = dat$ps_pts, samplers = sel_cells,
                                  domain = list(geometry = mesh1))
  Bmat <- meshes$Bmat
  L_sel_pref <- function() {
    f <- if (zeta_param == "copy") {
      if (sel_agg == "linear") {
        sel ~ as.vector(Bmat %*% (g0 + g_x + g_z + zeta_w1))              # logit phi_i = mean eta_sel
      } else {
        sel ~ qlogis(as.vector(Bmat %*% plogis(g0 + g_x + g_z + zeta_w1)))  # Wang & Furrer (2021)
      }
    } else if (zeta_param == "product") {
      if (sel_agg == "linear") {
        sel ~ as.vector(Bmat %*% (g0 + g_x + g_z + zeta * w1))
      } else {
        sel ~ qlogis(as.vector(Bmat %*% plogis(g0 + g_x + g_z + zeta * w1)))
      }
    } else {
      if (sel_agg == "linear") {
        sel ~ as.vector(Bmat %*% (g0 + g_x + g_z + zeta_value * w1))
      } else {
        sel ~ qlogis(as.vector(Bmat %*% plogis(g0 + g_x + g_z + zeta_value * w1)))
      }
    }
    bru_obs(formula = f, family = "binomial", data = meshes$ips_cells,
            response_data = cells_resp, is_rowwise = FALSE)
  }
  f_cs <- if (cs_scale == "known") {
    geometry ~ beta0 + beta_x + w1 + log_cloglog_p(a0 + a_d + w2 + c_thin)
  } else {
    geometry ~ beta0 + beta_x + w1 + log_cloglog_p(a0 + a_d + w2 + c_cs)
  }
  # CS records inside surveyed units are a subset of the (censused) PS points, so
  # in fused models the CS point-process likelihood is restricted to the
  # unsurveyed part of the domain (avoids using the same carcasses twice).
  # The observer (effort) likelihood always uses the whole domain.
  L_cs <- function(exclude_surveyed = FALSE) {
    if (exclude_surveyed && any(dat$sel == 1)) {
      surveyed <- st_union(st_geometry(sel_cells))
      cs_samp <- st_sf(geometry = st_difference(st_geometry(dom), surveyed))
      inside <- lengths(st_intersects(dat$cs_pts, surveyed)) > 0
      cs_dat <- dat$cs_pts[!inside, ]
    } else {
      cs_samp <- dom; cs_dat <- dat$cs_pts
    }
    list(
      bru_obs(formula = f_cs, family = "cp",
              data = cs_dat, samplers = cs_samp, domain = list(geometry = mesh1)),
      bru_obs(formula = geometry ~ a0 + a_d + w2, family = "cp",
              data = dat$obs_pts, samplers = dom, domain = list(geometry = mesh2))
    )
  }

  liks <- switch(model,
    old_naive_ps  = list(L_old_naive()),
    old_ps        = L_old_ps(),
    ps_cond       = list(L_ps_cond()),
    ps_pref       = list(L_ps_cond(), L_sel_pref()),
    cs            = L_cs(),
    fusion_nopref = c(list(L_ps_cond()), L_cs(exclude_surveyed)),
    fusion_pref   = c(list(L_ps_cond(), L_sel_pref()), L_cs(exclude_surveyed)),
    stop("unknown model ", model)
  )

  opts <- list(bru_verbose = verbose, bru_max_iter = 30,
               num.threads = threads, inla.mode = inla_mode,
               control.inla = list(int.strategy = "eb"),
               control.compute = list(config = TRUE))
  if (!is.null(init)) opts$bru_initial <- init   # warm start: named list of states
  t0 <- proc.time()[["elapsed"]]
  fit <- do.call(bru, c(list(components = cmp), liks, list(options = opts)))
  attr(fit, "time") <- proc.time()[["elapsed"]] - t0
  fit
}

# -----------------------------------------------------------------------------
# Summaries against truth
# -----------------------------------------------------------------------------
crps_samples <- function(samp, y) {          # samp: n_loc x n_samp
  n <- ncol(samp)
  s <- t(apply(samp, 1, sort))
  term1 <- rowMeans(abs(samp - y))
  term2 <- drop(s %*% (2 * seq_len(n) - n - 1)) / n^2
  term1 - term2
}

toy_summarise <- function(fit, model, dat, S, n_samp = 300) {
  pars <- dat$pars
  fx <- fit$summary.fixed
  hp <- fit$summary.hyperpar
  get_fx <- function(nm) if (nm %in% rownames(fx)) unlist(fx[nm, c("mean", "sd", "0.025quant", "0.975quant")]) else rep(NA, 4)
  get_hp <- function(pat) { i <- grep(pat, rownames(hp)); if (length(i)) unlist(hp[i[1], c("mean", "sd", "0.025quant", "0.975quant")]) else rep(NA, 4) }

  par_tab <- rbind(
    beta0  = c(get_fx("beta0"),  truth = pars$beta0),
    beta_x = c(get_fx("beta_x"), truth = pars$beta_x),
    range1 = c(get_hp("Range for w1"), truth = pars$rho1),
    sigma1 = c(get_hp("Stdev for w1"), truth = pars$sigma1),
    zeta   = c(if ("zeta" %in% rownames(fx)) get_fx("zeta") else get_hp("Beta for zeta_w1"),
               truth = pars$zeta),
    a0     = c(get_fx("a0"),  truth = pars$a0),
    a_d    = c(get_fx("a_d"), truth = pars$a_d),
    c_cs   = c(get_fx("c_cs"), truth = pars$c_thin)
  )
  colnames(par_tab) <- c("mean", "sd", "q025", "q975", "truth")

  # Predictions of log-intensity on the evaluation grid + total abundance
  gen <- generate(fit, newdata = S$ev_sf, formula = ~ beta0 + beta_x + w1,
                  n.samples = n_samp, seed = 1L)
  y <- dat$truth$eta_ev
  m <- rowMeans(gen)
  lo <- apply(gen, 1, quantile, 0.025); hi <- apply(gen, 1, quantile, 0.975)
  cell_area <- (S$L^2) / nrow(gen)
  log_tot <- log(colSums(exp(gen)) * cell_area)
  pred <- c(
    eta_bias = mean(m - y), eta_rmse = sqrt(mean((m - y)^2)),
    eta_cov = mean(y >= lo & y <= hi), eta_width = mean(hi - lo),
    eta_crps = mean(crps_samples(gen, y)),
    logtot_mean = mean(log_tot), logtot_q025 = unname(quantile(log_tot, 0.025)),
    logtot_q975 = unname(quantile(log_tot, 0.975)), logtot_truth = dat$truth$log_total
  )
  list(model = model, seed = dat$seed, scenario = pars$scenario,
       time = attr(fit, "time"), converged = !is.null(fit$summary.fixed),
       params = par_tab, pred = pred, counts = dat$counts)
}

# -----------------------------------------------------------------------------
# Grid integration over zeta (conditional LGMs; cf. Gomez-Rubio & Rue 2018):
#   p(zeta_k | y) ∝ p(y | zeta_k) p(zeta_k),  p(y | zeta_k) = INLA marginal lik.
# Posterior of everything else = mixture over k with these weights (BMA).
# -----------------------------------------------------------------------------
toy_fit_grid <- function(model, dat, S, meshes, grid = seq(-1.5, 3.5, by = 0.5),
                         zeta_prior = c(0, 2), n_samp = 300, ...) {
  # For memory, each grid fit is reduced immediately to: log marginal likelihood,
  # posterior marginals (fixed + hyper) and n_samp draws of eta on S$ev_sf.
  K <- length(grid)
  parts <- vector("list", K); mlik <- rep(NA_real_, K); times <- rep(NA_real_, K)
  # Visit the grid outwards from the value closest to 0, warm-starting each fit
  # from its already-converged neighbour (avoids linearisation run-aways).
  k0 <- which.min(abs(grid))
  order_k <- c(k0, if (k0 < K) (k0 + 1):K, if (k0 > 1) (k0 - 1):1)
  last_fit <- list()                       # last converged state on each side
  for (k in order_k) {
    side <- if (k >= k0) "up" else "down"
    init <- if (k == k0) NULL else (last_fit[[side]] %||% last_fit[["up"]])
    fk <- tryCatch(toy_fit(model, dat, S, meshes, zeta_param = "fixed", zeta_value = grid[k],
                           init = init, ...), error = function(e) NULL)
    if (is.null(fk) || is.null(fk$mlik)) next
    gen <- tryCatch(generate(fk, newdata = S$ev_sf, formula = ~ beta0 + beta_x + w1,
                             n.samples = n_samp, seed = k), error = function(e) NULL)
    if (is.null(gen)) next
    parts[[k]] <- list(marg_fixed = fk$marginals.fixed, marg_hyper = fk$marginals.hyperpar, gen = gen,
                       fixed_means = fk$summary.fixed$mean)
    mlik[k] <- fk$mlik[1, 1]; times[k] <- attr(fk, "time")
    if (all(abs(fk$summary.fixed$mean) < 25)) {
      # warm start = final linearisation state (bru_initial does not accept a fit object)
      st <- fk$bru_iinla$states[[length(fk$bru_iinla$states)]]
      if (k == k0) last_fit$up <- last_fit$down <- st else last_fit[[side]] <- st
    }
    rm(fk); gc(verbose = FALSE)
  }
  rm(last_fit)
  ok <- !is.na(mlik)
  # Guard against diverged grid fits (inlabru linearisation running away): drop
  # points whose log-mlik differs by > 20 units from the median of their
  # neighbours (either direction), or whose fixed-effect means are absurd.
  # Neighbouring grid values differ by ~1-2 log-units in well-behaved fits.
  bad <- rep(FALSE, K)
  for (k in which(ok)) {
    nb <- intersect(c(k - 2, k - 1, k + 1, k + 2), which(ok))
    if (length(nb) >= 2 && abs(mlik[k] - median(mlik[nb])) > 20) bad[k] <- TRUE
    if (any(abs(parts[[k]]$fixed_means) > 25)) bad[k] <- TRUE
  }
  ok <- ok & !bad
  if (sum(ok) < 3) stop("fewer than 3 grid fits succeeded")
  mlik[!ok] <- NA
  lpost <- mlik + dnorm(grid, zeta_prior[1], zeta_prior[2], log = TRUE)
  w <- rep(0, K); w[ok] <- exp(lpost[ok] - max(lpost[ok])); w <- w / sum(w)
  sp <- splinefun(grid[ok], lpost[ok], method = "natural")
  fine <- seq(min(grid[ok]), max(grid[ok]), length.out = 801)
  dens <- exp(sp(fine) - max(sp(fine))); dens <- dens / sum(dens)
  zq <- approx(cumsum(dens), fine, xout = c(0.025, 0.5, 0.975), ties = "ordered", rule = 2)$y
  zeta_post <- c(mean = sum(fine * dens), sd = sqrt(sum(fine^2 * dens) - sum(fine * dens)^2),
                 q025 = zq[1], q975 = zq[3])
  structure(list(model = model, grid = grid, mlik = mlik, lpost = lpost, w = w, parts = parts,
                 zeta_post = zeta_post, time = sum(times, na.rm = TRUE), n_samp = n_samp,
                 n_failed = sum(!ok), n_dropped = sum(bad)),
            class = "toy_grid_fit")
}

# mixture summaries for a toy_grid_fit (same output structure as toy_summarise)
toy_summarise_grid <- function(gf, dat, S, n_draw = 4000) {
  pars <- dat$pars
  keep <- which(gf$w > 1e-3)
  wk <- gf$w[keep] / sum(gf$w[keep])
  nk <- as.vector(rmultinom(1, n_draw, wk))
  draw <- function(slot, nm) unlist(lapply(seq_along(keep), function(j) {
    mg <- gf$parts[[keep[j]]][[slot]]
    if (!(nm %in% names(mg)) || nk[j] == 0) return(numeric(0))
    INLA::inla.rmarginal(nk[j], mg[[nm]])
  }))
  summ <- function(x, truth) if (length(x)) c(mean = mean(x), sd = sd(x), q025 = unname(quantile(x, 0.025)),
                                              q975 = unname(quantile(x, 0.975)), truth = truth) else
                                  c(mean = NA, sd = NA, q025 = NA, q975 = NA, truth = truth)
  par_tab <- rbind(
    beta0  = summ(draw("marg_fixed", "beta0"),  pars$beta0),
    beta_x = summ(draw("marg_fixed", "beta_x"), pars$beta_x),
    range1 = summ(draw("marg_hyper", "Range for w1"), pars$rho1),
    sigma1 = summ(draw("marg_hyper", "Stdev for w1"), pars$sigma1),
    zeta   = c(gf$zeta_post[c("mean", "sd", "q025", "q975")], truth = pars$zeta),
    a0     = summ(draw("marg_fixed", "a0"),  pars$a0),
    a_d    = summ(draw("marg_fixed", "a_d"), pars$a_d),
    c_cs   = summ(draw("marg_fixed", "c_cs"), pars$c_thin)
  )
  # predictions: resample stored draws with grid weights
  ns <- as.vector(rmultinom(1, gf$n_samp, wk))
  gen <- do.call(cbind, lapply(seq_along(keep), function(j) {
    if (ns[j] == 0) return(NULL)
    g <- gf$parts[[keep[j]]]$gen
    g[, sample.int(ncol(g), ns[j], replace = ns[j] > ncol(g)), drop = FALSE]
  }))
  y <- dat$truth$eta_ev
  m <- rowMeans(gen); lo <- apply(gen, 1, quantile, 0.025); hi <- apply(gen, 1, quantile, 0.975)
  cell_area <- (S$L^2) / nrow(gen)
  log_tot <- log(colSums(exp(gen)) * cell_area)
  pred <- c(eta_bias = mean(m - y), eta_rmse = sqrt(mean((m - y)^2)),
            eta_cov = mean(y >= lo & y <= hi), eta_width = mean(hi - lo),
            eta_crps = mean(crps_samples(gen, y)),
            logtot_mean = mean(log_tot), logtot_q025 = unname(quantile(log_tot, 0.025)),
            logtot_q975 = unname(quantile(log_tot, 0.975)), logtot_truth = dat$truth$log_total)
  list(model = gf$model, seed = dat$seed, scenario = pars$scenario, time = gf$time,
       converged = TRUE, n_failed_grid = gf$n_failed, params = par_tab, pred = pred,
       counts = dat$counts,
       zeta_profile = data.frame(zeta = gf$grid, mlik = gf$mlik, lpost = gf$lpost, w = gf$w))
}
