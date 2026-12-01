# =============================================================================
# toy_dgp.R — Small-scale data-generating process for the integrated
#             professional-survey (PS) + citizen-science (CS) model.
#
# Purpose: verify (i) the corrected PS likelihood (condition on observed
# selection), (ii) the correct CS thinning link, and (iii) whether CS data
# make the preferential-sampling parameter zeta identifiable.
#
# Geometry: square domain [0, L]^2 (km), partitioned into M = (L/cell)^2
# square cells that act as the areal sampling units (analogue of powerline
# buffers). Truth is simulated on a pixel grid of resolution `pix`.
#
# Model (truth):
#   log lambda(s) = beta0 + beta_x x(s) + w1(s)                 dead birds
#   log mu(s)     = a0 + a_d d(s) + w2(s)                       CS observers
#   CS retention  p(s) = 1 - exp(-exp(c_thin) mu(s))            (cloglog)
#   PS selection  phi_i = |P_i|^-1 int_{P_i} ilogit(g0 + g_x x + g_z z + zeta w1) ds
#   PS data       = all true points in selected cells (complete census)
# =============================================================================

suppressPackageStartupMessages({
  library(sf)
  library(fmesher)
  library(terra)
})

# ---------------------------------------------------------------------------
# Fixed geometry and covariates (identical across replicates)
# ---------------------------------------------------------------------------
toy_setup <- function(L = 20, cell = 1, pix = 0.1, margin = 2, seed_cov = 20261130) {
  set.seed(seed_cov)

  dom <- st_sf(geometry = st_sfc(st_polygon(list(
    rbind(c(0, 0), c(L, 0), c(L, L), c(0, L), c(0, 0))))))
  cells <- st_sf(geometry = st_make_grid(dom, cellsize = cell))
  cells$cell_id <- seq_len(nrow(cells))

  # Pixel grid covering the domain plus a margin (so rasters cover mesh nodes
  # that sit exactly on / slightly outside the boundary)
  xs <- seq(-margin + pix / 2, L + margin - pix / 2, by = pix)
  pix_all <- expand.grid(x = xs, y = xs)
  inside <- with(pix_all, x > 0 & x < L & y > 0 & y < L)

  # Mesh used only for simulating Gaussian fields
  mesh_dgp <- fm_mesh_2d_inla(
    loc.domain = cbind(c(-margin, L + margin, L + margin, -margin),
                       c(-margin, -margin, L + margin, L + margin)),
    max.edge = c(0.25, 4), offset = c(1, 6)
  )
  A_pix <- fm_basis(mesh_dgp, loc = as.matrix(pix_all))

  sim_field <- function(rho, sigma) {
    Q <- fm_matern_precision(mesh_dgp, alpha = 2, rho = rho, sigma = sigma)
    as.vector(A_pix %*% fm_sample(1, Q))
  }
  std <- function(v) (v - mean(v[inside])) / sd(v[inside])

  # Covariates: x = "cloud cover"-like (in eco + selection),
  #             z = "elevation gradient"-like (selection only),
  #             d = distance to a few "roads" (CS effort)
  x <- std(sim_field(rho = 8, sigma = 1))
  z <- std(sim_field(rho = 6, sigma = 1))

  roads <- st_sfc(lapply(1:4, function(k) {
    p <- matrix(runif(4, 0, L), 2)
    # extend segment across the domain
    dir <- (p[2, ] - p[1, ]) / sqrt(sum((p[2, ] - p[1, ])^2))
    st_linestring(rbind(p[1, ] - 3 * L * dir, p[1, ] + 3 * L * dir))
  }))
  pix_sf <- st_as_sf(pix_all, coords = c("x", "y"))
  d_raw <- as.numeric(apply(st_distance(pix_sf, roads), 1, min))
  d <- std(d_raw)

  to_rast <- function(v) {
    r <- rast(data.frame(pix_all, v = v), type = "xyz")
    r
  }
  x_r <- to_rast(x); z_r <- to_rast(z); d_r <- to_rast(d)

  # Cell index of each inside pixel (cells ordered left->right, bottom->top)
  ncol_c <- L / cell
  cell_of_pix <- rep(NA_integer_, nrow(pix_all))
  cell_of_pix[inside] <- with(pix_all[inside, ],
                              floor(y / cell) * ncol_c + floor(x / cell) + 1L)

  # Sanity check of cell ordering against st_make_grid
  chk <- sample(which(inside), 200)
  hit <- as.integer(st_intersects(pix_sf[chk, ], cells))
  stopifnot(all(hit == cell_of_pix[chk]))

  # Cell-mean covariates (needed to reproduce the *old* model specification)
  xbar <- tapply(x[inside], cell_of_pix[inside], mean)
  zbar <- tapply(z[inside], cell_of_pix[inside], mean)
  cells$xbar <- as.numeric(xbar); cells$zbar <- as.numeric(zbar)
  xbar_r <- rasterize(vect(cells), rast(ext(-margin, L + margin, -margin, L + margin),
                                        resolution = cell), field = "xbar")
  zbar_r <- rasterize(vect(cells), rast(ext(-margin, L + margin, -margin, L + margin),
                                        resolution = cell), field = "zbar")
  xbar_r[is.na(xbar_r)] <- 0; zbar_r[is.na(zbar_r)] <- 0

  # Evaluation grid for predictions (every 5th inside pixel -> 0.5 km spacing)
  ev <- which(inside & (round((pix_all$x - pix / 2) / pix) %% 5 == 2) &
                (round((pix_all$y - pix / 2) / pix) %% 5 == 2))

  list(L = L, cell = cell, pix = pix, dom = dom, cells = cells,
       pix_all = pix_all, inside = inside, cell_of_pix = cell_of_pix,
       mesh_dgp = mesh_dgp, A_pix = A_pix,
       x = x, z = z, d = d, x_r = x_r, z_r = z_r, d_r = d_r,
       xbar_r = xbar_r, zbar_r = zbar_r, roads = roads, ev_idx = ev,
       ev_sf = st_as_sf(pix_all[ev, ], coords = c("x", "y")))
}

# terra rasters hold external pointers: wrap before saveRDS, unwrap after readRDS
.rast_fields <- c("x_r", "z_r", "d_r", "xbar_r", "zbar_r")
toy_pack <- function(S) { for (f in .rast_fields) S[[f]] <- terra::wrap(S[[f]]); S }
toy_unpack <- function(S) {
  for (f in .rast_fields) if (inherits(S[[f]], "PackedSpatRaster")) S[[f]] <- terra::unwrap(S[[f]])
  S
}
toy_save_setup <- function(S, file) saveRDS(toy_pack(S), file)
toy_load_setup <- function(file) toy_unpack(readRDS(file))

# ---------------------------------------------------------------------------
# Default parameters per scenario
# ---------------------------------------------------------------------------
toy_pars <- function(scenario = c("random", "covariate", "preferential")) {
  scenario <- match.arg(scenario)
  base <- list(
    beta0 = 0.5, beta_x = 0.75, rho1 = 3, sigma1 = sqrt(0.5),
    a0 = log(2), a_d = -1, rho2 = 8, sigma2 = sqrt(0.5),
    c_thin = log(0.1)
  )
  sel <- switch(scenario,
    random       = list(g0 = qlogis(0.08), g_x = 0, g_z = 0,    zeta = 0),
    covariate    = list(g0 = -3.0,         g_x = 1, g_z = -0.5, zeta = 0),
    preferential = list(g0 = -3.3,         g_x = 1, g_z = -0.5, zeta = 1.5)
  )
  c(base, sel, list(scenario = scenario, sel_agg = "linear"))
}

# ---------------------------------------------------------------------------
# One replicate
# ---------------------------------------------------------------------------
toy_simulate <- function(setup, pars, seed) {
  set.seed(seed)
  S <- setup
  pa <- S$pix^2
  ins <- which(S$inside)

  field <- function(rho, sigma) {
    Q <- fm_matern_precision(S$mesh_dgp, alpha = 2, rho = rho, sigma = sigma)
    as.vector(S$A_pix %*% fm_sample(1, Q))
  }
  w1 <- field(pars$rho1, pars$sigma1)
  w2 <- field(pars$rho2, pars$sigma2)

  eta <- pars$beta0 + pars$beta_x * S$x + w1           # log lambda
  log_mu <- pars$a0 + pars$a_d * S$d + w2              # log CS observer intensity

  rpts <- function(log_int) {
    n <- rpois(length(ins), exp(log_int[ins]) * pa)
    k <- rep(ins, n)
    data.frame(x = S$pix_all$x[k] + runif(length(k), -S$pix / 2, S$pix / 2),
               y = S$pix_all$y[k] + runif(length(k), -S$pix / 2, S$pix / 2),
               pix = k)
  }
  true_df <- rpts(eta)
  obs_df  <- rpts(log_mu)

  # CS thinning of true points
  p_ret <- 1 - exp(-exp(pars$c_thin + log_mu[true_df$pix]))
  cs_df <- true_df[rbinom(nrow(true_df), 1, p_ret) == 1, ]

  # PS selection of cells
  eta_sel <- pars$g0 + pars$g_x * S$x + pars$g_z * S$z + pars$zeta * w1
  phi <- if (identical(pars$sel_agg, "logit")) {
    # Wang et al. (2021): phi_i = mean of point-level probabilities
    as.numeric(tapply(plogis(eta_sel[ins]), S$cell_of_pix[ins], mean))
  } else {
    # linear: logit phi_i = cell-average of the selection predictor
    plogis(as.numeric(tapply(eta_sel[ins], S$cell_of_pix[ins], mean)))
  }
  sel <- rbinom(length(phi), 1, phi)
  ps_df <- true_df[sel[S$cell_of_pix[true_df$pix]] == 1, ]

  as_pts <- function(df) st_as_sf(df[, c("x", "y")], coords = c("x", "y"))

  list(
    seed = seed, pars = pars,
    true_pts = as_pts(true_df), cs_pts = as_pts(cs_df),
    obs_pts = as_pts(obs_df), ps_pts = as_pts(ps_df),
    sel = sel, phi = phi,
    truth = list(
      eta_ev = eta[S$ev_idx],
      log_total = log(sum(exp(eta[ins])) * pa),
      w1_cellmean = as.numeric(tapply(w1[ins], S$cell_of_pix[ins], mean))
    ),
    counts = c(true = nrow(true_df), cs = nrow(cs_df), obs = nrow(obs_df),
               ps = nrow(ps_df), n_sel = sum(sel))
  )
}
