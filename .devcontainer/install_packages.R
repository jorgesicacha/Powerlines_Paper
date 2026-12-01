# Packages not already included in rocker/geospatial base image
# (sf, terra, sp, raster, spatstat.*, spdep, ggplot2, dplyr, etc. are pre-installed)
pkgs <- c(
    "inlabru", "fmesher", "RTMB", #"hmclearn",
    "splancs", "deldir",
    "RSpectra", "spam", "magic",
    "doParallel", "pbapply", "future.apply",
    "rdist", "reshape", "reshape2",
    "mapview", "viridisLite","languageserver"
)

needed <- pkgs[!pkgs %in% installed.packages()[, "Package"]]
if (length(needed) > 0) {
    install.packages(
        needed,
        repos   = "https://cloud.r-project.org",
        Ncpus   = max(1L, parallel::detectCores() - 1L)
    )
}

# INLA lives outside CRAN
if (!"INLA" %in% installed.packages()[, "Package"]) {
    install.packages(
        "INLA",
        repos = c(getOption("repos"), INLA = "https://inla.r-inla-download.org/R/stable"),
        dep   = TRUE
    )
}
# hmclearn fue archivado de CRAN (2026-09-19)
if (!"hmclearn" %in% rownames(installed.packages())) {
    remotes::install_version("hmclearn", version = "0.0.5",
                             repos = "https://cloud.r-project.org")
}

# Que el build falle duro si falta algo
missing <- setdiff(c(pkgs, "hmclearn", "INLA"), rownames(installed.packages()))
if (length(missing)) stop("Faltan paquetes: ", paste(missing, collapse = ", "))
