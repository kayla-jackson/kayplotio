#' Build a SpatialFeatureExperiment from an h5ad file
#'
#' @param file Path to `.h5ad` with `obsm/spatial`.
#' @param image Optional tissue image path.
#' @param scalefactors Optional Visium `scalefactors_json.json` path.
#' @param sample_id Sample id.
#' @export
read_h5ad_sfe <- function(file, image = NULL, scalefactors = NULL, sample_id = "sample01") {
  rlang::check_installed(c("SpatialExperiment", "SpatialFeatureExperiment"))
  sf <- if (!is.null(scalefactors)) {
    rlang::check_installed("jsonlite")
    jsonlite::fromJSON(scalefactors)
  }
  obs <- read_h5ad_obs(file, coords = TRUE)
  if (!all(c("x", "y") %in% names(obs))) rlang::abort("No `obsm/spatial` in file.")
  spe <- SpatialExperiment::SpatialExperiment(
    assays = list(counts = read_h5ad_counts(file)),
    rowData = read_h5ad_var(file),
    colData = obs,
    reducedDims = read_h5ad_pca(file),
    sample_id = sample_id,
    spatialCoordsNames = c("x", "y")
  )
  sfe <- SpatialFeatureExperiment::toSpatialFeatureExperiment(
    spe, spotDiameter = sf$spot_diameter_fullres %||% NA_real_)
  if (!is.null(image)) {
    sfe <- SpatialFeatureExperiment::addImg(
      sfe, image, sample_id = sample_id, image_id = "lowres",
      scale_fct = sf$tissue_lowres_scalef %||% 1)
  }
  sfe
}

#' One-row-per-observation data frame for plotting
#'
#' Wraps [scuttle::makePerCellDF()] and adds spatial coordinates `x`, `y`.
#'
#' @param x SingleCellExperiment or SpatialExperiment.
#' @param features Features to include.
#' @param assay Assay to take `features` from.
#' @param dimred Include reduced dimensions.
#' @export
tidy_obs <- function(x, features = NULL, assay = "counts", dimred = TRUE) {
  rlang::check_installed("scuttle")
  df <- scuttle::makePerCellDF(x, features = features, assay.type = assay,
                               use.dimred = dimred, use.altexps = FALSE)
  if (methods::is(x, "SpatialExperiment")) {
    xy <- SpatialExperiment::spatialCoords(x)
    df$x <- xy[, 1]
    df$y <- xy[, 2]
  }
  df
}
