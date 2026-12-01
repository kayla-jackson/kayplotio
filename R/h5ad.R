#' List the keys in an h5ad group
#'
#' @param file Path to `.h5ad`.
#' @param group Group name, e.g. `"obs"`, `"obsm"`, `"layers"`.
#' @export
h5ad_keys <- function(file, group) {
  fid <- rhdf5::H5Fopen(file, flags = "H5F_ACC_RDONLY")
  on.exit(rhdf5::H5Fclose(fid))
  if (!rhdf5::H5Lexists(fid, group)) return(character())
  gid <- rhdf5::H5Gopen(fid, group)
  on.exit(rhdf5::H5Gclose(gid), add = TRUE)
  rhdf5::h5ls(gid, recursive = FALSE)$name
}

#' Read obs as a data frame
#'
#' @param file Path to `.h5ad`.
#' @param columns Columns to read; `NULL` for all.
#' @param coords Add `x`, `y` from `obsm/spatial` when present.
#' @export
read_h5ad_obs <- function(file, columns = NULL, coords = TRUE) {
  df <- read_h5ad_df(file, "obs", columns)
  if (coords && "spatial" %in% h5ad_keys(file, "obsm")) {
    xy <- read_h5ad_obsm(file, "spatial")
    df$x <- xy[, 1]
    df$y <- xy[, 2]
  }
  df
}

#' Read var as a data frame
#'
#' @inheritParams read_h5ad_obs
#' @export
read_h5ad_var <- function(file, columns = NULL) {
  read_h5ad_df(file, "var", columns)
}

#' Read one obsm / varm matrix
#'
#' @param file Path to `.h5ad`.
#' @param key Matrix name, e.g. `"X_pca"`.
#' @param columns Column indices to read; `NULL` for all.
#' @export
read_h5ad_obsm <- function(file, key, columns = NULL) {
  read_h5ad_m(file, "obsm", key, h5ad_names(file, "obs"), columns)
}

#' @rdname read_h5ad_obsm
#' @export
read_h5ad_varm <- function(file, key, columns = NULL) {
  read_h5ad_m(file, "varm", key, h5ad_names(file, "var"), columns)
}

#' Read the full count matrix (genes x obs, sparse)
#'
#' @param file Path to `.h5ad`.
#' @param layer Layer name; `NULL` for `X`.
#' @export
read_h5ad_counts <- function(file, layer = NULL) {
  info <- x_info(file, layer)
  obs <- h5ad_names(file, "obs")
  var <- h5ad_names(file, "var")
  m <- switch(info$enc,
    array = Matrix::Matrix(rhdf5::h5read(file, info$path), sparse = TRUE),
    csr_matrix = Matrix::sparseMatrix(
      i = h5v(file, info$path, "indices"), p = h5v(file, info$path, "indptr"),
      x = h5v(file, info$path, "data"), index1 = FALSE,
      dims = c(length(var), length(obs))),
    csc_matrix = Matrix::t(Matrix::sparseMatrix(
      i = h5v(file, info$path, "indices"), p = h5v(file, info$path, "indptr"),
      x = h5v(file, info$path, "data"), index1 = FALSE,
      dims = c(length(obs), length(var))))
  )
  dimnames(m) <- list(var, obs)
  m
}

#' Read selected genes from X or a layer without loading the full matrix
#'
#' @param file Path to `.h5ad`.
#' @param genes Var names to read.
#' @param layer Layer name; `NULL` for `X`.
#' @param chunk_size Non-zeros scanned per chunk for CSR matrices.
#' @return Dense obs x genes matrix.
#' @export
read_h5ad_genes <- function(file, genes, layer = NULL, chunk_size = 1e7) {
  info <- x_info(file, layer)
  obs <- h5ad_names(file, "obs")
  j <- match(genes, h5ad_names(file, "var"))
  if (anyNA(j)) rlang::abort(paste("Not in var:", paste(genes[is.na(j)], collapse = ", ")))
  out <- matrix(0, length(obs), length(j), dimnames = list(obs, genes))

  if (info$enc == "array") {
    for (k in seq_along(j)) {
      out[, k] <- rhdf5::h5read(file, info$path, index = list(j[k], NULL))
    }
  } else if (info$enc == "csc_matrix") {
    indptr <- h5v(file, info$path, "indptr")
    for (k in seq_along(j)) {
      rng <- seq.int(indptr[j[k]] + 1, length.out = indptr[j[k] + 1] - indptr[j[k]])
      if (length(rng)) {
        rows <- h5v(file, info$path, "indices", list(rng)) + 1
        out[rows, k] <- h5v(file, info$path, "data", list(rng))
      }
    }
  } else {
    indptr <- h5v(file, info$path, "indptr")
    nnz <- indptr[length(indptr)]
    for (s in seq(1, nnz, by = chunk_size)) {
      e <- min(s + chunk_size - 1, nnz)
      ids <- h5v(file, info$path, "indices", list(s:e))
      hit <- which(ids %in% (j - 1))
      if (!length(hit)) next
      pos <- s - 1 + hit
      vals <- h5v(file, info$path, "data", list(pos))
      out[cbind(findInterval(pos - 1, indptr), match(ids[hit], j - 1))] <- vals
    }
  }
  out
}

#' Read PCA-like embeddings with their loadings
#'
#' Each obsm matrix whose name contains `"pca"` is returned; the matching varm
#' loadings are attached as the `"rotation"` attribute.
#'
#' @param file Path to `.h5ad`.
#' @export
read_h5ad_pca <- function(file) {
  keys <- grep("pca", h5ad_keys(file, "obsm"), value = TRUE)
  varm <- h5ad_keys(file, "varm")
  pat <- c(X_pca = "^PCs", X_rho_pca = "^GEs", X_krho_pca = "^GEs|^wG",
           X_kr_pca = "^GEs|^krPCs|^wG", X_krpca = "^GEs|^krPCs|^wG", X_spca = "^sPCs")
  out <- lapply(keys, function(k) {
    m <- read_h5ad_obsm(file, k)
    v <- if (k %in% names(pat)) grep(pat[[k]], varm, ignore.case = TRUE, value = TRUE)
    if (length(v)) attr(m, "rotation") <- read_h5ad_varm(file, v[1])
    m
  })
  stats::setNames(out, keys)
}

h5v <- function(file, path, name, index = NULL) {
  as.vector(rhdf5::h5read(file, paste0(path, "/", name), index = index, bit64conversion = "double"))
}

h5ad_names <- function(file, group) {
  idx <- rhdf5::h5readAttributes(file, group)[["_index"]]
  if (is.null(idx)) {
    keys <- h5ad_keys(file, group)
    idx <- intersect(c("_index", "index", "Unnamed: 0"), keys)[1]
  }
  as.character(h5v(file, paste0("/", group), idx))
}

read_h5ad_m <- function(file, group, key, names, columns = NULL) {
  index <- if (!is.null(columns)) list(columns, NULL)
  m <- rhdf5::h5read(file, paste0("/", group, "/", key), index = index)
  m <- if (is.null(dim(m)) || length(dim(m)) == 1) matrix(as.vector(m)) else t(m)
  rownames(m) <- names
  m
}

read_h5ad_df <- function(file, group, columns = NULL) {
  attrs <- rhdf5::h5readAttributes(file, group)
  keys <- h5ad_keys(file, group)
  idx <- attrs[["_index"]] %||% intersect(c("_index", "index", "Unnamed: 0"), keys)[1]
  avail <- setdiff(keys, c(idx, "__categories"))
  columns <- columns %||% intersect(c(attrs[["column-order"]], avail), avail)
  miss <- setdiff(columns, avail)
  if (length(miss)) rlang::abort(paste("Not in", group, ":", paste(miss, collapse = ", ")))
  legacy_cats <- if ("__categories" %in% keys) h5ad_keys(file, paste0(group, "/__categories")) else character()

  cols <- lapply(columns, function(col) {
    x <- rhdf5::h5read(file, paste0("/", group, "/", col))
    if (is.list(x) && all(c("codes", "categories") %in% names(x))) {
      return(decode_codes(x$codes, x$categories))
    }
    if (is.list(x) && "values" %in% names(x)) {
      v <- as.vector(x$values)
      if (!is.null(x$mask)) v[as.logical(x$mask)] <- NA
      return(v)
    }
    if (col %in% legacy_cats) {
      return(decode_codes(x, rhdf5::h5read(file, paste0("/", group, "/__categories/", col))))
    }
    if (is.factor(x) && setequal(levels(x), c("FALSE", "TRUE"))) return(as.logical(as.character(x)))
    as.vector(x)
  })
  df <- data.frame(row.names = as.character(h5v(file, paste0("/", group), idx)))
  df[columns] <- cols
  df
}

decode_codes <- function(codes, categories) {
  codes <- as.integer(codes)
  codes[codes < 0] <- NA
  factor(as.vector(categories)[codes + 1], levels = as.vector(categories))
}

x_info <- function(file, layer) {
  path <- if (is.null(layer)) "/X" else paste0("/layers/", layer)
  a <- rhdf5::h5readAttributes(file, path)
  enc <- a[["encoding-type"]] %||%
    (if (!is.null(a[["h5sparse_format"]])) paste0(a[["h5sparse_format"]], "_matrix")) %||%
    "array"
  if (!enc %in% c("array", "csr_matrix", "csc_matrix")) rlang::abort(paste("Unsupported X encoding:", enc))
  list(path = path, enc = enc)
}
