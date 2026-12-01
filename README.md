# kayplotio

Read only the parts of an `.h5ad` file you need, for both legacy (anndata < 0.8)
and current encodings.

```r
remotes::install_github("kayla-jackson/kayplotio")   # Bioconductor deps resolved via biocViews
```

```r
library(kayplotio)
h5ad_keys(f, "obsm")
obs <- read_h5ad_obs(f, columns = c("cell_type", "total_counts"))  # + x, y from obsm/spatial
obs <- cbind(obs, read_h5ad_genes(f, c("GFAP", "MBP")))            # genes read on demand
pcs <- read_h5ad_obsm(f, "X_pca")

counts <- read_h5ad_counts(f)        # full genes x obs dgCMatrix
sfe    <- read_h5ad_sfe(f, image = "spatial/tissue_lowres_image.png",
                        scalefactors = "spatial/scalefactors_json.json")
df     <- tidy_obs(sfe, features = c("GFAP", "MBP"))   # for kayplotic::plot_spatial()
```

`read_h5ad_genes()` never loads the full matrix: dense X is read by hyperslab,
CSC by column slices, and CSR by scanning `indices` in chunks (`chunk_size`).
