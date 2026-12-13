# =============================================================================
# 03_build_bundle.R
# Menggabungkan semua hasil komputasi berat menjadi SATU berkas ringan
# data/amr_project_bundle.rds yang dimuat sekali oleh app.R (R Shiny).
# Jalankan setelah 01_preprocessing.R dan 02_kmer_randomforest.R.
# =============================================================================
a  <- readRDS("data/processed/deseq2_results.rds")    # GSE223493 (utama)
b  <- readRDS("data/processed/deseq2_gse220559.rds")  # GSE220559 (pendukung)
ml <- readRDS("data/processed/kmer_rf_results.rds")   # k-mer + Random Forest

slim_res <- function(lst) lapply(lst, function(d)
  d[, c("locus_tag", "gene", "product", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj")])

ml$examples <- lapply(ml$examples, unname)

bundle <- list(
  datasets = list(
    GSE223493 = list(
      judul = "GSE223493 - Galur resisten vs leluhur rentan (konstitutif)",
      coldata = a$coldata, group_col = "strain", vst = round(a$vst, 3),
      pca = a$pca, var_exp = a$var_exp, results = slim_res(a$results),
      deg_summary = a$deg_summary, n_genes = a$n_genes, qc = a$qc
    ),
    GSE220559 = list(
      judul = "GSE220559 - Paparan antibiotik IC50 vs kontrol air (terinduksi)",
      coldata = b$coldata, group_col = "condition", vst = round(b$vst, 3),
      pca = b$pca, var_exp = b$var_exp, results = slim_res(b$results),
      deg_summary = b$deg_summary
    )
  ),
  shared_genes = a$shared,
  cor_constitutive_induced = b$cor_constitutive_induced,
  rho_gyrA_cipro = b$rho_gyrA_cipro,
  ml = ml,
  dibuat = Sys.time()
)
saveRDS(bundle, "data/amr_project_bundle.rds", compress = "xz")
cat("Ukuran bundle:", round(file.size("data/amr_project_bundle.rds") / 1e6, 2), "MB\n")
