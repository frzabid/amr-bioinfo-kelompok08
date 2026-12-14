# =============================================================================
# jalankan_semua.R - menjalankan seluruh proyek dari awal (untuk demo / cek)
# Cara pakai: buka file ini di RStudio, lalu klik tombol "Source".
# Working directory otomatis = folder proyek bila dibuka lewat
# amr-bioinfo-kelompok08.Rproj; bila tidak, baris setwd() di bawah dipakai.
# =============================================================================
if (!file.exists("app.R"))
  setwd("C:/Users/USER/Documents/amr-bioinfo-kelompok08")
cat("Folder kerja:", getwd(), "\n\n")

# 1) Paket ---------------------------------------------------------------------
cran <- c("ggplot2", "ggrepel", "pheatmap", "RColorBrewer", "ranger", "pROC",
          "shiny", "bslib", "DT", "rsconnect", "BiocManager")
kurang <- cran[!cran %in% rownames(installed.packages())]
if (length(kurang)) install.packages(kurang)
bioc <- c("DESeq2", "Biostrings")
kurang <- bioc[!bioc %in% rownames(installed.packages())]
if (length(kurang)) BiocManager::install(kurang, update = FALSE, ask = FALSE)

# 2) Pipeline analisis (urut) --------------------------------------------------
waktu <- function(f) {
  cat("\n==================== Menjalankan", f, "====================\n")
  t0 <- Sys.time(); source(f, echo = FALSE)
  cat(">>", f, "selesai dalam", round(difftime(Sys.time(), t0, units = "secs")), "detik\n")
}
waktu("01_preprocessing.R")      # DESeq2 GSE223493 + GSE220559, 3 plot wajib
waktu("02_kmer_randomforest.R")  # k-mer + Random Forest
waktu("03_build_bundle.R")       # gabung hasil -> data/amr_project_bundle.rds

# 3) Ringkasan hasil -----------------------------------------------------------
A <- readRDS("data/processed/deseq2_results.rds")
M <- readRDS("data/processed/kmer_rf_results.rds")
cat("\n==================== RINGKASAN ====================\n")
print(A$deg_summary)
cat("\nAUC model k-mer RF:", round(M$main_metrics$auc, 3),
    "| F1:", round(M$main_metrics$F1, 3), "\n")
cat("Gambar tersimpan di folder figures/:\n"); print(list.files("figures"))

# 4) Buka aplikasi Shiny ---------------------------------------------------------
cat("\nMembuka aplikasi Shiny... (tutup jendelanya / tekan Stop untuk berhenti)\n")
shiny::runApp(launch.browser = TRUE)
