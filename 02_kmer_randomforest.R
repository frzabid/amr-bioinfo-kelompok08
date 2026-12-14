# =============================================================================
# 02_kmer_randomforest.R
# Proyek UAS Bioinformatika - Kelompok 8 (Bagian Anggota 2)
# Ekstensi Sains Data (Pertemuan 12): penyandian sekuens berbasis k-mer +
# klasifikasi Random Forest (ranger) untuk mendeteksi gen resistensi antimikroba
#
# Kelas positif  (AMR)     : sekuens nukleotida gen AMR dari CARD
# Kelas negatif  (Non_AMR) : CDS E. coli K-12 MG1655 (NCBI RefSeq GCF_000005845.2)
#                            yang TIDAK mirip gen CARD/VFDB (ABRicate: identitas
#                            >= 80%, cakupan >= 60%), diambil acak 1:1
# Uji tambahan (Virulensi) : gen faktor virulensi VFDB, untuk melihat apakah model
#                            keliru menganggap gen virulensi sebagai gen AMR
#
# Berkas masukan (folder raw/):
#   card_sequences.fasta, vfdb_sequences.fasta  -> basis data bawaan ABRicate
#   GCF_000005845.2_ASM584v2_cds_from_genomic.fna.gz -> NCBI RefSeq
#   abricate_k12_card.tab, abricate_k12_vfdb.tab     -> hasil penapisan K-12
# Cara membuat ulang berkas ABRicate (Linux/WSL/macOS, sekali saja):
#   zcat raw/GCF_000005845.2_ASM584v2_cds_from_genomic.fna.gz > k12_cds.fna
#   abricate --db card --minid 80 --mincov 60 k12_cds.fna > raw/abricate_k12_card.tab
#   abricate --db vfdb --minid 80 --mincov 60 k12_cds.fna > raw/abricate_k12_vfdb.tab
# =============================================================================

suppressPackageStartupMessages({
  library(Biostrings)
  library(ranger)
  library(pROC)
  library(ggplot2)
})
set.seed(2026)
dir.create("figures", showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 1. Muat & kurasi sekuens
# -----------------------------------------------------------------------------
card <- readDNAStringSet("data/raw/card_sequences.fasta")
vfdb <- readDNAStringSet("data/raw/vfdb_sequences.fasta")
k12  <- readDNAStringSet("data/raw/GCF_000005845.2_ASM584v2_cds_from_genomic.fna.gz")

# Beberapa header CARD/VFDB mengandung byte non-UTF-8 (mis. huruf beta pada OXA-424).
# Di R Windows / locale UTF-8 hal ini membuat strsplit() & sub() gagal, jadi byte
# yang tidak valid diganti "?" (hanya memengaruhi nama, bukan sekuens DNA).
clean_names <- function(x) iconv(x, from = "UTF-8", to = "UTF-8", sub = "?")
names(card) <- clean_names(names(card))
names(vfdb) <- clean_names(names(vfdb))
names(k12)  <- clean_names(names(k12))

# Nama famili gen: dipakai agar varian yang nyaris identik (mis. TEM-1, TEM-116)
# tidak sekaligus muncul di data latih dan data uji (mencegah kebocoran data)
family_of <- function(x) {
  g <- sapply(strsplit(sub(" .*", "", x), "~~~"), `[`, 2)
  g <- sub("\\(.*\\)", "", g)
  g <- sub("[-_]?[0-9]+[A-Za-z]?$", "", g)
  toupper(g)
}
card_gene <- sapply(strsplit(sub(" .*", "", names(card)), "~~~"), `[`, 2)
k12_id    <- sub(" .*", "", sub("^lcl\\|", "", names(k12)))
k12_gene  <- sub(".*\\[gene=([^]]*)\\].*", "\\1", names(k12))
k12_tag   <- sub(".*\\[locus_tag=([^]]*)\\].*", "\\1", names(k12))

hit_card <- read.delim("data/raw/abricate_k12_card.tab", check.names = FALSE)
hit_vfdb <- read.delim("data/raw/abricate_k12_vfdb.tab", check.names = FALSE)
k12_flag <- k12_id %in% c(hit_card$SEQUENCE, hit_vfdb$SEQUENCE)
k12_card_hits <- data.frame(locus_tag = k12_tag[k12_id %in% hit_card$SEQUENCE],
                            gene = k12_gene[k12_id %in% hit_card$SEQUENCE])
cat("CDS K-12 yang mirip CARD/VFDB dan dikeluarkan dari kelas negatif:",
    sum(k12_flag), "\n")

qc_ok <- function(s) {
  width(s) >= 150 & letterFrequency(s, "N") == 0 &
    rowSums(letterFrequency(s, c("A", "C", "G", "T"))) == width(s) &
    !duplicated(as.character(s))
}
card_ok <- qc_ok(card)
amr <- card[card_ok]
amr_meta <- data.frame(id = card_gene[card_ok], gene = card_gene[card_ok],
                       famili = paste0("CARD_", family_of(names(card))[card_ok]),
                       label = "AMR", stringsAsFactors = FALSE)

neg_pool <- k12[!k12_flag]
neg_ok <- qc_ok(neg_pool)
neg_pool <- neg_pool[neg_ok]
neg_tag  <- k12_tag[!k12_flag][neg_ok]
neg_gene <- k12_gene[!k12_flag][neg_ok]

# Penyeimbangan kelas 1:1 (sesuai panduan: hindari class imbalance)
n_pos <- length(amr)
pick  <- sample(seq_along(neg_pool), min(n_pos, length(neg_pool)))
non   <- neg_pool[pick]
non_meta <- data.frame(id = neg_tag[pick], gene = neg_gene[pick],
                       famili = paste0("K12_", neg_tag[pick]),
                       label = "Non_AMR", stringsAsFactors = FALSE)

all_dna <- c(amr, non)
meta <- rbind(amr_meta, non_meta)
meta$label <- factor(meta$label, levels = c("AMR", "Non_AMR"))
cat("Jumlah sekuens:\n"); print(table(meta$label))
cat("Panjang sekuens (nt) per kelas:\n")
print(tapply(width(all_dna), meta$label, summary))

vf <- vfdb[qc_ok(vfdb)]

# -----------------------------------------------------------------------------
# 2. Penyandian k-mer: frekuensi relatif (as.prob = TRUE) -> 4^k fitur
# -----------------------------------------------------------------------------
kmer_mat <- function(s, k) {
  m <- oligonucleotideFrequency(s, width = k, as.prob = TRUE)
  colnames(m) <- paste0("k_", colnames(m))
  m
}
gc_len <- function(s) data.frame(GC = as.numeric(letterFrequency(s, "GC", as.prob = TRUE)),
                                 log10_panjang = log10(width(s)))

# -----------------------------------------------------------------------------
# 3. Pemisahan latih/uji 80:20 berbasis famili gen, terstratifikasi per kelas
# -----------------------------------------------------------------------------
fam <- unique(meta[, c("famili", "label")])
test_fam <- unlist(lapply(split(fam$famili, fam$label),
                          function(f) sample(f, round(0.2 * length(f)))))
is_test <- meta$famili %in% test_fam
cat("Data latih:", sum(!is_test), "| Data uji:", sum(is_test), "\n")

metrics <- function(truth, prob, thr = 0.5) {
  pred <- factor(ifelse(prob >= thr, "AMR", "Non_AMR"), levels = c("AMR", "Non_AMR"))
  cm <- table(Prediksi = pred, Aktual = truth)
  TP <- cm["AMR", "AMR"]; FP <- cm["AMR", "Non_AMR"]
  FN <- cm["Non_AMR", "AMR"]; TN <- cm["Non_AMR", "Non_AMR"]
  sens <- TP / (TP + FN); spec <- TN / (TN + FP); prec <- TP / (TP + FP)
  list(cm = cm, akurasi = (TP + TN) / sum(cm), sensitivitas = sens,
       spesifisitas = spec, presisi = prec, F1 = 2 * prec * sens / (prec + sens))
}

# Ambang klasifikasi dipilih dari prediksi out-of-bag (OOB) data LATIH dengan
# indeks Youden (sensitivitas + spesifisitas - 1 maksimum), lalu diterapkan ke
# data uji. Data uji tidak dipakai untuk memilih ambang.
youden_oob <- function(rf, y_train) {
  p <- rf$predictions[, "AMR"]
  ok <- !is.na(p)
  r <- roc(y_train[ok], p[ok], levels = c("Non_AMR", "AMR"), direction = "<", quiet = TRUE)
  as.numeric(coords(r, "best", best.method = "youden", ret = "threshold")[1, 1])
}

fit_eval <- function(X, label, num.trees = 500) {
  df_tr <- data.frame(X[!is_test, , drop = FALSE], label = meta$label[!is_test])
  rf <- ranger(label ~ ., data = df_tr, num.trees = num.trees, probability = TRUE,
               importance = "impurity", seed = 2026)
  prob <- predict(rf, data = data.frame(X[is_test, , drop = FALSE]))$predictions[, "AMR"]
  truth <- meta$label[is_test]
  r <- roc(truth, prob, levels = c("Non_AMR", "AMR"), direction = "<", quiet = TRUE)
  thr <- youden_oob(rf, meta$label[!is_test])
  m <- metrics(truth, prob, thr)
  c(list(model = rf, label = label, prob = prob, roc = r, auc = as.numeric(auc(r)),
         auc_ci = as.numeric(ci.auc(r)), oob = rf$prediction.error, threshold = thr), m)
}

# -----------------------------------------------------------------------------
# 4. Perbandingan: baseline (GC + panjang) vs k = 3, 4, 5
# -----------------------------------------------------------------------------
X <- list(`Baseline GC+panjang` = as.matrix(gc_len(all_dna)),
          `k = 3` = kmer_mat(all_dna, 3), `k = 4` = kmer_mat(all_dna, 4),
          `k = 5` = kmer_mat(all_dna, 5))
fits <- lapply(names(X), function(n) { cat("Melatih", n, "\n"); fit_eval(X[[n]], n) })
names(fits) <- names(X)

perf <- do.call(rbind, lapply(fits, function(f) data.frame(
  Model = f$label, Fitur = ncol(X[[f$label]]),
  AUC = round(f$auc, 4), AUC_CI95 = sprintf("%.3f - %.3f", f$auc_ci[1], f$auc_ci[3]),
  Akurasi = round(f$akurasi, 4), Sensitivitas = round(f$sensitivitas, 4),
  Spesifisitas = round(f$spesifisitas, 4), Presisi = round(f$presisi, 4),
  F1 = round(f$F1, 4), Ambang = round(f$threshold, 3), OOB_Brier = round(f$oob, 4))))
rownames(perf) <- NULL
print(perf)

# -----------------------------------------------------------------------------
# 5. Validasi silang 5-fold berbasis famili gen untuk model utama (k = 4)
# -----------------------------------------------------------------------------
K_MAIN <- 4
Xm <- X[[paste("k =", K_MAIN)]]
fam_fold <- setNames(sample(rep(1:5, length.out = nrow(fam))), fam$famili)
fold <- fam_fold[meta$famili]
cv <- do.call(rbind, lapply(1:5, function(f) {
  tr <- fold != f
  rf <- ranger(label ~ ., data = data.frame(Xm[tr, ], label = meta$label[tr]),
               num.trees = 500, probability = TRUE, seed = 2026)
  p <- predict(rf, data = data.frame(Xm[!tr, ]))$predictions[, "AMR"]
  m <- metrics(meta$label[!tr], p, youden_oob(rf, meta$label[tr]))
  data.frame(Fold = f, AUC = as.numeric(auc(roc(meta$label[!tr], p,
             levels = c("Non_AMR", "AMR"), direction = "<", quiet = TRUE))),
             Akurasi = m$akurasi, Sensitivitas = m$sensitivitas,
             Spesifisitas = m$spesifisitas, F1 = m$F1)
}))
print(cv); print(colMeans(cv[, -1]))

main <- fits[[paste("k =", K_MAIN)]]
cat("Confusion matrix (k = 4, data uji):\n"); print(main$cm)

# -----------------------------------------------------------------------------
# 6. Uji tambahan: gen virulensi (VFDB) yang tidak pernah dilihat model
# -----------------------------------------------------------------------------
p_vf <- predict(main$model, data = data.frame(kmer_mat(vf, K_MAIN)))$predictions[, "AMR"]
vf_summary <- data.frame(n = length(vf), proporsi_diprediksi_AMR = mean(p_vf >= main$threshold),
                         median_prob_AMR = median(p_vf))
print(vf_summary)

# -----------------------------------------------------------------------------
# 7. Visualisasi: ROC, confusion matrix, Top 15 feature importance
# -----------------------------------------------------------------------------
roc_df <- do.call(rbind, lapply(fits, function(f) data.frame(
  Model = sprintf("%s (AUC = %.3f)", f$label, f$auc),
  FPR = 1 - f$roc$specificities, TPR = f$roc$sensitivities)))
p_roc <- ggplot(roc_df, aes(FPR, TPR, colour = Model)) +
  geom_abline(linetype = "dashed", colour = "grey60") + geom_path(linewidth = 1) +
  scale_colour_manual(values = c("grey50", "#FDAE61", "#D7191C", "#2C7BB6")) +
  labs(x = "1 - Spesifisitas (False Positive Rate)", y = "Sensitivitas (True Positive Rate)",
       title = "Kurva ROC deteksi gen AMR (data uji, split per famili gen)", colour = NULL) +
  coord_equal() + theme_bw(base_size = 12) +
  theme(legend.position = c(0.64, 0.2), legend.background = element_rect(colour = "grey80"))
ggsave("figures/roc_kmer_rf.png", p_roc, width = 7, height = 7, dpi = 300)

cm_df <- as.data.frame(main$cm)
p_cm <- ggplot(cm_df, aes(Aktual, Prediksi, fill = Freq)) + geom_tile(colour = "white") +
  geom_text(aes(label = Freq), size = 7) +
  scale_fill_gradient(low = "#F7FBFF", high = "#2171B5") +
  labs(title = sprintf("Confusion matrix (k = 4, ambang Youden = %.2f)", main$threshold)) +
  theme_minimal(base_size = 13) + theme(legend.position = "none")
ggsave("figures/confusion_matrix.png", p_cm, width = 5, height = 4.5, dpi = 300)

imp <- sort(main$model$variable.importance, decreasing = TRUE)
imp_df <- data.frame(kmer = sub("^k_", "", names(imp)), Gini = as.numeric(imp))
freq_amr <- colMeans(Xm[meta$label == "AMR", ])
freq_non <- colMeans(Xm[meta$label == "Non_AMR", ])
imp_df$frek_AMR <- as.numeric(freq_amr[paste0("k_", imp_df$kmer)])
imp_df$frek_Non_AMR <- as.numeric(freq_non[paste0("k_", imp_df$kmer)])
imp_df$lebih_sering_pada <- ifelse(imp_df$frek_AMR > imp_df$frek_Non_AMR, "AMR", "Non_AMR")
p_imp <- ggplot(head(imp_df, 15), aes(reorder(kmer, Gini), Gini, fill = lebih_sering_pada)) +
  geom_col() + coord_flip() +
  scale_fill_manual(values = c(AMR = "#D7191C", Non_AMR = "#2C7BB6"),
                    name = "Lebih sering muncul pada") +
  labs(x = "4-mer", y = "Impurity (Gini) importance",
       title = "Top 15 k-mer paling diskriminatif") +
  theme_bw(base_size = 12) + theme(legend.position = "bottom")
ggsave("figures/feature_importance_kmer.png", p_imp, width = 7, height = 6.5, dpi = 300)

gc_df <- data.frame(Kelas = c(as.character(meta$label), rep("Virulensi (VFDB)", length(vf))),
                    GC = c(gc_len(all_dna)$GC, gc_len(vf)$GC))
p_gc <- ggplot(gc_df, aes(Kelas, GC, fill = Kelas)) + geom_boxplot(outlier.size = 0.4) +
  scale_fill_manual(values = c(AMR = "#D7191C", Non_AMR = "#2C7BB6",
                               `Virulensi (VFDB)` = "#FDAE61")) +
  labs(x = NULL, y = "Proporsi G+C", title = "Kandungan GC per kelas sekuens") +
  theme_bw(base_size = 12) + theme(legend.position = "none")
ggsave("figures/gc_per_kelas.png", p_gc, width = 6, height = 4.5, dpi = 300)

# -----------------------------------------------------------------------------
# 8. Jembatan ke DESeq2: gen K-12 yang tercatat di CARD & perubahan ekspresinya
# -----------------------------------------------------------------------------
deseq <- readRDS("data/processed/deseq2_results.rds")
main_res <- deseq$results[[1]]
amr_deg <- merge(k12_card_hits, main_res[, c("locus_tag", "log2FoldChange", "padj")],
                 by = "locus_tag")
amr_deg <- amr_deg[order(amr_deg$padj), ]
amr_deg$signifikan <- !is.na(amr_deg$padj) & amr_deg$padj < 0.05 &
                      abs(amr_deg$log2FoldChange) >= 1
print(amr_deg)

# -----------------------------------------------------------------------------
# 9. Model final (seluruh data) untuk prediksi FASTA di aplikasi Shiny
# -----------------------------------------------------------------------------
rf_final <- ranger(label ~ ., data = data.frame(Xm, label = meta$label),
                   num.trees = 300, probability = TRUE, seed = 2026)
example_seqs <- list(
  `blaTEM-1 (beta-laktamase, CARD)` = as.character(amr[grep("^TEM-1$", amr_meta$gene)[1]]),
  `rpoB E. coli K-12 (housekeeping)` = as.character(k12[which(k12_gene == "rpoB")[1]])
)
saveRDS(list(
  rf_final = rf_final, k = K_MAIN, threshold = main$threshold, perf = perf, cv = cv, roc = roc_df,
  cm = main$cm, main_metrics = main[c("akurasi", "sensitivitas", "spesifisitas",
                                      "presisi", "F1", "auc", "auc_ci")],
  importance = imp_df, class_n = table(meta$label),
  n_train = sum(!is_test), n_test = sum(is_test), n_k12_flagged = sum(k12_flag),
  vf_summary = vf_summary, amr_deg = amr_deg, gc = gc_df, examples = example_seqs
), "data/processed/kmer_rf_results.rds", compress = "xz")
write.csv(perf, "output/performa_model_kmer_RF.csv", row.names = FALSE)
write.csv(cv, "output/validasi_silang_5fold.csv", row.names = FALSE)
write.csv(amr_deg, "output/gen_CARD_K12_vs_DEG.csv", row.names = FALSE)
writeLines(capture.output(sessionInfo()), "output/sessionInfo_02.txt")
cat("Selesai: data/processed/kmer_rf_results.rds\n")
