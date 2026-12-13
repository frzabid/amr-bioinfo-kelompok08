# =============================================================================
# 01_preprocessing.R
# Proyek UAS Bioinformatika - Kelompok 8
# Resistensi Antimikroba (AMR) dan Virulensi Patogen (SDG 3 & 12)
#
# Alur kerja inti transkriptomik:
#   GSE223493 (raw gene counts) -> filter -> DESeq2 (Binomial Negatif, uji Wald,
#   koreksi FDR Benjamini-Hochberg) -> VST -> PCA, Volcano Plot, Clustered Heatmap
#
# Semua komputasi berat dilakukan di sini; hasil disimpan dalam data/*.rds
# agar app.R (R Shiny) cukup memuat objek ringan.
# =============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(Biostrings)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(RColorBrewer)
})

set.seed(2026)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE); dir.create("output", showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 1. Akuisisi data
#    GSE223493_Raw_Gene_counts.tsv.gz : NCBI GEO, Grezal dkk. (2023) Mol Biol Evol
#    GCF_000005845.2 CDS              : NCBI RefSeq, E. coli K-12 MG1655 (anotasi)
# -----------------------------------------------------------------------------
counts_raw <- read.delim("data/raw/GSE223493_Raw_Gene_counts.tsv.gz",
                         row.names = 1, check.names = FALSE)
cat("Dimensi matriks cacah mentah:", dim(counts_raw), "\n")

# Anotasi locus_tag (b-number) -> nama gen & produk protein dari FASTA CDS
cds <- readDNAStringSet("data/raw/GCF_000005845.2_ASM584v2_cds_from_genomic.fna.gz")
hdr <- names(cds)
get_tag <- function(x, tag) {
  m <- regmatches(x, regexpr(paste0("\\[", tag, "=[^]]*\\]"), x))
  out <- rep(NA_character_, length(x))
  out[grepl(paste0("\\[", tag, "="), x)] <- sub(paste0("\\[", tag, "=([^]]*)\\]"), "\\1", m)
  out
}
annot <- data.frame(locus_tag = get_tag(hdr, "locus_tag"),
                    gene      = get_tag(hdr, "gene"),
                    product   = get_tag(hdr, "protein"),
                    stringsAsFactors = FALSE)
annot <- annot[!duplicated(annot$locus_tag) & !is.na(annot$locus_tag), ]
rownames(annot) <- annot$locus_tag

# -----------------------------------------------------------------------------
# 2. Metadata sampel
#    CC*_0   : galur leluhur BW25113 (rentan), dipanen pada menit ke-0
#    CC*_120 : leluhur setelah 120 menit siprofloksasin -> DIKELUARKAN
#              (bukan perbandingan resisten vs rentan, melainkan respons stres)
#    7 galur mutan resisten (masing-masing 3 replikat biologis)
# -----------------------------------------------------------------------------
strain_map <- c(CC = "Leluhur (rentan)", SeZ3 = "envZ A396T", SgA2 = "gyrA D87G",
                SmR = "marR V84E", SpQ = "phoQ G384C", SrC = "rpoC A784V",
                SsR = "soxR L139*", `4` = "trkH T350K")
keep <- !grepl("_120$", colnames(counts_raw))
counts <- as.matrix(counts_raw[, keep])
storage.mode(counts) <- "integer"

prefix <- sub("^(CC)\\d_0$", "\\1", colnames(counts))
prefix <- sub("_\\d$", "", prefix)
prefix <- sub("^4[ABC]$", "4", prefix)
coldata <- data.frame(
  sample   = colnames(counts),
  strain   = factor(strain_map[prefix], levels = strain_map),
  group    = factor(ifelse(prefix == "CC", "Rentan", "Resisten"),
                    levels = c("Rentan", "Resisten")),
  row.names = colnames(counts)
)
print(table(coldata$group))
print(table(coldata$strain))

# -----------------------------------------------------------------------------
# 3. Prapemrosesan: filter gen berekspresi rendah
#    Pertahankan gen dengan >= 10 read pada sedikitnya 3 sampel (ukuran grup terkecil)
# -----------------------------------------------------------------------------
keep_gene <- rowSums(counts >= 10) >= 3
counts_f <- counts[keep_gene, ]
cat("Gen sebelum filter:", nrow(counts), "| sesudah filter:", nrow(counts_f), "\n")
qc <- data.frame(sample = colnames(counts), library_size = colSums(counts),
                 detected_genes = colSums(counts > 0), strain = coldata$strain)

# -----------------------------------------------------------------------------
# 4. DESeq2: model Binomial Negatif + uji Wald + koreksi FDR (BH)
#    (a) Kontras utama  : Resisten (21 sampel) vs Rentan (3 sampel)
#    (b) Kontras per galur: tiap mutan vs leluhur (untuk eksplorasi di Shiny)
# -----------------------------------------------------------------------------
dds <- DESeqDataSetFromMatrix(counts_f, coldata, design = ~ group)
dds <- DESeq(dds, test = "Wald")
sf <- sizeFactors(dds)

add_annot <- function(res) {
  df <- as.data.frame(res)
  df$locus_tag <- rownames(df)
  df$gene    <- ifelse(is.na(annot[df$locus_tag, "gene"]), df$locus_tag,
                       annot[df$locus_tag, "gene"])
  df$product <- annot[df$locus_tag, "product"]
  df <- df[order(df$padj), c("locus_tag", "gene", "product", "baseMean",
                             "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]
  rownames(df) <- NULL
  df
}

res_main <- results(dds, contrast = c("group", "Resisten", "Rentan"),
                    alpha = 0.05, pAdjustMethod = "BH")
summary(res_main)
res_list <- list(`Semua galur resisten vs Leluhur` = add_annot(res_main))

dds_s <- DESeqDataSetFromMatrix(counts_f, coldata, design = ~ strain)
dds_s <- DESeq(dds_s, test = "Wald")
for (s in levels(coldata$strain)[-1]) {
  r <- results(dds_s, contrast = c("strain", s, "Leluhur (rentan)"),
               alpha = 0.05, pAdjustMethod = "BH")
  res_list[[paste0(s, " vs Leluhur")]] <- add_annot(r)
}

lfc_cut <- 1; padj_cut <- 0.05
deg_summary <- do.call(rbind, lapply(names(res_list), function(n) {
  d <- res_list[[n]]
  data.frame(kontras = n,
             naik  = sum(d$padj < padj_cut & d$log2FoldChange >  lfc_cut, na.rm = TRUE),
             turun = sum(d$padj < padj_cut & d$log2FoldChange < -lfc_cut, na.rm = TRUE))
}))
deg_summary$total <- deg_summary$naik + deg_summary$turun
print(deg_summary)

# Gen yang konsisten berubah pada >= 5 dari 7 galur (sinyal "stereotipik")
strain_res <- res_list[-1]
sig_mat <- sapply(strain_res, function(d) {
  s <- ifelse(d$padj < padj_cut & abs(d$log2FoldChange) > lfc_cut,
              sign(d$log2FoldChange), 0)
  s[is.na(s)] <- 0
  setNames(s, d$locus_tag)[rownames(counts_f)]
})
shared <- data.frame(locus_tag = rownames(sig_mat),
                     n_naik = rowSums(sig_mat > 0), n_turun = rowSums(sig_mat < 0))
shared$gene <- ifelse(is.na(annot[shared$locus_tag, "gene"]), shared$locus_tag,
                      annot[shared$locus_tag, "gene"])
shared$product <- annot[shared$locus_tag, "product"]
shared <- shared[pmax(shared$n_naik, shared$n_turun) >= 5, ]
shared <- shared[order(-pmax(shared$n_naik, shared$n_turun)), ]
cat("Gen berubah searah pada >=5 dari 7 galur:", nrow(shared), "\n")

# -----------------------------------------------------------------------------
# 5. Transformasi VST + PCA
# -----------------------------------------------------------------------------
vsd <- vst(dds, blind = FALSE)
vmat <- assay(vsd)
top_var <- head(order(apply(vmat, 1, var), decreasing = TRUE), 500)
pca <- prcomp(t(vmat[top_var, ]), center = TRUE, scale. = FALSE)
var_exp <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
pca_df <- data.frame(pca$x[, 1:4], coldata)

strain_cols <- setNames(c("#222222", brewer.pal(7, "Set2")), levels(coldata$strain))

p_pca <- ggplot(pca_df, aes(PC1, PC2, colour = strain, shape = group)) +
  geom_point(size = 3.5, alpha = 0.9) +
  scale_colour_manual(values = strain_cols, name = "Galur") +
  scale_shape_manual(values = c(Rentan = 17, Resisten = 16), name = "Fenotipe") +
  labs(x = paste0("PC1 (", var_exp[1], "% variansi)"),
       y = paste0("PC2 (", var_exp[2], "% variansi)"),
       title = "Plot PCA - 500 gen paling bervariasi (VST)",
       subtitle = "GSE223493: galur E. coli resisten vs leluhur rentan") +
  theme_bw(base_size = 12)
ggsave("figures/pca_plot.png", p_pca, width = 8, height = 5.5, dpi = 300)

# -----------------------------------------------------------------------------
# 6. Volcano plot (kontras utama)
# -----------------------------------------------------------------------------
volc <- res_list[[1]]
volc$kategori <- "Tidak signifikan"
volc$kategori[volc$padj < padj_cut & volc$log2FoldChange >  lfc_cut] <- "Naik pada resisten"
volc$kategori[volc$padj < padj_cut & volc$log2FoldChange < -lfc_cut] <- "Turun pada resisten"
# padj = 0 (underflow numerik) dibatasi ke nilai positif terkecil agar tidak Inf
min_p <- min(volc$padj[volc$padj > 0], na.rm = TRUE)
volc$padj_plot <- pmax(volc$padj, min_p)
lab <- rbind(head(volc[volc$kategori == "Turun pada resisten", ], 10),
             head(volc[volc$kategori == "Naik pada resisten", ], 10))
p_volc <- ggplot(volc[!is.na(volc$padj), ],
                 aes(log2FoldChange, -log10(padj_plot), colour = kategori)) +
  geom_point(alpha = 0.6, size = 1.4) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", colour = "grey40") +
  geom_hline(yintercept = -log10(padj_cut), linetype = "dashed", colour = "grey40") +
  geom_text_repel(data = lab, aes(label = gene), size = 3, colour = "black",
                  max.overlaps = 30) +
  scale_colour_manual(values = c("Naik pada resisten" = "#D7301F",
                                 "Turun pada resisten" = "#2B8CBE",
                                 "Tidak signifikan" = "grey75"), name = NULL) +
  labs(x = "log2 Fold Change (Resisten / Rentan)", y = "-log10(padj)",
       title = "Volcano Plot - Resisten vs Rentan",
       subtitle = sprintf("Ambang: |log2FC| > %g dan padj (FDR) < %g", lfc_cut, padj_cut)) +
  theme_bw(base_size = 12) + theme(legend.position = "bottom")
ggsave("figures/volcano_plot.png", p_volc, width = 8, height = 6.5, dpi = 300)

# -----------------------------------------------------------------------------
# 7. Clustered heatmap 50 DEG teratas (z-score VST, klaster Euclidean + complete)
# -----------------------------------------------------------------------------
top_deg <- head(volc$locus_tag[volc$kategori != "Tidak signifikan"], 50)
hm <- vmat[top_deg, ]
rownames(hm) <- volc$gene[match(top_deg, volc$locus_tag)]
hm_z <- t(scale(t(hm)))
ann_col <- data.frame(Galur = coldata$strain, Fenotipe = coldata$group,
                      row.names = rownames(coldata))
ann_colors <- list(Galur = strain_cols,
                   Fenotipe = c(Rentan = "#FDB863", Resisten = "#5E3C99"))
png("figures/clustered_heatmap.png", width = 9, height = 11, units = "in", res = 300)
pheatmap(hm_z, annotation_col = ann_col, annotation_colors = ann_colors,
         color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(101),
         clustering_distance_rows = "euclidean", clustering_distance_cols = "euclidean",
         clustering_method = "complete", fontsize_row = 7, fontsize_col = 8,
         main = "Clustered Heatmap - 50 DEG teratas (z-score VST)")
dev.off()

# -----------------------------------------------------------------------------
# 8. Simpan objek ringan untuk Shiny (.rds terkompresi)
# -----------------------------------------------------------------------------
saveRDS(list(
  coldata = coldata, qc = qc, sizeFactors = sf,
  vst = vmat, pca = pca_df, var_exp = var_exp,
  results = res_list, deg_summary = deg_summary, shared = shared,
  annot = annot, n_genes = c(raw = nrow(counts), filtered = nrow(counts_f)),
  strain_cols = strain_cols
), "data/processed/deseq2_results.rds", compress = "xz")

write.csv(res_list[[1]], "output/DEG_resisten_vs_rentan.csv", row.names = FALSE)
write.csv(deg_summary, "output/ringkasan_DEG_per_kontras.csv", row.names = FALSE)
write.csv(shared, "output/gen_bersama_lintas_galur.csv", row.names = FALSE)

# =============================================================================
# BAGIAN B (ANALISIS PENDUKUNG) - GSE220559
# Respons transkriptomik TERINDUKSI: E. coli K-12 MG1655 (galur rentan) dipapar
# antibiotik pada konsentrasi IC50 vs kontrol air (Bie dkk., 2023).
# Dipakai sebagai pembanding: apakah perubahan ekspresi KONSTITUTIF pada galur
# resisten (Bagian A) mirip dengan respons sesaat terhadap paparan antibiotik?
# Kloramfenikol & eritromisin (pelarut etanol) dikeluarkan -> 24 sampel.
# =============================================================================
files <- list.files("data/raw/GSE220559", pattern = "\\.txt\\.gz$", full.names = TRUE)
gsms  <- sub("_.*", "", basename(files))
gene_ids <- read.delim(files[1], check.names = FALSE)[[1]]
count_b <- sapply(files, function(f) {
  d <- read.delim(f, check.names = FALSE)
  stopifnot(identical(d[[1]], gene_ids))
  as.integer(round(d[[2]]))                       # kolom ke-2 = raw readcount
})
rownames(count_b) <- gene_ids; colnames(count_b) <- gsms

sm <- readLines(gzfile("data/raw/GSE220559_series_matrix.txt.gz"))
parse_line <- function(tag) {
  x <- strsplit(sm[startsWith(sm, tag)][1], "\t")[[1]][-1]
  gsub('"', "", x)
}
meta_b <- data.frame(gsm = parse_line("!Sample_geo_accession"),
                     title = parse_line("!Sample_title"))
meta_b <- meta_b[match(colnames(count_b), meta_b$gsm), ]
cond <- trimws(sapply(strsplit(meta_b$title, ","), `[`, 2))
cond <- sub("^treated with ", "", cond)
cond <- gsub(" ", "_", trimws(cond))
meta_b$condition <- cond
print(table(meta_b$condition))

keep_s <- !meta_b$condition %in% c("chloramphenicol", "erythromycin", "ethanol_control")
count_b <- count_b[, keep_s]
coldata_b <- data.frame(condition = relevel(factor(meta_b$condition[keep_s]),
                                            ref = "water_control"),
                        row.names = colnames(count_b))
dds_b <- DESeqDataSetFromMatrix(count_b, coldata_b, design = ~ condition)
dds_b <- DESeq(dds_b[rowSums(counts(dds_b) >= 10) >= 3, ], test = "Wald")
abx <- setdiff(levels(coldata_b$condition), "water_control")
res_b <- setNames(lapply(abx, function(a)
  add_annot(results(dds_b, contrast = c("condition", a, "water_control"),
                    alpha = 0.05, pAdjustMethod = "BH"))), paste(abx, "vs kontrol air"))
deg_summary_b <- do.call(rbind, lapply(names(res_b), function(n) {
  d <- res_b[[n]]
  data.frame(kontras = n,
             naik  = sum(d$padj < padj_cut & d$log2FoldChange >=  lfc_cut, na.rm = TRUE),
             turun = sum(d$padj < padj_cut & d$log2FoldChange <= -lfc_cut, na.rm = TRUE))
}))
deg_summary_b$total <- deg_summary_b$naik + deg_summary_b$turun
print(deg_summary_b)

vsd_b <- vst(dds_b, blind = FALSE); vmat_b <- assay(vsd_b)
tv_b  <- head(order(apply(vmat_b, 1, var), decreasing = TRUE), 500)
pca_b <- prcomp(t(vmat_b[tv_b, ]))
var_b <- round(100 * pca_b$sdev^2 / sum(pca_b$sdev^2), 1)
pca_b_df <- data.frame(pca_b$x[, 1:4], coldata_b)
p_pca_b <- ggplot(pca_b_df, aes(PC1, PC2, colour = condition)) +
  geom_point(size = 3.5) +
  scale_colour_brewer(palette = "Dark2", name = "Perlakuan") +
  labs(x = paste0("PC1 (", var_b[1], "% variansi)"), y = paste0("PC2 (", var_b[2], "% variansi)"),
       title = "PCA GSE220559 - respons terinduksi paparan antibiotik (IC50)") +
  theme_bw(base_size = 12)
ggsave("figures/pca_plot_GSE220559.png", p_pca_b, width = 8, height = 5.5, dpi = 300)

# Perbandingan konstitutif (A) vs terinduksi (B): korelasi log2FC
# gyrA D87G (resistensi fluorokuinolon) vs paparan siprofloksasin (fluorokuinolon)
a <- res_list[["gyrA D87G vs Leluhur"]]; b <- res_b[["ciprofloxacin vs kontrol air"]]
cmp <- merge(a[, c("locus_tag", "gene", "log2FoldChange", "padj")],
             b[, c("locus_tag", "log2FoldChange", "padj")], by = "locus_tag",
             suffixes = c("_gyrA", "_cipro"))
cmp <- cmp[complete.cases(cmp), ]
r_cmp <- cor.test(cmp$log2FoldChange_gyrA, cmp$log2FoldChange_cipro, method = "spearman")
print(r_cmp)
cor_all <- sapply(res_list[-1], function(a) sapply(res_b, function(b) {
  m <- merge(a[, c("locus_tag", "log2FoldChange")], b[, c("locus_tag", "log2FoldChange")],
             by = "locus_tag")
  cor(m[, 2], m[, 3], method = "spearman", use = "complete.obs")
}))
print(round(cor_all, 2))
p_cmp <- ggplot(cmp, aes(log2FoldChange_cipro, log2FoldChange_gyrA)) +
  geom_hline(yintercept = 0, colour = "grey70") + geom_vline(xintercept = 0, colour = "grey70") +
  geom_point(alpha = 0.35, size = 1) +
  geom_smooth(method = "lm", se = FALSE, colour = "#D7301F") +
  labs(x = "log2FC paparan siprofloksasin vs kontrol (GSE220559, terinduksi)",
       y = "log2FC mutan gyrA D87G vs leluhur (GSE223493, konstitutif)",
       title = sprintf("Respons terinduksi vs konstitutif (Spearman rho = %.2f)",
                       r_cmp$estimate)) +
  theme_bw(base_size = 11)
ggsave("figures/konstitutif_vs_terinduksi.png", p_cmp, width = 7, height = 6, dpi = 300)

saveRDS(list(coldata = coldata_b, vst = vmat_b, pca = pca_b_df, var_exp = var_b,
             results = res_b, deg_summary = deg_summary_b,
             cor_constitutive_induced = cor_all, rho_gyrA_cipro = unname(r_cmp$estimate)),
        "data/processed/deseq2_gse220559.rds", compress = "xz")
write.csv(deg_summary_b, "output/ringkasan_DEG_GSE220559.csv", row.names = FALSE)

writeLines(capture.output(sessionInfo()), "output/sessionInfo_01.txt")
cat("Selesai: data/processed/deseq2_results.rds & deseq2_gse220559.rds\n")
