# AMR-Watch Edu — Proyek UAS Bioinformatika Kelompok 8

**Resistensi Antimikroba (AMR) dan Virulensi Patogen** · SDG 3 & SDG 12
Program Studi S1 Sains Data, FMIPA Universitas Negeri Surabaya — TA 2026/2027

🔗 **Aplikasi daring (shinyapps.io):** https://kelompok8bioinformatika.shinyapps.io/amr-watch-edu/

| Anggota | NIM | Peran |
|---|---|---|
| Muhammad Fariz Abid Ramadhana (Ketua) | 23031554030 | k-mer & Random Forest, R Shiny, GitHub, laporan & salindia |
| Muhammad Fahmi Syihab | 23031554218 | Akuisisi GEO, DESeq2, PCA/Volcano/Heatmap |

## Ringkasan

1. **Transkriptomik inti (DESeq2):** galur *E. coli* BW25113 yang membawa 7 mutasi resistensi
   (envZ, gyrA, marR, phoQ, rpoC, soxR, trkH; 3 replikat per galur) dibandingkan dengan galur leluhur yang rentan
   (**GSE223493**). Hasil: 401 DEG (padj < 0,05; |log2FC| > 1), didominasi oleh penekanan sistem pengambilan besi
   (enterobaktin, *fep*, *fhu*, *cirA*, *fiu*) dan kenaikan penyimpan besi (*ftnA*, *bfr*, *sodB*).
2. **Analisis pendukung:** respons sesaat *E. coli* K-12 MG1655 terhadap 7 antibiotik vs kontrol air (**GSE220559**),
   dipakai untuk membandingkan perubahan *konstitutif* (mutan resisten) dengan perubahan *terinduksi* (paparan).
3. **Ekstensi Sains Data (Pertemuan 12):** frekuensi 4-mer + Random Forest (`ranger`) untuk membedakan gen AMR (CARD)
   dari gen inti *E. coli* K-12. AUC data uji 0,968; akurasi 91,3%; F1 0,906 (pemisahan latih/uji per famili gen).

## Struktur repositori

```
amr-bioinfo-kelompok08/
├── 01_preprocessing.R        # DESeq2 GSE223493 (utama) + GSE220559 (pendukung), 3 plot wajib
├── 02_kmer_randomforest.R    # k-mer + Random Forest (ranger), ROC, confusion matrix, importance
├── 03_build_bundle.R         # menggabungkan hasil menjadi data/amr_project_bundle.rds
├── app.R                     # aplikasi R Shiny (bslib::page_navbar, 4 tab)
├── deploy_shinyapps.R        # publikasi ke shinyapps.io
├── laporan_kelompok08.Rmd    # sumber laporan teknis
├── data/
│   ├── amr_project_bundle.rds    # SATU-SATUNYA berkas yang dibaca app.R (±3,4 MB)
│   ├── processed/                # hasil antara (.rds)
│   └── raw/                      # data mentah publik (lihat "Sumber data")
├── figures/                  # pca_plot.png, volcano_plot.png, clustered_heatmap.png, dll.
└── output/                   # tabel CSV hasil analisis + sessionInfo
```

## Menjalankan ulang (reprodusibel)

Semua jalur relatif terhadap folder repositori (tanpa `C:/Users/...`). Buka `amr-bioinfo-kelompok08` sebagai
working directory di RStudio, lalu:

```r
# 1) Paket (sekali saja)
install.packages(c("ggplot2", "ggrepel", "pheatmap", "RColorBrewer", "ranger", "pROC",
                   "shiny", "bslib", "DT", "rsconnect", "rmarkdown"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("DESeq2", "Biostrings"))

# 2) Komputasi berat (±1 menit dan ±5 menit)
source("01_preprocessing.R")
source("02_kmer_randomforest.R")
source("03_build_bundle.R")

# 3) Jalankan aplikasi secara lokal
shiny::runApp()
```

`set.seed(2026)` dipakai di semua skrip. Versi paket yang dipakai tercatat di `output/sessionInfo_01.txt`
dan `output/sessionInfo_02.txt`.

## Publikasi ke shinyapps.io

Cara cepat: buka `deploy_shinyapps.R` di RStudio lalu klik **Source**. Atau manual:

```r
# Token: shinyapps.io > Account > Tokens > Show > Copy to clipboard
rsconnect::setAccountInfo(name = "AKUN", token = "TOKEN", secret = "SECRET")
rsconnect::deployApp(appDir = ".", appName = "amr-watch-edu",
                     appFiles = c("app.R", "data/amr_project_bundle.rds"))
```

Hanya `app.R` dan `data/amr_project_bundle.rds` yang diunggah, sehingga aplikasi tidak memerlukan Bioconductor
di server dan tetap di bawah batas memori 1 GB.

## Sumber data & lisensi (Etika Sains Terbuka)

| Data | Sumber | Sitasi |
|---|---|---|
| GSE223493 raw gene counts | NCBI GEO | Grézal G, dkk. (2023) *Mol Biol Evol* 40(2):msad020. PMID 36718533 |
| GSE220559 raw read counts | NCBI GEO | Bie L, dkk. (2023) *Microbiol Spectr* 11(2):e00317-23. PMID 36853057 |
| CDS *E. coli* K-12 MG1655 | NCBI RefSeq GCF_000005845.2 | Blattner FR, dkk. (1997) *Science* 277:1453 |
| Gen AMR | CARD, via basis data bawaan ABRicate (2018-07-16) | Jia B, dkk. (2017) *Nucleic Acids Res* 45:D566 |
| Gen virulensi | VFDB, via ABRicate (2018-07-16) | Chen L, dkk. (2016) *Nucleic Acids Res* 44:D694 |

Data NCBI tersedia untuk publik tanpa pembatasan penggunaan sesuai kebijakan NCBI; CARD bebas dipakai untuk
keperluan akademik. Kode di repositori ini berlisensi MIT.
