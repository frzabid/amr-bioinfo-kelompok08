# =============================================================================
# app.R - AMR-Watch Edu
# Proyek UAS Bioinformatika - Kelompok 8: Resistensi Antimikroba (AMR) dan
# Virulensi Patogen (SDG 3 & SDG 12)
#
# Aplikasi HANYA memuat hasil komputasi yang sudah jadi (data/amr_project_bundle.rds).
# Normalisasi DESeq2 dan pelatihan Random Forest dijalankan di 01_ s.d. 03_*.R,
# sehingga aplikasi tetap ringan untuk server gratis shinyapps.io (RAM 1 GB).
# =============================================================================

library(shiny)
library(bslib)
library(DT)
library(ggplot2)
library(pheatmap)
library(ranger)

B  <- readRDS("data/amr_project_bundle.rds")
ML <- B$ml

# ---------------------------------------------------------------------------
# Fungsi bantu
# ---------------------------------------------------------------------------
kmer_profile <- function(seq, k, kmer_names) {
  s <- toupper(gsub("[^A-Za-z]", "", seq))
  n <- nchar(s)
  if (n < k) return(NULL)
  sub <- substring(s, 1:(n - k + 1), k:n)
  sub <- sub[!grepl("[^ACGT]", sub)]
  if (length(sub) == 0) return(NULL)
  tab <- table(factor(sub, levels = sub("^k_", "", kmer_names)))
  out <- as.numeric(tab) / sum(tab)
  df <- as.data.frame(t(out)); names(df) <- kmer_names
  df
}

parse_fasta <- function(txt) {
  lines <- trimws(strsplit(txt, "\n")[[1]])
  lines <- lines[nzchar(lines)]
  if (length(lines) == 0) return(list())
  if (!startsWith(lines[1], ">")) lines <- c(">sekuens_1", lines)
  hdr <- which(startsWith(lines, ">"))
  ends <- c(hdr[-1] - 1, length(lines))
  setNames(lapply(seq_along(hdr), function(i)
    if (ends[i] > hdr[i]) paste(lines[(hdr[i] + 1):ends[i]], collapse = "") else ""),
    sub("^>\\s*", "", lines[hdr]))
}

kmer_vars <- ML$rf_final$forest$independent.variable.names

card_kpi <- function(title, value, sub = NULL, theme = "primary")
  value_box(title = title, value = value, p(sub), theme = theme)

# ---------------------------------------------------------------------------
# UI
# ---------------------------------------------------------------------------
ui <- page_navbar(
  title = "AMR-Watch Edu",
  theme = bs_theme(version = 5, bootswatch = "flatly", primary = "#1F5F8B"),
  fillable = FALSE,

  # ---- Tab 1: Beranda & Sains Terbuka ------------------------------------
  nav_panel("Beranda & Sains Terbuka", icon = icon("house"),
    layout_columns(col_widths = c(8, 4),
      card(
        card_header("Resistensi antimikroba: masalah yang tidak terlihat"),
        p("Resistensi antimikroba (AMR) membuat antibiotik yang dulu ampuh tidak lagi bekerja.",
          "AMR-Watch Edu menggabungkan dua jalur analisis untuk memahami fenomena ini pada",
          tags$i("Escherichia coli"), ":"),
        tags$ol(
          tags$li(tags$b("Transkriptomik (DESeq2)"), " - gen apa yang ekspresinya berubah pada galur",
                  " resisten dibandingkan galur leluhur yang rentan (GSE223493), dan bagaimana",
                  " perbandingannya dengan respons sesaat saat bakteri dipapar antibiotik (GSE220559)."),
          tags$li(tags$b("Deteksi gen AMR (k-mer + Random Forest)"), " - menebak apakah suatu sekuens",
                  " DNA merupakan gen resistensi hanya dari pola komposisi 4-mer, tanpa alignment.")
        )
      ),
      card(
        card_header("Keterkaitan SDGs"),
        p(tags$b("SDG 3"), " - Kehidupan sehat: memahami mekanisme resistensi untuk mendukung terapi yang tepat."),
        p(tags$b("SDG 12"), " - Konsumsi & produksi bertanggung jawab: mendorong penggunaan antibiotik",
          " berbasis bukti dan praktik sains terbuka (data publik, kode terbuka, sitasi jelas).")
      )
    ),
    layout_columns(col_widths = c(4, 4, 4),
      card_kpi("Sampel RNA-Seq utama", "24", "7 galur resisten x 3 replikat + 3 leluhur", "primary"),
      card_kpi("DEG resisten vs rentan",
               B$datasets$GSE223493$deg_summary$total[1], "padj < 0,05 dan |log2FC| > 1", "danger"),
      card_kpi("AUC deteksi gen AMR", sprintf("%.3f", ML$main_metrics$auc),
               "Random Forest 4-mer, data uji per famili gen", "success")
    ),
    layout_columns(col_widths = c(6, 6),
      card(
        card_header("Proposisi nilai Edu-Technoecopreneurship"),
        tags$ul(
          tags$li(tags$b("Edu:"), " modul ajar interaktif transkriptomik dan machine learning untuk",
                  " mahasiswa/praktikum - slider ambang statistik langsung memperlihatkan efek FDR dan fold change."),
          tags$li(tags$b("Techno:"), " skrining cepat sekuens gen tanpa alignment; cukup tempel FASTA."),
          tags$li(tags$b("Ecopreneurship:"), " purwarupa layanan skrining awal AMR berbiaya rendah untuk",
                  " laboratorium kampus, klinik hewan, dan peternakan (model langganan modul praktikum + konsultasi),",
                  " mengurangi pemakaian antibiotik coba-coba.")
        )
      ),
      card(
        card_header("Atribusi data & lisensi (Etika Sains Terbuka)"),
        tags$ul(style = "font-size:0.9em",
          tags$li(tags$b("GSE223493"), " - Grézal G, Spohn R, Méhi O, dkk. (2023). Plasticity and stereotypic",
                  " rewiring of the transcriptome upon bacterial evolution of antibiotic resistance.",
                  tags$i(" Mol Biol Evol"), " 40(2). PMID 36718533."),
          tags$li(tags$b("GSE220559"), " - Bie L, Zhang M, Wang J, dkk. (2023). Comparative analysis of",
                  " transcriptomic response of E. coli K-12 MG1655 to nine representative classes of antibiotics.",
                  tags$i(" Microbiol Spectr"), ". PMID 36853057."),
          tags$li(tags$b("Sekuens gen AMR:"), " CARD (Jia dkk., 2017); gen virulensi: VFDB (Chen dkk., 2016);",
                  " keduanya dari basis data bawaan ABRicate (T. Seemann), versi 2018-07-16."),
          tags$li(tags$b("Genom pembanding:"), " E. coli K-12 MG1655, NCBI RefSeq GCF_000005845.2."),
          tags$li(tags$b("Lisensi:"), " data NCBI GEO/RefSeq tersedia publik tanpa pembatasan penggunaan menurut",
                  " kebijakan NCBI; CARD gratis untuk penggunaan akademik. Kode aplikasi: lisensi MIT.")
        )
      )
    )
  ),

  # ---- Tab 2: Eksplorasi Transkriptomik -----------------------------------
  nav_panel("Eksplorasi Transkriptomik", icon = icon("chart-line"),
    layout_sidebar(
      sidebar = sidebar(width = 300,
        selectInput("ds", "Dataset", choices = c(
          "GSE223493 - resisten vs rentan (utama)" = "GSE223493",
          "GSE220559 - paparan antibiotik (pendukung)" = "GSE220559")),
        uiOutput("kontras_ui"),
        sliderInput("lfc", "Ambang |log2 Fold Change|", min = 0, max = 5, value = 1, step = 0.25),
        sliderInput("padj", "Ambang padj (FDR)", min = 0.001, max = 0.1, value = 0.05, step = 0.001),
        sliderInput("topn", "Jumlah gen teratas di heatmap", min = 10, max = 50, value = 30, step = 5),
        downloadButton("dl", "Unduh tabel DEG terfilter (CSV)")
      ),
      layout_columns(col_widths = c(4, 4, 4),
        uiOutput("vb_total"), uiOutput("vb_up"), uiOutput("vb_down")),
      layout_columns(col_widths = c(6, 6),
        card(full_screen = TRUE, card_header("Volcano Plot"), plotOutput("volcano", height = 460)),
        card(full_screen = TRUE, card_header("Plot PCA (VST, 500 gen paling bervariasi)"),
             plotOutput("pca", height = 460))
      ),
      card(full_screen = TRUE, card_header("Clustered Heatmap (z-score VST per gen)"),
           plotOutput("heatmap", height = 640)),
      card(card_header("Tabel pencarian gen"), DTOutput("tabel"))
    )
  ),

  # ---- Tab 3: Deteksi Gen AMR ---------------------------------------------
  nav_panel("Deteksi Gen AMR (k-mer + RF)", icon = icon("dna"),
    layout_columns(col_widths = c(3, 3, 3, 3),
      card_kpi("AUC-ROC", sprintf("%.3f", ML$main_metrics$auc),
               sprintf("IK95%% %.3f-%.3f", ML$main_metrics$auc_ci[1], ML$main_metrics$auc_ci[3]), "primary"),
      card_kpi("Akurasi", sprintf("%.1f%%", 100 * ML$main_metrics$akurasi), "data uji", "secondary"),
      card_kpi("Sensitivitas", sprintf("%.1f%%", 100 * ML$main_metrics$sensitivitas), "gen AMR terdeteksi", "danger"),
      card_kpi("F1-score", sprintf("%.3f", ML$main_metrics$F1),
               sprintf("ambang Youden = %.2f", ML$threshold), "success")
    ),
    layout_columns(col_widths = c(5, 7),
      card(
        card_header("Coba prediksi: tempel sekuens DNA (FASTA)"),
        textAreaInput("fasta", NULL, rows = 8, width = "100%",
                      placeholder = ">gen_uji\nATGAGTATTCAACATTTCCGTGTCGCC..."),
        div(actionButton("contoh_amr", "Contoh: blaTEM-1", class = "btn-sm btn-outline-danger"),
            actionButton("contoh_non", "Contoh: rpoB K-12", class = "btn-sm btn-outline-primary"),
            actionButton("prediksi", "Prediksi", class = "btn-primary")),
        br(), tableOutput("hasil_prediksi"),
        p(class = "text-muted", style = "font-size:0.85em",
          "Model dilatih pada gen AMR CARD vs gen inti E. coli K-12. Hasil adalah skrining awal,",
          " bukan diagnosis; konfirmasi dengan alignment (BLAST/RGI/AMRFinderPlus) dan uji kepekaan antibiotik.")
      ),
      navset_card_tab(
        nav_panel("Kurva ROC", plotOutput("roc", height = 430)),
        nav_panel("Confusion matrix", plotOutput("cm", height = 380), tableOutput("cm_tab")),
        nav_panel("Top 15 k-mer", plotOutput("imp", height = 430)),
        nav_panel("Perbandingan model", tableOutput("perf"),
                  h6("Validasi silang 5-fold (berbasis famili gen)"), tableOutput("cv"))
      )
    )
  ),

  # ---- Tab 4: Interpretasi Biologis & Panduan -----------------------------
  nav_panel("Interpretasi & Panduan", icon = icon("book-open"),
    layout_columns(col_widths = c(6, 6),
      card(
        card_header("Temuan utama"),
        tags$ol(
          tags$li(tags$b("Penekanan sistem pengambilan besi."), " Pada ketujuh galur resisten, gen",
                  " biosintesis & transpor siderofor enterobaktin (entABCDEFS, fepA-G, fes), transporter",
                  " ferrichrome (fhuA-F), cirA, fiu, dan nrdHIEF turun tajam, sedangkan penyimpan besi",
                  " ftnA, bfr, dan sodB naik. Pola ini mengarah ke regulon Fur: sel resisten tampak",
                  " 'kenyang besi' dan menekan pengambilan Fe yang dapat memicu stres oksidatif."),
          tags$li(tags$b("Mekanisme spesifik per mutasi."), " Mutan marR menaikkan marR/marA (operon",
                  " resistensi multiobat), mutan soxR menaikkan soxS dan sedikit menaikkan pompa efluks acrAB, sedangkan",
                  " mutan gyrA menurunkan porin ompF/ompC (membatasi masuknya obat)."),
          tags$li(tags$b("Konstitutif berbeda dari terinduksi."), " Perubahan ekspresi bawaan galur",
                  " resisten hampir tidak berkorelasi dengan respons sesaat terhadap paparan antibiotik",
                  " (|rho| Spearman <= 0,25). Resistensi bukan sekadar 'respons stres yang terkunci'."),
          tags$li(tags$b("Deteksi AMR berbasis k-mer."), " Komposisi 4-mer membedakan gen AMR dari gen inti",
                  " E. coli dengan AUC ~0,97, jauh di atas baseline GC + panjang. Namun sebagian besar gen",
                  " virulensi (VFDB) juga diberi skor tinggi: model menangkap ciri gen 'asing' yang diperoleh",
                  " lewat transfer gen horizontal, tidak hanya fungsi resistensi.")
        )
      ),
      card(
        card_header("Konstitutif (mutan) vs terinduksi (paparan): korelasi Spearman log2FC"),
        plotOutput("cor_hm", height = 420)
      )
    ),
    card(
      card_header("Panduan penggunaan singkat"),
      tags$ol(
        tags$li("Tab ", tags$b("Eksplorasi Transkriptomik"), ": pilih dataset dan kontras, geser ambang",
                " |log2FC| dan padj; volcano, heatmap, dan tabel ikut berubah. Ketik nama gen (mis. ",
                tags$code("soxS"), ", ", tags$code("ompF"), ") di kotak pencarian tabel."),
        tags$li("Unduh daftar DEG terfilter dengan tombol CSV untuk analisis lanjutan (mis. pengayaan GO/KEGG)."),
        tags$li("Tab ", tags$b("Deteksi Gen AMR"), ": tempel satu atau beberapa sekuens nukleotida FASTA",
                " (A/C/G/T, minimal 150 nt disarankan) lalu tekan ", tags$b("Prediksi"), "."),
        tags$li("Kode sumber dan langkah reproduksi lengkap tersedia di repositori GitHub kelompok (lihat README.md).")
      )
    )
  ),
  nav_spacer(),
  nav_item(tags$span(class = "navbar-text small", "Kelompok 8 - Bioinformatika UNESA 2026"))
)

# ---------------------------------------------------------------------------
# Server
# ---------------------------------------------------------------------------
server <- function(input, output, session) {

  D <- reactive(B$datasets[[input$ds]])

  output$kontras_ui <- renderUI({
    selectInput("kontras", "Kontras", choices = names(D()$results))
  })

  res <- reactive({
    req(input$kontras, input$kontras %in% names(D()$results))
    d <- D()$results[[input$kontras]]
    d$status <- "Tidak signifikan"
    sig <- !is.na(d$padj) & d$padj < input$padj
    d$status[sig & d$log2FoldChange >=  input$lfc] <- "Naik"
    d$status[sig & d$log2FoldChange <= -input$lfc] <- "Turun"
    d
  })
  deg <- reactive({ d <- res(); d[d$status != "Tidak signifikan", ] })

  output$vb_total <- renderUI(value_box("DEG total", nrow(deg()), theme = "primary"))
  output$vb_up    <- renderUI(value_box("Naik (upregulated)", sum(deg()$status == "Naik"), theme = "danger"))
  output$vb_down  <- renderUI(value_box("Turun (downregulated)", sum(deg()$status == "Turun"), theme = "info"))

  output$volcano <- renderPlot({
    d <- res(); d <- d[!is.na(d$padj), ]
    mp <- min(d$padj[d$padj > 0]); d$y <- -log10(pmax(d$padj, mp))
    lab <- rbind(head(d[d$status == "Naik", ], 8), head(d[d$status == "Turun", ], 8))
    ggplot(d, aes(log2FoldChange, y, colour = status)) +
      geom_point(alpha = 0.6, size = 1.3) +
      geom_vline(xintercept = c(-input$lfc, input$lfc), linetype = "dashed", colour = "grey40") +
      geom_hline(yintercept = -log10(input$padj), linetype = "dashed", colour = "grey40") +
      geom_text(data = lab, aes(label = gene), colour = "black", size = 3.2,
                vjust = -0.6, check_overlap = TRUE) +
      scale_colour_manual(values = c(Naik = "#D7301F", Turun = "#2B8CBE", `Tidak signifikan` = "grey75")) +
      labs(x = "log2 Fold Change", y = "-log10(padj)", colour = NULL, subtitle = input$kontras) +
      theme_bw(base_size = 13) + theme(legend.position = "bottom")
  })

  output$pca <- renderPlot({
    p <- D()$pca; gc <- D()$group_col; v <- D()$var_exp
    ggplot(p, aes(PC1, PC2, colour = .data[[gc]])) + geom_point(size = 3.5) +
      labs(x = paste0("PC1 (", v[1], "%)"), y = paste0("PC2 (", v[2], "%)"), colour = NULL) +
      theme_bw(base_size = 13) + theme(legend.position = "right")
  })

  output$heatmap <- renderPlot({
    g <- head(deg()$locus_tag, input$topn)
    validate(need(length(g) >= 2, "Kurang dari 2 gen lolos ambang. Longgarkan slider."))
    m <- D()$vst[g, , drop = FALSE]
    rownames(m) <- deg()$gene[match(g, deg()$locus_tag)]
    z <- t(scale(t(m))); z[is.na(z)] <- 0
    ann <- D()$coldata[, D()$group_col, drop = FALSE]
    pheatmap(z, annotation_col = ann, fontsize_row = 8, fontsize_col = 8,
             color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(101),
             clustering_method = "complete", border_color = NA)
  })

  output$tabel <- renderDT({
    d <- res()[, c("locus_tag", "gene", "product", "baseMean", "log2FoldChange", "padj", "status")]
    datatable(d, rownames = FALSE, filter = "top", options = list(pageLength = 10, scrollX = TRUE)) |>
      formatSignif(c("baseMean", "log2FoldChange", "padj"), 3)
  })

  output$dl <- downloadHandler(
    filename = function() paste0("DEG_", gsub("[^A-Za-z0-9]+", "_", input$kontras), ".csv"),
    content = function(f) write.csv(deg(), f, row.names = FALSE)
  )

  # ---- Tab 3 ----
  observeEvent(input$contoh_amr, updateTextAreaInput(session, "fasta",
    value = paste0(">blaTEM-1_beta-laktamase\n", ML$examples[[1]])))
  observeEvent(input$contoh_non, updateTextAreaInput(session, "fasta",
    value = paste0(">rpoB_E.coli_K-12\n", ML$examples[[2]])))

  pred <- eventReactive(input$prediksi, {
    s <- parse_fasta(input$fasta)
    validate(need(length(s) > 0, "Tempel minimal satu sekuens DNA."))
    rows <- lapply(names(s), function(n) {
      x <- kmer_profile(s[[n]], ML$k, kmer_vars)
      if (is.null(x)) return(data.frame(Sekuens = n, Panjang_nt = nchar(s[[n]]),
                                        Prob_AMR = NA, Prediksi = "Sekuens tidak valid"))
      p <- predict(ML$rf_final, data = x)$predictions[, "AMR"]
      data.frame(Sekuens = n, Panjang_nt = nchar(gsub("[^A-Za-z]", "", s[[n]])),
                 Prob_AMR = round(p, 3),
                 Prediksi = ifelse(p >= ML$threshold, "Kemungkinan gen AMR", "Bukan gen AMR"))
    })
    do.call(rbind, rows)
  })
  output$hasil_prediksi <- renderTable(pred(), striped = TRUE)

  output$roc <- renderPlot({
    ggplot(ML$roc, aes(FPR, TPR, colour = Model)) +
      geom_abline(linetype = "dashed", colour = "grey60") + geom_path(linewidth = 1) +
      coord_equal() + labs(x = "1 - Spesifisitas", y = "Sensitivitas", colour = NULL) +
      theme_bw(base_size = 13) + theme(legend.position = "bottom", legend.direction = "vertical")
  })
  output$cm <- renderPlot({
    cm <- as.data.frame(ML$cm)
    ggplot(cm, aes(Aktual, Prediksi, fill = Freq)) + geom_tile(colour = "white") +
      geom_text(aes(label = Freq), size = 8) +
      scale_fill_gradient(low = "#F7FBFF", high = "#2171B5") +
      theme_minimal(base_size = 14) + theme(legend.position = "none")
  })
  output$cm_tab <- renderTable(data.frame(
    Metrik = c("Akurasi", "Sensitivitas (recall)", "Spesifisitas", "Presisi", "F1-score"),
    Nilai = sprintf("%.3f", unlist(ML$main_metrics[c("akurasi", "sensitivitas", "spesifisitas", "presisi", "F1")]))))
  output$imp <- renderPlot({
    d <- head(ML$importance, 15)
    ggplot(d, aes(reorder(kmer, Gini), Gini, fill = lebih_sering_pada)) + geom_col() + coord_flip() +
      scale_fill_manual(values = c(AMR = "#D7191C", Non_AMR = "#2C7BB6"), name = "Lebih sering pada") +
      labs(x = "4-mer", y = "Impurity (Gini) importance") +
      theme_bw(base_size = 13) + theme(legend.position = "bottom")
  })
  output$perf <- renderTable(ML$perf[, c("Model", "Fitur", "AUC", "AUC_CI95", "Akurasi",
                                          "Sensitivitas", "Spesifisitas", "F1")], digits = 3)
  output$cv <- renderTable(rbind(ML$cv, data.frame(Fold = "Rerata", t(colMeans(ML$cv[, -1])))), digits = 3)

  # ---- Tab 4 ----
  output$cor_hm <- renderPlot({
    m <- B$cor_constitutive_induced
    rownames(m) <- sub(" vs kontrol air", "", rownames(m))
    colnames(m) <- sub(" vs Leluhur", "", colnames(m))
    pheatmap(m, display_numbers = TRUE, number_format = "%.2f", cluster_rows = FALSE,
             cluster_cols = FALSE, breaks = seq(-0.5, 0.5, length.out = 101),
             color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
             main = "Baris: paparan antibiotik (GSE220559) | Kolom: mutan resisten (GSE223493)",
             fontsize = 10, angle_col = 45)
  })
}

shinyApp(ui, server)
