# =============================================================================
# deploy_shinyapps.R  -  publikasi AMR-Watch Edu ke shinyapps.io
# Cara pakai (RStudio): buka folder amr-bioinfo-kelompok08 sebagai working
# directory (Session > Set Working Directory > To Source File Location),
# lalu klik "Source". Token TIDAK disimpan di berkas ini.
# =============================================================================

# 1) Paket yang dibutuhkan aplikasi + rsconnect
pkgs <- c("shiny", "bslib", "DT", "ggplot2", "pheatmap", "ranger", "rsconnect")
baru <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(baru)) install.packages(baru)

stopifnot(file.exists("app.R"), file.exists("data/amr_project_bundle.rds"))

# 2) Uji cepat di lokal (tutup jendela aplikasi untuk lanjut)
if (interactive() && isTRUE(askYesNo("Jalankan aplikasi di lokal dulu untuk dicek?")))
  shiny::runApp(".")

# 3) Hubungkan akun shinyapps.io (sekali saja per komputer)
#    Ambil di shinyapps.io > menu nama akun > Tokens > Show > "Show secret" > Copy.
#    Tempelkan perintah rsconnect::setAccountInfo(...) yang disalin dari sana ke Console.
if (nrow(rsconnect::accounts()) == 0) {
  message("Belum ada akun shinyapps.io yang terhubung.\n",
          "Tempel perintah rsconnect::setAccountInfo(...) dari halaman Tokens ke Console,\n",
          "lalu jalankan berkas ini lagi.")
} else {
  # 4) Publikasi: hanya app.R + bundle .rds (tanpa Bioconductor di server)
  rsconnect::deployApp(
    appDir   = ".",
    appName  = "amr-watch-edu",
    appTitle = "AMR-Watch Edu - Kelompok 8",
    appFiles = c("app.R", "data/amr_project_bundle.rds"),
    forceUpdate = TRUE
  )
  acc <- rsconnect::accounts()$name[1]
  message("\nTautan aplikasi: https://", acc, ".shinyapps.io/amr-watch-edu/\n",
          "Salin tautan ini ke README.md, laporan bagian 4.1, dan slide 10.")
}
