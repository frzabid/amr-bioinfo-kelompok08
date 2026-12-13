@echo off
REM ==========================================================================
REM push_github.bat - unggah folder ini ke GitHub (repo amr-bioinfo-kelompok08)
REM Syarat: Git for Windows terpasang (https://git-scm.com/download/win)
REM         dan repo kosong https://github.com/frzabid/amr-bioinfo-kelompok08 sudah dibuat.
REM Login GitHub ditangani jendela Git Credential Manager (sekali saja).
REM ==========================================================================
cd /d "%~dp0"

where git >nul 2>nul || (echo Git belum terpasang. Pasang dari https://git-scm.com/download/win & pause & exit /b 1)

git config user.name >nul 2>nul || (
  set /p GNAME=Nama untuk commit GitHub:
  set /p GMAIL=Email akun GitHub:
)
if defined GNAME git config --global user.name "%GNAME%"
if defined GMAIL git config --global user.email "%GMAIL%"

if not exist ".git" git init -b main
git add .
git commit -m "Proyek UAS Bioinformatika Kelompok 8: DESeq2, k-mer Random Forest, dan aplikasi R Shiny AMR-Watch Edu"
git remote get-url origin >nul 2>nul || git remote add origin https://github.com/frzabid/amr-bioinfo-kelompok08.git
git push -u origin main

echo.
echo Selesai. Cek: https://github.com/frzabid/amr-bioinfo-kelompok08
pause
