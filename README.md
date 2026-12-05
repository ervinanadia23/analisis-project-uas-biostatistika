# Pemodelan Risiko Mortalitas Pasien Gagal Jantung Menggunakan Regresi Cox

Repositori ini berisi skrip R dan hasil luaran (*output*) untuk Proyek Akhir / UAS mata kuliah **Biostatistika**. Analisis berfokus pada pemodelan risiko mortalitas pasien gagal jantung menggunakan Regresi Cox Proportional Hazards serta evaluasi hubungan nonlinear.

## Tujuan Analisis
1. Mendeskripsikan karakteristik klinis pasien gagal jantung.
2. Mengestimasi probabilitas *survival* menggunakan metode Kaplan-Meier.
3. Menganalisis hubungan faktor klinis terhadap *hazard* mortalitas menggunakan regresi Cox univariat dan multivariat.
4. Mengevaluasi hubungan nonlinear pada variabel usia (`age`) dan fraksi ejeksi (`ejection_fraction`) melalui perbandingan model Cox linear dan kuadratik.
5. Menguji asumsi *proportional hazards* menggunakan residual Schoenfeld.
6. Mengevaluasi performa diskriminasi model menggunakan *Harrell's C-index*.

## Variabel Utama
* **Prediktor:** `age`, `ejection_fraction`, `serum_creatinine`, `serum_sodium`, serta faktor klinis lainnya.
* **Outcome:** `time` (lama *follow-up* dalam hari) dan `DEATH_EVENT` (`1` = meninggal, `0` = tersensor).

## Struktur Repositori
* `Analisis Survival Gagal Jantung.R` — Skrip utama untuk seluruh tahapan analisis data, pemodelan, pengujian asumsi, dan pembuatan visualisasi.
* `Output_Project_Akhir/Tabel/` — 22 file tabel hasil analisis dalam format `.csv`.
* `Output_Project_Akhir/Grafik/` — 13 file visualisasi distribusi dan kurva *survival* dalam format `.png`.
* `analisis-project-uas-biostatistika.Rproj` — File proyek RStudio.

## Kebutuhan *Package* R
Skrip dirancang untuk memasang otomatis *package* yang belum tersedia. *Package* utama yang digunakan:
* `survival`
* `dplyr`
* `ggplot2`
* `patchwork`

## Cara Menjalankan
1. Unduh atau *clone* repositori ini.
2. Buka file `analisis-project-uas-biostatistika.Rproj` di RStudio.
3. Buka dan jalankan seluruh baris kode pada `Analisis Survival Gagal Jantung.R`.

## Penulis
* **Ervina Nadia Salsabila**
* **Muzayingatun Safitri**

Program Studi Statistika, Fakultas Matematika dan Ilmu Pengetahuan Alam, Universitas Gadjah Mada
