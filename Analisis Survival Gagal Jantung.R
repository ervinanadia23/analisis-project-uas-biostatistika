# ANALISIS #
# Pemodelan Risiko Mortalitas Pasien Gagal Jantung Menggunakan Regresi Cox dengan Evaluasi Hubungan Nonlinear dan Kinerja Model
paket <- c("survival", "dplyr", "ggplot2", "patchwork")

# Cek package
paket_belum_ada <- paket[!vapply(paket, requireNamespace, logical(1),
                                 quietly = TRUE)]

# Memasang otomatis hanya package yang belum tersedia
if (length(paket_belum_ada) > 0) {
  install.packages(paket_belum_ada, repos = "https://cloud.r-project.org")
}

suppressPackageStartupMessages({
  library(survival)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

# --- Direktori kerja ---
FOLDER_KERJA <- NULL

# Fungsi untuk mendeteksi folder tempat script ini disimpan
cari_folder_script <- function() {
  # Kasus 1: script dijalankan dengan source()
  for (i in rev(seq_len(sys.nframe()))) {
    berkas <- sys.frame(i)$ofile
    if (!is.null(berkas)) return(dirname(normalizePath(berkas)))
  }
  # Kasus 2: script dijalankan dari terminal dengan Rscript
  argumen <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(argumen) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", argumen[1]))))
  }
  # Kasus 3: script dijalankan baris demi baris di RStudio
  if (requireNamespace("rstudioapi", quietly = TRUE) &&
      rstudioapi::isAvailable()) {
    berkas <- rstudioapi::getActiveDocumentContext()$path
    if (nzchar(berkas)) return(dirname(berkas))
  }
  # Cadangan: direktori kerja saat ini
  getwd()
}

if (is.null(FOLDER_KERJA)) FOLDER_KERJA <- cari_folder_script()
setwd(FOLDER_KERJA)

# --- Struktur folder keluaran ---
DIR_OUTPUT    <- "Output_Project_Akhir"
DIR_TABEL     <- file.path(DIR_OUTPUT, "Tabel")
DIR_GRAFIK    <- file.path(DIR_OUTPUT, "Grafik")
DIR_RINGKASAN <- file.path(DIR_OUTPUT, "Ringkasan")
DIR_MODEL     <- file.path(DIR_OUTPUT, "Model")

for (d in c(DIR_TABEL, DIR_GRAFIK, DIR_RINGKASAN, DIR_MODEL)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# --- Konstanta analisis ---
ALFA         <- 0.05                      # taraf signifikansi
Z_KRITIS     <- qnorm(1 - ALFA / 2)       # nilai z untuk interval 95%
BATAS_USIA   <- 60                        # batas kelompok usia (hanya untuk KM)
PEMISAH_CSV  <- ","                       # ganti ";" bila Excel memakai titik koma
PREDIKTOR    <- c("age", "ejection_fraction", "serum_creatinine",
                  "serum_sodium", "diabetes")

# Nama variabel dalam bahasa Indonesia
LABEL <- c(age = "Usia",
           ejection_fraction = "Fraksi ejeksi",
           serum_creatinine = "Serum kreatinin",
           serum_sodium = "Natrium serum",
           diabetes = "Diabetes",
           time = "Waktu follow-up",
           DEATH_EVENT = "Status mortalitas",
           "I(age^2)" = "Usia (kuadrat)",
           "I(ejection_fraction^2)" = "Fraksi ejeksi (kuadrat)")

# Satuan pengukuran (mengacu pada Chicco & Jurman, 2020)
SATUAN <- c(age = "tahun", ejection_fraction = "%",
            serum_creatinine = "mg/dL", serum_sodium = "mEq/L",
            diabetes = "0/1", time = "hari", DEATH_EVENT = "0/1")

# Frasa satuan kenaikan untuk interpretasi hazard ratio
FRASA_HR <- c(
  age = "Setiap kenaikan usia 1 tahun",
  ejection_fraction = "Setiap kenaikan fraksi ejeksi 1 poin persentase",
  serum_creatinine = "Setiap kenaikan serum kreatinin 1 mg/dL",
  serum_sodium = "Setiap kenaikan natrium serum 1 mEq/L",
  diabetes = "Status diabetes (dibandingkan tanpa diabetes)")

# --- Fungsi format angka (desimal koma) ---
# Memformat angka dengan jumlah desimal tertentu
angka <- function(x, d = 3) {
  ifelse(is.na(x), "NA",
         trimws(formatC(x, format = "f", digits = d, decimal.mark = ",")))
}

# Menempelkan satuan pada angka (tanda % tanpa spasi)
dengan_satuan <- function(x, v) {
  paste0(x, ifelse(SATUAN[[v]] == "%", "%", paste0(" ", SATUAN[[v]])))
}

# Menggabungkan daftar kata: "a", "a dan b", "a, b, dan c"
gabung_kata <- function(x) {
  n <- length(x)
  if (n == 0) return("tidak ada")
  if (n == 1) return(x)
  if (n == 2) return(paste(x, collapse = " dan "))
  paste0(paste(x[-n], collapse = ", "), ", dan ", x[n])
}

# Memformat p-value untuk tabel; 4 desimal bila sangat dekat dengan alfa
nilai_p <- function(p) {
  vapply(p, function(v) {
    if (is.na(v)) "NA"
    else if (v < 0.001) "<0,001"
    else if (abs(v - ALFA) < 0.0005) angka(v, 4)
    else angka(v, 3)
  }, character(1))
}

# Memformat p-value untuk kalimat
kalimat_p <- function(p) {
  teks <- nilai_p(p)
  ifelse(startsWith(teks, "<"), paste0("p ", "< ", sub("<", "", teks)),
         paste0("p = ", teks))
}

# Memformat interval kepercayaan
selang <- function(bawah, atas, d = 3) {
  paste0(angka(bawah, d), " - ", angka(atas, d))
}

# Keputusan pengujian hipotesis
keputusan <- function(p) ifelse(p <= ALFA, "H0 ditolak", "H0 tidak ditolak")

# --- Fungsi penyimpanan tabel dan grafik ---
daftar_tabel  <- data.frame()   # katalog judul dan keterangan tabel
daftar_grafik <- data.frame()   # katalog judul grafik

# Menyimpan tabel ke CSV sekaligus menampilkannya di console
simpan_tabel <- function(df, nama, judul, keterangan = "", tampil = TRUE) {
  write.table(df, file.path(DIR_TABEL, paste0(nama, ".csv")),
              sep = PEMISAH_CSV, row.names = FALSE, qmethod = "double",
              fileEncoding = "UTF-8")
  daftar_tabel <<- rbind(daftar_tabel, data.frame(
    Berkas = paste0(nama, ".csv"), Judul = judul, Keterangan = keterangan))
  cat("\n", judul, "\n", strrep("-", min(nchar(judul), 90)), "\n", sep = "")
  if (tampil) print(df, row.names = FALSE, right = FALSE)
  if (nzchar(keterangan)) cat("Keterangan:", keterangan, "\n")
  invisible(df)
}

# Menyimpan grafik PNG 300 dpi sekaligus menampilkannya di panel Plots
simpan_grafik <- function(grafik, nama, judul, lebar = 7, tinggi = 4.8) {
  ggsave(file.path(DIR_GRAFIK, paste0(nama, ".png")), plot = grafik,
         width = lebar, height = tinggi, units = "in", dpi = 300, bg = "white")
  daftar_grafik <<- rbind(daftar_grafik, data.frame(
    Berkas = paste0(nama, ".png"), Judul = judul))
  if (interactive()) print(grafik)
  invisible(grafik)
}

# --- Fungsi pencatatan interpretasi dan pengujian hipotesis ---
catatan_interpretasi <- character(0)   # narasi Hasil dan Pembahasan
registri_uji <- data.frame()           # seluruh pengujian hipotesis

# Menambahkan judul bagian pada narasi
judul_narasi <- function(teks) {
  catatan_interpretasi <<- c(catatan_interpretasi, "", toupper(teks),
                             strrep("=", nchar(teks)))
  cat("\n\n#### ", toupper(teks), " ####\n", sep = "")
}

# Menambahkan paragraf interpretasi
narasi <- function(...) {
  paragraf <- paste0(...)
  baris <- strwrap(paragraf, width = 90)
  catatan_interpretasi <<- c(catatan_interpretasi, "", baris)
  cat("\n", paste(baris, collapse = "\n"), "\n", sep = "")
}

# Mencatat satu pengujian hipotesis lengkap dengan tujuh komponennya
catat_uji <- function(analisis, objek, h0, h1, nama_statistik, statistik,
                      df, p, simpulan_tolak, simpulan_gagal) {
  registri_uji <<- rbind(registri_uji, data.frame(
    No = nrow(registri_uji) + 1,
    Analisis = analisis,
    Objek = objek,
    H0 = h0,
    H1 = h1,
    Alfa = angka(ALFA, 2),
    Statistik_uji = nama_statistik,
    Nilai_statistik = angka(statistik, 3),
    df = df,
    p_value = nilai_p(p),
    Keputusan = keputusan(p),
    Kesimpulan = ifelse(p <= ALFA, simpulan_tolak, simpulan_gagal)))
}

# --- Tema grafik yang seragam ---
WARNA_UTAMA <- "#2B5C8A"
WARNA_KEDUA <- "#C0562F"

tema_akademik <- theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(size = 10, colour = "grey30"),
        plot.caption = element_text(size = 8.5, colour = "grey30", hjust = 0),
        panel.grid.minor = element_blank(),
        legend.position = "top",
        plot.title.position = "plot",
        plot.caption.position = "plot")

# Label sumbu dengan desimal koma
label_koma <- function(x) {
  vapply(x, function(v) {
    if (is.na(v)) NA_character_
    else format(v, decimal.mark = ",", scientific = FALSE, trim = TRUE)
  }, character(1))
}

# IMPORT DATASET
NAMA_DATA <- "heart_failure_clinical_records_dataset.csv"

# Bila file tidak ditemukan
if (file.exists(NAMA_DATA)) {
  lokasi_data <- NAMA_DATA
} else if (interactive()) {
  message("File data tidak ditemukan. Silakan pilih file CSV.")
  lokasi_data <- file.choose()
} else {
  stop("File '", NAMA_DATA, "' tidak ditemukan pada folder: ", getwd())
}

# Membaca data CSV (pemisah koma, baris pertama sebagai nama variabel)
data_mentah <- read.csv(lokasi_data, header = TRUE, stringsAsFactors = FALSE)

# PEMERIKSAAN DAN PREPROCESSING DATA
judul_narasi("1. Persiapan data dan pemeriksaan awal")

# --- Struktur, dimensi, dan nama variabel ---
cat("\n[str]\n");   str(data_mentah)
cat("\n[dim]\n");   print(dim(data_mentah))
cat("\n[names]\n"); print(names(data_mentah))

# Menghentikan analisis bila ada variabel penelitian yang tidak tersedia
variabel_analisis <- c(PREDIKTOR, "time", "DEATH_EVENT")
variabel_hilang <- setdiff(variabel_analisis, names(data_mentah))
if (length(variabel_hilang) > 0) {
  stop("Variabel tidak ditemukan: ", paste(variabel_hilang, collapse = ", "))
}

# --- Missing value dan duplikasi ---
jumlah_missing <- colSums(is.na(data_mentah))      # missing per variabel
jumlah_duplikat <- sum(duplicated(data_mentah))    # baris yang identik penuh

# --- Tipe data, rentang, dan validitas nilai ---
variabel_biner <- c("anaemia", "diabetes", "high_blood_pressure", "sex",
                    "smoking", "DEATH_EVENT")

# Menghitung jumlah nilai yang tidak masuk akal pada setiap variabel
jumlah_tidak_valid <- vapply(names(data_mentah), function(v) {
  x <- data_mentah[[v]]
  if (!is.numeric(x)) return(sum(!is.na(x)))
  if (v %in% variabel_biner) return(sum(!x %in% c(0, 1), na.rm = TRUE))
  if (v == "ejection_fraction") return(sum(x <= 0 | x > 100, na.rm = TRUE))
  sum(x <= 0, na.rm = TRUE)
}, numeric(1))

tabel_struktur <- data.frame(
  Variabel = names(data_mentah),
  Tipe_R = vapply(data_mentah, function(x) class(x)[1], character(1)),
  Skala = ifelse(names(data_mentah) %in% variabel_biner, "Biner", "Numerik"),
  Peran = ifelse(names(data_mentah) %in% PREDIKTOR, "Prediktor",
          ifelse(names(data_mentah) %in% c("time", "DEATH_EVENT"),
                 "Variabel survival", "Tidak digunakan dalam model")),
  N_terisi = colSums(!is.na(data_mentah)),
  N_missing = jumlah_missing,
  N_nilai_unik = vapply(data_mentah, function(x) length(unique(x)), integer(1)),
  Minimum = vapply(data_mentah, function(x) format(min(x, na.rm = TRUE),
                   decimal.mark = ","), character(1)),
  Maksimum = vapply(data_mentah, function(x) format(max(x, na.rm = TRUE),
                    decimal.mark = ","), character(1)),
  Rentang = vapply(data_mentah, function(x) format(diff(range(x, na.rm = TRUE)),
                   decimal.mark = ","), character(1)),
  N_tidak_valid = jumlah_tidak_valid,
  row.names = NULL)

simpan_tabel(tabel_struktur, "Tabel_01a_struktur_variabel",
             "Tabel 1a. Struktur dan pemeriksaan setiap variabel",
             "Nilai tidak valid: biner selain 0/1, nilai <= 0, atau fraksi ejeksi di luar 0-100%.")

# --- Konsistensi waktu dan status kejadian ---
n_waktu_tidak_positif <- sum(data_mentah$time <= 0, na.rm = TRUE)
n_waktu_tidak_bulat   <- sum(data_mentah$time %% 1 != 0, na.rm = TRUE)
n_status_tidak_valid  <- sum(!data_mentah$DEATH_EVENT %in% c(0, 1))
n_pasangan_hilang     <- sum(is.na(data_mentah$time) !=
                             is.na(data_mentah$DEATH_EVENT))

# --- Penanganan data ---
# Analisis memakai kasus lengkap pada variabel penelitian agar seluruh model
# dibentuk dari observasi yang sama. Baris dikeluarkan HANYA bila datanya
# kosong atau waktu/status tidak valid (secara metodologis tidak dapat dipakai).
baris_layak <- complete.cases(data_mentah[, variabel_analisis]) &
  data_mentah$time > 0 & data_mentah$DEATH_EVENT %in% c(0, 1)
data_hf <- data_mentah[which(baris_layak), ]
n_dikeluarkan <- nrow(data_mentah) - nrow(data_hf)

n_total    <- nrow(data_hf)
n_kejadian <- sum(data_hf$DEATH_EVENT == 1)
n_sensor   <- sum(data_hf$DEATH_EVENT == 0)

# --- Pemeriksaan nilai yang tidak lazim ---
n_usia_desimal <- sum(data_hf$age %% 1 != 0)

# Serum kreatinin umumnya dicatat 1 desimal; nilai 2 desimal yang berulang
# diperiksa distribusinya terhadap outcome
sc <- data_hf$serum_creatinine
dua_desimal <- abs(sc * 10 - round(sc * 10)) > 1e-8
nilai_berulang <- as.numeric(names(which(table(sc[dua_desimal]) >= 5)))

tabel_nilai_berulang <- do.call(rbind, lapply(nilai_berulang, function(v) {
  baris <- sc == v
  data.frame(Serum_kreatinin = angka(v, 2),
             Jumlah = sum(baris),
             Meninggal = sum(data_hf$DEATH_EVENT[baris] == 1),
             Tersensor = sum(data_hf$DEATH_EVENT[baris] == 0))
}))

tabel_pemeriksaan <- data.frame(
  Pemeriksaan = c("Jumlah observasi pada file", "Jumlah variabel",
                  "Total missing value", "Baris duplikat",
                  "Waktu follow-up <= 0", "Waktu follow-up bukan bilangan bulat",
                  "Status kejadian selain 0/1",
                  "Waktu dan status tidak berpasangan",
                  "Observasi dikeluarkan", "Observasi dianalisis",
                  "Kejadian meninggal (DEATH_EVENT = 1)",
                  "Tersensor (DEATH_EVENT = 0)",
                  "Rentang waktu follow-up (hari)",
                  "Nilai usia bukan bilangan bulat",
                  "Serum kreatinin 2 desimal yang berulang (>= 5 kali)"),
  Hasil = c(nrow(data_mentah), ncol(data_mentah), sum(jumlah_missing),
            jumlah_duplikat, n_waktu_tidak_positif, n_waktu_tidak_bulat,
            n_status_tidak_valid, n_pasangan_hilang, n_dikeluarkan, n_total,
            paste0(n_kejadian, " (", angka(100 * n_kejadian / n_total, 1), "%)"),
            paste0(n_sensor, " (", angka(100 * n_sensor / n_total, 1), "%)"),
            paste(min(data_hf$time), "-", max(data_hf$time)),
            n_usia_desimal, sum(sc %in% nilai_berulang)))

simpan_tabel(tabel_pemeriksaan, "Tabel_01b_ringkasan_pemeriksaan_data",
             "Tabel 1b. Ringkasan pemeriksaan kualitas data")

if (!is.null(tabel_nilai_berulang)) {
  simpan_tabel(tabel_nilai_berulang, "Tabel_01c_nilai_berulang_kreatinin",
    "Tabel 1c. Distribusi outcome pada nilai serum kreatinin berulang",
    "Pemeriksaan kualitas data; tidak ada nilai yang diubah atau dihapus.")
}

narasi("Dataset terdiri atas ", nrow(data_mentah), " observasi dan ",
       ncol(data_mentah), " variabel. Pemeriksaan menunjukkan ",
       sum(jumlah_missing), " missing value dan ", jumlah_duplikat,
       " baris duplikat. Terdapat ", n_waktu_tidak_positif,
       " waktu follow-up yang tidak positif dan ", n_status_tidak_valid,
       " kode status di luar 0/1. ",
       if (n_dikeluarkan == 0)
         "Seluruh observasi dipertahankan dalam analisis."
       else paste0(n_dikeluarkan, " observasi dikeluarkan karena data variabel ",
         "penelitian kosong atau waktu/status tidak valid (analisis kasus ",
         "lengkap); hal ini berpotensi menimbulkan bias bila data tidak hilang ",
         "secara acak."),
       " Sebanyak ", n_kejadian, " pasien (",
       angka(100 * n_kejadian / n_total, 1), "%) meninggal dan ", n_sensor,
       " pasien (", angka(100 * n_sensor / n_total, 1), "%) tersensor. ",
       "Pengodean outcome asli dipertahankan.")

if (!is.null(tabel_nilai_berulang) || n_usia_desimal > 0) {
  rincian <- if (!is.null(tabel_nilai_berulang)) paste(sprintf(
    "nilai %s mg/dL muncul %d kali (%d meninggal, %d tersensor)",
    tabel_nilai_berulang$Serum_kreatinin, tabel_nilai_berulang$Jumlah,
    tabel_nilai_berulang$Meninggal, tabel_nilai_berulang$Tersensor),
    collapse = "; ") else "tidak ada nilai kreatinin berulang"
  narasi("Catatan kualitas data: terdapat ", n_usia_desimal,
    " nilai usia bukan bilangan bulat, dan pada serum kreatinin ", rincian,
    ". Pola nilai dua desimal yang berulang dapat mengindikasikan imputasi ",
    "pada data sumber, tetapi dokumentasi yang dirujuk tidak menjelaskannya ",
    "sehingga hal tersebut tidak dapat dipastikan. Apabila nilai tersebut ",
    "memang hasil imputasi yang bergantung pada outcome, hubungan prediktor ",
    "dengan mortalitas dapat terdistorsi. Observasi tidak dihapus karena ",
    "tidak ada dasar untuk menyatakannya salah; temuan ini dilaporkan sebagai ",
    "keterbatasan.")
}

# --- Variabel berlabel untuk deskripsi dan grafik ---
# Variabel numerik asli (0/1) tetap digunakan dalam pemodelan
data_hf <- data_hf %>%
  mutate(
    diabetes_f = factor(diabetes, levels = c(0, 1),
                        labels = c("Tanpa diabetes", "Diabetes")),
    status_f = factor(DEATH_EVENT, levels = c(0, 1),
                      labels = c("Tersensor", "Meninggal")),
    kelompok_usia = factor(
      ifelse(age >= BATAS_USIA, paste(BATAS_USIA, "tahun ke atas"),
             paste("di bawah", BATAS_USIA, "tahun")),
      levels = c(paste("di bawah", BATAS_USIA, "tahun"),
                 paste(BATAS_USIA, "tahun ke atas"))))

# ANALISIS STATISTIK DESKRIPTIF
judul_narasi("2. Analisis statistik deskriptif")

variabel_numerik <- c("age", "ejection_fraction", "serum_creatinine",
                      "serum_sodium", "time")

# --- Tabel variabel numerik ---
# Kuartil menggunakan definisi baku R (type = 7)
tabel_numerik <- do.call(rbind, lapply(variabel_numerik, function(v) {
  x <- data_hf[[v]]
  data.frame(Variabel = LABEL[[v]], Satuan = SATUAN[[v]], n = sum(!is.na(x)),
             Mean = angka(mean(x), 2), SD = angka(sd(x), 2),
             Median = angka(median(x), 2),
             Q1 = angka(quantile(x, 0.25), 2), Q3 = angka(quantile(x, 0.75), 2),
             Minimum = angka(min(x), 2), Maksimum = angka(max(x), 2))
}))

simpan_tabel(tabel_numerik, "Tabel_02a_deskriptif_numerik",
             "Tabel 2a. Karakteristik numerik pasien (keseluruhan sampel)")

# --- abel variabel kategorik ---
buat_frekuensi <- function(faktor, nama) {
  frek <- table(faktor)
  data.frame(Variabel = nama, Kategori = names(frek),
             Frekuensi = as.integer(frek),
             Persentase = angka(100 * as.numeric(frek) / sum(frek), 1))
}

tabel_kategorik <- rbind(buat_frekuensi(data_hf$diabetes_f, "Diabetes"),
                         buat_frekuensi(data_hf$status_f, "Status mortalitas"))

simpan_tabel(tabel_kategorik, "Tabel_02b_deskriptif_kategorik",
             "Tabel 2b. Karakteristik kategorik pasien (keseluruhan sampel)")

# --- Karakteristik berdasarkan status mortalitas ---
kelompok <- list(Keseluruhan = data_hf,
                 Tersensor = filter(data_hf, DEATH_EVENT == 0),
                 Meninggal = filter(data_hf, DEATH_EVENT == 1))
nama_kolom <- paste0(names(kelompok), " (n = ", vapply(kelompok, nrow, 1L), ")")

baris_numerik <- do.call(rbind, lapply(variabel_numerik, function(v) {
  mean_sd <- vapply(kelompok, function(k)
    paste0(angka(mean(k[[v]]), 2), " (", angka(sd(k[[v]]), 2), ")"), "")
  med_iqr <- vapply(kelompok, function(k)
    paste0(angka(median(k[[v]]), 2), " [", angka(quantile(k[[v]], .25), 2),
           "; ", angka(quantile(k[[v]], .75), 2), "]"), "")
  rentang <- vapply(kelompok, function(k)
    selang(min(k[[v]]), max(k[[v]]), 2), "")
  hasil <- as.data.frame(rbind(mean_sd, med_iqr, rentang))
  cbind(Variabel = paste0(LABEL[[v]], " (", SATUAN[[v]], ")"),
        Ukuran = c("Mean (SD)", "Median [Q1; Q3]", "Minimum - maksimum"),
        hasil)
}))

baris_diabetes <- do.call(rbind, lapply(levels(data_hf$diabetes_f), function(l) {
  isi <- vapply(kelompok, function(k)
    paste0(sum(k$diabetes_f == l), " (",
           angka(100 * mean(k$diabetes_f == l), 1), "%)"), "")
  cbind(Variabel = "Diabetes", Ukuran = paste0(l, ", n (%)"),
        as.data.frame(t(isi)))
}))

tabel_status <- rbind(baris_numerik, baris_diabetes)
names(tabel_status)[3:5] <- nama_kolom
rownames(tabel_status) <- NULL

simpan_tabel(tabel_status, "Tabel_03_karakteristik_menurut_mortalitas",
  "Tabel 3. Karakteristik pasien berdasarkan status mortalitas",
  "Persentase dihitung per kolom. Perbandingan bersifat deskriptif (tanpa uji hipotesis).")

# Ringkasan nilai untuk narasi
rata <- function(v, s) mean(data_hf[[v]][data_hf$DEATH_EVENT == s])
tengah <- function(v, s) median(data_hf[[v]][data_hf$DEATH_EVENT == s])

narasi("Rata-rata usia pasien ", angka(mean(data_hf$age), 2), " tahun (SD ",
  angka(sd(data_hf$age), 2), "), median fraksi ejeksi ",
  angka(median(data_hf$ejection_fraction), 0), "%, median serum kreatinin ",
  angka(median(data_hf$serum_creatinine), 2), " mg/dL, dan median natrium serum ",
  angka(median(data_hf$serum_sodium), 0), " mEq/L. Sebanyak ",
  sum(data_hf$diabetes), " pasien (", angka(100 * mean(data_hf$diabetes), 1),
  "%) memiliki diabetes. Median waktu follow-up ",
  angka(median(data_hf$time), 0), " hari (rentang ", min(data_hf$time), "-",
  max(data_hf$time), " hari).")

narasi("Secara deskriptif, pasien yang meninggal dibandingkan pasien tersensor ",
  "memiliki rata-rata usia ", angka(rata("age", 1), 2), " vs ",
  angka(rata("age", 0), 2), " tahun; rata-rata fraksi ejeksi ",
  angka(rata("ejection_fraction", 1), 2), "% vs ",
  angka(rata("ejection_fraction", 0), 2), "%; median serum kreatinin ",
  angka(tengah("serum_creatinine", 1), 2), " vs ",
  angka(tengah("serum_creatinine", 0), 2), " mg/dL; rata-rata natrium serum ",
  angka(rata("serum_sodium", 1), 2), " vs ",
  angka(rata("serum_sodium", 0), 2), " mEq/L; serta proporsi diabetes ",
  angka(100 * rata("diabetes", 1), 1), "% vs ",
  angka(100 * rata("diabetes", 0), 1), "%. Perbandingan ini belum ",
  "memperhitungkan perbedaan lama follow-up sehingga hubungan dengan mortalitas ",
  "dievaluasi menggunakan analisis survival. Distribusi serum kreatinin ",
  "menceng ke kanan (mean ", angka(mean(data_hf$serum_creatinine), 2),
  " > median ", angka(median(data_hf$serum_creatinine), 2),
  "), sehingga median lebih representatif.")

# VISUALISASI EKSPLORASI DATA
# --- Fungsi histogram ---
buat_histogram <- function(v, lebar_kelas, batas_awal, judul) {
  nilai_median <- median(data_hf[[v]])
  ggplot(data_hf, aes(x = .data[[v]])) +
    geom_histogram(binwidth = lebar_kelas, boundary = batas_awal,
                   closed = "left", fill = WARNA_UTAMA, colour = "white") +
    geom_vline(xintercept = nilai_median, linetype = "dashed",
               linewidth = 0.7) +
    scale_x_continuous(labels = label_koma) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
    labs(title = judul,
         x = paste0(LABEL[[v]], " (", SATUAN[[v]], ")"),
         y = "Frekuensi (jumlah pasien)",
         caption = paste0("n = ", n_total, ". Garis putus-putus: median (",
                          dengan_satuan(label_koma(nilai_median), v),
                          "). Lebar kelas: ", label_koma(lebar_kelas), ".")) +
    tema_akademik
}

simpan_grafik(buat_histogram("age", 5, 40, "Distribusi Usia Pasien Gagal Jantung"),
              "Grafik_01_histogram_usia", "Gambar 1. Histogram usia")
simpan_grafik(buat_histogram("ejection_fraction", 5, 12.5,
                             "Distribusi Fraksi Ejeksi Jantung"),
              "Grafik_02_histogram_fraksi_ejeksi",
              "Gambar 2. Histogram fraksi ejeksi")
simpan_grafik(buat_histogram("serum_creatinine", 0.5, 0,
                             "Distribusi Kadar Serum Kreatinin"),
              "Grafik_03_histogram_serum_kreatinin",
              "Gambar 3. Histogram serum kreatinin")
simpan_grafik(buat_histogram("serum_sodium", 2, 112,
                             "Distribusi Kadar Natrium Serum"),
              "Grafik_04_histogram_natrium_serum",
              "Gambar 4. Histogram natrium serum")

# --- Fungsi bar chart ---
buat_bar <- function(v, judul, label_x) {
  ringkas <- data_hf %>%
    count(kategori = .data[[v]]) %>%
    mutate(label = paste0(n, " (", angka(100 * n / sum(n), 1), "%)"))
  ggplot(ringkas, aes(x = kategori, y = n)) +
    geom_col(fill = WARNA_UTAMA, width = 0.6) +
    geom_text(aes(label = label), vjust = -0.5, size = 3.6) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(title = judul, x = label_x, y = "Frekuensi (jumlah pasien)",
         caption = paste0("n = ", n_total, " pasien.")) +
    tema_akademik +
    theme(panel.grid.major.x = element_blank())
}

simpan_grafik(buat_bar("diabetes_f", "Distribusi Status Diabetes",
                       "Status diabetes"),
              "Grafik_05_bar_diabetes", "Gambar 5. Bar chart status diabetes",
              6, 4.5)
simpan_grafik(buat_bar("status_f", "Distribusi Status Mortalitas",
                       "Status pada akhir follow-up"),
              "Grafik_06_bar_mortalitas",
              "Gambar 6. Bar chart status mortalitas", 6, 4.5)

# ANALISIS KAPLAN-MEIER
judul_narasi("3. Analisis Kaplan-Meier")

# --- Objek survival dan estimasi keseluruhan ---
# Surv() menggabungkan waktu follow-up dan indikator kejadian (1 = meninggal)
objek_surv <- with(data_hf, Surv(time = time, event = DEATH_EVENT))
cat("\nContoh 20 objek survival pertama (tanda + berarti tersensor):\n")
print(head(objek_surv, 20))

# Interval kepercayaan 95% memakai transformasi log (baku pada package survival)
km_total <- survfit(Surv(time, DEATH_EVENT) ~ 1, data = data_hf,
                    conf.type = "log")

# --- Tabel estimasi pada setiap waktu kejadian ---
ringkas_km <- summary(km_total)
tabel_km_lengkap <- data.frame(
  Waktu_hari = ringkas_km$time,
  Jumlah_berisiko = ringkas_km$n.risk,
  Jumlah_kematian = ringkas_km$n.event,
  Survival = angka(ringkas_km$surv, 4),
  SE = angka(ringkas_km$std.err, 4),
  IK95_bawah = angka(ringkas_km$lower, 4),
  IK95_atas = angka(ringkas_km$upper, 4))

simpan_tabel(tabel_km_lengkap, "Tabel_04a_KM_seluruh_waktu_kejadian",
  "Tabel 4a. Estimasi Kaplan-Meier pada setiap waktu kejadian",
  "Tabel lengkap tersimpan di CSV; console menampilkan ringkasan pada Tabel 4b.",
  tampil = FALSE)

# --- Tabel estimasi pada waktu terpilih dan number at risk ---
waktu_terpilih <- seq(0, 270, by = 30)
waktu_terpilih <- waktu_terpilih[waktu_terpilih <= max(data_hf$time)]
km_waktu <- summary(km_total, times = waktu_terpilih)

tabel_km_ringkas <- data.frame(
  Waktu_hari = km_waktu$time,
  Jumlah_berisiko = km_waktu$n.risk,
  Kematian_dalam_interval = km_waktu$n.event,
  Sensor_dalam_interval = km_waktu$n.censor,
  Survival = angka(km_waktu$surv, 3),
  IK95 = selang(km_waktu$lower, km_waktu$upper))

simpan_tabel(tabel_km_ringkas, "Tabel_04b_KM_waktu_terpilih",
  "Tabel 4b. Probabilitas survival dan number at risk pada waktu terpilih",
  "Interval dihitung sejak waktu pada baris sebelumnya hingga waktu pada baris tersebut.")

# --- Median survival ---
info_km <- summary(km_total)$table
median_surv <- unname(info_km["median"])
median_lcl  <- unname(info_km[grep("LCL", names(info_km))])
median_ucl  <- unname(info_km[grep("UCL", names(info_km))])
tulis_waktu <- function(x) ifelse(is.na(x), "Tidak dapat diestimasi",
                                  angka(x, 0))
persentil_25 <- quantile(km_total, probs = 0.25)

tabel_median <- data.frame(
  Ukuran = c("Jumlah pasien", "Jumlah kematian", "Median survival (hari)",
             "IK 95% median - batas bawah", "IK 95% median - batas atas",
             "Waktu saat S(t) = 0,75 (hari)",
             "Survival pada akhir pengamatan"),
  Nilai = c(n_total, n_kejadian, tulis_waktu(median_surv),
            tulis_waktu(median_lcl), tulis_waktu(median_ucl),
            tulis_waktu(unname(persentil_25$quantile)),
            angka(min(km_total$surv), 3)))

simpan_tabel(tabel_median, "Tabel_04c_KM_median_survival",
             "Tabel 4c. Ringkasan survival keseluruhan")

# --- Fungsi kurva Kaplan-Meier beserta number at risk ---
# Mengubah titik estimasi menjadi koordinat fungsi tangga (untuk pita IK)
buat_tangga <- function(d) {
  n <- nrow(d)
  if (n < 2) return(d)
  i <- c(1, rep(2:n, each = 2))                    # indeks waktu
  j <- c(rep(seq_len(n - 1), each = 2), n)         # indeks nilai survival
  data.frame(strata = d$strata[1], time = d$time[i], surv = d$surv[j],
             lower = d$lower[j], upper = d$upper[j])
}

plot_km <- function(fit, judul, nama_strata = NULL, keterangan = "") {
  # Nama strata; kurva tunggal diberi nama "Seluruh pasien"
  if (is.null(fit$strata)) {
    strata <- rep("Seluruh pasien", length(fit$time))
    level_strata <- "Seluruh pasien"
  } else {
    strata <- rep(nama_strata, times = fit$strata)
    level_strata <- nama_strata
  }
  d <- data.frame(strata = strata, time = fit$time, surv = fit$surv,
                  lower = fit$lower, upper = fit$upper,
                  sensor = fit$n.censor)
  # Menambahkan titik awal S(0) = 1 pada setiap strata
  awal <- data.frame(strata = level_strata, time = 0, surv = 1,
                     lower = 1, upper = 1, sensor = 0)
  d <- rbind(awal, d)
  d <- d[order(d$strata, d$time), ]
  d$lower <- ifelse(is.na(d$lower), d$surv, d$lower)
  d$upper <- ifelse(is.na(d$upper), d$surv, d$upper)
  d$strata <- factor(d$strata, levels = level_strata)
  tangga <- do.call(rbind, lapply(split(d, d$strata), buat_tangga))

  warna <- setNames(c(WARNA_UTAMA, WARNA_KEDUA)[seq_along(level_strata)],
                    level_strata)
  garis <- setNames(c("solid", "longdash")[seq_along(level_strata)],
                    level_strata)
  titik_waktu <- waktu_terpilih
  batas_x <- c(-8, max(fit$time) + 5)

  kurva <- ggplot() +
    geom_ribbon(data = tangga, aes(time, ymin = lower, ymax = upper,
                fill = strata), alpha = 0.18) +
    geom_step(data = d, aes(time, surv, colour = strata, linetype = strata),
              linewidth = 0.8) +
    geom_point(data = d[d$sensor > 0, ], aes(time, surv, colour = strata),
               shape = 3, size = 1.6) +
    scale_colour_manual(values = warna, name = NULL) +
    scale_fill_manual(values = warna, name = NULL) +
    scale_linetype_manual(values = garis, name = NULL) +
    scale_x_continuous(breaks = titik_waktu) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2),
                       labels = label_koma) +
    coord_cartesian(xlim = batas_x) +
    labs(title = judul, x = "Waktu follow-up (hari)",
         y = "Probabilitas survival, S(t)") +
    tema_akademik

  # Legenda tidak diperlukan bila hanya ada satu kurva
  if (length(level_strata) == 1) {
    kurva <- kurva + theme(legend.position = "none")
  }

  # Jumlah pasien berisiko pada setiap titik waktu
  risiko <- summary(fit, times = titik_waktu, extend = TRUE)
  tabel_risiko <- data.frame(
    time = risiko$time, n = risiko$n.risk,
    strata = if (is.null(fit$strata)) "Seluruh pasien" else
      nama_strata[as.integer(risiko$strata)])
  tabel_risiko$strata <- factor(tabel_risiko$strata, levels = rev(level_strata))

  bawah <- ggplot(tabel_risiko, aes(time, strata, label = n, colour = strata)) +
    geom_text(size = 3.2, show.legend = FALSE) +
    scale_colour_manual(values = warna) +
    scale_x_continuous(breaks = titik_waktu) +
    coord_cartesian(xlim = batas_x) +
    labs(title = "Jumlah pasien berisiko (number at risk)", x = NULL, y = NULL,
         caption = paste0("Pita: interval kepercayaan 95%. Tanda +: observasi ",
                          "tersensor. ", keterangan)) +
    tema_akademik +
    theme(plot.title = element_text(size = 10, face = "bold"),
          panel.grid = element_blank(), axis.text.x = element_blank())

  list(grafik = kurva / bawah +
         plot_layout(heights = c(4, 0.45 + 0.35 * length(level_strata))),
       risiko = tabel_risiko)
}

hasil_km_total <- plot_km(km_total,
  "Kurva Survival Kaplan-Meier Pasien Gagal Jantung")
simpan_grafik(hasil_km_total$grafik, "Grafik_07_KM_keseluruhan",
              "Gambar 7. Kurva Kaplan-Meier keseluruhan", 7.5, 6)

# --- Narasi survival keseluruhan ---
s_pada <- function(t) summary(km_total, times = t, extend = TRUE)
s30 <- s_pada(30); s90 <- s_pada(90); s180 <- s_pada(180)
kematian_90 <- sum(data_hf$DEATH_EVENT == 1 & data_hf$time <= 90)

narasi("Estimasi probabilitas survival adalah ", angka(s30$surv, 3),
  " (IK 95%: ", selang(s30$lower, s30$upper), ") pada hari ke-30, ",
  angka(s90$surv, 3), " (IK 95%: ", selang(s90$lower, s90$upper),
  ") pada hari ke-90, dan ", angka(s180$surv, 3), " (IK 95%: ",
  selang(s180$lower, s180$upper), ") pada hari ke-180. Pada akhir pengamatan ",
  "(hari ke-", max(data_hf$time), "), estimasi survival sebesar ",
  angka(min(km_total$surv), 3), ", didasarkan pada jumlah pasien berisiko yang ",
  "semakin kecil sehingga ketidakpastiannya lebih besar. Sebanyak ",
  kematian_90, " dari ", n_kejadian, " kematian (",
  angka(100 * kematian_90 / n_kejadian, 1),
  "%) terjadi dalam 90 hari pertama.")

narasi(if (is.na(median_surv)) paste0(
  "Median survival tidak dapat diestimasi karena kurva survival tidak turun ",
  "hingga 0,5 selama periode pengamatan. Hal ini berarti estimasi probabilitas ",
  "bertahan hidup masih di atas 50% pada akhir follow-up.")
  else paste0("Median survival diestimasi ", angka(median_surv, 0),
  " hari (IK 95%: ", tulis_waktu(median_lcl), " - ", tulis_waktu(median_ucl), ")."),
  " Estimasi Kaplan-Meier mengasumsikan penyensoran bersifat non-informatif, ",
  "suatu asumsi yang tidak dapat diverifikasi dari data ini.")

# --- Kurva Kaplan-Meier per kelompok dan Log-Rank Test ---
# Batas usia 60 tahun mengikuti definisi lanjut usia pada UU No. 13 Tahun 1998
# dan pada data ini juga dekat dengan median usia. Kategorisasi HANYA untuk
# eksplorasi; model Cox tetap memakai usia sebagai variabel kontinu.
analisis_kelompok <- function(variabel, nama_variabel, nama_berkas,
                              judul_gambar, keterangan = "") {
  rumus <- as.formula(paste("Surv(time, DEATH_EVENT) ~", variabel))
  level_k <- levels(data_hf[[variabel]])
  fit <- survfit(rumus, data = data_hf)
  # Log-Rank Test (rho = 0)
  uji <- survdiff(rumus, data = data_hf, rho = 0)
  db <- length(uji$n) - 1
  p <- pchisq(uji$chisq, df = db, lower.tail = FALSE)

  teks_uji <- paste0("Log-Rank: chi-square = ", angka(uji$chisq, 2),
                     "; df = ", db, "; ", kalimat_p(p), ". ")
  g <- plot_km(fit, judul_gambar, level_k,
               paste0("\n", teks_uji, keterangan))
  simpan_grafik(g$grafik, nama_berkas, judul_gambar, 7.5, 6.2)

  s <- summary(fit, times = c(90, 180), extend = TRUE)
  surv_t <- matrix(s$surv, nrow = 2)       # baris: waktu, kolom: kelompok

  catat_uji("Log-Rank Test", nama_variabel,
    "Tidak terdapat perbedaan fungsi survival antar kelompok",
    "Terdapat perbedaan fungsi survival antar kelompok",
    "Chi-square log-rank", uji$chisq, db, p,
    paste0("Terdapat perbedaan fungsi survival yang bermakna menurut ",
           tolower(nama_variabel), "."),
    paste0("Tidak terdapat bukti yang cukup mengenai perbedaan fungsi ",
           "survival menurut ", tolower(nama_variabel), "."))

  narasi("Perbandingan menurut ", tolower(nama_variabel), ": ",
    paste(sprintf("kelompok %s (n = %d; %d kematian) memiliki S(90) = %s dan S(180) = %s",
      level_k, as.integer(uji$n), as.integer(uji$obs),
      angka(surv_t[1, ], 3), angka(surv_t[2, ], 3)), collapse = "; "),
    ". H0: tidak terdapat perbedaan fungsi survival; H1: terdapat perbedaan ",
    "fungsi survival; alfa = 0,05. Diperoleh chi-square = ", angka(uji$chisq, 3),
    " (df = ", db, "; ", kalimat_p(p), "), sehingga ", keputusan(p), ". ",
    if (p <= ALFA) "Terdapat perbedaan fungsi survival yang bermakna secara statistik antar kelompok."
    else "Tidak terdapat bukti yang cukup untuk menyatakan bahwa fungsi survival antar kelompok berbeda.",
    " Hasil ini bersifat univariat dan eksploratif (belum dikontrol ",
    "terhadap prediktor lain).")

  data.frame(Variabel = nama_variabel, Kelompok = level_k,
             n = as.integer(uji$n), Observed = as.integer(uji$obs),
             Expected = angka(uji$exp, 2),
             Chi_square = angka(uji$chisq, 3), df = db,
             p_value = nilai_p(p), Keputusan = keputusan(p))
}

tabel_logrank <- rbind(
  analisis_kelompok("kelompok_usia", "Kelompok usia",
    "Grafik_08a_KM_kelompok_usia",
    "Kurva Kaplan-Meier Berdasarkan Kelompok Usia",
    "Kategorisasi usia hanya untuk eksplorasi."),
  analisis_kelompok("diabetes_f", "Status diabetes",
    "Grafik_08b_KM_diabetes",
    "Kurva Kaplan-Meier Berdasarkan Status Diabetes"))

simpan_tabel(tabel_logrank, "Tabel_05_log_rank_test",
  "Tabel 5. Hasil Log-Rank Test",
  "H0: fungsi survival antar kelompok sama; alfa = 0,05.")

# ANALISIS COX UNIVARIAT
judul_narasi("4. Regresi Cox univariat")

# --- Fungsi ekstraksi hasil model Cox ---
ekstrak_cox <- function(model) {
  s <- summary(model, conf.int = 1 - ALFA)
  k <- s$coefficients
  ci <- s$conf.int
  data.frame(variabel = rownames(k), beta = k[, "coef"],
             se = k[, "se(coef)"], z = k[, "z"], wald = k[, "z"]^2,
             p = k[, "Pr(>|z|)"], hr = k[, "exp(coef)"],
             lcl = ci[, 3], ucl = ci[, 4], row.names = NULL)
}

# Menyusun tabel hasil Cox yang siap dimasukkan ke makalah
format_cox <- function(h, d_beta = 4) {
  data.frame(Variabel = unname(LABEL[h$variabel]),
             Beta = angka(h$beta, d_beta), SE = angka(h$se, d_beta),
             z_Wald = angka(h$z, 3), Chi_square_Wald = angka(h$wald, 3),
             p_value = nilai_p(h$p), HR = angka(h$hr, 3),
             IK95_HR = selang(h$lcl, h$ucl))
}

# Menyusun kalimat interpretasi hazard ratio
kalimat_hr <- function(baris, disesuaikan = FALSE) {
  v <- baris$variabel
  persen <- angka(abs(baris$hr - 1) * 100, 1)
  arah <- if (baris$hr > 1) "lebih tinggi" else "lebih rendah"
  subjek <- if (v == "diabetes")
    "Pasien dengan diabetes, dibandingkan pasien tanpa diabetes, memiliki"
    else paste(FRASA_HR[[v]], "berkaitan dengan")
  kondisi <- if (disesuaikan) ", dengan prediktor lain dalam model dianggap konstan" else ""
  statistik <- paste0(" (HR = ", angka(baris$hr, 3), "; IK 95%: ",
    selang(baris$lcl, baris$ucl), "; ", kalimat_p(baris$p), ")")
  if (baris$p <= ALFA) {
    paste0(subjek, " hazard mortalitas ", persen, "% ", arah, kondisi,
      statistik, ". Interval kepercayaan tidak mencakup 1, sehingga hubungan ",
      "tersebut bermakna secara statistik.")
  } else {
    paste0(subjek, " estimasi hazard mortalitas ", persen, "% ", arah, kondisi,
      statistik, ". Interval kepercayaan mencakup 1, sehingga tidak terdapat ",
      "bukti yang cukup mengenai hubungan tersebut.")
  }
}

# --- Estimasi lima model univariat ---
model_univariat <- setNames(lapply(PREDIKTOR, function(v) {
  coxph(reformulate(v, response = "Surv(time, DEATH_EVENT)"),
        data = data_hf, ties = "efron")      # metode Efron untuk waktu kembar
}), PREDIKTOR)

hasil_uni <- do.call(rbind, lapply(model_univariat, ekstrak_cox))
rownames(hasil_uni) <- NULL

tabel_uni <- format_cox(hasil_uni)
tabel_uni$Keputusan <- keputusan(hasil_uni$p)
simpan_tabel(tabel_uni, "Tabel_06a_cox_univariat",
  "Tabel 6a. Hasil regresi Cox univariat",
  "Model: h(t|X) = h0(t) exp(beta X). Penanganan waktu kembar: Efron.")

# --- Pencatatan hipotesis dan interpretasi ---
narasi("Setiap prediktor diuji dengan H0: beta = 0 (tidak terdapat hubungan ",
  "dengan hazard mortalitas) melawan H1: beta tidak sama dengan 0, pada alfa = ",
  "0,05 menggunakan uji Wald. HR menyatakan perbandingan laju kejadian sesaat ",
  "(hazard), bukan probabilitas atau risiko kumulatif kematian.")

for (i in seq_len(nrow(hasil_uni))) {
  b <- hasil_uni[i, ]
  nama <- LABEL[[b$variabel]]
  catat_uji("Cox univariat (Wald)", nama, "beta = 0", "beta tidak sama dengan 0",
    "z Wald", b$z, 1, b$p,
    paste(nama, "berhubungan dengan hazard mortalitas (model univariat)."),
    paste("Tidak terdapat bukti yang cukup mengenai hubungan", tolower(nama),
          "dengan hazard mortalitas (model univariat)."))
  narasi(nama, " (univariat): z Wald = ", angka(b$z, 3), ", ", keputusan(b$p),
         ". ", kalimat_hr(b))
}

# ANALISIS COX MULTIVARIAT
judul_narasi("5. Regresi Cox multivariat (model linear)")

# --- Estimasi model ---
model_linear <- coxph(
  Surv(time, DEATH_EVENT) ~ age + ejection_fraction + serum_creatinine +
    serum_sodium + diabetes,
  data = data_hf, ties = "efron", x = TRUE, model = TRUE)

ringkas_linear <- summary(model_linear)
print(ringkas_linear)

hasil_multi <- ekstrak_cox(model_linear)
tabel_multi <- format_cox(hasil_multi)
tabel_multi$Keputusan <- keputusan(hasil_multi$p)
simpan_tabel(tabel_multi, "Tabel_07a_cox_multivariat",
  "Tabel 7a. Hasil regresi Cox multivariat (model linear)",
  paste0("n = ", model_linear$n, "; kejadian = ", model_linear$nevent,
         ". HR disesuaikan terhadap seluruh prediktor lain dalam tabel."))

# --- Uji simultan dan AIC ---
uji_simultan <- rbind(
  "Likelihood ratio test" = ringkas_linear$logtest,
  "Wald test" = ringkas_linear$waldtest,
  "Score (log-rank) test" = ringkas_linear$sctest)

tabel_simultan <- data.frame(
  Ukuran = c(rownames(uji_simultan), "Log-likelihood parsial", "AIC",
             "Kejadian per parameter"),
  Statistik = c(angka(uji_simultan[, "test"], 3),
                angka(as.numeric(logLik(model_linear)), 3),
                angka(AIC(model_linear), 3),
                angka(model_linear$nevent / length(coef(model_linear)), 1)),
  df = c(uji_simultan[, "df"], "", "", ""),
  p_value = c(nilai_p(uji_simultan[, "pvalue"]), "", "", ""),
  Keputusan = c(keputusan(uji_simultan[, "pvalue"]), "", "", ""))

simpan_tabel(tabel_simultan, "Tabel_07b_cox_multivariat_uji_simultan",
  "Tabel 7b. Uji simultan dan ukuran kecocokan model Cox multivariat",
  "H0: seluruh koefisien sama dengan nol; AIC dihitung dari partial likelihood.")

for (nama_uji in rownames(uji_simultan)) {
  catat_uji("Cox multivariat (uji simultan)", nama_uji,
    "beta1 = beta2 = beta3 = beta4 = beta5 = 0",
    "Minimal satu koefisien tidak sama dengan 0", "Chi-square",
    uji_simultan[nama_uji, "test"], uji_simultan[nama_uji, "df"],
    uji_simultan[nama_uji, "pvalue"],
    "Prediktor secara simultan berhubungan dengan hazard mortalitas.",
    "Tidak terdapat bukti hubungan simultan prediktor dengan hazard mortalitas.")
}

# --- Perbandingan univariat dan multivariat ---
perubahan_beta <- 100 * (hasil_multi$beta - hasil_uni$beta) / abs(hasil_uni$beta)
status_sig <- function(p) ifelse(p <= ALFA, "Bermakna", "Tidak bermakna")

tabel_banding_uni_multi <- data.frame(
  Variabel = unname(LABEL[PREDIKTOR]),
  HR_univariat = angka(hasil_uni$hr, 3),
  p_univariat = nilai_p(hasil_uni$p),
  HR_multivariat = angka(hasil_multi$hr, 3),
  p_multivariat = nilai_p(hasil_multi$p),
  Perubahan_beta_persen = angka(perubahan_beta, 1),
  Signifikansi = ifelse(status_sig(hasil_uni$p) == status_sig(hasil_multi$p),
    paste("Tetap:", tolower(status_sig(hasil_multi$p))),
    paste("Berubah menjadi", tolower(status_sig(hasil_multi$p)))))

simpan_tabel(tabel_banding_uni_multi, "Tabel_07c_perbandingan_univariat_multivariat",
  "Tabel 7c. Perbandingan hasil Cox univariat dan multivariat",
  paste("Perubahan beta = (multivariat - univariat) / |univariat| x 100%;",
        "persentase menjadi sangat besar bila koefisien univariat mendekati nol."))

# --- HR pada satuan kenaikan yang lebih bermakna secara klinis ---
kenaikan <- c(age = 10, ejection_fraction = 5, serum_creatinine = 1,
              serum_sodium = 5, diabetes = 1)
tabel_hr_skala <- data.frame(
  Variabel = unname(LABEL[PREDIKTOR]),
  Kenaikan = c("10 tahun", "5 poin persentase", "1 mg/dL", "5 mEq/L",
               "Diabetes vs tanpa diabetes"),
  HR = angka(exp(hasil_multi$beta * kenaikan[PREDIKTOR]), 3),
  IK95_HR = selang(exp(log(hasil_multi$lcl) * kenaikan[PREDIKTOR]),
                   exp(log(hasil_multi$ucl) * kenaikan[PREDIKTOR])))

simpan_tabel(tabel_hr_skala, "Tabel_07d_HR_skala_klinis",
  "Tabel 7d. Hazard ratio multivariat pada satuan kenaikan alternatif",
  "Penskalaan ulang HR_k = exp(k x beta); model dan p-value tidak berubah.")

# --- Interpretasi ---
suku_persamaan <- paste0(ifelse(hasil_multi$beta < 0, " - ", " + "),
  angka(abs(hasil_multi$beta), 4), " x ", hasil_multi$variabel)
persamaan <- paste0("h(t|X) = h0(t) exp(",
  sub("^ \\+ ", "", paste(suku_persamaan, collapse = "")), ")")
narasi("Persamaan dugaan: ", persamaan, ".")

narasi("Secara simultan, likelihood ratio test menghasilkan chi-square = ",
  angka(uji_simultan[1, "test"], 3), " (df = ", uji_simultan[1, "df"], "; ",
  kalimat_p(uji_simultan[1, "pvalue"]), "), Wald test = ",
  angka(uji_simultan[2, "test"], 3), " (", kalimat_p(uji_simultan[2, "pvalue"]),
  "), dan score test = ", angka(uji_simultan[3, "test"], 3), " (",
  kalimat_p(uji_simultan[3, "pvalue"]), "). AIC model linear sebesar ",
  angka(AIC(model_linear), 3), ".")

for (i in seq_len(nrow(hasil_multi))) {
  b <- hasil_multi[i, ]
  nama <- LABEL[[b$variabel]]
  catat_uji("Cox multivariat linear (Wald)", nama, "beta = 0",
    "beta tidak sama dengan 0", "z Wald", b$z, 1, b$p,
    paste(nama, "berhubungan dengan hazard mortalitas setelah penyesuaian."),
    paste("Tidak terdapat bukti yang cukup mengenai hubungan", tolower(nama),
          "dengan hazard mortalitas setelah penyesuaian."))
  narasi(nama, " (multivariat): z Wald = ", angka(b$z, 3), ", ",
         keputusan(b$p), ". ", kalimat_hr(b, disesuaikan = TRUE))
}

berubah <- which(status_sig(hasil_uni$p) != status_sig(hasil_multi$p))
berbalik <- which((hasil_uni$hr - 1) * (hasil_multi$hr - 1) < 0)
narasi("Perbandingan univariat dan multivariat: perubahan HR adalah ",
  gabung_kata(sprintf("%s dari %s menjadi %s", tolower(LABEL[PREDIKTOR]),
    angka(hasil_uni$hr, 3), angka(hasil_multi$hr, 3))), ". ",
  if (length(berubah) == 0) "Tidak ada prediktor yang berubah status signifikansinya. "
  else paste0(paste(sprintf("%s berubah dari %s (%s) menjadi %s (%s). ",
    LABEL[PREDIKTOR[berubah]], tolower(status_sig(hasil_uni$p[berubah])),
    kalimat_p(hasil_uni$p[berubah]),
    tolower(status_sig(hasil_multi$p[berubah])),
    kalimat_p(hasil_multi$p[berubah])), collapse = "")),
  if (length(berbalik) > 0) paste0("Arah estimasi ",
    gabung_kata(tolower(LABEL[PREDIKTOR[berbalik]])), " berbalik, tetapi hal ",
    "ini perlu dibaca bersama interval kepercayaannya",
    if (all(hasil_uni$p[berbalik] > ALFA & hasil_multi$p[berbalik] > ALFA))
      " yang mencakup 1 pada kedua model. " else ". ") else "",
  "Perbedaan antara estimasi kasar dan estimasi tersesuaikan dapat ",
  "mencerminkan korelasi antarprediktor serta perancuan.")

sig_multi <- PREDIKTOR[hasil_multi$p <= ALFA]
ns_multi <- setdiff(PREDIKTOR, sig_multi)
daftar_nama <- function(v) gabung_kata(unname(tolower(LABEL[v])))
narasi("Kesimpulan model multivariat linear: faktor yang berhubungan bermakna ",
  "dengan hazard mortalitas adalah ", daftar_nama(sig_multi),
  ". Tidak terdapat bukti hubungan yang cukup untuk ", daftar_nama(ns_multi),
  ". Karena data bersifat observasional, temuan ini merupakan asosiasi dan ",
  "tidak membuktikan hubungan sebab-akibat.")

# EVALUASI HUBUNGAN NONLINEAR
judul_narasi("6. Evaluasi hubungan nonlinear usia dan fraksi ejeksi")

# --- Model kuadratik ---
# I() membuat tanda ^ dibaca sebagai operasi pangkat di dalam formula
model_kuadratik <- coxph(
  Surv(time, DEATH_EVENT) ~ age + I(age^2) + ejection_fraction +
    I(ejection_fraction^2) + serum_creatinine + serum_sodium + diabetes,
  data = data_hf, ties = "efron", x = TRUE, model = TRUE)

print(summary(model_kuadratik))

# --- Pemeriksaan sifat nested ---
suku_linear <- attr(terms(model_linear), "term.labels")
suku_kuadratik <- attr(terms(model_kuadratik), "term.labels")
stopifnot(
  all(suku_linear %in% suku_kuadratik),              # model nested
  model_linear$n == model_kuadratik$n,               # observasi sama
  model_linear$nevent == model_kuadratik$nevent)     # kejadian sama

hasil_kuad <- ekstrak_cox(model_kuadratik)
tabel_kuad <- format_cox(hasil_kuad, d_beta = 6)
tabel_kuad$Keputusan <- keputusan(hasil_kuad$p)
simpan_tabel(tabel_kuad, "Tabel_08a_cox_kuadratik",
  "Tabel 8a. Hasil regresi Cox model kuadratik",
  paste("HR suku linear dan kuadrat usia/fraksi ejeksi tidak ditafsirkan",
        "terpisah; lihat Tabel 8c."))

# --- Likelihood Ratio Test dan AIC ---
ll_linear <- as.numeric(logLik(model_linear))
ll_kuad <- as.numeric(logLik(model_kuadratik))
k_linear <- length(coef(model_linear))
k_kuad <- length(coef(model_kuadratik))
lrt_stat <- 2 * (ll_kuad - ll_linear)
lrt_df <- k_kuad - k_linear
lrt_p <- pchisq(lrt_stat, df = lrt_df, lower.tail = FALSE)
aic_linear <- AIC(model_linear)
aic_kuad <- AIC(model_kuadratik)

cat("\nVerifikasi LRT dengan anova():\n")
uji_anova <- anova(model_linear, model_kuadratik)
print(uji_anova)
stopifnot(isTRUE(all.equal(lrt_stat, uji_anova$Chisq[2])))

catat_uji("LRT linear vs kuadratik", "Suku kuadrat usia dan fraksi ejeksi",
  "beta(usia^2) = beta(EF^2) = 0",
  "Minimal satu koefisien suku kuadrat tidak sama dengan 0",
  "Chi-square likelihood ratio", lrt_stat, lrt_df, lrt_p,
  "Penambahan suku kuadrat meningkatkan kecocokan model secara bermakna.",
  "Tidak terdapat bukti bahwa suku kuadrat meningkatkan kecocokan model.")

narasi("Kedua model bersifat nested, dibentuk dari ", model_linear$n,
  " observasi dan ", model_linear$nevent, " kejadian yang sama. H0: koefisien ",
  "suku kuadrat usia dan fraksi ejeksi secara bersama-sama sama dengan nol; H1: ",
  "minimal satu tidak sama dengan nol; alfa = 0,05. Likelihood ratio test ",
  "menghasilkan chi-square = ", angka(lrt_stat, 3), " (df = ", lrt_df, "; ",
  kalimat_p(lrt_p), "), sehingga ", keputusan(lrt_p), ". AIC model linear = ",
  angka(aic_linear, 3), " dan model kuadratik = ", angka(aic_kuad, 3),
  " (selisih linear - kuadratik = ", angka(aic_linear - aic_kuad, 3), "). ",
  if (aic_kuad < aic_linear) "AIC yang lebih kecil mendukung model kuadratik."
  else "AIC yang lebih kecil mendukung model linear.")

for (suku in c("I(age^2)", "I(ejection_fraction^2)")) {
  b <- hasil_kuad[hasil_kuad$variabel == suku, ]
  catat_uji("Suku kuadrat (Wald)", LABEL[[suku]], "beta suku kuadrat = 0",
    "beta suku kuadrat tidak sama dengan 0", "z Wald", b$z, 1, b$p,
    paste("Terdapat bukti kelengkungan:", LABEL[[suku]], "bermakna."),
    paste("Tidak terdapat bukti yang cukup untuk kelengkungan pada",
          LABEL[[suku]], "."))
  narasi(LABEL[[suku]], ": beta = ", angka(b$beta, 6), " (SE = ",
    angka(b$se, 6), "; z = ", angka(b$z, 3), "; ", kalimat_p(b$p), "), ",
    keputusan(b$p), ". ", if (b$p <= ALFA)
    "Terdapat bukti bahwa hubungan variabel ini dengan log-hazard tidak sepenuhnya linear."
    else "Tidak terdapat bukti yang cukup bahwa hubungan variabel ini dengan log-hazard melengkung.")
}

narasi("Suku linear dan suku kuadrat dari variabel yang sama berkorelasi sangat ",
  "tinggi (r usia dengan usia kuadrat = ",
  angka(cor(data_hf$age, data_hf$age^2), 3), "; r fraksi ejeksi dengan ",
  "kuadratnya = ", angka(cor(data_hf$ejection_fraction,
  data_hf$ejection_fraction^2), 3), "). Karena itu koefisien dan p-value suku ",
  "linear pada model kuadratik tidak boleh ditafsirkan sendiri; hubungan dibaca ",
  "dari gabungan kedua suku melalui kurva relative hazard.")

# Model yang didukung sementara oleh LRT dan AIC (keputusan akhir di Bagian 15)
dukung_kuad <- lrt_p <= ALFA && aic_kuad < aic_linear
model_grafik <- if (dukung_kuad) model_kuadratik else model_linear
nama_model_grafik <- if (dukung_kuad) "kuadratik" else "linear"

# --- Fungsi relative hazard terhadap nilai referensi ---
# Referensi: median usia dan median fraksi ejeksi. Prediktor lain ditahan pada
# median (numerik) dan tanpa diabetes. Karena model tidak memuat interaksi,
# suku prediktor lain saling menghilangkan dalam rasio hazard.
REF <- list(age = median(data_hf$age),
            ejection_fraction = median(data_hf$ejection_fraction),
            serum_creatinine = median(data_hf$serum_creatinine),
            serum_sodium = median(data_hf$serum_sodium),
            diabetes = 0)

relative_hazard <- function(model, variabel, nilai, acuan = REF[[variabel]]) {
  b <- coef(model)
  V <- vcov(model)
  suku <- intersect(c(variabel, paste0("I(", variabel, "^2)")), names(b))
  # Selisih matriks desain terhadap nilai acuan
  D <- sapply(suku, function(s) {
    if (s == variabel) nilai - acuan else nilai^2 - acuan^2
  })
  D <- matrix(D, nrow = length(nilai))
  log_rh <- as.vector(D %*% b[suku])
  se <- sqrt(pmax(0, rowSums((D %*% V[suku, suku, drop = FALSE]) * D)))
  data.frame(nilai = nilai, rh = exp(log_rh),
             lcl = exp(log_rh - Z_KRITIS * se),
             ucl = exp(log_rh + Z_KRITIS * se))
}

# Verifikasi perhitungan manual dengan predict() dari package survival
data_uji <- as.data.frame(REF)[rep(1, 2), ]
data_uji$age <- c(75, REF$age)
data_uji$time <- 1
data_uji$DEATH_EVENT <- 0
lp_uji <- predict(model_kuadratik, newdata = data_uji, type = "lp")
stopifnot(isTRUE(all.equal(
  unname(exp(lp_uji[1] - lp_uji[2])),
  relative_hazard(model_kuadratik, "age", 75)$rh)))

# --- Pemeriksaan bentuk kurva ---
bentuk_kurva <- function(variabel) {
  b <- coef(model_kuadratik)
  b1 <- unname(b[variabel])
  b2 <- unname(b[paste0("I(", variabel, "^2)")])
  puncak <- -b1 / (2 * b2)              # titik balik parabola pada log-hazard
  x <- data_hf[[variabel]]
  y <- data_hf$DEATH_EVENT
  data.frame(variabel = variabel, b1 = b1, b2 = b2, titik = puncak,
    jenis = ifelse(b2 > 0, "Minimum (cembung ke bawah)",
                   "Maksimum (cembung ke atas)"),
    minimum = min(x), maksimum = max(x),
    di_dalam = puncak > min(x) & puncak < max(x),
    n_bawah = sum(x < puncak), mati_bawah = sum(y[x < puncak]),
    n_atas = sum(x > puncak), mati_atas = sum(y[x > puncak]))
}

bentuk <- rbind(bentuk_kurva("age"), bentuk_kurva("ejection_fraction"))

tabel_bentuk <- data.frame(
  Variabel = unname(LABEL[bentuk$variabel]),
  Beta_linear = angka(bentuk$b1, 6), Beta_kuadrat = angka(bentuk$b2, 6),
  Titik_balik = angka(bentuk$titik, 1), Jenis_titik_balik = bentuk$jenis,
  Rentang_data = selang(bentuk$minimum, bentuk$maksimum, 0),
  Dalam_rentang = ifelse(bentuk$di_dalam, "Ya", "Tidak"),
  n_di_bawah = bentuk$n_bawah, Kematian_di_bawah = bentuk$mati_bawah,
  n_di_atas = bentuk$n_atas, Kematian_di_atas = bentuk$mati_atas)

simpan_tabel(tabel_bentuk, "Tabel_08b_bentuk_hubungan_kuadratik",
  "Tabel 8b. Titik balik dan sebaran data pada model kuadratik",
  "Titik balik = -beta_linear / (2 x beta_kuadrat).")

# --- Relative hazard pada nilai-nilai terpilih ---
titik_pilihan <- list(age = c(40, 50, 60, 70, 80, 90),
                      ejection_fraction = c(20, 30, 38, 50, 60, 70))

tabel_rh <- do.call(rbind, lapply(names(titik_pilihan), function(v) {
  kuad <- relative_hazard(model_kuadratik, v, titik_pilihan[[v]])
  lin <- relative_hazard(model_linear, v, titik_pilihan[[v]])
  data.frame(Variabel = LABEL[[v]], Nilai = kuad$nilai, Referensi = REF[[v]],
    n_pasien_sekitar = vapply(kuad$nilai, function(z)
      sum(abs(data_hf[[v]] - z) <= ifelse(v == "age", 5, 2.5)), integer(1)),
    RH_kuadratik = angka(kuad$rh, 3), IK95_kuadratik = selang(kuad$lcl, kuad$ucl),
    RH_linear = angka(lin$rh, 3), IK95_linear = selang(lin$lcl, lin$ucl))
}))

simpan_tabel(tabel_rh, "Tabel_08c_relative_hazard_nilai_terpilih",
  "Tabel 8c. Relative hazard usia dan fraksi ejeksi pada nilai terpilih",
  paste("Referensi = median sampel. n_pasien_sekitar: pasien dalam +/-5 tahun",
        "(usia) atau +/-2,5 poin (fraksi ejeksi)."))

# --- Interpretasi bentuk hubungan ---
for (i in seq_len(nrow(bentuk))) {
  z <- bentuk[i, ]
  v <- z$variabel
  nama <- tolower(LABEL[[v]])
  p_kuad <- hasil_kuad$p[hasil_kuad$variabel == paste0("I(", v, "^2)")]
  n_sisi_kecil <- min(z$n_bawah, z$n_atas)
  ujung <- relative_hazard(model_kuadratik, v, c(z$minimum, z$maksimum),
                           acuan = if (z$di_dalam) z$titik else REF[[v]])
  uraian <- if (p_kuad > ALFA) {
    "Karena suku kuadratnya tidak bermakna, bentuk lengkung tidak disimpulkan."
  } else if (!z$di_dalam) {
    "Titik balik berada di luar rentang data, sehingga hubungan pada data bersifat monoton dengan kecuraman yang berubah (bukan bentuk U)."
  } else if (n_sisi_kecil / n_total < 0.10) {
    paste0("Titik balik berada di dekat tepi rentang data: hanya ", n_sisi_kecil,
      " pasien (", angka(100 * n_sisi_kecil / n_total, 1), "%) berada pada sisi ",
      "yang lebih jarang. Pola pada sebagian besar data didominasi satu arah ",
      "dan pembalikan di tepi tidak cukup kuat untuk disebut bentuk U.")
  } else {
    paste0("Titik balik berada di dalam rentang data, sehingga kurva estimasi ",
      if (z$b2 > 0) "menyerupai bentuk U yang tidak harus simetris"
      else "menyerupai bentuk U terbalik",
      ". Sisi yang lebih jarang mencakup ", n_sisi_kecil, " pasien (",
      angka(100 * n_sisi_kecil / n_total, 1), "%), sehingga bentuk pada daerah ",
      "tersebut harus ditafsirkan secara hati-hati.")
  }
  narasi("Bentuk hubungan ", nama, ": koefisien kuadrat ",
    if (z$b2 > 0) "positif" else "negatif", " dengan titik balik ",
    if (z$b2 > 0) "(hazard terendah)" else "(hazard tertinggi)", " pada ",
    dengan_satuan(angka(z$titik, 1), v), " (rentang data ", z$minimum, "-",
    z$maksimum, "). Di bawah titik tersebut terdapat ", z$n_bawah, " pasien (",
    z$mati_bawah, " kematian) dan di atasnya ", z$n_atas, " pasien (",
    z$mati_atas, " kematian). ", uraian, " Dibandingkan ",
    if (z$di_dalam) "titik balik" else "median", ", relative hazard pada nilai ",
    "minimum data = ", angka(ujung$rh[1], 2), " (IK 95%: ",
    selang(ujung$lcl[1], ujung$ucl[1], 2), ") dan pada nilai maksimum = ",
    angka(ujung$rh[2], 2), " (IK 95%: ", selang(ujung$lcl[2], ujung$ucl[2], 2),
    "). Interval tersebut tidak memperhitungkan ketidakpastian lokasi titik balik.")
}

# --- Grafik relative hazard ---
grafik_rh <- function(v, judul) {
  x <- seq(min(data_hf[[v]]), max(data_hf[[v]]), length.out = 300)
  label_utama <- paste("Model", nama_model_grafik, "(didukung LRT dan AIC)")
  if (!dukung_kuad) label_utama <- "Model linear"
  utama <- relative_hazard(model_grafik, v, x)
  utama$model <- label_utama
  semua <- utama
  if (dukung_kuad) {                 # kurva linear sebagai pembanding visual
    banding <- relative_hazard(model_linear, v, x)
    banding$model <- "Model linear (pembanding)"
    semua <- rbind(utama, banding)
  }
  level_m <- unique(semua$model)
  semua$model <- factor(semua$model, levels = level_m)

  ggplot(semua, aes(nilai, rh)) +
    geom_ribbon(data = utama, aes(x = nilai, ymin = lcl, ymax = ucl),
                inherit.aes = FALSE, fill = WARNA_UTAMA, alpha = 0.18) +
    geom_hline(yintercept = 1, colour = "grey45", linewidth = 0.4) +
    geom_vline(xintercept = REF[[v]], linetype = "dotted", colour = "grey35") +
    geom_line(aes(colour = model, linetype = model), linewidth = 0.9) +
    geom_rug(data = data_hf, aes(x = .data[[v]]), inherit.aes = FALSE,
             sides = "b", alpha = 0.25) +
    scale_colour_manual(values = setNames(
      c(WARNA_UTAMA, WARNA_KEDUA)[seq_along(level_m)], level_m), name = NULL) +
    scale_linetype_manual(values = setNames(
      c("solid", "longdash")[seq_along(level_m)], level_m), name = NULL) +
    scale_y_log10(breaks = c(0.1, 0.25, 0.5, 1, 2, 4, 8, 16, 32, 64),
                  labels = label_koma) +
    labs(title = judul,
         x = paste0(LABEL[[v]], " (", SATUAN[[v]], ")"),
         y = "Relative hazard (skala logaritmik)",
         caption = paste0("Referensi (RH = 1): median ",
           dengan_satuan(label_koma(REF[[v]]), v), ". Pita: IK 95% model utama. Garis kecil di sumbu ",
           "x: sebaran pasien.\nPrediktor lain ditahan konstan (median; tanpa ",
           "diabetes).")) +
    tema_akademik
}

simpan_grafik(grafik_rh("age", "Hubungan Usia dengan Relative Hazard Mortalitas"),
  "Grafik_09_relative_hazard_usia",
  "Gambar 9. Relative hazard menurut usia", 7.2, 5)
simpan_grafik(grafik_rh("ejection_fraction",
    "Hubungan Fraksi Ejeksi dengan Relative Hazard Mortalitas"),
  "Grafik_10_relative_hazard_fraksi_ejeksi",
  "Gambar 10. Relative hazard menurut fraksi ejeksi", 7.2, 5)

# EVALUASI ASUMSI PROPORTIONAL HAZARDS
judul_narasi("7. Evaluasi asumsi proportional hazards (residual Schoenfeld)")

# --- Uji Grambsch-Therneau berbasis residual Schoenfeld terskala ---
# transform = "km": waktu ditransformasi dengan estimasi Kaplan-Meier (baku R)
zph_linear <- cox.zph(model_linear, transform = "km")
zph_kuad <- cox.zph(model_kuadratik, transform = "km")
cat("\nModel linear:\n");    print(zph_linear)
cat("\nModel kuadratik:\n"); print(zph_kuad)

susun_zph <- function(z, nama_model) {
  t <- as.data.frame(z$table)
  istilah <- rownames(t)
  data.frame(Model = nama_model,
    Prediktor = ifelse(istilah == "GLOBAL", "Global test",
                       unname(LABEL[istilah])),
    Chi_square = angka(t$chisq, 3), df = t$df, p_value = nilai_p(t$p),
    Keputusan = keputusan(t$p))
}

# Pelengkap: suku linear dan kuadrat satu variabel diuji bersama (df = 2)
model_kuad_gabung <- coxph(
  Surv(time, DEATH_EVENT) ~ cbind(age, age^2) +
    cbind(ejection_fraction, ejection_fraction^2) + serum_creatinine +
    serum_sodium + diabetes, data = data_hf, ties = "efron")
tabel_gabung <- as.data.frame(cox.zph(model_kuad_gabung, transform = "km")$table)
tabel_gabung <- tabel_gabung[1:2, ]
baris_gabung <- data.frame(Model = "Kuadratik (uji gabungan per variabel)",
  Prediktor = c("Usia + usia kuadrat", "Fraksi ejeksi + kuadratnya"),
  Chi_square = angka(tabel_gabung$chisq, 3), df = tabel_gabung$df,
  p_value = nilai_p(tabel_gabung$p), Keputusan = keputusan(tabel_gabung$p))

tabel_ph <- rbind(susun_zph(zph_linear, "Linear"),
                  susun_zph(zph_kuad, "Kuadratik"), baris_gabung)
simpan_tabel(tabel_ph, "Tabel_09_uji_proportional_hazards",
  "Tabel 9. Hasil pengujian asumsi proportional hazards",
  "H0: hazard ratio konstan sepanjang waktu; transformasi waktu Kaplan-Meier.")

# --- Pencatatan hipotesis ---
catat_zph <- function(z, nama_model) {
  t <- z$table
  for (istilah in rownames(t)) {
    nama <- if (istilah == "GLOBAL") "Global test" else LABEL[[istilah]]
    catat_uji(paste("Proportional hazards -", nama_model), nama,
      "Hazard ratio konstan sepanjang waktu (asumsi PH terpenuhi)",
      "Hazard ratio berubah sepanjang waktu (asumsi PH tidak terpenuhi)",
      "Chi-square Schoenfeld", t[istilah, "chisq"], t[istilah, "df"],
      t[istilah, "p"],
      paste0("Terdapat indikasi pelanggaran asumsi PH (", nama, ")."),
      paste0("Tidak terdapat bukti yang cukup untuk menolak asumsi PH (",
             nama, ")."))
  }
}
catat_zph(zph_linear, "linear")
catat_zph(zph_kuad, "kuadratik")

# --- Grafik residual Schoenfeld terskala ---
data_residual <- function(z, model) {
  istilah <- colnames(z$y)
  do.call(rbind, lapply(seq_along(istilah), function(j) {
    data.frame(istilah = istilah[j], x = z$x, waktu = z$time, y = z$y[, j],
               beta = unname(coef(model)[istilah[j]]))
  }))
}

grafik_schoenfeld <- function(z, model, judul) {
  d <- data_residual(z, model)
  d$panel <- paste0(LABEL[d$istilah], " (", sub("^p", "p", kalimat_p(
    z$table[d$istilah, "p"])), ")")
  d$panel <- factor(d$panel, levels = unique(d$panel))
  # Posisi label sumbu x: waktu asli dipetakan ke skala transformasi
  waktu_label <- c(10, 30, 60, 90, 150, 210)
  urut <- !duplicated(z$time)
  posisi <- approx(z$time[urut], z$x[urut], xout = waktu_label, rule = 1)$y
  pakai <- !is.na(posisi)

  ggplot(d, aes(x, y)) +
    geom_point(alpha = 0.45, size = 1.1, colour = "grey35") +
    geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.4) +
    geom_hline(aes(yintercept = beta), linetype = "dashed",
               colour = WARNA_KEDUA, linewidth = 0.7) +
    geom_smooth(method = "lm", formula = y ~ splines::ns(x, df = 4), se = TRUE,
                colour = WARNA_UTAMA, fill = WARNA_UTAMA, alpha = 0.18,
                linewidth = 0.8) +
    facet_wrap(~panel, scales = "free_y", ncol = 2) +
    scale_x_continuous(breaks = posisi[pakai], labels = waktu_label[pakai]) +
    scale_y_continuous(labels = label_koma) +
    labs(title = judul,
         x = "Waktu follow-up (hari; jarak mengikuti transformasi Kaplan-Meier)",
         y = "Residual Schoenfeld terskala, beta(t)",
         caption = paste0("Garis biru: pemulusan spline (pita 95% aproksimasi). ",
           "Garis putus-putus: koefisien model. Garis abu-abu: nol.")) +
    tema_akademik +
    theme(strip.text = element_text(face = "bold", size = 9))
}

simpan_grafik(grafik_schoenfeld(zph_kuad, model_kuadratik,
    "Residual Schoenfeld Model Cox Kuadratik"),
  "Grafik_11a_schoenfeld_model_kuadratik",
  "Gambar 11a. Residual Schoenfeld model kuadratik", 7.5, 9)
simpan_grafik(grafik_schoenfeld(zph_linear, model_linear,
    "Residual Schoenfeld Model Cox Linear"),
  "Grafik_11b_schoenfeld_model_linear",
  "Gambar 11b. Residual Schoenfeld model linear", 7.5, 8)

# --- Ringkasan pola residual ---
# Mencari rentang waktu ketika pita 95% hasil pemulusan TIDAK memuat koefisien
# model, yaitu rentang yang secara visual tampak menyimpang dari efek konstan
pola_residual <- function(z, model) {
  d <- data_residual(z, model)
  urut <- !duplicated(z$x)
  do.call(rbind, lapply(split(d, factor(d$istilah, levels = colnames(z$y))),
    function(s) {
      halus <- lm(y ~ splines::ns(x, df = 4), data = s)
      grid <- data.frame(x = seq(min(s$x), max(s$x), length.out = 200))
      pita <- predict(halus, grid, interval = "confidence")
      luar <- pita[, "lwr"] > s$beta[1] | pita[, "upr"] < s$beta[1]
      hari <- round(approx(z$x[urut], z$time[urut], xout = grid$x, rule = 2)$y)
      blok <- rle(luar)
      akhir <- cumsum(blok$lengths)
      mulai <- akhir - blok$lengths + 1
      rentang <- sprintf("hari %d-%d", hari[mulai[blok$values]],
                         hari[akhir[blok$values]])
      data.frame(istilah = s$istilah[1], proporsi_luar = mean(luar),
                 rentang = paste(rentang, collapse = ", "))
    }))
}

# --- Interpretasi ---
interpretasi_ph <- function(z, model, nama_model) {
  t <- as.data.frame(z$table)
  istilah <- rownames(t)
  individu <- istilah != "GLOBAL"
  narasi("Model ", nama_model, " (H0: hazard ratio konstan; H1: hazard ratio ",
    "berubah terhadap waktu; alfa = 0,05): ",
    paste(sprintf("%s chi-square = %s (df = %s; %s; %s)",
      LABEL[istilah[individu]], angka(t$chisq[individu]), t$df[individu],
      kalimat_p(t$p[individu]), keputusan(t$p[individu])), collapse = "; "),
    ". Global test: chi-square = ", angka(t["GLOBAL", "chisq"]), " (df = ",
    t["GLOBAL", "df"], "; ", kalimat_p(t["GLOBAL", "p"]), "; ",
    keputusan(t["GLOBAL", "p"]), ").")
  langgar <- istilah[individu][t$p[individu] <= ALFA]
  batas <- istilah[individu][t$p[individu] > ALFA & t$p[individu] <= 0.10]
  narasi(if (length(langgar) == 0 && t["GLOBAL", "p"] > ALFA)
      "Tidak terdapat bukti yang cukup untuk menolak asumsi proportional hazards, baik per suku maupun secara global."
    else paste0("Terdapat indikasi pelanggaran asumsi proportional hazards pada ",
      if (length(langgar) > 0) gabung_kata(unname(tolower(LABEL[langgar])))
      else "uji global",
      ". Hazard ratio terkait hanya dapat dipandang sebagai efek rata-rata selama follow-up."),
    if (length(batas) > 0) paste0(" Nilai p untuk ",
      gabung_kata(unname(tolower(LABEL[batas]))),
      " relatif dekat dengan 0,05 (di antara 0,05 dan 0,10), sehingga pola residualnya perlu diperhatikan.")
    else "",
    " Hasil tidak signifikan tidak membuktikan bahwa asumsi pasti terpenuhi, ",
    "terutama dengan jumlah kejadian yang terbatas.")
  pola <- pola_residual(z, model)
  menyimpang <- pola[pola$proporsi_luar > 0, ]
  narasi("Pola grafik model ", nama_model, ": ",
    if (nrow(menyimpang) == 0)
      "pita 95% hasil pemulusan memuat koefisien model sepanjang waktu untuk seluruh suku, sehingga tidak tampak penyimpangan yang jelas."
    else paste0("pita 95% hasil pemulusan tidak memuat koefisien model pada ",
      paste(sprintf("%s (%s)", tolower(LABEL[menyimpang$istilah]),
        menyimpang$rentang), collapse = "; "),
      ". Hal ini menunjukkan adanya fluktuasi efek menurut waktu pada rentang ",
      "tersebut. Uji cox.zph terutama peka terhadap tren yang sistematis ",
      "terhadap waktu, sehingga fluktuasi yang naik-turun dapat tidak ",
      "terdeteksi. Pita pemulusan bersifat titik demi titik dan merupakan ",
      "aproksimasi, sehingga dipakai sebagai alat diagnostik visual, bukan uji."),
    " Pola di awal dan akhir waktu perlu dibaca hati-hati karena dipengaruhi ",
    "sedikit titik. Kesimpulan mempertimbangkan uji statistik dan grafik secara ",
    "bersama.")
}
interpretasi_ph(zph_linear, model_linear, "linear")
interpretasi_ph(zph_kuad, model_kuadratik, "kuadratik")

narasi("Uji gabungan per variabel pada model kuadratik: usia chi-square = ",
  angka(tabel_gabung$chisq[1]), " (df = 2; ", kalimat_p(tabel_gabung$p[1]),
  ") dan fraksi ejeksi chi-square = ", angka(tabel_gabung$chisq[2]),
  " (df = 2; ", kalimat_p(tabel_gabung$p[2]), ").")

# EVALUASI KINERJA MODEL DENGAN HARRELL'S C-INDEX
judul_narasi("8. Evaluasi diskriminasi model (Harrell's C-index)")

# --- Perhitungan ---
# concordance() pada objek coxph otomatis memakai arah yang benar:
# skor risiko lebih tinggi seharusnya berpasangan dengan waktu bertahan lebih pendek
c_linear <- concordance(model_linear)
c_kuad <- concordance(model_kuadratik)

# Verifikasi arah skor risiko (reverse = TRUE untuk linear predictor)
data_hf$skor_linear <- predict(model_linear, type = "lp")
data_hf$skor_kuadratik <- predict(model_kuadratik, type = "lp")
cek_linear <- concordance(Surv(time, DEATH_EVENT) ~ skor_linear,
                          data = data_hf, reverse = TRUE)
cek_kuad <- concordance(Surv(time, DEATH_EVENT) ~ skor_kuadratik,
                        data = data_hf, reverse = TRUE)
stopifnot(abs(cek_linear$concordance - c_linear$concordance) < 1e-8,
          abs(cek_kuad$concordance - c_kuad$concordance) < 1e-8)

# --- Interval kepercayaan 95% ---
# SE berbasis infinitesimal jackknife dari package survival; IK = C +/- z x SE
info_c <- function(obj) {
  se <- sqrt(obj$var)
  list(c = obj$concordance, se = se,
       lcl = max(0, obj$concordance - Z_KRITIS * se),
       ucl = min(1, obj$concordance + Z_KRITIS * se),
       n = obj$count)
}
ic_lin <- info_c(c_linear)
ic_kuad <- info_c(c_kuad)

# Selisih dua C-index yang berkorelasi (memperhitungkan kovarians)
c_bersama <- concordance(model_linear, model_kuadratik)
kontras <- c(-1, 1)
selisih_c <- sum(kontras * coef(c_bersama))
se_selisih <- sqrt(drop(t(kontras) %*% vcov(c_bersama) %*% kontras))
selisih_lcl <- selisih_c - Z_KRITIS * se_selisih
selisih_ucl <- selisih_c + Z_KRITIS * se_selisih

tabel_cindex <- data.frame(
  Model = c("Linear", "Kuadratik", "Selisih (kuadratik - linear)"),
  C_index = angka(c(ic_lin$c, ic_kuad$c, selisih_c), 4),
  SE = angka(c(ic_lin$se, ic_kuad$se, se_selisih), 4),
  IK95 = selang(c(ic_lin$lcl, ic_kuad$lcl, selisih_lcl),
                c(ic_lin$ucl, ic_kuad$ucl, selisih_ucl), 4),
  Pasangan_konkordan = c(ic_lin$n[["concordant"]], ic_kuad$n[["concordant"]], ""),
  Pasangan_diskordan = c(ic_lin$n[["discordant"]], ic_kuad$n[["discordant"]], ""),
  Seri_skor = c(ic_lin$n[["tied.x"]], ic_kuad$n[["tied.x"]], ""))

simpan_tabel(tabel_cindex, "Tabel_10_evaluasi_C_index",
  "Tabel 10. Evaluasi Harrell's C-index (apparent performance)",
  paste("IK 95% = estimasi +/- 1,96 x SE (aproksimasi normal). Dihitung pada",
        "data pembentuk model, bukan hasil validasi."))

narasi("C-index model linear = ", angka(ic_lin$c, 4), " (SE = ",
  angka(ic_lin$se, 4), "; IK 95%: ", selang(ic_lin$lcl, ic_lin$ucl, 4),
  ") dan model kuadratik = ", angka(ic_kuad$c, 4), " (SE = ",
  angka(ic_kuad$se, 4), "; IK 95%: ", selang(ic_kuad$lcl, ic_kuad$ucl, 4),
  "). Pada model kuadratik, sekitar ", angka(100 * ic_kuad$c, 1),
  "% pasangan pasien yang dapat dibandingkan diurutkan secara benar, yaitu ",
  "pasien dengan skor risiko lebih tinggi mengalami kematian lebih dahulu. ",
  "Nilai 0,5 setara tebakan acak dan nilai 1 menunjukkan diskriminasi sempurna.")

narasi("Selisih C-index (kuadratik - linear) = ", angka(selisih_c, 4),
  " (IK 95%: ", selang(selisih_lcl, selisih_ucl, 4), "). ",
  if (selisih_c > 0) "Model kuadratik memiliki estimasi diskriminasi lebih tinggi"
  else "Model linear memiliki estimasi diskriminasi setara atau lebih tinggi",
  if (selisih_lcl <= 0 && selisih_ucl >= 0)
    ", tetapi interval selisih mencakup nol sehingga perbedaannya belum dapat dipastikan."
  else " dan interval selisih tidak mencakup nol.",
  " Seluruh nilai merupakan apparent performance pada data yang sama dengan ",
  "data pembentukan model, sehingga cenderung optimistis dan model tidak dapat ",
  "disebut telah tervalidasi, baik secara internal maupun eksternal.")

# PERBANDINGAN MODEL DAN PENENTUAN MODEL AKHIR
judul_narasi("9. Perbandingan model dan penentuan model akhir")

# --- Tabel perbandingan ---
p_global <- c(zph_linear$table["GLOBAL", "p"], zph_kuad$table["GLOBAL", "p"])
p_min <- c(min(zph_linear$table[rownames(zph_linear$table) != "GLOBAL", "p"]),
           min(zph_kuad$table[rownames(zph_kuad$table) != "GLOBAL", "p"]))

tabel_banding_model <- data.frame(
  Kriteria = c("Jumlah parameter", "Log-likelihood parsial", "AIC",
    "Selisih AIC terhadap model terbaik", "LRT chi-square (df)",
    "LRT p-value", "C-index", "SE C-index", "IK 95% C-index",
    "p-value global PH", "p-value PH terkecil per suku"),
  Linear = c(k_linear, angka(ll_linear), angka(aic_linear),
    angka(aic_linear - min(aic_linear, aic_kuad)), "Model pembanding", "-",
    angka(ic_lin$c, 4), angka(ic_lin$se, 4),
    selang(ic_lin$lcl, ic_lin$ucl, 4), nilai_p(p_global[1]), nilai_p(p_min[1])),
  Kuadratik = c(k_kuad, angka(ll_kuad), angka(aic_kuad),
    angka(aic_kuad - min(aic_linear, aic_kuad)),
    paste0(angka(lrt_stat), " (", lrt_df, ")"), nilai_p(lrt_p),
    angka(ic_kuad$c, 4), angka(ic_kuad$se, 4),
    selang(ic_kuad$lcl, ic_kuad$ucl, 4), nilai_p(p_global[2]),
    nilai_p(p_min[2])))

simpan_tabel(tabel_banding_model, "Tabel_08_perbandingan_model_linear_kuadratik",
  "Tabel 8. Perbandingan model Cox linear dan kuadratik")

# --- Aturan keputusan dari seluruh kriteria ---
ph_ok <- p_global > ALFA & p_min > ALFA       # [1] linear, [2] kuadratik
c_kuad_lebih_baik <- ic_kuad$c > ic_lin$c

if (lrt_p <= ALFA && aic_kuad < aic_linear && ph_ok[2] && c_kuad_lebih_baik) {
  pilihan <- "Kuadratik"
} else if (lrt_p > ALFA && aic_linear <= aic_kuad && ph_ok[1]) {
  pilihan <- "Linear"
} else {
  pilihan <- "Belum tegas"
}

narasi("Kriteria kecocokan: LRT ", if (lrt_p <= ALFA) "menunjukkan" else
  "tidak menunjukkan", " peningkatan kecocokan yang bermakna (",
  kalimat_p(lrt_p), ") dan AIC lebih kecil pada model ",
  if (aic_kuad < aic_linear) "kuadratik" else "linear", ". Diskriminasi: ",
  "C-index berubah sebesar ", angka(selisih_c, 4), " (IK 95%: ",
  selang(selisih_lcl, selisih_ucl, 4), "). Asumsi PH: model linear ",
  if (ph_ok[1]) "tidak menunjukkan" else "menunjukkan",
  " indikasi pelanggaran (p global ", nilai_p(p_global[1]),
  ") dan model kuadratik ", if (ph_ok[2]) "tidak menunjukkan" else "menunjukkan",
  " indikasi pelanggaran (p global ", nilai_p(p_global[2]), ").")

narasi(switch(pilihan,
  "Kuadratik" = paste0("Model kuadratik dipilih sebagai model akhir karena ",
    "didukung secara konsisten oleh LRT dan AIC, memiliki estimasi C-index ",
    "lebih tinggi, dan tidak menunjukkan indikasi pelanggaran asumsi PH ",
    "berdasarkan uji Schoenfeld (fluktuasi pada grafik tetap dicatat sebagai ",
    "keterbatasan). ",
    if (selisih_lcl <= 0) paste0("Perlu dicatat bahwa keunggulan diskriminasi ",
      "belum pasti karena interval selisih C-index mencakup nol; dasar utama ",
      "pemilihan adalah peningkatan kecocokan model. ") else "",
    "Konsekuensinya, pengaruh usia dan fraksi ejeksi tidak dapat diringkas ",
    "dengan satu HR dan harus disajikan melalui kurva atau perbandingan nilai ",
    "tertentu."),
  "Linear" = paste0("Model linear dipilih sebagai model akhir karena suku ",
    "kuadrat tidak meningkatkan kecocokan secara bermakna, AIC tidak membaik, ",
    "dan asumsi PH tidak menunjukkan indikasi pelanggaran."),
  paste0("Kriteria evaluasi tidak sepenuhnya searah, sehingga tidak ada model ",
    "yang dapat dinyatakan terbaik secara tegas. Kedua model perlu dilaporkan ",
    "berdampingan beserta keterbatasan masing-masing.")))

# --- Hasil model akhir ---
# Bila belum tegas, model yang didukung LRT dan AIC dilaporkan sebagai acuan
model_akhir <- if (pilihan == "Kuadratik") model_kuadratik else
  if (pilihan == "Linear") model_linear else model_grafik
nama_akhir <- if (identical(model_akhir, model_kuadratik)) "kuadratik" else "linear"
hasil_akhir <- ekstrak_cox(model_akhir)
tabel_akhir <- format_cox(hasil_akhir, d_beta = 6)
simpan_tabel(tabel_akhir, "Tabel_11_model_akhir",
  paste0("Tabel 11. Estimasi model akhir (model ", nama_akhir, ")"),
  if (nama_akhir == "kuadratik") "Interpretasi usia dan fraksi ejeksi menggunakan Tabel 8c." else "")

narasi("Pada model ", nama_akhir, " sebagai model acuan akhir:")
for (v in c("serum_creatinine", "serum_sodium", "diabetes")) {
  narasi(kalimat_hr(hasil_akhir[hasil_akhir$variabel == v, ], disesuaikan = TRUE))
}
if (nama_akhir == "kuadratik") {
  contoh <- function(v, nilai) {
    r <- relative_hazard(model_kuadratik, v, nilai)
    paste0(dengan_satuan(nilai, v), ": RH = ", angka(r$rh, 2), " (IK 95%: ",
           selang(r$lcl, r$ucl, 2), ")")
  }
  narasi("Untuk usia (referensi ", REF$age, " tahun): ",
    contoh("age", 50), "; ", contoh("age", 70), "; ", contoh("age", 80), ".")
  narasi("Untuk fraksi ejeksi (referensi ", REF$ejection_fraction, "%): ",
    contoh("ejection_fraction", 20), "; ", contoh("ejection_fraction", 30),
    "; ", contoh("ejection_fraction", 50), "; ",
    contoh("ejection_fraction", 60), ".")
}

# RINGKASAN HASIL ANALISIS DAN KETERBATASAN
judul_narasi("10. Ringkasan hasil analisis")

narasi("Sampel: ", n_total, " pasien, ", n_kejadian, " kematian (",
  angka(100 * n_kejadian / n_total, 1), "%). Survival Kaplan-Meier: ",
  angka(s90$surv, 3), " pada 90 hari dan ", angka(s180$surv, 3),
  " pada 180 hari; median survival ",
  if (is.na(median_surv)) "tidak tercapai" else paste(angka(median_surv, 0), "hari"),
  ".")
narasi("Cox multivariat linear: prediktor bermakna adalah ",
  daftar_nama(sig_multi), "; tidak bermakna: ", daftar_nama(ns_multi), ".")
narasi("Nonlinearitas: LRT chi-square = ", angka(lrt_stat), " (df = ", lrt_df,
  "; ", kalimat_p(lrt_p), "); AIC ", angka(aic_linear), " (linear) vs ",
  angka(aic_kuad), " (kuadratik).")
narasi("Asumsi PH (p global): linear ", nilai_p(p_global[1]), "; kuadratik ",
  nilai_p(p_global[2]), ". C-index: linear ", angka(ic_lin$c, 4),
  "; kuadratik ", angka(ic_kuad$c, 4), ". Keputusan model akhir: ", pilihan, ".")
sig_akhir <- hasil_akhir$variabel[hasil_akhir$p <= ALFA &
  hasil_akhir$variabel %in% c("serum_creatinine", "serum_sodium", "diabetes")]
narasi("Pada model akhir (", nama_akhir, "), prediktor berbentuk linear yang ",
  "berhubungan bermakna dengan hazard mortalitas adalah ",
  daftar_nama(sig_akhir), ".", if (nama_akhir == "kuadratik")
  " Hubungan usia dan fraksi ejeksi dibaca dari kurva relative hazard." else "")

judul_narasi("11. Keterbatasan analisis")
narasi("(1) Desain observasional tidak memungkinkan kesimpulan kausal dan ",
  "perancu yang tidak diukur atau tidak dimasukkan dalam model mungkin ada. ",
  "(2) Ukuran sampel relatif kecil (", n_total, " pasien; ", n_kejadian,
  " kematian) dan data pada nilai ekstrem jarang. (3) Subjek berasal dari satu ",
  "wilayah (Faisalabad, Pakistan), berusia minimal 40 tahun, dengan disfungsi ",
  "sistolik ventrikel kiri NYHA kelas III-IV, sehingga generalisasi terbatas. ",
  "(4) Definisi beberapa variabel, termasuk diabetes, serta cara dan waktu ",
  "pengukuran laboratorium tidak dijelaskan secara rinci. (5) Terdapat pola ",
  "nilai berulang yang tidak dijelaskan pada data sumber (Tabel 1c). ",
  "(6) Bentuk kuadratik memaksakan pola parabola dan sensitif terhadap nilai ",
  "ekstrem. (7) Serum kreatinin dan natrium serum diasumsikan linear sesuai ",
  "rancangan. (8) Tidak dilakukan validasi internal maupun eksternal dan tidak ",
  "dievaluasi kalibrasi, sehingga model belum layak untuk prediksi klinis.")
pola_akhir <- pola_residual(if (nama_akhir == "kuadratik") zph_kuad else zph_linear,
                            model_akhir)
if (any(pola_akhir$proporsi_luar > 0)) {
  narasi("(9) Grafik residual Schoenfeld model akhir menunjukkan fluktuasi pada ",
    "beberapa rentang waktu untuk ", gabung_kata(unname(tolower(
    LABEL[pola_akhir$istilah[pola_akhir$proporsi_luar > 0]]))),
    "; hazard ratio perlu dipandang sebagai ringkasan selama follow-up.")
}

# PENYIMPANAN SELURUH OUTPUT
# --- Objek model ---
saveRDS(model_univariat, file.path(DIR_MODEL, "model_cox_univariat.rds"))
saveRDS(model_linear, file.path(DIR_MODEL, "model_cox_multivariat_linear.rds"))
saveRDS(model_kuadratik, file.path(DIR_MODEL, "model_cox_kuadratik.rds"))
saveRDS(model_akhir, file.path(DIR_MODEL, "model_cox_akhir.rds"))

# --- Narasi interpretasi ---
writeLines(c("INTERPRETASI HASIL DAN PEMBAHASAN",
             "Dihasilkan otomatis dari output aktual dataset.",
             catatan_interpretasi),
           file.path(DIR_RINGKASAN, "01_interpretasi_hasil_dan_pembahasan.txt"))

# --- Seluruh pengujian hipotesis ---
write.table(registri_uji,
  file.path(DIR_RINGKASAN, "02_pengujian_hipotesis.csv"),
  sep = PEMISAH_CSV, row.names = FALSE, qmethod = "double",
  fileEncoding = "UTF-8")

teks_uji <- unlist(lapply(seq_len(nrow(registri_uji)), function(i) {
  u <- registri_uji[i, ]
  c(paste0("[", u$No, "] ", u$Analisis, " - ", u$Objek),
    paste("  1. H0              :", u$H0),
    paste("  2. H1              :", u$H1),
    paste("  3. Taraf signifikan: alfa =", u$Alfa),
    paste0("  4. Statistik uji   : ", u$Statistik_uji, " = ",
           u$Nilai_statistik, " (df = ", u$df, ")"),
    paste("  5. p-value         :", u$p_value),
    paste("  6. Keputusan       :", u$Keputusan),
    paste("  7. Kesimpulan      :", u$Kesimpulan), "")
}))
writeLines(c("RINGKASAN PENGUJIAN HIPOTESIS",
             "Aturan: p <= 0,05 maka H0 ditolak; p > 0,05 maka H0 tidak ditolak.",
             "", teks_uji),
           file.path(DIR_RINGKASAN, "02_pengujian_hipotesis.txt"))

# --- Katalog tabel, grafik, dan informasi sesi ---
write.table(daftar_tabel, file.path(DIR_RINGKASAN, "04_daftar_tabel.csv"),
  sep = PEMISAH_CSV, row.names = FALSE, qmethod = "double")
write.table(daftar_grafik, file.path(DIR_RINGKASAN, "05_daftar_grafik.csv"),
  sep = PEMISAH_CSV, row.names = FALSE, qmethod = "double")
# Mencatat versi R dan package agar analisis dapat direproduksi
writeLines(capture.output(sessionInfo()),
           file.path(DIR_RINGKASAN, "06_session_info.txt"))

cat("\n\nANALISIS SELESAI.\n")
cat("Tabel      :", nrow(daftar_tabel), "file CSV di", DIR_TABEL, "\n")
cat("Grafik     :", nrow(daftar_grafik), "file PNG di", DIR_GRAFIK, "\n")
cat("Pengujian  :", nrow(registri_uji), "pengujian hipotesis tercatat\n")
cat("Lokasi     :", normalizePath(DIR_OUTPUT), "\n")
