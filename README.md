# 🌊 UAS SIG – Opsi B (Ecological Layer)

**Pemetaan Klorofil-a Sentinel-2 Terkalibrasi MODIS-Aqua Berbasis Google Earth Engine untuk Estimasi Produktivitas Primer dan Zonasi Kesesuaian Habitat Ikan di Laguna Segara Anakan dan Perairan Selatan Cilacap (2024)**

Ujian Akhir Semester – Mata Kuliah **Sistem Informasi Geografi**  
Program Studi Teknik Informatika · Fakultas Teknik dan Sains · Universitas Muhammadiyah Purwokerto  
Dosen pengampu: Dr. Dimara Kusuma Hakim, S.T., M.Cs.

---

## 👥 Anggota Kelompok

| No | Nama | NIM |
|---|---|---|
| 1 | Muhamad Zaidan Rizqulloh | 2303040103 |
| 2 | Iwan Maulana | 1903040129 |
| 3 | Risky Iman Lael Prasetio | 2303040027 |
| 4 | Rifqy Al Aziz | 2303040204 |
| 5 | Mohammad Fahmi Akmal | 2303040100 |

Kontak: riskyiman699@gmail.com

---

## 📌 Ringkasan

Penelitian ini memetakan konsentrasi klorofil-a (Chl-a) beresolusi 20 m dari **112 citra Sentinel-2 L2A** tahun 2024 di Google Earth Engine. Koefisien algoritma global (NDCI dan OC3) terbukti tidak sesuai untuk wilayah kajian, sehingga rasio biru-hijau Sentinel-2 **dikalibrasi lokal terhadap Chl-a MODIS-Aqua** (70% titik kalibrasi, 30% validasi independen) dan dipadukan dengan NDCI untuk perairan keruh. Peta Chl-a kemudian diintegrasikan dengan kekeruhan (NDTI) dan suhu permukaan laut (NOAA OISST) melalui *weighted overlay* untuk menghasilkan zona kesesuaian habitat ikan dan budidaya.

**Area kajian:** 108,75°–109,10° BT dan 7,60°–7,90° LS (Laguna Segara Anakan, Teluk Penyu, Nusakambangan, dan perairan selatan Cilacap).

---

## 📊 Hasil Utama

| Komponen | Hasil |
|---|---|
| Kalibrasi lokal (n = 534) | log₁₀(Chl) = 0,855 − 3,641·X ; r = −0,705 |
| Validasi independen (n = 252) | r = 0,667 ; R² = 0,445 ; RMSE = 2,21 mg/m³ ; bias = −0,29 mg/m³ ; MdAPE = 30,6% |
| Uji ablasi (laut lepas) | OC3 global 14,46 mg/m³ vs terkalibrasi 3,75 mg/m³ (MODIS 2,87 mg/m³) |
| Variasi musiman | Kruskal–Wallis H = 5555,6 ; p < 0,001 ; median tertinggi SON (12,28 mg/m³) |
| Puncak bulanan | Oktober (15,29 ± 3,92 mg/m³) |
| Zona sangat sesuai (S1) | 65.377,19 ha (80,65%) |
| Zona sesuai (S2) | 14.502,62 ha (17,89%) |
| Zona kurang sesuai (N) | 1.186,08 ha (1,46%) |

---

## 🗺️ Pratinjau Peta

| Peta lokasi | Klorofil-a tahunan 2024 | Zona kesesuaian |
|---|---|---|
| ![Lokasi](peta/Gambar1_Peta_Lokasi.png) | ![Chl-a](peta/Gambar3_Peta_ChlA_Tahunan_QGIS.png) | ![Zona](peta/Gambar7_Peta_Zona.png) |

---

## 📁 Struktur Repository

```
UAS-SIG-OpsiB/
├── script/
│   ├── 01_GEE_Klorofil_SegaraAnakan.js   # Skrip Google Earth Engine (versi 5 – kalibrasi lokal MODIS)
│   └── 02_Analisis_Python_Colab.py       # Statistik, uji Kruskal–Wallis, validasi, grafik, peta cadangan
├── data/
│   ├── S2_CHL_Tahunan_2024.tif           # Chl-a tahunan (mg/m³), 20 m, EPSG:32749
│   ├── S2_CHL_{DJF,MAM,JJA,SON}_*.tif    # Chl-a per musim
│   ├── S2_NDTI_Tahunan_2024.tif          # Indeks kekeruhan
│   ├── SST_OISST_2024.tif                # Suhu permukaan laut rata-rata
│   ├── Zona_Kesesuaian_2024.tif          # 1 = N, 2 = S2, 3 = S1
│   ├── CSV_*.csv                         # Hasil ekspor GEE (bulanan, musiman, validasi, luas zona)
│   ├── Tabel2–4_*.csv                    # Tabel statistik hasil Python
│   └── SHP_AOI.*                         # Batas area kajian (shapefile)
├── peta/                                 # Layout QGIS 300 dpi (PNG/PDF) + proyek UAS_SIG_OpsiB.qgz
├── grafik/                               # Tren bulanan, boxplot musiman, validasi, luas zona
└── screenshot/                           # Bukti proses SS-01 s.d. SS-13 (GEE, Colab, QGIS)
```

---

## ⚙️ Cara Menjalankan Ulang

### 1. Google Earth Engine
1. Buka https://code.earthengine.google.com dan buat script baru.
2. Tempel isi `script/01_GEE_Klorofil_SegaraAnakan.js`, lalu klik **Run**.
3. Pastikan baris **CEK** di Console menunjukkan nilai Chl-a laut lepas yang mendekati MODIS.
4. Buka tab **Tasks** → **RUN ALL**. Hasil ekspor masuk ke Google Drive folder `UAS_SIG_OpsiB`.

> Untuk tahun lain, cukup ubah `var TAHUN = 2024;` di bagian parameter.

### 2. Google Colab (Python)
```python
!pip install -q rasterio matplotlib-scalebar
# lalu jalankan isi script/02_Analisis_Python_Colab.py
```
Script membaca hasil ekspor dari Google Drive dan menyimpan grafik serta tabel ke `UAS_SIG_OpsiB/output_python`.

### 3. QGIS
Buka `peta/UAS_SIG_OpsiB.qgz` dengan QGIS 3.34 atau lebih baru (CRS: WGS 84 / UTM Zona 49S, EPSG:32749).

---

## 🛰️ Sumber Data

| Data | ID koleksi Google Earth Engine | Resolusi |
|---|---|---|
| Sentinel-2 MSI L2A | `COPERNICUS/S2_SR_HARMONIZED` | 10–60 m |
| Cloud Score+ | `GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED` | 10 m |
| MODIS-Aqua L3SMI (Chl-a) | `NASA/OCEANDATA/MODIS-Aqua/L3SMI` | 4,6 km |
| NOAA OISST v2.1 (SST) | `NOAA/CDR/OISST/V2_1` | 0,25° |
| Peta dasar | © OpenStreetMap contributors | – |

---

## ⚠️ Keterbatasan

- Kalibrasi dan validasi memakai MODIS-Aqua sebagai acuan (bukan data lapangan), sehingga nilai di laguna merupakan ekstrapolasi.
- Komposit musiman MAM dan SON memperlihatkan batas petak citra akibat terbatasnya citra bebas awan.
- Chl-a bulanan berkorelasi kuat dengan kekeruhan (r = 0,80), sehingga sebagian sinyal di perairan keruh dapat dipengaruhi sedimen.

---

## 🛠️ Perangkat Lunak

Google Earth Engine (JavaScript API) · Python 3 (rasterio, pandas, SciPy, Matplotlib) di Google Colab · QGIS 3.34
