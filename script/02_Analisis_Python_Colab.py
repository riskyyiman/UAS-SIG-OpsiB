# -*- coding: utf-8 -*-
"""
UAS SIG – OPSI B | Analisis statistik & visualisasi hasil ekspor GEE  [versi final – cocok untuk GEE versi 5]
Jalankan di Google Colab (https://colab.research.google.com):
  1. Upload file ini atau salin per blok ke sel Colab.
  2. Jalankan berurutan. Hasil grafik & peta tersimpan di folder OUT (Google Drive).

Input  : file GeoTIFF & CSV hasil ekspor script 01_GEE (folder Drive "UAS_SIG_OpsiB")
Output : Gambar 3–7 manuskrip (PNG 300 dpi) + Tabel statistik (CSV)
"""

# ============================ 0. INSTALASI (khusus Colab) ============================
# !pip install -q rasterio matplotlib-scalebar scipy pandas

import os, glob
import numpy as np
import pandas as pd
import rasterio
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib_scalebar.scalebar import ScaleBar
from scipy import stats

# ============================ 1. HUBUNGKAN GOOGLE DRIVE ==============================
try:
    from google.colab import drive
    drive.mount('/content/drive')
    BASE = '/content/drive/MyDrive/UAS_SIG_OpsiB'
except ImportError:                     # jika dijalankan lokal
    BASE = './UAS_SIG_OpsiB'
OUT = os.path.join(BASE, 'output_python')
os.makedirs(OUT, exist_ok=True)
TAHUN = 2024
print('Isi folder:', sorted(os.listdir(BASE)) if os.path.isdir(BASE) else 'folder tidak ada!')

def cari(pola):
    """Cari file di BASE; jika tidak ada, cari di seluruh MyDrive (folder UAS_SIG_OpsiB bisa
    terduplikasi oleh GEE). Jika ada beberapa salinan, ambil yang PALING BARU."""
    hasil = glob.glob(os.path.join(BASE, pola))
    if not hasil:
        akar = os.path.dirname(BASE)
        hasil = glob.glob(os.path.join(akar, '**', pola), recursive=True)
    hasil = [h for h in hasil if 'output_python' not in h]
    if not hasil:
        raise FileNotFoundError(f'File "{pola}" tidak ditemukan di Google Drive. '
                                f'Cek tab Tasks GEE: apakah ekspor ini sudah selesai?')
    terbaru = max(hasil, key=os.path.getmtime)
    if len(hasil) > 1:
        print(f'  [info] {len(hasil)} salinan "{pola}" ditemukan, dipakai yang terbaru: {terbaru}')
    return terbaru

def baca(nama):
    """Membaca GeoTIFF -> (array, transform, crs, bounds). Nilai nodata menjadi NaN."""
    with rasterio.open(cari(nama + '*.tif')) as src:
        a = src.read(1).astype('float32')
        if src.nodata is not None:
            a[a == src.nodata] = np.nan
        a[a <= -9999] = np.nan
        return a, src.transform, src.crs, src.bounds

# ============================ 2. STATISTIK DESKRIPTIF PER MUSIM ======================
MUSIM = ['DJF_Barat', 'MAM_Peralihan1', 'JJA_Timur', 'SON_Peralihan2']
rows, data_box = [], []
for m in MUSIM:
    a, *_ = baca(f'S2_CHL_{m}_{TAHUN}')
    v = a[np.isfinite(a)]
    data_box.append(v)
    rows.append({'Musim': m, 'n_piksel': v.size, 'Rerata': v.mean(), 'Median': np.median(v),
                 'SD': v.std(), 'Min': v.min(), 'P95': np.percentile(v, 95), 'Max': v.max()})
tab_musim = pd.DataFrame(rows).round(3)
tab_musim.to_csv(os.path.join(OUT, 'Tabel2_Statistik_Musiman.csv'), index=False)
print(tab_musim)

# Uji beda antar musim (Kruskal–Wallis, non-parametrik; sampel acak 5.000 piksel/musim)
rng = np.random.default_rng(42)
samp = [rng.choice(v, min(5000, v.size), replace=False) for v in data_box]
H, p = stats.kruskal(*samp)
print(f'Kruskal–Wallis H = {H:.2f}, p = {p:.2e}')

# Gambar 5 – Boxplot musiman
fig, ax = plt.subplots(figsize=(7, 4.5))
ax.boxplot(samp, showfliers=False, patch_artist=True,
           boxprops=dict(facecolor='#a1d99b'), medianprops=dict(color='#00441b', lw=2))
ax.set_xticks([1, 2, 3, 4]); ax.set_xticklabels(['DJF\n(Barat)', 'MAM\n(Peralihan I)', 'JJA\n(Timur)', 'SON\n(Peralihan II)'])
ax.set_ylabel('Klorofil-a (mg/m³)')
ax.set_title(f'Sebaran Chl-a per musim – Segara Anakan & perairan selatan Cilacap ({TAHUN})')
ax.text(0.02, 0.95, f'Kruskal–Wallis H = {H:.1f}; p ' + ('< 0,001' if p < 0.001 else f'= {p:.3f}'), transform=ax.transAxes, va='top', fontsize=9)
ax.grid(axis='y', alpha=.3)
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'Gambar5_Boxplot_Musiman.png'), dpi=300)

# ============================ 3. TREN BULANAN ========================================
bul = pd.read_csv(cari('CSV_ChlA_Bulanan*.csv')).sort_values('bulan')
fig, ax = plt.subplots(figsize=(8, 4))
ax.errorbar(bul['bulan'], bul['CHL_mean'], yerr=bul['CHL_stdDev'], fmt='-o', color='#1b7837',
            ecolor='#a6dba0', capsize=3, label='Rerata ± SD Chl-a')
ax.axvspan(5.5, 8.5, color='orange', alpha=.12, label='Musim timur (JJA)')
ax2 = ax.twinx()
ax2.bar(bul['bulan'], bul['n_citra'], alpha=.2, color='grey', label='Jumlah citra')
ax2.set_ylabel('Jumlah citra bebas awan')
ax.set_xticks(range(1, 13)); ax.set_xticklabels(['Jan','Feb','Mar','Apr','Mei','Jun','Jul','Agu','Sep','Okt','Nov','Des'])
ax.set_ylabel('Klorofil-a (mg/m³)'); ax.set_title(f'Dinamika bulanan Chl-a Sentinel-2 ({TAHUN})')
ax.legend(loc='upper left', fontsize=8); ax.grid(alpha=.3)
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'Gambar4_Tren_Bulanan.png'), dpi=300)

# ============================ 4. VALIDASI INDEPENDEN S2 vs MODIS ========================
try:
    val = pd.read_csv(cari('CSV_Validasi_S2_MODIS*.csv')).dropna(subset=['CHL', 'CHL_MODIS'])
    x, y = val['CHL_MODIS'].values, val['CHL'].values
    r, pr = stats.pearsonr(x, y)
    rmse = np.sqrt(np.mean((y - x) ** 2))
    bias = np.mean(y - x)
    mape = np.median(np.abs((y - x) / x)) * 100
    slope, intercept, *_ = stats.linregress(x, y)
    print(f'n={len(x)} r={r:.3f} (p={pr:.1e}) RMSE={rmse:.3f} bias={bias:.3f} MdAPE={mape:.1f}%')
    pd.DataFrame([{'n': len(x), 'r': r, 'p': pr, 'R2': r**2, 'RMSE': rmse, 'Bias': bias, 'MdAPE_%': mape}]).round(4)\
      .to_csv(os.path.join(OUT, 'Tabel3_Validasi.csv'), index=False)
    fig, ax = plt.subplots(figsize=(5, 5))
    ax.scatter(x, y, s=12, alpha=.6, color='#2166ac')
    lim = [0, max(x.max(), y.max()) * 1.05]
    ax.plot(lim, lim, 'k--', lw=1, label='Garis 1:1')
    ax.plot(lim, [intercept + slope * l for l in lim], 'r-', lw=1.5, label=f'y = {slope:.2f}x + {intercept:.2f}')
    ax.set_xlim(lim); ax.set_ylim(lim)
    ax.set_xlabel('Chl-a MODIS-Aqua (mg/m³)'); ax.set_ylabel('Chl-a Sentinel-2 hibrida (mg/m³)')
    ax.set_title(f'Validasi independen (n={len(x)}, r={r:.2f}, RMSE={rmse:.2f})', fontsize=10)
    ax.legend(fontsize=8); ax.grid(alpha=.3)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, 'Gambar6_Validasi_S2_MODIS.png'), dpi=300)
except (FileNotFoundError, ValueError, KeyError):
    print('CSV validasi tidak ditemukan / MODIS kosong – lewati bagian ini dan jelaskan di Keterbatasan.')

# ============================ 5. LUAS ZONA KESESUAIAN ================================
lz = pd.read_csv(cari('CSV_Luas_Zona*.csv'))
lz['Kelas'] = lz['kelas'].map({1: 'Kurang sesuai (N)', 2: 'Sesuai (S2)', 3: 'Sangat sesuai (S1)'})
lz['Persen'] = (lz['luas_ha'] / lz['luas_ha'].sum() * 100).round(2)
lz[['Kelas', 'luas_ha', 'Persen']].round(2).to_csv(os.path.join(OUT, 'Tabel4_Luas_Zona.csv'), index=False)
print(lz)
fig, ax = plt.subplots(figsize=(6, 3.5))
ax.barh(lz['Kelas'], lz['luas_ha'], color=['#d73027', '#fee08b', '#1a9850'][:len(lz)])
for i, (h, pc) in enumerate(zip(lz['luas_ha'], lz['Persen'])):
    ax.text(h, i, f' {h:,.0f} ha ({pc}%)', va='center', fontsize=9)
ax.set_xlabel('Luas (ha)'); ax.set_title('Luas zona kesesuaian habitat/budidaya')
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'Gambar7_Luas_Zona.png'), dpi=300)

# ============================ 6. PETA KARTOGRAFIS (cadangan bila tidak pakai QGIS) ===
def peta(nama_tif, judul, cmap, norm, label, file_out, kategori=None):
    a, tr, crs, b = baca(nama_tif)
    ext = [b.left, b.right, b.bottom, b.top]
    fig, ax = plt.subplots(figsize=(8.27, 7))                # lebar A4
    im = ax.imshow(a, extent=ext, cmap=cmap, norm=norm, interpolation='nearest')
    ax.set_facecolor('#e8e4d8')                              # daratan/no-data = krem
    # grid koordinat (UTM, meter)
    ax.ticklabel_format(style='plain'); ax.tick_params(labelsize=7)
    ax.set_xlabel('Easting (m) – WGS 84 / UTM 49S', fontsize=8); ax.set_ylabel('Northing (m)', fontsize=8)
    ax.grid(ls=':', lw=.5, color='grey')
    # skala batang
    ax.add_artist(ScaleBar(1, 'm', location='lower left', box_alpha=.7, length_fraction=.25))
    # panah utara
    ax.annotate('U', xy=(0.94, 0.93), xytext=(0.94, 0.80), xycoords='axes fraction',
                ha='center', fontsize=13, fontweight='bold',
                arrowprops=dict(facecolor='black', width=4, headwidth=12))
    # legenda
    if kategori:
        from matplotlib.patches import Patch
        ax.legend(handles=[Patch(color=c, label=l) for l, c in kategori], loc='lower right',
                  title=label, fontsize=8, title_fontsize=8, framealpha=.9)
    else:
        cb = fig.colorbar(im, ax=ax, shrink=.75, pad=.02); cb.set_label(label)
    ax.set_title(judul, fontsize=11, fontweight='bold')
    fig.text(0.01, 0.01, f'Sumber data: Sentinel-2 L2A (ESA/Copernicus) via Google Earth Engine; NOAA OISST v2.1. '
                         f'Proyeksi: {crs}. Dibuat oleh: [Nama/NIM], {TAHUN}.', fontsize=6.5)
    fig.tight_layout(rect=[0, 0.03, 1, 1]); fig.savefig(os.path.join(OUT, file_out), dpi=300)
    plt.close(fig)

cmap_chl = ListedColormap(['#08306b', '#2171b5', '#6baed6', '#74c476', '#fee391', '#fe9929', '#d7301f'])
bnd = [0, 0.25, 1, 3, 5, 10, 20, 100]
peta(f'S2_CHL_Tahunan_{TAHUN}', f'Peta Sebaran Klorofil-a Tahunan {TAHUN}\nLaguna Segara Anakan dan Perairan Selatan Cilacap',
     cmap_chl, BoundaryNorm(bnd, cmap_chl.N), 'Klorofil-a (mg/m³)', 'Gambar2_Peta_ChlA_Tahunan.png')
for m in MUSIM:
    peta(f'S2_CHL_{m}_{TAHUN}', f'Klorofil-a Musim {m.replace("_", " ")} {TAHUN}', cmap_chl,
         BoundaryNorm(bnd, cmap_chl.N), 'Klorofil-a (mg/m³)', f'Gambar3_Peta_ChlA_{m}.png')
cz = ListedColormap(['#d73027', '#fee08b', '#1a9850'])
peta(f'Zona_Kesesuaian_{TAHUN}', f'Peta Zona Kesesuaian Habitat Ikan/Budidaya {TAHUN}', cz,
     BoundaryNorm([0.5, 1.5, 2.5, 3.5], 3), 'Kelas kesesuaian', 'Gambar8_Peta_Zona_Kesesuaian.png',
     kategori=[('Sangat sesuai (S1)', '#1a9850'), ('Sesuai (S2)', '#fee08b'), ('Kurang sesuai (N)', '#d73027')])

print('Semua gambar & tabel tersimpan di:', OUT)
