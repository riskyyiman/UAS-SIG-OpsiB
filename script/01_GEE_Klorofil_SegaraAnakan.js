/****************************************************************************************
 * UAS SIG – OPSI B (Ecological Layer)
 * Estimasi Produktivitas Primer & Zona Kesesuaian Habitat Ikan / Budidaya
 * berbasis Klorofil-a Sentinel-2 MSI (L2A) – Laguna Segara Anakan & Perairan Selatan Cilacap
 *
 * Platform : Google Earth Engine (Code Editor: https://code.earthengine.google.com)
 * Algoritma: Rasio biru-hijau (bentuk OCx) dikalibrasi lokal thd MODIS + NDCI (air keruh)  [versi 5 – kalibrasi lokal MODIS]
 * Pendukung: NDTI (kekeruhan) Sentinel-2, SST NOAA OISST v2.1, Chl-a MODIS-Aqua (validasi silang)
 *
 * CARA PAKAI:
 *  1. Buka GEE Code Editor -> New Script -> tempel seluruh kode ini -> Save.
 *  2. Klik "Run". Tunggu layer muncul di peta dan grafik muncul di tab Console.
 *  3. Buka tab "Tasks" (kanan atas) -> klik RUN pada setiap task ekspor -> file masuk Google Drive
 *     folder "UAS_SIG_OpsiB".
 *  4. SCREENSHOT: lihat checklist di dokumen Panduan (SS-01 s/d SS-10).
 ****************************************************************************************/

// =============================== 1. PARAMETER =========================================
var TAHUN      = 2024;                                  // periode analisis
var START      = ee.Date.fromYMD(TAHUN, 1, 1);
var END        = ee.Date.fromYMD(TAHUN + 1, 1, 1);
var CS_THRESH  = 0.60;                                  // ambang Cloud Score+ (0-1), makin tinggi makin ketat
var FOLDER     = 'UAS_SIG_OpsiB';                       // folder Google Drive untuk ekspor
var CRS        = 'EPSG:32749';                          // WGS 84 / UTM zona 49S (Cilacap)

// Area kajian: Laguna Segara Anakan + perairan selatan Nusakambangan/Cilacap
var AOI = ee.Geometry.Rectangle([108.75, -7.90, 109.10, -7.60]);
// Wilayah kalibrasi: pesisir selatan Jawa yang lebih luas (agar titik MODIS 4 km cukup banyak)
var CALREG = ee.Geometry.Rectangle([108.40, -7.95, 109.60, -7.60]);
Map.centerObject(AOI, 11);
Map.setOptions('SATELLITE');

// =============================== 2. DATA SENTINEL-2 ===================================
// Sentinel-2 L2A (reflektan permukaan, sudah koreksi atmosfer Sen2Cor), harmonized baseline
var s2  = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
            .filterBounds(CALREG)
            .filterDate(START, END)
            .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 60));

// Cloud Score+ (Pasquarella dkk., 2023) untuk masking awan & bayangan awan
var csPlus = ee.ImageCollection('GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED');
s2 = s2.linkCollection(csPlus, ['cs_cdf']);

print('Jumlah citra Sentinel-2 (awan < 60%):', s2.size());

// ---- 2a. Pra-pemrosesan: masking awan, sunglint ringan, dan masking air ----
function prepS2(img) {
  var clear = img.select('cs_cdf').gte(CS_THRESH);
  var scl   = img.select('SCL');
  // buang: 3 bayangan awan, 8/9 awan, 10 cirrus, 11 salju
  var sclOk = scl.neq(3).and(scl.neq(8)).and(scl.neq(9)).and(scl.neq(10)).and(scl.neq(11));

  var r = img.select(['B1','B2','B3','B4','B5','B8','B11']).divide(10000);   // skala reflektan 0-1

  // MNDWI (Xu, 2006) untuk memisahkan air vs daratan/mangrove
  var mndwi = r.normalizedDifference(['B3','B11']).rename('MNDWI');
  var water = mndwi.gt(0.0).or(scl.eq(6));
  var noGlint = r.select('B8').lt(0.10);                                    // sisa awan tipis / glint / kapal
  var valid = r.select('B1').gt(0).and(r.select('B2').gt(0)).and(r.select('B3').gt(0));
  var mask = clear.and(sclOk).and(water).and(noGlint).and(valid);

  // X = log10( max(biru 443, biru 490) / hijau 560 )  -> bentuk rasio biru-hijau OCx (NASA OBPG)
  var X    = r.select('B1').max(r.select('B2')).divide(r.select('B3')).log10().rename('X');
  var ndci = r.normalizedDifference(['B5','B4']).rename('NDCI');           // red-edge vs merah
  var ndti = r.normalizedDifference(['B4','B3']).rename('NDTI');           // kekeruhan
  var red  = r.select('B4').rename('RED');                                  // reflektan merah (indikator keruh)

  return ee.Image.cat([X, ndci, ndti, mndwi, red])
           .updateMask(mask)
           .copyProperties(img, ['system:time_start']);
}

var wq = s2.map(prepS2);
var annualRaw = wq.median();          // komposit tahunan (belum di-clip, dipakai juga utk kalibrasi)

// =============================== 3. KALIBRASI LOKAL Chl-a TERHADAP MODIS-AQUA ==========
// Koefisien OC3 global tidak cocok untuk reflektan Sen2Cor di laut (bias kanal biru), sehingga
// rasio biru-hijau Sentinel-2 dikalibrasi terhadap chlor_a MODIS-Aqua L3 (4 km) di perairan jernih:
//   log10(Chl) = a + b * X        (70% titik = kalibrasi, 30% titik = validasi independen)
var modis = ee.ImageCollection('NASA/OCEANDATA/MODIS-Aqua/L3SMI')
              .filterDate(START, END).select('chlor_a');
print('Jumlah citra MODIS-Aqua L3SMI:', modis.size());
var modisMean = modis.mean().rename('CHL_MODIS');

// Kotak laut lepas selatan Nusakambangan (dipakai untuk kalibrasi cadangan & CEK)
var cekLaut = ee.Geometry.Rectangle([108.85, -7.89, 109.00, -7.85]);

var ptsRaw = annualRaw.select(['X','RED','NDTI'])
  .addBands(modisMean.log10().rename('logM'))
  .sample({region: CALREG, scale: 2000, numPixels: 5000, seed: 42,
           geometries: true, dropNulls: true, tileScale: 4});
print('Diagnosa – titik sampel awal (S2 & MODIS sama-sama ada):', ptsRaw.size());
var ptsAll = ptsRaw
  .filter(ee.Filter.lt('NDTI', -0.05))          // hanya air relatif jernih (merah << hijau), bukan plume sedimen
  .filter(ee.Filter.gt('X', -1)).filter(ee.Filter.lt('X', 1))
  .randomColumn('rnd', 42);
var cal = ptsAll.filter(ee.Filter.lt('rnd', 0.7));
var val = ptsAll.filter(ee.Filter.gte('rnd', 0.7));
print('Titik kalibrasi / validasi:', cal.size(), val.size());

// (A) Regresi linear bila titik cukup:  log10(Chl) = a + b·X
var fit = ee.Dictionary(ee.Algorithms.If(cal.size().gte(20),
            cal.reduceColumns(ee.Reducer.linearFit(), ['X', 'logM']),
            ee.Dictionary({scale: 0, offset: 0})));
var bReg = ee.Number(fit.get('scale'));
var aReg = ee.Number(fit.get('offset'));
var regOK = cal.size().gte(20).and(bReg.lt(0));    // valid bila titik >= 20 dan kemiringan negatif

// (B) Cadangan (selalu bisa): kemiringan OCx b = -2, intersep disamakan dgn median MODIS di laut lepas
var medX = ee.Number(annualRaw.select('X').reduceRegion({
  reducer: ee.Reducer.median(), geometry: cekLaut, scale: 60, bestEffort: true}).get('X'));
var medM = ee.Number(modisMean.log10().reduceRegion({
  reducer: ee.Reducer.median(), geometry: cekLaut, scale: 4616, bestEffort: true}).get('CHL_MODIS'));
var bFix = ee.Number(-2.0);
var aFix = medM.subtract(bFix.multiply(medX));

var B_COEF = ee.Number(ee.Algorithms.If(regOK, bReg, bFix));
var A_COEF = ee.Number(ee.Algorithms.If(regOK, aReg, aFix));
print('Metode kalibrasi yang dipakai:', ee.Algorithms.If(regOK, 'Regresi linear (titik cukup)', 'Cadangan: penyamaan median MODIS'));
print('Koefisien kalibrasi: log10(Chl) = a + b·X  ->  a =', A_COEF, ' b =', B_COEF);
print('Korelasi kalibrasi (Pearson r):', ee.Algorithms.If(cal.size().gte(3),
      cal.reduceColumns(ee.Reducer.pearsonsCorrelation(), ['X', 'logM']).get('correlation'), 'titik < 3'));

// ---- Fungsi Chl-a hibrida: rasio terkalibrasi (air jernih) + NDCI (air keruh-produktif) ----
function toChl(img) {
  var chlCal  = img.expression('pow(10, a + b*x)',
                  {a: ee.Image.constant(A_COEF), b: ee.Image.constant(B_COEF), x: img.select('X')});
  var n       = img.select('NDCI');
  // NDCI Mishra & Mishra (2012); titik balik di NDCI=-0,22 -> hanya dipakai pada NDCI > -0,05 & air keruh
  var chlNDCI = n.expression('14.039 + 86.115*n + 194.325*n*n', {n: n});
  // Syarat air keruh memakai NDTI (rasio merah-hijau, tidak bergantung bias reflektan absolut Sen2Cor):
  // 0 bila NDTI <= -0,15 (air jernih -> pakai rasio terkalibrasi), 1 bila NDTI >= -0,05 (air keruh)
  var gate    = img.select('NDTI').add(0.15).divide(0.10).clamp(0, 1);
  var w       = n.add(0.05).divide(0.10).clamp(0, 1).multiply(gate);
  var chl     = chlCal.multiply(ee.Image(1).subtract(w)).add(chlNDCI.multiply(w))
                      .clamp(0.01, 100).rename('CHL');
  return img.addBands(chl);
}

var annual = toChl(annualRaw).clip(AOI);

// Cek cepat kewajaran: laut lepas selatan Nusakambangan (seharusnya mirip MODIS)
print('CEK – rata-rata Chl-a laut lepas Sentinel-2 (wajar ~0,1–2 mg/m3):',
      annual.select('CHL').reduceRegion({reducer: ee.Reducer.mean(), geometry: cekLaut, scale: 60, bestEffort: true}).get('CHL'));
print('CEK – rata-rata chlor_a MODIS di kotak yang sama (pembanding):',
      modisMean.reduceRegion({reducer: ee.Reducer.mean(), geometry: cekLaut, scale: 4616, bestEffort: true}).get('CHL_MODIS'));

// 3b. Komposit musiman (pola monsun Indonesia)
var seasons = {
  'DJF_Barat'     : [12, 2],   // Desember-Februari (musim barat / hujan)
  'MAM_Peralihan1': [3, 5],
  'JJA_Timur'     : [6, 8],    // Juni-Agustus (musim timur / upwelling selatan Jawa)
  'SON_Peralihan2': [9, 11]
};
function seasonal(m1, m2) {
  var f = (m1 > m2)
    ? ee.Filter.or(ee.Filter.calendarRange(m1, 12, 'month'), ee.Filter.calendarRange(1, m2, 'month'))
    : ee.Filter.calendarRange(m1, m2, 'month');
  return toChl(wq.filter(f).median()).clip(AOI);
}
var seasonImgs = {};
Object.keys(seasons).forEach(function(k) {
  seasonImgs[k] = seasonal(seasons[k][0], seasons[k][1]);
});

// =============================== 4. VISUALISASI =======================================
var chlVis  = {min: 0, max: 10, palette: ['#08306b','#2171b5','#6baed6','#c7e9c0','#74c476','#fee391','#fe9929','#d7301f','#7f0000']};
var ndtiVis = {min: -0.2, max: 0.2, palette: ['#081d58','#41b6c4','#ffffcc','#a1662f']};

Map.addLayer(annual.select('CHL'),  chlVis,  'Chl-a tahunan ' + TAHUN + ' (mg/m3)');
Map.addLayer(annual.select('NDTI'), ndtiVis, 'NDTI (kekeruhan) tahunan', false);
Object.keys(seasonImgs).forEach(function(k) {
  Map.addLayer(seasonImgs[k].select('CHL'), chlVis, 'Chl-a ' + k, false);
});

var legend = ui.Panel({style: {position: 'bottom-left', padding: '8px'}});
legend.add(ui.Label('Klorofil-a (mg/m³)', {fontWeight: 'bold'}));
legend.add(ui.Thumbnail({
  image: ee.Image.pixelLonLat().select(0).multiply(10/100).visualize(chlVis),
  params: {bbox: '0,0,100,8', dimensions: '200x15'}
}));
legend.add(ui.Panel([ui.Label('0'), ui.Label('5', {margin: '0 0 0 70px'}), ui.Label('10+', {margin: '0 0 0 60px'})],
                    ui.Panel.Layout.flow('horizontal')));
Map.add(legend);

// =============================== 5. ANALISIS TEMPORAL =================================
var months = ee.List.sequence(1, 12);
var monthly = ee.FeatureCollection(months.map(function(m) {
  var col = wq.filter(ee.Filter.calendarRange(m, m, 'month'));
  // bulan tanpa citra bebas awan -> dilewati (nilai kosong) agar tidak error
  var stat = ee.Dictionary(ee.Algorithms.If(col.size().gt(0),
    toChl(col.median()).select(['CHL','NDTI']).reduceRegion({
      reducer: ee.Reducer.mean().combine(ee.Reducer.stdDev(), '', true),
      geometry: AOI, scale: 20, maxPixels: 1e10, bestEffort: true
    }),
    ee.Dictionary({})));
  return ee.Feature(null, stat).set('bulan', m).set('n_citra', col.size());
}));
print(ui.Chart.feature.byFeature(monthly, 'bulan', ['CHL_mean'])
  .setChartType('LineChart')
  .setOptions({title: 'Rata-rata Chl-a bulanan Sentinel-2 – ' + TAHUN,
               hAxis: {title: 'Bulan'}, vAxis: {title: 'Chl-a (mg/m³)'},
               pointSize: 5, colors: ['#1b7837']}));

var seasonStats = ee.FeatureCollection(Object.keys(seasonImgs).map(function(k) {
  var st = seasonImgs[k].select('CHL').reduceRegion({
    reducer: ee.Reducer.mean()
              .combine(ee.Reducer.median(), '', true)
              .combine(ee.Reducer.minMax(), '', true)
              .combine(ee.Reducer.stdDev(), '', true),
    geometry: AOI, scale: 20, maxPixels: 1e10, bestEffort: true
  });
  return ee.Feature(null, st).set('musim', k);
}));
print('Statistik Chl-a per musim:', seasonStats);

// =============================== 6. DATA PENDUKUNG ====================================
// 6a. Suhu permukaan laut harian NOAA OISST v2.1 (0.25°) -> rata-rata tahunan
var sstRaw = ee.ImageCollection('NOAA/CDR/OISST/V2_1')
            .filterDate(START, END).select('sst')
            .map(function(i){
              return i.multiply(0.01).resample('bilinear').copyProperties(i, ['system:time_start']);
            })
            .mean().rename('SST');
// piksel kosong (laguna) diisi rata-rata SST radius 30 km (tanpa focalMean -> aman dari batas kernel)
var sstFill = ee.Number(sstRaw.reduceRegion({
  reducer: ee.Reducer.mean(), geometry: AOI.buffer(30000), scale: 27830, bestEffort: true
}).get('SST'));
print('Rata-rata SST area kajian (°C):', sstFill);
var sst = sstRaw.unmask(sstFill).clip(AOI);
Map.addLayer(sst, {min: 27, max: 30, palette: ['blue','cyan','yellow','red']}, 'SST OISST rata-rata (°C)', false);

// 6b. Validasi INDEPENDEN (30% titik yang tidak ikut kalibrasi)
var pts = val.map(function(f) {
  var x = ee.Number(f.get('X'));
  return f.set({
    CHL:       ee.Number(10).pow(A_COEF.add(B_COEF.multiply(x))),
    CHL_MODIS: ee.Number(10).pow(ee.Number(f.get('logM')))
  });
});
pts.size().evaluate(function(n) {
  if (n >= 3) {
    print(ui.Chart.feature.byFeature(pts, 'CHL_MODIS', ['CHL'])
      .setChartType('ScatterChart')
      .setOptions({title: 'Validasi independen: Chl-a Sentinel-2 terkalibrasi vs MODIS-Aqua',
                   hAxis: {title: 'MODIS chlor_a (mg/m³)'}, vAxis: {title: 'Chl-a Sentinel-2 (mg/m³)'},
                   trendlines: {0: {showR2: true, visibleInLegend: true}}, pointSize: 4}));
  } else {
    print('Validasi: titik validasi kurang dari 3 (' + n + ') – grafik validasi dilewati, jelaskan di Keterbatasan.');
  }
});

// =============================== 7. ZONA KESESUAIAN (WEIGHTED OVERLAY) ===============
// Skor 1 (rendah) – 3 (tinggi). Bobot: Chl-a 0.50, NDTI 0.25, SST 0.25
var chl = annual.select('CHL');
var sChl = ee.Image(1)
  .where(chl.gte(0.25).and(chl.lt(1)), 2)
  .where(chl.gte(1).and(chl.lt(5)), 3)          // produktif optimal
  .where(chl.gte(5).and(chl.lt(10)), 2)         // sangat subur, waspada eutrofikasi
  .where(chl.gte(10), 1);                       // risiko blooming / hipoksia

var nd = annual.select('NDTI');
var sNdti = ee.Image(1).where(nd.lt(0.05), 2).where(nd.lt(-0.05), 3);

var sSst = ee.Image(1)
  .where(sst.gte(26).and(sst.lt(32)), 2)
  .where(sst.gte(28).and(sst.lte(31)), 3);

var score = sChl.multiply(0.5).add(sNdti.multiply(0.25)).add(sSst.multiply(0.25))
              .updateMask(chl.mask()).rename('SKOR');

// Kelas: 1 = Kurang sesuai (N), 2 = Sesuai (S2), 3 = Sangat sesuai (S1)
var zona = ee.Image(1).where(score.gte(1.75), 2).where(score.gte(2.5), 3)
             .updateMask(score.mask()).rename('ZONA').toByte().clip(AOI);
Map.addLayer(zona, {min: 1, max: 3, palette: ['#d73027','#fee08b','#1a9850']}, 'Zona kesesuaian (1=N,2=S2,3=S1)');

// Luas per kelas (ha)
var areaImg = ee.Image.pixelArea().divide(10000).addBands(zona);
var luas = areaImg.reduceRegion({
  reducer: ee.Reducer.sum().group({groupField: 1, groupName: 'kelas'}),
  geometry: AOI, scale: 20, maxPixels: 1e11, bestEffort: true
});
print('Luas zona kesesuaian (ha):', luas);
var luasFc = ee.FeatureCollection(ee.List(luas.get('groups')).map(function(g){
  g = ee.Dictionary(g);
  return ee.Feature(null, {kelas: g.get('kelas'), luas_ha: g.get('sum')});
}));

// =============================== 8. EKSPOR ============================================
function exp(img, name) {
  Export.image.toDrive({image: img.toFloat(), description: name, folder: FOLDER,
    fileNamePrefix: name, region: AOI, scale: 20, crs: CRS, maxPixels: 1e11,
    formatOptions: {cloudOptimized: true, noData: -9999}});
}
exp(annual.select('CHL').unmask(-9999),  'S2_CHL_Tahunan_' + TAHUN);
exp(annual.select('NDTI').unmask(-9999), 'S2_NDTI_Tahunan_' + TAHUN);
exp(zona.toFloat().unmask(-9999),                'Zona_Kesesuaian_' + TAHUN);
exp(sst,                   'SST_OISST_' + TAHUN);
Object.keys(seasonImgs).forEach(function(k) {
  exp(seasonImgs[k].select('CHL').unmask(-9999), 'S2_CHL_' + k + '_' + TAHUN);
});

Export.table.toDrive({collection: monthly,     description: 'CSV_ChlA_Bulanan',     folder: FOLDER, fileFormat: 'CSV'});
Export.table.toDrive({collection: seasonStats, description: 'CSV_ChlA_Musiman',     folder: FOLDER, fileFormat: 'CSV'});
Export.table.toDrive({collection: pts,         description: 'CSV_Validasi_S2_MODIS',folder: FOLDER, fileFormat: 'CSV'});
Export.table.toDrive({collection: luasFc,      description: 'CSV_Luas_Zona',        folder: FOLDER, fileFormat: 'CSV'});
Export.table.toDrive({collection: ee.FeatureCollection([ee.Feature(AOI, {nama: 'AOI'})]),
                      description: 'SHP_AOI', folder: FOLDER, fileFormat: 'SHP'});

print('Selesai. Buka tab Tasks lalu klik RUN pada semua task ekspor.');
