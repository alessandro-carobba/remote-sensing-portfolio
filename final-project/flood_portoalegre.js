// ============================================================
// Final Project : Sentinel-1 flood damage assessment
// Porto Alegre and the Jacui delta, 11 May 2024
// Alessandro Carobba  115012050
// ============================================================

// ---- 1. Study window ---------------------------------------
var aoi   = ee.Geometry.Rectangle([-51.80, -30.25, -50.90, -29.72]);
var SCALE = 20;                                    // analysis scale (m)
Map.centerObject(aoi, 10);

// ---- 2. Sentinel-1 GRD, one orbit only ---------------------
var s1 = ee.ImageCollection('COPERNICUS/S1_GRD_FLOAT')
  .filterBounds(aoi)
  .filter(ee.Filter.eq('instrumentMode', 'IW'))
  .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VV'))
  .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VH'))
  .filter(ee.Filter.eq('relativeOrbitNumber_start', 24))
  .filter(ee.Filter.eq('orbitProperties_pass', 'DESCENDING'));

var before = s1.filterDate('2023-11-24', '2023-11-26').mosaic().clip(aoi);
var after  = s1.filterDate('2024-05-10', '2024-05-12').mosaic().clip(aoi);

// ---- 3. Speckle filter on linear power, then dB ------------
var KERNEL = ee.Kernel.square({radius: 2, units: 'pixels'});     // 5x5

function despeckle(img) {
  return img.select(['VV', 'VH'])
    .reduceNeighborhood({reducer: ee.Reducer.mean(), kernel: KERNEL})
    .rename(['VV', 'VH']);
}
function toDB(img) { return img.log10().multiply(10); }

var beforeDB = toDB(despeckle(before));
var afterDB  = toDB(despeckle(after));

// ---- 4. Change in backscatter ------------------------------
var dVV = afterDB.select('VV').subtract(beforeDB.select('VV')).rename('dVV');
var dVH = afterDB.select('VH').subtract(beforeDB.select('VH')).rename('dVH');

// ---- 5. Water cut on 11 May, found by Otsu -----------------
function otsu(histogram) {
  var counts = ee.Array(ee.Dictionary(histogram).get('histogram'));
  var means  = ee.Array(ee.Dictionary(histogram).get('bucketMeans'));
  var size   = means.length().get([0]);
  var total  = counts.reduce(ee.Reducer.sum(), [0]).get([0]);
  var sum    = means.multiply(counts).reduce(ee.Reducer.sum(), [0]).get([0]);
  var mean   = sum.divide(total);
  var bss = ee.List.sequence(1, size).map(function (i) {
    var aCounts = counts.slice(0, 0, i);
    var aCount  = aCounts.reduce(ee.Reducer.sum(), [0]).get([0]);
    var aMean   = means.slice(0, 0, i).multiply(aCounts)
                       .reduce(ee.Reducer.sum(), [0]).get([0]).divide(aCount);
    var bCount  = total.subtract(aCount);
    var bMean   = sum.subtract(aCount.multiply(aMean)).divide(bCount);
    return aCount.multiply(aMean.subtract(mean).pow(2))
           .add(bCount.multiply(bMean.subtract(mean).pow(2)));
  });
  return means.sort(ee.Array(bss)).get([-1]);
}
function waterCut(band) {
  var h = afterDB.select(band).reduceRegion({
    reducer: ee.Reducer.histogram(255, 0.2),
    geometry: aoi, scale: 100, maxPixels: 1e10
  }).get(band);
  return ee.Number(otsu(h));
}
var cutVV = waterCut('VV');
var cutVH = waterCut('VH');
var DROP  = -3;                                    // dB, half of the power

print('--- OTSU WATER THRESHOLDS (dB) ---');
print('VV :', cutVV);
print('VH :', cutVH);

// ---- 6. New open water -------------------------------------
// Permanent water: JRC, water in 50 % of the record or more
var permanent = ee.Image('JRC/GSW1_4/GlobalSurfaceWater')
  .select('occurrence').gte(50).unmask(0).clip(aoi);

// 3x3 opening, removes isolated pixels
function opening(mask) {
  return mask.focal_min({radius: 1, kernelType: 'square', units: 'pixels'})
             .focal_max({radius: 1, kernelType: 'square', units: 'pixels'});
}
var floodVV = opening(afterDB.select('VV').lt(cutVV)
  .and(dVV.lt(DROP)).and(permanent.not())).rename('flood');
var floodVH = opening(afterDB.select('VH').lt(cutVH)
  .and(dVH.lt(DROP)).and(permanent.not())).rename('flood');

// ---- 7. Area : A = N x A_pixel -----------------------------
function areaKm2(mask, scale) {
  return ee.Image.pixelArea().updateMask(mask).reduceRegion({
    reducer: ee.Reducer.sum(), geometry: aoi, scale: scale, maxPixels: 1e10
  }).getNumber('area').divide(1e6);
}
print('--- AREAS (km2) ---');
print('New open water VV :', areaKm2(floodVV, SCALE));
print('New open water VH :', areaKm2(floodVH, SCALE));

// ---- 8. InSAR results from ASF HyP3, 11 May to 4 June ------
var P   = 'projects/project-6fa83398-c3da-44bf-81a/assets/';
var coh = ee.Image(P + 'insar_coherence_aoi');
coh = coh.updateMask(coh.gt(0));
var pha = ee.Image(P + 'insar_wrapped_phase_aoi').updateMask(coh.mask());

function meanCoherence(mask) {
  return coh.updateMask(mask).reduceRegion({
    reducer: ee.Reducer.mean(), geometry: aoi, scale: 40, maxPixels: 1e10
  });
}
print('--- COHERENCE ---');
print('Mean coherence inside flood VV:',  meanCoherence(floodVV));
print('Mean coherence outside flood VV:', meanCoherence(floodVV.not().and(permanent.not())));

// low coherence where VV sees no flood and there is no permanent water
var cohOnly = coh.lt(0.25).and(floodVV.not()).and(permanent.not());
print('Coherence only (km2):', areaKm2(cohOnly, 40));

// ---- 9. Map layers -----------------------------------------
var VVvis = {min: -22, max: -3};
var VHvis = {min: -28, max: -10};
var dVis  = {min: -8, max: 8, palette: ['#67001f', '#d6604d', '#f7f7f7', '#4393c3', '#053061']};

function falseColour(img) {                        // R = VV, G = VH, B = VV/VH
  return img.addBands(img.select('VV').subtract(img.select('VH')).rename('ratio'));
}
var fcVis = {bands: ['VV', 'VH', 'ratio'], min: [-22, -28, 2], max: [-3, -10, 14]};

Map.addLayer(beforeDB.select('VV'), VVvis, 'VV before', false);
Map.addLayer(afterDB.select('VV'),  VVvis, 'VV after', false);
Map.addLayer(beforeDB.select('VH'), VHvis, 'VH before', false);
Map.addLayer(afterDB.select('VH'),  VHvis, 'VH after', false);
Map.addLayer(falseColour(beforeDB), fcVis, 'False colour before', false);
Map.addLayer(falseColour(afterDB),  fcVis, 'False colour after', false);
Map.addLayer(dVV, dVis, 'Change in VV (dB)', false);
Map.addLayer(dVH, dVis, 'Change in VH (dB)', false);
Map.addLayer(coh, {min: 0, max: 1}, 'Coherence', false);
Map.addLayer(pha, {min: -3.1416, max: 3.1416,
  palette: ['#ff0000', '#ffff00', '#00ff00', '#00ffff', '#0000ff', '#ff00ff', '#ff0000']},
  'Wrapped phase', false);
Map.addLayer(cohOnly.selfMask(), {palette: ['#E8A33D']}, 'Coherence only', false);
Map.addLayer(floodVH.selfMask(), {palette: ['#3D7A96']}, 'Flood VH', false);
Map.addLayer(floodVV.selfMask(), {palette: ['#C94A3A']}, 'Flood VV', true);

// ---- 10. Export --------------------------------------------
Export.image.toDrive({
  image: floodVV.byte(), description: 'floodVV_20240511',
  folder: 'GEE_final', region: aoi, scale: SCALE,
  crs: 'EPSG:32722', maxPixels: 1e10
});
Export.image.toDrive({
  image: floodVH.byte(), description: 'floodVH_20240511',
  folder: 'GEE_final', region: aoi, scale: SCALE,
  crs: 'EPSG:32722', maxPixels: 1e10
});
