/**** Start of imports. If edited, may not auto-convert in the playground. ****/
var table = ee.FeatureCollection("projects/gisqueca/assets/Thailand_Phase12/sites_Thailand_Phase12");
/***** End of imports. If edited, may not auto-convert in the playground. *****/
// ==============================================================================
// Script 1: Data Generator for GEDI FHD & Satellite Embeddings
// Description: Generates sample points extracting GEDI Foliage Height Diversity
// (FHD) and Google Satellite Embeddings (AlphaEarth) to be used in ModelAnalysis.
// Applies rigorous filtering for GEDI quality and landscape masks (water/urban).
// ==============================================================================

// --- 1. DEFINE AREA OF INTEREST (AOI) AND SITES ---
var sites = table; // Ensure 'table' is imported in your GEE imports section
var AOI = sites.geometry().bounds().buffer(20000).bounds(); 

Map.centerObject(AOI, 11);

// Display AOI boundary (Transparent with black lines)
var aoiOutline = ee.Image().paint({
  featureCollection: ee.FeatureCollection([ee.Feature(AOI)]),
  color: 1,
  width: 2
});
Map.addLayer(aoiOutline, {palette: ['000000']}, 'AOI Boundary');

// Display Study Sites
var styling = { 
  color: 'blue',  
  fillColor: '0000FF', 
  pointSize: 2,        
  pointShape: 'circle'  
}; 
Map.addLayer(sites.style(styling), {}, 'Study Sites');


// --- 2. LOAD SATELLITE EMBEDDINGS (PREDICTORS) ---
// Google's Satellite Embedding V1 (AlphaEarth) is a 64-band annual dataset.
// Year 2022 is used to ensure modern overlap and capture peak GEDI coverage 
// prior to the instrument's hibernation in early 2023.
var region = Map.getBounds(true);
var embeddings = ee.ImageCollection("GOOGLE/SATELLITE_EMBEDDING/V1/ANNUAL")
  .filterBounds(AOI)
  .filterDate('2022-01-01', '2022-12-31')
  .mosaic() // Mosaic preserves original projection better than median
  .clip(AOI);


// --- 3. LOAD GEDI FHD DATA (LABELS) WITH QUALITY FILTERS ---
// Filters for high-quality Level 2B observations, high beam sensitivity, and nighttime data.
var gedi = ee.ImageCollection("LARSE/GEDI/GEDI02_B_002_MONTHLY")
  .filterBounds(AOI)
  .filterDate('2022-01-01','2022-12-31') // Temporal alignment with embeddings
  .map(function(image) {
    // Quality Flags: l2b_quality_flag == 1 (usable) AND degrade_flag == 0 (not degraded)
    var qualityMask = image.select('l2b_quality_flag').eq(1)
        .and(image.select('degrade_flag').eq(0));
        
    // Beam Sensitivity: Keep pulses with sufficient energy to penetrate dense canopy
    var sensitivityMask = image.select('sensitivity').gt(0.9);
    
    // Solar Elevation: Keep only nighttime footprints to reduce solar background noise
    var solarMask = image.select('solar_elevation').lt(0);
    
    // Combine masks for computational efficiency
    var finalMask = qualityMask.and(sensitivityMask).and(solarMask);
    return image.updateMask(finalMask);
  })
  .select('fhd_normal') // Select Foliage Height Diversity metric
  .median() // Median is more robust to outliers (e.g., clouds, sensor errors) than mean
  .clip(AOI); 

// Calculate and print the number of valid GEDI pixels available in the AOI
var gediCount = gedi.select('fhd_normal').reduceRegion({
  reducer: ee.Reducer.count(),
  geometry: AOI,
  scale: 10,
  maxPixels: 1e9
});
print('Number of high-quality GEDI pixels in AOI:', gediCount.get('fhd_normal'));

// Display filtered GEDI footprints (Magenta for high contrast)
var gediPointsVis = {
  min: 0, 
  max: 4, 
  palette: ['#FF00FF'] 
};
Map.addLayer(gedi.select('fhd_normal'), gediPointsVis, 'Filtered GEDI Footprints');


// --- 4. PREPARE PREDICTORS AND LANDSCAPE MASKS ---
var allPredictors = embeddings;

// Water Mask: JRC Global Surface Water (occurrence > 10% captures seasonal water)
var waterMask = ee.Image("JRC/GSW1_4/GlobalSurfaceWater")
  .select('occurrence')
  .gt(10) 
  .unmask(0) // Treat areas without data as dry land (0)
  .not();    // Invert: 1 for land, 0 for water

// Built-up Mask: ESA WorldCover (Class 50 = buildings, roads, man-made structures)
var worldCover = ee.Image("ESA/WorldCover/v200/2021");
var builtUpMask = worldCover.eq(50)
  .unmask(0) // Treat missing data as natural (0)
  .not();    // Invert: 1 for natural, 0 for urban

// Ocean Mask: MOD44W global land boundary (0 = Land)
var modis = ee.Image("MODIS/006/MOD44W/2015_01_01");
var isLand = modis.select('water_mask').eq(0);
var notOcean = modis.select('water_mask_QA').neq(7);
var oceanMask = isLand.and(notOcean);
  
// Combine Masks: Must be land, AND not seasonal water, AND not built-up
var landMask = oceanMask.and(waterMask).and(builtUpMask);
var predictionImage_Masked = allPredictors.addBands(gedi).updateMask(landMask);


// --- 5. SAMPLING ---
// Create a binary mask of valid GEDI footprints to guide the stratified sampler
var gediMask = gedi.select('fhd_normal').mask().rename('gedi_presence').toInt();

var trainingPoints = predictionImage_Masked.addBands(gediMask).stratifiedSample({
  numPoints: 50000, 
  classBand: 'gedi_presence',
  seed: 42,
  region: AOI,
  scale: 10, 
  geometries: true,
  dropNulls: true,
  tileScale: 16
}).filter(ee.Filter.notNull(['fhd_normal'])); // Ensure target label is present


// --- 6. EXPORT ---

// Export 1: Combined Predictors and Labels to GEE Asset
Export.table.toAsset({
  collection: trainingPoints,
  description: 'Export_GEDI_Nighttime_Samples',
  assetId: 'GEDI_FHD_Samples_Nighttime' 
});

// Export 2: Combined Predictors and Labels to Google Drive (CSV)
Export.table.toDrive({
  collection: trainingPoints,
  description: 'Export_GEDI_Nighttime_Samples_Drive',
  folder: 'GEE_GEDI_Project', 
  fileFormat: 'CSV'     
});

// Export 3: Initial Filtered GEDI Points ONLY (No predictors) to Drive
var initialGediPoints = gedi.select('fhd_normal').sampleRegions({
  collection: ee.FeatureCollection([ee.Feature(AOI)]),
  scale: 10,
  geometries: true, // Retains lat/lon coordinates of the beams
  tileScale: 16
});

Export.table.toDrive({
  collection: initialGediPoints,
  description: 'Export_Initial_Filtered_GEDI_Points',
  folder: 'GEE_GEDI_Project',
  fileFormat: 'CSV'
});