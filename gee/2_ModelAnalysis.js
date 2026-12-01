/**** Start of imports. If edited, may not auto-convert in the playground. ****/
var table = ee.FeatureCollection("projects/gisqueca/assets/Thailand_Phase12/sites_Thailand_Phase12"),
    table2 = ee.FeatureCollection("projects/gisqueca/assets/Thailand/GEDIQs_FHD_Samples_50k_final");
/***** End of imports. If edited, may not auto-convert in the playground. *****/
// ==============================================================================
// Script 2: Random Forest Model Analysis and FHD Extrapolation
// Description: Trains a Random Forest regressor using GEDI FHD sample points 
// and Google Satellite Embeddings. Validates the model (R2, RMSE), generates
// variable importance metrics, and exports an extrapolated wall-to-wall FHD map.
// ==============================================================================

// --- 1. DEFINE AREA OF INTEREST (AOI) AND SITES ---
var sites = table; // Ensure 'table' is imported in your GEE imports section
var AOI = sites.geometry().bounds().buffer(20000).bounds(); 

var styling = { 
  color: 'blue',  
  fillColor: '0000FF', 
  pointSize: 2,        
  pointShape: 'circle'  
}; 
Map.addLayer(sites.style(styling), {}, 'Study Sites');


// --- 2. LOAD PREDICTORS (EMBEDDINGS) ---
var embeddings = ee.ImageCollection("GOOGLE/SATELLITE_EMBEDDING/V1/ANNUAL")
  .filterBounds(AOI)
  .filterDate('2022-01-01', '2022-12-31')
  .mosaic()
  .clip(AOI);


// --- 3. CREATE LANDSCAPE MASKS ---
// Water Mask: JRC Global Surface Water (Occurrence > 10% for seasonal water bodies)
var waterMask = ee.Image("JRC/GSW1_4/GlobalSurfaceWater")
  .select('occurrence')
  .gt(10) 
  .unmask(0) // Treat missing data as dry land (0)
  .not();    // Invert: 1 for land, 0 for water

// Built-up Mask: ESA WorldCover (Class 50 = man-made structures)
var worldCover = ee.Image("ESA/WorldCover/v200/2021");
var builtUpMask = worldCover.eq(50)
  .unmask(0) 
  .not();    // Invert: 1 for natural, 0 for urban
 
// Ocean Mask: MOD44W global land boundary
var modis = ee.Image("MODIS/006/MOD44W/2015_01_01");
var isLand = modis.select('water_mask').eq(0);
var notOcean = modis.select('water_mask_QA').neq(7);
var oceanMask = isLand.and(notOcean);
  
// Combine Masks: Must be land AND not seasonal water AND not built-up
var landMask = oceanMask.and(waterMask).and(builtUpMask);


// --- 4. PREPARE TRAINING AND VALIDATION DATA ---
// Load the exported sample points asset
var fullAsset = ee.FeatureCollection(table2);

// Add a random column to shuffle the entire asset
var shuffledAsset = fullAsset.randomColumn('random_order');

// Extract a 20,000 point subset from the shuffled list
var trainingPoints = shuffledAsset.sort('random_order').limit(20000);

// Split into 80% Training and 20% Validation
var samplesWithRandom = trainingPoints.randomColumn('random', 42);
var trainingSet = samplesWithRandom.filter(ee.Filter.lt('random', 0.8));
var validationSet = samplesWithRandom.filter(ee.Filter.gte('random', 0.8));

print('Total Training Points:', trainingSet.size());
print('Total Validation Points:', validationSet.size());


// --- 5. TRAIN RANDOM FOREST REGRESSOR ---
var predictors = embeddings;

var trainedRegressor = ee.Classifier.smileRandomForest(250)
  .setOutputMode('REGRESSION')
  .train({
    features: trainingSet,
    classProperty: 'fhd_normal',
    inputProperties: predictors.bandNames()
  });


// --- 6. ACCURACY ASSESSMENT (R2 & RMSE) ---
var validated = validationSet.classify(trainedRegressor, 'predicted_fhd');

// Calculate Pearson's Correlation (R) and R-Squared (R2)
var stats = validated.reduceColumns({
  reducer: ee.Reducer.pearsonsCorrelation(),
  selectors: ['fhd_normal', 'predicted_fhd'],
});

var rValue = ee.Number(stats.get('correlation'));
var r2Value = rValue.multiply(rValue);

print('Accuracy Assessment (R):', rValue);
print('Accuracy Assessment (R2):', r2Value);

// Calculate Root Mean Square Error (RMSE)
var errorValues = validated.aggregate_array('fhd_normal')
  .zip(validated.aggregate_array('predicted_fhd'))
  .map(function(pair) {
    var diff = ee.Number(ee.List(pair).get(0)).subtract(ee.List(pair).get(1));
    return diff.pow(2);
  });

var rmse = ee.Number(errorValues.reduce(ee.Reducer.mean())).sqrt();
print('RMSE:', rmse);


// --- 7. EXPORT VALIDATION METRICS ---
// Export raw validation pairs for external scientific plotting
Export.table.toDrive({
  collection: validated,
  description: 'FHD_Validation_Raw_Data',
  selectors: ['fhd_normal', 'predicted_fhd'],
  fileFormat: 'CSV'
});

// Create a single feature containing summary accuracy metrics
var accuracyStats = ee.Feature(null, {
  'Pearson_R': rValue,
  'R_Squared': r2Value,
  'RMSE': rmse,
  'Training_Points': trainingSet.size(),
  'Validation_Points': validationSet.size()
});

Export.table.toDrive({
  collection: ee.FeatureCollection([accuracyStats]),
  description: 'GEDI_FHD_Accuracy_Metrics',
  folder: 'GEE_GEDI_Project',
  fileFormat: 'CSV'
});


// --- 8. GENERATE AND EXPORT EXTRAPOLATED FHD MAP ---
var extrapolatedFHD = predictors.classify(trainedRegressor,'predicted_fhd')
    .updateMask(landMask)
    .clip(AOI);
    
var visParams = {
  min: 0,
  max: 3, 
  palette: ['#f7fcf5', '#e5f5e0', '#c7e9c0', '#a1d99b', '#74c476', '#41ab5d', '#238b45', '#006d2c', '#00441b']
};

Map.addLayer(extrapolatedFHD, visParams, 'Extrapolated FHD Map');
Map.centerObject(AOI, 11);

Export.image.toDrive({
  image: extrapolatedFHD,
  description: 'Extrapolated_FHD_Map',
  folder: 'GEE_GEDI_Project',
  fileNamePrefix: 'FHD_Extrapolation_2022',
  region: AOI,             
  scale: 10,               // Export at 10m resolution matching embeddings
  maxPixels: 1e13,         // Increased limit to prevent size errors
  fileFormat: 'GeoTIFF',
  formatOptions: {
    cloudOptimized: true
  }
});


// --- 9. VARIABLE IMPORTANCE ---
var importance = trainedRegressor.explain();
var variableImportance = ee.Dictionary(importance.get('importance'));

// Sort the bands by importance (Descending)
var sortedKeys = variableImportance.keys().sort(variableImportance.values()).reverse();

// Reformat for Charting
var sortedImportanceFc = ee.FeatureCollection(sortedKeys.map(function(bandName) {
  return ee.Feature(null, {
    'Band': bandName,
    'Importance': variableImportance.get(bandName)
  });
}));

var chart = ui.Chart.feature.byFeature(sortedImportanceFc, 'Band', 'Importance')
  .setChartType('ColumnChart')
  .setOptions({
    title: 'Random Forest Variable Importance',
    hAxis: {title: 'Predictor Bands'},
    vAxis: {title: 'Importance Score'},
    legend: {position: 'none'}
  });

print(chart);
print('Top 5 Most Important Bands:', sortedKeys.slice(0, 5));


// --- 10. BIAS CHECK: MAP VS. TRAINING POINTS ---
// Take a representative sample of training points
var trainingSample = trainingSet.limit(2000).map(function(f) {
  return f.set('source', 'GEDI Training').set('fhd_value', f.get('fhd_normal'));
});

// Take a sample of the extrapolated map (Coarse scale for speed)
var mapSamples = extrapolatedFHD.sample({
  region: AOI,
  scale: 500, 
  numPixels: 2000,
  geometries: false, 
  dropNulls: true 
}).limit(trainingSample.size()).map(function(f) {
  return f.set('source', 'Map Prediction').set('fhd_value', f.get('predicted_fhd'));
});

var comparisonCol = trainingSample.merge(mapSamples);

// Create Absolute Comparison Histogram
var biasChart = ui.Chart.feature.groups({
  features: comparisonCol,
  xProperty: 'fhd_value',
  yProperty: 'fhd_value',
  seriesProperty: 'source'
}).setChartType('Histogram')
  .setOptions({
    title: 'Model Bias Check: GEDI Points vs. Extrapolated Map',
    hAxis: {title: 'Foliage Height Diversity (FHD)', viewWindow: {min: 0, max: 4}},
    vAxis: {title: 'Frequency'},
    series: {
      0: {color: 'red'},   // GEDI Training
      1: {color: 'green'}  // Map Prediction
    },
    histogram: { bucketSize: 0.05 }
  });
print(biasChart);

// Create Relative Comparison Histogram
var biasChartR = ui.Chart.feature.groups({
  features: comparisonCol,
  xProperty: 'fhd_value',
  yProperty: 'fhd_value',
  seriesProperty: 'source'
}).setChartType('Histogram')
  .setOptions({
    title: 'Model Bias Check: Normalized Distribution',
    hAxis: {title: 'Foliage Height Diversity (FHD)', viewWindow: {min: 0, max: 4}},
    vAxis: {title: 'Relative Frequency'},
    series: {
      0: {color: 'red', labelInLegend: 'GEDI (truth)'},
      1: {color: 'green', labelInLegend: 'Map (predicted)'}
    },
    histogram: { bucketSize: 0.05, lastBucketPercentile: 5 }
  });
print(biasChartR);
