# Google Earth Engine scripts: structural diversity (FHD)

These two scripts produce the foliage height diversity (FHD) map used for the
structural dimension of the Thailand case study. They run in the
[Google Earth Engine Code Editor](https://code.earthengine.google.com).

| Script | What it does |
|---|---|
| `1_DataGenerator.js` | Filters GEDI L2B FHD footprints for 2022 (quality flag = 1, not degraded, beam sensitivity > 0.9, night-time only), takes the annual median, masks water (JRC Global Surface Water, occurrence > 10%), ocean (MODIS MOD44W) and built-up areas (ESA WorldCover 2021, class 50), and draws up to 50,000 sample points pairing GEDI FHD with the 64 bands of the 2022 AlphaEarth Foundations satellite embeddings. Exports the points to an Earth Engine asset and to Google Drive. |
| `2_ModelAnalysis.js` | Takes a 20,000-point subset of those samples, splits it 80/20 into training and validation sets, trains a random forest regressor (250 trees), reports Pearson r, R² and RMSE on the validation set, and exports the 10 m FHD map, the validation pairs, the accuracy metrics and the variable importance. |

## Running them

Copy each script into a new file in the Code Editor and run `1_DataGenerator.js`
first. Both scripts read two Earth Engine assets at the top (the "imports"
lines):

- the study sites (`sites_Thailand_Phase12`), used only to define the area of
  interest as the sites' bounding box plus 20 km. **This asset is not public**,
  because site locations are withheld to protect the participating farms. To
  run the scripts elsewhere, replace it with your own sites or an area of
  interest.
- the exported sample points (`GEDIQs_FHD_Samples_50k_final`), which is the
  output of `1_DataGenerator.js`. Point script 2 at your own export.

All other inputs (GEDI, AlphaEarth embeddings, JRC, MODIS, ESA WorldCover) are
public Earth Engine datasets.

## From the map to the site values

The site-level FHD statistics used in the analysis (`data/thailand/` and the
Zenodo package) were extracted from the exported map within a 200 m buffer
around each recorder. That step is not part of these scripts and cannot be
reproduced without the site locations.

## License

MIT, as for the rest of the code in this repository.
