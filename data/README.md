# Data: Thailand case study

Inputs to `analysis/02_thailand_case_study.qmd`. The same files, together with
the posterior draws of occupancy, are archived on Zenodo (DOI pending).

Site coordinates are not included, to protect the locations of the
smallholder farms where recorders were deployed.

| File | Contents |
|---|---|
| `sites.csv` | One row per recording site (77). `site_name`; `group`: management class (Monoculture, Early stage, Advanced stage, Forest); `region`: site group code. |
| `occupancy_mean.csv` | Posterior mean occupancy from the spatial multi-species occupancy model: one row per site, one column per species (128 species). |
| `occupancy_draws.rds` | Not in this repository (211 MB): 3,000 posterior draws of occupancy, an R array of draws × species × sites. Download with `scripts/download_data.R`. |
| `traits_birds.csv` | Wing length (mm) and body mass (g) for the 114 bird species, from AVONET (BirdLife taxonomy; Tobias et al. 2022). `avonet_name` gives the AVONET name where it differs from the name in the occupancy data. |
| `trait_name_matches.csv` | The 9 species whose AVONET (BirdLife) name differs from the name in the occupancy data. |
| `structure_FHD.csv` | Foliage height diversity within 200 m of each site, from GEDI lidar extrapolated with a random forest on AlphaEarth embeddings: `FHD_mean` (Shannon entropy) and `FHD_std`. |
