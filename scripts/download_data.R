# Downloads the posterior draws of occupancy (211 MB) from Zenodo.
# Run from the repository root:  Rscript scripts/download_data.R
#
# The small input files are already in data/thailand/. Without the posterior
# draws the case-study notebook still runs, using a site bootstrap for all
# uncertainty intervals.

zenodo_record <- "ZENODO_RECORD_ID"   # replace with the record number once the data are published
dest <- "data/thailand/occupancy_draws.rds"

if (zenodo_record == "ZENODO_RECORD_ID") stop("The Zenodo record number has not been set yet.")
if (file.exists(dest)) {
  message("Already downloaded: ", dest)
} else {
  url <- sprintf("https://zenodo.org/records/%s/files/occupancy_draws.rds?download=1", zenodo_record)
  options(timeout = 3600)
  download.file(url, dest, mode = "wb")
  message("Saved to ", dest)
}
