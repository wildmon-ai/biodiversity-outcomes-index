# Installs the R packages used by the two notebooks.
pkgs <- c("dplyr", "tidyr", "readr", "tibble", "purrr", "stringr", "ggplot2",
          "patchwork", "ggrepel", "digest", "knitr", "rmarkdown", "kableExtra",
          "fundiversity", "unmarked")
missing <- setdiff(pkgs, rownames(installed.packages()))
if (length(missing) > 0) install.packages(missing, repos = "https://cloud.r-project.org")
cat("All packages installed.\n")
