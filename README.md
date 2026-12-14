# The Biodiversity Outcomes Index (BOI)

Code and data accompanying:

> Ahumada, J. A., Andrade Núñez, M. J., Bicudo, T., Lizcano, D., Ribeiro Jr, J., Commons, M. B., Tongkaemkaew, U., Smith, L., Luther, D. & Campos-Cerqueira, M. (2026). The Biodiversity Outcomes Index: combining complementary dimensions of biodiversity into one interpretable, decomposable metric. *EcoEvoRxiv*, preprint.  [DOI](https://ecoevorxiv.org/repository/view/16634/)

The BOI combines several dimensions of biodiversity into one number. Each
dimension is expressed as a ratio to a reference (an earlier survey, a
comparison group or a counterfactual), so a value above 1 is an increase and a
value below 1 a decrease. The dimensions are combined with a weighted geometric
mean, and the composite can be taken apart again into dimensions, species and
traits.

## Read the tutorials online

- [Step by step: a simulated example](https://wildmon-ai.github.io/biodiversity-outcomes-index/analysis/01_simulation_tutorial.html)
- [With field data: the Thailand case study](https://wildmon-ai.github.io/biodiversity-outcomes-index/analysis/02_thailand_case_study.html)

## Contents

| Path | What it is |
|---|---|
| `analysis/01_simulation_tutorial.qmd` | Step-by-step tutorial on simulated data: occupancy models with `unmarked`, functional and structural diversity, the BOI, a site bootstrap and disaggregation (Figure 2 of the paper). |
| `analysis/02_thailand_case_study.qmd` | The Thailand case study (Figures 3–5 and Table 1). Driven by a short **Inputs** section, so it can be run on other data. |
| `gee/` | Google Earth Engine scripts that build the foliage height diversity map from GEDI and AlphaEarth embeddings (structural dimension; see `gee/README.md`). |
| `R/boi_functions.R` | General functions used by the case-study notebook: reading and checking inputs, the index for each dimension type, uncertainty, log shares, group contrasts and figures. |
| `data/thailand/` | Small input files for the case study (see `data/README.md`). |
| `scripts/` | `install_packages.R` and `download_data.R` (posterior draws from Zenodo). |
| `docs/` | Rendered, self-contained pages of both notebooks, published with GitHub Pages. |

## Running the analysis

Requires R (4.4 or later) and [Quarto](https://quarto.org). From the repository
root:

```r
source("scripts/install_packages.R")
source("scripts/download_data.R")   # optional: posterior draws, 211 MB
```

Then render the notebooks, for example from a terminal:

```sh
quarto render analysis/01_simulation_tutorial.qmd
quarto render analysis/02_thailand_case_study.qmd
```

Paths in the notebooks are relative to the repository root. Figures, tables and
cached results are written to `outputs/`, and the rendered pages to `docs/`,
which is published with GitHub Pages. The simulation refits several
thousand occupancy models in its bootstrap and takes a while on the first run;
later runs load the cached results.

Without the posterior draws, the case-study notebook still runs and uses a site
bootstrap for all uncertainty intervals. The TD and FD intervals are then
narrower than those in the paper, because resampling sites does not carry the
uncertainty of the occupancy model; download the draws to reproduce the paper.

## Using your own data

Edit the **Inputs** section of `analysis/02_thailand_case_study.qmd`. Each
dimension is a short entry giving its type and its file:

- `species`: a sites × species table of occupancy, density or abundance;
- `functional`: the same kind of table plus a species × traits table;
- `variables`: one or more site-level variables, such as foliage height
  diversity, canopy height or tree density.

Any number of dimensions can be combined, with equal or custom weights. Group
labels (management classes, survey periods, treatments) are read from a single
`sites.csv`, and every input file is checked against it. The end of the
notebook has worked examples.

## Data availability

The input data, including the posterior draws of occupancy, are archived on
Zenodo (https://doi.org/10.5281/zenodo.24727125). Site coordinates are withheld to protect the locations of
the participating farms.

## License

Code: MIT (`LICENSE`). Text, figures and data: CC BY 4.0
(`LICENSE-text-data-figures.md`).
