# Biodiversity Outcomes Index (BOI): general functions
#
# Accompanying code to: Ahumada, J. A. et al. (2026). The Biodiversity Outcomes
# Index: a decomposable composite of complementary biodiversity indicators for
# monitoring conservation outcomes. EcoEvoRxiv, preprint (DOI pending).
# License: MIT.
#
# Each dimension of the BOI is described by a small list (see the case-study
# notebook). Three dimension types are supported:
#
#   "species"    Geometric mean, across species, of each species' group mean
#                divided by its mean in the reference group. The values can be
#                occupancy, density or abundance.
#   "functional" Functional divergence (FDiv) of the group-level community,
#                with species weighted by occupancy, density or abundance,
#                divided by FDiv in the reference group.
#   "variables"  One or more site-level variables (e.g. foliage height
#                diversity, canopy height, tree density). Each variable's group
#                mean is divided by the reference group's mean, and the ratios
#                are combined with a weighted geometric mean.
#
# The BOI is the weighted geometric mean of the dimension indices.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(fundiversity)
  library(digest)
})

# ---- Reading and checking inputs ---------------------------------------------

# Site names are matched ignoring the difference between spaces and underscores.
clean_site <- function(x) gsub("[[:space:]_]+", "_", trimws(as.character(x)))

read_sites <- function(path, site_col = "site_name", group_col = "group") {
  s <- read_csv(path, show_col_types = FALSE)
  for (col in c(site_col, group_col)) {
    if (!col %in% names(s)) stop("Column '", col, "' not found in ", path)
  }
  out <- tibble(site_name = as.character(s[[site_col]]),
                site      = clean_site(s[[site_col]]),
                group     = as.character(s[[group_col]]))
  if (anyDuplicated(out$site)) {
    stop("Duplicated site names in ", path, ": ",
         paste(unique(out$site_name[duplicated(out$site)]), collapse = ", "))
  }
  if (any(is.na(out$group))) stop("Some sites have no group in ", path)
  out
}

# Reads a sites-by-columns table and returns a numeric matrix with one row per
# site, in the order of `sites`. Only numeric columns are kept, so any group or
# label columns in the file are ignored: group labels come from the sites file.
read_site_table <- function(path, sites, site_col = "site_name", columns = NULL) {
  d <- read_csv(path, show_col_types = FALSE)
  if (!site_col %in% names(d)) stop("Column '", site_col, "' not found in ", path)
  key <- clean_site(d[[site_col]])
  if (anyDuplicated(key)) stop("Duplicated site names in ", path)
  missing <- sites$site_name[!sites$site %in% key]
  if (length(missing) > 0) {
    stop(length(missing), " site(s) from the sites file are missing in ", path, ": ",
         paste(head(missing, 10), collapse = ", "))
  }
  extra <- setdiff(key, sites$site)
  if (length(extra) > 0) {
    message(length(extra), " site(s) in ", basename(path),
            " are not in the sites file and are ignored.")
  }
  if (is.null(columns)) {
    columns <- setdiff(names(d)[vapply(d, is.numeric, logical(1))], site_col)
  } else {
    absent <- setdiff(columns, names(d))
    if (length(absent) > 0) stop("Columns not found in ", path, ": ", paste(absent, collapse = ", "))
  }
  m <- as.matrix(d[match(sites$site, key), columns, drop = FALSE])
  storage.mode(m) <- "double"
  rownames(m) <- sites$site
  if (anyNA(m)) stop("Missing values in ", path)
  if (any(m < 0)) stop("Negative values in ", path)
  m
}

# Posterior draws: an array of draws x species x sites, with species and site
# names as dimnames. Returned in the species and site order requested.
read_draws <- function(path, sites, species) {
  a <- readRDS(path)
  if (length(dim(a)) != 3) stop(path, " should be an array of draws x species x sites")
  dn <- dimnames(a)
  draw_sites <- clean_site(dn[[3]])
  missing_sites <- sites$site_name[!sites$site %in% draw_sites]
  if (length(missing_sites) > 0) stop("Sites missing from ", path, ": ", paste(head(missing_sites, 10), collapse = ", "))
  missing_sp <- setdiff(species, dn[[2]])
  if (length(missing_sp) > 0) stop("Species missing from ", path, ": ", paste(head(missing_sp, 10), collapse = ", "))
  a[, species, match(sites$site, draw_sites), drop = FALSE]
}

read_traits <- function(spec, species) {
  t <- read_csv(spec$file, show_col_types = FALSE)
  sp_col <- if (is.null(spec$species_col)) "species" else spec$species_col
  absent <- setdiff(c(sp_col, spec$columns), names(t))
  if (length(absent) > 0) stop("Columns not found in ", spec$file, ": ", paste(absent, collapse = ", "))
  t <- t[t[[sp_col]] %in% species, c(sp_col, spec$columns)]
  if (anyDuplicated(t[[sp_col]])) stop("Duplicated species in ", spec$file)
  raw <- as.data.frame(t[, spec$columns])
  rownames(raw) <- t[[sp_col]]
  raw[raw <= 0] <- NA
  raw <- raw[stats::complete.cases(raw), , drop = FALSE]
  vals <- if (isTRUE(spec$log)) log(raw) else raw
  scaled <- as.data.frame(scale(vals))   # mean 0, sd 1: traits weigh equally
  rownames(scaled) <- rownames(raw)
  list(scaled = scaled, raw = raw, species = rownames(raw),
       excluded = setdiff(species, rownames(raw)))
}

# Loads everything one dimension needs.
load_dimension <- function(dim, sites) {
  type <- dim$type
  if (!type %in% c("species", "functional", "variables")) stop("Unknown dimension type: ", type)
  out <- dim
  if (type == "variables") {
    cols <- unique(unlist(lapply(dim$variables, function(v) c(v$column, v$se_column))))
    out$data <- read_site_table(dim$file, sites, columns = cols)
  } else {
    out$data <- read_site_table(dim$file, sites)
  }
  if (type == "functional") {
    out$traits <- read_traits(dim$traits, colnames(out$data))
    out$data <- out$data[, out$traits$species, drop = FALSE]
  }
  if (!is.null(dim$draws)) {
    if (type == "variables") stop("Posterior draws are only supported for species and functional dimensions.")
    out$draw_array <- read_draws(dim$draws, sites, colnames(out$data))
  }
  out
}

# ---- Index calculations ------------------------------------------------------

# Mean of each column within each group (optionally weighted). Returns a
# groups x columns matrix.
group_means <- function(m, group, groups, w = NULL) {
  res <- do.call(rbind, lapply(groups, function(g) {
    i <- group == g
    if (is.null(w)) colMeans(m[i, , drop = FALSE])
    else colSums(m[i, , drop = FALSE] * w[i, , drop = FALSE]) / colSums(w[i, , drop = FALSE])
  }))
  rownames(res) <- groups
  res
}

# Species-level ratios to the reference group (groups x species). Species
# absent from the reference group cannot form a ratio and are dropped.
species_ratios <- function(m, group, groups, reference) {
  gm  <- group_means(m, group, groups)
  ref <- gm[reference, ]
  keep <- ref > 0
  sweep(gm[, keep, drop = FALSE], 2, ref[keep], "/")
}

index_species <- function(m, group, groups, reference, floor = 1e-6) {
  r <- species_ratios(m, group, groups, reference)
  exp(rowMeans(log(pmax(r, floor))))
}

fdiv_by_group <- function(m, group, groups, traits_scaled, floor = 1e-6) {
  gm <- group_means(m, group, groups)
  gm[gm <= floor] <- floor
  fd <- fd_fdiv(traits_scaled, gm)
  setNames(fd$FDiv, fd$site)[groups]
}

index_functional <- function(m, group, groups, reference, traits_scaled, floor = 1e-6) {
  f <- fdiv_by_group(m, group, groups, traits_scaled, floor)
  f / f[reference]
}

index_variables <- function(m, group, groups, reference, variables) {
  ratios <- sapply(variables, function(v) {
    x <- m[, v$column]
    w <- if (is.null(v$se_column)) rep(1, nrow(m)) else 1 / m[, v$se_column]^2
    gmean <- sapply(groups, function(g) { i <- group == g; sum(x[i] * w[i]) / sum(w[i]) })
    val <- if (identical(v$transform, "exp")) exp(gmean) else gmean
    val / val[reference]
  })
  ratios <- matrix(ratios, nrow = length(groups), dimnames = list(groups, names(variables)))
  wts <- sapply(variables, function(v) if (is.null(v$weight)) 1 else v$weight)
  wts <- wts / sum(wts)
  setNames(as.vector(exp(log(ratios) %*% wts)), groups)
}

# Index of one dimension for a given set of sites (rows of m) and their groups.
dimension_index <- function(dim, m, group, groups, reference) {
  switch(dim$type,
    species    = index_species(m, group, groups, reference),
    functional = index_functional(m, group, groups, reference, dim$traits$scaled),
    variables  = index_variables(m, group, groups, reference, dim$variables))
}

combine_boi <- function(index_matrix, weights) {
  as.vector(exp(log(index_matrix) %*% weights))
}

dimension_weights <- function(dim_names, weights = NULL) {
  if (is.null(weights)) weights <- rep(1, length(dim_names))
  if (is.null(names(weights))) names(weights) <- dim_names
  weights <- weights[dim_names]
  if (anyNA(weights)) stop("A weight is needed for every dimension.")
  weights / sum(weights)
}

# ---- Uncertainty -------------------------------------------------------------

# Saves the result of a slow step to disk, and reloads it while the inputs
# (described by `key`) stay the same.
run_cached <- function(name, key, expr, cache_dir) {
  if (!dir.exists(cache_dir)) dir.create(cache_dir, recursive = TRUE)
  file <- file.path(cache_dir, paste0(name, ".rds"))
  k <- digest(key)
  if (file.exists(file)) {
    cached <- readRDS(file)
    if (identical(cached$key, k)) {
      message("[cache] ", name, ": loaded saved result")
      return(cached$value)
    }
  }
  message("[cache] ", name, ": computing")
  value <- expr
  saveRDS(list(key = k, value = value), file)
  value
}

# Resamples sites with replacement within each group. Returns a list of index
# vectors, one per replicate, shared by every bootstrapped dimension so that
# they vary together at the site level.
site_resamples <- function(group, groups, n_boot, seed) {
  set.seed(seed)
  idx <- split(seq_along(group), group)
  replicate(n_boot, unlist(lapply(groups, function(g) {
    i <- idx[[g]]
    i[sample.int(length(i), length(i), replace = TRUE)]
  }), use.names = FALSE), simplify = FALSE)
}

# Replicate values of one dimension: one row per posterior draw (if draws are
# given) or per bootstrap replicate, one column per group.
dimension_replicates <- function(dim, group, groups, reference, resamples) {
  if (!is.null(dim$draw_array)) {
    n <- dim(dim$draw_array)[1]
    out <- t(vapply(seq_len(n), function(k) {
      m_k <- t(dim$draw_array[k, , ])
      dimension_index(dim, m_k, group, groups, reference)
    }, numeric(length(groups))))
  } else {
    out <- t(vapply(resamples, function(i) {
      dimension_index(dim, dim$data[i, , drop = FALSE], group[i], groups, reference)
    }, numeric(length(groups))))
  }
  colnames(out) <- groups
  out
}

# Pairs replicates across dimensions for the composite. Dimensions with
# posterior draws use the same random subset of draws; bootstrapped
# dimensions use their replicates in order. The pairing assumes the two
# sources of uncertainty are independent.
paired_replicates <- function(reps, dims, n_boot, seed) {
  set.seed(seed)
  draw_sets <- list()
  lapply(names(reps), function(d) {
    r <- reps[[d]]
    if (!is.null(dims[[d]]$draws)) {
      src <- dims[[d]]$draws
      if (is.null(draw_sets[[src]])) draw_sets[[src]] <<- sample.int(nrow(r), n_boot)
      r[draw_sets[[src]], , drop = FALSE]
    } else {
      r[seq_len(n_boot), , drop = FALSE]
    }
  }) |> setNames(names(reps))
}

interval <- function(x, probs = c(0.025, 0.975)) stats::quantile(x, probs, na.rm = TRUE, names = FALSE)

# ---- Summaries ---------------------------------------------------------------

log_shares <- function(index_table, weights, reference) {
  dims <- names(weights)
  index_table |>
    filter(group != reference) |>
    mutate(across(all_of(dims), ~ weights[cur_column()] * log(.x), .names = "a_{.col}")) |>
    mutate(log_BOI = log(BOI)) |>
    pivot_longer(starts_with("a_"), names_to = "dimension", values_to = "log_contribution",
                 names_prefix = "a_") |>
    mutate(share_percent = 100 * log_contribution / log_BOI,
           percentage_points = (BOI - 1) * 100 * log_contribution / log_BOI) |>
    select(group, BOI, dimension, log_contribution, share_percent, percentage_points)
}

# Ratio of each pair of groups within each replicate: median, 95% interval and
# the share of replicates in which the first group is higher.
group_contrasts <- function(rep_list, groups) {
  pairs <- utils::combn(groups, 2, simplify = FALSE)
  bind_rows(lapply(names(rep_list), function(d) {
    r <- rep_list[[d]]
    bind_rows(lapply(pairs, function(p) {
      x <- r[, p[2]] / r[, p[1]]
      ci <- interval(x)
      tibble(index = d, comparison = paste(p[2], "vs", p[1]),
             ratio = stats::median(x, na.rm = TRUE),
             lower95 = ci[1], upper95 = ci[2],
             prob_higher = mean(x > 1, na.rm = TRUE))
    }))
  }))
}

species_direction <- function(ratio_matrix, reference, threshold = 0.10) {
  as.data.frame(ratio_matrix) |>
    rownames_to_column("group") |>
    filter(group != reference) |>
    pivot_longer(-group, names_to = "species", values_to = "ratio") |>
    mutate(direction = case_when(
      log(ratio) >  log(1 + threshold) ~ "Increasing",
      log(ratio) < -log(1 + threshold) ~ "Decreasing",
      TRUE                             ~ "Stable"))
}

# Each species' contribution to the change in FDiv between two groups: the
# change in its relative weight times its distance from the centre of trait
# space (centroid of the convex-hull vertices) minus the mean distance.
fd_contributions <- function(dim, from, to, group) {
  z  <- as.matrix(dim$traits$scaled)
  hv <- grDevices::chull(z[, 1], z[, 2])
  G  <- colMeans(z[hv, , drop = FALSE])
  dG <- sqrt(rowSums(sweep(z, 2, G)^2))
  gm <- group_means(dim$data, group, c(from, to))
  w_from <- gm[from, ] / sum(gm[from, ])
  w_to   <- gm[to, ]   / sum(gm[to, ])
  contribution <- (w_to - w_from) * (dG - mean(dG))
  tibble(species = names(contribution), contribution = as.vector(contribution),
         share_percent = 100 * as.vector(contribution) / sum(contribution)) |>
    arrange(desc(abs(contribution)))
}

# ---- Figures -----------------------------------------------------------------

default_colours <- c(TD = "#2196F3", FD = "#4CAF50", SD = "#FF9800", BOI = "#9C27B0")

index_colours <- function(dims) {
  extra <- c("#E91E63", "#795548", "#00BCD4", "#8BC34A", "#607D8B", "#FFC107")
  cols <- default_colours[intersect(names(default_colours), c(dims, "BOI"))]
  new <- setdiff(dims, names(cols))
  c(cols, setNames(extra[seq_along(new)], new))
}

panel_text_theme <- theme(
  axis.title      = element_text(face = "bold", size = 15),
  axis.text       = element_text(size = 12),
  legend.text     = element_text(size = 12),
  legend.title    = element_text(face = "bold", size = 13),
  legend.key.size = unit(0.5, "cm")
)

# One violin panel per index: replicate distribution, 95% interval and point
# estimate for each group.
plot_index_panel <- function(name, reps, point, ci, group_order, colour) {
  long <- as.data.frame(reps) |>
    pivot_longer(everything(), names_to = "group", values_to = "value") |>
    mutate(group = factor(group, levels = group_order))
  pt <- tibble(group = factor(names(point), levels = group_order), value = point)
  cib <- tibble(group = factor(colnames(reps), levels = group_order),
                lower = ci[1, ], upper = ci[2, ])
  ggplot() +
    geom_violin(data = long, aes(group, value), fill = colour, alpha = 0.5,
                colour = NA, scale = "width", trim = TRUE) +
    geom_errorbar(data = cib, aes(group, ymin = lower, ymax = upper),
                  width = 0.12, colour = "black", linewidth = 0.6) +
    geom_point(data = pt, aes(group, value), colour = "grey15", size = 2.4) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
    labs(x = NULL, y = name) +
    theme_minimal(base_size = 12) + panel_text_theme +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
}

# Species ratios across groups, coloured by direction of change between the
# reference and a comparison group, with the most extreme species labelled.
plot_species_ratios <- function(ratio_matrix, reference, contrast, group_order,
                                threshold = 0.10, n_label = 4, value_label = "Value") {
  long <- as.data.frame(ratio_matrix) |>
    rownames_to_column("group") |>
    pivot_longer(-group, names_to = "species", values_to = "ratio") |>
    mutate(group = factor(group, levels = group_order))
  trend <- tibble(species = colnames(ratio_matrix),
                  log_ratio = log(ratio_matrix[contrast, ])) |>
    mutate(direction = case_when(log_ratio >  log(1 + threshold) ~ "Increasing",
                                 log_ratio < -log(1 + threshold) ~ "Decreasing",
                                 TRUE                           ~ "Stable"))
  long <- left_join(long, trend, by = "species")
  lab_sp <- c(trend |> filter(direction == "Increasing") |> slice_max(log_ratio, n = n_label) |> pull(species),
              trend |> filter(direction == "Decreasing") |> slice_min(log_ratio, n = n_label) |> pull(species))
  ggplot(long, aes(group, ratio, group = species)) +
    geom_line(aes(colour = direction), alpha = 0.35, linewidth = 0.4) +
    geom_point(aes(colour = direction), alpha = 0.35, size = 1) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey60") +
    geom_text_repel(data = filter(long, species %in% lab_sp, group == contrast),
                    aes(label = species, colour = direction), size = 2.6, fontface = "italic",
                    hjust = 0, nudge_x = 0.15, direction = "y", segment.size = 0.3,
                    max.overlaps = Inf, show.legend = FALSE) +
    scale_colour_manual(values = c(Increasing = "#2E7D32", Decreasing = "#C62828", Stable = "grey70"),
                        name = paste(reference, "->", contrast)) +
    labs(x = NULL, y = paste(value_label, "relative to", reference)) +
    theme_minimal(base_size = 12) + panel_text_theme +
    theme(legend.position = "bottom")
}

# Species in trait space for selected groups (first two traits, log10 of the
# raw values for display), sized by their group mean, with the top contributors
# to the change in FDiv outlined and an inset showing absolute FDiv.
plot_trait_space <- function(dim, group, groups_show, reference, contrast, fd_index,
                             n_highlight = 10, axis_labels = NULL) {
  raw <- dim$traits$raw
  disp <- tibble(species = rownames(raw), trait1 = log10(raw[[1]]), trait2 = log10(raw[[2]]))
  gm <- group_means(dim$data, group, groups_show)
  long <- as.data.frame(gm) |> rownames_to_column("group") |>
    pivot_longer(-group, names_to = "species", values_to = "value") |>
    left_join(disp, by = "species")
  ref_vals <- gm[reference, ]
  rarity <- tibble(species = names(ref_vals),
                   rarity = c("Rare", "Uncommon", "Common", "Very common")[ntile(ref_vals, 4)])
  long <- left_join(long, rarity, by = "species")
  hull <- disp[grDevices::chull(disp$trait1, disp$trait2), ]
  centroid <- tibble(trait1 = mean(disp$trait1), trait2 = mean(disp$trait2))
  wcent <- long |> group_by(group) |>
    summarise(trait1 = weighted.mean(trait1, value), trait2 = weighted.mean(trait2, value), .groups = "drop")
  top <- fd_contributions(dim, reference, contrast, group) |> slice_head(n = n_highlight) |> pull(species)
  fdiv_abs <- fdiv_by_group(dim$data, group, groups_show, dim$traits$scaled)
  lim <- range(fdiv_abs) + c(-1, 1) * max(0.15 * diff(range(fdiv_abs)), 0.01)
  size_lim <- range(long$value)
  if (is.null(axis_labels)) axis_labels <- paste0("log10 (", names(raw)[1:2], ")")
  panel <- function(g, first) {
    d <- filter(long, group == g)
    p <- ggplot(d, aes(trait1, trait2)) +
      geom_polygon(data = hull, aes(trait1, trait2), fill = NA, colour = "grey55",
                   linetype = "dashed", inherit.aes = FALSE) +
      geom_point(aes(size = value, colour = rarity), shape = 1, stroke = 1.1, alpha = 0.8) +
      geom_point(data = filter(d, species %in% top), aes(size = value), shape = 1,
                 colour = "black", stroke = 1.8, show.legend = FALSE) +
      geom_text_repel(data = filter(d, species %in% top), aes(label = species), size = 2.7,
                      fontface = "italic", colour = "grey15", max.overlaps = Inf, seed = 42) +
      geom_point(data = filter(wcent, group == g), aes(trait1, trait2), shape = 18, size = 5,
                 inherit.aes = FALSE) +
      geom_point(data = centroid, aes(trait1, trait2), shape = 4, size = 4.5, stroke = 1.3,
                 inherit.aes = FALSE) +
      annotate("text", x = min(disp$trait1), y = max(disp$trait2) * 1.05,
               label = paste0("FD = ", round(fd_index[[g]], 3)),
               hjust = 0, size = 5, fontface = "bold", colour = "grey20") +
      scale_size_continuous(name = "Group mean", range = c(0.5, 10), limits = size_lim) +
      scale_colour_manual(values = c(Rare = "#D32F2F", Uncommon = "#F9A825",
                                     Common = "#66BB6A", `Very common` = "#1E88E5"),
                          breaks = c("Rare", "Uncommon", "Common", "Very common"),
                          name = paste0("Rarity in\n", reference)) +
      labs(x = axis_labels[1], y = axis_labels[2], title = g) +
      theme_minimal(base_size = 12) + panel_text_theme +
      theme(legend.position = "bottom", plot.title = element_text(face = "bold", size = 13, hjust = 0.5))
    if (!first) p <- p + theme(axis.title.y = element_blank(), axis.text.y = element_blank())
    inset <- ggplot() +
      geom_segment(aes(x = lim[1], xend = lim[2], y = 0, yend = 0), colour = "grey75", linewidth = 1.1) +
      geom_vline(xintercept = fdiv_abs[[reference]], linetype = "dashed", colour = "grey45") +
      geom_point(aes(x = fdiv_abs[[g]], y = 0), size = 4) +
      coord_cartesian(xlim = lim, ylim = c(-1, 1)) +
      labs(title = paste0("FDiv = ", round(fdiv_abs[[g]], 3))) +
      theme_void(base_size = 12) +
      theme(panel.border = element_rect(colour = "grey50", fill = NA),
            plot.background = element_rect(fill = "white", colour = NA),
            plot.title = element_text(size = 8, face = "bold", hjust = 0.5))
    p + inset_element(inset, left = 0.62, bottom = 0.02, right = 0.98, top = 0.4, align_to = "panel")
  }
  wrap_plots(lapply(seq_along(groups_show), function(i) panel(groups_show[i], i == 1)), nrow = 1) +
    plot_layout(guides = "collect") & theme(legend.position = "bottom")
}
