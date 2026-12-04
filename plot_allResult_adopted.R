rm(list = ls()); 

#----------set your directory---------- #
directory <- ""
#----------set your directory---------- #
setwd(directory)

docx_output_name <- "100run"
other_output_name <- "100run"
acf_permonth_output_name <- "100run"
# Calibration baseline CSVs in output/data (no date/run tag): incidencerate.csv etc.
manuscript_figure_dir <- "output/figure"
dir.create(manuscript_figure_dir, recursive = TRUE, showWarnings = FALSE)

tpt_scenario_models <- c(
  "TPT 5%/y (15-64), 5%/y (65+)",
  "TPT 10%/y (15-64), 10%/y (65+)",
  "TPT 15%/y (15-64), 15%/y (65+)"
)
vac_v_i_scenario_models <- c(
  "v_i only: 5%/y (15-64), 5%/y (65+); v_d = 0",
  "v_i only: 10%/y (15-64), 10%/y (65+); v_d = 0",
  "v_i only: 15%/y (15-64), 15%/y (65+); v_d = 0"
)
vac_v_d_scenario_models <- c(
  "v_d only: 5%/y (15-64), 5%/y (65+); v_i = 0",
  "v_d only: 10%/y (15-64), 10%/y (65+); v_i = 0",
  "v_d only: 15%/y (15-64), 15%/y (65+); v_i = 0"
)

# Intermediate stems are PNG (SI finals publish from these). Main finals also write PDF.
output_png_path <- function(stem, png_prefix, output_name) {
  paste0(manuscript_figure_dir, "/", png_prefix, stem, "_", output_name, ".png")
}
output_pdf_path <- function(stem, png_prefix, output_name) {
  paste0(manuscript_figure_dir, "/", png_prefix, stem, "_", output_name, ".pdf")
}

# Vector PDF via base pdf() device (paths/text; not a raster PNG wrapped in PDF).
ggsave_vector_pdf <- function(filename, plot, width, height) {
  ggplot2::ggsave(
    filename,
    plot = plot,
    width = width,
    height = height,
    device = grDevices::pdf,
    bg = "white",
    useDingbats = FALSE
  )
  invisible(filename)
}

save_plot_png <- function(filename, plot, width, height, dpi = 300, bg = "white", ...) {
  ggplot2::ggsave(
    filename,
    plot = plot,
    width = width,
    height = height,
    dpi = dpi,
    bg = bg
  )
  invisible(filename)
}

# Kept name for call sites that previously used save_plot_pdf on intermediate stems.
save_plot_pdf <- save_plot_png

library(dplyr)
library(tidyr)
library(ggplot2)
library(grid)
library(ggsci)
library(scales)
library(ggpubr)
library(cowplot)
library(gtable)
library(officer)
library(flextable)

# Medical-journal palette (Okabe-Ito, colorblind-safe; Nature Methods / Lancet-style figures)
baseline_color <- "#2D2D2D"
medical_scenario_hex <- c(
  "#0072B2", # blue
  "#D55E00", # vermillion
  "#009E73", # bluish green
  "#CC79A7", # reddish purple
  "#332288", # indigo (cool tone; distinct from S2 vermillion)
  "#C9A227", # golden yellow (S6)
  "#56B4E9", # sky blue (extra scenarios)
  "#000000"  # black (extra scenarios)
)
tar_color <- "#0072B2"
simu_color <- "#D55E00"

# Shared figure theme (NEJM-oriented sizes for plot_npi.R outputs)
theme_lancet_calibration <- function(base_size = 12, legend.position = "top") {
  theme_bw(base_size = base_size) +
    theme(
      legend.position = legend.position,
      legend.direction = if (legend.position %in% c("top", "bottom")) {
        "horizontal"
      } else {
        "vertical"
      },
      legend.justification = "center",
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "grey92", linewidth = 0.35),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      axis.title = element_text(face = "plain", colour = "black"),
      axis.text = element_text(colour = "black", size = base_size),
      legend.title = element_blank(),
      legend.text = element_text(size = base_size),
      legend.key.width = unit(1.2, "cm"),
      plot.title = element_text(
        face = "bold",
        hjust = 0,
        size = base_size + 1,
        colour = "black",
        margin = margin(b = 6)
      ),
      plot.margin = margin(10, 10, 10, 10)
    )
}

extract_legend_grob <- function(p, position = "top") {
  g <- ggplotGrob(p + theme(legend.position = position))
  legend_grob <- NULL
  for (nm in c("guide-box-top", "guide-box-bottom", "guide-box")) {
    if (any(g$layout$name == nm)) {
      legend_grob <- gtable::gtable_filter(g, nm)
      break
    }
  }
  if (is.null(legend_grob)) {
    gn <- grep("guide-box", g$layout$name, value = TRUE)
    if (length(gn)) {
      legend_grob <- gtable::gtable_filter(g, gn[1])
    }
  }
  if (is.null(legend_grob)) {
    legend_grob <- cowplot::get_legend(p + theme(legend.position = position))
  }
  legend_grob
}

# Combine incidence + mortality reduction panels with optional shared legend.
# panel_labels: length-2 character vector, e.g. c("(a)", "(b)") or c("(c)", "(d)").
combine_reduction_inc_mort_plot <- function(
    p_red_inc,
    p_red_mort,
    legend_red_grob = NULL,
    panel_labels = c("(a)", "(b)"),
    legend_rel_h = 0.22) {
  p_red_panels <- plot_grid(
    p_red_inc + labs(title = NULL) + theme(legend.position = "none"),
    p_red_mort + labs(title = NULL) + theme(legend.position = "none"),
    ncol = 2,
    rel_widths = c(1, 1),
    labels = panel_labels,
    label_size = 13,
    label_fontface = "bold",
    label_x = 0.008,
    label_y = 0.98,
    hjust = 0,
    vjust = 1
  )
  if (is.null(legend_red_grob)) {
    p_red_panels
  } else {
    plot_grid(
      legend_red_grob,
      p_red_panels,
      ncol = 1,
      rel_heights = c(legend_rel_h, 1)
    )
  }
}

# Left-side rotated row annotation (e.g. "20% coverage").
# Always reserves the same left strip so stacked rows stay aligned when some
# rows have no coverage text.
add_reduction_row_side_label <- function(plot, label = NULL, rel_width = 0.04) {
  if (is.null(label) || !nzchar(as.character(label)[1])) {
    label_grob <- cowplot::ggdraw()
  } else {
    label_grob <- cowplot::ggdraw() +
      cowplot::draw_label(
        as.character(label)[1],
        x = 0.55,
        y = 0.5,
        angle = 90,
        fontface = "bold",
        size = 12,
        colour = "black"
      )
  }
  cowplot::plot_grid(
    label_grob,
    plot,
    ncol = 2,
    rel_widths = c(rel_width, 1)
  )
}

acf_scenario_legend_labels <- c(
  "Baseline" = "Baseline",
  "S1: 65+ CXR + symptoms" = "S1: CXR and symptom screening (\u226565 years)",
  "S2: 15+ symptom screen" = "S2: Symptom screening (\u226515 years)",
  "S3: sputum smear" = "S3: Sputum smear microscopy (\u226515 years)",
  "S4: Xpert MTB/RIF" = "S4: Xpert MTB/RIF assay (\u226515 years)",
  "S5: CAD-assisted CXR" = "S5: CAD-assisted chest radiography (\u226515 years)",
  "S6: tongue swab NAAT" = "S6: Tongue swab NAAT (\u226515 years)"
)

acf_scenario_footnote_lines <- unname(
  acf_scenario_legend_labels[names(acf_scenario_legend_labels) != "Baseline"]
)

add_acf_scenario_footnotes <- function(doc) {
  doc <- add_docx_tnr_par(doc, "Scenario definitions:")
  for (ln in acf_scenario_footnote_lines) {
    doc <- add_docx_tnr_par(doc, ln)
  }
  doc
}

acf_scenario_model_keys <- setdiff(names(acf_scenario_legend_labels), "Baseline")

acf_intervention_hex <- stats::setNames(
  medical_scenario_hex[seq_along(acf_scenario_model_keys)],
  acf_scenario_model_keys
)

# Distinct from ACF S1-S6 palette; baseline stays #2D2D2D everywhere
non_acf_scenario_hex <- c(
  "#56B4E9", # sky blue
  "#E69F00", # orange
  "#882255", # reddish purple
  "#88CCEE", # light blue
  "#AA4499", # reddish violet
  "#117733", # dark green
  "#DDCC77", # sand
  "#CC6677", # rose
  "#44BB99"  # teal
)

tpt_intervention_hex <- stats::setNames(
  non_acf_scenario_hex[1:3],
  tpt_scenario_models
)
vac_v_i_intervention_hex <- stats::setNames(
  non_acf_scenario_hex[4:6],
  vac_v_i_scenario_models
)
vac_v_d_intervention_hex <- stats::setNames(
  non_acf_scenario_hex[7:9],
  vac_v_d_scenario_models
)

tpt_scenario_legend_labels <- c(
  "Baseline" = "Baseline",
  stats::setNames(
    c(
      "TPT 5%/year (\u226515 years)",
      "TPT 10%/year (\u226515 years)",
      "TPT 15%/year (\u226515 years)"
    ),
    tpt_scenario_models
  )
)
vac_v_i_scenario_legend_labels <- c(
  "Baseline" = "Baseline",
  stats::setNames(
    c(
      "Pre-infection vaccination 5%/year (\u226515 years)",
      "Pre-infection vaccination 10%/year (\u226515 years)",
      "Pre-infection vaccination 15%/year (\u226515 years)"
    ),
    vac_v_i_scenario_models
  )
)
vac_v_d_scenario_legend_labels <- c(
  "Baseline" = "Baseline",
  stats::setNames(
    c(
      "Post-infection vaccination 5%/year (\u226515 years)",
      "Post-infection vaccination 10%/year (\u226515 years)",
      "Post-infection vaccination 15%/year (\u226515 years)"
    ),
    vac_v_d_scenario_models
  )
)

acf_s5_csv_model <- "S5: CAD-assisted CXR"
acf20_output_name <- docx_output_name

cross_compare_internal_keys <- c(
  "Baseline",
  "S5_100",
  "S5_20",
  tpt_scenario_models[3],
  vac_v_i_scenario_models[3],
  vac_v_d_scenario_models[3]
)
cross_compare_legend_labels <- c(
  "Baseline" = "Baseline",
  "S5_100" = "S5: CAD-assisted chest radiography (\u226515 years; ACF 100%)",
  "S5_20" = "S5: CAD-assisted chest radiography (\u226515 years; ACF 20%)"
)
cross_compare_legend_labels[tpt_scenario_models[3]] <- unname(
  tpt_scenario_legend_labels[tpt_scenario_models[3]]
)
cross_compare_legend_labels[vac_v_i_scenario_models[3]] <- unname(
  vac_v_i_scenario_legend_labels[vac_v_i_scenario_models[3]]
)
cross_compare_legend_labels[vac_v_d_scenario_models[3]] <- unname(
  vac_v_d_scenario_legend_labels[vac_v_d_scenario_models[3]]
)
# Cross palette: keep Baseline + S5 ACF colors; TPT/v_i/v_d chosen to avoid ACF S1-S6 hex
cross_compare_colors <- stats::setNames(
  c(
    baseline_color,                              # Baseline: #2D2D2D
    acf_intervention_hex[acf_s5_csv_model],      # S5 ACF 100%: #332288
    "#6B4C9A",                                   # S5 ACF 20%
    "#E69F00",                                   # TPT 15%: orange-gold
    "#56B4E9",                                   # v_i 15%: sky blue
    "#CC3311"                                    # v_d 15%: vermillion-red
  ),
  cross_compare_internal_keys
)

acf_runs <- list(
  list(
    output_name = docx_output_name,
    png_prefix = "acf20_",
    incidence_stem = "incidence_acf_by_scenario",
    mortality_stem = "mortality_acf_by_scenario",
    subclinical_stem = "subclinical_acf_by_scenario",
    averted_inc_stem = "cumulative_incidence_cases_averted",
    averted_mort_stem = "cumulative_tb_deaths_averted",
    reduction_stem = "reduction_percent_burden",
    intervention_models = acf_scenario_model_keys,
    table_row_labels = paste0("S", 1:6),
    legend_label_map = acf_scenario_legend_labels,
    intervention_hex = acf_intervention_hex,
    legend_ncol = 3L,
    intervention_note = "Intervention: active case finding (active screening), 20% coverage.",
    footnote_lines = acf_scenario_footnote_lines,
    table_start = 1L,
    require_flag = "run_sim_acf"
  ),
  list(
    # Same run as primary when npi.R wrote both acf_range and acf_range=1
    output_name = docx_output_name,
    png_prefix = "acf100_",
    incidence_stem = "incidence_acf100_by_scenario",
    mortality_stem = "mortality_acf100_by_scenario",
    subclinical_stem = "subclinical_acf100_by_scenario",
    averted_inc_stem = "cumulative_incidence_cases_averted_acf100",
    averted_mort_stem = "cumulative_tb_deaths_averted_acf100",
    reduction_stem = "reduction_percent_burden_acf100",
    intervention_models = acf_scenario_model_keys,
    table_row_labels = paste0("S", 1:6),
    legend_label_map = acf_scenario_legend_labels,
    intervention_hex = acf_intervention_hex,
    legend_ncol = 3L,
    reduction_legend_ncol = 3L,
    intervention_note = "Intervention: active case finding (active screening), 100% coverage.",
    footnote_lines = acf_scenario_footnote_lines,
    table_start = 3L,
    require_flag = "run_sim_acf100"
  )
)

other_intervention_runs <- list(
  list(
    output_name = other_output_name,
    png_prefix = "tpt_",
    incidence_stem = "incidence_tpt_vs_baseline",
    mortality_stem = "mortality_tpt_vs_baseline",
    subclinical_stem = "subclinical_tpt_vs_baseline",
    intervention_models = tpt_scenario_models,
    table_row_labels = c("TPT 5%/year", "TPT 10%/year", "TPT 15%/year"),
    legend_label_map = tpt_scenario_legend_labels,
    intervention_hex = tpt_intervention_hex,
    legend_ncol = 4L,
    intervention_note = paste(
      "Intervention: tuberculosis preventive treatment (TPT) only;",
      "annual initiation (\u226515 years) from 2031.",
      "Active case finding and vaccination off."
    ),
    footnote_lines = c(
      "TPT 5%/year: annual TPT initiation 5%/year (\u226515 years) from 2031.",
      "TPT 10%/year: annual TPT initiation 10%/year (\u226515 years) from 2031.",
      "TPT 15%/year: annual TPT initiation 15%/year (\u226515 years) from 2031."
    ),
    table_start = 5L,
    require_flag = "run_sim_tpt"
  ),
  list(
    output_name = other_output_name,
    png_prefix = "vacvi_",
    incidence_stem = "incidence_vac_v_i_vs_baseline",
    mortality_stem = "mortality_vac_v_i_vs_baseline",
    subclinical_stem = "subclinical_vac_v_i_vs_baseline",
    intervention_models = vac_v_i_scenario_models,
    table_row_labels = c("v_i 5%/year", "v_i 10%/year", "v_i 15%/year"),
    legend_label_map = vac_v_i_scenario_legend_labels,
    intervention_hex = vac_v_i_intervention_hex,
    legend_ncol = 4L,
    intervention_note = paste(
      "Intervention: pre-infection vaccination (v_i) only;",
      "after-infection vaccination (v_d) off.",
      "Annual coverage (\u226515 years) from 2031.",
      "Active case finding and TPT off."
    ),
    footnote_lines = c(
      "v_i 5%/year: annual pre-infection vaccination coverage 5%/year (\u226515 years) from 2031; v_d off.",
      "v_i 10%/year: annual pre-infection vaccination coverage 10%/year (\u226515 years) from 2031; v_d off.",
      "v_i 15%/year: annual pre-infection vaccination coverage 15%/year (\u226515 years) from 2031; v_d off."
    ),
    table_start = 7L,
    require_flag = "run_sim_vac"
  ),
  list(
    output_name = other_output_name,
    png_prefix = "vacvd_",
    incidence_stem = "incidence_vac_v_d_vs_baseline",
    mortality_stem = "mortality_vac_v_d_vs_baseline",
    subclinical_stem = "subclinical_vac_v_d_vs_baseline",
    intervention_models = vac_v_d_scenario_models,
    table_row_labels = c("v_d 5%/year", "v_d 10%/year", "v_d 15%/year"),
    legend_label_map = vac_v_d_scenario_legend_labels,
    intervention_hex = vac_v_d_intervention_hex,
    legend_ncol = 4L,
    intervention_note = paste(
      "Intervention: after-infection vaccination (v_d) only;",
      "pre-infection vaccination (v_i) off.",
      "Annual coverage (\u226515 years) from 2031.",
      "Active case finding and TPT off."
    ),
    footnote_lines = c(
      "v_d 5%/year: annual after-infection vaccination coverage 5%/year (\u226515 years) from 2031; v_i off.",
      "v_d 10%/year: annual after-infection vaccination coverage 10%/year (\u226515 years) from 2031; v_i off.",
      "v_d 15%/year: annual after-infection vaccination coverage 15%/year (\u226515 years) from 2031; v_i off."
    ),
    table_start = 9L,
    require_flag = "run_sim_vac"
  )
)

intervention_plot_runs <- c(acf_runs, other_intervention_runs)

acf_zoom_year_lo <- 2015L
acf_zoom_year_hi <- 2050L
burden_ribbon_alpha <- 0.12

read_csv_if_exists <- function(path) {
  if (!file.exists(path)) {
    return(NULL)
  }
  utils::read.csv(path, stringsAsFactors = FALSE)
}

lancet_cols_baseline_first <- function(level_names, scenario_color_offset = 0L) {
  n <- length(level_names)
  pal <- medical_scenario_hex
  if (n < 1L) {
    return(structure(character(0), names = character(0)))
  }
  if (n == 1L) {
    return(stats::setNames(baseline_color, level_names))
  }
  idx <- ((seq_len(n - 1L) - 1L + scenario_color_offset) %% length(pal)) + 1L
  out <- c(
    stats::setNames(baseline_color, level_names[1L]),
    stats::setNames(pal[idx], level_names[-1L])
  )
  out[level_names]
}

colors_for_model_levels <- function(model_levels, intervention_hex = NULL, scenario_color_offset = 0L) {
  if (!is.null(intervention_hex)) {
    non_base <- setdiff(model_levels, "Baseline")
    out <- c(
      stats::setNames(baseline_color, "Baseline"),
      intervention_hex[non_base]
    )
    return(out[model_levels])
  }
  lancet_cols_baseline_first(model_levels, scenario_color_offset)
}

colors_from_df <- function(color_df, model_levels) {
  lancet_cols_baseline_first(model_levels, 0L)
}

remap_scenario_legend <- function(df, model_levels, cols, label_map) {
  map_label <- function(x) {
    out <- unname(label_map[x])
    out[is.na(out)] <- x[is.na(out)]
    out
  }
  df$model <- map_label(as.character(df$model))
  new_levels <- map_label(model_levels)
  new_cols <- cols
  names(new_cols) <- map_label(names(cols))
  list(df = df, model_levels = new_levels, cols = new_cols)
}

remap_model_column <- function(df, label_map) {
  if (is.null(df) || !("model" %in% names(df))) {
    return(df)
  }
  out <- df
  mapped <- unname(label_map[as.character(out$model)])
  mapped[is.na(mapped)] <- as.character(out$model)[is.na(mapped)]
  out$model <- mapped
  out
}

zoom_y_limits <- function(plot_df, ref_values = NULL, pad = 0.08, step = 10) {
  y_hi <- max(c(plot_df$q975, ref_values), na.rm = TRUE)
  y_hi <- ceiling((y_hi * (1 + pad)) / step) * step
  y_hi <- max(y_hi, step)
  list(
    y_max = y_hi,
    y_breaks = seq(0, y_hi, step)
  )
}

prepare_burden_df <- function(df, model_levels = NULL) {
  if (is.null(df) || nrow(df) == 0L) {
    return(NULL)
  }
  out <- df
  if (is.null(model_levels)) {
    model_levels <- unique(out$model)
    if ("Baseline" %in% model_levels) {
      model_levels <- c("Baseline", setdiff(model_levels, "Baseline"))
    }
  }
  out$model <- factor(out$model, levels = model_levels)
  out
}

scTB_panel_levels <- c("ptb_15+", "ptb-sp_15+", "ptb_15-59", "ptb_60+")
scTB_panel_labels <- c(
  "ptb_15+" = "PTB subclinical",
  "ptb-sp_15+" = "Smear-positive PTB subclinical",
  "ptb_15-59" = "PTB subclinical (15\u201359 years)",
  "ptb_60+" = "PTB subclinical (\u226560 years)"
)
scTB_panel_labels_asymptomatic <- c(
  "ptb_15+" = "PTB asymptomatic",
  "ptb-sp_15+" = "Smear-positive PTB asymptomatic",
  "ptb_15-59" = "PTB asymptomatic (15\u201359 years)",
  "ptb_60+" = "PTB asymptomatic (\u226560 years)"
)

annotate_subclinical_panel <- function(df, panel_labels = scTB_panel_labels) {
  out <- df
  out$panel <- paste0(out$type, "_", out$age)
  out$panel <- factor(
    out$panel,
    levels = scTB_panel_levels,
    labels = unname(panel_labels[scTB_panel_levels])
  )
  out
}

filter_subclinical_ptb15 <- function(df) {
  df %>% dplyr::filter(.data$type == "ptb", .data$age == "15+")
}

make_subclinical_line_plot <- function(
    plot_df,
    cols,
    model_levels,
    title_text = NULL,
    legend.position = "top",
    base_size = 12,
    legend_ncol = 4L,
    facet = FALSE,
    y_label = "Subclinical proportion",
    y_fixed = TRUE) {
  # Fixed 40–55% for single PTB≥15 panel; faceted plot uses free_y so
  # smear-positive (and other panels) are not clipped.
  p <- ggplot(plot_df, aes(x = year, y = q50, color = model, fill = model)) +
    geom_ribbon(aes(ymin = q025, ymax = q975), alpha = burden_ribbon_alpha, colour = NA) +
    geom_line(linewidth = 0.55) +
    scale_color_manual(values = cols, breaks = model_levels, drop = FALSE, name = NULL) +
    scale_fill_manual(values = cols, breaks = model_levels, drop = FALSE, guide = "none") +
    scale_x_continuous(
      "Year",
      limits = c(acf_zoom_year_lo, acf_zoom_year_hi),
      breaks = seq(acf_zoom_year_lo, acf_zoom_year_hi, 5)
    ) +
    labs(title = title_text) +
    theme_lancet_calibration(base_size = base_size, legend.position = legend.position) +
    guides(
      color = guide_legend(
        ncol = legend_ncol,
        byrow = TRUE,
        override.aes = list(linewidth = 0.55)
      )
    )
  if (isTRUE(facet) || !isTRUE(y_fixed)) {
    p <- p +
      scale_y_continuous(
        y_label,
        labels = scales::percent_format(accuracy = 0.1)
      )
    if (isTRUE(facet)) {
      p <- p + facet_wrap(~panel, ncol = 2, scales = "free_y")
    }
  } else {
    y_lo <- 0.40
    y_hi <- 0.55
    p <- p +
      scale_y_continuous(
        y_label,
        limits = c(y_lo, y_hi),
        breaks = seq(y_lo, y_hi, by = 0.05),
        labels = scales::percent_format(accuracy = 1)
      )
  }
  p
}

save_subclinical_plots <- function(
    sc_df,
    cols,
    model_levels,
    png_prefix,
    output_name,
    legend_ncol = 4L,
    facet_y_label = "Subclinical proportion",
    facet_panel_labels = scTB_panel_labels,
    save_ptb15 = TRUE,
    save_facets = TRUE,
    ptb15_y_fixed = TRUE,
    ptb15_y_label = "Asymptomatic proportion",
    facet_keep = NULL) {
  out <- list(p_ptb15 = NULL, p_facets = NULL)
  if (is.null(sc_df) || nrow(sc_df) == 0L) {
    warning("Subclinical data empty; skipping subclinical plots for ", png_prefix)
    return(invisible(out))
  }
  sc_zoom <- sc_df %>%
    dplyr::filter(.data$year >= acf_zoom_year_lo, .data$year <= acf_zoom_year_hi)
  if (isTRUE(save_ptb15)) {
    sc_a <- filter_subclinical_ptb15(sc_zoom)
    if (nrow(sc_a) > 0L) {
      p_a <- make_subclinical_line_plot(
        sc_a,
        cols,
        model_levels,
        title_text = NULL,
        legend_ncol = legend_ncol,
        y_fixed = ptb15_y_fixed,
        y_label = ptb15_y_label
      )
      out$p_ptb15 <- p_a
      save_plot_pdf(
        output_png_path("subclinical_ptb15", png_prefix, output_name),
        plot = p_a,
        width = 12,
        height = 6.5,
        dpi = 300,
        bg = "white"
      )
      cat("Saved ", output_png_path("subclinical_ptb15", png_prefix, output_name), "\n", sep = "")
    }
  }
  if (isTRUE(save_facets)) {
    sc_b <- annotate_subclinical_panel(sc_zoom, panel_labels = facet_panel_labels)
    if (!is.null(facet_keep)) {
      keep_lab <- unname(facet_panel_labels[facet_keep])
      sc_b <- sc_b[as.character(sc_b$panel) %in% keep_lab, , drop = FALSE]
      sc_b$panel <- factor(as.character(sc_b$panel), levels = keep_lab)
    }
    if (nrow(sc_b) > 0L) {
      p_b <- make_subclinical_line_plot(
        sc_b,
        cols,
        model_levels,
        title_text = NULL,
        legend_ncol = legend_ncol,
        facet = TRUE,
        y_label = facet_y_label
      )
      out$p_facets <- p_b
      n_panel <- length(unique(as.character(sc_b$panel)))
      save_plot_pdf(
        output_png_path("subclinical_by_type_age", png_prefix, output_name),
        plot = p_b,
        width = if (n_panel <= 1L) 12 else 14,
        height = if (n_panel <= 1L) 6.5 else 9,
        dpi = 300,
        bg = "white"
      )
      cat("Saved ", output_png_path("subclinical_by_type_age", png_prefix, output_name), "\n", sep = "")
    }
  }
  invisible(out)
}

make_burden_plot <- function(
    plot_df,
    cols,
    model_levels,
    y_label,
    title_text = NULL,
    subtitle_text = NULL,
    y_max,
    y_breaks,
    y_min = 0,
    ref_targets = NULL,
    show_ref_labels = FALSE,
    x_year_lo = 1980,
    x_year_hi = 2050,
    ref_annotate_x = NULL,
    ref_label_offset = NULL,
    ref_label_x_stagger_years = NULL,
    ref_label_y_adjust = NULL,
    legend.position = "top",
    base_size = 12,
    ribbon_alpha = burden_ribbon_alpha) {
  if (is.null(ref_annotate_x)) {
    ref_annotate_x <- x_year_lo
  }
  x_breaks <- if ((x_year_hi - x_year_lo) <= 40) {
    seq(x_year_lo, x_year_hi, 5)
  } else {
    seq(x_year_lo, x_year_hi, 10)
  }
  ref_ln_col <- "grey50"
  p <- ggplot() +
    geom_ribbon(
      data = plot_df,
      aes(x = year, ymin = q025, ymax = q975, fill = model),
      alpha = burden_ribbon_alpha
    ) +
    geom_line(
      data = plot_df,
      aes(x = year, y = q50, color = model),
      linewidth = 0.55
    ) +
    scale_fill_manual(values = cols, breaks = model_levels, drop = FALSE, name = NULL) +
    scale_color_manual(values = cols, breaks = model_levels, drop = FALSE, name = NULL) +
    guides(fill = "none") +
    scale_x_continuous(
      "Year",
      limits = c(x_year_lo, x_year_hi),
      breaks = x_breaks
    ) +
    scale_y_continuous(
      y_label,
      limits = c(y_min, y_max),
      breaks = y_breaks,
      expand = c(0, 0)
    ) +
    labs(title = title_text, subtitle = subtitle_text) +
    theme_lancet_calibration(base_size = base_size, legend.position = legend.position)

  if (!is.null(ref_targets) && length(ref_targets) > 0L) {
    ref_vals <- unname(ref_targets)
    min_gap <- if (length(ref_vals) > 1L) {
      min(diff(sort(ref_vals)))
    } else {
      Inf
    }
    label_y_offset <- if (is.null(ref_label_offset)) {
      0.04 * y_max
    } else {
      ref_label_offset
    }
    if (is.finite(min_gap) && min_gap < 2 * label_y_offset) {
      label_y_offset <- min_gap * 0.4
    }
    x_stagger_years <- if (!is.null(ref_label_x_stagger_years)) {
      ref_label_x_stagger_years
    } else if (is.finite(min_gap) && min_gap < 0.3 * y_max) {
      3
    } else {
      0
    }
    for (i in seq_along(ref_targets)) {
      p <- p + geom_hline(
        yintercept = ref_targets[[i]],
        linetype = "dashed",
        color = ref_ln_col,
        linewidth = 0.45
      )
      if (isTRUE(show_ref_labels) && !is.null(names(ref_targets)[i])) {
        ref_nm <- names(ref_targets)[i]
        y_adj <- 0
        if (!is.null(ref_label_y_adjust) && ref_nm %in% names(ref_label_y_adjust)) {
          y_adj <- ref_label_y_adjust[[ref_nm]]
        }
        label_y <- ref_targets[[i]] + label_y_offset + y_adj
        # Keep labels inside the (possibly extended) y panel
        label_y <- max(label_y, y_min + 0.02 * max(y_max - y_min, 1e-6))
        label_y <- min(label_y, y_max * 0.98)
        p <- p + annotate(
          "text",
          x = ref_annotate_x + (i - 1L) * x_stagger_years,
          y = label_y,
          label = ref_nm,
          hjust = -0.02,
          vjust = 0,
          size = base_size / .pt,
          colour = "black"
        )
      }
    }
  }
  p
}

map_scenario_label <- function(x) {
  out <- unname(acf_scenario_legend_labels[x])
  out[is.na(out)] <- x[is.na(out)]
  out
}

make_scenario_label_fn <- function(label_map) {
  function(x) {
    out <- unname(label_map[x])
    out[is.na(out)] <- x[is.na(out)]
    out
  }
}

remap_burden_to_display <- function(df, model_levels, cols, label_map) {
  map_label <- make_scenario_label_fn(label_map)
  out <- df
  out$model <- map_label(as.character(out$model))
  new_levels <- map_label(model_levels)
  new_cols <- cols
  names(new_cols) <- map_label(names(cols))
  list(
    df = out,
    model_levels = new_levels,
    cols = new_cols[new_levels]
  )
}

# Subclinical legends omit age (≥15 years)
strip_age15_from_legend_map <- function(label_map) {
  if (is.null(label_map)) {
    return(NULL)
  }
  vals <- as.character(unname(label_map))
  vals <- gsub("\u226515 years; ", "", vals, fixed = TRUE)
  vals <- gsub(" (\u226515 years)", "", vals, fixed = TRUE)
  stats::setNames(vals, names(label_map))
}

scenario_short_label <- function(model) {
  m <- as.character(model)
  ifelse(grepl("^S[0-9]+", m), sub(":.*", "", m), m)
}

format_averted_quant_cell <- function(p50) {
  format(round(p50), big.mark = ",", trim = TRUE, scientific = FALSE)
}

filter_averted_by_models <- function(df, scenario_models) {
  if (is.null(df) || nrow(df) == 0L) {
    return(df)
  }
  df[df$model %in% scenario_models, , drop = FALSE]
}

filter_acf_averted_data <- function(df) {
  filter_averted_by_models(df, acf_scenario_model_keys)
}

format_averted_wide_table <- function(
    cum_df,
    scenario_models = acf_scenario_model_keys,
    row_labels = paste0("S", 1:6)) {
  period_levels <- c("2015-2030", "2015-2035", "2015-2050")
  label_map <- stats::setNames(row_labels, scenario_models)
  wide <- filter_averted_by_models(cum_df, scenario_models) %>%
    mutate(
      Period = unname(label_map[model]),
      cell = format_averted_quant_cell(q50)
    ) %>%
    select(Period, period, cell) %>%
    pivot_wider(names_from = period, values_from = cell) %>%
    mutate(Period = factor(Period, levels = row_labels)) %>%
    arrange(Period) %>%
    mutate(Period = as.character(Period))
  avail_periods <- intersect(period_levels, names(wide))
  wide %>% select(Period, all_of(avail_periods))
}

theme_sci_table <- function(ft) {
  n_col <- ncol(ft$body$dataset)
  ft <- flextable::theme_booktabs(ft)
  ft <- flextable::fontsize(ft, size = 9, part = "all")
  ft <- flextable::font(ft, fontname = "Times New Roman", part = "all")
  ft <- flextable::bold(ft, part = "header")
  ft <- flextable::align(ft, align = "center", part = "header")
  ft <- flextable::align(ft, j = 1L, align = "left", part = "body")
  if (n_col >= 2L) {
    ft <- flextable::align(ft, j = 2L:n_col, align = "center", part = "body")
  }
  flextable::autofit(ft, add_w = 0.08)
}

add_docx_tnr_par <- function(doc, text, font_size = 11) {
  body_add_fpar(
    doc,
    fpar(
      ftext(
        text,
        prop = fp_text(font.family = "Times New Roman", font.size = font_size)
      )
    )
  )
}

init_averted_docx <- function() {
  doc <- read_docx()
  doc <- add_docx_tnr_par(
    doc,
    paste0(
      "Tuberculosis intervention summaries: cumulative TB incidence cases and deaths averted vs baseline ",
      "(", cumulate_start_year, " to end year). ",
      "Averted = baseline minus intervention cumulative counts. ",
      "Cell format: P50. ",
      Sys.Date(), "."
    )
  )
  doc <- add_docx_tnr_par(doc, "")
  doc
}

append_averted_tables_to_docx <- function(
    doc,
    inc_averted,
    mort_averted,
    table_start = 1L,
    intervention_note = "Intervention: active case finding (active screening), 20% coverage.",
    scenario_models = acf_scenario_model_keys,
    row_labels = paste0("S", 1:6),
    footnote_lines = acf_scenario_footnote_lines) {
  if (!is.null(inc_averted) && nrow(inc_averted) > 0L) {
    ft_inc <- flextable(format_averted_wide_table(
      inc_averted,
      scenario_models = scenario_models,
      row_labels = row_labels
    )) %>%
      theme_sci_table()
    doc <- add_docx_tnr_par(
      doc,
      paste0(
        "Table ", table_start, ". Cumulative TB incidence cases averted vs baseline (",
        cumulate_start_year, " to 2030 / 2035 / 2050). ",
        intervention_note
      )
    )
    doc <- body_add_flextable(doc, ft_inc)
    if (length(footnote_lines) > 0L) {
      doc <- add_docx_tnr_par(doc, "Scenario definitions:")
      for (ln in footnote_lines) {
        doc <- add_docx_tnr_par(doc, ln)
      }
    }
    doc <- add_docx_tnr_par(doc, "")
  }

  if (!is.null(mort_averted) && nrow(mort_averted) > 0L) {
    ft_mort <- flextable(format_averted_wide_table(
      mort_averted,
      scenario_models = scenario_models,
      row_labels = row_labels
    )) %>%
      theme_sci_table()
    doc <- add_docx_tnr_par(
      doc,
      paste0(
        "Table ", table_start + 1L, ". Cumulative TB deaths averted vs baseline (",
        cumulate_start_year, " to 2030 / 2035 / 2050). ",
        intervention_note
      )
    )
    doc <- body_add_flextable(doc, ft_mort)
    if (length(footnote_lines) > 0L) {
      doc <- add_docx_tnr_par(doc, "Scenario definitions:")
      for (ln in footnote_lines) {
        doc <- add_docx_tnr_par(doc, ln)
      }
    }
  }

  doc
}

scenario_label_identity <- function(x) {
  as.character(x)
}

get_scenario_label_fn <- function(cfg) {
  if (!is.null(cfg$legend_label_map)) {
    make_scenario_label_fn(cfg$legend_label_map)
  } else if (identical(cfg$scenario_label_fn_name, "acf")) {
    map_scenario_label
  } else {
    scenario_label_identity
  }
}

make_reduction_line_plot <- function(
    reduction_df,
    outcome_label,
    y_label,
    scenario_levels,
    scenario_cols,
    title_text = NULL,
    ref_targets = NULL,
    show_ref_labels = TRUE,
    ref_label_y_adjust = NULL,
    ref_label_x_adjust = NULL,
    ref_label_x = 2026,
    legend.position = "top",
    base_size = 12,
    legend_ncol = 2L,
    end_years = c(2030L, 2035L, 2050L),
    x_breaks = NULL,
    point_years = NULL,
    x_year_lo = NULL,
    x_year_hi = NULL,
    y_lo = 20,
    y_hi = NULL,
    x_text_angle = 0,
    scenario_label_fn = map_scenario_label) {
  end_years <- as.integer(end_years)
  if (is.null(x_year_hi)) {
    x_year_hi <- max(end_years)
  }
  if (is.null(x_breaks)) {
    x_breaks <- end_years
  } else {
    x_breaks <- as.integer(x_breaks)
  }
  if (is.null(point_years)) {
    point_years <- end_years
  } else {
    point_years <- as.integer(point_years)
  }
  df_plot <- reduction_df %>%
    filter(outcome == outcome_label) %>%
    mutate(
      scenario = scenario_label_fn(model),
      end_year_num = as.integer(sub("^.*-", "", as.character(.data$period))),
      reduction_pct = -q50,
      err_lo = -q975,
      err_hi = -q025,
      scenario = factor(scenario, levels = scenario_levels)
    ) %>%
    filter(
      !is.na(scenario),
      !is.na(.data$end_year_num),
      .data$end_year_num %in% end_years
    ) %>%
    arrange(.data$scenario, .data$end_year_num)

  ref_vals <- unname(ref_targets)
  y_vals <- c(df_plot$err_lo, df_plot$err_hi, ref_vals)
  y_vals <- y_vals[is.finite(y_vals)]
  y_lo <- as.numeric(y_lo)[1]
  if (is.null(y_hi)) {
    y_hi <- max(y_vals, na.rm = TRUE)
    y_hi_lim <- ceiling((y_hi + 2) / 5) * 5
  } else {
    y_hi_lim <- as.numeric(y_hi)[1]
  }
  y_hi_lim <- max(y_hi_lim, y_lo + 5)
  y_breaks <- seq(y_lo, y_hi_lim, 5)
  if (is.null(x_year_lo)) {
    x_lo <- min(2026L, ref_label_x, min(df_plot$end_year_num, na.rm = TRUE))
  } else {
    x_lo <- as.integer(x_year_lo)
  }
  # Baseline: hollow triangle; other scenarios: filled circle
  shape_vals <- stats::setNames(
    ifelse(as.character(scenario_levels) == "Baseline", 2L, 16L),
    scenario_levels
  )
  df_pts <- df_plot %>%
    filter(.data$end_year_num %in% point_years)

  p <- ggplot(
    df_plot,
    aes(
      x = end_year_num,
      y = reduction_pct,
      color = scenario,
      shape = scenario,
      group = scenario
    )
  ) +
    geom_ribbon(
      aes(ymin = err_lo, ymax = err_hi, fill = scenario),
      alpha = burden_ribbon_alpha,
      colour = NA
    ) +
    geom_line(linewidth = 0.55) +
    geom_point(data = df_pts, size = 2.5, stroke = 0.9) +
    scale_color_manual(values = scenario_cols, breaks = scenario_levels, drop = FALSE, name = NULL) +
    scale_fill_manual(values = scenario_cols, breaks = scenario_levels, drop = FALSE, guide = "none") +
    scale_shape_manual(values = shape_vals, breaks = scenario_levels, drop = FALSE, name = NULL) +
    scale_y_continuous(
      y_label,
      limits = c(y_lo, y_hi_lim),
      breaks = y_breaks,
      expand = expansion(mult = c(0, 0))
    ) +
    scale_x_continuous(
      breaks = x_breaks,
      limits = c(x_lo, x_year_hi)
    ) +
    labs(title = title_text, x = "Year") +
    theme_lancet_calibration(legend.position = legend.position, base_size = base_size) +
    theme(plot.margin = margin(10, 14, 18, 14)) +
    guides(
      color = guide_legend(
        ncol = legend_ncol,
        byrow = TRUE,
        override.aes = list(linewidth = 0.55, size = 2.5, stroke = 0.9)
      ),
      shape = guide_legend(
        ncol = legend_ncol,
        byrow = TRUE
      )
    )

  if (!is.null(x_text_angle) && x_text_angle != 0) {
    p <- p + theme(
      axis.text.x = element_text(
        angle = x_text_angle,
        hjust = 1,
        vjust = 1
      )
    )
  }

  if (!is.null(ref_targets) && length(ref_targets) > 0L) {
    ref_ln_col <- "grey50"
    min_gap <- if (length(ref_vals) > 1L) {
      min(diff(sort(ref_vals)))
    } else {
      Inf
    }
    label_y_offset <- 0.04 * (y_hi_lim - y_lo)
    if (is.finite(min_gap) && min_gap < 2 * label_y_offset) {
      label_y_offset <- min_gap * 0.4
    }
    for (i in seq_along(ref_targets)) {
      ref_nm <- names(ref_targets)[i]
      y_adj <- 0
      if (!is.null(ref_label_y_adjust) && ref_nm %in% names(ref_label_y_adjust)) {
        y_adj <- ref_label_y_adjust[[ref_nm]]
      }
      p <- p + geom_hline(
        yintercept = ref_targets[[i]],
        linetype = "dashed",
        color = ref_ln_col,
        linewidth = 0.45
      )
      if (isTRUE(show_ref_labels) && !is.null(ref_nm)) {
        x_lab <- ref_label_x
        if (!is.null(ref_label_x_adjust) && ref_nm %in% names(ref_label_x_adjust)) {
          x_lab <- x_lab + ref_label_x_adjust[[ref_nm]]
        }
        p <- p + annotate(
          "text",
          x = x_lab,
          y = ref_targets[[i]] + label_y_offset + y_adj,
          label = ref_nm,
          hjust = 0,
          vjust = 0,
          size = base_size / .pt,
          colour = "black"
        )
      }
    }
  }

  p
}

cumulate_start_year <- 2015L

`%||%` <- function(x, y) if (is.null(x)) y else x

pull_cross_burden_rows <- function(plot_data_pfx, stem, csv_model, internal_key = NULL) {
  df <- read_csv_if_exists(paste0(plot_data_pfx, stem, ".csv"))
  if (is.null(df)) {
    return(NULL)
  }
  rows <- df[df$model == csv_model, , drop = FALSE]
  if (nrow(rows) == 0L) {
    return(rows)
  }
  if (!is.null(internal_key)) {
    rows$model <- internal_key
  }
  rows
}

pull_cross_reduction_rows <- function(
    plot_data_pfx,
    csv_model,
    internal_key = NULL,
    stem = "reduction_percent_burden") {
  df <- read_csv_if_exists(paste0(plot_data_pfx, stem, ".csv"))
  if (is.null(df)) {
    return(NULL)
  }
  rows <- df[df$model == csv_model, , drop = FALSE]
  if (nrow(rows) == 0L) {
    return(rows)
  }
  if (!is.null(internal_key)) {
    rows$model <- internal_key
  }
  rows
}

replot_cross_intervention_outputs <- function(output_name = other_output_name) {
  png_prefix <- "cross_"
  sc_plots <- list(p_ptb15 = NULL, p_facets = NULL)
  plot_data_pfx <- paste0("output/data/plot_data_", output_name, "_")
  plot_constants <- read_csv_if_exists(paste0(plot_data_pfx, "plot_constants.csv"))
  if (is.null(plot_constants)) {
    stop("plot_constants.csv not found for cross-intervention plot: ", output_name)
  }

  incidence_ref <- c(
    "2030 target" = plot_constants$incidence_2030_target[1],
    "2035 target" = plot_constants$incidence_2035_target[1]
  )
  mortality_ref <- c(
    plot_constants$mortality_2030_target[1],
    plot_constants$mortality_2035_target[1]
  )
  names(mortality_ref) <- c("2030 target", "2035 target")

  model_keys <- cross_compare_internal_keys
  raw_levels <- model_keys
  scenario_label_fn <- make_scenario_label_fn(cross_compare_legend_labels)
  acf20_plot_data_pfx <- paste0("output/data/plot_data_", acf20_output_name, "_")

  cat("Replotting cross-intervention outputs from ", plot_data_pfx, "\n", sep = "")

  # Prefer same-run ACF100 stem from acf20/docx output; else historical other_output ACF file
  acf100_inc_stem <- if (file.exists(paste0(acf20_plot_data_pfx, "incidence_acf100_by_scenario.csv"))) {
    list(pfx = acf20_plot_data_pfx, stem = "incidence_acf100_by_scenario")
  } else {
    list(pfx = plot_data_pfx, stem = "incidence_acf_by_scenario")
  }
  acf100_mort_stem <- if (file.exists(paste0(acf20_plot_data_pfx, "mortality_acf100_by_scenario.csv"))) {
    list(pfx = acf20_plot_data_pfx, stem = "mortality_acf100_by_scenario")
  } else {
    list(pfx = plot_data_pfx, stem = "mortality_acf_by_scenario")
  }
  acf100_sc_stem <- if (file.exists(paste0(acf20_plot_data_pfx, "subclinical_acf100_by_scenario.csv"))) {
    list(pfx = acf20_plot_data_pfx, stem = "subclinical_acf100_by_scenario")
  } else {
    list(pfx = plot_data_pfx, stem = "subclinical_acf_by_scenario")
  }

  incidence_cross <- bind_rows(
    pull_cross_burden_rows(acf20_plot_data_pfx, "incidence_acf_by_scenario", "Baseline"),
    pull_cross_burden_rows(
      acf100_inc_stem$pfx, acf100_inc_stem$stem, acf_s5_csv_model, "S5_100"
    ),
    pull_cross_burden_rows(
      acf20_plot_data_pfx, "incidence_acf_by_scenario", acf_s5_csv_model, "S5_20"
    ),
    pull_cross_burden_rows(
      plot_data_pfx, "incidence_tpt_vs_baseline", tpt_scenario_models[3]
    ),
    pull_cross_burden_rows(
      plot_data_pfx, "incidence_vac_v_i_vs_baseline", vac_v_i_scenario_models[3]
    ),
    pull_cross_burden_rows(
      plot_data_pfx, "incidence_vac_v_d_vs_baseline", vac_v_d_scenario_models[3]
    )
  )
  mortality_cross <- bind_rows(
    pull_cross_burden_rows(acf20_plot_data_pfx, "mortality_acf_by_scenario", "Baseline"),
    pull_cross_burden_rows(
      acf100_mort_stem$pfx, acf100_mort_stem$stem, acf_s5_csv_model, "S5_100"
    ),
    pull_cross_burden_rows(
      acf20_plot_data_pfx, "mortality_acf_by_scenario", acf_s5_csv_model, "S5_20"
    ),
    pull_cross_burden_rows(
      plot_data_pfx, "mortality_tpt_vs_baseline", tpt_scenario_models[3]
    ),
    pull_cross_burden_rows(
      plot_data_pfx, "mortality_vac_v_i_vs_baseline", vac_v_i_scenario_models[3]
    ),
    pull_cross_burden_rows(
      plot_data_pfx, "mortality_vac_v_d_vs_baseline", vac_v_d_scenario_models[3]
    )
  )

  inc_legend <- remap_burden_to_display(
    incidence_cross, raw_levels, cross_compare_colors, cross_compare_legend_labels
  )
  mort_legend <- remap_burden_to_display(
    mortality_cross, raw_levels, cross_compare_colors, cross_compare_legend_labels
  )
  incidence_quant <- prepare_burden_df(inc_legend$df, inc_legend$model_levels)
  mortality_quant <- prepare_burden_df(mort_legend$df, mort_legend$model_levels)
  plot_model_levels <- inc_legend$model_levels
  cols_compare <- inc_legend$cols

  incidence_zoom <- incidence_quant %>%
    filter(year >= acf_zoom_year_lo, year <= acf_zoom_year_hi)
  mortality_zoom <- mortality_quant %>%
    filter(year >= acf_zoom_year_lo, year <= acf_zoom_year_hi)
  inc_y <- zoom_y_limits(incidence_zoom, unname(incidence_ref), step = 10)
  mort_y <- zoom_y_limits(mortality_zoom, unname(mortality_ref), step = 2)

  p_incidence <- make_burden_plot(
    incidence_quant,
    cols_compare,
    plot_model_levels,
    "Tuberculosis incidence rate (per 100 000)",
    title_text = NULL,
    y_max = inc_y$y_max,
    y_breaks = inc_y$y_breaks,
    ref_targets = incidence_ref,
    show_ref_labels = TRUE,
    x_year_lo = acf_zoom_year_lo,
    x_year_hi = acf_zoom_year_hi,
    ref_annotate_x = acf_zoom_year_lo,
    ref_label_x_stagger_years = 0,
    ref_label_y_adjust = c("2030 target" = -1.5, "2035 target" = -1.5),
    legend.position = "top",
    base_size = 12
  ) +
    guides(
      color = guide_legend(
        ncol = 3L,
        byrow = TRUE,
        override.aes = list(linewidth = 0.55)
      )
    )
  p_mortality <- make_burden_plot(
    mortality_quant,
    cols_compare,
    plot_model_levels,
    "Tuberculosis mortality rate (per 100 000)",
    title_text = NULL,
    y_max = mort_y$y_max,
    y_breaks = mort_y$y_breaks,
    y_min = -0.35,
    ref_targets = mortality_ref,
    show_ref_labels = TRUE,
    x_year_lo = acf_zoom_year_lo,
    x_year_hi = acf_zoom_year_hi,
    ref_annotate_x = acf_zoom_year_lo,
    ref_label_x_stagger_years = 0,
    ref_label_y_adjust = c("2035 target" = -0.30),
    legend.position = "none",
    base_size = 12
  )

  legend_grob <- extract_legend_grob(
    p_incidence +
      theme(
        legend.position = "top",
        legend.direction = "horizontal",
        legend.justification = "center",
        legend.box.just = "center",
        legend.background = element_rect(fill = "white", colour = NA),
        legend.text = element_text(size = 11),
        legend.key.width = unit(0.75, "cm"),
        legend.margin = margin(t = 4, b = 2, l = 4, r = 4)
      )
  )
  p_incidence_no_legend <- p_incidence + theme(legend.position = "none")
  p_mortality_no_legend <- p_mortality +
    labs(tag = "(b)") +
    theme(
      plot.tag = element_text(face = "bold", size = 13),
      plot.tag.position = c(0.008, 0.99)
    )
  combined_plot <- plot_grid(
    legend_grob,
    plot_grid(
      p_incidence_no_legend,
      p_mortality_no_legend,
      ncol = 1,
      rel_heights = c(1, 1),
      labels = c("(a)", NULL),
      label_size = 13,
      label_fontface = "bold",
      label_x = 0.008,
      label_y = 0.98,
      hjust = 0,
      vjust = 1
    ),
    ncol = 1,
    rel_heights = c(0.16, 1)
  )

  save_plot_pdf(
    output_png_path("combined_incidence_mortality", png_prefix, output_name),
    plot = combined_plot,
    width = 12,
    height = 9,
    dpi = 300,
    bg = "white"
  )
  cat("Saved ", output_png_path("combined_incidence_mortality", png_prefix, output_name), "\n", sep = "")

  # Cross-intervention subclinical (A + B)
  subclinical_cross <- bind_rows(
    pull_cross_burden_rows(acf20_plot_data_pfx, "subclinical_acf_by_scenario", "Baseline"),
    pull_cross_burden_rows(
      acf100_sc_stem$pfx, acf100_sc_stem$stem, acf_s5_csv_model, "S5_100"
    ),
    pull_cross_burden_rows(
      acf20_plot_data_pfx, "subclinical_acf_by_scenario", acf_s5_csv_model, "S5_20"
    ),
    pull_cross_burden_rows(
      plot_data_pfx, "subclinical_tpt_vs_baseline", tpt_scenario_models[3]
    ),
    pull_cross_burden_rows(
      plot_data_pfx, "subclinical_vac_v_i_vs_baseline", vac_v_i_scenario_models[3]
    ),
    pull_cross_burden_rows(
      plot_data_pfx, "subclinical_vac_v_d_vs_baseline", vac_v_d_scenario_models[3]
    )
  )
  if (!is.null(subclinical_cross) && nrow(subclinical_cross) > 0L) {
    sc_cross_legend <- remap_burden_to_display(
      subclinical_cross,
      raw_levels,
      cross_compare_colors,
      strip_age15_from_legend_map(cross_compare_legend_labels)
    )
    sc_cross_df <- prepare_burden_df(sc_cross_legend$df, sc_cross_legend$model_levels)
    sc_plots <- save_subclinical_plots(
      sc_cross_df,
      sc_cross_legend$cols,
      sc_cross_legend$model_levels,
      png_prefix,
      output_name,
      legend_ncol = 3L,
      ptb15_y_label = "Asymptomatic proportion",
      facet_y_label = "Asymptomatic proportion",
      facet_panel_labels = scTB_panel_labels_asymptomatic,
      facet_keep = "ptb_15+"
    )
  } else {
    warning(
      "Cross subclinical CSVs missing; re-run npi.R to generate yearly subclinical outputs."
    )
    sc_plots <- list(p_ptb15 = NULL, p_facets = NULL)
  }

  acf100_red <- if (file.exists(paste0(acf20_plot_data_pfx, "reduction_percent_burden_acf100.csv"))) {
    list(pfx = acf20_plot_data_pfx, stem = "reduction_percent_burden_acf100")
  } else {
    list(pfx = plot_data_pfx, stem = "reduction_percent_burden")
  }
  reduction_all <- bind_rows(
    pull_cross_reduction_rows(acf20_plot_data_pfx, "Baseline", stem = "reduction_percent_burden"),
    pull_cross_reduction_rows(
      acf100_red$pfx, acf_s5_csv_model, "S5_100", stem = acf100_red$stem
    ),
    pull_cross_reduction_rows(
      acf20_plot_data_pfx, acf_s5_csv_model, "S5_20", stem = "reduction_percent_burden"
    ),
    pull_cross_reduction_rows(plot_data_pfx, tpt_scenario_models[3]),
    pull_cross_reduction_rows(plot_data_pfx, vac_v_i_scenario_models[3]),
    pull_cross_reduction_rows(plot_data_pfx, vac_v_d_scenario_models[3])
  )
  if (!is.null(reduction_all) && nrow(reduction_all) > 0L) {
    reduction_all <- reduction_all %>%
      filter(model %in% model_keys)
  }

  incidence_reduction_ref <- c("2030 target" = 80, "2035 target" = 90)
  mortality_reduction_ref <- c("2030 target" = 90, "2035 target" = 95)
  reduction_components <- NULL

  if (!is.null(reduction_all) && nrow(reduction_all) > 0L) {
    reduction_scenario_levels <- scenario_label_fn(model_keys)

    p_red_inc <- make_reduction_line_plot(
      reduction_all,
      "TB incidence",
      "TB incidence: percent decline vs 2015 (%)",
      reduction_scenario_levels,
      cols_compare,
      title_text = "TB incidence: percent decline in annual rate vs 2015",
      ref_targets = incidence_reduction_ref,
      ref_label_y_adjust = c("2030 target" = -2, "2035 target" = -2),
      ref_label_x = 2026,
      legend.position = "top",
      scenario_label_fn = scenario_label_fn
    )
    p_red_mort <- make_reduction_line_plot(
      reduction_all,
      "TB mortality",
      "TB mortality: percent decline vs 2015 (%)",
      reduction_scenario_levels,
      cols_compare,
      title_text = "TB mortality: percent decline in annual rate vs 2015",
      ref_targets = mortality_reduction_ref,
      ref_label_y_adjust = c("2030 target" = -1, "2035 target" = -1),
      ref_label_x = 2026,
      legend.position = "top",
      scenario_label_fn = scenario_label_fn
    )

    legend_red_grob <- extract_legend_grob(
      p_red_inc +
        theme(
          legend.position = "top",
          legend.direction = "horizontal",
          legend.justification = "center",
          legend.box.just = "center",
          legend.background = element_rect(fill = "white", colour = NA),
          legend.text = element_text(size = 11),
          legend.key.width = unit(0.75, "cm"),
          legend.margin = margin(t = 4, b = 2, l = 4, r = 4)
        )
    )
    red_legend_rel_h <- 0.22
    reduction_components <- list(
      p_red_inc = p_red_inc,
      p_red_mort = p_red_mort,
      legend_red_grob = legend_red_grob,
      legend_rel_h = red_legend_rel_h
    )
    combined_reduction_plot <- combine_reduction_inc_mort_plot(
      p_red_inc,
      p_red_mort,
      legend_red_grob,
      panel_labels = c("(a)", "(b)"),
      legend_rel_h = red_legend_rel_h
    )

    save_plot_pdf(
      output_png_path("reduction_percent_incidence_bar", png_prefix, output_name),
      plot = p_red_inc,
      width = 12,
      height = 8.5,
      dpi = 300,
      bg = "white"
    )
    save_plot_pdf(
      output_png_path("reduction_percent_mortality_bar", png_prefix, output_name),
      plot = p_red_mort,
      width = 12,
      height = 8.5,
      dpi = 300,
      bg = "white"
    )
    save_plot_pdf(
      output_png_path("combined_reduction_percent", png_prefix, output_name),
      plot = combined_reduction_plot,
      width = 14,
      height = 7.5,
      dpi = 300,
      bg = "white"
    )
    cat(
      "Saved ",
      output_png_path("reduction_percent_incidence_bar", png_prefix, output_name), ", ",
      output_png_path("reduction_percent_mortality_bar", png_prefix, output_name), ", and ",
      output_png_path("combined_reduction_percent", png_prefix, output_name), "\n",
      sep = ""
    )
  } else {
    warning("reduction_percent_burden.csv not found or empty for cross-intervention plot.")
  }

  invisible(list(
    reduction_components = reduction_components,
    sc_plots = sc_plots
  ))
}

replot_intervention_outputs <- function(cfg) {
  output_name <- cfg$output_name
  png_prefix <- cfg$png_prefix
  plot_data_pfx <- paste0("output/data/plot_data_", output_name, "_")
  plot_constants <- read_csv_if_exists(paste0(plot_data_pfx, "plot_constants.csv"))
  if (is.null(plot_constants)) {
    stop("plot_constants.csv not found for output_name = ", output_name)
  }

  as_flag <- function(x) isTRUE(x) || identical(as.character(x), "TRUE")

  if (!is.null(cfg$require_flag)) {
    run_flag <- as_flag(plot_constants[[cfg$require_flag]][1])
    if (!run_flag) {
      warning(
        "plot_constants indicates ", cfg$require_flag, " = FALSE for output_name = ", output_name,
        "; skipping."
      )
      return(list(inc_averted = NULL, mort_averted = NULL))
    }
  }

  incidence_ref <- c(
    "2030 target" = plot_constants$incidence_2030_target[1],
    "2035 target" = plot_constants$incidence_2035_target[1]
  )
  mortality_ref <- c(
    plot_constants$mortality_2030_target[1],
    plot_constants$mortality_2035_target[1]
  )
  names(mortality_ref) <- c("2030 target", "2035 target")

  scenario_label_fn <- get_scenario_label_fn(cfg)

  cat(
    "Replotting ", png_prefix, " outputs from ", plot_data_pfx, "\n",
    sep = ""
  )

  incidence_quant <- read_csv_if_exists(paste0(plot_data_pfx, cfg$incidence_stem, ".csv"))
  mortality_quant <- read_csv_if_exists(paste0(plot_data_pfx, cfg$mortality_stem, ".csv"))
  if (is.null(incidence_quant) || nrow(incidence_quant) == 0L) {
    warning("Incidence data not found for ", output_name, " (", cfg$incidence_stem, "); skipping.")
    return(list(inc_averted = NULL, mort_averted = NULL))
  }

  plot_model_levels <- unique(incidence_quant$model)
  if ("Baseline" %in% plot_model_levels) {
    plot_model_levels <- c("Baseline", setdiff(plot_model_levels, "Baseline"))
  }
  cols_compare <- colors_for_model_levels(
    plot_model_levels,
    intervention_hex = cfg$intervention_hex %||% NULL,
    scenario_color_offset = cfg$scenario_color_offset %||% 0L
  )

  incidence_quant <- prepare_burden_df(incidence_quant, plot_model_levels)
  mortality_quant <- prepare_burden_df(mortality_quant, plot_model_levels)

  if (!is.null(cfg$legend_label_map)) {
    inc_legend <- remap_burden_to_display(
      incidence_quant, plot_model_levels, cols_compare, cfg$legend_label_map
    )
    mort_legend <- remap_burden_to_display(
      mortality_quant, plot_model_levels, cols_compare, cfg$legend_label_map
    )
    incidence_quant <- inc_legend$df
    mortality_quant <- mort_legend$df
    plot_model_levels <- inc_legend$model_levels
    cols_compare <- inc_legend$cols
    incidence_quant <- prepare_burden_df(incidence_quant, plot_model_levels)
    mortality_quant <- prepare_burden_df(mortality_quant, plot_model_levels)
  }

  incidence_zoom <- incidence_quant %>%
    filter(year >= acf_zoom_year_lo, year <= acf_zoom_year_hi)
  mortality_zoom <- mortality_quant %>%
    filter(year >= acf_zoom_year_lo, year <= acf_zoom_year_hi)
  inc_y <- zoom_y_limits(incidence_zoom, unname(incidence_ref), step = 10)
  mort_y <- zoom_y_limits(mortality_zoom, unname(mortality_ref), step = 2)

  p_incidence <- make_burden_plot(
    incidence_quant,
    cols_compare,
    plot_model_levels,
    "Tuberculosis incidence rate (per 100 000)",
    title_text = NULL,
    y_max = inc_y$y_max,
    y_breaks = inc_y$y_breaks,
    ref_targets = incidence_ref,
    show_ref_labels = TRUE,
    x_year_lo = acf_zoom_year_lo,
    x_year_hi = acf_zoom_year_hi,
    ref_annotate_x = acf_zoom_year_lo,
    ref_label_x_stagger_years = 0,
    ref_label_y_adjust = c("2030 target" = -1.5, "2035 target" = -1.5),
    legend.position = "top",
    base_size = 12
  ) +
    guides(
      color = guide_legend(
        ncol = cfg$legend_ncol,
        byrow = TRUE,
        override.aes = list(linewidth = 0.55)
      )
    )
  p_mortality <- make_burden_plot(
    mortality_quant,
    cols_compare,
    plot_model_levels,
    "Tuberculosis mortality rate (per 100 000)",
    title_text = NULL,
    y_max = mort_y$y_max,
    y_breaks = mort_y$y_breaks,
    y_min = -0.35,
    ref_targets = mortality_ref,
    show_ref_labels = TRUE,
    x_year_lo = acf_zoom_year_lo,
    x_year_hi = acf_zoom_year_hi,
    ref_annotate_x = acf_zoom_year_lo,
    ref_label_x_stagger_years = 0,
    # Place 2035 label in the extended region below the 0.15 target line
    ref_label_y_adjust = c("2035 target" = -0.30),
    legend.position = "none",
    base_size = 12
  )

  legend_grob <- extract_legend_grob(
    p_incidence +
      theme(
        legend.position = "top",
        legend.direction = "horizontal",
        legend.justification = "center",
        legend.box.just = "center",
        legend.background = element_rect(fill = "white", colour = NA),
        legend.text = element_text(size = 11),
        legend.key.width = unit(0.75, "cm"),
        legend.margin = margin(t = 4, b = 2, l = 4, r = 4)
      )
  )
  # Extra top margin so (a)/(b) sit above axis titles
  panel_top_margin <- theme(plot.margin = margin(22, 10, 10, 10))
  p_incidence_no_legend <- p_incidence + theme(legend.position = "none") + panel_top_margin
  p_mortality_no_legend <- p_mortality + theme(legend.position = "none") + panel_top_margin
  legend_rel_h <- if (!is.null(cfg$legend_ncol) && cfg$legend_ncol <= 3L) 0.30 else 0.22
  p_panels <- plot_grid(
    p_incidence_no_legend,
    p_mortality_no_legend,
    ncol = 1,
    rel_heights = c(1, 1),
    labels = c("(a)", "(b)"),
    label_size = 13,
    label_fontface = "bold",
    label_x = 0.008,
    label_y = 1.015,
    hjust = 0,
    vjust = 0
  )
  combined_plot <- if (is.null(legend_grob)) {
    p_panels
  } else {
    plot_grid(
      legend_grob,
      p_panels,
      ncol = 1,
      rel_heights = c(legend_rel_h, 1)
    )
  }

  save_plot_pdf(
    output_png_path("combined_incidence_mortality", png_prefix, output_name),
    plot = combined_plot,
    width = 12,
    height = 9,
    dpi = 300,
    bg = "white"
  )
  cat("Saved ", output_png_path("combined_incidence_mortality", png_prefix, output_name), "\n", sep = "")

  # Subclinical proportion plots (A: ptb ≥15; B: all type×age facets)
  sc_plots <- list(p_ptb15 = NULL, p_facets = NULL)
  if (!is.null(cfg$subclinical_stem)) {
    sc_quant <- read_csv_if_exists(paste0(plot_data_pfx, cfg$subclinical_stem, ".csv"))
    if (!is.null(sc_quant) && nrow(sc_quant) > 0L) {
      sc_levels_raw <- unique(as.character(sc_quant$model))
      if ("Baseline" %in% sc_levels_raw) {
        sc_levels_raw <- c("Baseline", setdiff(sc_levels_raw, "Baseline"))
      }
      sc_cols <- colors_for_model_levels(sc_levels_raw, cfg$intervention_hex)
      if (!is.null(cfg$legend_label_map)) {
        sc_legend <- remap_burden_to_display(
          sc_quant,
          sc_levels_raw,
          sc_cols,
          strip_age15_from_legend_map(cfg$legend_label_map)
        )
        sc_quant <- sc_legend$df
        sc_levels_raw <- sc_legend$model_levels
        sc_cols <- sc_legend$cols
      }
      sc_quant <- prepare_burden_df(sc_quant, sc_levels_raw)
      sc_plots <- save_subclinical_plots(
        sc_quant,
        sc_cols,
        sc_levels_raw,
        png_prefix,
        output_name,
        legend_ncol = cfg$legend_ncol %||% 4L,
        ptb15_y_label = cfg$ptb15_y_label %||% "Asymptomatic proportion"
      )
    } else {
      warning(
        "Subclinical CSV not found for ", output_name, " (", cfg$subclinical_stem,
        "); re-run npi.R to generate yearly subclinical outputs."
      )
    }
  }

  inc_averted <- filter_averted_by_models(
    read_csv_if_exists(paste0(
      plot_data_pfx,
      cfg$averted_inc_stem %||% "cumulative_incidence_cases_averted",
      ".csv"
    )),
    cfg$intervention_models
  )
  mort_averted <- filter_averted_by_models(
    read_csv_if_exists(paste0(
      plot_data_pfx,
      cfg$averted_mort_stem %||% "cumulative_tb_deaths_averted",
      ".csv"
    )),
    cfg$intervention_models
  )
  reduction_all <- read_csv_if_exists(paste0(
    plot_data_pfx,
    cfg$reduction_stem %||% "reduction_percent_burden",
    ".csv"
  ))
  if (!is.null(reduction_all) && nrow(reduction_all) > 0L) {
    reduction_all <- reduction_all %>%
      filter(model %in% c("Baseline", cfg$intervention_models))
  }

  reduction_scenario_levels <- c(
    scenario_label_fn("Baseline"),
    scenario_label_fn(cfg$intervention_models)
  )
  incidence_reduction_ref <- c(
    "2030 target" = 80,
    "2035 target" = 90
  )
  mortality_reduction_ref <- c(
    "2030 target" = 90,
    "2035 target" = 95
  )

  reduction_components <- NULL
  if (!is.null(reduction_all) && nrow(reduction_all) > 0L) {
    red_legend_ncol <- cfg$reduction_legend_ncol %||% cfg$legend_ncol %||% 2L
    p_red_inc <- make_reduction_line_plot(
      reduction_all,
      "TB incidence",
      "TB incidence: percent decline vs 2015 (%)",
      reduction_scenario_levels,
      cols_compare,
      title_text = "TB incidence: percent decline in annual rate vs 2015",
      ref_targets = incidence_reduction_ref,
      ref_label_y_adjust = c("2030 target" = -2, "2035 target" = -2),
      ref_label_x = 2026,
      legend.position = "top",
      legend_ncol = red_legend_ncol,
      scenario_label_fn = scenario_label_fn
    )
    p_red_mort <- make_reduction_line_plot(
      reduction_all,
      "TB mortality",
      "TB mortality: percent decline vs 2015 (%)",
      reduction_scenario_levels,
      cols_compare,
      title_text = "TB mortality: percent decline in annual rate vs 2015",
      ref_targets = mortality_reduction_ref,
      ref_label_y_adjust = c("2030 target" = -1, "2035 target" = -1),
      ref_label_x = 2026,
      legend.position = "top",
      legend_ncol = red_legend_ncol,
      scenario_label_fn = scenario_label_fn
    )

    legend_red_grob <- extract_legend_grob(
      p_red_inc +
        theme(
          legend.position = "top",
          legend.direction = "horizontal",
          legend.justification = "center",
          legend.box.just = "center",
          legend.background = element_rect(fill = "white", colour = NA),
          legend.text = element_text(size = 11),
          legend.key.width = unit(0.75, "cm"),
          legend.margin = margin(t = 4, b = 2, l = 4, r = 4)
        )
    )
    red_legend_rel_h <- if (red_legend_ncol <= 3L) 0.30 else 0.22
    reduction_components <- list(
      p_red_inc = p_red_inc,
      p_red_mort = p_red_mort,
      legend_red_grob = legend_red_grob,
      legend_rel_h = red_legend_rel_h
    )
    combined_reduction_plot <- combine_reduction_inc_mort_plot(
      p_red_inc,
      p_red_mort,
      legend_red_grob,
      panel_labels = c("(a)", "(b)"),
      legend_rel_h = red_legend_rel_h
    )

    save_plot_pdf(
      output_png_path("reduction_percent_incidence_bar", png_prefix, output_name),
      plot = p_red_inc,
      width = 12,
      height = 8.5,
      dpi = 300,
      bg = "white"
    )
    save_plot_pdf(
      output_png_path("reduction_percent_mortality_bar", png_prefix, output_name),
      plot = p_red_mort,
      width = 12,
      height = 8.5,
      dpi = 300,
      bg = "white"
    )
    save_plot_pdf(
      output_png_path("combined_reduction_percent", png_prefix, output_name),
      plot = combined_reduction_plot,
      width = 14,
      height = 7.5,
      dpi = 300,
      bg = "white"
    )
    cat(
      "Saved ",
      output_png_path("reduction_percent_incidence_bar", png_prefix, output_name), ", ",
      output_png_path("reduction_percent_mortality_bar", png_prefix, output_name), ", and ",
      output_png_path("combined_reduction_percent", png_prefix, output_name), "\n",
      sep = ""
    )
  } else {
    warning(
      "reduction_percent_burden.csv not found or empty for ", output_name,
      " (", png_prefix, "); reduction line charts skipped."
    )
  }

  list(
    inc_averted = inc_averted,
    mort_averted = mort_averted,
    reduction_components = reduction_components,
    sc_plots = sc_plots
  )
}

# First calendar year when median-path decline vs start_year reaches target_decline_pct
first_year_reaching_decline_pct <- function(
    yearly_df,
    target_decline_pct,
    start_year = cumulate_start_year) {
  if (is.null(yearly_df) || nrow(yearly_df) == 0L) {
    return(NA_integer_)
  }
  if (!all(c("year", "q50") %in% names(yearly_df))) {
    return(NA_integer_)
  }
  start <- yearly_df[yearly_df$year == start_year, , drop = FALSE]
  if (nrow(start) != 1L || !(is.finite(start$q50[1]) && start$q50[1] > 0)) {
    return(NA_integer_)
  }
  rate0 <- start$q50[1]
  yrs <- sort(unique(yearly_df$year[yearly_df$year >= start_year]))
  for (yr in yrs) {
    rate <- yearly_df$q50[yearly_df$year == yr][1]
    if (!is.finite(rate)) {
      next
    }
    decline_pct <- -100 * (rate - rate0) / rate0
    if (is.finite(decline_pct) && decline_pct >= target_decline_pct) {
      return(as.integer(yr))
    }
  }
  NA_integer_
}

annotate_reduction_target_reach_year <- function(
    p,
    reach_year,
    line_color,
    label_y = 50,
    label_prefix = NULL,
    year_only = TRUE,
    base_size = 12,
    x_nudge = NULL,
    x_year_hi = 2100L,
    hjust_lab = NULL,
    vjust_lab = 0.5) {
  if (is.null(reach_year) || length(reach_year) == 0L || is.na(reach_year)) {
    return(p)
  }
  # Place label left of the line when near the right edge to avoid clipping
  if (is.null(x_nudge)) {
    x_nudge <- if (reach_year > (x_year_hi - 25L)) -1.5 else 1.5
  }
  if (is.null(hjust_lab)) {
    hjust_lab <- if (x_nudge < 0) 1 else if (x_nudge == 0) 0.5 else 0
  }
  lab <- if (isTRUE(year_only) || is.null(label_prefix)) {
    as.character(reach_year)
  } else {
    paste0(label_prefix, " ", reach_year)
  }
  p +
    geom_vline(
      xintercept = reach_year,
      linetype = "dotted",
      colour = line_color,
      linewidth = 0.55
    ) +
    annotate(
      "text",
      x = reach_year + x_nudge,
      y = label_y,
      label = lab,
      hjust = hjust_lab,
      vjust = vjust_lab,
      size = base_size / .pt,
      colour = line_color,
      fontface = "bold"
    )
}

# Baseline reduction % from yearly quantile rate series (combo zero-intervention baseline to 2100)
reduction_rows_from_yearly_quant <- function(
    yearly_df,
    outcome_label,
    model = "Baseline",
    end_years = c(2030L, 2035L, 2050L, 2075L, 2100L),
    start_year = cumulate_start_year) {
  if (is.null(yearly_df) || nrow(yearly_df) == 0L) {
    return(NULL)
  }
  need <- c("year", "q025", "q50", "q975")
  if (!all(need %in% names(yearly_df))) {
    return(NULL)
  }
  start <- yearly_df[yearly_df$year == start_year, , drop = FALSE]
  if (nrow(start) != 1L || !(is.finite(start$q50[1]) && start$q50[1] > 0)) {
    return(NULL)
  }
  rows <- lapply(as.integer(end_years), function(ey) {
    end <- yearly_df[yearly_df$year == ey, , drop = FALSE]
    if (nrow(end) != 1L) {
      return(NULL)
    }
    # Median-path % change vs start year (sign matches npi.R: negative = decline)
    red50 <- 100 * (end$q50[1] - start$q50[1]) / start$q50[1]
    red025 <- 100 * (end$q025[1] - start$q025[1]) / start$q025[1]
    red975 <- 100 * (end$q975[1] - start$q975[1]) / start$q975[1]
    if (!is.finite(red025) || !is.finite(red975)) {
      red025 <- red50
      red975 <- red50
    }
    data.frame(
      period = paste0(start_year, "-", ey),
      model = model,
      q025 = red025,
      q50 = red50,
      q975 = red975,
      outcome = outcome_label,
      stringsAsFactors = FALSE
    )
  })
  dplyr::bind_rows(rows)
}

replot_combo_s5_tpt15_vac15_reduction <- function(output_name = other_output_name) {
  png_prefix <- "combo_"
  plot_data_pfx <- paste0("output/data/plot_data_", output_name, "_")
  combo_mark_years <- c(2030L, 2035L, 2050L, 2075L, 2100L)
  # Decline still vs 2015; draw series only from 2030 onward
  combo_plot_years <- seq.int(2030L, 2100L)

  combo_red <- read_csv_if_exists(paste0(plot_data_pfx, "combo_S5_reduction_percent.csv"))
  if (is.null(combo_red) || nrow(combo_red) == 0L) {
    warning(
      "combo_S5_reduction_percent.csv not found for ", output_name,
      "; skipping combo S5+TPT15+vac15 reduction plot."
    )
    return(invisible(FALSE))
  }

  combo_key_model <- unique(
    combo_red$model[combo_red$tpt_idx == 3L & combo_red$vac_idx == 3L]
  )
  if (length(combo_key_model) == 0L) {
    warning("No tpt_idx=3 & vac_idx=3 rows in combo reduction CSV; skipping.")
    return(invisible(FALSE))
  }
  combo_key_model <- combo_key_model[1L]
  combo_display <- "Combined intervention"

  base_inc <- read_csv_if_exists(paste0(plot_data_pfx, "combo_S5_incidence_baseline.csv"))
  base_mort <- read_csv_if_exists(paste0(plot_data_pfx, "combo_S5_mortality_baseline.csv"))
  combo_inc_yearly <- read_csv_if_exists(
    paste0(plot_data_pfx, "combo_S5_incidence_by_combination.csv")
  )
  combo_mort_yearly <- read_csv_if_exists(
    paste0(plot_data_pfx, "combo_S5_mortality_by_combination.csv")
  )
  if (!is.null(combo_inc_yearly)) {
    combo_inc_yearly <- combo_inc_yearly[
      combo_inc_yearly$model == combo_key_model, ,
      drop = FALSE
    ]
  }
  if (!is.null(combo_mort_yearly)) {
    combo_mort_yearly <- combo_mort_yearly[
      combo_mort_yearly$model == combo_key_model, ,
      drop = FALSE
    ]
  }

  # Yearly decline % (same formula as npi.R) so curve matches target-reach year
  base_rows <- dplyr::bind_rows(
    reduction_rows_from_yearly_quant(
      base_inc, "TB incidence", end_years = combo_plot_years
    ),
    reduction_rows_from_yearly_quant(
      base_mort, "TB mortality", end_years = combo_plot_years
    )
  )
  combo_rows <- dplyr::bind_rows(
    reduction_rows_from_yearly_quant(
      combo_inc_yearly, "TB incidence",
      model = "Combo_S5_TPT15_Vac15", end_years = combo_plot_years
    ),
    reduction_rows_from_yearly_quant(
      combo_mort_yearly, "TB mortality",
      model = "Combo_S5_TPT15_Vac15", end_years = combo_plot_years
    )
  )
  if (is.null(base_rows) || nrow(base_rows) == 0L ||
      is.null(combo_rows) || nrow(combo_rows) == 0L) {
    warning("Yearly combo/baseline reduction unavailable; skipping combo reduction plot.")
    return(invisible(FALSE))
  }

  reduction_all <- dplyr::bind_rows(base_rows, combo_rows)
  legend_map <- c(
    "Baseline" = "Baseline",
    "Combo_S5_TPT15_Vac15" = combo_display
  )
  scenario_levels <- unname(legend_map)
  scenario_cols <- stats::setNames(
    c(baseline_color, "#0072B2"),
    scenario_levels
  )
  m_raw <- as.character(reduction_all$model)
  m_mapped <- unname(legend_map[m_raw])
  m_mapped[is.na(m_mapped)] <- m_raw[is.na(m_mapped)]
  reduction_all$model <- m_mapped

  incidence_reduction_ref <- c("2030 target" = 80, "2035 target" = 90)
  mortality_reduction_ref <- c("2030 target" = 90, "2035 target" = 95)

  cat(
    "Replotting combo S5+TPT15+vac15 reduction (yearly) from ", plot_data_pfx, "\n",
    "  combo CSV model: ", combo_key_model, "\n",
    sep = ""
  )

  reach_inc_base <- first_year_reaching_decline_pct(
    base_inc, incidence_reduction_ref[["2035 target"]]
  )
  reach_inc_combo <- first_year_reaching_decline_pct(
    combo_inc_yearly, incidence_reduction_ref[["2035 target"]]
  )
  reach_mort_base <- first_year_reaching_decline_pct(
    base_mort, mortality_reduction_ref[["2035 target"]]
  )
  reach_mort_combo <- first_year_reaching_decline_pct(
    combo_mort_yearly, mortality_reduction_ref[["2035 target"]]
  )
  cat(
    "  2035-target reach year — incidence: Baseline=",
    ifelse(is.na(reach_inc_base), "NA", reach_inc_base),
    ", Combo=",
    ifelse(is.na(reach_inc_combo), "NA", reach_inc_combo),
    "; mortality: Baseline=",
    ifelse(is.na(reach_mort_base), "NA", reach_mort_base),
    ", Combo=",
    ifelse(is.na(reach_mort_combo), "NA", reach_mort_combo),
    "\n",
    sep = ""
  )

  # Target labels shifted down; reach-year labels sit on the x-axis
  p_red_inc <- make_reduction_line_plot(
    reduction_all,
    "TB incidence",
    "TB incidence: percent decline vs 2015 (%)",
    scenario_levels,
    scenario_cols,
    title_text = "TB incidence: percent decline in annual rate vs 2015",
    ref_targets = incidence_reduction_ref,
    ref_label_y_adjust = c("2030 target" = -2, "2035 target" = -2),
    ref_label_x_adjust = c("2030 target" = 0, "2035 target" = 0),
    ref_label_x = 2032,
    legend.position = "top",
    legend_ncol = 2L,
    end_years = combo_plot_years,
    x_breaks = combo_mark_years,
    point_years = combo_mark_years,
    x_year_lo = 2030L,
    x_year_hi = 2100L,
    y_lo = 30,
    y_hi = 100,
    x_text_angle = 35,
    scenario_label_fn = identity
  )
  p_red_inc <- annotate_reduction_target_reach_year(
    p_red_inc,
    reach_inc_base,
    line_color = scenario_cols[["Baseline"]],
    label_y = 35,
    year_only = TRUE,
    x_nudge = 0,
    vjust_lab = 0
  )
  p_red_inc <- annotate_reduction_target_reach_year(
    p_red_inc,
    reach_inc_combo,
    line_color = scenario_cols[[combo_display]],
    label_y = 35,
    year_only = TRUE,
    x_nudge = 2.5,
    vjust_lab = 0
  )

  p_red_mort <- make_reduction_line_plot(
    reduction_all,
    "TB mortality",
    "TB mortality: percent decline vs 2015 (%)",
    scenario_levels,
    scenario_cols,
    title_text = "TB mortality: percent decline in annual rate vs 2015",
    ref_targets = mortality_reduction_ref,
    ref_label_y_adjust = c("2030 target" = -1, "2035 target" = -1),
    ref_label_x_adjust = c("2030 target" = 0, "2035 target" = 0),
    ref_label_x = 2032,
    legend.position = "top",
    legend_ncol = 2L,
    end_years = combo_plot_years,
    x_breaks = combo_mark_years,
    point_years = combo_mark_years,
    x_year_lo = 2030L,
    x_year_hi = 2100L,
    y_lo = 50,
    y_hi = 100,
    x_text_angle = 35,
    scenario_label_fn = identity
  )
  p_red_mort <- annotate_reduction_target_reach_year(
    p_red_mort,
    reach_mort_base,
    line_color = scenario_cols[["Baseline"]],
    label_y = 55,
    year_only = TRUE,
    x_nudge = 0,
    vjust_lab = 0
  )
  p_red_mort <- annotate_reduction_target_reach_year(
    p_red_mort,
    reach_mort_combo,
    line_color = scenario_cols[[combo_display]],
    label_y = 55,
    year_only = TRUE,
    x_nudge = 2.5,
    vjust_lab = 0
  )

  legend_red_grob <- extract_legend_grob(
    p_red_inc +
      guides(
        color = guide_legend(nrow = 1, ncol = 2, byrow = TRUE),
        shape = guide_legend(nrow = 1, ncol = 2, byrow = TRUE)
      ) +
      theme(
        legend.position = "top",
        legend.direction = "horizontal",
        legend.justification = "center",
        legend.box.just = "center",
        legend.background = element_rect(fill = "white", colour = NA),
        legend.text = element_text(size = 11),
        legend.key.width = unit(0.75, "cm"),
        legend.margin = margin(t = 4, b = 2, l = 4, r = 4)
      )
  )
  p_red_panels <- plot_grid(
    p_red_inc + labs(title = NULL) + theme(legend.position = "none"),
    p_red_mort + labs(title = NULL) + theme(legend.position = "none"),
    ncol = 2,
    rel_widths = c(1, 1),
    labels = c("(a)", "(b)"),
    label_size = 13,
    label_fontface = "bold",
    label_x = 0.008,
    label_y = 0.98,
    hjust = 0,
    vjust = 1
  )
  combined_reduction_plot <- if (is.null(legend_red_grob)) {
    p_red_panels
  } else {
    plot_grid(
      legend_red_grob,
      p_red_panels,
      ncol = 1,
      rel_heights = c(0.14, 1)
    )
  }

  out_stem <- "S5_tpt15_vac15_reduction_percent"
  save_plot_pdf(
    output_png_path(out_stem, png_prefix, output_name),
    plot = combined_reduction_plot,
    width = 14,
    height = 7.5,
    dpi = 300,
    bg = "white"
  )
  cat("Saved ", output_png_path(out_stem, png_prefix, output_name), "\n", sep = "")
  # Manuscript Figure 4 (combined intervention): PDF + PNG
  fig4_pdf <- file.path(manuscript_figure_dir, "Figure 4.pdf")
  fig4_png <- file.path(manuscript_figure_dir, "Figure 4.png")
  ggsave_vector_pdf(fig4_pdf, combined_reduction_plot, width = 14, height = 7.5)
  save_plot_png(fig4_png, combined_reduction_plot, width = 14, height = 7.5, dpi = 300)
  cat("Saved ", fig4_pdf, " and ", fig4_png, "\n", sep = "")
  invisible(TRUE)
}

# Annual incidence/mortality count bar charts (from npi.R cross CSVs)
counts_bar_output_name <- "5run"
counts_bar_year_lo <- 2015L
counts_bar_year_hi <- 2050L
counts_bar_year_step <- 2L

replot_annual_inc_mort_count_bars <- function(
    output_name = counts_bar_output_name,
    year_lo = counts_bar_year_lo,
    year_hi = counts_bar_year_hi,
    year_step = counts_bar_year_step) {
  outcome_levels <- c("Incident TB cases", "TB deaths")
  outcome_colors <- c(
    "Incident TB cases" = "#0072B2",
    "TB deaths" = "#D55E00"
  )
  display_years <- seq.int(as.integer(year_lo), as.integer(year_hi), by = as.integer(year_step))

  # Short facet labels for CSV model strings from npi.R cross outputs
  model_display <- c(
    "Baseline" = "Baseline",
    "S5: CAD-assisted CXR (ACF 20%)" = "S5 ACF 20%",
    "S5: CAD-assisted CXR (ACF 100%)" = "S5 ACF 100%",
    stats::setNames("TPT 15%/year", tpt_scenario_models[3]),
    stats::setNames("Pre-infection vaccination 15%/year", vac_v_i_scenario_models[3]),
    stats::setNames("Post-infection vaccination 15%/year", vac_v_d_scenario_models[3])
  )

  make_one_count_bar_plot <- function(df, coverage_label, file_tag) {
    yrs <- seq.int(as.integer(year_lo), as.integer(year_hi), by = as.integer(year_step))
    outs <- c("Incident TB cases", "TB deaths")
    mdisp <- model_display
    model_order_raw <- unique(as.character(df$model))
    model_order_display <- vapply(
      model_order_raw,
      function(m) {
        if (m %in% names(mdisp)) unname(mdisp[[m]]) else m
      },
      character(1L)
    )
    names(model_order_display) <- NULL

    df_plot <- df[df$year %in% yrs & df$outcome %in% outs, , drop = FALSE]
    m <- as.character(df_plot$model)
    df_plot$outcome <- factor(df_plot$outcome, levels = outs)
    df_plot$model <- factor(
      ifelse(m %in% names(mdisp), unname(mdisp[m]), m),
      levels = model_order_display
    )

    p <- ggplot2::ggplot(
      df_plot,
      ggplot2::aes(x = .data$year, y = .data$q50, fill = .data$outcome)
    ) +
      ggplot2::geom_col(
        position = ggplot2::position_dodge(width = year_step * 0.85),
        width = year_step * 0.75,
        color = NA
      ) +
      ggplot2::geom_errorbar(
        ggplot2::aes(ymin = .data$q025, ymax = .data$q975),
        position = ggplot2::position_dodge(width = year_step * 0.85),
        width = year_step * 0.25,
        linewidth = 0.25,
        color = "grey30"
      ) +
      ggplot2::facet_wrap(~model, ncol = 1, scales = "free_y") +
      ggplot2::scale_x_continuous(
        "Year",
        breaks = seq.int(as.integer(year_lo), as.integer(year_hi), by = 5L),
        limits = c(year_lo - 1, year_hi + 1)
      ) +
      ggplot2::scale_y_continuous(
        "Annual count",
        labels = scales::label_number(scale_cut = scales::cut_short_scale())
      ) +
      ggplot2::scale_fill_manual(
        values = outcome_colors,
        breaks = outs,
        name = NULL
      ) +
      ggplot2::labs(
        title = paste0("Annual incident TB cases and TB deaths (", coverage_label, ")"),
        subtitle = paste0(
          "Baseline, S5, highest-intensity TPT, pre-infection vaccination, and after-infection vaccination; ",
          "median with 2.5\u201397.5% interval; years every ", year_step
        )
      ) +
      theme_lancet_calibration(legend.position = "bottom") +
      ggplot2::theme(
        strip.text = ggplot2::element_text(face = "bold", hjust = 0),
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 9)
      )

    out_path <- output_png_path(
      "annual_inc_mort_counts_bar",
      paste0(file_tag, "_"),
      output_name
    )
    save_plot_pdf(
      out_path,
      plot = p,
      width = 12,
      height = 14,
      dpi = 300,
      bg = "white"
    )
    cat("Saved ", out_path, "\n", sep = "")
    invisible(p)
  }

  # Intervention minus Baseline (exclude Baseline panel)
  make_one_count_diff_bar_plot <- function(df, coverage_label, file_tag) {
    yrs <- seq.int(as.integer(year_lo), as.integer(year_hi), by = as.integer(year_step))
    outs <- c("Incident TB cases", "TB deaths")
    mdisp <- model_display

    df_use <- df[df$year %in% yrs & df$outcome %in% outs, , drop = FALSE]
    base_df <- df_use[as.character(df_use$model) == "Baseline", c("year", "outcome", "q50"), drop = FALSE]
    names(base_df)[names(base_df) == "q50"] <- "q50_base"
    if (nrow(base_df) == 0L) {
      warning("No Baseline rows for diff bar plot (", coverage_label, ").")
      return(invisible(NULL))
    }

    int_df <- df_use[as.character(df_use$model) != "Baseline", , drop = FALSE]
    if (nrow(int_df) == 0L) {
      warning("No intervention rows for diff bar plot (", coverage_label, ").")
      return(invisible(NULL))
    }

    df_plot <- merge(int_df, base_df, by = c("year", "outcome"), all.x = TRUE)
    df_plot$q50_diff <- df_plot$q50 - df_plot$q50_base
    # Interval relative to baseline median (quantiles are not paired across runs)
    df_plot$q025_diff <- df_plot$q025 - df_plot$q50_base
    df_plot$q975_diff <- df_plot$q975 - df_plot$q50_base

    model_order_raw <- unique(as.character(int_df$model))
    model_order_display <- vapply(
      model_order_raw,
      function(m) {
        if (m %in% names(mdisp)) unname(mdisp[[m]]) else m
      },
      character(1L)
    )
    names(model_order_display) <- NULL
    m <- as.character(df_plot$model)
    df_plot$outcome <- factor(df_plot$outcome, levels = outs)
    df_plot$model <- factor(
      ifelse(m %in% names(mdisp), unname(mdisp[m]), m),
      levels = model_order_display
    )

    p <- ggplot2::ggplot(
      df_plot,
      ggplot2::aes(x = .data$year, y = .data$q50_diff, fill = .data$outcome)
    ) +
      ggplot2::geom_hline(yintercept = 0, linewidth = 0.4, color = "grey40") +
      ggplot2::geom_col(
        position = ggplot2::position_dodge(width = year_step * 0.85),
        width = year_step * 0.75,
        color = NA
      ) +
      ggplot2::geom_errorbar(
        ggplot2::aes(ymin = .data$q025_diff, ymax = .data$q975_diff),
        position = ggplot2::position_dodge(width = year_step * 0.85),
        width = year_step * 0.25,
        linewidth = 0.25,
        color = "grey30"
      ) +
      ggplot2::facet_wrap(~model, ncol = 1, scales = "free_y") +
      ggplot2::scale_x_continuous(
        "Year",
        breaks = seq.int(as.integer(year_lo), as.integer(year_hi), by = 5L),
        limits = c(year_lo - 1, year_hi + 1)
      ) +
      ggplot2::scale_y_continuous(
        "Difference vs Baseline (annual count)",
        labels = scales::label_number(scale_cut = scales::cut_short_scale())
      ) +
      ggplot2::scale_fill_manual(
        values = outcome_colors,
        breaks = outs,
        name = NULL
      ) +
      ggplot2::labs(
        title = paste0(
          "Change vs Baseline in annual incident TB cases and TB deaths (",
          coverage_label, ")"
        ),
        subtitle = paste0(
          "Intervention minus Baseline (median); interval = intervention 2.5\u201397.5% minus Baseline median; ",
          "years every ", year_step
        )
      ) +
      theme_lancet_calibration(legend.position = "bottom") +
      ggplot2::theme(
        strip.text = ggplot2::element_text(face = "bold", hjust = 0),
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 9)
      )

    out_path <- output_png_path(
      "annual_inc_mort_counts_diff_bar",
      paste0(file_tag, "_"),
      output_name
    )
    save_plot_pdf(
      out_path,
      plot = p,
      width = 12,
      height = 12,
      dpi = 300,
      bg = "white"
    )
    cat("Saved ", out_path, "\n", sep = "")
    invisible(p)
  }

  specs <- list(
    list(
      file_tag = "cross",
      coverage_label = "ACF 20%",
      path = paste0(
        "output/data/annual_incidence_mortality_counts_cross_",
        output_name, ".csv"
      )
    ),
    list(
      file_tag = "cross_acf100",
      coverage_label = "ACF 100%",
      path = paste0(
        "output/data/annual_incidence_mortality_counts_cross_acf100_",
        output_name, ".csv"
      )
    )
  )

  for (sp in specs) {
    df <- read_csv_if_exists(sp$path)
    if (is.null(df) || nrow(df) == 0L) {
      warning("Count bar CSV not found or empty: ", sp$path)
      next
    }
    make_one_count_bar_plot(df, sp$coverage_label, sp$file_tag)
    make_one_count_diff_bar_plot(df, sp$coverage_label, sp$file_tag)
  }
  invisible(TRUE)
}

# Adopted manuscript figures: main = PDF+PNG; Figure S = PNG only.
# Capture ACF/cross reduction ggplot pieces for Figure 2-reduction percentage.
# Capture asympto ggplot pieces for Figure 3-asympto proportion.
fig2_reduction_components <- list()
fig3_asympto_components <- list()
for (run_cfg in intervention_plot_runs) {
  run_res <- replot_intervention_outputs(run_cfg)
  if (run_cfg$png_prefix %in% c("acf20_", "acf100_")) {
    fig2_reduction_components[[run_cfg$png_prefix]] <- run_res$reduction_components
  }
  if (identical(run_cfg$png_prefix, "acf100_")) {
    fig3_asympto_components[["acf100_"]] <- run_res$sc_plots$p_ptb15
  }
}
cross_res <- replot_cross_intervention_outputs(other_output_name)
fig2_reduction_components[["cross_"]] <- cross_res$reduction_components
fig3_asympto_components[["cross_"]] <- cross_res$sc_plots$p_ptb15
replot_combo_s5_tpt15_vac15_reduction(other_output_name)

# Figure S20: PTB ≥15 only; monthly test arm B_All1 (from npi_sim.R)
permonth_sc_csv <- "output/data/subclinical_proportion_acf_100permonth_test_B_All1.csv"
permonth_sc <- read_csv_if_exists(permonth_sc_csv)
if (!is.null(permonth_sc) && nrow(permonth_sc) > 0L) {
  permonth_sc$model <- ifelse(
    permonth_sc$model == "B_All1",
    "ACF: 100% detection per month",
    permonth_sc$model
  )
  permonth_levels <- unique(as.character(permonth_sc$model))
  if ("Baseline" %in% permonth_levels) {
    permonth_levels <- c("Baseline", setdiff(permonth_levels, "Baseline"))
  }
  permonth_cols <- lancet_cols_baseline_first(permonth_levels, 0L)
  permonth_sc <- prepare_burden_df(permonth_sc, permonth_levels)
  save_subclinical_plots(
    permonth_sc,
    permonth_cols,
    permonth_levels,
    "acfpermonth_",
    acf_permonth_output_name,
    legend_ncol = 2L,
    save_facets = FALSE,
    ptb15_y_fixed = FALSE,
    ptb15_y_label = "Asymptomatic proportion"
  )
} else {
  warning("Monthly ACF subclinical CSV not found: ", permonth_sc_csv)
}

# Calibration figures (from plot_calibration.R logic) → Figure S3, S4, S6 PNG
replot_calibration_figures_s3_s4_s6 <- function() {
  calib_scTB_levels <- c("ptb_15-59", "ptb_15+", "ptb_60+", "ptb-sp_15+")
  calib_scTB_labels <- c(
    "ptb_15-59" = "Cases aged\n15\u201359 years",
    "ptb_15+" = "Cases aged\n\u226515 years",
    "ptb_60+" = "Cases aged\n\u226560 years",
    "ptb-sp_15+" = "Smear-positive cases\naged \u226515 years"
  )

  incidence <- read_csv_if_exists(file.path("output/data", "incidencerate.csv"))
  mortality <- read_csv_if_exists(file.path("output/data", "mortalityrate.csv"))
  population <- read_csv_if_exists(file.path("output/data", "population.csv"))
  scTB <- read_csv_if_exists(file.path("output/data", "subclinical.csv"))
  if (is.null(incidence) || is.null(mortality) || is.null(population) || is.null(scTB)) {
    warning("Calibration baseline CSVs missing under output/data/ (incidencerate/mortalityrate/population/subclinical.csv)")
    return(invisible(FALSE))
  }

  incidence_target <- read.csv(
    "input/target/incidence"
  )
  mortality_target <- read.csv(
    "input/target/mortality"
  )
  population_target <- read.csv("input/target/population")
  population_target_g1 <- read.csv("input/target/population_g1")
  population_target_g2 <- read.csv("input/target/population_g2")
  population_target_g3 <- read.csv("input/target/population_g3")
  scTB_target <- read.csv("input/target/subclinical") %>%
    dplyr::mutate(scenario = c("ptb_15+", "ptb-sp_15+", "ptb_15-59", "ptb_60+"))

  simu_incidence_medi <- incidence %>%
    dplyr::group_by(.data$year) %>%
    dplyr::mutate(
      median = stats::median(.data$incidencerate),
      Q2.5 = stats::quantile(.data$incidencerate, 0.025),
      Q97.5 = stats::quantile(.data$incidencerate, 0.975)
    ) %>%
    dplyr::select(.data$year, .data$median, .data$Q2.5, .data$Q97.5) %>%
    unique() %>%
    dplyr::ungroup()

  simu_mortality_medi <- mortality %>%
    dplyr::group_by(.data$year) %>%
    dplyr::mutate(
      median = stats::median(.data$mortalityrate),
      Q2.5 = stats::quantile(.data$mortalityrate, 0.025),
      Q97.5 = stats::quantile(.data$mortalityrate, 0.975)
    ) %>%
    dplyr::select(.data$year, .data$median, .data$Q2.5, .data$Q97.5) %>%
    unique() %>%
    dplyr::ungroup()

  summarise_pop <- function(df, col_name) {
    df %>%
      dplyr::select(.data$sim, .data$year, value = dplyr::all_of(col_name)) %>%
      dplyr::group_by(.data$year) %>%
      dplyr::mutate(
        median = stats::median(.data$value),
        Q2.5 = stats::quantile(.data$value, 0.025),
        Q97.5 = stats::quantile(.data$value, 0.975)
      ) %>%
      dplyr::select(.data$year, .data$median, .data$Q2.5, .data$Q97.5) %>%
      unique() %>%
      dplyr::ungroup()
  }
  simu_population_medi_total <- summarise_pop(population, "total")
  simu_population_medi_g1 <- summarise_pop(population, "g1")
  simu_population_medi_g2 <- summarise_pop(population, "g2")
  simu_population_medi_g3 <- summarise_pop(population, "g3")

  scTB_median <- scTB %>%
    dplyr::group_by(.data$scenario) %>%
    dplyr::mutate(
      median = stats::median(.data$value),
      Q2.5 = stats::quantile(.data$value, 0.025),
      Q97.5 = stats::quantile(.data$value, 0.975)
    ) %>%
    dplyr::select(.data$scenario, .data$median, .data$Q2.5, .data$Q97.5) %>%
    unique() %>%
    dplyr::ungroup()

  mortality_target$year <- as.numeric(c(1983.5, 1989, 1999, 2000:2024))
  mortality_target$lbd[1:3] <- mortality_target$value[1:3]
  mortality_target$ubd[1:3] <- mortality_target$value[1:3]

  p_incidence_inset <- ggplot() +
    geom_line(
      data = simu_incidence_medi,
      aes(x = year + 1950, y = median, color = "Simulation")
    ) +
    geom_ribbon(
      data = simu_incidence_medi,
      aes(x = year + 1950, ymin = Q2.5, ymax = Q97.5, fill = "Simulation"),
      alpha = 0.2
    ) +
    geom_point(
      data = incidence_target,
      aes(x = year, y = value, color = "Target"),
      size = 0.2
    ) +
    geom_errorbar(
      data = incidence_target,
      aes(x = year, ymin = lower, ymax = upper, color = "Target"),
      width = 0.2
    ) +
    scale_color_manual(
      name = NULL,
      values = c(Simulation = simu_color, Target = tar_color),
      breaks = c("Simulation", "Target")
    ) +
    scale_fill_manual(name = NULL, values = c(Simulation = simu_color)) +
    guides(
      fill = "none",
      color = guide_legend(override.aes = list(
        linetype = c(1, 1),
        shape = c(NA, 16),
        size = c(0.8, 1.2),
        linewidth = c(0.55, 0.45)
      ))
    ) +
    scale_x_continuous(
      breaks = seq(2000, 2024, 4),
      "Year",
      limits = c(1999.5, 2025)
    ) +
    scale_y_continuous(
      breaks = seq(0, 200, 50),
      limits = c(0, 200),
      "Tuberculosis incidence rate (per 100 000)"
    ) +
    theme_lancet_calibration(base_size = 12)

  p_mortality_inset <- ggplot() +
    geom_line(
      data = simu_mortality_medi,
      aes(x = year + 1950, y = median, color = "Simulation")
    ) +
    geom_ribbon(
      data = simu_mortality_medi,
      aes(x = year + 1950, ymin = Q2.5, ymax = Q97.5, fill = "Simulation"),
      alpha = 0.2
    ) +
    geom_point(
      data = mortality_target,
      aes(x = year, y = value, color = "Target"),
      size = 0.2
    ) +
    geom_errorbar(
      data = mortality_target,
      aes(x = year, ymin = lbd, ymax = ubd, color = "Target"),
      width = 0.2
    ) +
    scale_color_manual(
      name = NULL,
      values = c(Simulation = simu_color, Target = tar_color),
      breaks = c("Simulation", "Target")
    ) +
    scale_fill_manual(name = NULL, values = c(Simulation = simu_color)) +
    guides(
      fill = "none",
      color = guide_legend(override.aes = list(
        linetype = c(1, 1),
        shape = c(NA, 16),
        size = c(0.8, 1.2),
        linewidth = c(0.55, 0.45)
      ))
    ) +
    scale_x_continuous(
      breaks = seq(2000, 2024, 4),
      "Year",
      limits = c(1999.5, 2025)
    ) +
    scale_y_continuous(
      breaks = seq(0, 20, 5),
      limits = c(0, 20),
      "Tuberculosis mortality rate (per 100 000)"
    ) +
    theme_lancet_calibration(base_size = 12)

  p_population_total <- ggplot() +
    geom_line(
      data = simu_population_medi_total,
      aes(x = year, y = median),
      color = simu_color
    ) +
    geom_ribbon(
      data = simu_population_medi_total,
      aes(x = year, ymin = Q2.5, ymax = Q97.5),
      fill = simu_color, alpha = 0.2
    ) +
    geom_point(
      data = population_target,
      aes(x = year, y = medium),
      color = tar_color
    ) +
    geom_errorbar(
      data = population_target,
      aes(x = year, ymin = lower, ymax = higher),
      color = tar_color, width = 0.2
    ) +
    scale_x_continuous(
      breaks = seq(2020, 2050, 5),
      limits = c(2020, 2050),
      "Year"
    ) +
    scale_y_continuous(
      breaks = seq(800000000, 1700000000, 100000000),
      labels = seq(8, 17, 1),
      expression("Total population (" * "\u00d7" * 10^8 * ")"),
      limits = c(800000000, 1700000000)
    ) +
    theme_lancet_calibration()

  p_population_g1 <- ggplot() +
    geom_line(
      data = simu_population_medi_g1,
      aes(x = year, y = median),
      color = simu_color
    ) +
    geom_ribbon(
      data = simu_population_medi_g1,
      aes(x = year, ymin = Q2.5, ymax = Q97.5),
      fill = simu_color, alpha = 0.2
    ) +
    geom_point(
      data = population_target_g1,
      aes(x = year, y = medium),
      color = tar_color
    ) +
    geom_errorbar(
      data = population_target_g1,
      aes(x = year, ymin = lower, ymax = higher),
      color = tar_color, width = 0.2
    ) +
    scale_x_continuous(
      breaks = seq(2020, 2050, 5),
      limits = c(2020, 2050),
      "Year"
    ) +
    scale_y_continuous(
      breaks = seq(0, 400000000, 100000000),
      labels = seq(0, 4, 1),
      expression("Population aged \n0-14 years old (\u00d7" * 10^8 * ")"),
      limits = c(0, 400000000)
    ) +
    theme_lancet_calibration()

  p_population_g2 <- ggplot() +
    geom_line(
      data = simu_population_medi_g2,
      aes(x = year, y = median),
      color = simu_color
    ) +
    geom_ribbon(
      data = simu_population_medi_g2,
      aes(x = year, ymin = Q2.5, ymax = Q97.5),
      fill = simu_color, alpha = 0.2
    ) +
    geom_point(
      data = population_target_g2,
      aes(x = year, y = medium),
      color = tar_color
    ) +
    geom_errorbar(
      data = population_target_g2,
      aes(x = year, ymin = lower, ymax = higher),
      color = tar_color, width = 0.2
    ) +
    scale_x_continuous(
      breaks = seq(2020, 2050, 5),
      limits = c(2020, 2050),
      "Year"
    ) +
    scale_y_continuous(
      breaks = seq(400000000, 1200000000, 100000000),
      labels = seq(4, 12, 1),
      expression("Population aged \n15-64 years old (\u00d7" * 10^8 * ")"),
      limits = c(400000000, 1200000000)
    ) +
    theme_lancet_calibration()

  p_population_g3 <- ggplot() +
    geom_line(
      data = simu_population_medi_g3,
      aes(x = year, y = median),
      color = simu_color
    ) +
    geom_ribbon(
      data = simu_population_medi_g3,
      aes(x = year, ymin = Q2.5, ymax = Q97.5),
      fill = simu_color, alpha = 0.2
    ) +
    geom_point(
      data = population_target_g3,
      aes(x = year, y = medium),
      color = tar_color
    ) +
    geom_errorbar(
      data = population_target_g3,
      aes(x = year, ymin = lower, ymax = higher),
      color = tar_color, width = 0.2
    ) +
    scale_x_continuous(
      breaks = seq(2020, 2050, 5),
      limits = c(2020, 2050),
      "Year"
    ) +
    scale_y_continuous(
      breaks = seq(0, 800000000, 100000000),
      labels = seq(0, 8, 1),
      expression("Population aged >65 years old (" * "\u00d7" * 10^8 * ")"),
      limits = c(0, 800000000)
    ) +
    theme_lancet_calibration()

  scTB_all <- dplyr::left_join(scTB_median, scTB_target, by = "scenario")
  scTB_plot <- dplyr::bind_rows(
    scTB_all %>%
      dplyr::transmute(
        scenario = .data$scenario,
        type = "Target",
        y = .data$value,
        Q2.5 = .data$Q2.5,
        Q97.5 = .data$Q97.5
      ),
    scTB_all %>%
      dplyr::transmute(
        scenario = .data$scenario,
        type = "Simulation",
        y = .data$median,
        Q2.5 = .data$Q2.5,
        Q97.5 = .data$Q97.5
      )
  )
  scTB_plot$type <- factor(scTB_plot$type, levels = c("Target", "Simulation"))
  scTB_plot$scenario <- factor(scTB_plot$scenario, levels = calib_scTB_levels)

  p_scTB <- ggplot(scTB_plot, aes(x = scenario, y = y, fill = type)) +
    geom_col(position = position_dodge(width = 0.88), width = 0.82, alpha = 0.88) +
    scale_fill_manual(
      values = c(Target = tar_color, Simulation = simu_color),
      name = NULL,
      labels = c("Target", "Simulation")
    ) +
    scale_x_discrete(name = "Patient subgroup", labels = calib_scTB_labels) +
    scale_y_continuous(
      name = paste(
        "Proportion of asymptomatic tuberculosis",
        "among pulmonary tuberculosis (%)",
        sep = "\n"
      ),
      breaks = seq(0, 0.6, 0.1),
      labels = seq(0, 60, 10),
      limits = c(0, 0.6)
    ) +
    theme_lancet_calibration() +
    theme(
      axis.text.x = element_text(size = 11, lineheight = 1.05, vjust = 1),
      axis.title.y = element_text(size = 12, lineheight = 1.05),
      plot.margin = margin(12, 14, 14, 18)
    )

  legend_sim_line <- data.frame(x = c(1, 2), y = 1)
  legend_target <- data.frame(x = 1.5, y = 1, ymin = 0.55, ymax = 1.45)
  p_legend_simulation_target <- ggplot() +
    geom_line(
      data = legend_sim_line,
      aes(x = x, y = y, color = "Simulation"),
      linewidth = 0.55
    ) +
    geom_point(
      data = legend_target,
      aes(x = x, y = y, color = "Target"),
      size = 2.2
    ) +
    geom_errorbar(
      data = legend_target,
      aes(x = x, ymin = ymin, ymax = ymax, color = "Target"),
      width = 0.18,
      linewidth = 0.45
    ) +
    scale_color_manual(
      name = NULL,
      values = c(Simulation = simu_color, Target = tar_color),
      breaks = c("Simulation", "Target")
    ) +
    coord_cartesian(xlim = c(0.6, 2.4), ylim = c(0.2, 1.8), clip = "off") +
    theme_void() +
    theme(
      legend.position = "top",
      legend.direction = "horizontal",
      legend.justification = "center",
      legend.box.just = "center",
      legend.background = element_rect(fill = "white", colour = NA),
      legend.text = element_text(size = 11),
      legend.key.height = unit(0.45, "cm"),
      legend.key.width = unit(0.9, "cm")
    )

  g_legend_simulation_target <- ggplotGrob(p_legend_simulation_target)
  legend_simulation_target_grob <- NULL
  for (nm in c("guide-box-top", "guide-box-bottom", "guide-box")) {
    if (any(g_legend_simulation_target$layout$name == nm)) {
      legend_simulation_target_grob <- gtable::gtable_filter(
        g_legend_simulation_target, nm
      )
      break
    }
  }
  if (is.null(legend_simulation_target_grob)) {
    gn <- grep(
      "guide-box", g_legend_simulation_target$layout$name, value = TRUE
    )
    if (length(gn)) {
      legend_simulation_target_grob <- gtable::gtable_filter(
        g_legend_simulation_target, gn[1]
      )
    }
  }
  if (is.null(legend_simulation_target_grob)) {
    legend_simulation_target_grob <- cowplot::get_legend(
      p_legend_simulation_target
    )
  }

  p_incidence_mortality_panels <- plot_grid(
    p_incidence_inset + theme(legend.position = "none"),
    p_mortality_inset + theme(legend.position = "none"),
    ncol = 1,
    rel_heights = c(1, 1),
    labels = c("(a)", "(b)"),
    label_size = 13,
    label_fontface = "bold",
    label_x = 0.02,
    label_y = 0.98,
    hjust = 0,
    vjust = 1
  )
  p_incidence_mortality_row <- if (is.null(legend_simulation_target_grob)) {
    p_incidence_mortality_panels
  } else {
    plot_grid(
      legend_simulation_target_grob,
      p_incidence_mortality_panels,
      ncol = 1,
      rel_heights = c(0.08, 1)
    )
  }

  p_population_2x2_panels <- plot_grid(
    p_population_total, p_population_g1, p_population_g2, p_population_g3,
    ncol = 2, nrow = 2,
    rel_widths = c(1, 1),
    rel_heights = c(1, 1),
    labels = c("(a)", "(b)", "(c)", "(d)"),
    label_size = 13,
    label_fontface = "bold",
    label_x = 0.02,
    label_y = 0.98,
    hjust = 0,
    vjust = 1
  )
  p_population_2x2 <- if (is.null(legend_simulation_target_grob)) {
    p_population_2x2_panels
  } else {
    plot_grid(
      legend_simulation_target_grob,
      p_population_2x2_panels,
      ncol = 1,
      rel_heights = c(0.08, 1)
    )
  }

  dest_s3 <- file.path(manuscript_figure_dir, "Figure S3.png")
  dest_s4 <- file.path(manuscript_figure_dir, "Figure S4.png")
  dest_s6 <- file.path(manuscript_figure_dir, "Figure S6.png")
  save_plot_png(dest_s3, p_population_2x2, width = 10, height = 9, dpi = 300)
  save_plot_png(dest_s4, p_scTB, width = 9, height = 5.5, dpi = 300)
  save_plot_png(dest_s6, p_incidence_mortality_row, width = 7, height = 9, dpi = 300)
  cat("Saved ", dest_s3, ", ", dest_s4, ", ", dest_s6, "\n", sep = "")
  invisible(TRUE)
}

replot_figure_s11 <- function(output_name = docx_output_name) {
  mort_path <- paste0(
    "output/data/mortality_distribution_cross_acf100_",
    output_name, ".csv"
  )
  mort <- read_csv_if_exists(mort_path)
  if (is.null(mort) || nrow(mort) == 0L) {
    warning("Mortality distribution CSV not found: ", mort_path)
    return(invisible(FALSE))
  }
  fig5_labels <- strip_age15_from_legend_map(cross_compare_legend_labels)
  label_map <- c(
    "Baseline" = unname(fig5_labels["Baseline"]),
    "S5: CAD-assisted CXR (ACF 100%)" = unname(fig5_labels["S5_100"]),
    "TPT 15%/y (15-64), 15%/y (65+)" = unname(fig5_labels[tpt_scenario_models[3]]),
    "v_i only: 15%/y (15-64), 15%/y (65+); v_d = 0" = unname(fig5_labels[vac_v_i_scenario_models[3]]),
    "v_d only: 15%/y (15-64), 15%/y (65+); v_i = 0" = unname(fig5_labels[vac_v_d_scenario_models[3]])
  )
  raw_levels <- names(label_map)
  mort <- mort[
    mort$model %in% raw_levels &
      mort$calendar_year >= acf_zoom_year_lo &
      mort$calendar_year <= acf_zoom_year_hi,
    ,
    drop = FALSE
  ]
  cols <- lancet_cols_baseline_first(raw_levels, 0L)
  names(cols) <- unname(label_map)
  mort$model <- unname(label_map[mort$model])
  display_levels <- unname(label_map)
  mort$model <- factor(mort$model, levels = display_levels)
  mort$pathway <- factor(
    mort$pathway,
    levels = c("Ieptb_to_Dtb", "Isnc_to_Dtb", "Isnsc_to_Dtb", "Ispc_to_Dtb", "Ispsc_to_Dtb")
  )
  p <- ggplot(mort) +
    geom_ribbon(
      aes(x = calendar_year, ymin = number_q025, ymax = number_q975, fill = model),
      alpha = 0.18
    ) +
    geom_line(aes(x = calendar_year, y = number_q50, color = model), linewidth = 0.55) +
    facet_wrap(~pathway, scales = "free_y", ncol = 3) +
    scale_x_continuous(
      "Year",
      limits = c(acf_zoom_year_lo, acf_zoom_year_hi),
      breaks = seq(acf_zoom_year_lo, acf_zoom_year_hi, 5)
    ) +
    scale_y_continuous(
      "TB deaths (count)",
      labels = scales::label_number(scale_cut = scales::cut_short_scale())
    ) +
    scale_fill_manual(values = cols, breaks = display_levels, drop = FALSE, name = NULL) +
    scale_color_manual(values = cols, breaks = display_levels, drop = FALSE, name = NULL) +
    labs(title = "TB mortality pathway counts by year (ACF 100%)") +
    theme_lancet_calibration(base_size = 11, legend.position = "bottom") +
    guides(
      color = guide_legend(ncol = 2, byrow = TRUE, override.aes = list(linewidth = 0.7)),
      fill = "none"
    )
  dest <- file.path(manuscript_figure_dir, "Figure S11.png")
  save_plot_png(dest, p, width = 14, height = 10, dpi = 300)
  cat("Saved ", dest, "\n", sep = "")
  invisible(TRUE)
}

replot_figure_s12 <- function(output_name = docx_output_name) {
  src_path <- paste0(
    "output/data/incidence_source_LfLsR_cross_acf100_",
    output_name, ".csv"
  )
  src <- read_csv_if_exists(src_path)
  if (is.null(src) || nrow(src) == 0L) {
    warning("Incidence source CSV not found: ", src_path)
    return(invisible(FALSE))
  }
  src <- src[
    grepl("^S5", src$model) &
      src$calendar_year >= acf_zoom_year_lo &
      src$calendar_year <= acf_zoom_year_hi,
    ,
    drop = FALSE
  ]
  if ("dest" %in% names(src)) {
    src <- src[src$dest == "all", , drop = FALSE]
  }
  src_cols <- c(
    "Lf" = medical_scenario_hex[1],
    "Ls" = medical_scenario_hex[2],
    "R" = medical_scenario_hex[3]
  )
  pmax <- max(src$percent_q50, na.rm = TRUE)
  nmax <- max(src$number_q50, na.rm = TRUE)
  if (!is.finite(pmax) || pmax <= 0) {
    pmax <- 1
  }
  if (!is.finite(nmax) || nmax <= 0) {
    nmax <- 1
  }
  scale_factor <- nmax / pmax
  df_long <- dplyr::bind_rows(
    src %>%
      dplyr::transmute(
        year = .data$calendar_year,
        source = .data$source,
        y = .data$percent_q50,
        series = "Share"
      ),
    src %>%
      dplyr::transmute(
        year = .data$calendar_year,
        source = .data$source,
        y = .data$number_q50 / scale_factor,
        series = "Count"
      )
  )
  df_long$source <- factor(df_long$source, levels = c("Lf", "Ls", "R"))
  df_long$series <- factor(df_long$series, levels = c("Share", "Count"))
  p <- ggplot(df_long, aes(x = year, y = y, color = source, linetype = series)) +
    geom_line(linewidth = 0.7) +
    scale_color_manual(values = src_cols, name = "Source") +
    scale_linetype_manual(
      values = c("Share" = "solid", "Count" = "dashed"),
      name = "Metric"
    ) +
    scale_x_continuous(
      "Year",
      limits = c(acf_zoom_year_lo, acf_zoom_year_hi),
      breaks = seq(acf_zoom_year_lo, acf_zoom_year_hi, 5),
      expand = c(0, 0)
    ) +
    scale_y_continuous(
      "Share of incident cases",
      labels = scales::percent_format(accuracy = 1),
      limits = c(0, pmax * 1.08),
      expand = c(0, 0),
      sec.axis = sec_axis(
        ~ .x * scale_factor,
        name = "Incident cases (count)",
        labels = scales::label_number(scale_cut = scales::cut_short_scale())
      )
    ) +
    coord_cartesian(
      xlim = c(acf_zoom_year_lo, acf_zoom_year_hi),
      ylim = c(0, pmax * 1.08),
      expand = FALSE
    ) +
    labs(
      title = "All incident TB by source",
      subtitle = "Solid = share (left axis); dashed = count (right axis)"
    ) +
    theme_lancet_calibration(legend.position = "bottom") +
    theme(
      axis.line.y.right = element_line(colour = "#6B6B6B", linewidth = 0.5),
      plot.subtitle = element_text(hjust = 0, colour = "black", size = 11)
    )
  dest <- file.path(manuscript_figure_dir, "Figure S12.png")
  save_plot_png(dest, p, width = 10, height = 6, dpi = 300)
  cat("Saved ", dest, "\n", sep = "")
  invisible(TRUE)
}

publish_manuscript_png <- function(src, dest_name) {
  dest <- file.path(manuscript_figure_dir, dest_name)
  if (!file.exists(src)) {
    warning("Missing figure source for ", dest_name, ": ", src)
    return(invisible(FALSE))
  }
  ok <- file.copy(src, dest, overwrite = TRUE)
  if (!isTRUE(ok)) {
    warning("Failed to copy ", src, " to ", dest)
  } else {
    cat("Published ", dest, "\n", sep = "")
  }
  invisible(isTRUE(ok))
}

run_tag <- docx_output_name

# Figure 3 asympto: PDF + PNG
compose_asympto_proportion_figure <- function(
    components = fig3_asympto_components) {
  p_a <- components[["acf100_"]]
  p_b <- components[["cross_"]]
  if (is.null(p_a) || is.null(p_b)) {
    warning(
      "Missing asympto ggplot panels for Figure 3-asympto proportion ",
      "(need acf100_ and cross_ ptb15 plots)."
    )
    return(invisible(FALSE))
  }
  combined <- cowplot::plot_grid(
    p_a,
    p_b,
    ncol = 1,
    labels = c("(a)", "(b)"),
    label_size = 14,
    label_fontface = "bold",
    label_x = 0.01,
    label_y = 0.99,
    hjust = 0,
    vjust = 1,
    rel_heights = c(1, 1)
  )
  dest_pdf <- file.path(manuscript_figure_dir, "Figure 3-asympto proportion.pdf")
  dest_png <- file.path(manuscript_figure_dir, "Figure 3-asympto proportion.png")
  ggsave_vector_pdf(dest_pdf, combined, width = 12, height = 13)
  save_plot_png(dest_png, combined, width = 12, height = 13, dpi = 300)
  cat("Saved ", dest_pdf, " and ", dest_png, "\n", sep = "")
  invisible(TRUE)
}
compose_asympto_proportion_figure()

# Figure 2 reduction: PDF + PNG
compose_reduction_percentage_figure <- function(
    components = fig2_reduction_components) {
  row_specs <- list(
    list(
      key = "acf20_",
      labels = c("(a)", "(b)"),
      coverage = "20% coverage"
    ),
    list(
      key = "acf100_",
      labels = c("(c)", "(d)"),
      coverage = "100% coverage"
    ),
    list(
      key = "cross_",
      labels = c("(e)", "(f)"),
      coverage = NULL
    )
  )
  missing_keys <- character(0)
  row_plots <- vector("list", length(row_specs))
  for (i in seq_along(row_specs)) {
    sp <- row_specs[[i]]
    comp <- components[[sp$key]]
    if (is.null(comp) || is.null(comp$p_red_inc) || is.null(comp$p_red_mort)) {
      missing_keys <- c(missing_keys, sp$key)
      next
    }
    row_plot <- combine_reduction_inc_mort_plot(
      comp$p_red_inc,
      comp$p_red_mort,
      comp$legend_red_grob,
      panel_labels = sp$labels,
      legend_rel_h = comp$legend_rel_h %||% 0.22
    )
    row_plots[[i]] <- add_reduction_row_side_label(row_plot, sp$coverage)
  }
  if (length(missing_keys) > 0L) {
    warning(
      "Missing reduction ggplot components for Figure 2-reduction percentage: ",
      paste(missing_keys, collapse = "; ")
    )
    return(invisible(FALSE))
  }
  combined <- cowplot::plot_grid(
    plotlist = row_plots,
    ncol = 1,
    rel_heights = c(1, 1, 1)
  )
  dest_pdf <- file.path(manuscript_figure_dir, "Figure 2-reduction percentage.pdf")
  dest_png <- file.path(manuscript_figure_dir, "Figure 2-reduction percentage.png")
  ggsave_vector_pdf(dest_pdf, combined, width = 14.4, height = 22.5)
  save_plot_png(dest_png, combined, width = 14.4, height = 22.5, dpi = 300)
  cat("Saved ", dest_pdf, " and ", dest_png, "\n", sep = "")
  invisible(TRUE)
}
compose_reduction_percentage_figure()

# Figure 4 already written as PDF+PNG inside replot_combo_s5_tpt15_vac15_reduction().

replot_calibration_figures_s3_s4_s6()

publish_manuscript_png(
  output_png_path("combined_incidence_mortality", "acf20_", run_tag),
  "Figure S9.png"
)
publish_manuscript_png(
  output_png_path("combined_incidence_mortality", "acf100_", run_tag),
  "Figure S10.png"
)
replot_figure_s11(run_tag)
replot_figure_s12(run_tag)
publish_manuscript_png(
  output_png_path("combined_reduction_percent", "tpt_", run_tag),
  "Figure S13.png"
)
publish_manuscript_png(
  output_png_path("combined_incidence_mortality", "tpt_", run_tag),
  "Figure S14.png"
)
publish_manuscript_png(
  output_png_path("combined_reduction_percent", "vacvi_", run_tag),
  "Figure S15.png"
)
publish_manuscript_png(
  output_png_path("combined_incidence_mortality", "vacvi_", run_tag),
  "Figure S16.png"
)
publish_manuscript_png(
  output_png_path("combined_reduction_percent", "vacvd_", run_tag),
  "Figure S17.png"
)
publish_manuscript_png(
  output_png_path("combined_incidence_mortality", "vacvd_", run_tag),
  "Figure S18.png"
)
publish_manuscript_png(
  output_png_path("subclinical_by_type_age", "cross_", run_tag),
  "Figure S19.png"
)
publish_manuscript_png(
  output_png_path("subclinical_ptb15", "acfpermonth_", acf_permonth_output_name),
  "Figure S20.png"
)

keep_figures <- c(
  "Figure 2-reduction percentage.pdf",
  "Figure 2-reduction percentage.png",
  "Figure 3-asympto proportion.pdf",
  "Figure 3-asympto proportion.png",
  "Figure 4.pdf",
  "Figure 4.png",
  "Figure S3.png",
  "Figure S4.png",
  "Figure S6.png",
  "Figure S9.png",
  "Figure S10.png",
  "Figure S11.png",
  "Figure S12.png",
  "Figure S13.png",
  "Figure S14.png",
  "Figure S15.png",
  "Figure S16.png",
  "Figure S17.png",
  "Figure S18.png",
  "Figure S19.png",
  "Figure S20.png"
)
extra_files <- list.files(manuscript_figure_dir, full.names = TRUE)
extra_files <- extra_files[file.info(extra_files)$isdir %in% FALSE]
extra_files <- extra_files[!basename(extra_files) %in% keep_figures]
if (length(extra_files) > 0L) {
  unlink(extra_files)
}

cat("Adopted manuscript figures written to ", manuscript_figure_dir, "\n", sep = "")
cat("Kept: ", paste(keep_figures, collapse = ", "), "\n", sep = "")
cat("plot_allResult_adopted.R finished.\n")
