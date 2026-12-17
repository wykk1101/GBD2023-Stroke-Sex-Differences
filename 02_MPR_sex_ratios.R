suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(grid)
})

main_file <- "data/main_asia27.csv"
output_dir <- "output"

local({
  out <- file.path(output_dir, "MPR_forest_colour")
  dir.create(out, showWarnings = FALSE, recursive = TRUE)

  main <- data.table::fread(main_file)

  mpr <- main %>%
    pivot_wider(names_from  = measure,
                values_from = c(val, upper, lower)) %>%
    rename(ASMR    = val_Deaths,    ASPR    = val_Prevalence,
           ASMR_lo = lower_Deaths, ASPR_lo = lower_Prevalence,
           ASMR_hi = upper_Deaths, ASPR_hi = upper_Prevalence) %>%
    rowwise() %>%
    mutate(
      se_ASMR = (ASMR_hi - ASMR_lo) / 3.92,
      se_ASPR = (ASPR_hi - ASPR_lo) / 3.92,
      MPR     = ASMR / ASPR * 1000,
      se_MPR  = MPR * sqrt((se_ASMR / ASMR)^2 + (se_ASPR / ASPR)^2),
      MPR_lo  = pmax(MPR - 1.96 * se_MPR, 0),
      MPR_hi  = MPR + 1.96 * se_MPR
    ) %>%
    ungroup()

  stroke <- mpr %>%
    filter(cause == "Stroke") %>%
    select(location, year, sex, ASMR, ASPR, MPR, MPR_lo, MPR_hi) %>%
    pivot_wider(names_from  = sex,
                values_from = c(ASMR, ASPR, MPR, MPR_lo, MPR_hi))

  country <- stroke %>%
    mutate(
      ratio  = MPR_Female / MPR_Male,
      log_r  = log(ratio),
      se_log = sqrt(((MPR_hi_Male - MPR_lo_Male) / 3.92 / MPR_Male)^2 +
                    ((MPR_hi_Female - MPR_lo_Female) / 3.92 / MPR_Female)^2),
      lo     = exp(log_r - 1.96 * se_log),
      hi     = exp(log_r + 1.96 * se_log)
    )

  region_map <- c(
    "China"="East Asia", "Japan"="East Asia", "South Korea"="East Asia",
    "North Korea"="East Asia", "Mongolia"="East Asia", "Taiwan"="East Asia",
    "Vietnam"="East Asia", "Philippines"="East Asia", "Thailand"="East Asia",
    "Cambodia"="Southeast Asia", "Indonesia"="Southeast Asia",
    "Malaysia"="Southeast Asia", "Myanmar"="Southeast Asia",
    "Singapore"="Southeast Asia",
    "Bangladesh"="South Asia", "India"="South Asia", "Nepal"="South Asia",
    "Pakistan"="South Asia", "Sri Lanka"="South Asia",
    "Kazakhstan"="Central Asia", "Kyrgyzstan"="Central Asia",
    "Uzbekistan"="Central Asia",
    "Afghanistan"="West Asia", "Bhutan"="West Asia", "Iran"="West Asia",
    "Saudi Arabia"="West Asia", "Turkey"="West Asia"
  )
  country$region <- region_map[country$location]

  asia_pooled <- country %>%
    group_by(year) %>%
    summarise(
      log_pool = sum(log_r / se_log^2) / sum(1 / se_log^2),
      se_pool  = 1 / sqrt(sum(1 / se_log^2)),
      .groups  = "drop"
    ) %>%
    mutate(
      ratio    = exp(log_pool),
      lo       = exp(log_pool - 1.96 * se_pool),
      hi       = exp(log_pool + 1.96 * se_pool),
      location = "Asia (pooled)",
      region   = NA
    ) %>%
    select(location, year, region, ratio, lo, hi)

  order_2023 <- country %>% filter(year == 2023) %>% arrange(ratio) %>% pull(location)

  plot_dat <- bind_rows(asia_pooled, country %>% select(location, year, region,
                                                        ratio, lo, hi)) %>%
    mutate(location = factor(location,
                             levels = c("Asia (pooled)", order_2023)))

  region_pal <- c(
    "East Asia"      = "#2ca02c",
    "Southeast Asia" = "#ff7f0e",
    "South Asia"     = "#9467bd",
    "Central Asia"   = "#e377c2",
    "West Asia"      = "#1f77b4"
  )

  p <- ggplot(plot_dat, aes(x = ratio, y = location)) +

    geom_vline(xintercept = 1, linetype = "dashed", color = "grey40") +

    geom_errorbar(aes(xmin = lo, xmax = hi, color = region),
                  orientation = "y", width = 0.4,
                  linewidth = 0.55, alpha = 0.85) +

    geom_point(data = subset(plot_dat, !is.na(region)),
               aes(fill = region),
               shape = 21, size = 3.2, color = "grey20", stroke = 0.4) +

    geom_point(data = subset(plot_dat, is.na(region)),
               shape = 23, size = 4, fill = "black", color = "black") +

    scale_x_log10(
      breaks  = c(0.3, 0.5, 0.7, 1, 1.5, 2, 3, 4),
      limits  = c(0.22, 4.0),
      expand  = expansion(mult = c(0.02, 0.02))
    ) +

    scale_fill_manual(values = region_pal, name = "Region", na.value = "black") +
    scale_color_manual(values = region_pal, name = "Region", na.value = "black",
                       guide = "none") +

    facet_wrap(~ year, ncol = 2) +

    labs(
      title    = "Figure 2 (v3). Sex ratio of stroke fatality in 27 Asian countries",
      subtitle = "Total stroke only  ·  2013 vs 2023  ·  point = ratio, bar = 95% CI",
      x        = "MPR ratio (Female / Male)  —  log10 scale",
      y        = NULL,
      caption  = paste("Data: GBD 2023.  MPR = ASMR/ASPR × 1000.",
                       "Asia-aggregate via inverse-variance meta-analysis on log-ratio.")
    ) +

    theme_bw(base_size = 12) +
    theme(
      plot.title    = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(color = "grey30", size = 10.5),
      plot.caption  = element_text(color = "grey50", hjust = 0, size = 9),
      strip.background = element_rect(fill = "white", color = "grey40"),
      strip.text       = element_text(face = "bold", size = 13),
      panel.grid.major.y = element_blank(),
      panel.grid.major.x = element_line(color = "grey92", linewidth = 0.3),
      panel.grid.minor   = element_blank(),
      axis.text.y = element_text(
        size = 9.5, color = "grey15",
        face = ifelse(levels(plot_dat$location) == "Asia (pooled)",
                      "bold.italic", "plain")
      ),
      axis.text.x     = element_text(size = 9.5, color = "grey25"),
      axis.title.x    = element_text(face = "bold"),
      legend.position = "bottom",
      legend.key.size = unit(0.4, "cm"),
      legend.title    = element_text(face = "bold", size = 9),
      legend.text     = element_text(size = 9),
      plot.margin     = margin(10, 15, 8, 10)
    ) +
    guides(fill = guide_legend(nrow = 1, override.aes = list(size = 4, color = NA)))

  ggsave(file.path(out, "Figure2_v3_stroke_sex_ratio.pdf"),
         p, width = 15, height = 7)

  table_out <- country %>%
    mutate(region = region_map[location]) %>%
    select(location, region, year,
           MPR_Male, MPR_lo_Male, MPR_hi_Male,
           MPR_Female, MPR_lo_Female, MPR_hi_Female,
           ratio, lo, hi) %>%
    arrange(year, region, ratio) %>%
    mutate(across(where(is.numeric), ~ round(., 3)))

  pooled_tbl <- asia_pooled %>%
    mutate(region = "Asia (pooled)",
           MPR_Male = NA, MPR_lo_Male = NA, MPR_hi_Male = NA,
           MPR_Female = NA, MPR_lo_Female = NA, MPR_hi_Female = NA) %>%
    select(location, region, year, MPR_Male, MPR_lo_Male, MPR_hi_Male,
           MPR_Female, MPR_lo_Female, MPR_hi_Female, ratio, lo, hi) %>%
    mutate(across(where(is.numeric), ~ round(., 3)))

  table_out <- bind_rows(table_out, pooled_tbl) %>% arrange(year, region, ratio)

  data.table::fwrite(table_out, file.path(out, "Table_sex_ratio_stroke.csv"))
  openxlsx::write.xlsx(table_out,
             file.path(out, "Table_sex_ratio_stroke.xlsx"),
             overwrite = TRUE)

})

local({
  input_file <- main_file
  out <- file.path(output_dir, "MPR_forest_monochrome")
  stopifnot(file.exists(input_file))
  dir.create(out, recursive = TRUE, showWarnings = FALSE)

  main <- data.table::fread(input_file)
  mpr <- main %>%
    pivot_wider(names_from = measure, values_from = c(val, upper, lower)) %>%
    rename(ASMR = val_Deaths, ASPR = val_Prevalence,
           ASMR_lo = lower_Deaths, ASPR_lo = lower_Prevalence,
           ASMR_hi = upper_Deaths, ASPR_hi = upper_Prevalence) %>%
    rowwise() %>%
    mutate(
      se_ASMR = (ASMR_hi - ASMR_lo) / 3.92,
      se_ASPR = (ASPR_hi - ASPR_lo) / 3.92,
      MPR = ASMR / ASPR * 1000,
      se_MPR = MPR * sqrt((se_ASMR / ASMR)^2 + (se_ASPR / ASPR)^2),
      MPR_lo = pmax(MPR - 1.96 * se_MPR, 0),
      MPR_hi = MPR + 1.96 * se_MPR
    ) %>%
    ungroup()

  stroke <- mpr %>%
    filter(cause == "Stroke") %>%
    select(location, year, sex, ASMR, ASPR, MPR, MPR_lo, MPR_hi) %>%
    pivot_wider(names_from = sex,
                values_from = c(ASMR, ASPR, MPR, MPR_lo, MPR_hi))

  country <- stroke %>%
    mutate(
      ratio = MPR_Female / MPR_Male,
      log_r = log(ratio),
      se_log = sqrt(((MPR_hi_Male - MPR_lo_Male) / 3.92 / MPR_Male)^2 +
                    ((MPR_hi_Female - MPR_lo_Female) / 3.92 / MPR_Female)^2),
      lo = exp(log_r - 1.96 * se_log),
      hi = exp(log_r + 1.96 * se_log)
    )

  region_map <- c(
    "China" = "East Asia", "Japan" = "East Asia", "South Korea" = "East Asia",
    "North Korea" = "East Asia", "Mongolia" = "East Asia", "Taiwan" = "East Asia",
    "Vietnam" = "East Asia", "Philippines" = "East Asia", "Thailand" = "East Asia",
    "Cambodia" = "Southeast Asia", "Indonesia" = "Southeast Asia",
    "Malaysia" = "Southeast Asia", "Myanmar" = "Southeast Asia",
    "Singapore" = "Southeast Asia", "Bangladesh" = "South Asia",
    "India" = "South Asia", "Nepal" = "South Asia", "Pakistan" = "South Asia",
    "Sri Lanka" = "South Asia", "Kazakhstan" = "Central Asia",
    "Kyrgyzstan" = "Central Asia", "Uzbekistan" = "Central Asia",
    "Afghanistan" = "West Asia", "Bhutan" = "West Asia", "Iran" = "West Asia",
    "Saudi Arabia" = "West Asia", "Turkey" = "West Asia"
  )
  country$region <- unname(region_map[country$location])

  asia_pooled <- country %>%
    group_by(year) %>%
    summarise(
      log_pool = sum(log_r / se_log^2) / sum(1 / se_log^2),
      se_pool = 1 / sqrt(sum(1 / se_log^2)),
      .groups = "drop"
    ) %>%
    mutate(ratio = exp(log_pool), lo = exp(log_pool - 1.96 * se_pool),
           hi = exp(log_pool + 1.96 * se_pool),
           location = "Asia (pooled)", region = NA_character_) %>%
    select(location, year, region, ratio, lo, hi)

  stopifnot(nrow(country) == 54L, all(table(country$year) == 27L),
            setequal(country$year, c(2013, 2023)), !anyNA(country$region),
            all(is.finite(country$ratio)), all(country$lo > 0),
            all(country$lo <= country$ratio), all(country$ratio <= country$hi))

  FONT <- "Arial"
  FIG_WIDTH <- 12.6
  FIG_HEIGHT <- 7.1
  INK <- "#202020"
  CI_INK <- "#666666"
  STRIPE <- "#F5F5F5"
  POOLED_BG <- "#E9E9E9"
  X_LIMITS <- c(0.36, 3.8)
  X_BREAKS <- c(0.4, 0.5, 0.7, 1, 1.5, 2, 3)
  COUNTRY_WIDTH <- 1.45
  COUNTRY_GAP <- 0.12
  YEAR_COLUMN_WIDTHS <- c(forest = 3.65, values = 1.55)
  YEAR_GAP <- 0.16

  order_2023 <- country %>% filter(year == 2023) %>% arrange(ratio) %>% pull(location)
  n_country <- length(order_2023)
  positions <- data.frame(
    location = c(rev(order_2023), "Asia (pooled)"),
    y = c(seq(n_country + 1, 2), 0.55)
  )
  plot_dat <- bind_rows(asia_pooled,
                        country %>% select(location, year, region, ratio, lo, hi)) %>%
    left_join(positions, by = "location") %>%
    mutate(value_label = sprintf("%.2f (%.2f\u2013%.2f)", ratio, lo, hi))
  stopifnot(all(plot_dat$lo >= X_LIMITS[1]), all(plot_dat$hi <= X_LIMITS[2]))

  stripe_rows <- positions[seq_len(n_country)[seq_len(n_country) %% 2 == 0], ]
  header_y <- n_country + 2.15
  top_rule_y <- n_country + 1.62
  y_limits <- c(-0.12, n_country + 2.65)

  base_panel <- function(x_limits) {
    ggplot() +
      geom_rect(data = transform(stripe_rows, xmin = x_limits[1], xmax = x_limits[2]),
                aes(xmin = xmin, xmax = xmax, ymin = y - 0.5, ymax = y + 0.5),
                fill = STRIPE,
                colour = NA) +
      annotate("rect", xmin = x_limits[1], xmax = x_limits[2],
               ymin = 0.03, ymax = 1.09, fill = POOLED_BG, colour = NA) +
      annotate("segment", x = x_limits[1], xend = x_limits[2],
               y = top_rule_y, yend = top_rule_y, linewidth = 0.5, colour = INK) +
      annotate("segment", x = x_limits[1], xend = x_limits[2],
               y = 1.34, yend = 1.34, linewidth = 0.35, colour = "#A0A0A0") +
      scale_y_continuous(limits = y_limits, expand = c(0, 0)) +
      theme_void(base_family = FONT, base_size = 11) +
      theme(plot.margin = margin(0, 0, 0, 0),
            plot.background = element_rect(fill = "white", colour = NA),
            legend.position = "none")
  }

  label_panel <- ggplot() +
    geom_text(data = subset(positions, location != "Asia (pooled)"),
              aes(x = 0.025, y = y, label = location), hjust = 0,
              family = FONT, size = 3.35, colour = INK) +
    geom_text(data = subset(positions, location == "Asia (pooled)"),
              aes(x = 0.025, y = y, label = location), hjust = 0,
              family = FONT, fontface = "bold", size = 3.4, colour = INK) +
    annotate("text", x = 0.025, y = header_y, label = "Country", hjust = 0,
             family = FONT, fontface = "bold", size = 3.7, colour = INK) +
    annotate("segment", x = 0.99, xend = 0.99,
             y = 0.03, yend = header_y + 0.32,
             linewidth = 0.3, colour = "#C8C8C8") +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = y_limits, expand = c(0, 0)) +
    theme_void(base_family = FONT, base_size = 11) +
    theme(plot.margin = margin(0, 0, 0, 0),
          plot.background = element_rect(fill = "white", colour = NA))

  forest_panel <- function(selected_year) {
    dat <- filter(plot_dat, year == selected_year)
    pooled <- filter(dat, location == "Asia (pooled)")
    diamond <- data.frame(x = c(pooled$lo, pooled$ratio, pooled$hi, pooled$ratio),
                          y = pooled$y + c(0, 0.30, 0, -0.30))
    grid_lines <- data.frame(x = setdiff(X_BREAKS, 1))
    base_panel(X_LIMITS) +
      geom_segment(data = grid_lines, aes(x = x, xend = x),
                   y = 1.35, yend = top_rule_y,
                   linewidth = 0.25, colour = "#E6E6E6") +
      annotate("segment", x = 1, xend = 1, y = 0.03, yend = top_rule_y,
               linetype = "22", linewidth = 0.55, colour = "#777777") +
      geom_errorbar(data = filter(dat, location != "Asia (pooled)"),
                    aes(y = y, xmin = lo, xmax = hi), orientation = "y",
                    width = 0.20, linewidth = 0.55, colour = CI_INK) +
      geom_point(data = filter(dat, location != "Asia (pooled)"),
                 aes(x = ratio, y = y), shape = 21, size = 2.6,
                 stroke = 0.35, fill = INK, colour = INK) +
      geom_polygon(data = diamond, aes(x = x, y = y), fill = INK, colour = INK,
                   linewidth = 0.35) +
      annotate("text", x = sqrt(prod(X_LIMITS)), y = header_y,
               label = as.character(selected_year), family = FONT,
               fontface = "bold", size = 4.0, colour = INK) +
      scale_x_log10(limits = X_LIMITS, breaks = X_BREAKS,
                    labels = function(x) sprintf("%.1f", x),
                    expand = c(0, 0)) +
      labs(x = "MPR ratio (Female / Male)") +
      theme(axis.text.x = element_text(size = 9.5, colour = INK,
                                       margin = margin(t = 3)),
            axis.ticks.x = element_line(colour = "#888888", linewidth = 0.35),
            axis.ticks.length = grid::unit(1.0, "mm"),
            axis.line.x = element_line(colour = "#A0A0A0", linewidth = 0.35),
            axis.title.x = element_text(size = 10.5, colour = INK,
                                        margin = margin(t = 5)))
  }

  value_panel <- function(selected_year) {
    dat <- filter(plot_dat, year == selected_year)
    base_panel(c(0, 1)) +
      geom_text(data = filter(dat, location != "Asia (pooled)"),
                aes(x = 0.97, y = y, label = value_label), hjust = 1,
                family = FONT, size = 3.15, colour = "#383838") +
      geom_text(data = filter(dat, location == "Asia (pooled)"),
                aes(x = 0.97, y = y, label = value_label), hjust = 1,
                family = FONT, size = 3.15, fontface = "bold", colour = INK) +
      annotate("text", x = 0.97, y = header_y, label = "Ratio (95% CI)",
               hjust = 1, family = FONT, fontface = "bold", size = 3.2, colour = INK) +
      scale_x_continuous(limits = c(0, 1), expand = c(0, 0))
  }

  gap_panel <- plot_spacer() + theme(plot.margin = margin(0, 0, 0, 0))
  p <- wrap_plots(label_panel, gap_panel, forest_panel(2013), value_panel(2013),
                  gap_panel, forest_panel(2023), value_panel(2023),
                  nrow = 1,
                  widths = c(COUNTRY_WIDTH, COUNTRY_GAP, YEAR_COLUMN_WIDTHS,
                             YEAR_GAP, YEAR_COLUMN_WIDTHS)) +
    plot_annotation(
      title = "Sex ratio of stroke MPR across 27 Asian countries",
      subtitle = paste0("2013 vs 2023  |  Female-to-male ratios with approximate 95% confidence intervals"),
      caption = paste0(
        "Points: country estimates; bars: approximate 95% CIs; diamonds: pooled estimates. ",
        "Dashed lines: ratio = 1. Both horizontal axes use the same logarithmic scale.\n",
        "Data: GBD 2023. MPR = ASMR / ASPR \u00d7 1000. ",
        "Pooled estimates use inverse-variance weighting of log ratios."),
      theme = theme(
        text = element_text(family = FONT, colour = INK),
        plot.title = element_text(size = 17, face = "bold", hjust = 0,
                                  margin = margin(b = 4)),
        plot.subtitle = element_text(size = 10, colour = "#555555",
                                     margin = margin(b = 4)),
        plot.caption = element_text(size = 8.2, colour = "#555555", hjust = 0,
                                    lineheight = 1.12, margin = margin(t = 7)),
        plot.margin = margin(8, 10, 7, 10),
        plot.background = element_rect(fill = "white", colour = NA)
      )
    )

  table_out <- country %>%
    select(location, region, year,
           MPR_Male, MPR_lo_Male, MPR_hi_Male,
           MPR_Female, MPR_lo_Female, MPR_hi_Female, ratio, lo, hi) %>%
    mutate(across(where(is.numeric), ~ round(.x, 3)))
  pooled_tbl <- asia_pooled %>%
    mutate(region = "Asia (pooled)",
           MPR_Male = NA_real_, MPR_lo_Male = NA_real_, MPR_hi_Male = NA_real_,
           MPR_Female = NA_real_, MPR_lo_Female = NA_real_, MPR_hi_Female = NA_real_) %>%
    select(all_of(names(table_out))) %>%
    mutate(across(where(is.numeric), ~ round(.x, 3)))
  table_out <- bind_rows(table_out, pooled_tbl) %>% arrange(year, region, ratio)

  data.table::fwrite(table_out, file.path(out, "Table_sex_ratio_stroke.csv"))
  openxlsx::write.xlsx(table_out, file.path(out, "Table_sex_ratio_stroke.xlsx"),
                       overwrite = TRUE)
  data.table::fwrite(plot_dat, file.path(out, "plot_data_full_precision.csv"))

  save_figure <- function(filename, device, ...) {
    ggsave(file.path(out, filename), plot = p, device = device,
            width = FIG_WIDTH, height = FIG_HEIGHT, units = "in", bg = "white", ...)
  }
  save_figure("Figure2_monochrome.pdf", grDevices::cairo_pdf)
  save_figure("Figure2_monochrome.svg", svglite::svglite)
  save_figure("Figure2_monochrome.png", ragg::agg_png, dpi = 300)
  save_figure("Figure2_monochrome.tiff", ragg::agg_tiff, dpi = 600, compression = "lzw")
  save_figure("Figure2_monochrome_preview.png", ragg::agg_png, dpi = 150)
})
