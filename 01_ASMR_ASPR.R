suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(grid)
  library(sf)
})

main_file <- "data/main_asia27.csv"
correlation_dir <- "output/ASMR_ASPR_correlation"
subtype_dir <- "output/ASMR_subtypes"
dir.create(subtype_dir, recursive = TRUE, showWarnings = FALSE)

local({
  options(stringsAsFactors = FALSE, scipen = 6, warn = 1)
  set.seed(20261017)

  OUT <- correlation_dir
  MAIN_FILE <- main_file

  for (folder in c("tables", "figures")) {
    dir.create(file.path(OUT, folder), recursive = TRUE, showWarnings = FALSE)
  }
  write_csv <- function(x, name, folder = "tables") {
    write.csv(x, file.path(OUT, folder, paste0(name, ".csv")),
              row.names = FALSE, na = "", fileEncoding = "UTF-8")
  }
  fmt_p_label <- function(p, label = "P") {
    if (p < 0.001) paste0(label, " < 0.001") else paste0(label, " = ", formatC(p, format = "f", digits = 3))
  }
  fmt_r <- function(x) formatC(x, format = "f", digits = 2)
  axis_label <- function(x) format(round(x), big.mark = ",", scientific = FALSE, trim = TRUE)

  if (!file.exists(MAIN_FILE)) stop("Input file not found: ", MAIN_FILE)
  main_all <- read.csv(MAIN_FILE, check.names = FALSE, fileEncoding = "UTF-8")
  required <- c("population_group", "location", "sex", "age", "cause", "metric",
                "year", "measure", "val", "lower", "upper")
  missing_columns <- setdiff(required, names(main_all))
  if (length(missing_columns)) stop("Missing columns: ", paste(missing_columns, collapse = ", "))
  if (sum(!complete.cases(main_all[c(required)])) > 0L) {
    stop("Missing source fields or estimates found; rows will not be silently dropped.")
  }
  source_key <- c("population_group", "location", "sex", "age", "cause", "metric", "year", "measure")
  if (anyDuplicated(main_all[source_key])) stop("Duplicate source keys found.")
  if (!all(is.finite(as.matrix(main_all[c("val", "lower", "upper")])))) {
    stop("Non-finite estimates or limits found.")
  }
  if (any(main_all$age != "Age-standardized") || any(main_all$metric != "Rate") ||
      any(main_all$population_group != "All Population")) {
    stop("Input includes records outside All Population, Age-standardized, Rate.")
  }
  causes <- c("Stroke", "Ischemic stroke", "Intracerebral hemorrhage",
              "Subarachnoid hemorrhage")
  cause_labels <- c("Stroke" = "All stroke",
                    "Ischemic stroke" = "Ischaemic stroke",
                    "Intracerebral hemorrhage" = "Intracerebral haemorrhage",
                    "Subarachnoid hemorrhage" = "Subarachnoid haemorrhage")
  sexes <- c("Female", "Male")
  sex_labels <- c("Female" = "Women", "Male" = "Men")
  measures <- c("Deaths", "Prevalence")
  if (nrow(main_all) != 864L || length(unique(main_all$location)) != 27L ||
      !setequal(unique(as.integer(main_all$year)), c(2013L, 2023L)) ||
      !setequal(unique(main_all$sex), sexes) ||
      !setequal(unique(main_all$cause), causes) ||
      !setequal(unique(main_all$measure), measures)) {
    stop("Source dimensions differ from the expected 27 locations, two years, two sexes, four causes, and two measures.")
  }

  main <- main_all[main_all$year == 2023, ]
  if (nrow(main) != 432L) stop("Expected 432 source rows for 2023; found ", nrow(main), ".")

  join_key <- c("population_group", "location", "sex", "age", "cause", "metric", "year")
  deaths <- main[main$measure == "Deaths", c(join_key, "val", "lower", "upper")]
  names(deaths)[(length(join_key) + 1L):ncol(deaths)] <- c("ASMR", "ASMR_lower", "ASMR_upper")
  prevalence <- main[main$measure == "Prevalence", c(join_key, "val", "lower", "upper")]
  names(prevalence)[(length(join_key) + 1L):ncol(prevalence)] <- c("ASPR", "ASPR_lower", "ASPR_upper")
  pairs <- merge(deaths, prevalence, by = join_key, all = TRUE, sort = TRUE)
  if (nrow(pairs) != 216L || any(!complete.cases(pairs[c("ASMR", "ASPR")])) ||
      any(pairs$ASMR <= 0) || any(pairs$ASPR <= 0)) {
    stop("2023 ASMR-ASPR pairs are incomplete, non-positive, or have unexpected dimensions.")
  }
  if (length(unique(pairs$location)) != 27L ||
      length(unique(interaction(pairs$cause, pairs$sex, drop = TRUE))) != 8L) {
    stop("Expected eight complete strata with 27 locations each.")
  }
  write_csv(pairs, "paired_country_rates_2023")

  groups <- split(pairs, interaction(pairs$cause, pairs$sex, drop = TRUE, lex.order = TRUE))
  results <- do.call(rbind, lapply(groups, function(d) {
    d <- d[order(d$location), ]
    if (nrow(d) != 27L || stats::sd(d$ASMR) == 0 || stats::sd(d$ASPR) == 0) {
      stop("A 2023 cause-sex stratum does not have 27 usable observations and variation.")
    }
    pearson <- stats::cor.test(d$ASPR, d$ASMR, method = "pearson",
                               alternative = "two.sided")
    spearman <- stats::cor.test(d$ASPR, d$ASMR, method = "spearman",
                                alternative = "two.sided", exact = FALSE)
    loo <- vapply(seq_len(nrow(d)), function(i) {
      stats::cor(d$ASPR[-i], d$ASMR[-i], method = "pearson")
    }, numeric(1))
    names(loo) <- d$location
    data.frame(
      year = 2023, cause = d$cause[1], cause_label = unname(cause_labels[d$cause[1]]),
      sex = d$sex[1], sex_label = unname(sex_labels[d$sex[1]]), n_locations = nrow(d),
      pearson_r = unname(pearson$estimate),
      pearson_ci95_lower = unname(pearson$conf.int[1]),
      pearson_ci95_upper = unname(pearson$conf.int[2]),
      pearson_p = pearson$p.value,
      spearman_rho = unname(spearman$estimate), spearman_p = spearman$p.value,
      loo_r_min = min(loo), loo_r_max = max(loo),
      loo_min_when_excluding = names(loo)[which.min(loo)],
      loo_max_when_excluding = names(loo)[which.max(loo)],
      loo_sign_changed = any(sign(loo) != sign(unname(pearson$estimate))),
      stringsAsFactors = FALSE
    )
  }))
  results$p_holm_8_tests <- stats::p.adjust(results$pearson_p, method = "holm")
  results <- results[order(match(results$cause, causes), match(results$sex, sexes)), ]
  row.names(results) <- NULL
  write_csv(results, "Table1_2023_correlations")

  range_with_padding <- function(x, fraction = 0.06) {
    bounds <- range(x, finite = TRUE)
    span <- diff(bounds)
    padding <- if (span > 0) span * fraction else max(abs(bounds[1]) * fraction, 1)
    c(max(0, bounds[1] - padding), bounds[2] + padding)
  }

  previous_theme <- theme_set(theme_minimal(base_size = 10, base_family = "sans") + theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(colour = "#E6EBEF", linewidth = 0.35),
    axis.line = element_line(colour = "#44515C", linewidth = 0.35),
    axis.ticks = element_line(colour = "#67737D", linewidth = 0.3),
    plot.title = element_text(face = "bold", size = 13, colour = "#1C2C39",
                              hjust = 0.5, margin = margin(b = 3)),
    axis.title = element_text(size = 9.5, colour = "#263642"),
    axis.text = element_text(size = 8.5, colour = "#374550"),
    plot.margin = margin(10, 12, 9, 10)
  ))
  palette <- list(point = "#275D73", line = "#C45B48", ribbon = "#E6B3A8")
  file_cause <- c("Stroke" = "All_stroke",
                  "Ischemic stroke" = "Ischemic_stroke",
                  "Intracerebral hemorrhage" = "Intracerebral_hemorrhage",
                  "Subarachnoid hemorrhage" = "Subarachnoid_hemorrhage")
  figure_n <- 0L
  plot_collection <- list()

  for (cause in causes) {
    cause_data <- pairs[pairs$cause == cause, ]
    for (sex in sexes) {
      figure_n <- figure_n + 1L
      d <- cause_data[cause_data$sex == sex, ]
      stat <- results[results$cause == cause & results$sex == sex, ]

      xlim <- range_with_padding(d$ASPR)
      ylim <- range_with_padding(d$ASMR)

      stat_text <- paste0("Pearson r = ", fmt_r(stat$pearson_r),
                          "\n", fmt_p_label(stat$pearson_p, "P"))
      x_annot <- xlim[1] + 0.025 * diff(xlim)
      y_annot <- ylim[2] - 0.025 * diff(ylim)

      p <- ggplot(d, aes(x = ASPR, y = ASMR)) +
        geom_smooth(method = "lm", formula = y ~ x, se = TRUE,
                    colour = palette$line, fill = palette$ribbon,
                    alpha = 0.28, linewidth = 0.8) +
        geom_point(size = 2.2, alpha = 0.88, colour = palette$point) +
        annotate("label", x = x_annot, y = y_annot, label = stat_text,
                 hjust = 0, vjust = 1, size = 2.8, lineheight = 1.08,
                 colour = "#263642", fill = "white", alpha = 0.93,
                 label.padding = grid::unit(0.16, "lines")) +

        scale_x_continuous(labels = axis_label, breaks = scales::pretty_breaks(n = 5)) +
        scale_y_continuous(labels = axis_label, breaks = scales::pretty_breaks(n = 5)) +
        coord_cartesian(xlim = xlim, ylim = ylim, expand = FALSE, clip = "on") +
        labs(title = paste0(unname(cause_labels[cause]), " in ", unname(sex_labels[sex])),
             x = "Age-standardized prevalence rate (per 100,000)",
             y = "Age-standardized mortality rate (per 100,000)")

      plot_collection[[paste(cause, sex, sep = "__")]] <- p
      stem <- paste0("Figure", figure_n, "_2023_", file_cause[cause], "_",
                     if (sex == "Female") "Women" else "Men")
      base <- file.path(OUT, "figures", stem)

      ggsave(paste0(base, ".png"), p, width = 5.6, height = 4.35,
             dpi = 300, device = grDevices::png, type = "cairo", bg = "white")
      ggsave(paste0(base, ".pdf"), p, width = 5.6, height = 4.35,
             device = grDevices::cairo_pdf, bg = "white")
      ggsave(paste0(base, ".svg"), p, width = 5.6, height = 4.35,
             device = grDevices::svg, bg = "white")
    }
  }

  panel_order <- c(
    "Stroke__Male", "Stroke__Female",
    "Ischemic stroke__Male", "Ischemic stroke__Female",
    "Intracerebral hemorrhage__Male", "Intracerebral hemorrhage__Female",
    "Subarachnoid hemorrhage__Male", "Subarachnoid hemorrhage__Female"
  )
  draw_combined_figure <- function() {
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(nrow = 2, ncol = 4)))
    for (i in seq_along(panel_order)) {
      row <- (i - 1L) %/% 4L + 1L
      column <- (i - 1L) %% 4L + 1L
      grid::pushViewport(grid::viewport(layout.pos.row = row, layout.pos.col = column))
      grid::grid.draw(ggplot2::ggplotGrob(plot_collection[[panel_order[i]]]))
      grid::popViewport()
    }
    grid::popViewport()
  }

  combined_base <- file.path(OUT, "figures", "Figure_2023_ASMR_ASPR_correlations_2x4")
  grDevices::png(paste0(combined_base, ".png"), width = 22.4, height = 8.7,
                 units = "in", res = 300, type = "cairo", bg = "white")
  draw_combined_figure()
  grDevices::dev.off()
  grDevices::cairo_pdf(paste0(combined_base, ".pdf"), width = 22.4,
                       height = 8.7, bg = "white")
  draw_combined_figure()
  grDevices::dev.off()
  grDevices::svg(paste0(combined_base, ".svg"), width = 22.4,
                 height = 8.7, bg = "white")
  draw_combined_figure()
  grDevices::dev.off()
  theme_set(previous_theme)
})

local({
  output_dir <- subtype_dir
  input_csv <- main_file

  subtype_names <- c(
    "Ischemic stroke" = "Ischaemic stroke",
    "Intracerebral hemorrhage" = "Intracerebral haemorrhage",
    "Subarachnoid hemorrhage" = "Subarachnoid haemorrhage"
  )
  subtype_rows <- setNames(rev(seq_along(subtype_names)), names(subtype_names))

  data <- read.csv(input_csv, fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
  asmr <- subset(
    data, year == 2023 & age == "Age-standardized" & metric == "Rate" &
      measure == "Deaths" & cause %in% names(subtype_names) & sex %in% c("Female", "Male"),
    select = c(location, cause, sex, val)
  )
  stopifnot(nrow(asmr) == 162L, !anyDuplicated(asmr[c("location", "cause", "sex")]),
            all(is.finite(asmr$val) & asmr$val > 0))
  pairs <- reshape(asmr, idvar = c("location", "cause"), timevar = "sex", direction = "wide")
  stopifnot(nrow(pairs) == 81L, all(table(pairs$cause) == 27L),
            all(table(pairs$location) == length(subtype_names)),
            all(complete.cases(pairs[c("val.Female", "val.Male")])))
  pairs$ratio <- pairs$val.Female / pairs$val.Male
  pairs$row <- unname(subtype_rows[pairs$cause])
  pairs$direction <- ifelse(pairs$ratio < 1, "men", ifelse(pairs$ratio > 1, "women", "equal"))

  point_offsets <- function(ratios) {
    x <- log10(ratios)
    positions <- numeric(length(x))
    offsets <- c(0, -1, 1, -2, 2, -3, 3) * 0.102
    for (i in seq_along(x)) {
      previous <- seq_len(i - 1L)
      neighbors <- previous[abs(x[previous] - x[i]) < 0.022]
      positions[i] <- setdiff(offsets, positions[neighbors])[1]
    }
    stopifnot(!anyNA(positions))
    positions
  }
  pairs <- pairs[order(pairs$row, pairs$ratio, pairs$location), ]
  pairs$point_y <- pairs$row + 0.10
  for (subtype in names(subtype_names)) {
    is_subtype <- pairs$cause == subtype
    pairs$point_y[is_subtype] <- pairs$point_y[is_subtype] + point_offsets(pairs$ratio[is_subtype])
  }

  summary <- do.call(rbind, lapply(names(subtype_names), function(subtype) {
    group <- pairs[pairs$cause == subtype, ]
    data.frame(
      subtype = unname(subtype_names[subtype]), row = unname(subtype_rows[subtype]),
      median_female_asmr = median(group$val.Female), median_male_asmr = median(group$val.Male),
      median_ratio = median(group$ratio), male_higher = sum(group$direction == "men"),
      female_higher = sum(group$direction == "women"), equal = sum(group$direction == "equal")
    )
  }))

  font_family <- "Arial"
  ink <- "#1E2B39"
  muted <- "#526374"
  rule <- "#DBE2E9"
  palette <- c(men = "#34688D", women = "#B6553D", equal = "#667581")
  axis_limits <- c(0.54, 3.66)
  ratio_breaks <- c(0.4, 0.5, 0.75, 1, 1.5, 2, 3)

  dot_plot <- ggplot(pairs, aes(ratio, point_y)) +
    geom_hline(yintercept = c(1.5, 2.5), colour = rule, linewidth = 0.30) +
    geom_vline(xintercept = 1, colour = muted, linewidth = 0.48, linetype = "dashed") +
    geom_point(aes(fill = direction), shape = 21, colour = "white", size = 2.72,
               stroke = 0.32, alpha = 0.90) +
    geom_point(data = summary, aes(median_ratio, row - 0.27), inherit.aes = FALSE,
               shape = 23, size = 3.00, fill = ink, colour = ink, stroke = 0.32) +
    scale_fill_manual(values = palette, guide = "none") +
    scale_x_log10(breaks = ratio_breaks, labels = as.character(ratio_breaks),
                  limits = c(0.36, 3.15), expand = expansion(mult = 0)) +
    scale_y_continuous(breaks = 1:3, labels = unname(rev(subtype_names)), limits = axis_limits,
                       expand = expansion(mult = 0)) +
    labs(x = "Female / male age-standardised mortality rate (log scale)", y = NULL) +
    theme_minimal(base_family = font_family, base_size = 11) +
    theme(
      panel.grid.major.x = element_line(colour = "#EDF1F5", linewidth = 0.35),
      panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
      axis.ticks = element_blank(), axis.text.x = element_text(colour = muted, margin = margin(t = 6)),
      axis.text.y = element_text(colour = ink, face = "bold", margin = margin(r = 12)),
      axis.title.x = element_text(colour = ink, margin = margin(t = 12)),
      plot.margin = margin(0, 10, 0, 0)
    )

  count_plot <- ggplot(summary) +
    geom_hline(yintercept = c(1.5, 2.5), colour = rule, linewidth = 0.30) +
    annotate("text", x = 1, y = 3.48, label = "Men\nhigher", family = font_family,
             colour = palette[["men"]], size = 3.2, lineheight = .9) +
    annotate("text", x = 2, y = 3.48, label = "Women\nhigher", family = font_family,
             colour = palette[["women"]], size = 3.2, lineheight = .9) +
    geom_text(aes(x = 1, y = row, label = male_higher), family = font_family,
              colour = palette[["men"]], size = 4.9, fontface = "bold") +
    geom_text(aes(x = 2, y = row, label = female_higher), family = font_family,
              colour = palette[["women"]], size = 4.9, fontface = "bold") +
    scale_x_continuous(limits = c(0.46, 2.54), expand = expansion(mult = 0)) +
    scale_y_continuous(limits = axis_limits, expand = expansion(mult = 0)) +
    theme_void(base_family = font_family) +
    theme(plot.margin = margin(0, 0, 0, 10))

  figure <- (dot_plot + count_plot + plot_layout(widths = c(4.45, 1.55))) + plot_annotation(
    title = "Sex differences in mortality by stroke subtype, 2023",
    subtitle = "27 Asian countries and territories",
    caption = "Each point represents one location; diamonds indicate median ratios. The dashed line marks parity. Counts are shown on the right.",
    theme = theme(
      text = element_text(family = font_family),
      plot.title = element_text(size = 18, face = "bold", colour = ink, margin = margin(b = 6)),
      plot.subtitle = element_text(size = 10.5, colour = muted, margin = margin(b = 13)),
      plot.caption = element_text(size = 9, colour = muted, hjust = 0, margin = margin(t = 15)),
      plot.margin = margin(19, 20, 15, 19),
      plot.background = element_rect(fill = "white", colour = NA)
    )
  )

  ggsave(file.path(output_dir, "subtype_asmr_sex_2023.pdf"), figure,
         device = grDevices::cairo_pdf, width = 8.05, height = 4.58, bg = "white")
  ggsave(file.path(output_dir, "subtype_asmr_sex_2023.png"), figure,
         device = ragg::agg_png, width = 8.05, height = 4.58, dpi = 300, bg = "white")
})

local({
  output_dir <- subtype_dir
  data_file <- main_file

  subtypes <- c("Ischemic stroke" = "Ischaemic stroke",
                "Intracerebral hemorrhage" = "Intracerebral haemorrhage",
                "Subarachnoid hemorrhage" = "Subarachnoid haemorrhage")
  raw <- read.csv(data_file, fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
  asmr <- subset(raw, year == 2023 & measure == "Deaths" & age == "Age-standardized" &
                 metric == "Rate" & population_group == "All Population" &
                 cause %in% names(subtypes) & sex %in% c("Female", "Male"),
                 select = c(location, cause, sex, val))
  stopifnot(nrow(asmr) == 162L, !anyDuplicated(asmr[c("location", "cause", "sex")]),
            all(is.finite(asmr$val) & asmr$val > 0))
  pairs <- reshape(asmr, idvar = c("location", "cause"), timevar = "sex", direction = "wide")
  stopifnot(nrow(pairs) == 81L, all(table(pairs$cause) == 27L),
            all(table(pairs$location) == 3L), all(complete.cases(pairs)))
  pairs$ratio <- pairs$val.Female / pairs$val.Male

  edges <- c(0.5, 0.625, 0.8, 1, 1.25, 1.6, 2)
  colours <- rev(RColorBrewer::brewer.pal(8, "RdYlBu"))
  palette <- c(setNames(colours, as.character(1:8)), equal = "#F3F3F3")
  pairs$band <- as.character(findInterval(pairs$ratio, edges) + 1L)
  pairs$band[pairs$ratio == 1] <- "equal"

  world <- sf::st_as_sf(maps::map("world", plot = FALSE, fill = TRUE))
  locations <- sort(unique(pairs$location))
  polygons <- world[match(locations, world$ID), ]
  stopifnot(identical(as.character(polygons$ID), locations),
            !any(sf::st_is_empty(polygons)), nrow(polygons) == 27L)
  singapore <- sf::st_coordinates(polygons[polygons$ID == "Singapore", ])
  sg_outline <- data.frame(x = singapore[, "X"], y = singapore[, "Y"],
                           ring = interaction(as.data.frame(singapore[, grep("^L", colnames(singapore)), drop = FALSE])))

  sg_outline$x <- 36.7 + 21 * (sg_outline$x - mean(range(sg_outline$x)))
  sg_outline$y <- -4.6 + 21 * (sg_outline$y - mean(range(sg_outline$y)))

  ink <- "#181818"
  serif <- "Times New Roman"
  sans <- "Arial"
  panels <- list()
  for (subtype in names(subtypes)) {
    d <- pairs[pairs$cause == subtype, ]
    i <- match(polygons$ID, d$location)
    shape <- polygons
    shape$band <- d$band[i]
    stopifnot(!anyNA(i), identical(d$location[i], as.character(shape$ID)))
    men <- sum(d$ratio < 1)
    women <- sum(d$ratio > 1)
    equal <- sum(d$ratio == 1)
    counts <- sprintf("Male higher in %d   |   Female higher in %d", men, women)
    if (equal) counts <- paste0(counts, "   |   Equal in ", equal)
    sg_colour <- unname(palette[shape$band[shape$ID == "Singapore"]])
    p <- ggplot(shape) +
      geom_sf(aes(fill = band), colour = "#262626", linewidth = .17, linejoin = "round") +
      annotate("rect", xmin = 31, xmax = 61, ymin = -8.6, ymax = -.6,
               fill = "white", colour = "#999999", linewidth = .16) +
      geom_polygon(data = sg_outline, aes(x, y, group = ring), inherit.aes = FALSE,
                   fill = sg_colour, colour = "#262626", linewidth = .20) +
      annotate("text", x = 42, y = -4.55, label = "Singapore\n(enlarged)", hjust = 0,
               size = 2.15, lineheight = .96, family = sans, colour = ink) +
      scale_fill_manual(values = palette, guide = "none") +
      coord_sf(crs = sf::st_crs(polygons), default_crs = sf::st_crs(polygons),
               xlim = c(24, 147), ylim = c(-12, 57), expand = FALSE, datum = NA) +
      labs(title = subtypes[[subtype]], subtitle = counts) +
      theme_void(base_family = sans) +
      theme(plot.title = element_text(family = serif, face = "bold", size = 11.4,
                                      hjust = .5, colour = ink, margin = margin(b = 2.3)),
            plot.subtitle = element_text(size = 7.3, hjust = .5, colour = "#333333",
                                         margin = margin(b = 1.7)),
            plot.margin = margin(1, 4, 0, 4), plot.background = element_rect(fill = "white", colour = NA))

    rendered <- ggplot_build(p)$data[[1]]
    stopifnot(nrow(rendered) == nrow(shape),
              identical(unname(rendered$fill), unname(palette[shape$band])))
    panels[[subtype]] <- p
  }

  draw_panel <- function() {
    grid.newpage()
    pushViewport(viewport(layout = grid.layout(3, 1, heights = unit.c(
      unit(23, "bigpts"), unit(1, "null"), unit(33, "bigpts")))))
    pushViewport(viewport(layout.pos.row = 1))
    grid.text("f", x = .020, y = .48, just = "left",
              gp = gpar(fontfamily = serif, fontface = "bold", fontsize = 22, col = ink))
    grid.text("Sex differences in age-standardised stroke mortality, 2023",
              x = .5, y = .48, gp = gpar(fontfamily = serif, fontface = "bold", fontsize = 12.2, col = ink))
    popViewport()
    pushViewport(viewport(layout.pos.row = 2))
    grid.draw(patchworkGrob(wrap_plots(panels, nrow = 1)))
    popViewport()
    pushViewport(viewport(layout.pos.row = 3))

    left <- .30
    width <- .40
    for (k in seq_along(colours)) {
      grid.rect(x = left + width * (k - .5) / 8, y = .53, width = width / 8,
                height = unit(6.7, "bigpts"), gp = gpar(fill = colours[k], col = "#686868", lwd = .38))
    }
    grid.text(c("0.50", "0.625", "0.80", "1.00", "1.25", "1.60", "2.00"),
              x = left + width * (1:7) / 8, y = .21, gp = gpar(fontfamily = sans, fontsize = 7.1, col = ink))
    grid.text("Female / male ASMR", x = left - .018, y = .53, just = "right",
              gp = gpar(fontfamily = serif, fontface = "bold", fontsize = 9.1, col = ink))
    grid.text(c("Higher in men", "Higher in women"), x = left + width * c(.25, .75), y = .87,
              gp = gpar(fontfamily = sans, fontsize = 7.2, col = ink))
    if (any(pairs$band == "equal")) {
      grid.rect(x = .77, y = .53, width = .02, height = unit(6.7, "bigpts"),
                gp = gpar(fill = palette[["equal"]], col = "#686868", lwd = .4))
      grid.text("Equal", x = .785, y = .53, just = "left", gp = gpar(fontfamily = sans, fontsize = 7.2))
    }
    popViewport(2)
  }

  stem <- file.path(output_dir, "subtype_asmr_ratio_maps_2023")
  cairo_pdf(paste0(stem, ".pdf"), width = 10.5, height = 2.95, family = sans, bg = "white")
  tryCatch(draw_panel(), finally = dev.off())
  ragg::agg_png(paste0(stem, ".png"), width = 10.5, height = 2.95,
                units = "in", res = 300, background = "white")
  tryCatch(draw_panel(), finally = dev.off())
  print(with(pairs, table(cause, ifelse(ratio < 1, "Male higher", ifelse(ratio > 1, "Female higher", "Equal")))))
})
