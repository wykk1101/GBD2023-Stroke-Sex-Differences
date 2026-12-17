suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(grid)
  library(sf)
})

main_file <- "data/main_asia27.csv"
risk_file <- "data/risk_asia27.csv"
dictionary_file <- "data/risk_dictionary.csv"
z_dir <- "output/CFI_Z"
ratio_dir <- file.path(z_dir, "ratio_sensitivity")
dir.create(file.path(z_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(z_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(z_dir, "journal_plate"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(ratio_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(ratio_dir, "figures"), recursive = TRUE, showWarnings = FALSE)

local({
  out <- z_dir

  write_table <- function(x, name, folder = "tables") {
    write_csv(x, file.path(out, folder, paste0(name, ".csv")), na = "")
  }
  years <- c(2013L, 2023L)
  causes <- c("Stroke", "Ischemic stroke", "Intracerebral hemorrhage", "Subarachnoid hemorrhage")
  sexes <- c("Female", "Male")
  keys <- c("location", "cause", "sex", "year")
  pair_keys <- c("location", "cause", "year", "risk")
  main <- as_tibble(read.csv(main_file, fileEncoding = "UTF-8"))
  risk <- as_tibble(read.csv(risk_file, fileEncoding = "UTF-8"))
  dictionary <- read_csv(dictionary_file, show_col_types = FALSE) |>
    select(risk = rei, label, label_cn, category = family, order) |>
    mutate(category = recode(category, Tobacco = "Behavioural", `Other behavioural` = "Behavioural")) |>
    arrange(order)
  locations <- sort(unique(main$location))

  stopifnot(all(main$age == "Age-standardized" & main$metric == "Rate" &
        main$population_group == "All Population") &&
        all(risk$age == "Age-standardized" & risk$metric == "Rate" & risk$population_group == "All Population") &&
        setequal(main$measure, c("Deaths", "Prevalence")) && all(risk$measure == "Deaths"))
  stopifnot(length(locations) == 27L && setequal(locations, risk$location) &&
        setequal(main$year, years) && setequal(risk$year, years) && setequal(main$sex, sexes) &&
        setequal(risk$sex, sexes) && setequal(main$cause, causes) && setequal(risk$cause, causes))
  stopifnot(!anyDuplicated(main[c(keys, "measure")]) &&
        !anyDuplicated(risk[c(keys, "rei")]) &&
        all(is.finite(as.matrix(main[c("val", "lower", "upper")]))) &&
        all(is.finite(as.matrix(risk[c("val", "lower", "upper")]))))

  pollution <- risk |>
    filter(rei %in% c("Air pollution", "Particulate matter pollution")) |>
    select(all_of(keys), rei, val, lower, upper) |>
    pivot_wider(names_from = rei, values_from = c(val, lower, upper))
  pollution_matches <- vapply(c("val", "lower", "upper"), function(column) {
    identical(pollution[[paste0(column, "_Air pollution")]],
              pollution[[paste0(column, "_Particulate matter pollution")]])
  }, logical(1))
  stopifnot(all(pollution_matches) &&
        nrow(pollution) == length(locations) * length(causes) * length(sexes) * length(years))
  risk <- filter(risk, rei != "Particulate matter pollution")
  stopifnot(!anyDuplicated(dictionary$risk) && !anyDuplicated(dictionary$order) &&
        setequal(risk$rei, dictionary$risk))

  denominators <- main |>
    select(all_of(keys), measure, val, lower, upper) |>
    pivot_wider(names_from = measure, values_from = c(val, lower, upper)) |>
    transmute(across(all_of(keys)), P = val_Prevalence, P_lo = lower_Prevalence, P_hi = upper_Prevalence,
              D = val_Deaths, D_lo = lower_Deaths, D_hi = upper_Deaths, MPR = 100 * D / P)
  stopifnot(!anyNA(denominators) &&
        nrow(denominators) == length(locations) * length(causes) * length(sexes) * length(years) &&
        all(denominators$P_lo > 0 & denominators$P_lo <= denominators$P & denominators$P <= denominators$P_hi) &&
        all(denominators$D_lo > 0 & denominators$D_lo <= denominators$D & denominators$D <= denominators$D_hi))

  cfi <- risk |>
    transmute(across(all_of(keys)), risk = rei, A = val, A_lo = lower, A_hi = upper) |>
    left_join(denominators, by = keys, relationship = "many-to-one") |>
    left_join(dictionary, by = "risk", relationship = "many-to-one") |>
    mutate(CFI = 100 * A / P,
           CFI_lo = 100 * if_else(A_lo >= 0, A_lo / P_hi, A_lo / P_lo),
           CFI_hi = 100 * if_else(A_hi >= 0, A_hi / P_lo, A_hi / P_hi),
           nonpositive_point = A <= 0,
           nonpositive_lower = A_lo <= 0,
           point_outside_UI = A < A_lo | A > A_hi,
           sex_eligible = !nonpositive_point & !nonpositive_lower & !point_outside_UI & A_hi > A_lo,
           SE = if_else(sex_eligible, (CFI_hi - CFI_lo) / 3.92, NA_real_),
           SE_fixed_ASPR = if_else(sex_eligible, 100 * (A_hi - A_lo) / 3.92 / P, NA_real_)) |>
    arrange(year, match(cause, causes), order, location, sex)
  stopifnot(!anyNA(cfi[c("P", "D", "category")]) &&
        all(cfi$SE[cfi$sex_eligible] > 0) && all(cfi$CFI_hi >= cfi$CFI_lo))

  paired_columns <- c("A", "A_lo", "A_hi", "P", "P_lo", "P_hi", "CFI", "CFI_lo", "CFI_hi", "SE",
                      "SE_fixed_ASPR", "sex_eligible", "nonpositive_point", "nonpositive_lower", "point_outside_UI")
  pairs <- cfi |>
    select(all_of(pair_keys), label, label_cn, category, order, sex, all_of(paired_columns)) |>
    pivot_wider(names_from = sex, values_from = all_of(paired_columns)) |>
    mutate(test_eligible = sex_eligible_Female & sex_eligible_Male,
           exclusion = case_when(nonpositive_point_Female | nonpositive_point_Male ~ "Non-positive CFI point estimate",
                                 point_outside_UI_Female | point_outside_UI_Male ~ "Point estimate outside source UI",
                                 nonpositive_lower_Female | nonpositive_lower_Male ~ "Non-positive source UI lower bound",
                                 !test_eligible ~ "Zero or invalid source UI width",
                                 TRUE ~ ""),
           delta_FM = CFI_Female - CFI_Male,
           ratio_FM = if_else(CFI_Female > 0 & CFI_Male > 0, CFI_Female / CFI_Male, NA_real_),
           SE_difference = sqrt(SE_Female^2 + SE_Male^2),
           delta_lo = if_else(test_eligible, delta_FM - 1.96 * SE_difference, NA_real_),
           delta_hi = if_else(test_eligible, delta_FM + 1.96 * SE_difference, NA_real_),
           Z = if_else(test_eligible, delta_FM / SE_difference, NA_real_),
           p = 2 * pnorm(-abs(Z)),
           Z_fixed_ASPR = if_else(test_eligible, delta_FM / sqrt(SE_fixed_ASPR_Female^2 + SE_fixed_ASPR_Male^2), NA_real_),
           p_fixed_ASPR = 2 * pnorm(-abs(Z_fixed_ASPR)),
           Z_band = case_when(Z >= 2.58 ~ "Women P < 0.01", Z >= 1.96 ~ "Women P < 0.05",
                              Z <= -2.58 ~ "Men P < 0.01", Z <= -1.96 ~ "Men P < 0.05",
                              test_eligible ~ "P >= 0.05", TRUE ~ "Not tested")) |>
    group_by(year) |>
    mutate(p_BH = p.adjust(p, method = "BH"), p_BH_fixed_ASPR = p.adjust(p_fixed_ASPR, method = "BH")) |>
    ungroup() |>
    arrange(year, match(cause, causes), order, location)
  stopifnot(nrow(pairs) * 2L == nrow(cfi) &&
        !anyNA(pairs[c("test_eligible", "CFI_Female", "CFI_Male")]) &&
        all(is.finite(pairs$Z) == pairs$test_eligible))
  stopifnot(all(count(pairs, year, cause, risk)$n == length(locations)))
  stopifnot(all(pairs$SE_difference[pairs$test_eligible] > 0) &&
        all(sign(pairs$Z[pairs$test_eligible]) == sign(pairs$delta_FM[pairs$test_eligible])) &&
        all(pairs$p_BH[pairs$test_eligible] >= pairs$p[pairs$test_eligible]))

  summary_columns <- c("exported_pairs", "tested", "not_tested", "women_higher_point", "men_higher_point",
                       "women_P05", "men_P05", "women_P01", "men_P01", "women_BH05", "men_BH05")
  summary <- pairs |>
    group_by(year, cause, risk) |>
    summarise(exported_pairs = n(), tested = sum(test_eligible), not_tested = sum(!test_eligible),
              women_higher_point = sum(ratio_FM > 1, na.rm = TRUE), men_higher_point = sum(ratio_FM < 1, na.rm = TRUE),
              women_P05 = sum(Z >= 1.96, na.rm = TRUE), men_P05 = sum(Z <= -1.96, na.rm = TRUE),
              women_P01 = sum(Z >= 2.58, na.rm = TRUE), men_P01 = sum(Z <= -2.58, na.rm = TRUE),
              women_BH05 = sum(p_BH < 0.05 & Z > 0, na.rm = TRUE), men_BH05 = sum(p_BH < 0.05 & Z < 0, na.rm = TRUE),
              median_ratio_FM = if (all(is.na(ratio_FM))) NA_real_ else median(ratio_FM, na.rm = TRUE),
              .groups = "drop")
  coverage <- expand_grid(year = years, cause = causes, risk = dictionary$risk) |>
    left_join(dictionary, by = "risk", relationship = "many-to-one") |>
    left_join(summary, by = c("year", "cause", "risk"), relationship = "one-to-one") |>
    mutate(coverage = case_when(is.na(exported_pairs) ~ "Not exported",
                                tested == 0 ~ "Exported: no eligible comparisons",
                                TRUE ~ "Tested"), across(all_of(summary_columns), ~ replace_na(.x, 0L)))
  sensitivity <- pairs |>
    group_by(year, cause, category) |>
    summarise(tested = sum(test_eligible), primary_P05 = sum(abs(Z) >= 1.96, na.rm = TRUE),
              fixed_ASPR_P05 = sum(abs(Z_fixed_ASPR) >= 1.96, na.rm = TRUE),
              gained_P05 = sum(abs(Z_fixed_ASPR) >= 1.96 & abs(Z) < 1.96, na.rm = TRUE),
              lost_P05 = sum(abs(Z_fixed_ASPR) < 1.96 & abs(Z) >= 1.96, na.rm = TRUE),
              primary_BH05 = sum(p_BH < 0.05, na.rm = TRUE), fixed_ASPR_BH05 = sum(p_BH_fixed_ASPR < 0.05, na.rm = TRUE),
              .groups = "drop")

  reference_ranking <- denominators |>
    filter(cause == "Stroke", year == 2013L) |>
    select(location, year, sex, MPR) |> pivot_wider(names_from = sex, values_from = MPR, names_prefix = "MPR_") |>
    mutate(geometric_mean_MPR = sqrt(MPR_Female * MPR_Male)) |>
    arrange(geometric_mean_MPR, location) |>
    mutate(rank = row_number(), selected_reference = rank == 1L)
  reference <- reference_ranking$location[[1]]
  diet_keys <- c("cause", "sex", "year", "risk")
  diet <- filter(cfi, category == "Dietary")
  ref_diet <- filter(diet, location == reference) |>
    select(all_of(diet_keys), CFI_reference = CFI, SE_reference = SE, reference_eligible = sex_eligible)
  benchmark_long <- diet |>
    left_join(ref_diet, by = diet_keys, relationship = "many-to-one") |>
    mutate(reference = reference, delta_ref = CFI - CFI_reference,
           test_ref = location != reference & sex_eligible & reference_eligible,
           Z = if_else(test_ref, delta_ref / sqrt(SE^2 + SE_reference^2), NA_real_),
           p = 2 * pnorm(-abs(Z))) |>
    group_by(year) |> mutate(p_BH = p.adjust(p, method = "BH")) |> ungroup()
  stopifnot(!anyNA(benchmark_long$reference_eligible) &&
        all(benchmark_long$delta_ref[benchmark_long$location == reference] == 0) &&
        all(is.finite(benchmark_long$Z) == benchmark_long$test_ref))
  benchmark <- benchmark_long |>
    select(all_of(pair_keys), label, label_cn, category, order, reference, sex, CFI, CFI_reference, SE_reference, delta_ref,
           test_ref, reference_eligible, Z, p, p_BH) |>
    pivot_wider(names_from = sex, values_from = c(CFI, CFI_reference, SE_reference, delta_ref, test_ref, reference_eligible, Z, p, p_BH)) |>
    mutate(benchmark_band = case_when(location == reference ~ "Reference",
                                     !test_ref_Female | !test_ref_Male ~ "Not tested",
                                     Z_Female >= 1.96 & Z_Male >= 1.96 ~ "Both",
                                     Z_Female >= 1.96 ~ "Women only",
                                     Z_Male >= 1.96 ~ "Men only", TRUE ~ "Neither")) |>
    arrange(year, match(cause, causes), order, location)
  benchmark_summary <- benchmark |>
    group_by(year, cause, risk, label, label_cn) |>
    summarise(comparisons = sum(location != reference), both_sexes_tested = sum(test_ref_Female & test_ref_Male),
              women_only_above = sum(benchmark_band == "Women only"), men_only_above = sum(benchmark_band == "Men only"),
              both_above = sum(benchmark_band == "Both"), neither_above = sum(benchmark_band == "Neither"),
              incomplete = sum(benchmark_band == "Not tested"),
              women_below_P05 = sum(Z_Female <= -1.96, na.rm = TRUE), men_below_P05 = sum(Z_Male <= -1.96, na.rm = TRUE),
              women_above_BH05 = sum(p_BH_Female < 0.05 & Z_Female > 0, na.rm = TRUE),
              men_above_BH05 = sum(p_BH_Male < 0.05 & Z_Male > 0, na.rm = TRUE), .groups = "drop")
  stopifnot(all(benchmark_summary$comparisons == length(locations) - 1L) &&
        all(benchmark_summary$both_sexes_tested + benchmark_summary$incomplete == benchmark_summary$comparisons))

  write_table(cfi, "T01_sex_specific_CFI")
  write_table(pairs, "T02_within_country_Z")
  write_table(coverage, "T03_risk_coverage_summary")
  write_table(sensitivity, "T04_sensitivity_summary")
  write_table(benchmark, "T05_dietary_benchmark_Z")
  write_table(reference_ranking, "T06_reference_selection")
  write_table(benchmark_summary, "T07_benchmark_summary")
})

local({
  results <- read.csv(file.path(z_dir, "tables/T02_within_country_Z.csv"), fileEncoding = "UTF-8") |>
    filter(year == 2023, cause == "Stroke")
  categories <- c("Metabolic", "Behavioural", "Environmental", "Dietary")
  locations <- sort(unique(results$location))
  stopifnot(length(locations) == 27L, setequal(results$category, categories),
            !anyDuplicated(results[c("location", "risk")]),
            all(count(results, risk)$n == length(locations)),
            all(is.finite(results$Z) == results$test_eligible))

  world <- st_as_sf(maps::map("world", plot = FALSE, fill = TRUE))
  study <- world[match(locations, world$ID), ] |> rename(location = ID)
  stopifnot(identical(as.character(study$location), locations), !any(st_is_empty(study)))

  font <- if (.Platform$OS.type == "windows") "Arial" else "sans"
  ink <- "#191919"
  edge <- "#525252"
  palette <- c("Women P < 0.01" = "#7214A3", "Women P < 0.05" = "#DBA4D9",
               "Men P < 0.01" = "#07639B", "Men P < 0.05" = "#19C4E9",
               "NS" = "#F0F0F0", "Not tested" = "#BDBDBD")
  legend_labels <- c("Women higher, |Z| \u2265 2.58", "Women higher, 1.96 \u2264 |Z| < 2.58",
                     "Men higher, |Z| \u2265 2.58", "Men higher, 1.96 \u2264 |Z| < 2.58",
                     "NS: none reached |Z| \u2265 1.96", "No eligible comparisons")

  callouts <- tibble::tribble(
    ~location,   ~anchor_x, ~anchor_y, ~label_x, ~label_y,
    "Bangladesh",   90.2,      23.8,     92.2,     15.3,
    "Cambodia",    104.9,      12.7,    113.3,     14.6,
    "Indonesia",   113.8,      -2.9,    121.6,      3.4,
    "Kyrgyzstan",   74.8,      41.4,     77.1,     48.5
  )
  centres <- st_geometry(study) |> st_transform(6933) |> st_point_on_surface() |> st_transform(st_crs(study))
  centre_xy <- st_coordinates(centres)
  default_callouts <- tibble(location = study$location, x = centre_xy[, 1], y = centre_xy[, 2])
  risk_codes <- c("Secondhand smoke" = "SH", "Chewing tobacco" = "CT")

  make_category <- function(category_name) {
    category_data <- filter(results, category == category_name)
    strongest <- category_data |>
      filter(abs(Z) >= 1.96) |>
      arrange(location, desc(abs(Z)), order) |>
      group_by(location) |> slice_head(n = 1L) |> ungroup()
    all_signals <- filter(category_data, abs(Z) >= 1.96)
    primary_risks <- unique(strongest$risk)
    show_all_markers <- length(primary_risks) > 1L
    with_symbols <- if (show_all_markers) all_signals else anti_join(all_signals, strongest, by = c("location", "risk"))
    codes <- with_symbols |> distinct(risk, label, order) |> arrange(order) |>
      mutate(code = coalesce(unname(risk_codes[risk]), as.character(row_number())))
    stopifnot(!anyDuplicated(codes$code))
    coded_markers <- with_symbols |>
      inner_join(select(codes, risk, code), by = "risk", relationship = "many-to-one") |>
      left_join(default_callouts, by = "location", relationship = "many-to-one") |>
      left_join(callouts, by = "location", relationship = "many-to-one") |>
      arrange(location, order) |>
      group_by(location) |>
      mutate(anchor_x = coalesce(anchor_x, x), anchor_y = coalesce(anchor_y, y),
             centre_x = coalesce(label_x, x), centre_y = coalesce(label_y, y),
             marker_x = centre_x + 4.2 * (row_number() - (n() + 1) / 2),
             marker_text = if_else(abs(Z) >= 2.58, "white", ink)) |>
      ungroup()
    summaries <- category_data |>
      group_by(location) |> summarise(tested = any(test_eligible), .groups = "drop") |>
      left_join(select(strongest, location, Z_band), by = "location", relationship = "one-to-one") |>
      mutate(band = coalesce(Z_band, if_else(tested, "NS", "Not tested")))
    shapes <- left_join(study, summaries, by = "location", relationship = "one-to-one")
    singapore <- filter(summaries, location == "Singapore")
    stopifnot(!anyNA(shapes$band), all(shapes$band %in% names(palette)),
              nrow(coded_markers) + (if (show_all_markers) 0L else nrow(strongest)) == nrow(all_signals))

    plot <- ggplot(shapes) +
      geom_sf(aes(fill = band), colour = edge, linewidth = 0.23, linejoin = "round") +
      annotate("segment", x = 103.82, y = 1.35, xend = 99.3, yend = -2.3,
               colour = edge, linewidth = 0.20) +
      geom_point(data = singapore, aes(fill = band), x = 103.82, y = 1.35,
                 shape = 21, colour = edge, size = 1.9, stroke = 0.27) +
      annotate("text", x = 98.6, y = -2.4, label = "Singapore", family = font,
               size = 2.1, hjust = 1, colour = ink) +
      geom_segment(data = distinct(coded_markers, anchor_x, anchor_y, centre_x, centre_y),
                   aes(x = anchor_x, y = anchor_y, xend = centre_x, yend = centre_y),
                   colour = "#333333", linewidth = 0.27) +
      geom_label(data = coded_markers, aes(x = marker_x, y = centre_y, label = code,
                                          fill = Z_band, colour = marker_text),
                 family = font, fontface = "bold", size = 2.15, linewidth = 0.21,
                 label.padding = unit(0.085, "lines"), label.r = unit(0.07, "lines")) +
      scale_fill_manual(values = palette, guide = "none") +
      scale_colour_identity() +
      coord_sf(crs = st_crs(study), default_crs = st_crs(study), xlim = c(23, 149),
               ylim = c(-12, 57), expand = FALSE, datum = NA) +
      theme_void(base_family = font) +
      theme(plot.margin = margin(0, 0, 0, 0),
            plot.background = element_rect(fill = "white", colour = NA),
            panel.border = element_rect(fill = NA, colour = "#888888", linewidth = 0.35))

    dominant <- if (length(primary_risks) == 1L) primary_risks[[1]] else NULL
    modelled_risks <- n_distinct(category_data$risk)
    list(plot = plot, title = paste(category_name, "risks"), dominant = dominant,
         codes = codes, show_all_markers = show_all_markers, show_not_tested = any(!shapes$tested),
         summary = sprintf("%d risk factors   |   %d of %d comparisons tested   |   %d reached |Z| \u2265 1.96",
                           modelled_risks, sum(category_data$test_eligible), nrow(category_data), nrow(all_signals)))
  }

  draw_legend <- function(panel) {
    x <- unit(13, "pt")
    y <- function(offset) unit(1, "npc") - unit(offset, "pt")
    add_text <- function(text, offset, offset_x = 0, size = 9, bold = FALSE) {
      grid.text(text, x = x + unit(offset_x, "pt"), y = y(offset), just = "left",
                gp = gpar(fontfamily = font, fontsize = size, fontface = if (bold) "bold" else "plain", col = ink))
    }
    add_text("Legend", 24, size = 11, bold = TRUE)
    levels_to_show <- seq_len(if (panel$show_not_tested) length(palette) else length(palette) - 1L)
    for (i in levels_to_show) {
      row <- 45 + 17 * (i - 1L)
      grid.rect(x = x + unit(5, "pt"), y = y(row), width = unit(10, "pt"), height = unit(10, "pt"),
                gp = gpar(fill = unname(palette[i]), col = edge, lwd = 0.7))
      add_text(legend_labels[i], row, 16)
    }
    row <- 45 + 17 * length(levels_to_show) + 10
    if (!is.null(panel$dominant)) {
      add_text("Risk shown by shading", row, size = 9, bold = TRUE)
      add_text(panel$dominant, row + 15)
      row <- row + 34
    }
    if (nrow(panel$codes)) {
      add_text(if (panel$show_all_markers) "Risk symbols" else "Additional risks", row, size = 9, bold = TRUE)
      for (i in seq_len(nrow(panel$codes))) {
        symbol_row <- row + 17 * i
        grid.roundrect(x = x + unit(8, "pt"), y = y(symbol_row), width = unit(16, "pt"),
                       height = unit(11, "pt"), r = unit(1, "pt"), gp = gpar(fill = "white", col = edge, lwd = 0.7))
        grid.text(panel$codes$code[i], x = x + unit(8, "pt"), y = y(symbol_row),
                  gp = gpar(fontfamily = font, fontsize = 7.5, fontface = "bold", col = ink))
        add_text(panel$codes$label[i], symbol_row, 22)
      }
    }
  }

  draw_page <- function(panel) {
    grid.newpage()
    layout <- grid.layout(3, 2, widths = unit.c(unit(1, "null"), unit(177, "pt")),
                          heights = unit.c(unit(47, "pt"), unit(1, "null"), unit(49, "pt")))
    pushViewport(viewport(width = unit(1, "npc") - unit(28, "pt"),
                          height = unit(1, "npc") - unit(18, "pt"), layout = layout))
    pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1))
    grid.text(panel$title, y = unit(32, "pt"),
              gp = gpar(fontfamily = font, fontface = "bold", fontsize = 17, col = ink))
    grid.text("Total stroke, 2023  |  CFI Z tests", y = unit(13, "pt"),
              gp = gpar(fontfamily = font, fontsize = 10, col = ink))
    popViewport()
    print(panel$plot, newpage = FALSE, vp = viewport(layout.pos.row = 2, layout.pos.col = 1))
    pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 2))
    draw_legend(panel)
    popViewport()
    pushViewport(viewport(layout.pos.row = 3, layout.pos.col = 1:2))
    footnotes <- c(panel$summary,
                   "Shading records the largest |Z| per location. Coloured symbols indicate additional comparisons and their own Z bands.",
                   "Nominal, two-sided thresholds. Source: GBD 2023. Boundaries: Natural Earth (R maps).")
    if (is.null(panel$dominant)) {
      footnotes[2] <- if (panel$show_all_markers) {
        "Shading records the largest |Z| per location. Symbols identify the significant risks and their own Z bands."
      } else {
        "None of the eligible comparisons reached either Z threshold."
      }
    } else if (!nrow(panel$codes)) {
      footnotes[2] <- "Shading records the largest |Z| per location. NS indicates no comparison reached the threshold."
    }
    for (i in seq_along(footnotes)) {
      grid.text(footnotes[i], x = unit(43, "pt"), y = unit(39 - 13 * (i - 1L), "pt"), just = "left",
                gp = gpar(fontfamily = font, fontsize = 8.3, col = ink))
    }
    popViewport(2)
  }

  save_page <- function(panel, stem) {
    grDevices::cairo_pdf(file.path(z_dir, "figures", paste0(stem, ".pdf")), width = 9.9, height = 5.05, family = font)
    tryCatch(draw_page(panel), finally = grDevices::dev.off())
    ragg::agg_png(file.path(z_dir, "figures", paste0(stem, ".png")), width = 9.9, height = 5.05, units = "in", res = 300)
    tryCatch(draw_page(panel), finally = grDevices::dev.off())
  }

  for (i in seq_along(categories)) {
    category_name <- categories[[i]]
    stem <- sprintf("Figure%d_%s_risks_2023", i, category_name)
    save_page(make_category(category_name), stem)
  }
})

local({
  output <- file.path(ratio_dir, "tables")

  source <- read.csv(file.path(z_dir, "tables/T02_within_country_Z.csv"), fileEncoding = "UTF-8")
  comparisons <- filter(source, year == 2023, cause == "Stroke")
  categories <- c("Metabolic", "Behavioural", "Environmental", "Dietary")
  stopifnot(length(unique(comparisons$location)) == 27L,
            setequal(comparisons$category, categories),
            !anyDuplicated(comparisons[c("location", "risk")]),
            all(count(comparisons, risk)$n == 27L),
            !anyNA(comparisons$test_eligible),
            identical(is.finite(comparisons$Z), comparisons$test_eligible))

  log_se <- function(lower, upper, eligible) {
    stopifnot(all(is.finite(lower[eligible]) & is.finite(upper[eligible]) &
                  lower[eligible] > 0 & upper[eligible] > lower[eligible]))
    result <- rep(NA_real_, length(lower))
    result[eligible] <- (log(upper[eligible]) - log(lower[eligible])) / (2 * qnorm(.975))
    result
  }
  nominal_alpha <- .05
  results <- comparisons |>
    mutate(SE_log_ASMR_Female = log_se(A_lo_Female, A_hi_Female, test_eligible),
           SE_log_ASMR_Male = log_se(A_lo_Male, A_hi_Male, test_eligible),
           SE_log_ASPR_Female = log_se(P_lo_Female, P_hi_Female, test_eligible),
           SE_log_ASPR_Male = log_se(P_lo_Male, P_hi_Male, test_eligible),
           log_ratio_FM = log(ratio_FM),
           SE_log_ratio = sqrt(SE_log_ASMR_Female^2 + SE_log_ASMR_Male^2 +
                                 SE_log_ASPR_Female^2 + SE_log_ASPR_Male^2),
           Z_log = log_ratio_FM / SE_log_ratio,
           ratio_lo_log = exp(log_ratio_FM - qnorm(.975) * SE_log_ratio),
           ratio_hi_log = exp(log_ratio_FM + qnorm(.975) * SE_log_ratio),
           p_log = 2 * pnorm(-abs(Z_log)),
           p_BH_extreme = p.adjust(p, method = "BH", n = sum(test_eligible)),
           p_BH_log = p.adjust(p_log, method = "BH", n = sum(test_eligible)),
           direction_log = case_when(p_log < nominal_alpha & Z_log > 0 ~ "Women higher",
                                     p_log < nominal_alpha & Z_log < 0 ~ "Men higher",
                                     test_eligible ~ "P >= 0.05", TRUE ~ "Not tested")) |>
    arrange(match(category, categories), order, location)

  eligible <- results$test_eligible
  log_nonsignificant_CI <- with(results[eligible, ], ratio_lo_log <= 1 & ratio_hi_log >= 1)
  stopifnot(all(is.finite(results$Z_log) == eligible), all(results$SE_log_ratio[eligible] > 0),
            identical(log_nonsignificant_CI, results$p_log[eligible] >= nominal_alpha),
            all(sign(results$Z_log[eligible]) == sign(results$ratio_FM[eligible] - 1)),
            all(results$p_BH_log[eligible] >= results$p_log[eligible]))

  by_category <- results |>
    group_by(category) |>
    summarise(risks = n_distinct(risk), pairs = n(), tested = sum(test_eligible),
              not_tested = sum(!test_eligible),
              extreme_women_P05 = sum(p < nominal_alpha & Z > 0, na.rm = TRUE),
              extreme_men_P05 = sum(p < nominal_alpha & Z < 0, na.rm = TRUE),
              log_women_P05 = sum(p_log < nominal_alpha & Z_log > 0, na.rm = TRUE),
              log_men_P05 = sum(p_log < nominal_alpha & Z_log < 0, na.rm = TRUE),
              extreme_women_BH05 = sum(p_BH_extreme < nominal_alpha & Z > 0, na.rm = TRUE),
              extreme_men_BH05 = sum(p_BH_extreme < nominal_alpha & Z < 0, na.rm = TRUE),
              log_women_BH05 = sum(p_BH_log < nominal_alpha & Z_log > 0, na.rm = TRUE),
              log_men_BH05 = sum(p_BH_log < nominal_alpha & Z_log < 0, na.rm = TRUE),
              log_only_P05 = sum(p_log < nominal_alpha & p >= nominal_alpha, na.rm = TRUE),
              extreme_only_P05 = sum(p < nominal_alpha & p_log >= nominal_alpha, na.rm = TRUE),
              .groups = "drop") |>
    arrange(match(category, categories))

  signals <- results |>
    filter(p_log < nominal_alpha | p < nominal_alpha) |>
    select(location, category, risk, label_cn, CFI_Female, CFI_Male, ratio_FM, ratio_lo_log, ratio_hi_log,
           Z_log, p_log, p_BH_log, Z_extreme = Z, p_extreme = p, p_BH_extreme, direction_log) |>
    arrange(match(category, categories), p_log, location)
  write.csv(results, file.path(output, "T01_total_stroke_log_CFI.csv"), row.names = FALSE, na = "", fileEncoding = "UTF-8")
  write.csv(by_category, file.path(output, "T02_summary_by_category.csv"), row.names = FALSE, na = "", fileEncoding = "UTF-8")
  write.csv(signals, file.path(output, "T03_nominal_signals.csv"), row.names = FALSE, na = "", fileEncoding = "UTF-8")
  print(as.data.frame(by_category), row.names = FALSE)
})

local({
  output <- file.path(ratio_dir, "tables")

  read_table <- function(name) read_csv(file.path(z_dir, "tables", name), show_col_types = FALSE)
  cfi <- read_table("T01_sex_specific_CFI.csv")
  original_ranking <- read_table("T06_reference_selection.csv")
  original_benchmark <- read_table("T05_dietary_benchmark_Z.csv")

  mpr <- cfi |>
    filter(cause == "Stroke") |>
    distinct(location, sex, year, MPR) |>
    pivot_wider(names_from = sex, values_from = MPR, names_prefix = "MPR_") |>
    mutate(MPR_geomean = sqrt(MPR_Female * MPR_Male)) |>
    arrange(year, MPR_geomean, location) |>
    group_by(year) |>
    mutate(rank = row_number()) |>
    ungroup() |>
    pivot_wider(names_from = year, values_from = c(rank, MPR_Female, MPR_Male, MPR_geomean)) |>
    arrange(rank_2013)
  stopifnot(nrow(mpr) == 27L, !anyNA(mpr),
            identical(mpr$location, arrange(original_ranking, rank)$location))

  diet <- cfi |>
    filter(year == 2023L, category == "Dietary") |>
    select(location, cause, year, risk, label, label_cn, order, sex, CFI, SE, sex_eligible)
  total <- filter(diet, cause == "Stroke")

  coverage <- total |>
    group_by(risk, sex) |>
    mutate(eligible_locations = sum(sex_eligible)) |>
    ungroup() |>
    group_by(location) |>
    summarise(available_risks = n_distinct(risk),
              eligible_Female = sum(sex_eligible & sex == "Female"),
              eligible_Male = sum(sex_eligible & sex == "Male"),
              eligible_risk_sexes = sum(sex_eligible),
              eligible_risk_sexes_pct = 100 * mean(sex_eligible),
              comparable_external = sum(if_else(sex_eligible, eligible_locations - 1L, 0L)),
              .groups = "drop")
  candidates <- mpr |>
    left_join(coverage, by = "location", relationship = "one-to-one") |>
    mutate(possible_external = (nrow(mpr) - 1L) * 2L * available_risks,
           comparable_external_pct = 100 * comparable_external / possible_external,
           use = case_when(rank_2013 == 1L ~ "Primary", rank_2013 <= 3L ~ "Sensitivity",
                           TRUE ~ "Other")) |>
    arrange(rank_2013)
  references <- candidates$location[1:3]
  primary <- references[[1]]
  stopifnot(all(candidates$available_risks == 9L), primary == original_ranking$location[original_ranking$selected_reference])

  strata <- c("year", "cause", "risk", "sex")
  evaluate_reference <- function(reference_location) {
    ref <- diet |>
      filter(location == reference_location) |>
      select(all_of(strata), CFI_reference = CFI, SE_reference = SE,
             reference_eligible = sex_eligible)
    diet |>
      left_join(ref, by = strata, relationship = "many-to-one") |>
      mutate(reference = reference_location,
             role = if_else(location == reference, "Reference", "Comparison"),
             test_eligible = role == "Comparison" & sex_eligible & reference_eligible,
             delta_ref = CFI - CFI_reference,
             SE_difference = if_else(test_eligible, sqrt(SE^2 + SE_reference^2), NA_real_),
             Z = delta_ref / SE_difference,
             p = 2 * pnorm(-abs(Z)), bh_family_n = sum(test_eligible),
             p_BH = p.adjust(p, method = "BH", n = sum(test_eligible)),
             difference_lo = delta_ref - qnorm(.975) * SE_difference,
             difference_hi = delta_ref + qnorm(.975) * SE_difference,
             nominal_above = p < .05 & Z > 0, nominal_below = p < .05 & Z < 0,
             BH_above = p_BH < .05 & Z > 0, BH_below = p_BH < .05 & Z < 0,
             test_status = case_when(role == "Reference" ~ "Reference",
                                     !sex_eligible & !reference_eligible ~ "Both estimates ineligible",
                                     !reference_eligible ~ "Reference estimate ineligible",
                                     !sex_eligible ~ "Location estimate ineligible", TRUE ~ "Tested")) |>
      filter(cause == "Stroke") |>
      arrange(order, location, sex)
  }
  contrasts <- bind_rows(lapply(references, evaluate_reference))
  panel <- filter(contrasts, reference == primary)
  keys <- c("location", "risk", "sex")
  stopifnot(!anyDuplicated(contrasts[c("reference", keys)]),
            all(is.finite(contrasts$Z) == contrasts$test_eligible),
            all(is.na(contrasts$nominal_above) == !contrasts$test_eligible))

  original <- original_benchmark |>
    filter(cause == "Stroke", year == 2023) |>
    select(location, risk, matches("^(test_ref|Z|p|p_BH)_(Female|Male)$")) |>
    pivot_longer(-all_of(c("location", "risk")), names_to = c(".value", "sex"),
                 names_pattern = "(.*)_(Female|Male)")
  audit <- left_join(panel, original, by = keys, suffix = c("", "_original"), relationship = "one-to-one")
  stopifnot(nrow(panel) == nrow(original), nrow(panel) == nrow(total),
            identical(audit$test_eligible, audit$test_ref))
  for (column in c("Z", "p", "p_BH")) {
    actual <- audit[[column]]
    expected <- audit[[paste0(column, "_original")]]
    stopifnot(identical(is.na(actual), is.na(expected)),
              max(abs(actual - expected), na.rm = TRUE) < 1e-10)
  }

  sensitivity_detail <- contrasts |>
    left_join(select(panel, all_of(keys), primary_tested = test_eligible,
                     primary_above = nominal_above, primary_Z = Z),
              by = keys, relationship = "many-to-one") |>
    group_by(across(all_of(keys))) |>
    mutate(tested_with_all_three = all(test_eligible)) |>
    ungroup() |>
    mutate(both_tested = test_eligible & primary_tested,
           common_nominal_above = tested_with_all_three & nominal_above,
           retained_primary_above = both_tested & primary_above & nominal_above)
  sensitivity <- sensitivity_detail |>
    group_by(reference) |>
    summarise(bh_family_n = first(bh_family_n), tested = sum(test_eligible),
              tested_Female = sum(test_eligible & sex == "Female"),
              tested_Male = sum(test_eligible & sex == "Male"),
              nominal_above = sum(nominal_above, na.rm = TRUE),
              nominal_below = sum(nominal_below, na.rm = TRUE),
              BH_above = sum(BH_above, na.rm = TRUE), BH_below = sum(BH_below, na.rm = TRUE),
              common_tested_with_primary = sum(both_tested),
              tested_with_all_three = sum(tested_with_all_three),
              nominal_above_common = sum(common_nominal_above, na.rm = TRUE),
              primary_above_testable = sum(both_tested & primary_above, na.rm = TRUE),
              primary_above_positive_Z = sum(both_tested & primary_above & Z > 0, na.rm = TRUE),
              reproduced_primary_above = sum(retained_primary_above, na.rm = TRUE),
              .groups = "drop") |>
    left_join(select(candidates, reference = location, rank_2013, comparable_external),
              by = "reference", relationship = "one-to-one") |>
    arrange(rank_2013)
  stopifnot(all(sensitivity$tested == sensitivity$comparable_external),
            sensitivity$reproduced_primary_above[1] == sensitivity$nominal_above[1])

  write_csv(candidates, file.path(output, "T04_benchmark_candidates.csv"), na = "")
  write_csv(select(sensitivity, -comparable_external), file.path(output, "T05_benchmark_sensitivity.csv"), na = "")
  write_csv(panel, file.path(output, "T06_dietary_benchmark_panel_D.csv"), na = "")
  write_csv(sensitivity_detail, file.path(output, "T07_benchmark_contrasts_by_reference.csv"), na = "")
  print(sensitivity, width = Inf)
})

local({
  out <- ratio_dir

  results <- read.csv(file.path(out, "tables", "T01_total_stroke_log_CFI.csv"), fileEncoding = "UTF-8")
  figure_dir <- file.path(out, "figures")
  dir.create(figure_dir, showWarnings = FALSE)

  categories <- c("Metabolic", "Behavioural", "Environmental", "Dietary")
  locations <- sort(unique(results$location))
  stopifnot(length(locations) == 27L, setequal(results$category, categories),
            all(results$year == 2023 & results$cause == "Stroke"),
            !anyDuplicated(results[c("location", "risk")]),
            all(count(results, risk)$n == length(locations)),
            all(is.finite(results$p_log) == results$test_eligible),
            all(is.finite(results$p_BH_log) == results$test_eligible))

  results <- results |>
    mutate(women = coalesce(p_log < .05 & Z_log > 0, FALSE),
           men = coalesce(p_log < .05 & Z_log < 0, FALSE),
           women_BH = women & coalesce(p_BH_log < .05, FALSE),
           men_BH = men & coalesce(p_BH_log < .05, FALSE))
  stopifnot(all(results$women == (results$direction_log == "Women higher")),
            all(results$men == (results$direction_log == "Men higher")))

  world <- st_as_sf(maps::map("world", plot = FALSE, fill = TRUE))
  study <- world[match(locations, world$ID), ] |> rename(location = ID)
  stopifnot(identical(as.character(study$location), locations), !any(st_is_empty(study)))

  font <- if (.Platform$OS.type == "windows") "Arial" else "sans"
  ink <- "#23262C"
  quiet <- "#626B72"
  rule <- "#DCDFE1"
  colours <- c("Women" = "#985178", "Men" = "#42749A", "Both" = "#EED8B7",
               "None" = "#EEEFF0", "Untested" = "#C5CCD1")
  key_labels <- c("Women" = "Women higher", "Men" = "Men higher", "Both" = "Both directions",
                  "None" = "No nominal signal", "Untested" = "No eligible comparison")

  offsets <- tibble::tribble(
    ~location,   ~from_x, ~from_y, ~to_x, ~to_y,
    "Bangladesh",    90.2,    23.8,  91.2,  15.4,
    "Cambodia",     104.9,    12.7, 108.4,   6.4,
    "Indonesia",    114.1,    -1.7, 122.1,  -1.3,
    "Vietnam",      107.9,    15.6, 115.0,  16.2
  )
  centre_xy <- study |> st_geometry() |> st_transform(6933) |> st_point_on_surface() |>
    st_transform(st_crs(study)) |> st_coordinates()
  centres <- tibble(location = study$location, x = centre_xy[, 1], y = centre_xy[, 2])

  make_panel <- function(category_name) {
    category_data <- filter(results, category == category_name)
    by_location <- category_data |>
      group_by(location) |>
      summarise(tested = any(test_eligible), women = any(women), men = any(men), .groups = "drop") |>
      mutate(band = case_when(women & men ~ "Both", women ~ "Women", men ~ "Men",
                              tested ~ "None", TRUE ~ "Untested"))
    shapes <- left_join(study, by_location, by = "location", relationship = "one-to-one")
    singapore <- filter(by_location, location == "Singapore")
    mixed <- by_location |>
      filter(band == "Both") |>
      left_join(centres, by = "location", relationship = "one-to-one") |>
      left_join(offsets, by = "location", relationship = "one-to-one") |>
      mutate(from_x = coalesce(from_x, x), from_y = coalesce(from_y, y),
             to_x = coalesce(to_x, x), to_y = coalesce(to_y, y))
    stopifnot(!anyNA(shapes$band), sum(shapes$band == "Both") == nrow(mixed), nrow(singapore) == 1L)

    risk_counts <- category_data |>
      group_by(risk, label, order) |>
      summarise(women = sum(women), men = sum(men), .groups = "drop") |>
      filter(women + men > 0) |> arrange(order)
    stopifnot(sum(risk_counts$women) == sum(category_data$women),
              sum(risk_counts$men) == sum(category_data$men))
    list(title = paste(category_name, "risks"), shapes = shapes, singapore = singapore, mixed = mixed,
         risk_counts = risk_counts, n_tested = sum(category_data$test_eligible), n_pairs = nrow(category_data),
         n_women = sum(category_data$women), n_men = sum(category_data$men),
         n_women_BH = sum(category_data$women_BH), n_men_BH = sum(category_data$men_BH),
         point_female = sum(category_data$test_eligible & category_data$ratio_FM > 1, na.rm = TRUE),
         point_male = sum(category_data$test_eligible & category_data$ratio_FM < 1, na.rm = TRUE))
  }

  build_map <- function(panel, compact) {
    marker_offset <- if (compact) 1.8 else 1.5
    marker_size <- if (compact) 1.72 else 2.2
    plot <- ggplot(panel$shapes) +
      geom_sf(aes(fill = band), colour = "#50565C", linewidth = .26, linejoin = "round") +
      geom_point(data = panel$singapore, aes(fill = band), x = 103.82, y = 1.35,
                 shape = 21, colour = "#444B50", size = if (compact) 1.35 else 2.0, stroke = .27) +
      geom_segment(data = panel$mixed, aes(x = from_x, y = from_y, xend = to_x, yend = to_y),
                   linewidth = .28, colour = "#4B4C51", lineend = "round") +
      geom_point(data = panel$mixed, aes(x = to_x - marker_offset, y = to_y),
                 shape = 21, fill = colours[["Women"]], colour = "white", size = marker_size, stroke = .36) +
      geom_point(data = panel$mixed, aes(x = to_x + marker_offset, y = to_y),
                 shape = 21, fill = colours[["Men"]], colour = "white", size = marker_size, stroke = .36) +
      scale_fill_manual(values = colours, guide = "none") +
      coord_sf(crs = st_crs(study), default_crs = st_crs(study), xlim = c(24, 148), ylim = c(-12, 56),
               expand = FALSE, datum = NA) +
      theme_void(base_family = font) +
      theme(plot.margin = margin(0, 0, 0, 0),
            panel.background = element_rect(fill = "white", colour = NA),
            panel.border = element_rect(fill = NA, colour = rule, linewidth = .28))
    if (!compact) {
      plot <- plot +
        annotate("segment", x = 103.3, y = .7, xend = 99.4, yend = -2.45,
                 colour = quiet, linewidth = .21) +
        annotate("text", x = 98.7, y = -2.45, label = "Singapore", hjust = 1,
                 family = font, size = 2.55, colour = quiet)
    }
    plot
  }

  gp_text <- function(size, color = ink, bold = FALSE) {
    gpar(fontfamily = font, fontsize = size, col = color, fontface = if (bold) "bold" else "plain")
  }

  draw_key <- function(size = 9, title = "Country shading") {
    grid.text(title, x = unit(0, "pt"), y = unit(.5, "npc"), just = "left",
              gp = gp_text(size, bold = TRUE))
    x_pos <- convertWidth(stringWidth(title), "pt", valueOnly = TRUE) + 23
    for (key in names(colours)) {
      grid.rect(x = unit(x_pos + 5, "pt"), y = unit(.5, "npc"), width = unit(10, "pt"), height = unit(10, "pt"),
                gp = gpar(fill = colours[[key]], col = "#757C82", lwd = .65))
      grid.text(key_labels[[key]], x = unit(x_pos + 15, "pt"), y = unit(.5, "npc"), just = "left",
                gp = gp_text(size))
      label_grob <- textGrob(key_labels[[key]], gp = gp_text(size))
      x_pos <- x_pos + 15 + convertWidth(grobWidth(label_grob), "pt", valueOnly = TRUE) + 18
    }
  }

  draw_counts <- function(panel, compact) {
    size <- if (compact) 8.3 else 9.8
    step <- if (compact) 16 else 20
    risk_table <- panel$risk_counts
    top <- 16 + step * (max(nrow(risk_table), 2L) + 2.4) / 2
    x_female <- unit(1, "npc") - unit(if (compact) 24 else 38, "pt")
    x_male <- unit(1, "npc") - unit(7, "pt")
    x_label <- unit(1, "pt")
    y_at <- function(row) unit(.5, "npc") + unit(top - row * step, "pt")
    row_text <- function(label, row, color = ink, bold = FALSE) {
      grid.text(label, x = x_label, y = y_at(row), just = "left", gp = gp_text(size, color, bold))
    }
    row_numbers <- function(female, male, row, bold = FALSE) {
      grid.text(female, x = x_female, y = y_at(row), gp = gp_text(size, colours[["Women"]], bold))
      grid.text(male, x = x_male, y = y_at(row), gp = gp_text(size, colours[["Men"]], bold))
    }
    horizontal_rule <- function(row) {
      grid.lines(x = unit.c(x_label, unit(1, "npc")), y = rep(y_at(row), 2L), gp = gpar(col = rule, lwd = .8))
    }

    row_text("Nominal signals", 0, bold = TRUE)
    row_numbers("F", "M", 0, TRUE)
    horizontal_rule(.45)
    for (i in seq_len(nrow(risk_table))) {
      row_text(risk_table$label[i], i)
      row_numbers(risk_table$women[i], risk_table$men[i], i)
    }
    total_row <- nrow(risk_table) + 1L
    if (nrow(risk_table)) horizontal_rule(total_row - .45)
    row_text("All risks", total_row, bold = TRUE)
    row_numbers(panel$n_women, panel$n_men, total_row, TRUE)
    row_text("BH P < 0.05", total_row + 1, quiet)
    row_numbers(panel$n_women_BH, panel$n_men_BH, total_row + 1)

    if (!nrow(risk_table)) {
      horizontal_rule(total_row + 1.65)
      row_text("Point estimates only", total_row + 2.35, bold = TRUE)
      row_text("Higher CFI", total_row + 3.35, quiet)
      row_numbers(panel$point_female, panel$point_male, total_row + 3.35)
      row_text("Among tested pairs", total_row + 4.3, quiet)
    }
  }

  draw_panel <- function(panel, letter = NULL, compact = FALSE) {
    layout <- grid.layout(2, 3, heights = unit.c(unit(if (compact) 43 else 59, "pt"), unit(1, "null")),
                          widths = unit.c(unit(1, "null"), unit(if (compact) 13 else 22, "pt"),
                                          unit(if (compact) 132 else 178, "pt")))
    pushViewport(viewport(layout = layout))
    pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1:3))
    title_left <- if (is.null(letter)) 0 else 18
    if (!is.null(letter)) {
      grid.text(letter, x = unit(0, "pt"), y = unit(27, "pt"), just = "left", gp = gp_text(13, bold = TRUE))
    }
    grid.text(panel$title, x = unit(title_left, "pt"), y = unit(if (compact) 27 else 40, "pt"),
              just = "left", gp = gp_text(if (compact) 13 else 20, bold = TRUE))
    facts <- sprintf("%d of %d risk–location pairs tested", panel$n_tested, panel$n_pairs)
    if (!compact) facts <- paste("Total stroke, 2023", facts, sep = "  |  ")
    grid.text(facts, x = unit(title_left, "pt"), y = unit(if (compact) 12 else 18, "pt"),
              just = "left", gp = gp_text(if (compact) 8.9 else 10, quiet))
    popViewport()
    print(build_map(panel, compact), newpage = FALSE, vp = viewport(layout.pos.row = 2, layout.pos.col = 1))
    pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 3))
    draw_counts(panel, compact)
    popViewport(2)
  }

  draw_caption <- function() {
    total_tested <- sum(results$test_eligible)
    lines <- c("Nominal two-sided P < 0.05 for the log female-to-male CFI ratio. F = women higher. M = men higher.",
               "Both directions marks a location with higher female and higher male CFI for different risks.",
               sprintf("BH adjustment across %d tested pairs. Source: GBD 2023. Boundaries: Natural Earth (R maps).", total_tested))
    for (i in seq_along(lines)) {
      grid.text(lines[i], x = unit(0, "pt"), y = unit(30 - (i - 1) * 12, "pt"),
                just = "left", gp = gp_text(8.5, quiet))
    }
  }

  draw_single <- function(panel) {
    grid.newpage()
    layout <- grid.layout(3, 1, heights = unit.c(unit(1, "null"), unit(27, "pt"), unit(43, "pt")))
    pushViewport(viewport(width = unit(1, "npc") - unit(42, "pt"),
                          height = unit(1, "npc") - unit(27, "pt"), layout = layout))
    pushViewport(viewport(layout.pos.row = 1))
    draw_panel(panel)
    popViewport()
    pushViewport(viewport(layout.pos.row = 2))
    draw_key()
    popViewport()
    pushViewport(viewport(layout.pos.row = 3))
    draw_caption()
    popViewport(2)
  }

  benchmark <- read.csv(file.path(out, "tables", "T06_dietary_benchmark_panel_D.csv"),
                        fileEncoding = "UTF-8", stringsAsFactors = FALSE)
  reference <- unique(benchmark$reference)
  stopifnot(length(reference) == 1L, setequal(benchmark$location, locations),
            !anyDuplicated(benchmark[c("location", "risk", "sex")]),
            all(is.finite(benchmark$Z) == benchmark$test_eligible))
  bench_tests <- filter(benchmark, test_eligible)
  above <- filter(bench_tests, nominal_above)
  bench_location <- benchmark |>
    group_by(location) |>
    summarise(w = any(sex == "Female" & nominal_above, na.rm = TRUE),
              m = any(sex == "Male" & nominal_above, na.rm = TRUE),
              eligible = any(test_eligible), .groups = "drop") |>
    mutate(band = case_when(location == reference ~ "Reference", w & m ~ "Both",
                            w ~ "Women", m ~ "Men", eligible ~ "None", TRUE ~ "Untested"))
  bench_shapes <- left_join(study, bench_location, by = "location", relationship = "one-to-one")
  bench_col <- c(Women = "#E8CADB", Men = "#B3D4E3", Both = "#E8CADB", None = "#F0F0EF",
                 Untested = "#BFC5C8", Reference = "#E9C16D")
  bench_labels <- c(Women = "Women above", Men = "Men above", Both = "Both above",
                    None = "No elevation", Untested = "No eligible test", Reference = paste(reference, "(reference)"))

  oil <- "Diet low in omega-6 polyunsaturated fatty acids"
  drink <- "Diet high in sugar-sweetened beverages"
  food_names <- c("Low omega-6 polyunsaturated fatty acid intake", "High sugar-sweetened beverage intake")
  names(food_names) <- c(oil, drink)
  food_label <- function(r) ifelse(r %in% names(food_names), unname(food_names[r]), r)

  glyph_paths <- function(risk) {
    if (risk == oil) {
      return(list(fill = data.frame(x = c(0, .19, .51, .78, .85, .77, .54, .24,
                                           -.17, -.50, -.74, -.83, -.76, -.51, -.20),
                                    y = c(1.16, .77, .35, -.07, -.40, -.68, -.90, -1.02,
                                          -1.04, -.93, -.72, -.43, -.09, .37, .78)),
                  line = data.frame(x = c(-.47,-.42,-.28,-.14), y = c(-.23,-.44,-.63,-.69))))
    }
    if (risk == drink) {
      return(list(fill = data.frame(x = c(-.71, .71, .48, -.46), y = c(.48,.48,-1,-1)),
                  line = data.frame(x = c(-.86,.86,NA,.11,.29,.77), y = c(.59,.59,NA,.63,1.19,1.19))))
    }
    list(fill = data.frame(x = c(0, .8, 0, -.8), y = c(1, 0, -1, 0)), line = NULL)
  }
  glyph_ink <- "#385668"
  draw_glyph <- function(risk, x, y, scale = 4.5) {
    paths <- glyph_paths(risk)
    grid.polygon(x + unit(paths$fill$x * scale, "pt"), y + unit(paths$fill$y * scale, "pt"),
                 gp = gpar(col = glyph_ink, fill = glyph_ink, lwd = .55, linejoin = "round"))
    if (!is.null(paths$line)) {
      grid.lines(x + unit(paths$line$x * scale, "pt"), y + unit(paths$line$y * scale, "pt"),
                 gp = gpar(col = if (risk == oil) "white" else glyph_ink, lwd = .9, lineend = "round"))
    }
  }

  split_both <- function(shapes) {
    both <- st_transform(filter(shapes, band == "Both"), 6933)
    if (!nrow(both)) return(both)
    halves <- lapply(seq_len(nrow(both)), function(i) {
      bounds <- st_bbox(both[i, ])
      bounds["xmin"] <- mean(bounds[c("xmin", "xmax")])
      suppressWarnings(st_crop(both[i, ], bounds))
    })
    st_transform(do.call(rbind, halves), st_crs(study))
  }
  eastern_halves <- split_both(bench_shapes)
  leader_positions <- tibble::tribble(
    ~location,        ~start_x, ~start_y, ~label_x, ~label_y,
    "Kazakhstan",        67.0,     49.0,      45.5,    53.4,
    "Uzbekistan",        63.4,     41.8,      34.3,    45.6,
    "Kyrgyzstan",        75.6,     41.4,      78.4,    52.2,
    "Saudi Arabia",      44.5,     24.1,      30.5,    16.8
  )
  bench_markers <- distinct(above, location, risk) |>
    left_join(centres, by = "location", relationship = "many-to-one") |>
    left_join(leader_positions, by = "location", relationship = "many-to-one") |>
    mutate(start_x = coalesce(start_x, x), start_y = coalesce(start_y, y),
           label_x = coalesce(label_x, x + 2), label_y = coalesce(label_y, y + 4),
           end_x = case_when(location %in% c("Kazakhstan","Uzbekistan") ~ label_x + 12.5,
                             location == "Saudi Arabia" ~ label_x + 9.0, TRUE ~ label_x - .5))

  bench_map <- function() {
    g <- ggplot() +
      geom_sf(data = bench_shapes, aes(fill = band), colour = NA) +
      geom_sf(data = eastern_halves, fill = bench_col["Men"], colour = NA) +
      geom_sf(data = bench_shapes, fill = NA, colour = "#747B80", linewidth = .26,
              linejoin = "round") +
      geom_segment(data = bench_markers,
                   aes(x = start_x, y = start_y, xend = end_x, yend = label_y),
                   colour = "#76848A", linewidth = .24, lineend = "round") +
      geom_point(data = bench_markers, aes(start_x, start_y), shape = 16, size = .72,
                 colour = glyph_ink) +
      geom_label(data = bench_markers, aes(x = label_x + 1.5, y = label_y, label = location),
                 hjust = 0, size = 2.84, family = font, label.padding = unit(.18, "mm"),
                 label.r = unit(.1,"mm"), linewidth = 0, fill = "white", colour = ink) +
      scale_fill_manual(values = bench_col, guide = "none") +
      coord_sf(crs = st_crs(study), default_crs = st_crs(study), xlim = c(24,148), ylim = c(-12,56),
               expand = FALSE, datum = NA) + theme_void(base_family = font) +
      theme(plot.margin = margin(0,0,0,0))
    for (i in seq_len(nrow(bench_markers))) {
      a <- bench_markers[i, ]
      paths <- glyph_paths(a$risk)
      place <- function(s) {
        s$x <- a$label_x + 1.02 * s$x
        s$y <- a$label_y + .95 * s$y
        s
      }
      g <- g + geom_polygon(data = place(paths$fill), aes(x,y), fill = glyph_ink,
                            colour = glyph_ink, linewidth = .16)
      if (!is.null(paths$line)) {
        path <- place(paths$line)
        path$part <- cumsum(is.na(path$x))
        g <- g + geom_path(data = filter(path, !is.na(x)), aes(x,y,group = part),
                           linewidth = .28, colour = if (a$risk == oil) "white" else glyph_ink,
                           lineend = "round")
      }
    }
    ref_xy <- filter(centres, location == reference)
    g + annotate("segment", x = ref_xy$x, y = ref_xy$y, xend = ref_xy$x-8, yend = ref_xy$y-5,
                 linewidth = .27, colour = "#98752E") +
      annotate("point", x = ref_xy$x, y = ref_xy$y, shape = 21, size = 2.8,
               fill = bench_col["Reference"], colour = "#866C37", stroke = .38) +
      annotate("text", x = ref_xy$x-8.5, y = ref_xy$y-5, label = reference,
               hjust = 1, family = font, size = 3, colour = "#765722", fontface = "bold")
  }

  text_at <- function(label, x, y, size, color = ink, bold = FALSE, justify = "left") {
    grid.text(label, x, y, just = justify, gp = gp_text(size, color, bold))
  }
  from_top <- function(pt) unit(1,"npc") - unit(pt,"pt")
  hairline <- function(y) grid.lines(unit(c(0,1),"npc"), rep(y,2), gp = gpar(col = rule, lwd = .7))
  in_cell <- function(row, col, draw) {
    pushViewport(viewport(layout.pos.row = row, layout.pos.col = col))
    draw()
    popViewport()
  }

  draw_upper <- function(panel, letter) {
    pushViewport(viewport(layout = grid.layout(3, 1,
      heights = unit.c(unit(30,"pt"), unit(1,"null"), unit(89,"pt")))))
    in_cell(1,1,function() {
      text_at(letter, unit(0,"pt"), from_top(9), 14, bold = TRUE)
      text_at(panel$title, unit(17,"pt"), from_top(9), 13, bold = TRUE)
      text_at(sprintf("%d of %d risk–location pairs tested", panel$n_tested, panel$n_pairs),
              unit(17,"pt"), from_top(23), 8.6, quiet)
    })
    print(build_map(panel, TRUE), newpage = FALSE, vp = viewport(layout.pos.row = 2))
    in_cell(3,1,function() {
      labels <- c("Nominal signals",panel$risk_counts$label,"All risks","BH-adjusted P < 0.05")
      labels[labels == "High SBP"] <- "High systolic blood pressure"
      female <- c("Women",panel$risk_counts$women,panel$n_women,panel$n_women_BH)
      male <- c("Men",panel$risk_counts$men,panel$n_men,panel$n_men_BH)
      for (i in seq_along(labels)) {
        y <- from_top(10 + 11.7*(i-1))
        bold <- i %in% c(1L, length(labels)-1L)
        if (i == 2 || i == length(labels)-1L) hairline(y + unit(6,"pt"))
        text_at(labels[i],unit(1,"pt"),y,8.3,if (i == length(labels)) quiet else ink,bold)
        text_at(female[i],unit(.79,"npc"),y,8.3,colours["Women"],bold,"centre")
        text_at(male[i],unit(.94,"npc"),y,8.3,colours["Men"],bold,"centre")
      }
    })
    popViewport()
  }

  draw_bench_key <- function() {
    keys <- c("Women","Men","Both","None","Reference")
    if ("Untested" %in% bench_location$band) keys <- c(keys,"Untested")
    for (i in seq_along(keys)) {
      key <- keys[i]
      x <- unit((i-1) %% 3 / 3, "npc") + unit(4.5,"pt")
      y <- from_top(21 + 13 * ((i-1) %/% 3))
      grid.rect(x,y,unit(9,"pt"),unit(8,"pt"), gp = gpar(fill = bench_col[key], col=NA))
      if (key == "Both") {
        grid.rect(x+unit(2.25,"pt"),y,unit(4.5,"pt"),unit(8,"pt"),
                  gp = gpar(fill=bench_col["Men"], col=NA))
      }
      grid.rect(x,y,unit(9,"pt"),unit(8,"pt"),gp=gpar(fill=NA,col="#91969A",lwd=.5))
      text_at(bench_labels[key],x+unit(8,"pt"),y,8.2)
    }
  }
  draw_bench_side <- function() {
    text_at("CFI above the same-sex reference",unit(0,"pt"),from_top(4),10.2,bold=TRUE)
    draw_bench_key()
    text_at("Dietary risk and location",unit(0,"pt"),from_top(58),9.1,bold=TRUE)
    xw <- unit(.78,"npc")
    xm <- unit(.96,"npc")
    text_at("Z, women",xw,from_top(58),8.8,colours["Women"],TRUE,"centre")
    text_at("Z, men",xm,from_top(58),8.8,colours["Men"],TRUE,"centre")
    hairline(from_top(66))
    pairs <- distinct(above, location, risk)
    values <- semi_join(benchmark,pairs,by=c("location","risk")) |>
      select(location, risk, sex, Z, nominal_above) |>
      tidyr::pivot_wider(names_from=sex, values_from=c(Z, nominal_above))
    y <- 78
    for (r in sort(unique(values$risk), decreasing = TRUE)) {
      draw_glyph(r,unit(4.5,"pt"),from_top(y),4.15)
      text_at(food_label(r),unit(15,"pt"),from_top(y),9,bold=TRUE)
      y <- y+15
      rows <- arrange(filter(values, risk == r),location)
      for (j in seq_len(nrow(rows))) {
        text_at(rows$location[j],unit(15,"pt"),from_top(y),9.25)
        for (sex in c("Female","Male")) {
          female <- sex == "Female"
          z <- rows[[paste0("Z_",sex)]][j]
          sig <- isTRUE(rows[[paste0("nominal_above_",sex)]][j])
          col <- if (sig) colours[if (female) "Women" else "Men"] else quiet
          text_at(if (is.finite(z)) sprintf("%.2f",z) else "–",if (female) xw else xm,from_top(y),
                  9.4,col,sig,"centre")
        }
        y <- y+14
      }
      y <- y+4
    }
    hairline(from_top(y-5))
    text_at("Nominally above, n",unit(0,"pt"),from_top(y+5),9,bold=TRUE)
    text_at(sum(above$sex=="Female"),xw,from_top(y+5),9,colours["Women"],TRUE,"centre")
    text_at(sum(above$sex=="Male"),xm,from_top(y+5),9,colours["Men"],TRUE,"centre")
    text_at("After BH adjustment, n",unit(0,"pt"),from_top(y+20),9,quiet)
    text_at(sum(bench_tests$BH_above & bench_tests$sex=="Female"),xw,from_top(y+20),9,quiet,FALSE,"centre")
    text_at(sum(bench_tests$BH_above & bench_tests$sex=="Male"),xm,from_top(y+20),9,quiet,FALSE,"centre")
  }
  draw_bench_panel <- function(standalone=FALSE) {
    pushViewport(viewport(layout=grid.layout(2,3,
      heights=unit.c(unit(42,"pt"),unit(1,"null")),
      widths=unit.c(unit(1.64,"null"),unit(20,"pt"),unit(1,"null")))))
    in_cell(1,1:3,function() {
      if (!standalone) text_at("D",unit(0,"pt"),from_top(13),16,bold=TRUE)
      x <- unit(if (standalone) 0 else 20,"pt")
      text_at("Dietary risks",x,from_top(13),15,bold=TRUE)
      text_at(sprintf("Benchmark Z-score analysis vs %s within each sex  ·  %d female and %d male comparisons",
              reference,sum(bench_tests$sex=="Female"),sum(bench_tests$sex=="Male")),
              x,from_top(31),9.4,quiet)
    })
    print(bench_map(),newpage=FALSE,vp=viewport(layout.pos.row=2,layout.pos.col=1))
    in_cell(2,3,draw_bench_side)
    popViewport()
  }
  draw_notes <- function(standalone=FALSE) {
    notes <- c(
      if (!standalone) sprintf("A–C compare female and male CFI within each location. Shading uses nominal two-sided P < 0.05 for the log ratio. BH adjustment covers %d tested pairs.", sum(results$test_eligible)),
      sprintf("%sBold Z values indicate CFI above the same-sex reference (two-sided P < 0.05). BH adjustment covers %d dietary comparisons across stroke outcomes.",
              if (standalone) "" else "D. ", unique(benchmark$bh_family_n)),
      "CFI = risk-attributable age-standardised mortality rate divided by age-standardised prevalence rate, ×100. Source: GBD 2023. Boundaries: Natural Earth.")
    hairline(from_top(0))
    for (i in seq_along(notes)) text_at(notes[i],unit(0,"pt"),from_top(9+11*(i-1)),8,quiet)
  }
  draw_combined <- function(panels) {
    grid.newpage()
    pushViewport(viewport(width=unit(1,"npc")-unit(36,"pt"),height=unit(1,"npc")-unit(26,"pt"),
      layout=grid.layout(6,5,widths=unit.c(unit(1,"null"),unit(16,"pt"),unit(1,"null"),unit(16,"pt"),unit(1,"null")),
        heights=unit.c(unit(36,"pt"),unit(24,"pt"),unit(278,"pt"),unit(9,"pt"),unit(1,"null"),unit(36,"pt")))))
    in_cell(1,1:5,function(){
      text_at("Risk-attributable CFI in total stroke",unit(0,"pt"),from_top(10),19,bold=TRUE)
      text_at("27 Asian locations, 2023",unit(1,"npc"),from_top(11),10.6,quiet,FALSE,"right")
      hairline(from_top(27))
    })
    in_cell(2,1:5,function(){draw_key(8.5, "A–C country shading")})
    for (i in seq_along(panels)) in_cell(3,2*i-1,function() draw_upper(panels[[i]],LETTERS[i]))
    in_cell(4,1:5,function(){hairline(unit(.35,"npc"))})
    in_cell(5,1:5,draw_bench_panel)
    in_cell(6,1:5,draw_notes)
    popViewport()
  }
  draw_benchmark_single <- function() {
    grid.newpage()
    pushViewport(viewport(width=unit(1,"npc")-unit(32,"pt"),height=unit(1,"npc")-unit(22,"pt"),
      layout=grid.layout(2,1,heights=unit.c(unit(1,"null"),unit(27,"pt")))))
    in_cell(1,1,function() draw_bench_panel(TRUE))
    in_cell(2,1,function() draw_notes(TRUE))
    popViewport()
  }

  save_figure <- function(stem, width, height, draw) {
    grDevices::cairo_pdf(file.path(figure_dir, paste0(stem, ".pdf")), width = width, height = height, family = font)
    tryCatch(draw(), finally = grDevices::dev.off())
    ragg::agg_png(file.path(figure_dir, paste0(stem, ".png")), width = width, height = height, units = "in", res = 300)
    tryCatch(draw(), finally = grDevices::dev.off())
  }

  panels <- lapply(categories[1:3], make_panel)
  for (i in seq_along(panels)) {
    save_figure(sprintf("Figure%d_%s_Risk_Directions_2023", i, categories[i]), 9.5, 5.2,
                function() draw_single(panels[[i]]))
  }
  save_figure("Figure4_Dietary_Risk_Directions_2023", 10.7, 4.9, draw_benchmark_single)
  save_figure("Figure_Combined_Risk_Directions_2023", 12.4, 9.45, function() draw_combined(panels))
})

local({
  load_plate_data <- function(z_dir) {
    tables <- file.path(z_dir, "ratio_sensitivity", "tables")
    read_result <- function(stem) {
      read.csv(file.path(tables, paste0(stem, ".csv")), stringsAsFactors = FALSE,
               encoding = "UTF-8", check.names = FALSE)
    }
    within <- read_result("T01_total_stroke_log_CFI")
    diet <- read_result("T06_dietary_benchmark_panel_D")
    within_summary <- read_result("T02_summary_by_category")
    reference_summary <- read_result("T05_benchmark_sensitivity")
    locations <- sort(unique(within$location))
    reference <- unique(diet$reference)
    bh_n_d <- unique(diet$bh_family_n)
    stopifnot(length(locations) == 27L, setequal(diet$location, locations),
              length(reference) == 1L, reference %in% locations, length(bh_n_d) == 1L,
              all(within$year == 2023 & within$cause == "Stroke"),
              all(diet$year == 2023 & diet$cause == "Stroke"),
              !anyDuplicated(within[c("location", "risk")]),
              !anyDuplicated(diet[c("location", "risk", "sex")]),
              all(is.finite(within$p_log) == within$test_eligible),
              all(is.finite(within$p_BH_log) == within$test_eligible),
              all(is.finite(diet$p) == diet$test_eligible),
              all(is.finite(diet$p_BH) == diet$test_eligible),
              setequal(diet$sex, c("Female", "Male")))

    glyphs <- c("High systolic blood pressure" = "sbp", "Smoking" = "smoking",
                "Secondhand smoke" = "secondhand", "Chewing tobacco" = "chewing",
                "High alcohol use" = "alcohol", "Air pollution" = "air",
                "Low temperature" = "cold",
                "Diet low in omega-6 polyunsaturated fatty acids" = "oil",
                "Diet high in sugar-sweetened beverages" = "drink")
    make_panel <- function(rows, signals, benchmark = FALSE) {
      signals$key <- unname(glyphs[signals$risk])
      stopifnot(!anyNA(signals$key), !anyNA(signals$bh), all(is.finite(signals$z_signed)))
      women <- locations %in% signals$location[signals$sex == "Female"]
      men <- locations %in% signals$location[signals$sex == "Male"]
      available <- locations %in% rows$location[rows$test_eligible]
      band <- rep("none", length(locations))
      band[!available] <- "untested"
      band[women] <- "women"
      band[men] <- "men"
      band[women & men] <- "both"
      if (benchmark) band[locations == reference] <- "reference"
      list(locations = data.frame(location = locations, band = band),
           signals = signals[c("location", "risk", "key", "sex", "z_signed", "bh")],
           tested = sum(rows$test_eligible), possible = nrow(rows),
           bh_n_women = sum(signals$bh & signals$sex == "Female"),
           bh_n_men = sum(signals$bh & signals$sex == "Male"))
    }

    categories <- c(A = "Metabolic", B = "Behavioural", C = "Environmental")
    panels <- lapply(categories, function(category) {
      rows <- within[within$category == category, ]
      hits <- rows[rows$test_eligible & is.finite(rows$p_log) & rows$p_log < .05, ]
      signals <- data.frame(location = hits$location, risk = hits$risk,
                            sex = ifelse(hits$Z_log > 0, "Female", "Male"),
                            z_signed = hits$Z_log, bh = hits$p_BH_log < .05)
      stopifnot(all(hits$direction_log == ifelse(signals$sex == "Female", "Women higher", "Men higher")))
      panel <- make_panel(rows, signals)
      totals <- within_summary[within_summary$category == category, ]
      stopifnot(nrow(totals) == 1L, panel$possible == totals$pairs,
                panel$tested == totals$tested, sum(signals$sex == "Female") == totals$log_women_P05,
                sum(signals$sex == "Male") == totals$log_men_P05,
                panel$bh_n_women == totals$log_women_BH05, panel$bh_n_men == totals$log_men_BH05)
      panel
    })

    rows <- diet[diet$location != reference, ]
    eligible <- rows$test_eligible
    above <- eligible & is.finite(rows$p) & rows$p < .05 & rows$Z > 0
    stopifnot(all(above[eligible] == rows$nominal_above[eligible]))
    hits <- rows[above, ]
    signals <- data.frame(location = hits$location, risk = hits$risk, sex = hits$sex,
                          z_signed = hits$Z, bh = hits$BH_above)
    panels$D <- make_panel(rows, signals, benchmark = TRUE)
    totals <- reference_summary[reference_summary$reference == reference, ]
    stopifnot(nrow(totals) == 1L, panels$D$tested == totals$tested,
              sum(eligible & rows$sex == "Female") == totals$tested_Female,
              sum(eligible & rows$sex == "Male") == totals$tested_Male,
              nrow(signals) == totals$nominal_above, sum(signals$bh) == totals$BH_above,
              bh_n_d == totals$bh_family_n)
    list(panels = panels, locations = locations, reference = reference,
         bh_n_abc = sum(within$test_eligible), bh_n_d = bh_n_d)
  }

  draw_risk_symbol <- function(key, x, y, size_mm = 3.4, colour = "#29343A") {
    if (!grid::is.unit(x)) x <- grid::unit(x, "npc")
    if (!grid::is.unit(y)) y <- grid::unit(y, "npc")
    grid::pushViewport(grid::viewport(x = x, y = y, width = grid::unit(size_mm, "mm"),
                                      height = grid::unit(size_mm, "mm"),
                                      xscale = c(0, 100), yscale = c(0, 100)))
    on.exit(grid::popViewport())
    width <- size_mm * 0.26
    pen <- function(col, lwd = width, fill = NA) {
      grid::gpar(col = col, lwd = lwd, fill = fill, lineend = "round", linejoin = "round")
    }
    stroke <- function(x, y, col = colour, lwd = width) {
      grid::grid.lines(x, y, default.units = "native", gp = pen(col, lwd))
    }
    solid <- function(x, y) {
      grid::grid.polygon(x, y, default.units = "native", gp = pen(NA, fill = colour))
    }

    cubic <- function(a, b, c, d) {
      t <- seq(0, 1, length.out = 15)
      (1 - t)^3 %o% a + (3 * (1 - t)^2 * t) %o% b +
        (3 * (1 - t) * t^2) %o% c + t^3 %o% d
    }
    switch(key,
      sbp = {
        rim <- rbind(cubic(c(50, 74), c(21, 108), c(-12, 73), c(15, 42)),
                     cubic(c(15, 42), c(26, 30), c(39, 19), c(50, 9)),
                     cubic(c(50, 9), c(61, 19), c(74, 30), c(85, 42)),
                     cubic(c(85, 42), c(112, 73), c(79, 108), c(50, 74)))
        solid(rim[, 1], rim[, 2])
        stroke(c(16, 33, 42, 51, 61, 68, 83), c(53, 53, 65, 36, 60, 53, 53), "white")
      },
      smoking = {
        solid(c(10, 87, 92, 15), c(16, 39, 55, 32))
        stroke(c(29, 33), c(23, 36), "white", width * 0.78)
        smoke <- cubic(c(83, 67), c(97, 78), c(71, 80), c(82, 92))
        stroke(smoke[, 1], smoke[, 2], lwd = width * 0.9)
      },
      secondhand = {

        grid::grid.circle(72, 66, 15, default.units = "native", gp = pen(NA, fill = colour))
        shoulder <- rbind(c(45, 14), cubic(c(45, 14), c(46, 49), c(90, 58), c(96, 14)))
        solid(shoulder[, 1], shoulder[, 2])
        for (offset in c(0, 18)) {
          smoke <- cubic(c(6, 49 + offset), c(20, 64 + offset),
                         c(33, 39 + offset), c(48, 50 + offset))
          stroke(smoke[, 1], smoke[, 2])
        }
      },
      chewing = {
        leaf <- rbind(cubic(c(19, 25), c(8, 65), c(48, 88), c(90, 87)),
                      cubic(c(90, 87), c(86, 46), c(58, 7), c(19, 25)))
        solid(leaf[, 1], leaf[, 2])
        stroke(c(10, 25), c(11, 31))
        stroke(c(25, 43, 65, 77), c(30, 42, 62, 73), "white", width * 0.8)
        stroke(c(43, 45), c(43, 59), "white", width * 0.65)
      },
      alcohol = {
        bottle <- rbind(c(41, 93), c(59, 93), c(59, 65),
                        cubic(c(59, 65), c(59, 56), c(69, 55), c(69, 43)),
                        c(69, 11), c(66, 8), c(34, 8), c(31, 11), c(31, 43),
                        cubic(c(31, 43), c(31, 55), c(41, 56), c(41, 65)))
        solid(bottle[, 1], bottle[, 2])
        stroke(c(41, 59), c(30, 30), "white", width * 1.45)
      },
      air = {
        solid(c(9, 9, 29, 29, 50, 50, 66, 70, 82, 87, 91, 91),
              c(12, 45, 57, 43, 56, 43, 43, 76, 76, 43, 43, 12))
        for (left in c(19, 41, 63)) stroke(c(left, left + 9), c(28, 28), "white", width)
        plume <- cubic(c(75, 85), c(68, 95), c(53, 79), c(42, 90))
        stroke(plume[, 1], plume[, 2], lwd = width * 0.9)
      },
      cold = {
        for (angle in seq(0, 5 * pi / 3, by = pi / 3) + pi / 2) {
          dx <- cos(angle)
          dy <- sin(angle)
          stroke(50 + c(0, 41 * dx), 50 + c(0, 41 * dy))
          stroke(50 + c(30 * dx - 10 * dy, 20 * dx, 30 * dx + 10 * dy),
                 50 + c(30 * dy + 10 * dx, 20 * dy, 30 * dy - 10 * dx))
        }
      },
      oil = {
        drop <- rbind(cubic(c(50, 95), c(42, 78), c(17, 55), c(17, 38)),
                      cubic(c(17, 38), c(17, -3), c(83, -3), c(83, 38)),
                      cubic(c(83, 38), c(83, 55), c(58, 78), c(50, 95)))
        solid(drop[, 1], drop[, 2])
        glint <- cubic(c(29, 40), c(29, 33), c(32, 26), c(39, 23))
        stroke(glint[, 1], glint[, 2], "white", width * 0.85)
      },
      drink = {
        solid(c(21, 79, 69, 31), c(61, 61, 10, 10))
        stroke(c(18, 82), c(69, 69), lwd = width * 1.05)
        stroke(c(54, 62, 83), c(71, 88, 92))
      },
      stop("Unknown risk symbol: ", key, call. = FALSE)
    )
    invisible(NULL)
  }

  folder <- file.path(z_dir, "journal_plate")

  data <- load_plate_data(z_dir)

  fill <- c(women = "#CF73AB", men = "#005B9A", none = "#DEDFDD",
            untested = "#F7F6F2", reference = "#F4DD87")
  ink <- "#25282A"
  muted <- "#50565A"
  line <- "#62696B"
  sex_ink <- c(Female = "#873A70", Male = "#215D76")
  face <- if (.Platform$OS.type == "windows") "Arial" else "sans"
  page_w <- 258
  page_h <- 200
  mm <- function(x) unit(x, "mm")
  top <- function(y) unit(1, "npc") - mm(y)
  label <- function(s, x, y, size, bold = FALSE, col = ink, just = "left") {
    grid.text(s, x, y, just = just, gp = gpar(fontfamily = face, fontsize = size,
              fontface = if (bold) "bold" else "plain", col = col))
  }
  rule <- function(x1, x2, y, col = "#A8AAA7", lwd = .52) {
    grid.lines(mm(c(x1,x2)), rep(top(y), 2), gp = gpar(col = col, lwd = lwd))
  }

  map_crs <- st_crs("+proj=eqc +lat_ts=24 +lat_0=0 +lon_0=90 +datum=WGS84 +units=m +no_defs")
  world <- st_as_sf(maps::map("world", plot = FALSE, fill = TRUE))
  shapes <- st_transform(world[match(data$locations, world$ID), ], map_crs)
  stopifnot(identical(as.character(shapes$ID), data$locations))
  project <- function(lon, lat) {
    pts <- st_as_sf(data.frame(lon = lon, lat = lat), coords = c("lon","lat"), crs = 4326)
    unname(st_coordinates(st_transform(pts, map_crs)))
  }
  limits <- project(c(24,147), c(-12,58))
  map_aspect <- diff(limits[,1]) / diff(limits[,2])

  pack_shape <- function(geometry) {
    coords <- st_coordinates(st_cast(geometry, "MULTIPOLYGON"))
    rings <- interaction(coords[, "L1"], coords[, "L2"], coords[, "L3"], drop = TRUE)
    list(x = unit(coords[,1], "native"), y = unit(coords[,2], "native"), id = as.integer(rings))
  }
  countries <- setNames(lapply(seq_len(nrow(shapes)), function(i)
    pack_shape(st_geometry(shapes[i, ]))), shapes$ID)
  mixed <- unique(unlist(lapply(data$panels, function(p) p$locations$location[p$locations$band=="both"])))
  stripes <- setNames(lapply(mixed, function(loc) {
    g <- st_geometry(shapes[shapes$ID == loc, ])
    b <- st_bbox(g)
    edges <- seq(b["xmin"], b["xmax"], length.out = 5)
    lapply(c(2L,4L), function(i) {
      box <- b
      box[c("xmin","xmax")] <- edges[c(i,i+1)]
      pack_shape(st_crop(g, box))
    })
  }), mixed)
  path <- function(g, colour, border = NA, weight = .4) {
    grid.path(g$x, g$y, id = g$id, rule = "evenodd",
              gp = gpar(fill = colour, col = border, lwd = weight, linejoin = "round"))
  }
  draw_geography <- function(panel, weight) {
    for (i in seq_len(nrow(panel$locations))) {
      loc <- panel$locations$location[i]
      band <- panel$locations$band[i]
      if (band == "both") {
        path(countries[[loc]], fill["women"])
        for (s in stripes[[loc]]) path(s, fill["men"])
      } else path(countries[[loc]], fill[band])
    }
    for (g in countries) path(g, NA, line, weight)
  }

  anchors <- read.table(text = "
location|lon|lat|label_lon|label_lat
Afghanistan|66|34.2|66|34.2
Mongolia|103|46.5|103|46.5
Vietnam|107.9|15.7|116|18.4
Bangladesh|90.2|23.9|86.0|14.6
Cambodia|104.9|12.5|106|5.2
Indonesia|113.5|-2.1|119|-8.1
China|104|35.0|104|35.0
Kazakhstan|67.5|48.7|67.5|48.7
Kyrgyzstan|74.8|41.3|79.8|47.1
Uzbekistan|63.9|41.5|53.9|44.4
Philippines|122|12.7|132|12.0
Sri Lanka|80.7|7.7|75|4.6
Taiwan|120.9|23.7|129.1|24.9
Thailand|100.8|15.7|97.2|21
", header = TRUE, sep = "|", strip.white = TRUE, stringsAsFactors = FALSE)
  diet_anchors <- read.table(text = "
location|lon|lat|label_lon|label_lat|align
Kazakhstan|67.2|48.7|56.8|55.1|right
Uzbekistan|63.8|41.6|52|44.3|right
Kyrgyzstan|74.5|41.4|83|53.8|left
Saudi Arabia|44.1|24.5|44.2|12.3|right
", header = TRUE, sep = "|", strip.white = TRUE, stringsAsFactors = FALSE)
  anchor_line <- function(a, b, colour = "#636A6D", dot = .64) {
    grid.lines(unit(c(a[1],b[1]),"native"), unit(c(a[2],b[2]),"native"),
               gp = gpar(col = colour, lwd = .48, lineend = "round"))
    grid.circle(unit(a[1],"native"), unit(a[2],"native"), r = mm(dot/2),
                gp = gpar(fill = colour, col = NA))
  }
  singapore_xy <- project(103.82, 1.35)
  draw_small_markers <- function(panel, letter) {
    dots <- panel$signals
    sg <- panel$locations$band[panel$locations$location == "Singapore"]
    grid.circle(unit(singapore_xy[1],"native"), unit(singapore_xy[2],"native"), r = mm(.50),
                gp = gpar(fill = fill[sg], col = line, lwd = .46))
    if (letter == "B") {
      smokers <- subset(dots, key == "smoking" & sex == "Male")
      stopifnot(setequal(smokers$location, panel$locations$location[panel$locations$band %in% c("men","both")]),
                all(dots$sex[dots$key == "smoking"] == "Male"))
      dots <- subset(dots, key != "smoking")
    }
    stopifnot(all(dots$location %in% anchors$location))
    for (loc in unique(dots$location)) {
      rows <- dots[dots$location == loc, ]
      pos <- anchors[anchors$location == loc, ]
      src <- project(pos$lon, pos$lat)
      dst <- project(pos$label_lon, pos$label_lat)
      if (any(src != dst)) anchor_line(src, dst)
      for (i in seq_len(nrow(rows))) {
        dx <- (i - (nrow(rows)+1)/2) * 3.4
        x <- unit(dst[1],"native") + mm(dx)
        y <- unit(dst[2],"native")
        draw_risk_symbol(rows$key[i], x, y, 3.03, sex_ink[rows$sex[i]])
      }
    }
  }
  draw_diet_markers <- function(panel) {
    hits <- unique(panel$signals[c("location","key")])
    stopifnot(!anyDuplicated(hits$location), setequal(hits$location,diet_anchors$location))
    for (i in seq_len(nrow(hits))) {
      loc <- hits$location[i]
      pos <- diet_anchors[diet_anchors$location==loc, ]
      src <- project(pos$lon,pos$lat)
      dst <- project(pos$label_lon,pos$label_lat)
      anchor_line(src,dst)
      right <- pos$align == "right"
      x <- unit(dst[1],"native")
      y <- unit(dst[2],"native")
      place <- textGrob(loc, gp = gpar(fontfamily = face, fontsize = 8.2))
      group_w <- grobWidth(place) + mm(5.0)
      left <- if (right) x - group_w - mm(.65) else x + mm(.65)
      grid.rect(left + group_w/2, y, group_w + mm(.3), mm(3.95),
                gp = gpar(fill = "white", col = NA))
      draw_risk_symbol(hits$key[i],left+mm(1.8),y,3.65,ink)
      label(loc,left+mm(4.35),y,8.2)
    }
    dst <- project(96,-4.4)
    anchor_line(singapore_xy,dst,"#826F3A")
    grid.circle(unit(singapore_xy[1],"native"),unit(singapore_xy[2],"native"),mm(1.18),
                gp = gpar(fill=fill["reference"],col="#756536",lwd=.7))
    label(data$reference,unit(dst[1],"native")-mm(.8),unit(dst[2],"native"),8.25,TRUE,
          "#695A2D","right")
  }
  map_at <- function(letter, left, ytop, width, height) {
    w <- min(width, height * map_aspect)
    h <- w / map_aspect
    pushViewport(viewport(x=mm(left + width/2),y=top(ytop+height/2),width=mm(w),height=mm(h),
        xscale=limits[,1],yscale=limits[,2]))
    panel <- data$panels[[letter]]
    draw_geography(panel, if (letter == "D") .52 else .42)
    if (letter == "D") draw_diet_markers(panel) else draw_small_markers(panel,letter)
    popViewport()
  }

  heading <- function(letter,title,x,y) {
    grid.rect(mm(x+2.45),top(y),mm(4.9),mm(4.9),gp=gpar(fill="white",col=ink,lwd=.8))
    label(letter,mm(x+2.45),top(y+.03),10.3,TRUE,just="centre")
    label(title,mm(x+7.1),top(y),11.4,TRUE)
  }
  key_icon <- function(key, text, x, y, size = 7.8) {
    draw_risk_symbol(key,mm(x+1.75),top(y),3.6,ink)
    label(text,mm(x+5.0),top(y),size)
  }
  swatch <- function(band,x,y,text) {
    w <- 5.6
    h <- 3.7
    if (band=="both") {
      for (i in 0:3) grid.rect(mm(x+(i+.5)*w/4),top(y),mm(w/4),mm(h),
               gp=gpar(fill=fill[if(i%%2==0) "women" else "men"],col=NA))
    } else grid.rect(mm(x+w/2),top(y),mm(w),mm(h),gp=gpar(fill=fill[band],col=NA))
    grid.rect(mm(x+w/2),top(y),mm(w),mm(h),gp=gpar(fill=NA,col=line,lwd=.56))
    label(text,mm(x+w+2),top(y),8.8)
  }
  draw_key <- function(x,y) {

    label("Map key",mm(x),top(y),10.4,TRUE)
    rule(x,x+75,y+3.8)
    swatch("women",x,y+9.4,"Women")
    swatch("men",x+36.2,y+9.4,"Men")
    swatch("both",x,y+16.1,"Both sexes")
    swatch("none",x+36.2,y+16.1,"No nominal signal")
    active <- unique(unlist(lapply(data$panels,function(p) p$locations$band)))
    if ("untested" %in% active) swatch("untested",x,y+22.7,"No eligible test")
    swatch("reference",x,y+22.7+if("untested" %in% active) 6.5 else 0,
           paste(data$reference,"(reference in D)"))
    label("A–C",mm(x),top(y+33.2),8.2,TRUE)
    label("Higher CFI than the other sex locally.",mm(x+8.5),top(y+33.2),8.2)
    label("Stripes show opposite sex differences across risks.",mm(x+8.5),top(y+38.1),8.1,col=muted)
    label("D",mm(x),top(y+46.1),8.2,TRUE)
    label(paste("Higher CFI than the same sex in",paste0(data$reference,".")),
          mm(x+8.5),top(y+46.1),8.2)
    label("Stripes show that both sexes exceeded the reference.",mm(x+8.5),top(y+51),8.1,col=muted)
    label("Dietary risk factors",mm(x),top(y+62),9.3,TRUE)
    key_icon("oil","Low omega-6 polyunsaturated fatty acid intake",x,y+69.3,8.1)
    key_icon("drink","High sugar-sweetened beverage intake",x,y+76.0,8.1)
  }
  higher_location_label <- function(panel) {
    band <- panel$locations$band
    sprintf("Locations with higher CFI (women/men) %d/%d",
            sum(band %in% c("women", "both")), sum(band %in% c("men", "both")))
  }
  draw_plate <- function() {
    grid.newpage()
    grid.rect(gp=gpar(fill="white",col=NA))
    label("Stroke mortality and risk-attributable CFI",mm(6.5),top(6.2),13,TRUE)
    label("27 Asian locations, 2023",mm(251.4),top(6.2),9.1,col=muted,just="right")
    rule(6.5,251.5,11)
    origins <- c(6.5,90.25,174)
    titles <- c("Metabolic risks","Behavioural risks","Environmental risks")
    for (i in seq_along(origins)) {
      letter <- LETTERS[i]
      x <- origins[i]
      panel <- data$panels[[letter]]
      heading(letter,titles[i],x,17.1)
      label(sprintf("%d/%d tested   ·   %s",
                    panel$tested, panel$possible, higher_location_label(panel)),
            mm(x+7.1),top(23.0),7.8,col=muted)
      map_at(letter,x,26,77.5,47.9)
    }
    key_icon("sbp","High systolic blood pressure",origins[1],78)
    key_icon("smoking","Smoking*",origins[2],78)
    key_icon("secondhand","Secondhand smoke",origins[2]+34.6,78)
    key_icon("chewing","Chewing tobacco",origins[2],84)
    key_icon("alcohol","High alcohol use",origins[2]+34.6,84)
    key_icon("air","Air pollution",origins[3],78)
    key_icon("cold","Low temperature",origins[3]+31,78)
    rule(6.5,251.5,89.2)
    heading("D","Dietary risks",6.5,95.6)
    d <- data$panels$D
    label(sprintf("Benchmark Z-score analysis vs %s   ·   %d/%d tested   ·   %s",
                  data$reference, d$tested, d$possible, higher_location_label(d)),
          mm(13.6),top(102.0),8.5,col=muted)
    map_at("D",6.5,105,150.0,75.5)
    draw_key(164.8,98.6)
    rule(6.5,251.5,183)
    b <- data$panels$B
    n_smoke <- sum(b$signals$key == "smoking" & b$signals$sex=="Male")
    label(sprintf("* In B, men had higher smoking-attributable CFI in every blue or striped location (n = %d). Symbols identify the other behavioural risks.",n_smoke),
          mm(6.5),top(187.3),7.7)
    bh_upper <- sum(vapply(data$panels[1:3],function(p) p$bh_n_women + p$bh_n_men,numeric(1)))
    label(sprintf("Shading uses two-sided P < 0.05 before adjustment. After BH correction, %d within-location and %d dietary benchmark comparisons in the figure met P < 0.05.",
          bh_upper,d$bh_n_women + d$bh_n_men),mm(6.5),top(191.6),7.7,col=muted)
    label("CFI = 100 × risk-attributable age-standardised mortality rate / age-standardised prevalence rate.   Source: GBD 2023.   Boundaries: Natural Earth.",mm(6.5),top(195.6),7.4,col=muted)
  }
  stem <- file.path(folder,"Figure_Stroke_CFI_Journal_2023")
  grDevices::cairo_pdf(paste0(stem,".pdf"),width=page_w/25.4,height=page_h/25.4,family=face)
  tryCatch(draw_plate(),finally=grDevices::dev.off())
  ragg::agg_png(paste0(stem,".png"),width=page_w,height=page_h,units="mm",res=450,background="white")
  tryCatch(draw_plate(),finally=grDevices::dev.off())
})
