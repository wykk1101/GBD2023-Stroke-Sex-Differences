suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(grid)
})

main_file <- "data/main_asia27.csv"
risk_file <- "data/risk_asia27.csv"
dictionary_file <- "data/risk_dictionary.csv"
cfi_dir <- "output/CFI_attribution"
dir.create(file.path(cfi_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(cfi_dir, "figures/main"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(cfi_dir, "figures/supplementary"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(cfi_dir, "figures/combined"), recursive = TRUE, showWarnings = FALSE)

cfi_analysis <- local({
  out <- cfi_dir

  write_table <- function(x, name, folder = "tables") {
    write.csv(x, file.path(out, folder, paste0(name, ".csv")), row.names = FALSE, na = "", fileEncoding = "UTF-8")
  }
  causes <- c("Stroke", "Ischemic stroke", "Intracerebral hemorrhage", "Subarachnoid hemorrhage")
  cause_titles <- setNames(c("Total stroke", "Ischaemic stroke", "Intracerebral haemorrhage", "Subarachnoid haemorrhage"), causes)
  categories <- c("Metabolic", "Behavioural", "Environmental", "Dietary")
  dictionary <- read.csv(dictionary_file, fileEncoding = "UTF-8") |>
    select(risk = rei, label, label_cn, category = family, order) |>
    mutate(category = recode(category, Tobacco = "Behavioural", `Other behavioural` = "Behavioural"))
  dictionary$color <- c("#CC6256", "#59A4C0", "#B3A0C8", "#94AE48", "#C7944B",
                        "#78559A", "#4F8B8A", "#E1AC46", "#5B83B2",
                        "#C7983D", "#BD673D", "#35A576", "#B6A930", "#906950",
                        "#829D48", "#C66A9D", "#7F7BB2", "#39A0A4",
                        "#7E8790", "#4F76AD", "#82A653", "#D28D40", "#C49F24")
  write_table(dictionary, "risk_dictionary")
  main_source <- read.csv(main_file, fileEncoding = "UTF-8")
  risk_source <- read.csv(risk_file, fileEncoding = "UTF-8")
  main <- main_source |> filter(year == 2023)
  risk <- risk_source |> filter(year == 2023)
  keys <- c("location", "cause", "sex", "year")
  stopifnot(all(main$age == "Age-standardized" & main$metric == "Rate") &&
          all(risk$age == "Age-standardized" & risk$metric == "Rate") &&
          all(main$population_group == "All Population") && all(risk$population_group == "All Population"))
  stopifnot(n_distinct(main$location) == 27 && setequal(main$location, risk$location) &&
          setequal(main$sex, c("Male", "Female")) && setequal(risk$sex, main$sex) &&
          setequal(main$cause, causes) && setequal(risk$cause, causes))
  stopifnot(!anyDuplicated(main[c(keys, "measure")]) &&
          !anyDuplicated(risk[c(keys, "measure", "rei")]))
  stopifnot(all(risk$measure == "Deaths") && setequal(main$measure, c("Deaths", "Prevalence")))
  stopifnot(all(is.finite(as.matrix(main[c("val", "lower", "upper")]))) &&
          all(is.finite(as.matrix(risk[c("val", "lower", "upper")]))))
  pollution <- risk |> filter(rei %in% c("Air pollution", "Particulate matter pollution")) |>
    select(all_of(keys), rei, val, lower, upper) |> pivot_wider(names_from = rei, values_from = c(val, lower, upper))
  pollution_error <- max(vapply(c("val", "lower", "upper"), function(v) {
    max(abs(pollution[[paste0(v, "_Air pollution")]] - pollution[[paste0(v, "_Particulate matter pollution")]]))
  }, numeric(1)))
  stopifnot(nrow(pollution) == 216 && pollution_error == 0)
  denominators <- main |> select(all_of(keys), measure, val, lower, upper) |>
    pivot_wider(names_from = measure, values_from = c(val, lower, upper)) |>
    rename(P = val_Prevalence, P_lo = lower_Prevalence, P_hi = upper_Prevalence,
           D = val_Deaths, D_lo = lower_Deaths, D_hi = upper_Deaths)
  stopifnot(all(denominators$P > 0 & denominators$P_lo > 0))
  records <- risk |> filter(rei != "Particulate matter pollution") |>
    select(all_of(keys), risk = rei, A = val, A_lo = lower, A_hi = upper) |>
    left_join(denominators, by = keys, relationship = "many-to-one") |>
    mutate(CFI = 100 * A / P, MPR = 100 * D / P, q = A / D)
  stopifnot(!anyNA(records))
  stopifnot(max(abs(records$CFI - records$MPR * records$q)) < 1e-10)
  pairs <- records |> pivot_wider(names_from = sex, values_from = c(A, A_lo, A_hi, P, P_lo, P_hi, D, D_lo, D_hi, CFI, MPR, q)) |>
    left_join(dictionary, by = "risk", relationship = "many-to-one") |>
    mutate(eligible = CFI_Female > 0 & CFI_Male > 0,
           ratio_FM = if_else(eligible, CFI_Female / CFI_Male, NA_real_),
           mortality_ratio_FM = if_else(eligible, A_Female / A_Male, NA_real_),
           prevalence_ratio_FM = P_Female / P_Male,
           difference_FM = CFI_Female - CFI_Male,
           source_lower_nonpositive = A_lo_Female <= 0 | A_lo_Male <= 0,
           point_outside_bounds = A_Female < A_lo_Female | A_Female > A_hi_Female |
             A_Male < A_lo_Male | A_Male > A_hi_Male,
           direction = case_when(!eligible ~ "Not comparable", ratio_FM > 1 ~ "Women higher",
                                 ratio_FM < 1 ~ "Men higher", TRUE ~ "Equal"),
           reversal_to_female = eligible & mortality_ratio_FM < 1 & ratio_FM > 1,
           reversal_to_male = eligible & mortality_ratio_FM > 1 & ratio_FM < 1)
  stopifnot(nrow(pairs) == 2079 && !anyNA(pairs$category))
  stopifnot(max(abs(pairs$ratio_FM - pairs$mortality_ratio_FM / pairs$prevalence_ratio_FM), na.rm = TRUE) < 1e-10)

  selected <- pairs |> filter(eligible, ratio_FM > 1) |>
    arrange(cause, risk, desc(ratio_FM), location) |> group_by(cause, risk) |>
    mutate(rank_female_excess = row_number()) |> filter(rank_female_excess <= 6) |> ungroup()
  pairs <- pairs |> left_join(selected |> select(cause, risk, location, rank_female_excess),
                              by = c("cause", "risk", "location")) |>
    mutate(selected_top6 = !is.na(rank_female_excess))
  summary <- pairs |> group_by(cause, risk, category, label, label_cn) |>
    summarise(source_pairs = n(), n_valid = sum(eligible), n_nonpositive = sum(!eligible),
              women_higher = sum(direction == "Women higher"), men_higher = sum(direction == "Men higher"),
              selected_n = sum(selected_top6), unstable_selected = sum(selected_top6 & source_lower_nonpositive),
              geometric_mean = if (any(eligible)) exp(mean(log(ratio_FM[eligible]))) else NA_real_,
              median = if (any(eligible)) median(ratio_FM[eligible]) else NA_real_,
              q25 = if (any(eligible)) quantile(ratio_FM[eligible], .25) else NA_real_,
              q75 = if (any(eligible)) quantile(ratio_FM[eligible], .75) else NA_real_,
              reversals_to_female = sum(reversal_to_female, na.rm = TRUE),
              reversals_to_male = sum(reversal_to_male, na.rm = TRUE), .groups = "drop")
  coverage <- crossing(cause = causes, risk = dictionary$risk) |>
    left_join(summary, by = c("cause", "risk")) |>
    mutate(category = coalesce(category, dictionary$category[match(risk, dictionary$risk)]),
           label = coalesce(label, dictionary$label[match(risk, dictionary$risk)]),
           label_cn = coalesce(label_cn, dictionary$label_cn[match(risk, dictionary$risk)]),
           status = case_when(is.na(source_pairs) ~ "Not exported", n_valid == 0 ~ "No positive pairs",
                              women_higher == 0 ~ "No female excess", TRUE ~ "Female excess available"))
  stopifnot(all(summary$selected_n == pmin(6, summary$women_higher)) &&
          all(selected$ratio_FM > 1) && !anyDuplicated(selected[c("cause", "risk", "location")]))
  stopifnot(!any(selected$point_outside_bounds))
  write_table(records, "T01_sex_specific_CFI")
  write_table(pairs, "T02_all_country_sex_comparisons")
  write_table(coverage, "T03_risk_coverage_and_direction")
  write_table(selected, "T04_female_excess_top6")
  write_table(filter(pairs, !eligible | source_lower_nonpositive | point_outside_bounds), "source_flags")

  subtype_pairs <- pairs |> filter(eligible, cause != "Stroke") |>
    select(location, risk, cause, ratio_FM) |> pivot_wider(names_from = cause, values_from = ratio_FM) |>
    rename(IS = `Ischemic stroke`, ICH = `Intracerebral hemorrhage`, SAH = `Subarachnoid hemorrhage`) |>
    mutate(IS_over_ICH = IS / ICH, IS_over_SAH = IS / SAH,
           IS_female_ICH_male = IS > 1 & ICH < 1,
           IS_female_SAH_male = IS > 1 & SAH < 1,
           IS_female_both_haemorrhagic_male = IS > 1 & ICH < 1 & SAH < 1)
  paired_summary <- subtype_pairs |> group_by(risk) |>
    summarise(n_IS_ICH = sum(is.finite(IS_over_ICH)), n_IS_SAH = sum(is.finite(IS_over_SAH)),
              gmean_IS_over_ICH = exp(mean(log(IS_over_ICH), na.rm = TRUE)),
              gmean_IS_over_SAH = exp(mean(log(IS_over_SAH), na.rm = TRUE)),
              n_IS_greater_ICH = sum(IS > ICH, na.rm = TRUE), n_IS_greater_SAH = sum(IS > SAH, na.rm = TRUE),
              n_IS_female_ICH_male = sum(IS_female_ICH_male, na.rm = TRUE),
              n_IS_female_SAH_male = sum(IS_female_SAH_male, na.rm = TRUE),
              n_IS_female_both_male = sum(IS_female_both_haemorrhagic_male, na.rm = TRUE), .groups = "drop")
  write_table(subtype_pairs, "T05_paired_subtype_ratios")
  write_table(paired_summary, "T06_paired_subtype_summary")
  write_table(filter(pairs, reversal_to_female | reversal_to_male), "T07_normalisation_reversals")

  stable <- pairs |> filter(eligible, !source_lower_nonpositive, !point_outside_bounds) |>
    group_by(cause, risk) |>
    summarise(n_positive_source_bounds = n(), women_higher = sum(ratio_FM > 1),
              men_higher = sum(ratio_FM < 1), geometric_mean = exp(mean(log(ratio_FM))), .groups = "drop")
  write_table(stable, "T08_positive_source_bounds_sensitivity")
  list(pairs = pairs, selected = selected, coverage = coverage, dictionary = dictionary,
               causes = causes, cause_titles = cause_titles, categories = categories,
               subtype_pairs = subtype_pairs, paired_summary = paired_summary)
})

cfi_plots <- local({
  out <- cfi_dir

  invisible(list2env(cfi_analysis, environment()))
  font <- "Arial"
  ink <- "#243442"
  muted <- "#61717B"
  parity <- "#D14D50"
  previous_theme <- theme_set(theme_bw(base_size = 11, base_family = font) + theme(
    text = element_text(colour = ink), axis.text = element_text(colour = ink),
    panel.border = element_rect(colour = "#C7CDD0", linewidth = .4),
    panel.grid.major = element_line(colour = "#E8EBED", linewidth = .3),
    panel.grid.minor = element_line(colour = "#F3F4F5", linewidth = .2),
    plot.title = element_text(face = "bold", size = 13, margin = margin(b = 6)),
    plot.subtitle = element_text(size = 10, colour = muted, margin = margin(b = 10)),
    plot.caption = element_text(size = 9, colour = muted, hjust = 0, lineheight = 1.2),
    plot.margin = margin(12, 14, 12, 12), legend.position = "bottom",
    strip.background = element_rect(fill = "#F3F6F7", colour = NA), strip.text = element_text(face = "bold")))
  save_plot <- function(plot, stem, width, height, folder = "main", pdf = TRUE) {
    base <- file.path(out, "figures", folder, stem)
    ggsave(paste0(base, ".png"), plot, width = width, height = height, dpi = 300, device = ragg::agg_png, bg = "white")
    ggsave(paste0(base, ".svg"), plot, width = width, height = height, device = svglite::svglite, bg = "white")
    if (pdf) ggsave(paste0(base, ".pdf"), plot, width = width, height = height, device = cairo_pdf, bg = "white")
  }
  top_panel <- function(cause_name, risk_name) {
    info <- dictionary |> filter(risk == risk_name)
    s <- coverage |> filter(cause == cause_name, risk == risk_name)
    d <- selected |> filter(cause == cause_name, risk == risk_name) |> arrange(rank_female_excess)
    title <- info$label
    if (title == "Sugar-sweetened beverages") title <- "High sugar-sweetened beverage intake"
    subtitle <- if (is.na(s$source_pairs)) "This risk-subtype pair was not exported" else if (s$n_valid == 0) {
      "No positive CFI pairs available for comparison"
    } else sprintf("Women higher in %d/%d locations; %d displayed", s$women_higher, s$n_valid, nrow(d))
    if (!nrow(d)) {
      message <- if (is.na(s$source_pairs)) "No source estimates" else if (s$n_valid == 0) "No eligible ratios" else {
        sprintf("No female-to-male ratio above 1\nMen higher in %d/%d locations", s$men_higher, s$n_valid)
      }
      return(ggplot() + annotate("text", x = 1, y = 1, label = message, family = font,
                                 size = 4, colour = muted, lineheight = 1.3) +
               xlim(0, 2) + ylim(0, 2) + labs(title = title, subtitle = subtitle) +
               theme_void(base_family = font) + theme(plot.title = element_text(face = "bold", size = 13),
                 plot.subtitle = element_text(size = 10, colour = muted), plot.margin = margin(12, 14, 12, 12),
                 panel.background = element_rect(fill = "#F7F8F9", colour = "#DEE3E6")))
    }
    d <- d |> mutate(value_label = if_else(ratio_FM < 1.005, sprintf("%.3f", ratio_FM),
                                          sprintf("%.2f", ratio_FM)))
    high <- max(1.35, max(d$ratio_FM) * 1.18)
    ggplot(d, aes(rank_female_excess, ratio_FM)) +
      geom_hline(yintercept = 1, linetype = "dashed", colour = parity, linewidth = .65) +
      geom_point(shape = 21, fill = info$color, colour = "#263238", size = 4.4, stroke = .65) +
      geom_text(aes(label = value_label), vjust = -1.15, family = font, size = 3.5, colour = ink) +
      scale_x_continuous(breaks = d$rank_female_excess, labels = d$location, limits = c(.55, 6.45), minor_breaks = seq(.5, 6.5, .5)) +
      scale_y_continuous(limits = c(.8, high), breaks = scales::breaks_pretty(n = 4), expand = expansion(mult = 0)) +
      labs(title = title, subtitle = subtitle, x = NULL, y = "CFI women / CFI men") +
      theme(axis.text.x = element_text(angle = 55, hjust = 1, vjust = 1, size = 10), axis.title.y = element_text(size = 10))
  }
  category_plot <- function(cause_name, category_name) {
    risks <- dictionary$risk[dictionary$category == category_name]
    main_dietary <- cause_name == "Stroke" && category_name == "Dietary"

    if (main_dietary) risks <- setdiff(risks, "Diet high in red meat")
    plots <- lapply(risks, function(risk_name) top_panel(cause_name, risk_name))
    columns <- if (main_dietary) 4 else if (category_name == "Dietary") 3 else 2
    wrap_plots(plots, ncol = columns) + plot_annotation(
      title = paste(cause_titles[[cause_name]], "|", category_name, "risks | 2023"),
      subtitle = "Up to six locations per risk, ranked by female-to-male CFI among ratios above 1",
      caption = paste0("CFI = 100 x risk-attributable age-standardised mortality / matched age-standardised prevalence. Red dashed line: sex parity.\n",
        "Panel scales vary. Selection describes the highest female-to-male ratios; counts use all eligible locations."),
      theme = theme(plot.title = element_text(size = 22, face = "bold", family = font, colour = ink),
                    plot.subtitle = element_text(size = 12, colour = muted),
                    plot.caption = element_text(size = 10, hjust = 0, colour = muted, lineheight = 1.2),
                    plot.margin = margin(18, 20, 16, 20)))
  }

  candidate_lists <- pairs |> filter(cause == "Stroke", category != "Dietary", eligible) |>
    group_by(category, risk) |>
    filter(if (any(ratio_FM > 1)) ratio_FM > 1 else ratio_FM < 1) |>
    arrange(desc(ratio_FM), location, .by_group = TRUE) |>
    mutate(candidate_rank = row_number()) |> filter(candidate_rank <= 6) |> ungroup()
  country_scores <- candidate_lists |> group_by(category, location) |>
    summarise(top6_appearances = n(), mean_candidate_rank = mean(candidate_rank), .groups = "drop") |>
    group_by(category) |> arrange(desc(top6_appearances), mean_candidate_rank, location, .by_group = TRUE) |>
    mutate(shared_country_rank = row_number(), selected_shared_country = shared_country_rank <= 6) |> ungroup()
  shared_data <- pairs |> filter(cause == "Stroke", category != "Dietary", eligible) |>
    inner_join(filter(country_scores, selected_shared_country), by = c("category", "location")) |>
    arrange(match(category, categories), shared_country_rank, order)
  stopifnot(all(count(filter(country_scores, selected_shared_country), category)$n <= 6))
  write.csv(shared_data, file.path(out, "tables/T09_shared_country_plot_data.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  write.csv(country_scores, file.path(out, "tables/T10_shared_country_selection.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  write.csv(candidate_lists, file.path(out, "tables/shared_country_candidate_lists.csv"), row.names = FALSE, fileEncoding = "UTF-8")

  shared_plot <- function(category_name) {
    info <- dictionary |> filter(category == category_name)
    d <- shared_data |> filter(category == category_name) |>
      mutate(risk = factor(risk, levels = info$risk))
    countries <- country_scores |> filter(category == category_name, selected_shared_country) |>
      arrange(shared_country_rank) |> pull(location)
    d <- d |> mutate(location = factor(location, levels = countries))
    use_log <- category_name == "Behavioural"
    subtitle <- if (use_log) "Six shared locations | women / men CFI | logarithmic y-axis" else {
      "Six shared locations | women / men CFI"
    }
    p <- ggplot(d, aes(location, ratio_FM, fill = risk, group = risk)) +
      geom_hline(yintercept = 1, colour = parity, linetype = "dashed", linewidth = .7) +
      geom_point(shape = 21, size = 4.7, stroke = .65, colour = "#263238",
                 position = position_dodge(width = .42)) +
      scale_fill_manual(values = setNames(info$color, info$risk), breaks = info$risk,
                        labels = info$label, name = "Risk factor", drop = FALSE) +
      scale_x_discrete(drop = FALSE, expand = expansion(add = .65)) +
      labs(title = paste("Total stroke |", category_name, "risks | 2023"), subtitle = subtitle,
           x = NULL, y = "CFI women / CFI men",
           caption = paste0("Countries ranked by frequency in the risk-specific top-six lists, then mean rank. All eligible risks shown for the selected countries.\n",
                            "Red dashed line: female-to-male CFI = 1. Horizontal offsets separate overlapping risk markers.")) +
      theme(plot.title = element_text(size = 22), plot.subtitle = element_text(size = 12),
            axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5, size = 12, face = "bold"),
            axis.text.y = element_text(size = 11), axis.title.y = element_text(size = 13),
            legend.position = "right", legend.title = element_text(size = 12, face = "bold"),
            legend.text = element_text(size = 11), legend.key.height = unit(.65, "cm"),
            panel.border = element_rect(colour = "#7E898F", linewidth = .6),
            plot.caption = element_text(size = 9.5, lineheight = 1.25), plot.margin = margin(18, 20, 18, 18)) +
      guides(fill = guide_legend(override.aes = list(size = 4.7)))
    if (use_log) {
      p <- p + scale_y_log10(breaks = c(.01, .02, .05, .1, .2, .5, 1, 2, 5, 10, 20),
                             labels = scales::label_number(), expand = expansion(mult = c(.08, .08)))
    } else {
      p <- p + scale_y_continuous(limits = c(0, max(1, d$ratio_FM) * 1.12),
                                  breaks = scales::breaks_pretty(n = 6), expand = expansion(mult = 0))
    }
    p
  }

  main_plots <- list()
  for (i in seq_along(categories)) {
    category_name <- categories[i]
    stem <- paste0("Figure", i, "_", category_name, "_female_top6_2023")
    if (category_name == "Dietary") {
      p <- category_plot("Stroke", category_name)
      save_plot(p, stem, 23.2, 9.05)
    } else {
      p <- shared_plot(category_name)
      save_plot(p, stem, 12.8, 7.5)
    }
    main_plots[[stem]] <- p
  }
  for (i in 2:4) {
    subtype_name <- causes[i]
    subtype_stem <- c("Ischaemic", "Intracerebral", "Subarachnoid")[i - 1]

    cairo_pdf(file.path(out, "figures/supplementary", paste0("Atlas_", subtype_stem, "_top6.pdf")), width = 17.4, height = 13)
    for (category_name in categories) print(category_plot(subtype_name, category_name))
    dev.off()
    for (category_name in categories) {
      columns <- if (category_name == "Dietary") 3 else 2
      rows <- ceiling(sum(dictionary$category == category_name) / columns)
      save_plot(category_plot(subtype_name, category_name), paste0("Supplement_", subtype_stem, "_", category_name),
                columns * 5.8, rows * 3.9 + 1.25, folder = "supplementary", pdf = FALSE)
    }
  }

  core_risks <- c("High systolic blood pressure", "High fasting plasma glucose", "Air pollution",
                  "Smoking", "Secondhand smoke", "Diet high in sodium")
  core_labels <- dictionary$label[match(core_risks, dictionary$risk)]
  cause_colors <- setNames(c("#546778", "#C2605E", "#487DA6", "#5D967A"), causes)
  overview <- pairs |> filter(eligible, risk %in% core_risks) |>
    mutate(risk_label = factor(label, levels = core_labels), cause = factor(cause, levels = rev(causes)))
  summaries <- coverage |> filter(risk %in% core_risks, n_valid > 0) |>
    mutate(risk_label = factor(label, levels = core_labels), cause = factor(cause, levels = rev(causes)),
           count_label = paste0(women_higher, "/", n_valid))
  missing <- tibble(risk_label = factor("High fasting glucose", levels = core_labels),
                    cause = factor("Subarachnoid hemorrhage", levels = rev(causes)))
  p5 <- ggplot(overview, aes(ratio_FM, cause)) +
    geom_vline(xintercept = 1, colour = parity, linetype = 2, linewidth = .6) +
    geom_point(aes(colour = cause), position = position_jitter(height = .12, width = 0, seed = 25), size = 1.7, alpha = .40) +
    geom_segment(data = summaries, aes(x = q25, xend = q75, yend = cause, colour = cause), linewidth = 1.1) +
    geom_point(data = summaries, aes(x = median, fill = cause), shape = 23, size = 3.2, colour = "#263238") +
    geom_text(data = summaries, aes(x = 8.3, label = count_label), hjust = 1, family = font, size = 3.5, colour = muted) +
    geom_text(data = missing, aes(x = .35, label = "Not exported"), family = font, size = 3.5, colour = muted) +
    facet_wrap(~risk_label, ncol = 2) +
    scale_x_log10(limits = c(.004, 9), breaks = c(.01, .05, .2, 1, 4), labels = c("0.01", "0.05", "0.2", "1", "4")) +
    scale_y_discrete(labels = cause_titles, expand = expansion(add = .55)) +
    scale_colour_manual(values = cause_colors, guide = "none") + scale_fill_manual(values = cause_colors, guide = "none") +
    labs(title = "CFI sex patterns differ across stroke subtypes", subtitle = "All eligible locations, 2023; every faint point represents one location",
         x = "Female / male CFI (log scale)", y = NULL,
         caption = "Diamonds: medians. Segments: interquartile ranges across locations. Right-hand counts: women higher / eligible locations.\nThese are descriptive geographic distributions. Each subtype uses its own prevalence denominator.") +
    theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(), plot.title = element_text(size = 21),
          strip.text = element_text(size = 12), axis.text.y = element_text(size = 10), panel.spacing = unit(1.2, "lines"))
  save_plot(p5, "Figure5_all_country_subtype_comparison", 14, 10)
  main_plots[["Figure5_all_country_subtype_comparison"]] <- p5

  sbp <- pairs |> filter(eligible, risk == "High systolic blood pressure", cause != "Stroke")
  country_order <- sbp |> filter(cause == "Ischemic stroke") |> arrange(ratio_FM) |> pull(location)
  sbp <- sbp |> mutate(location = factor(location, levels = country_order), cause = factor(cause, levels = causes[-1]))
  span <- sbp |> group_by(location) |> summarise(low = min(ratio_FM), high = max(ratio_FM), .groups = "drop")
  left <- ggplot(sbp, aes(ratio_FM, location)) +
    geom_vline(xintercept = 1, linetype = 2, colour = parity, linewidth = .6) +
    geom_segment(data = span, aes(x = low, xend = high, yend = location), colour = "#D5DDE1", linewidth = .8) +
    geom_point(aes(fill = cause), shape = 21, colour = "white", stroke = .35, size = 3) +
    scale_fill_manual(values = cause_colors, labels = cause_titles, name = NULL) +
    scale_x_log10(breaks = c(.25, .5, 1, 2, 4), labels = c("0.25", "0.5", "1", "2", "4")) +
    labs(title = "A  High SBP across matched locations", x = "Female / male CFI (log scale)", y = NULL,
         subtitle = "Ischaemic ratios exceed SAH ratios in all 27 locations") +
    theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(), axis.text.y = element_text(size = 9),
          legend.text = element_text(size = 9), legend.position = "bottom") + guides(fill = guide_legend(ncol = 1))
  normalisation <- pairs |> filter(eligible, cause == "Ischemic stroke", risk == "High systolic blood pressure") |>
    mutate(reversal = if_else(reversal_to_female, "Direction reverses", "Direction retained"))
  labels <- normalisation |> filter(location %in% c("Afghanistan", "South Korea", "Japan", "Mongolia"))
  right <- ggplot(normalisation, aes(mortality_ratio_FM, ratio_FM)) +
    annotate("rect", xmin = .25, xmax = 1, ymin = 1, ymax = 3.4, fill = "#F9E9E5") +
    geom_abline(slope = 1, intercept = 0, linetype = 3, colour = "#A0A9AF") +
    geom_hline(yintercept = 1, linetype = 2, colour = parity) + geom_vline(xintercept = 1, linetype = 2, colour = parity) +
    geom_point(aes(fill = reversal), shape = 21, size = 3.8, stroke = .5, colour = "white") +
    geom_text_repel(data = labels, aes(label = location), size = 3.5, family = font, seed = 18,
                    min.segment.length = 0, max.overlaps = Inf) +
    annotate("text", x = .28, y = 2.8, hjust = 0, label = "9/27 locations\nlower female mortality rate,\nhigher female CFI", family = font,
             size = 3.8, colour = "#A74D48", lineheight = 1.2) +
    scale_x_log10(limits = c(.25, 3.4), breaks = c(.25, .5, 1, 2, 3), labels = c("0.25", "0.5", "1", "2", "3")) +
    scale_y_log10(limits = c(.35, 3.4), breaks = c(.5, 1, 2, 3), labels = c("0.5", "1", "2", "3")) +
    scale_fill_manual(values = c("Direction reverses" = "#C2605E", "Direction retained" = "#547E91"), name = NULL) +
    labs(title = "B  The prevalence denominator changes the comparison", subtitle = "Ischaemic stroke | high SBP | all 27 locations",
         x = "Female / male attributable mortality rate (log scale)", y = "Female / male CFI (log scale)") +
    theme(panel.grid.minor = element_blank(), legend.text = element_text(size = 10))
  p6 <- left + right + plot_layout(widths = c(1.05, 1)) + plot_annotation(
    title = "High SBP reveals a consistent subtype contrast",
    caption = "A: dots show within-location subtype comparisons; connecting segments show the observed range. SAH: subarachnoid haemorrhage.\nB: CFI sex ratio = attributable mortality sex ratio / prevalence sex ratio. Shading identifies changes from male-higher mortality to female-higher CFI.\nThe comparison is descriptive and does not identify individual survival probabilities or causal mechanisms.",
    theme = theme(plot.title = element_text(size = 23, face = "bold", family = font),
                  plot.caption = element_text(size = 10, colour = muted, hjust = 0), plot.margin = margin(18, 20, 18, 20)))
  save_plot(p6, "Figure6_paired_SBP_and_normalisation", 16, 11.5)
  main_plots[["Figure6_paired_SBP_and_normalisation"]] <- p6
  write.csv(overview, file.path(out, "tables/Figure5_plot_data.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  write.csv(normalisation, file.path(out, "tables/Figure6_normalisation_plot_data.csv"), row.names = FALSE, fileEncoding = "UTF-8")

  theme_set(previous_theme)
  main_plots
})

local({
  out <- cfi_dir

  original <- cfi_plots
  dest <- file.path(out, "figures/combined")
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  stem <- "Combined_CFI_Figures1_2_3_4_6"
  font <- "Arial"
  ink <- "#243442"
  muted <- "#61717B"
  previous_theme <- theme_set(theme_bw(base_size = 8, base_family = font) + theme(
    panel.border = element_rect(colour = "#C7CDD0", linewidth = .35),
    panel.grid.major = element_line(colour = "#E8EBED", linewidth = .25),
    panel.grid.minor = element_line(colour = "#F3F4F5", linewidth = .15),
    text = element_text(colour = ink), axis.text = element_text(colour = ink)))

  compact_theme <- theme(
    text = element_text(family = font, colour = ink),
    plot.title = element_text(size = 10.5, face = "bold", margin = margin(b = 4)),
    plot.subtitle = element_text(size = 7.2, colour = muted, margin = margin(b = 7)),
    axis.title = element_text(size = 8), axis.text = element_text(size = 7.2),
    axis.title.x = element_text(size = 8), axis.title.y = element_text(size = 8),
    axis.text.x = element_text(size = 7.2), axis.text.y = element_text(size = 7.2),
    legend.title = element_blank(), legend.text = element_text(size = 7),
    legend.position = "bottom", legend.key.height = unit(.28, "cm"),
    legend.key.width = unit(.34, "cm"), legend.margin = margin(2, 0, 0, 0),
    legend.spacing.x = unit(.08, "cm"), legend.box.spacing = unit(.08, "cm"),
    plot.margin = margin(6, 6, 6, 6))
  resize_layers <- function(p, point = 2.3, text = 2.4) {
    for (i in seq_along(p$layers)) {
      g <- p$layers[[i]]$geom
      if (inherits(g, "GeomPoint")) {
        p$layers[[i]]$aes_params$size <- point
        p$layers[[i]]$aes_params$stroke <- .35
      }
      if (inherits(g, "GeomText") || inherits(g, "GeomTextRepel"))
        p$layers[[i]]$aes_params$size <- text
    }
    p
  }

  top_names <- c("Figure1_Metabolic_female_top6_2023", "Figure2_Behavioural_female_top6_2023",
                 "Figure3_Environmental_female_top6_2023")
  top_titles <- c("A  Metabolic risks", "B  Behavioural risks", "C  Environmental risks")
  top <- lapply(seq_along(top_names), function(i) {
    p <- resize_layers(original[[top_names[i]]], point = 2.5)
    p + labs(title = top_titles[i],
             subtitle = if (i == 2) "Six shared locations | logarithmic y-axis" else "Six shared locations | linear y-axis",
             y = "Female / male CFI", caption = NULL) + compact_theme +
      theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5, size = 7.5, face = "bold"),
            axis.title.y = element_text(size = 8), legend.text = element_text(size = 6.8)) +
      guides(fill = guide_legend(ncol = 2, byrow = TRUE, override.aes = list(size = 2.5)))
  })

  dietary_source <- original[["Figure4_Dietary_female_top6_2023"]]
  stopifnot(length(dietary_source) == 8)
  dietary <- lapply(seq_len(length(dietary_source)), function(i) {
    p <- resize_layers(dietary_source[[i]], point = 2.0, text = 2.3)
    p + labs(y = "Female / male CFI", caption = NULL) + compact_theme +
      theme(plot.title = element_text(size = 8.1, face = "bold", margin = margin(b = 4)),
            plot.subtitle = element_text(size = 6.2, margin = margin(b = 6)),
            axis.title.y = element_text(size = 7), axis.text.y = element_text(size = 6.7),
            axis.text.x = element_text(angle = 55, hjust = 1, vjust = 1, size = 6.8),
            plot.margin = margin(5, 5, 5, 5))
  })

  subtype_source <- original[["Figure6_paired_SBP_and_normalisation"]]
  e <- resize_layers(subtype_source[[1]], point = 2.0) + compact_theme +
    labs(title = "E  High SBP across stroke subtypes", subtitle = "Matched comparisons within all 27 locations", caption = NULL) +
    theme(axis.text.y = element_text(size = 7.1), legend.text = element_text(size = 7.2)) +
    guides(fill = guide_legend(ncol = 1))
  f <- resize_layers(subtype_source[[2]], point = 2.6, text = 2.5) + compact_theme +
    labs(title = "F  Prevalence normalisation", subtitle = "Ischaemic stroke | high SBP | all 27 locations", caption = NULL,
         x = "Female / male attributable mortality (log scale)") +
    theme(legend.text = element_text(size = 7.2))

  notes <- paste(
    "A-C: six shared locations per category, selected by frequency in risk-specific top-six lists, then mean rank; all eligible risks shown.",
    "D: up to six locations per risk with female/male CFI > 1. E-F: all 27 locations. Red dashed lines indicate sex parity.",
    "B, E and F use logarithmic axes. Horizontal offsets in A-C separate risk markers. E: segments connect subtype ranges within locations.",
    "CFI = 100 x attributable age-standardised mortality / matched age-standardised prevalence. Ratios are descriptive point estimates.",
    "F: CFI sex ratio = mortality sex ratio / prevalence sex ratio. Shading shows lower female mortality but higher female CFI.", sep = "\n")
  draw <- function() {
    grid.newpage()

    top_grob <- patchworkGrob(wrap_plots(top, ncol = 3))
    diet_grob <- patchworkGrob(wrap_plots(dietary, ncol = 4))
    bottom_grob <- patchworkGrob((e + f) + plot_layout(widths = c(1.03, 1)))
    pushViewport(viewport(width = unit(11.5, "in"), height = unit(16.3, "in"),
                          layout = grid.layout(6, 1, heights = unit(c(.55, 4.45, .35, 4.65, 5.5, .8), "in"))))
    pushViewport(viewport(layout.pos.row = 1))
    grid.text("Risk-attributable CFI: sex differences across Asian locations", x = unit(.08, "in"), y = .72,
              just = "left", gp = gpar(fontfamily = font, fontsize = 15, fontface = "bold", col = ink))
    grid.text("2023 | Total stroke risk profiles and high-SBP subtype contrasts", x = unit(.08, "in"), y = .25,
              just = "left", gp = gpar(fontfamily = font, fontsize = 8.7, col = muted))
    popViewport()
    pushViewport(viewport(layout.pos.row = 2)); grid.draw(top_grob); popViewport()
    pushViewport(viewport(layout.pos.row = 3))
    grid.text("D  Dietary risks", x = unit(.08, "in"), just = "left",
              gp = gpar(fontfamily = font, fontsize = 10.5, fontface = "bold", col = ink))
    grid.text("Up to six female-higher locations per risk", x = unit(1.55, "in"), just = "left",
              gp = gpar(fontfamily = font, fontsize = 7.2, col = muted))
    popViewport()
    pushViewport(viewport(layout.pos.row = 4)); grid.draw(diet_grob); popViewport()
    pushViewport(viewport(layout.pos.row = 5)); grid.draw(bottom_grob); popViewport()
    pushViewport(viewport(layout.pos.row = 6))
    grid.lines(x = c(.008, .992), y = .96, gp = gpar(col = "#D9E0E4", lwd = .6))
    grid.text(notes, x = unit(.08, "in"), y = .86, just = c("left", "top"),
              gp = gpar(fontfamily = font, fontsize = 6.9, lineheight = 1.3, col = muted))
    popViewport(2)
  }

  cairo_pdf(file.path(dest, paste0(stem, ".pdf")), width = 11.7, height = 16.5, family = font)
  draw(); invisible(dev.off())
  svglite::svglite(file.path(dest, paste0(stem, ".svg")), width = 11.7, height = 16.5, bg = "white")
  draw(); invisible(dev.off())
  ragg::agg_png(file.path(dest, paste0(stem, ".png")), width = 11.7, height = 16.5, units = "in", res = 300, background = "white")
  draw(); invisible(dev.off())
  theme_set(previous_theme)
})

local({
  select_bidirectional_cfi <- function(t02) {
    categories <- c("Metabolic", "Behavioural", "Environmental")
    pairs <- dplyr::filter(t02, year == 2023, cause == "Stroke", eligible)
    stopifnot(!anyDuplicated(pairs[c("risk", "location")]),
              all(is.finite(pairs$ratio_FM) & pairs$ratio_FM > 0))

    candidates <- pairs |>
      dplyr::filter(ratio_FM != 1) |>
      dplyr::mutate(selection_side = ifelse(ratio_FM < 1, "Men higher", "Women higher"),
                    sort_ratio = ifelse(ratio_FM < 1, ratio_FM, -ratio_FM)) |>
      dplyr::group_by(category, risk, selection_side) |>
      dplyr::arrange(sort_ratio, location, .by_group = TRUE, .locale = "C") |>
      dplyr::slice_head(n = 6L) |>
      dplyr::mutate(candidate_rank = dplyr::row_number()) |>
      dplyr::ungroup() |>
      dplyr::select(-sort_ratio)

    ranking <- candidates |>
      dplyr::filter(category %in% categories) |>
      dplyr::group_by(category, selection_side, location) |>
      dplyr::summarise(top6_appearances = dplyr::n(),
                       mean_candidate_rank = mean(candidate_rank), .groups = "drop") |>
      dplyr::group_by(category, selection_side) |>
      dplyr::arrange(dplyr::desc(top6_appearances), mean_candidate_rank, location,
                     .by_group = TRUE, .locale = "C") |>
      dplyr::mutate(side_rank = dplyr::row_number()) |>
      dplyr::ungroup()

    men <- dplyr::filter(ranking, selection_side == "Men higher", side_rank <= 3L) |>
      dplyr::mutate(country_order = side_rank)
    women <- dplyr::filter(ranking, selection_side == "Women higher") |>
      dplyr::anti_join(men, by = c("category", "location")) |>
      dplyr::group_by(category) |>
      dplyr::slice_min(side_rank, n = 3L, with_ties = FALSE) |>
      dplyr::mutate(country_order = dplyr::row_number() + 3L) |>
      dplyr::ungroup()
    countries <- dplyr::bind_rows(men, women) |>
      dplyr::arrange(match(category, categories), country_order)
    stopifnot(nrow(countries) == 18L, !anyDuplicated(countries[c("category", "location")]),
              all(table(countries$category, countries$selection_side) == 3L))

    top_rows <- pairs |>
      dplyr::inner_join(countries, by = c("category", "location"), relationship = "many-to-one") |>
      dplyr::arrange(match(category, categories), country_order, order)
    top <- split(top_rows, factor(top_rows$category, levels = categories))

    diet_coverage <- t02 |>
      dplyr::filter(year == 2023, cause == "Stroke", category == "Dietary") |>
      dplyr::group_by(risk, label, order) |>
      dplyr::summarise(n_locations = dplyr::n(), n_eligible = sum(eligible),
                       `Men higher` = sum(eligible & ratio_FM < 1, na.rm = TRUE),
                       `Women higher` = sum(eligible & ratio_FM > 1, na.rm = TRUE),
                       .groups = "drop") |>
      tidyr::pivot_longer(c(`Men higher`, `Women higher`), names_to = "selection_side", values_to = "n_on_side")
    diet_scores <- candidates |>
      dplyr::filter(category == "Dietary") |>
      dplyr::mutate(direction_ratio = ifelse(selection_side == "Men higher", 1 / ratio_FM, ratio_FM)) |>
      dplyr::group_by(risk, selection_side) |>
      dplyr::summarise(median_direction_ratio = if (dplyr::n() == 6L) median(direction_ratio) else NA_real_,
                       .groups = "drop")
    diet_ranking <- diet_coverage |>
      dplyr::left_join(diet_scores, by = c("risk", "selection_side")) |>
      dplyr::group_by(selection_side) |>
      dplyr::arrange(dplyr::desc(median_direction_ratio), order, .by_group = TRUE) |>
      dplyr::mutate(diet_rank = dplyr::if_else(n_on_side >= 6L, dplyr::row_number(), NA_integer_),
                    selected = !is.na(diet_rank) & diet_rank <= 5L) |>
      dplyr::ungroup()
    diet_columns <- diet_ranking |>
      dplyr::filter(selected) |>
      dplyr::select(risk, selection_side, diet_order = diet_rank)
    diet <- candidates |>
      dplyr::inner_join(diet_columns, by = c("risk", "selection_side"), relationship = "many-to-one") |>
      dplyr::mutate(country_order = candidate_rank) |>
      dplyr::arrange(selection_side, diet_order, country_order)
    stopifnot(nrow(diet) == 60L, all(table(diet$diet_order, diet$selection_side) == 6L))
    list(top = top, diet = diet, countries = countries, ranking = ranking, candidates = candidates,
         diet_ranking = diet_ranking)
  }

  draw_bidirectional_figure <- function(root) {
    t02 <- read.csv(file.path(root, "tables/T02_all_country_sex_comparisons.csv"),
                    fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
    selected <- select_bidirectional_cfi(t02)
    cached <- cfi_plots
    stems <- c("Figure1_Metabolic_female_top6_2023", "Figure2_Behavioural_female_top6_2023",
               "Figure3_Environmental_female_top6_2023")
    titles <- c("A  Metabolic risks", "B  Behavioural risks", "C  Environmental risks")
    font <- "Arial"
    ink <- "#243442"
    muted <- "#52636E"
    parity <- "#D14D50"
    base_theme <- theme_bw(base_family = font, base_size = 8) + theme(
      text = element_text(colour = ink), axis.text = element_text(colour = ink),
      panel.border = element_rect(colour = "#9EA9AD", linewidth = .37),
      panel.grid.major = element_line(colour = "#E8EBED", linewidth = .26),
      panel.grid.minor = element_line(colour = "#F3F4F5", linewidth = .16),
      axis.ticks = element_line(colour = "#8A9297", linewidth = .25),
      axis.title.y = element_text(size = 7.2, margin = margin(r = 2)),
      axis.title.x = element_blank(), legend.position = "bottom", legend.title = element_blank(),
      legend.margin = margin(1, 0, 0, 0), legend.box.spacing = unit(.6, "pt"),
      legend.key.width = unit(9, "pt"), legend.key.height = unit(9, "pt"),
      legend.text = element_text(size = 6.7), plot.title.position = "plot",
      plot.margin = margin(2, 5, 2, 5))

    point_data <- list()
    record_points <- function(d, panel, p, layer, log_scale = FALSE) {
      dots <- ggplot_build(p)$data[[layer]]
      plotted <- if (log_scale) 10^dots$y else dots$y
      stopifnot(nrow(dots) == nrow(d), !anyNA(plotted),
                isTRUE(all.equal(sort(as.numeric(plotted)), sort(d$ratio_FM), tolerance = 1e-12)))

      plotted_x <- as.numeric(dots$x)
      colours <- toupper(as.character(dots$fill))
      expected <- order(d$country_order, toupper(d$color), d$ratio_FM)
      actual <- order(round(plotted_x), colours, plotted)
      stopifnot(all(round(plotted_x[actual]) == d$country_order[expected]),
                all(colours[actual] == toupper(d$color[expected])),
                isTRUE(all.equal(plotted[actual], d$ratio_FM[expected], tolerance = 1e-12)))
      data.frame(panel = panel, risk = d$risk, location = d$location, cause = d$cause,
                 selection_direction = ifelse(d$selection_side == "Men higher", "Male", "Female"),
                 country_order = d$country_order,
                 diet_order = if (panel == "D") d$diet_order else NA_integer_, ratio_FM = d$ratio_FM)
    }

    top <- vector("list", 3)
    for (i in seq_along(stems)) {
      d <- selected$top[[i]]
      p <- cached[[stems[i]]]
      d$risk <- factor(d$risk, levels = levels(p$data$risk))
      d$location <- factor(d$location, levels = as.character(unique(d$location)))
      p$data <- d

      is_point <- vapply(p$layers, function(l) inherits(l$geom, "GeomPoint"), logical(1))
      point_layer <- which(is_point)
      stopifnot(length(point_layer) == 1)
      p$layers[[point_layer]]$aes_params$size <- 2.65
      p$layers[[point_layer]]$aes_params$stroke <- .38
      p$layers[[point_layer]]$position <- position_dodge(width = .72)
      if (i != 2) {
        y_scale <- p$scales$get_scales("y")
        y_scale$limits <- c(0, max(1, d$ratio_FM) * 1.12)
      }
      p <- p + geom_vline(xintercept = 3.5, colour = "#AAB2B6", linewidth = .35) +
        labs(title = titles[i], subtitle = "Selection: men higher (left 3)  |  women higher (right 3)",
             y = "Female / male CFI", caption = NULL) + base_theme +
        theme(plot.title = element_text(size = 10.5, face = "bold", margin = margin(b = 2)),
              plot.subtitle = element_text(size = 6.7, colour = muted, margin = margin(b = 3)),
              axis.text.y = element_text(size = 7.1),
              axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5, size = 7.2, face = "bold")) +
        guides(fill = guide_legend(ncol = 2, byrow = TRUE, override.aes = list(size = 2.6)))
      point_data[[i]] <- record_points(d, LETTERS[i], p, point_layer, log_scale = i == 2)
      top[[i]] <- p
    }

    diet_plots <- list()
    for (side in c("Men higher", "Women higher")) {
      for (column in seq_len(5)) {
        d <- subset(selected$diet, selection_side == side & diet_order == column)
        d <- d[order(d$country_order), ]
        diet_title <- if (d$risk[1] == "Diet high in sugar-sweetened beverages") {
          "High sugar-sweetened beverage intake"
        } else d$label[1]
        span <- diff(range(c(1, d$ratio_FM)))
        y_limits <- c(max(0, min(1, d$ratio_FM) - .14 * span), max(1, d$ratio_FM) + .22 * span)
        p <- ggplot(d, aes(country_order, ratio_FM)) +
          geom_hline(yintercept = 1, colour = parity, linetype = "dashed", linewidth = .62) +
          geom_point(shape = 21, fill = d$color[1], colour = "#263238", size = 2.2, stroke = .38) +
          geom_text(aes(label = sprintf("%.2f", ratio_FM)), vjust = -1.0,
                    family = font, size = 2.34, colour = ink) +
          scale_x_continuous(breaks = d$country_order, labels = d$location,
                             limits = c(.45, 6.55), expand = expansion(mult = 0)) +
          scale_y_continuous(limits = y_limits, breaks = scales::breaks_pretty(n = 4),
                             expand = expansion(mult = 0)) +
          labs(title = diet_title, y = if (column == 1) "Female / male CFI" else NULL) +
          base_theme + theme(plot.title = element_text(size = 7.9, face = "bold", margin = margin(b = 3)),
                             axis.text.y = element_text(size = 6.5),
                             axis.text.x = element_text(angle = 55, hjust = 1, vjust = 1, size = 6.5),
                             plot.margin = margin(1, 4, 1, 4))
        point_data[[length(point_data) + 1L]] <- record_points(d, "D", p, 2L)
        diet_plots[[length(diet_plots) + 1L]] <- p
      }
    }

    table_dir <- file.path(root, "tables")
    manifest <- do.call(rbind, point_data)
    write.csv(manifest, file.path(table_dir, "figure4_bidirectional_points.csv"), row.names = FALSE)
    write.csv(selected$countries, file.path(table_dir, "figure4_bidirectional_countries.csv"), row.names = FALSE)
    write.csv(selected$diet_ranking, file.path(table_dir, "figure4_bidirectional_diet_ranking.csv"), row.names = FALSE)
    dest <- file.path(root, "figures/combined/Figure4_bidirectional_2023.pdf")
    draw_figure <- function() {
      pushViewport(viewport(width = unit(833, "pt"), layout = grid.layout(
        8, 1, heights = unit(c(25, 295, 16, 12, 140, 12, 141, 376), "bigpts"))))
      draw_row <- function(grob, row) {
        pushViewport(viewport(layout.pos.row = row))
        grid.draw(grob)
        popViewport()
      }
      heading <- function(label, size, colour = ink) textGrob(label, x = unit(4, "pt"), just = "left",
        gp = gpar(fontfamily = font, fontsize = size, fontface = "bold", col = colour))
      subtype <- cached[["Figure6_paired_SBP_and_normalisation"]]
      subtype_theme <- base_theme + theme(axis.title.x = element_text(size = 7.2, margin = margin(t = 4)))
      e <- subtype[[1]] + subtype_theme +
        labs(title = "E  High SBP across stroke subtypes", caption = NULL)
      f <- subtype[[2]] + subtype_theme +
        labs(title = "F  Prevalence normalisation", caption = NULL)
      draw_row(heading("Risk-attributable CFI: sex differences across Asian locations", 15), 1)
      draw_row(patchworkGrob(wrap_plots(top, nrow = 1)), 2)
      draw_row(heading("D  Dietary risks", 10.5), 3)
      draw_row(heading("Men higher  |  Top 5 risks by median male / female ratio in the six selected locations", 7.8, muted), 4)
      draw_row(patchworkGrob(wrap_plots(diet_plots[1:5], nrow = 1)), 5)
      draw_row(heading("Women higher  |  Top 5 risks by median female / male ratio in the six selected locations", 7.8, muted), 6)
      draw_row(patchworkGrob(wrap_plots(diet_plots[6:10], nrow = 1)), 7)
      draw_row(patchworkGrob(e + f), 8)
      popViewport()
    }
    cairo_pdf(dest, width = 842/72, height = 1017/72, family = font)
    tryCatch(draw_figure(), finally = dev.off())
    ragg::agg_png(sub("\\.pdf$", ".png", dest), width = 842/72, height = 1017/72,
                  units = "in", res = 300, background = "white")
    tryCatch(draw_figure(), finally = dev.off())
  }

  draw_bidirectional_figure(cfi_dir)
})
