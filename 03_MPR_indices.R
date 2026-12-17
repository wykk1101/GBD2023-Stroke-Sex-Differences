suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(grid)
})

main_file <- "data/main_asia27.csv"
index_file <- "data/indices_by_location_year.csv"
mpr_dir <- "output/MPR_indices"
dir.create(file.path(mpr_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(mpr_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(mpr_dir, "data/processed"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(mpr_dir, "figure_panels"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(mpr_dir, "paper_figure"), recursive = TRUE, showWarnings = FALSE)

mpr_analysis <- local({
  OUT <- mpr_dir

  save_csv <- function(x, name, folder = "tables") write_excel_csv(x, file.path(OUT, folder, name), na = "")
  main <- read_csv(main_file, show_col_types = FALSE)
  idx <- read_csv(index_file, show_col_types = FALSE)
  mapping <- distinct(idx, location, iso3, region)
  index_coverage <- idx |>
    filter(year %in% c(2013, 2023)) |>
    arrange(match(location, unique(main$location))) |>
    pivot_longer(c(GDP_PPP, GII, HDI, Health_PPP, OOP, UHC),
                 names_to = "indicator", values_to = "value") |>
    group_by(indicator, year) |>
    summarise(n_available = sum(!is.na(value)),
              missing_locations = paste(location[is.na(value)], collapse = "; "),
              .groups = "drop")
  save_csv(index_coverage, "indices_coverage.csv")
  keys <- c("location", "sex", "cause", "year", "measure")
  stopifnot(nrow(main) == 864, n_distinct(main$location) == 27,
            !anyDuplicated(main[keys]), all(main$val > 0),
            all(main$age == "Age-standardized"), all(main$metric == "Rate"),
            all(is.finite(main$val)), all(main$lower <= main$val), all(main$upper >= main$val))
  stopifnot(setequal(main$location, idx$location))
  rates <- main %>%
    select(location, sex, cause, year, measure, val, lower, upper) %>%
    pivot_wider(names_from = measure, values_from = c(val, lower, upper)) %>%
    rename(ASMR = val_Deaths, ASPR = val_Prevalence) %>%
    mutate(MPR = ASMR / ASPR, MPR100 = 100 * MPR, logMPR = log(MPR)) %>%
    left_join(idx, by = c("location", "year")) %>%
    mutate(logGDP = log10(GDP_PPP), logHealth = log10(Health_PPP))
  stopifnot(nrow(rates) == 432, all(!is.na(rates$iso3)))
  gaps <- rates %>% select(location, iso3, region, cause, year, sex, MPR, ASMR, ASPR) %>%
    pivot_wider(names_from = sex, values_from = c(MPR, ASMR, ASPR)) %>%
    mutate(FM_MPR = MPR_Female / MPR_Male, logFM = log(FM_MPR),
           FM_ASMR = ASMR_Female / ASMR_Male, FM_ASPR = ASPR_Female / ASPR_Male) %>%
    left_join(idx %>% select(-region), by = c("location", "iso3", "year")) %>%
    mutate(logGDP = log10(GDP_PPP), logHealth = log10(Health_PPP))
  save_csv(rates, "rates_MPR_indices.csv", "data/processed")
  save_csv(gaps, "sex_ratios_indices.csv", "data/processed")

  preds <- c("HDI", "GII", "UHC", "logGDP", "logHealth", "OOP")
  causes <- c("Stroke", "Ischemic stroke", "Intracerebral hemorrhage", "Subarachnoid hemorrhage")
  outcomes <- c("Female MPR", "Male MPR", "log(F/M)")
  predictor_labels <- c(HDI = "HDI", GII = "Gender inequality", UHC = "UHC coverage",
                        logGDP = "GDP per capita (log10 PPP)", logHealth = "Health spending (log10 PPP)",
                        OOP = "Out-of-pocket share")

  cor_stats <- function(x, y, loc) {
    ok <- is.finite(x) & is.finite(y)
    x <- x[ok]; y <- y[ok]; loc <- loc[ok]
    n <- length(x)
    if (n < 5 || sd(x) == 0 || sd(y) == 0) return(tibble(n = n, r = NA_real_, p = NA_real_))
    p <- cor.test(x, y, method = "pearson")
    s <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
    loo <- vapply(seq_len(n), function(i) cor(x[-i], y[-i]), numeric(1))
    influence <- which.max(abs(loo - unname(p$estimate)))
    tibble(n = n, r = unname(p$estimate), ci_low = p$conf.int[1], ci_high = p$conf.int[2],
           p = p$p.value, rho = unname(s$estimate), p_spearman = s$p.value,
           loo_min = min(loo), loo_max = max(loo), most_influential = loc[influence],
           r_without_influential = loo[influence],
           p_without_influential = cor.test(x[-influence],y[-influence])$p.value,
           included_locations = paste(sort(loc), collapse = "; "),
           excluded_locations = paste(sort(setdiff(mapping$location, loc)), collapse = "; "))
  }
  primary <- list()
  log_sens <- list()
  for (yr in c(2013, 2023)) for (ca in causes) for (out in outcomes) for (pr in preds) {
    if (out == "log(F/M)") {
      dd <- filter(gaps, year == yr, cause == ca); yy <- dd$logFM
    } else {
      sx <- if (out == "Female MPR") "Female" else "Male"
      dd <- filter(rates, year == yr, cause == ca, sex == sx); yy <- dd$MPR100
    }
    primary[[length(primary) + 1]] <- bind_cols(tibble(year = yr, cause = ca, outcome = out, predictor = pr),
                                              cor_stats(dd[[pr]], yy, dd$location))
    if (out != "log(F/M)") {
      log_sens[[length(log_sens) + 1]] <- bind_cols(tibble(year = yr, cause = ca, outcome = out, predictor = pr),
                                                 cor_stats(dd[[pr]], log(yy), dd$location))
    }
  }
  cors <- bind_rows(primary) %>%
    mutate(family = if_else(cause == "Stroke", "All-stroke: 18 tests", "Subtypes: 54 tests")) %>%
    group_by(year, family) %>% mutate(q_BH = p.adjust(p, "BH"), q_spearman_BH = p.adjust(p_spearman, "BH")) %>% ungroup()
  save_csv(cors, "Table1_all_correlations.csv")
  save_csv(filter(cors, year == 2023, cause == "Stroke"), "Table1_primary_2023.csv")
  save_csv(bind_rows(log_sens), "TableS1_logMPR_sensitivity.csv")
  common_locations <- idx %>% filter(year == 2023) %>% filter(if_all(all_of(c("HDI","GII","UHC","GDP_PPP","Health_PPP","OOP")), ~is.finite(.x))) %>% pull(location)
  common <- list()
  for (ca in causes) for (out in outcomes) for (pr in preds) {
    if (out == "log(F/M)") {
      dd <- filter(gaps, year == 2023, cause == ca, location %in% common_locations); yy <- dd$logFM
    } else {
      sx <- if (out == "Female MPR") "Female" else "Male"
      dd <- filter(rates, year == 2023, cause == ca, sex == sx, location %in% common_locations); yy <- dd$MPR100
    }
    common[[length(common)+1]] <- bind_cols(tibble(cause = ca, outcome = out, predictor = pr),
                                          cor_stats(dd[[pr]], yy, dd$location))
  }
  save_csv(bind_rows(common), "TableS2_common_sample.csv")

  components <- list()
  for (ca in causes) for (sx in c("Female", "Male")) for (measure in c("ASMR", "ASPR")) for (pr in preds) {
    dd <- filter(rates, year == 2023, cause == ca, sex == sx)
    components[[length(components)+1]] <- bind_cols(tibble(cause = ca, sex = sx, measure = measure, predictor = pr),
                                                 cor_stats(dd[[pr]], dd[[measure]], dd$location))
  }
  components <- bind_rows(components) %>% group_by(total_stroke = cause == "Stroke") %>%
    mutate(q_BH = p.adjust(p, "BH")) %>% ungroup()
  save_csv(components, "Table2_mortality_prevalence_components.csv")

  hc3_model <- function(dd, formula, main_term, unit, model_name, cause, outcome) {
    fit <- lm(formula, data = dd, na.action = na.omit)
    X <- model.matrix(fit); e <- residuals(fit); h <- hatvalues(fit)
    bread <- solve(crossprod(X))
    V <- bread %*% crossprod(X, X * (e / (1-h))^2) %*% bread
    b <- coef(fit); se <- sqrt(diag(V)); df <- df.residual(fit)
    q <- qt(.975, df)
    xpred <- X[, -1, drop=FALSE]
    vif <- if (ncol(xpred) == 2) 1/(1-cor(xpred[,1], xpred[,2])^2) else NA_real_
    tibble(cause = cause, outcome = outcome, model = model_name,
           term = names(b), beta = as.numeric(b), se_HC3 = se,
           ci_low = as.numeric(b) - q*se, ci_high = as.numeric(b) + q*se,
           p = 2*pt(-abs(b/se), df), n = nobs(fit), residual_df = df,
           model_R2 = summary(fit)$r.squared, VIF_predictors = vif,
           main_term = main_term, effect_unit = unit,
           percent_difference = 100*expm1(b),
           percent_ci_low = 100*expm1(b-q*se), percent_ci_high = 100*expm1(b+q*se))
  }
  models <- list()
  sex_slopes <- list()
  for (ca in causes) {
    for (sx in c("Female","Male")) {
      dd <- filter(rates, cause == ca, year == 2023) %>% filter(sex == sx) %>% mutate(UHC10 = UHC/10)
      models[[length(models)+1]] <- hc3_model(dd, logMPR ~ UHC10 + logGDP, "UHC10", "per 10 UHC points",
                                            "UHC adjusted for log10 GDP", ca, paste(sx, "logMPR"))
    }
    dd <- filter(gaps, cause == ca, year == 2023) %>% mutate(GII01 = GII/.1)
    models[[length(models)+1]] <- hc3_model(dd, logFM ~ GII01 + logGDP, "GII01", "per 0.1 GII",
                                          "GII adjusted for log10 GDP", ca, "log(F/M)")
    for (pr in preds) {
      dd <- filter(gaps, cause == ca, year == 2023)
      dd$x <- dd[[pr]]
      ss <- hc3_model(dd, logFM ~ x, "x", paste("per unit", pr),
                     "Paired sex slope difference on logMPR scale", ca, "log(F/M)")
      sex_slopes[[length(sex_slopes)+1]] <- ss %>% filter(term == "x") %>% mutate(predictor = pr)
    }
  }
  models <- bind_rows(models)
  qmodels <- models %>% filter(term == main_term) %>% mutate(q_BH = p.adjust(p, "BH")) %>%
    select(cause, outcome, model, term, q_BH)
  models <- left_join(models, qmodels, by = c("cause","outcome","model","term"))
  save_csv(models, "Table3_adjusted_models_HC3.csv")
  sex_slopes <- bind_rows(sex_slopes) %>% mutate(q_BH = p.adjust(p, "BH"))
  save_csv(sex_slopes, "TableS3_paired_sex_slope_differences_HC3.csv")

  change <- rates %>% select(location, iso3, region, sex, cause, year, MPR, ASMR, ASPR, HDI, GII, UHC) %>%
    pivot_wider(names_from = year, values_from = c(MPR, ASMR, ASPR, HDI, GII, UHC)) %>%
    mutate(delta_logMPR = log(MPR_2023/MPR_2013), MPR_pct_change = 100*expm1(delta_logMPR),
           delta_logASMR = log(ASMR_2023/ASMR_2013), delta_logASPR = log(ASPR_2023/ASPR_2013),
           delta_HDI = HDI_2023-HDI_2013, delta_UHC = UHC_2023-UHC_2013)
  stopifnot(max(abs(change$delta_logMPR-(change$delta_logASMR-change$delta_logASPR))) < 1e-12)
  gap_change <- gaps %>% select(location, iso3, region, cause, year, logFM, FM_MPR, GII) %>%
    pivot_wider(names_from = year, values_from = c(logFM, FM_MPR, GII)) %>%
    mutate(delta_logFM = logFM_2023-logFM_2013, delta_GII = GII_2023-GII_2013)
  save_csv(change, "Table4_endpoint_changes.csv")
  save_csv(gap_change, "Table4_gender_gap_changes.csv")
  change_cors <- list()
  for (ca in causes) {
    for (sx in c("Female","Male")) for (pr in c("delta_HDI", "delta_UHC")) {
      dd <- filter(change, cause == ca, sex == sx)
      change_cors[[length(change_cors)+1]] <- bind_cols(tibble(cause = ca, outcome = paste(sx,"change logMPR"), predictor = pr),
                                                     cor_stats(dd[[pr]], dd$delta_logMPR, dd$location))
    }
    dd <- filter(gap_change, cause == ca)
    change_cors[[length(change_cors)+1]] <- bind_cols(tibble(cause = ca, outcome = "Change log(F/M)", predictor = "delta_GII"),
                                                   cor_stats(dd$delta_GII, dd$delta_logFM, dd$location))
  }
  change_cors <- bind_rows(change_cors) %>% mutate(q_BH = p.adjust(p, "BH"))
  save_csv(change_cors, "Table4_change_correlations.csv")
  desc <- rates %>% group_by(year, cause, sex) %>% summarise(n=n(), median_MPR100=median(MPR100),
                                                           q25=quantile(MPR100,.25),q75=quantile(MPR100,.75), .groups="drop")
  gap_desc <- gaps %>% group_by(year,cause) %>% summarise(n=n(), female_higher=sum(FM_MPR>1),
                                                        median_FM=median(FM_MPR),min_FM=min(FM_MPR),max_FM=max(FM_MPR),.groups="drop")
  save_csv(desc, "Table5_descriptive_MPR.csv")
  save_csv(gap_desc, "Table5_descriptive_sex_gap.csv")
  index_cor <- expand.grid(predictor1=preds, predictor2=preds) %>%
    rowwise() %>% mutate(n=sum(complete.cases(idx[idx$year==2023,c(predictor1 %>% sub("logGDP","GDP_PPP",.) %>% sub("logHealth","Health_PPP",.),
                                                                                 predictor2 %>% sub("logGDP","GDP_PPP",.) %>% sub("logHealth","Health_PPP",.))]))) %>% ungroup()
  id23 <- idx %>% filter(year==2023) %>% mutate(logGDP=log10(GDP_PPP),logHealth=log10(Health_PPP))
  index_cor$r <- mapply(function(a,b) cor(id23[[a]],id23[[b]],use="pairwise.complete.obs"),index_cor$predictor1,index_cor$predictor2)
  save_csv(index_cor, "TableS4_predictor_correlations.csv")
  list(rates=rates,gaps=gaps,cors=cors,components=components,models=models,change=change,gap_change=gap_change,
               change_cors=change_cors,common=bind_rows(common),log_sensitivity=bind_rows(log_sens),index_cor=index_cor,
               desc=desc,gap_desc=gap_desc,mapping=mapping,preds=preds,causes=causes,predictor_labels=predictor_labels)
})

local({
  OUT <- mpr_dir

  invisible(list2env(mpr_analysis, environment()))
  INK <- "#203247"; MUTED <- "#617183"; GRID <- "#E8EDF2"
  sexcols <- c(Female="#B44769",Male="#257A9B")
  regcols <- c("East Asia"="#356CA5","Southeast Asia"="#17867B","South Asia"="#C18D29",
               "Central Asia"="#8566A3","West Asia"="#BD6360")
  pred_short <- c(HDI="HDI",GII="GII",UHC="UHC",logGDP="GDP (log10)",logHealth="Health spend (log10)",OOP="OOP share")
  cause_short <- c(Stroke="All stroke","Ischemic stroke"="Ischemic stroke",
                   "Intracerebral hemorrhage"="Intracerebral hemorrhage",
                   "Subarachnoid hemorrhage"="Subarachnoid hemorrhage")
  previous_theme <- theme_set(theme_minimal(base_size=11,base_family="Arial") +
              theme(text=element_text(colour=INK),
                    panel.grid.minor=element_blank(),panel.grid.major=element_line(colour=GRID,linewidth=.28),
                    axis.title=element_text(size=10.5,colour=INK),
                    axis.text=element_text(size=9,colour=MUTED),
                    plot.title=element_text(size=12.5,face="bold",colour=INK,margin=margin(b=5)),
                    plot.subtitle=element_text(size=9.5,colour=MUTED,margin=margin(b=9),lineheight=1.2),
                    plot.caption=element_text(size=8.5,colour=MUTED,hjust=0,lineheight=1.25,margin=margin(t=12)),
                    strip.text=element_text(size=10,face="bold"),
                    legend.position="bottom",legend.title=element_blank(),
                    legend.text=element_text(size=9),legend.key.width=unit(1.1,"cm"),
                    plot.margin=margin(12,15,10,12)))
  fmtp <- function(p) ifelse(p<.001,"<0.001",sprintf("%.3f",p))
  save_fig <- function(p,name,w,h,main=FALSE) {
    p <- p & theme(plot.background=element_rect(fill="white",colour=NA))
    stem <- file.path(OUT,"figures",name)
    ggsave(paste0(stem,".pdf"),p,width=w,height=h,device=cairo_pdf,bg="white")
    ggsave(paste0(stem,".svg"),p,width=w,height=h,device=svglite::svglite,bg="white")
    ggsave(paste0(stem,".png"),p,width=w,height=h,dpi=300,device=ragg::agg_png,bg="white")
    if (main) ggsave(paste0(stem,".tiff"),p,width=w,height=h,dpi=600,device=ragg::agg_tiff,compression="lzw",bg="white")
  }
  anno <- function(title,sub,caption) plot_annotation(title=title,subtitle=sub,caption=caption,
      theme=theme(plot.title=element_text(size=21,face="bold",colour=INK),
                  plot.subtitle=element_text(size=11,colour=MUTED,margin=margin(b=12)),
                  plot.caption=element_text(size=8.5,colour=MUTED,hjust=0),
                  plot.margin=margin(16,18,12,18)))
  regscale <- function() scale_colour_manual(values=regcols,breaks=names(regcols),drop=FALSE)

  scatter <- function(sex, predictor, panel) {
    dd <- rates %>% filter(year==2023,cause=="Stroke",.data$sex==.env$sex,
                          is.finite(.data[[predictor]])) %>% mutate(x=.data[[predictor]])
    st <- cors %>% filter(year==2023,cause=="Stroke",outcome==paste(sex,"MPR"),.data$predictor==.env$predictor)
    dd$cook <- cooks.distance(lm(MPR100~x,dd))
    lbl <- dd %>% slice_max(cook,n=3)
    ggplot(dd,aes(x,MPR100))+
      geom_smooth(method="lm",formula=y~x,colour=sexcols[sex],fill=sexcols[sex],alpha=.10,linewidth=.8)+
      geom_point(aes(colour=region),size=2.9,alpha=.93)+
      geom_text_repel(data=lbl,aes(label=location),size=3.1,colour=INK,seed=20,box.padding=.4,
                      min.segment.length=0,segment.color="#A9B4BF",max.overlaps=Inf,show.legend=FALSE)+
      regscale()+scale_x_continuous(expand=expansion(mult=c(.07,.12)))+
      scale_y_continuous(breaks=seq(0,30,10),expand=expansion(mult=c(.02,.02)))+
      coord_cartesian(ylim=c(0,30))+
      labs(title=panel,
           subtitle=sprintf("n = %d   r = %.2f [%.2f, %.2f]   P %s%s   q %s%s",
                            st$n,st$r,st$ci_low,st$ci_high,
                            ifelse(st$p<.001,"","= "),fmtp(st$p),
                            ifelse(st$q_BH<.001,"","= "),fmtp(st$q_BH)),
           x=if(predictor=="HDI")"Human Development Index" else "UHC service coverage index (0–100)",
           y="MPR (ratio × 100)")+
      theme(legend.position="bottom")
  }
  p1 <- (scatter("Female","HDI","A  Women: human development") | scatter("Male","HDI","B  Men: human development")) /
        (scatter("Female","UHC","C  Women: service coverage") | scatter("Male","UHC","D  Men: service coverage"))
  p1 <- p1 + plot_layout(guides="collect")+
    anno("Development, service coverage and stroke MPR",
         "2023 country comparisons. Points show Asian locations; colour identifies the study's geographic groups.",
         "MPR = age-standardized mortality rate / age-standardized prevalence rate; scaling by 100 is not a case-fatality probability.\nPearson r with 95% CI; q: BH adjustment across 18 all-stroke tests. Bands: 95% CI for fitted means. Three highest Cook's-distance locations are labelled per panel.\nHDI: n = 25 (Taiwan and North Korea missing); UHC: n = 26 (Taiwan missing). Sources: supplied stroke data, UNDP HDR 2025 and WHO / World Bank (2025 UHC definition).")
  save_fig(p1,"Figure1_development_service_gradients",13.8,10.5,TRUE)

  ord <- gaps %>% filter(year==2023,cause=="Stroke") %>% arrange(FM_MPR) %>% pull(location)
  dumb <- rates %>% filter(year==2023,cause=="Stroke") %>% mutate(location=factor(location,levels=ord))
  line <- dumb %>% select(location,sex,MPR100) %>% pivot_wider(names_from=sex,values_from=MPR100)
  a <- ggplot(dumb,aes(MPR100,location))+
    geom_segment(data=line,aes(x=Male,xend=Female,y=location,yend=location),inherit.aes=FALSE,colour="#C4CDD5",linewidth=.8)+
    geom_point(aes(colour=sex,shape=sex),size=2.8)+
    scale_colour_manual(values=sexcols,labels=c(Female="Women",Male="Men"))+
    scale_shape_manual(values=c(Female=16,Male=17),labels=c(Female="Women",Male="Men"))+
    labs(title="A  Paired MPR",subtitle="27 locations; ordered by female / male MPR",x="MPR (ratio × 100)",y=NULL)+
    theme(panel.grid.major.y=element_line(colour="#F0F3F6"),axis.text.y=element_text(size=9))
  heat <- gaps %>% filter(year==2023) %>%
    mutate(location=factor(location,levels=ord),cause=factor(cause,levels=causes),log2FM=log2(FM_MPR))
  lims <- max(abs(heat$log2FM))
  b <- ggplot(heat,aes(cause,location,fill=log2FM))+
    geom_tile(colour="white",linewidth=.9,width=.98,height=.96)+
    geom_text(aes(label=sprintf("%.2f",FM_MPR),colour=abs(log2FM)>.9),size=2.9,show.legend=FALSE)+
    scale_colour_manual(values=c("FALSE"=INK,"TRUE"="white"))+
    scale_fill_gradient2(low="#278A91",mid="#F6F6F3",high="#BD5476",midpoint=0,limits=c(-lims,lims),
                         breaks=log2(c(.5,1,2)),labels=c("0.5","1","2"),
                         name="Female / male")+
    guides(fill=guide_colorbar(barwidth=unit(1.8,"inches"),barheight=unit(.12,"inches"),title.position="top"))+
    scale_x_discrete(labels=c("All\nstroke","IS","ICH","SAH"),position="top")+
    labs(title="B  Sex ratios across subtypes",subtitle="Numbers: female / male MPR",x=NULL,y=NULL)+
    theme(axis.text.y=element_blank(),axis.ticks=element_blank(),panel.grid=element_blank(),
          legend.key.width=unit(.6,"cm"),legend.title=element_text(size=8),
          axis.text.x=element_text(size=9,face="bold"))
  gap_scatter <- function(pr,title) {
    dd <- gaps %>% filter(year==2023,cause=="Stroke",is.finite(.data[[pr]])) %>% mutate(x=.data[[pr]])
    st <- cors %>% filter(year==2023,cause=="Stroke",outcome=="log(F/M)",predictor==pr)
    dd$cook <- cooks.distance(lm(logFM~x,dd))
    ggplot(dd,aes(x,logFM))+
      geom_hline(yintercept=0,linetype="dashed",colour="#AEB9C3",linewidth=.5)+
      geom_smooth(method="lm",formula=y~x,colour=INK,fill="#CBD6DF",alpha=.35,linewidth=.7)+
      geom_point(aes(colour=region),size=2.7)+
      geom_text_repel(data=slice_max(dd,cook,n=2),aes(label=location),colour=INK,size=3,seed=22,show.legend=FALSE)+
      regscale()+scale_y_continuous(breaks=log(c(.5,.75,1,1.5,2)),labels=c("0.5","0.75","1","1.5","2"),
                                   expand=expansion(mult=.15))+
      labs(title=title,subtitle=sprintf("n = %d   r = %.2f   P = %s   q = %s\nSpearman ρ = %.2f, P = %s",
                                       st$n,st$r,fmtp(st$p),fmtp(st$q_BH),st$rho,fmtp(st$p_spearman)),
           x=if(pr=="GII")"Gender Inequality Index (higher = worse)" else "UHC service coverage index",
           y="Female / male MPR (log scale)")+
      theme(legend.position="none",plot.subtitle=element_text(size=9))
  }
  c <- gap_scatter("GII","C  Gender inequality and the MPR gap")
  d <- gap_scatter("UHC","D  Service coverage and the MPR gap")
  p2 <- (a | b | (c/d)) + plot_layout(widths=c(1.13,1,1.25))+
    anno("Sex differences depend on location and stroke subtype",
         "2023. Ratios above 1 indicate higher female MPR. The ratio is a comparison of population rates.",
         "IS: ischemic stroke; ICH: intracerebral hemorrhage; SAH: subarachnoid hemorrhage. Heatmap colour uses log2(female / male MPR).\nPanels C–D analyse log(female / male MPR) directly; r and P refer to that scale. Bands: 95% CI for fitted means; q: BH across 18 all-stroke tests.\nGII and UHC gap associations are less stable under rank correlation and influential-location checks. No patient-level or causal inference.")
  save_fig(p2,"Figure2_sex_gap_country_subtypes",16.5,11.5,TRUE)

  atlas <- cors %>% filter(year==2023) %>%
    mutate(cause=factor(cause,levels=causes,labels=c("All stroke","Ischemic stroke","Intracerebral\nhemorrhage","Subarachnoid\nhemorrhage")),
           predictor=factor(predictor,levels=rev(preds)),
           outcome=factor(outcome,levels=c("Female MPR","Male MPR","log(F/M)"),labels=c("Women","Men","Sex gap")),
           lab=sprintf("%.2f%s",r,ifelse(q_BH<.05,"*","")))
  top <- ggplot(atlas,aes(outcome,predictor,fill=r))+
    geom_tile(colour="white",linewidth=1.2,width=.98,height=.96)+
    geom_text(aes(label=lab,colour=abs(r)>.6),size=3.3,show.legend=FALSE)+
    scale_colour_manual(values=c("FALSE"=INK,"TRUE"="white"))+
    scale_fill_gradient2(low="#177F87",mid="#F8F8F5",high="#B74369",limits=c(-1,1),name="Pearson r")+
    scale_y_discrete(labels=pred_short)+facet_grid(~cause)+
    labs(title="A  Association atlas",subtitle="Six indices, four stroke types and three sex comparisons",x=NULL,y=NULL)+
    theme(panel.grid=element_blank(),strip.text=element_text(size=11),panel.spacing.x=unit(.8,"lines"),
          axis.text.x=element_text(face="bold",size=10),legend.title=element_text(size=9))
  forest <- function(out,title,col) {
    dd <- cors %>% filter(year==2023,cause=="Stroke",outcome==out) %>%
      mutate(predictor=factor(predictor,levels=rev(preds)))
    ggplot(dd,aes(r,predictor))+
      geom_vline(xintercept=0,colour="#A8B4BF",linetype="dashed",linewidth=.5)+
      geom_segment(aes(x=loo_min,xend=loo_max,y=predictor,yend=predictor),colour="#D5DDE4",linewidth=5)+
      geom_errorbar(aes(xmin=ci_low,xmax=ci_high),orientation="y",width=.15,linewidth=.7,colour=col)+
      geom_point(aes(shape="Pearson"),colour=col,size=2.8)+
      geom_point(aes(x=rho,shape="Spearman"),fill="white",colour=INK,size=2.8,stroke=.8)+
      scale_shape_manual(values=c(Pearson=16,Spearman=23))+
      guides(shape=guide_legend(override.aes=list(colour=INK)))+
      scale_x_continuous(limits=c(-1,1),breaks=c(-1,-.5,0,.5,1))+
      scale_y_discrete(labels=pred_short)+
      labs(title=title,subtitle="CI, rank correlation and leave-one-out range",x="Correlation coefficient",y=NULL)+
      theme(panel.grid.major.y=element_blank(),plot.subtitle=element_text(size=8.5),axis.text.y=element_text(size=9))
  }
  bottom <- (forest("Female MPR","B  Women, all stroke",sexcols["Female"]) |
               forest("Male MPR","C  Men, all stroke",sexcols["Male"]) |
               forest("log(F/M)","D  Sex gap, all stroke","#735D91")) + plot_layout(guides="collect")
  p3 <- (top/bottom)+plot_layout(heights=c(1.1,1))+
    anno("Which associations persist across sex and stroke type?",
         "2023. Primary outcomes use MPR; the sex gap uses log(female / male MPR).",
         "* BH q < 0.05: all-stroke tests (18) and subtype tests (54) form separate families. n = 25 for each index except UHC (n = 26).\nBottom panels: circles = Pearson r; thin lines = Fisher-z 95% CI; diamonds = Spearman ρ; thick pale segments = leave-one-location-out Pearson range.\nGDP and health spending use log10 PPP values. Higher GII and OOP indicate greater gender inequality and a larger self-payment share, respectively.")
  save_fig(p3,"Figure3_association_atlas_robustness",16,11.3,TRUE)

  trajectory <- function(sx,title) {
    dd <- rates %>% filter(cause=="Stroke",sex==sx,is.finite(HDI))
    ww <- change %>% filter(cause=="Stroke",sex==sx,is.finite(HDI_2013),is.finite(HDI_2023))
    labs <- ww %>% arrange(desc(abs(MPR_pct_change))) %>% slice_head(n=3)
    ggplot(dd,aes(HDI,MPR100))+
      geom_segment(data=ww,aes(x=HDI_2013,xend=HDI_2023,y=MPR_2013*100,yend=MPR_2023*100,colour=region),
                   inherit.aes=FALSE,arrow=arrow(length=unit(.075,"inches"),type="closed"),linewidth=.6,alpha=.6)+
      geom_point(aes(colour=region,shape=factor(year)),size=2.4)+
      geom_text_repel(data=labs,aes(x=HDI_2023,y=MPR_2023*100,label=location),inherit.aes=FALSE,size=2.9,seed=31)+
      regscale()+scale_shape_manual(values=c("2013"=1,"2023"=16))+
      scale_y_continuous(breaks=seq(0,30,10))+coord_cartesian(ylim=c(0,30))+
      labs(title=title,subtitle="Arrows join 2013 to 2023 (25 locations)",x="Human Development Index",y="MPR (ratio × 100)")+
      theme(legend.position="none")
  }
  delta_plot <- function(sx,title) {
    dd <- change %>% filter(cause=="Stroke",sex==sx,is.finite(delta_HDI))
    st <- change_cors %>% filter(cause=="Stroke",outcome==paste(sx,"change logMPR"),predictor=="delta_HDI")
    dd$cook <- cooks.distance(lm(delta_logMPR~delta_HDI,dd))
    ggplot(dd,aes(delta_HDI,delta_logMPR))+
      geom_hline(yintercept=0,linetype="dashed",colour="#ADB9C4")+
      geom_smooth(method="lm",formula=y~x,colour=sexcols[sx],fill=sexcols[sx],alpha=.1,linewidth=.7)+
      geom_point(aes(colour=region),size=2.6)+
      geom_text_repel(data=slice_max(dd,cook,n=2),aes(label=location),size=2.9,seed=29)+regscale()+
      scale_y_continuous(breaks=log(c(.4,.6,.8,1)),labels=c("-60%","-40%","-20%","0%"))+
      coord_cartesian(ylim=c(log(.4),.12))+
      labs(title=title,subtitle=sprintf("n = %d   r = %.2f   P = %s   q = %s",st$n,st$r,fmtp(st$p),fmtp(st$q_BH)),
           x="Change in HDI, 2013–2023",y="Change in MPR (log-ratio scale)")+
      theme(legend.position="none")
  }
  gg <- gap_change %>% filter(cause=="Stroke")
  endpoint <- ggplot(gg,aes(FM_MPR_2013,FM_MPR_2023))+
    geom_abline(slope=1,intercept=0,linetype="dashed",colour="#A8B4BF")+
    geom_hline(yintercept=1,colour=GRID)+geom_vline(xintercept=1,colour=GRID)+
    geom_point(aes(colour=region),size=2.6)+
    geom_text_repel(data=gg %>% slice_max(abs(delta_logFM),n=3),aes(label=location),size=2.9,seed=32)+
    regscale()+coord_equal()+labs(title="C  Sex gap at both endpoints",subtitle="27 locations; dashed line = no change",
                                x="Female / male MPR, 2013",y="Female / male MPR, 2023")+
    theme(legend.position="none")
  st <- change_cors %>% filter(cause=="Stroke",predictor=="delta_GII")
  dd <- gg %>% filter(is.finite(delta_GII)); dd$cook <- cooks.distance(lm(delta_logFM~delta_GII,dd))
  gapdelta <- ggplot(dd,aes(delta_GII,delta_logFM))+
    geom_hline(yintercept=0,linetype="dashed",colour="#A8B4BF")+
    geom_vline(xintercept=0,linetype="dashed",colour="#D0D7DE")+
    geom_smooth(method="lm",formula=y~x,colour="#735D91",fill="#735D91",alpha=.12,linewidth=.7)+
    geom_point(aes(colour=region),size=2.6)+
    geom_text_repel(data=slice_max(dd,cook,n=2),aes(label=location),size=2.9,seed=32)+regscale()+
    labs(title="F  Change in gender inequality",subtitle=sprintf("n = %d   r = %.2f   P = %s   q = %s",st$n,st$r,fmtp(st$p),fmtp(st$q_BH)),
         x="Change in GII, 2013–2023",y="Change in log(female / male MPR)")+
    theme(legend.position="none")
  p4 <- ((trajectory("Female","A  Women: paired endpoints") | trajectory("Male","B  Men: paired endpoints") | endpoint) /
         (delta_plot("Female","D  Women: changes in HDI and MPR") | delta_plot("Male","E  Men: changes in HDI and MPR") | gapdelta))+
    anno("Cross-country gradients do not establish change over time",
         "All stroke, 2013 and 2023. Open points = 2013; filled points = 2023 in panels A–B.",
         "Changes are comparisons of two endpoints, not annual trends. Panels D–E use log(MPR2023 / MPR2013); tick labels show the corresponding percent change.\nPanel F uses change in log(female / male MPR). q: BH adjustment across 20 prespecified change tests. Colours match geographic groups in Figure 1.\nChange correlations do not show clear evidence in this sample; no temporal or causal effect is inferred. Missing GII 2013 in Myanmar reduces panel F to 24 locations.")
  save_fig(p4,"Figure4_endpoint_change_comparison",16,10.7,TRUE)

  comp <- components %>% filter(cause=="Stroke") %>% transmute(sex,predictor,metric=measure,r)
  comp <- bind_rows(comp,cors %>% filter(year==2023,cause=="Stroke",outcome!="log(F/M)") %>%
                      transmute(sex=ifelse(outcome=="Female MPR","Female","Male"),predictor,metric="MPR",r)) %>%
    mutate(sex=factor(sex,levels=c("Female","Male"),labels=c("Women","Men")),
           predictor=factor(predictor,levels=rev(preds)),metric=factor(metric,levels=c("ASMR","ASPR","MPR")))
  compplot <- ggplot(comp,aes(metric,predictor,fill=r))+geom_tile(colour="white",linewidth=1.3)+
    geom_text(aes(label=sprintf("%.2f",r),colour=abs(r)>.6),size=3.5,show.legend=FALSE)+
    scale_colour_manual(values=c("FALSE"=INK,"TRUE"="white"))+
    scale_fill_gradient2(low="#177F87",mid="#F8F8F5",high="#B74369",limits=c(-1,1),name="Pearson r")+
    scale_y_discrete(labels=pred_short)+facet_grid(~sex)+
    labs(title="A  Examine both parts of the MPR",subtitle="All stroke, 2023; cell values are Pearson r",x=NULL,y=NULL)+
    theme(panel.grid=element_blank())
  ic <- index_cor %>% mutate(predictor1=factor(predictor1,levels=preds),predictor2=factor(predictor2,levels=rev(preds)))
  icplot <- ggplot(ic,aes(predictor1,predictor2,fill=r))+geom_tile(colour="white",linewidth=1.3)+
    geom_text(aes(label=sprintf("%.2f",r),colour=abs(r)>.6),size=3.3,show.legend=FALSE)+
    scale_colour_manual(values=c("FALSE"=INK,"TRUE"="white"))+
    scale_fill_gradient2(low="#177F87",mid="#F8F8F5",high="#B74369",limits=c(-1,1),name="Pearson r")+
    scale_y_discrete(labels=pred_short)+scale_x_discrete(labels=c(HDI="HDI",GII="GII",UHC="UHC",logGDP="GDP",logHealth="Health\nspend",OOP="OOP"))+
    labs(title="B  The indices share information",subtitle="2023 complete pairs; n = 25 except UHC with itself (n = 26)",x=NULL,y=NULL)+
    theme(panel.grid=element_blank(),axis.text.x=element_text(size=9))
  ps1 <- (compplot|icplot)+plot_layout(guides="collect")+
    anno("Ratio components and overlap among the predictors",
         "Mortality, prevalence and development indices are related constructs.",
         "ASMR: age-standardized mortality rate; ASPR: age-standardized prevalence rate; MPR = ASMR / ASPR.\nHDI includes life expectancy. Several indices are highly correlated; associations cannot be interpreted as six independent mechanisms.\nGDP and health spending are log10-transformed. Country pairwise-complete observations; see tables for n and inference.")
  save_fig(ps1,"FigureS1_components_predictor_overlap",15.5,7.5)

  mm <- models %>% filter(term==main_term) %>% mutate(cause=factor(cause,levels=rev(causes)))
  ma <- mm %>% filter(outcome!="log(F/M)") %>% mutate(sex=ifelse(outcome=="Female logMPR","Female","Male"))
  pd <- position_dodge(width=.5)
  adjU <- ggplot(ma,aes(beta,cause,colour=sex,shape=sex))+
    geom_vline(xintercept=0,linetype="dashed",colour="#A8B4BF")+
    geom_errorbar(aes(xmin=ci_low,xmax=ci_high),orientation="y",position=pd,width=.18,linewidth=.8)+
    geom_point(position=pd,size=3)+
    scale_colour_manual(values=sexcols,labels=c(Female="Women",Male="Men"))+
    scale_shape_manual(values=c(Female=16,Male=17),labels=c(Female="Women",Male="Men"))+
    scale_y_discrete(labels=cause_short)+
    labs(title="A  UHC association adjusted for income",subtitle="log(MPR) ~ UHC / 10 + log10(GDP per capita)",
         x="Adjusted difference in log(MPR) per 10 UHC points",y=NULL)+
    theme(panel.grid.major.y=element_blank())
  adjG <- ggplot(filter(mm,outcome=="log(F/M)"),aes(beta,cause))+
    geom_vline(xintercept=0,linetype="dashed",colour="#A8B4BF")+
    geom_errorbar(aes(xmin=ci_low,xmax=ci_high),orientation="y",width=.18,linewidth=.8,colour="#735D91")+
    geom_point(size=3,colour="#735D91")+
    scale_y_discrete(labels=cause_short)+
    labs(title="B  GII association with the sex gap",subtitle="log(female / male MPR) ~ GII / 0.1 + log10(GDP per capita)",
         x="Adjusted difference in log(F/M) per 0.1 GII",y=NULL)+
    theme(panel.grid.major.y=element_blank())
  ps2 <- (adjU/adjG)+
    anno("Income adjustment widens uncertainty",
         "2023. Prespecified two-predictor models, n = 25; points and HC3 95% confidence intervals.",
         "Predictors are correlated: VIF = 4.30 for UHC and logGDP; VIF = 5.01 for GII and logGDP. Intervals use a t reference with n – p degrees of freedom.\nThe all-stroke GII coefficient has nominal P = 0.029 but q = 0.226 across 12 main coefficients. UHC coefficients in both sexes include zero.\nThese small ecological models describe adjusted associations and do not identify independent causal effects.")
  save_fig(ps2,"FigureS2_income_adjusted_models",11.8,9.6)

  theme_set(previous_theme)
})

local({
  options(stringsAsFactors = FALSE, scipen = 8)

  analysis_year <- 2023L
  font_family <- "Arial"
  save_png <- TRUE
  combined_width <- 18.6
  combined_height <- 11.6

  output_dir <- file.path(mpr_dir, "figure_panels")

  has_cairo <- isTRUE(capabilities("cairo"))
  if (!has_cairo) {
    font_family <- "sans"
  }

  input_file <- file.path(mpr_dir, "data/processed/rates_MPR_indices.csv")
  rates_input <- read_csv(input_file, show_col_types = FALSE)
  needed_columns <- c("location", "iso3", "region", "year", "sex", "cause", "ASMR", "ASPR",
                      "HDI", "GII", "UHC", "GDP_PPP", "Health_PPP", "OOP")
  if (!all(needed_columns %in% names(rates_input))) {
    stop("Missing columns: ", paste(setdiff(needed_columns, names(rates_input)), collapse = ", "),
         call. = FALSE)
  }
  rates <- rates_input %>%
    filter(year == analysis_year, cause == "Stroke") %>%
    mutate(MPR = ASMR / ASPR, MPR100 = MPR * 100,
           logGDP = log10(GDP_PPP), logHealth = log10(Health_PPP))
  stopifnot(nrow(rates) > 0,
            !anyDuplicated(rates[c("location", "sex")]),
            all(rates$sex %in% c("Female", "Male")),
            all(is.finite(rates$ASMR)), all(is.finite(rates$ASPR)),
            all(rates$ASMR > 0), all(rates$ASPR > 0))
  sex_counts <- rates %>% count(location)
  stopifnot(all(sex_counts$n == 2L))

  index_columns <- c("HDI", "GII", "UHC", "GDP_PPP", "Health_PPP", "OOP", "logGDP", "logHealth")
  index_data <- rates %>%
    select(location, iso3, region, year, all_of(index_columns)) %>% distinct()
  stopifnot(!anyDuplicated(index_data$location))
  gaps <- rates %>%
    select(location, iso3, region, year, sex, MPR) %>%
    pivot_wider(names_from = sex, values_from = MPR, names_prefix = "MPR_") %>%
    mutate(FM_MPR = MPR_Female / MPR_Male,
           logFM = log(FM_MPR)) %>%
    left_join(index_data, by = c("location", "iso3", "region", "year"))
  stopifnot(all(is.finite(gaps$logFM)))

  predictors <- c("HDI", "GII", "UHC", "logGDP", "logHealth", "OOP")
  outcomes <- c("Female MPR", "Male MPR", "log(F/M)")
  cor_stats <- function(x, y) {
    ok <- is.finite(x) & is.finite(y)
    x <- x[ok]
    y <- y[ok]
    if (length(x) < 5 || sd(x) == 0 || sd(y) == 0) {
      stop("A correlation has fewer than 5 complete observations or a constant variable.",
           call. = FALSE)
    }
    pearson <- cor.test(x, y, method = "pearson")
    spearman <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
    tibble(n = length(x), r = unname(pearson$estimate),
           ci_low = pearson$conf.int[1], ci_high = pearson$conf.int[2],
           p = pearson$p.value, rho = unname(spearman$estimate),
           p_spearman = spearman$p.value)
  }
  correlation_rows <- list()
  for (outcome_name in outcomes) {
    if (outcome_name == "log(F/M)") {
      dd <- gaps
      yy <- dd$logFM
    } else {
      sex_name <- if (outcome_name == "Female MPR") "Female" else "Male"
      dd <- rates %>% filter(sex == sex_name)
      yy <- dd$MPR100
    }
    for (predictor_name in predictors) {
      correlation_rows[[length(correlation_rows) + 1L]] <- bind_cols(
        tibble(year = analysis_year, cause = "Stroke", outcome = outcome_name,
               predictor = predictor_name),
        cor_stats(dd[[predictor_name]], yy)
      )
    }
  }
  cors <- bind_rows(correlation_rows) %>%
    mutate(q_BH = p.adjust(p, method = "BH"),
           q_spearman_BH = p.adjust(p_spearman, method = "BH"))
  stopifnot(nrow(cors) == 18L)
  write_excel_csv(cors, file.path(output_dir, "all_stroke_18_correlations.csv"), na = "")

  INK <- "#203247"
  MUTED <- "#617183"
  GRID <- "#E8EDF2"
  sexcols <- c(Female = "#B44769", Male = "#257A9B")
  regcols <- c("East Asia" = "#356CA5", "Southeast Asia" = "#17867B", "South Asia" = "#C18D29",
               "Central Asia" = "#8566A3", "West Asia" = "#BD6360")
  stopifnot(all(rates$region %in% names(regcols)))
  previous_theme <- theme_set(theme_minimal(base_size = 11, base_family = font_family) +
    theme(text = element_text(colour = INK),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = GRID, linewidth = .28),
          axis.title = element_text(size = 10.5, colour = INK),
          axis.text = element_text(size = 9, colour = MUTED),
          plot.title = element_text(size = 12.5, face = "bold", colour = INK, margin = margin(b = 5)),
          plot.subtitle = element_text(size = 9.5, colour = MUTED, margin = margin(b = 9), lineheight = 1.2),
          plot.caption = element_text(size = 8.5, colour = MUTED, hjust = 0, lineheight = 1.25,
                                      margin = margin(t = 12)),
          strip.text = element_text(size = 10, face = "bold"),
          legend.position = "bottom", legend.title = element_blank(),
          legend.text = element_text(size = 9), legend.key.width = grid::unit(1.1, "cm"),
          plot.margin = margin(12, 15, 10, 12)))
  fmtp <- function(p) ifelse(p < .001, "<0.001", sprintf("%.3f", p))
  regscale <- function() scale_colour_manual(values = regcols, breaks = names(regcols), drop = FALSE)
  anno <- function(title, sub, caption) {
    plot_annotation(title = title, subtitle = sub, caption = caption,
      theme = theme(plot.title = element_text(size = 21, face = "bold", colour = INK),
                    plot.subtitle = element_text(size = 11, colour = MUTED, margin = margin(b = 12)),
                    plot.caption = element_text(size = 8.5, colour = MUTED, hjust = 0),
                    plot.margin = margin(16, 18, 12, 18)))
  }
  save_figure <- function(plot, filename, width, height) {
    plot <- plot & theme(plot.background = element_rect(fill = "white", colour = NA))
    pdf_device <- if (has_cairo) grDevices::cairo_pdf else grDevices::pdf
    ggsave(file.path(output_dir, paste0(filename, ".pdf")), plot,
           width = width, height = height, units = "in", device = pdf_device, bg = "white")
    if (save_png) {
      png_device <- ragg::agg_png
      ggsave(file.path(output_dir, paste0(filename, ".png")), plot,
             width = width, height = height, units = "in", dpi = 300,
             device = png_device, bg = "white")
    }
  }

  scatter <- function(sex_name, predictor_name, panel_title) {
    dd <- rates %>%
      filter(sex == sex_name, is.finite(.data[[predictor_name]])) %>%
      mutate(x = .data[[predictor_name]])
    st <- cors %>% filter(outcome == paste(sex_name, "MPR"), predictor == predictor_name)
    stopifnot(nrow(st) == 1L, nrow(dd) == st$n)
    dd$cook <- cooks.distance(lm(MPR100 ~ x, data = dd))
    labels <- dd %>% slice_max(cook, n = 3)
    ggplot(dd, aes(x, MPR100)) +
      geom_smooth(method = "lm", formula = y ~ x, colour = sexcols[sex_name],
                  fill = sexcols[sex_name], alpha = .10, linewidth = .8) +
      geom_point(aes(colour = region), size = 2.9, alpha = .93) +
      geom_text_repel(data = labels, aes(label = location), size = 3.1, colour = INK,
                      seed = 20, box.padding = .4, min.segment.length = 0,
                      segment.color = "#A9B4BF", max.overlaps = Inf, show.legend = FALSE) +
      regscale() +
      scale_x_continuous(expand = expansion(mult = c(.07, .12))) +
      scale_y_continuous(breaks = seq(0, 30, 10), expand = expansion(mult = c(.02, .02))) +
      coord_cartesian(ylim = c(0, 30)) +
      labs(title = panel_title,
           subtitle = sprintf("n = %d   r = %.2f [%.2f, %.2f]   P %s%s   q %s%s",
                              st$n, st$r, st$ci_low, st$ci_high,
                              ifelse(st$p < .001, "", "= "), fmtp(st$p),
                              ifelse(st$q_BH < .001, "", "= "), fmtp(st$q_BH)),
           x = if (predictor_name == "HDI") "Human Development Index" else
             "UHC service coverage index (0–100)",
           y = "MPR (ratio × 100)") +
      theme(legend.position = "bottom")
  }
  figure1_a <- scatter("Female", "HDI", "A  Women: human development")
  figure1_b <- scatter("Male", "HDI", "B  Men: human development")
  figure1_c <- scatter("Female", "UHC", "C  Women: service coverage")
  figure1_d <- scatter("Male", "UHC", "D  Men: service coverage")
  figure1 <- ((figure1_a | figure1_b) / (figure1_c | figure1_d)) +
    plot_layout(guides = "collect") +
    anno("Development, service coverage and stroke MPR",
         paste0(analysis_year,
                " country comparisons. Points show Asian locations; colour identifies the study's geographic groups."),
         paste0(
           "MPR = age-standardized mortality rate / age-standardized prevalence rate; scaling by 100 is not a case-fatality probability.\n",
           "Pearson r with 95% CI; q: BH adjustment across 18 all-stroke tests. Bands: 95% CI for fitted means. Three highest Cook's-distance locations are labelled per panel.\n",
           "HDI: n = ", sum(is.finite(gaps$HDI)), " (Taiwan and North Korea missing); UHC: n = ",
           sum(is.finite(gaps$UHC)),
           " (Taiwan missing). Sources: supplied stroke data, UNDP HDR 2025 and WHO / World Bank (2025 UHC definition)."
         ))
  save_figure(figure1, "Figure1_development_service_gradients", 13.8, 10.5)

  gap_scatter <- function(predictor_name, panel_title) {
    dd <- gaps %>% filter(is.finite(.data[[predictor_name]])) %>%
      mutate(x = .data[[predictor_name]])
    st <- cors %>% filter(outcome == "log(F/M)", predictor == predictor_name)
    stopifnot(nrow(st) == 1L, nrow(dd) == st$n)
    dd$cook <- cooks.distance(lm(logFM ~ x, data = dd))
    ggplot(dd, aes(x, logFM)) +
      geom_hline(yintercept = 0, linetype = "dashed", colour = "#AEB9C3", linewidth = .5) +
      geom_smooth(method = "lm", formula = y ~ x, colour = INK, fill = "#CBD6DF",
                  alpha = .35, linewidth = .7) +
      geom_point(aes(colour = region), size = 2.7) +
      geom_text_repel(data = slice_max(dd, cook, n = 2), aes(label = location),
                      colour = INK, size = 3, seed = 22, show.legend = FALSE) +
      regscale() +
      scale_y_continuous(breaks = log(c(.5, .75, 1, 1.5, 2)),
                         labels = c("0.5", "0.75", "1", "1.5", "2"),
                         expand = expansion(mult = .15)) +
      labs(title = panel_title,
           subtitle = sprintf("n = %d   r = %.2f   P = %s   q = %s\nSpearman ρ = %.2f, P = %s",
                              st$n, st$r, fmtp(st$p), fmtp(st$q_BH), st$rho, fmtp(st$p_spearman)),
           x = if (predictor_name == "GII") "Gender Inequality Index (higher = worse)" else
             "UHC service coverage index",
           y = "Female / male MPR (log scale)") +
      theme(legend.position = "none", plot.subtitle = element_text(size = 9))
  }
  figure2_c <- gap_scatter("GII", "C  Gender inequality and the MPR gap")
  figure2_d <- gap_scatter("UHC", "D  Service coverage and the MPR gap")

  figure2_cd <- (figure2_c / figure2_d) +
    anno("Correlates of the stroke MPR sex gap",
         paste0(analysis_year, ". All stroke; panels C–D extracted from Figure 2."),
         paste0(
           "Ratios above 1 indicate higher female MPR. Analysis uses ln(female / male MPR); tick labels display the ratio.\n",
           "Bands: 95% CI for fitted means; q: BH across 18 all-stroke tests. The two highest Cook's-distance locations are labelled.\n",
           "GII and UHC gap associations are less stable under rank correlation and influential-location checks. No patient-level or causal inference."
         ))
  save_figure(figure2_cd, "Figure2_CD_correlation_panels", 8.2, 10.5)
  save_figure(figure2_c, "Figure2_C_gender_inequality_MPR_gap", 6.6, 5.1)
  save_figure(figure2_d, "Figure2_D_service_coverage_MPR_gap", 6.6, 5.1)

  format_combined_panel <- function(plot, panel_title, panel_subtitle) {
    plot +
      labs(title = panel_title, subtitle = panel_subtitle) +
      guides(colour = guide_legend(
        nrow = 1, byrow = TRUE,
        override.aes = list(size = 3, alpha = 1, shape = 16)
      )) +
      theme(
        plot.title = element_text(size = 13, face = "bold", colour = INK,
                                  margin = margin(b = 6)),
        plot.subtitle = element_text(size = 9.5, colour = MUTED, lineheight = 1.2,
                                     margin = margin(b = 10)),
        axis.title = element_text(size = 10.5, colour = INK),
        axis.title.x = element_text(margin = margin(t = 8)),
        axis.title.y = element_text(margin = margin(r = 8)),
        axis.text = element_text(size = 9, colour = MUTED),
        plot.margin = margin(14, 16, 12, 12),
        legend.position = "bottom", legend.title = element_blank(),
        legend.text = element_text(size = 10),
        legend.key.width = grid::unit(.8, "cm"),
        legend.key.height = grid::unit(.45, "cm"),
        legend.margin = margin(3, 0, 3, 0)
      )
  }

  mpr_panel_subtitle <- function(sex_name, predictor_name) {
    st <- cors %>% filter(outcome == paste(sex_name, "MPR"), predictor == predictor_name)
    stopifnot(nrow(st) == 1L)
    sprintf("n = %d   r = %.2f [%.2f, %.2f]\nP %s%s   q %s%s",
            st$n, st$r, st$ci_low, st$ci_high,
            ifelse(st$p < .001, "", "= "), fmtp(st$p),
            ifelse(st$q_BH < .001, "", "= "), fmtp(st$q_BH))
  }

  combined_panels <- list(
    format_combined_panel(figure1_a, "A  Women: human development",
                          mpr_panel_subtitle("Female", "HDI")),
    format_combined_panel(figure1_c, "B  Women: service coverage",
                          mpr_panel_subtitle("Female", "UHC")),
    format_combined_panel(figure2_c, "C  Gender inequality and the MPR gap",
                          figure2_c$labels$subtitle),
    format_combined_panel(figure1_b, "D  Men: human development",
                          mpr_panel_subtitle("Male", "HDI")),
    format_combined_panel(figure1_d, "E  Men: service coverage",
                          mpr_panel_subtitle("Male", "UHC")),
    format_combined_panel(figure2_d, "F  Service coverage and the MPR gap",
                          figure2_d$labels$subtitle)
  )

  missing_locations <- function(indicator) {
    paste(gaps$location[!is.finite(gaps[[indicator]])], collapse = "; ")
  }
  combined_caption <- paste(
    "MPR = age-standardized mortality rate / age-standardized prevalence rate; scaling by 100 is not a case-fatality probability.",
    "Panels C and F analyse ln(female / male MPR); tick labels display the ratio. Ratios above 1 indicate higher female MPR.",
    "Pearson r with 95% CI in A, B, D and E; q: BH across 18 all-stroke tests. Spearman P values in C and F are unadjusted. Bands: 95% CI for fitted means.",
    "Three highest Cook's-distance locations are labelled in A, B, D and E; two in C and F. Gap associations are less stable under rank correlation and influential-location checks.",
    sprintf("HDI: n = %d (missing: %s); GII: n = %d (missing: %s); UHC: n = %d (missing: %s).",
            sum(is.finite(gaps$HDI)), missing_locations("HDI"),
            sum(is.finite(gaps$GII)), missing_locations("GII"),
            sum(is.finite(gaps$UHC)), missing_locations("UHC")),
    "Sources: supplied stroke data, UNDP HDR 2025 and WHO / World Bank (2025 UHC definition). No patient-level or causal inference.",
    sep = "\n"
  )

  figure_combined <- wrap_plots(
    combined_panels, nrow = 2, ncol = 3, byrow = TRUE,
    widths = c(1, 1, 1), heights = c(1, 1), guides = "collect"
  ) +
    anno("Development, service coverage and the stroke MPR sex gap",
         paste0(analysis_year,
                ". All stroke. Points show study locations; colour identifies the study's geographic groups."),
         combined_caption)

  figure_combined <- figure_combined & theme(legend.position = "bottom")
  save_figure(figure_combined, "Figure_combined_2x3_correlations", combined_width, combined_height)

  theme_set(previous_theme)
})

local({
  analysis_year <- 2023L
  font_family <- "Arial"
  figure_width <- 16
  figure_height <- 6.4
  save_png <- TRUE
  numeric_tolerance <- 1e-12
  figure3_input <- file.path(mpr_dir, "data/processed/rates_MPR_indices.csv")
  figure3_output <- file.path(mpr_dir, "figure_panels")
  output_stem <- paste0("Figure3_A_", analysis_year)
  causes_f3 <- c("Stroke", "Ischemic stroke", "Intracerebral hemorrhage", "Subarachnoid hemorrhage")
  predictors_f3 <- c("HDI", "GII", "UHC", "logGDP", "logHealth", "OOP")
  outcomes_f3 <- c("Female MPR", "Male MPR", "log(F/M)")
  rates_source_f3 <- read_csv(figure3_input, show_col_types = FALSE)
  required_columns_f3 <- c("location", "iso3", "region", "year", "cause", "sex", "ASMR", "ASPR",
                           "HDI", "GII", "UHC", "GDP_PPP", "Health_PPP", "OOP")
  stopifnot(all(required_columns_f3 %in% names(rates_source_f3)))
  rates_f3 <- rates_source_f3 %>% filter(year == analysis_year, cause %in% causes_f3)
  stopifnot(!anyDuplicated(rates_f3[c("location", "cause", "sex")]))
  stopifnot(n_distinct(rates_f3$location) == 27L && nrow(rates_f3) == 216L &&
                     setequal(rates_f3$cause, causes_f3) && setequal(rates_f3$sex, c("Female", "Male")))
  stopifnot(all(is.finite(rates_f3$ASMR) & rates_f3$ASMR > 0) &&
                     all(is.finite(rates_f3$ASPR) & rates_f3$ASPR > 0))
  rates_f3 <- rates_f3 %>% mutate(MPR_recalculated = ASMR / ASPR,
                                 MPR100_recalculated = MPR_recalculated * 100,
                                 logGDP = log10(GDP_PPP), logHealth = log10(Health_PPP))
  if ("MPR" %in% names(rates_f3)) {
    mpr_error_f3 <- max(abs(rates_f3$MPR - rates_f3$MPR_recalculated))
    stopifnot(is.finite(mpr_error_f3) && mpr_error_f3 <= numeric_tolerance)
  }

  indices_f3 <- rates_f3 %>%
    select(location, iso3, region, year, HDI, GII, UHC, GDP_PPP, Health_PPP, OOP, logGDP, logHealth) %>%
    distinct()
  stopifnot(nrow(indices_f3) == 27L &&
                     !anyDuplicated(indices_f3$location) && !anyDuplicated(indices_f3$iso3))
  gaps_f3 <- rates_f3 %>%
    select(location, iso3, region, year, cause, sex, MPR_recalculated) %>%
    pivot_wider(names_from = sex, values_from = MPR_recalculated, names_prefix = "MPR_") %>%
    mutate(FM_MPR = MPR_Female / MPR_Male, logFM = log(FM_MPR)) %>%
    left_join(indices_f3, by = c("location", "iso3", "region", "year"))
  stopifnot(nrow(gaps_f3) == 108L && all(is.finite(gaps_f3$logFM)))

  cor_stats_f3 <- function(x, y, locations) {
    ok <- is.finite(x) & is.finite(y)
    x <- x[ok]
    y <- y[ok]
    locations <- locations[ok]
    if (length(x) < 5 || sd(x) == 0 || sd(y) == 0) {
      stop("Insufficient usable data or constant variable in a correlation.", call. = FALSE)
    }
    pearson <- cor.test(x, y, method = "pearson")
    spearman <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
    tibble(n = length(x), r = unname(pearson$estimate), ci_low = pearson$conf.int[1],
           ci_high = pearson$conf.int[2], p = pearson$p.value, rho = unname(spearman$estimate),
           p_spearman = spearman$p.value,
           included_locations = paste(sort(locations), collapse = "; "),
           excluded_locations = paste(sort(setdiff(indices_f3$location, locations)), collapse = "; "))
  }
  rows_f3 <- list()
  for (cause_name in causes_f3) {
    for (outcome_name in outcomes_f3) {
      if (outcome_name == "log(F/M)") {
        dd <- gaps_f3 %>% filter(cause == cause_name)
        yy <- dd$logFM
      } else {
        sex_name <- if (outcome_name == "Female MPR") "Female" else "Male"
        dd <- rates_f3 %>% filter(cause == cause_name, sex == sex_name)
        yy <- dd$MPR100_recalculated
      }
      for (predictor_name in predictors_f3) {
        rows_f3[[length(rows_f3) + 1L]] <- bind_cols(
          tibble(year = analysis_year, cause = cause_name, outcome = outcome_name, predictor = predictor_name),
          cor_stats_f3(dd[[predictor_name]], yy, dd$location)
        )
      }
    }
  }
  cors_f3 <- bind_rows(rows_f3) %>%
    mutate(family = if_else(cause == "Stroke", "All-stroke: 18 tests", "Subtypes: 54 tests")) %>%
    group_by(family) %>%
    mutate(q_BH = p.adjust(p, method = "BH"), q_spearman_BH = p.adjust(p_spearman, method = "BH")) %>%
    ungroup() %>% mutate(significant = q_BH < .05,
                         label = sprintf("%.2f%s", r, ifelse(significant, "*", "")))
  stopifnot(nrow(cors_f3) == 72L &&
                     !anyDuplicated(cors_f3[c("cause", "outcome", "predictor")]))
  stopifnot(sum(cors_f3$cause == "Stroke") == 18L &&
                     sum(cors_f3$cause != "Stroke") == 54L)
  stopifnot(all(is.finite(cors_f3$r)) &&
                     all(abs(cors_f3$r) <= 1) && all(is.finite(cors_f3$q_BH)) &&
                     all(cors_f3$q_BH >= 0 & cors_f3$q_BH <= 1))
  write_excel_csv(cors_f3, file.path(figure3_output, paste0(output_stem, "_correlations.csv")), na = "")

  INK <- "#203247"
  MUTED <- "#617183"
  GRID <- "#E8EDF2"
  has_cairo_f3 <- isTRUE(capabilities("cairo"))
  if (!has_cairo_f3) font_family <- "sans"
  pred_short_f3 <- c(HDI = "HDI", GII = "GII", UHC = "UHC", logGDP = "GDP (log10)",
                     logHealth = "Health spend (log10)", OOP = "OOP share")
  atlas_f3 <- cors_f3 %>%
    mutate(cause = factor(cause, levels = causes_f3,
                          labels = c("All stroke", "Ischemic stroke", "Intracerebral\nhemorrhage", "Subarachnoid\nhemorrhage")),
           predictor = factor(predictor, levels = rev(predictors_f3)),
           outcome = factor(outcome, levels = outcomes_f3, labels = c("Women", "Men", "Sex gap")))
  caption_f3 <- paste(
    "* BH q < 0.05: 18 all-stroke tests and 54 subtype tests form separate families. Values and colours show Pearson r.",
    "Women/Men: MPR = age-standardized mortality rate / age-standardized prevalence rate. Sex gap: ln(female / male MPR).",
    "GDP and health spending use log10 PPP values. OOP share: out-of-pocket expenditure as a percentage of current health expenditure.",
    paste0("Usable locations per cell: ",
           paste(vapply(predictors_f3, function(pr) {
             nn <- unique(cors_f3$n[cors_f3$predictor == pr])
             paste0(pred_short_f3[[pr]], " n = ", paste(nn, collapse = "/"))
           }, character(1)), collapse = "; "), "."),
    sep = "\n"
  )
  figure3_a <- ggplot(atlas_f3, aes(outcome, predictor, fill = r)) +
    geom_tile(colour = "white", linewidth = 1.2, width = .98, height = .96) +
    geom_text(aes(label = label, colour = abs(r) > .6), size = 3.3, show.legend = FALSE) +
    scale_colour_manual(values = c("FALSE" = INK, "TRUE" = "white")) +
    scale_fill_gradient2(low = "#177F87", mid = "#F8F8F5", high = "#B74369",
                         limits = c(-1, 1), name = "Pearson r") +
    scale_y_discrete(labels = pred_short_f3) +
    facet_grid(~cause) +
    labs(title = "A  Association atlas",
         subtitle = paste0(analysis_year, ". Six indices, four stroke types and three sex comparisons"),
         x = NULL, y = NULL, caption = caption_f3) +
    theme_minimal(base_size = 11, base_family = font_family) +
    theme(text = element_text(colour = INK), panel.grid = element_blank(),
          axis.title = element_text(size = 10.5, colour = INK),
          axis.text = element_text(size = 9, colour = MUTED),
          axis.text.x = element_text(face = "bold", size = 10),
          plot.title = element_text(size = 14, face = "bold", colour = INK, margin = margin(b = 5)),
          plot.subtitle = element_text(size = 10, colour = MUTED, margin = margin(b = 10)),
          plot.caption = element_text(size = 8.5, colour = MUTED, hjust = 0, lineheight = 1.25,
                                      margin = margin(t = 12)),
          strip.text = element_text(size = 11, face = "bold"),
          panel.spacing.x = grid::unit(.8, "lines"),
          legend.position = "bottom", legend.title = element_text(size = 9),
          legend.text = element_text(size = 9), legend.key.width = grid::unit(1.1, "cm"),
          plot.margin = margin(12, 15, 10, 12),
          plot.background = element_rect(fill = "white", colour = NA))

  built_f3 <- ggplot_build(figure3_a)
  stopifnot(nrow(built_f3$data[[1]]) == 72L &&
                     nrow(built_f3$data[[2]]) == 72L)
  stopifnot(identical(as.character(built_f3$data[[2]]$label), as.character(atlas_f3$label)))
  pdf_device_f3 <- if (has_cairo_f3) grDevices::cairo_pdf else grDevices::pdf
  ggsave(file.path(figure3_output, "Figure3_A_association_atlas.pdf"), figure3_a,
         width = figure_width, height = figure_height, units = "in", device = pdf_device_f3, bg = "white")
  if (save_png) {
    png_device_f3 <- ragg::agg_png
    ggsave(file.path(figure3_output, "Figure3_A_association_atlas.png"), figure3_a,
           width = figure_width, height = figure_height, units = "in", dpi = 300,
           device = png_device_f3, bg = "white")
  }
})

local({
  font_family <- "Arial"
  figure_width_f4 <- 16
  figure_height_f4 <- 12.8
  save_png_f4 <- TRUE
  numeric_tolerance_f4 <- 1e-12
  input_f4 <- file.path(mpr_dir, "data/processed/rates_MPR_indices.csv")
  output_dir_f4 <- file.path(mpr_dir, "figure_panels")
  causes_f4 <- c("Stroke", "Ischemic stroke", "Intracerebral hemorrhage", "Subarachnoid hemorrhage")
  rates_source_f4 <- read_csv(input_f4, show_col_types = FALSE)
  required_columns_f4 <- c("location", "iso3", "region", "sex", "cause", "year", "ASMR", "ASPR", "HDI", "GII", "UHC")
  stopifnot(all(required_columns_f4 %in% names(rates_source_f4)))
  rates_f4 <- rates_source_f4 %>% filter(year %in% c(2013L, 2023L), cause %in% causes_f4)
  stopifnot(!anyDuplicated(rates_f4[c("location", "sex", "cause", "year")]))
  stopifnot(nrow(rates_f4) == 432L && n_distinct(rates_f4$location) == 27L &&
                     setequal(rates_f4$year, c(2013, 2023)) && setequal(rates_f4$cause, causes_f4) &&
                     setequal(rates_f4$sex, c("Female", "Male")))
  stopifnot(all(is.finite(rates_f4$ASMR) & rates_f4$ASMR > 0) &&
                     all(is.finite(rates_f4$ASPR) & rates_f4$ASPR > 0))
  if ("MPR" %in% names(rates_f4)) {
    mpr_error_f4 <- max(abs(rates_f4$MPR - rates_f4$ASMR / rates_f4$ASPR))
    stopifnot(is.finite(mpr_error_f4) &&
                       mpr_error_f4 <= numeric_tolerance_f4)
  }
  rates_f4 <- rates_f4 %>% mutate(MPR = ASMR / ASPR, MPR100 = 100 * MPR)
  indices_f4 <- rates_f4 %>% select(location, iso3, region, year, HDI, GII, UHC) %>% distinct()
  stopifnot(nrow(indices_f4) == 54L &&
                     !anyDuplicated(indices_f4[c("location", "year")]) &&
                     !anyDuplicated(indices_f4[c("iso3", "year")]))
  gaps_f4 <- rates_f4 %>%
    select(location, iso3, region, cause, year, sex, MPR) %>%
    pivot_wider(names_from = sex, values_from = MPR, names_prefix = "MPR_") %>%
    mutate(FM_MPR = MPR_Female / MPR_Male, logFM = log(FM_MPR)) %>%
    left_join(indices_f4, by = c("location", "iso3", "region", "year"))
  stopifnot(nrow(gaps_f4) == 216L && all(is.finite(gaps_f4$logFM)))

  change_f4 <- rates_f4 %>%
    select(location, iso3, region, sex, cause, year, MPR, ASMR, ASPR, HDI, GII, UHC) %>%
    pivot_wider(names_from = year, values_from = c(MPR, ASMR, ASPR, HDI, GII, UHC)) %>%
    mutate(delta_logMPR = log(MPR_2023 / MPR_2013),
           MPR_pct_change = 100 * expm1(delta_logMPR),
           delta_logASMR = log(ASMR_2023 / ASMR_2013),
           delta_logASPR = log(ASPR_2023 / ASPR_2013),
           delta_HDI = HDI_2023 - HDI_2013, delta_UHC = UHC_2023 - UHC_2013)
  gap_change_f4 <- gaps_f4 %>%
    select(location, iso3, region, cause, year, logFM, FM_MPR, GII) %>%
    pivot_wider(names_from = year, values_from = c(logFM, FM_MPR, GII)) %>%
    mutate(delta_logFM = logFM_2023 - logFM_2013, delta_GII = GII_2023 - GII_2013)
  stopifnot(nrow(change_f4) == 216L &&
                     !anyDuplicated(change_f4[c("location", "sex", "cause")]) &&
                     all(is.finite(change_f4$delta_logMPR)))
  stopifnot(nrow(gap_change_f4) == 108L &&
                     !anyDuplicated(gap_change_f4[c("location", "cause")]) &&
                     all(is.finite(gap_change_f4$delta_logFM)))
  identity_error_f4 <- max(abs(change_f4$delta_logMPR -
                                (change_f4$delta_logASMR - change_f4$delta_logASPR)))
  stopifnot(identity_error_f4 <= numeric_tolerance_f4)
  percent_error_f4 <- max(abs(change_f4$MPR_pct_change -
                               100 * (change_f4$MPR_2023 / change_f4$MPR_2013 - 1)))
  stopifnot(percent_error_f4 <= numeric_tolerance_f4)
  gap_identity_error_f4 <- max(abs(gap_change_f4$delta_logFM -
                                   log(gap_change_f4$FM_MPR_2023 / gap_change_f4$FM_MPR_2013)))
  stopifnot(gap_identity_error_f4 <= numeric_tolerance_f4)

  cor_stats_f4 <- function(x, y, locations) {
    ok <- is.finite(x) & is.finite(y)
    x <- x[ok]
    y <- y[ok]
    locations <- locations[ok]
    n <- length(x)
    if (n < 5 || sd(x) == 0 || sd(y) == 0) stop("Insufficient data or constant variable.", call. = FALSE)
    pearson <- cor.test(x, y, method = "pearson")
    spearman <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
    loo <- vapply(seq_len(n), function(i) cor(x[-i], y[-i]), numeric(1))
    influential <- which.max(abs(loo - unname(pearson$estimate)))
    tibble(n = n, r = unname(pearson$estimate), ci_low = pearson$conf.int[1],
           ci_high = pearson$conf.int[2], p = pearson$p.value, rho = unname(spearman$estimate),
           p_spearman = spearman$p.value, loo_min = min(loo), loo_max = max(loo),
           most_influential = locations[influential], r_without_influential = loo[influential],
           p_without_influential = cor.test(x[-influential], y[-influential])$p.value,
           included_locations = paste(sort(locations), collapse = "; "),
           excluded_locations = paste(sort(setdiff(indices_f4$location, locations)), collapse = "; "))
  }
  cor_rows_f4 <- list()
  for (cause_name in causes_f4) {
    for (sex_name in c("Female", "Male")) {
      for (predictor_name in c("delta_HDI", "delta_UHC")) {
        dd <- change_f4 %>% filter(cause == cause_name, sex == sex_name)
        cor_rows_f4[[length(cor_rows_f4) + 1L]] <- bind_cols(
          tibble(cause = cause_name, outcome = paste(sex_name, "change logMPR"), predictor = predictor_name),
          cor_stats_f4(dd[[predictor_name]], dd$delta_logMPR, dd$location)
        )
      }
    }
    dd <- gap_change_f4 %>% filter(cause == cause_name)
    cor_rows_f4[[length(cor_rows_f4) + 1L]] <- bind_cols(
      tibble(cause = cause_name, outcome = "Change log(F/M)", predictor = "delta_GII"),
      cor_stats_f4(dd$delta_GII, dd$delta_logFM, dd$location)
    )
  }
  change_cors_f4 <- bind_rows(cor_rows_f4) %>% mutate(q_BH = p.adjust(p, method = "BH"))
  stopifnot(nrow(change_cors_f4) == 20L &&
                     !anyDuplicated(change_cors_f4[c("cause", "outcome", "predictor")] ))
  stopifnot(all(is.finite(change_cors_f4$r)) &&
                     all(is.finite(change_cors_f4$p)) && all(is.finite(change_cors_f4$q_BH)) &&
                     all(abs(change_cors_f4$r) <= 1) && all(change_cors_f4$q_BH >= 0 & change_cors_f4$q_BH <= 1))
  write_excel_csv(change_f4, file.path(output_dir_f4, "Figure4_endpoint_changes.csv"), na = "")
  write_excel_csv(gap_change_f4, file.path(output_dir_f4, "Figure4_gender_gap_changes.csv"), na = "")
  write_excel_csv(change_cors_f4, file.path(output_dir_f4, "Figure4_change_correlations.csv"), na = "")

  stopifnot(all(vapply(c("Female", "Male"), function(sx) {
    d <- change_f4 %>% filter(cause == "Stroke", sex == sx, is.finite(HDI_2013), is.finite(HDI_2023))
    nrow(d) == 25L
  }, logical(1))))
  stopifnot(nrow(filter(gap_change_f4, cause == "Stroke")) == 27L)
  stopifnot(identical(as.integer(change_cors_f4$n[change_cors_f4$cause == "Stroke" &
                     change_cors_f4$predictor %in% c("delta_HDI", "delta_GII")]), c(25L, 25L, 24L)))

  has_cairo_f4 <- isTRUE(capabilities("cairo"))
  if (!has_cairo_f4) font_family <- "sans"
  figure4 <- local({
    rates <- rates_f4
    gaps <- gaps_f4
    change <- change_f4
    gap_change <- gap_change_f4
    change_cors <- change_cors_f4
    INK <- "#203247"
    MUTED <- "#617183"
    GRID <- "#E8EDF2"
    sexcols <- c(Female = "#B44769", Male = "#257A9B")
    regcols <- c("East Asia" = "#356CA5", "Southeast Asia" = "#17867B", "South Asia" = "#C18D29",
                 "Central Asia" = "#8566A3", "West Asia" = "#BD6360")
    theme_set(theme_minimal(base_size = 11, base_family = font_family) +
      theme(text = element_text(colour = INK),
            panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = GRID, linewidth = .28),
            axis.title = element_text(size = 10.5, colour = INK), axis.text = element_text(size = 9, colour = MUTED),
            plot.title = element_text(size = 12.5, face = "bold", colour = INK, margin = margin(b = 5)),
            plot.subtitle = element_text(size = 9.5, colour = MUTED, margin = margin(b = 9), lineheight = 1.2),
            plot.caption = element_text(size = 8.5, colour = MUTED, hjust = 0, lineheight = 1.25, margin = margin(t = 12)),
            strip.text = element_text(size = 10, face = "bold"), legend.position = "bottom", legend.title = element_blank(),
            legend.text = element_text(size = 9), legend.key.width = grid::unit(1.1, "cm"),
            plot.margin = margin(12, 15, 10, 12)))
    fmtp <- function(p) ifelse(p < .001, "<0.001", sprintf("%.3f", p))
    anno <- function(title, sub, caption) plot_annotation(title = title, subtitle = sub, caption = caption,
      theme = theme(plot.title = element_text(size = 21, face = "bold", colour = INK),
                    plot.subtitle = element_text(size = 11, colour = MUTED, margin = margin(b = 12)),
                    plot.caption = element_text(size = 8.5, colour = MUTED, hjust = 0),
                    plot.margin = margin(16, 18, 12, 18)))
    regscale <- function() scale_colour_manual(values = regcols, breaks = names(regcols), drop = FALSE)

    trajectory <- function(sx,title) {
      dd <- rates %>% filter(cause=="Stroke",sex==sx,is.finite(HDI))
      ww <- change %>% filter(cause=="Stroke",sex==sx,is.finite(HDI_2013),is.finite(HDI_2023))
      labs <- ww %>% arrange(desc(abs(MPR_pct_change))) %>% slice_head(n=3)
      ggplot(dd,aes(HDI,MPR100))+
        geom_segment(data=ww,aes(x=HDI_2013,xend=HDI_2023,y=MPR_2013*100,yend=MPR_2023*100,colour=region),
                     inherit.aes=FALSE,arrow=grid::arrow(length=grid::unit(.075,"inches"),type="closed"),linewidth=.6,alpha=.6)+
        geom_point(aes(colour=region,shape=factor(year)),size=2.4)+
        geom_text_repel(data=labs,aes(x=HDI_2023,y=MPR_2023*100,label=location),inherit.aes=FALSE,size=2.9,seed=31)+
        regscale()+scale_shape_manual(values=c("2013"=1,"2023"=16))+
        scale_y_continuous(breaks=seq(0,30,10))+coord_cartesian(ylim=c(0,30))+
        labs(title=title,subtitle="Arrows join 2013 to 2023 (25 locations)",x="Human Development Index",y="MPR (ratio × 100)")+
        theme(legend.position="none")
    }
    delta_plot <- function(sx,title) {
      dd <- change %>% filter(cause=="Stroke",sex==sx,is.finite(delta_HDI))
      st <- change_cors %>% filter(cause=="Stroke",outcome==paste(sx,"change logMPR"),predictor=="delta_HDI")
      dd$cook <- cooks.distance(lm(delta_logMPR~delta_HDI,dd))
      ggplot(dd,aes(delta_HDI,delta_logMPR))+
        geom_hline(yintercept=0,linetype="dashed",colour="#ADB9C4")+
        geom_smooth(method="lm",formula=y~x,colour=sexcols[sx],fill=sexcols[sx],alpha=.1,linewidth=.7)+
        geom_point(aes(colour=region),size=2.6)+
        geom_text_repel(data=slice_max(dd,cook,n=2),aes(label=location),size=2.9,seed=29)+regscale()+
        scale_y_continuous(breaks=log(c(.4,.6,.8,1)),labels=c("-60%","-40%","-20%","0%"))+
        coord_cartesian(ylim=c(log(.4),.12))+
        labs(title=title,subtitle=sprintf("n = %d   r = %.2f   P = %s   q = %s",st$n,st$r,fmtp(st$p),fmtp(st$q_BH)),
             x="Change in HDI, 2013–2023",y="Change in MPR (log-ratio scale)")+
        theme(legend.position="none")
    }
    gg <- gap_change %>% filter(cause=="Stroke")

    endpoint_breaks <- pretty(range(c(gg$FM_MPR_2013, gg$FM_MPR_2023), finite=TRUE), n=4)
    endpoint_limits <- range(endpoint_breaks)
    endpoint <- ggplot(gg,aes(FM_MPR_2013,FM_MPR_2023))+
      geom_abline(slope=1,intercept=0,linetype="dashed",colour="#A8B4BF")+
      geom_hline(yintercept=1,colour=GRID)+geom_vline(xintercept=1,colour=GRID)+
      geom_point(aes(colour=region),size=2.6)+
      geom_text_repel(data=gg %>% slice_max(abs(delta_logFM),n=3),aes(label=location),size=2.9,seed=32)+
      regscale()+
      scale_x_continuous(breaks=endpoint_breaks,expand=expansion(mult=.05))+
      scale_y_continuous(breaks=endpoint_breaks,expand=expansion(mult=.05))+
      coord_equal(xlim=endpoint_limits,ylim=endpoint_limits)+
      labs(title="C  Sex gap at both endpoints",subtitle="27 locations; dashed line = no change",
                                  x="Female / male MPR, 2013",y="Female / male MPR, 2023")+
      theme(legend.position="none")
    st <- change_cors %>% filter(cause=="Stroke",predictor=="delta_GII")
    dd <- gg %>% filter(is.finite(delta_GII)); dd$cook <- cooks.distance(lm(delta_logFM~delta_GII,dd))
    gapdelta <- ggplot(dd,aes(delta_GII,delta_logFM))+
      geom_hline(yintercept=0,linetype="dashed",colour="#A8B4BF")+
      geom_vline(xintercept=0,linetype="dashed",colour="#D0D7DE")+
      geom_smooth(method="lm",formula=y~x,colour="#735D91",fill="#735D91",alpha=.12,linewidth=.7)+
      geom_point(aes(colour=region),size=2.6)+
      geom_text_repel(data=slice_max(dd,cook,n=2),aes(label=location),size=2.9,seed=32)+regscale()+
      labs(title="F  Change in gender inequality",subtitle=sprintf("n = %d   r = %.2f   P = %s   q = %s",st$n,st$r,fmtp(st$p),fmtp(st$q_BH)),
           x="Change in GII, 2013–2023",y="Change in log(female / male MPR)")+
      theme(legend.position="none")

    panels_f4 <- list(
      trajectory("Female","A  Women: paired endpoints"),
      trajectory("Male","B  Men: paired endpoints"),
      endpoint,
      delta_plot("Female","D  Women: changes in HDI and MPR"),
      delta_plot("Male","E  Men: changes in HDI and MPR"),
      gapdelta
    )
    panels_f4 <- lapply(panels_f4, function(panel) {
      panel + theme(aspect.ratio=1,plot.margin=margin(12,15,10,12))
    })
    stopifnot(length(panels_f4)==6L &&
      all(vapply(panels_f4, function(panel) isTRUE(all.equal(panel$theme$aspect.ratio,1)), logical(1))))
    c_panel_params_f4 <- ggplot_build(panels_f4[[3]])$layout$panel_params[[1]]
    stopifnot(isTRUE(all.equal(
      c_panel_params_f4$x.range,c_panel_params_f4$y.range,tolerance=numeric_tolerance_f4)))
    p4 <- wrap_plots(panels_f4,nrow=2,ncol=3,byrow=TRUE,
                     widths=c(1,1,1),heights=c(1,1))+
      anno("Cross-country gradients do not establish change over time",
           "All stroke, 2013 and 2023. Open points = 2013; filled points = 2023 in panels A–B.",
           "Changes are comparisons of two endpoints, not annual trends. Panels D–E use log(MPR2023 / MPR2013); tick labels show the corresponding percent change.\nPanel F uses change in log(female / male MPR). q: BH adjustment across 20 prespecified change tests. Colours match geographic groups in Figure 1.\nChange correlations do not show clear evidence in this sample; no temporal or causal effect is inferred. Missing GII 2013 in Myanmar reduces panel F to 24 locations.")

    p4
  })

  figure4 <- figure4 & theme(plot.background = element_rect(fill = "white", colour = NA))
  pdf_device_f4 <- if (has_cairo_f4) grDevices::cairo_pdf else grDevices::pdf
  ggsave(file.path(output_dir_f4, "Figure4_endpoint_change_comparison.pdf"), figure4,
         width = figure_width_f4, height = figure_height_f4, units = "in", device = pdf_device_f4, bg = "white")
  if (save_png_f4) {
    png_device_f4 <- ragg::agg_png
    ggsave(file.path(output_dir_f4, "Figure4_endpoint_change_comparison.png"), figure4,
           width = figure_width_f4, height = figure_height_f4, units = "in", dpi = 300,
           device = png_device_f4, bg = "white")
  }
})

local({
  plot_heatmap <- function(correlations, serif_family, sans_family) {
    cause_labels <- c(
      Stroke = "All stroke",
      "Ischemic stroke" = "Ischemic stroke",
      "Intracerebral hemorrhage" = "Intracerebral\nhemorrhage",
      "Subarachnoid hemorrhage" = "Subarachnoid\nhemorrhage"
    )
    indicator_labels <- c(
      HDI = "HDI", GII = "GII", UHC = "UHC",
      logGDP = "GDP (log10)", logHealth = "CHE (log10)", OOP = "OOP (%)"
    )
    outcome_labels <- c("Female MPR" = "Female", "Male MPR" = "Male", "log(F/M)" = "F/M ratio")
    ink <- "#203247"
    muted <- "#617183"

    heatmap_colours <- c("#4575B4", "#74ADD1", "#ABD9E9", "#E0F3F8", "#FAFAFA",
                         "#F7E4DE", "#F1B7AA", "#E68374", "#D73027")

    tiles <- transform(correlations,
      cause = factor(cause, levels = names(cause_labels), labels = cause_labels),
      predictor = factor(predictor, levels = rev(names(indicator_labels))),
      outcome = factor(outcome, levels = names(outcome_labels), labels = outcome_labels),
      cell_label = sprintf("%.2f%s", r, ifelse(q_BH < .05, "*", ""))
    )

    ggplot(tiles, aes(outcome, predictor, fill = r)) +
      geom_tile(colour = "white", linewidth = 1.1, width = .98, height = .97) +
      geom_text(aes(label = cell_label), colour = "#142233",
                family = sans_family, size = 11 / .pt, show.legend = FALSE) +
      scale_fill_gradientn(
        colours = heatmap_colours, limits = c(-1, 1),
        breaks = seq(-1, 1, .5), labels = sprintf("%.1f", seq(-1, 1, .5)), name = "Pearson r",
        guide = guide_colourbar(barwidth = grid::unit(2.25, "in"),
                                barheight = grid::unit(.24, "in"))
      ) +
      scale_x_discrete(expand = expansion(add = .5)) +
      scale_y_discrete(labels = indicator_labels, expand = expansion(add = .5)) +
      facet_grid(~cause) +
      labs(
        x = NULL, y = NULL,
        subtitle = "2023. Six indices, four stroke types and three sex comparisons",
        caption = paste("* BH q < 0.05: 18 all-stroke tests and 54 subtype tests form separate families.",
                        "Values and colours show Pearson r.")
      ) +
      theme_minimal(base_family = sans_family) +
      theme(
        text = element_text(colour = ink),
        panel.grid = element_blank(),
        panel.spacing.x = grid::unit(.40, "in"),
        axis.text.x = element_text(size = 12, face = "bold", colour = muted, margin = margin(t = 8)),
        axis.text.y = element_text(size = 9.5, colour = muted, margin = margin(r = 9)),
        strip.text = element_text(family = serif_family, size = 14, face = "bold",
                                  colour = ink, lineheight = .95, margin = margin(b = 8)),
        plot.title.position = "plot",
        plot.subtitle = element_text(family = serif_family, size = 14, face = "bold",
                                      colour = muted, margin = margin(b = 8, l = 19)),
        plot.caption.position = "plot",
        plot.caption = element_text(family = serif_family, size = 14, face = "bold",
                                     colour = muted, hjust = 0, margin = margin(t = 9, l = 10)),
        legend.position = "bottom",
        legend.title = element_text(family = serif_family, size = 12, face = "bold"),
        legend.text = element_text(size = 10),
        legend.margin = margin(t = 6),
        plot.margin = margin(4, 32, 3, 0)
      )
  }

  serif_family <- "Times New Roman"
  sans_family <- "Arial"
  ink <- "#203247"
  muted <- "#617183"
  grid_colour <- "#E8EBEF"
  reference_colour <- "#A7AEB7"
  region_colours <- c("East Asia" = "#4575B4", "Southeast Asia" = "#3C8C81", "South Asia" = "#BD8A2F",
                      "Central Asia" = "#8065A0", "West Asia" = "#BD604B")
  region_scale <- function() scale_colour_manual(values = region_colours, breaks = names(region_colours))

  rates <- read.csv(file.path(mpr_dir, "data/processed/rates_MPR_indices.csv"), na.strings = c("", "NA"),
                    fileEncoding = "UTF-8")
  stopifnot(!anyDuplicated(rates[c("location", "year", "cause", "sex")]),
            all(rates$sex %in% c("Female", "Male")), all(rates$region %in% names(region_colours)),
            all(is.finite(rates$ASMR) & rates$ASMR > 0), all(is.finite(rates$ASPR) & rates$ASPR > 0))
  rates <- rates %>% mutate(MPR = ASMR / ASPR, MPR100 = 100 * MPR,
                           logGDP = log10(GDP_PPP), logHealth = log10(Health_PPP))
  predictors <- c("HDI", "GII", "UHC", "logGDP", "logHealth", "OOP")
  causes <- c("Stroke", "Ischemic stroke", "Intracerebral hemorrhage", "Subarachnoid hemorrhage")
  indices <- rates %>% select(location, year, region, all_of(predictors)) %>% distinct()
  stopifnot(!anyDuplicated(indices[c("location", "year", "region")]))
  ratios <- rates %>%
    select(location, region, year, cause, sex, MPR) %>%
    pivot_wider(names_from = sex, values_from = MPR) %>%
    mutate(FM = Female / Male, logFM = log(FM)) %>%
    left_join(indices, by = c("location", "year", "region"))
  stopifnot(all(is.finite(ratios$logFM)))

  correlation_stats <- function(x, y) {
    complete <- is.finite(x) & is.finite(y)
    x <- x[complete]
    y <- y[complete]
    pearson <- cor.test(x, y, method = "pearson")
    spearman <- cor.test(x, y, method = "spearman", exact = FALSE)
    tibble(n = length(x), r = unname(pearson$estimate),
           ci_low = pearson$conf.int[1], ci_high = pearson$conf.int[2], p = pearson$p.value,
           rho = unname(spearman$estimate), p_spearman = spearman$p.value)
  }

  outcome_columns <- c("Female MPR" = "Female", "Male MPR" = "Male", "log(F/M)" = "logFM")
  correlations <- expand_grid(cause = causes, predictor = predictors, outcome = names(outcome_columns)) %>%
    rowwise() %>%
    reframe({
      pairs <- ratios[ratios$year == 2023 & ratios$cause == cause, ]
      bind_cols(tibble(cause = cause, predictor = predictor, outcome = outcome),
                correlation_stats(pairs[[predictor]], pairs[[outcome_columns[[outcome]]]]))
    }) %>%
    group_by(is_all_stroke = cause == "Stroke") %>%
    mutate(q_BH = p.adjust(p, method = "BH")) %>%
    ungroup() %>% select(-is_all_stroke)
  stopifnot(nrow(correlations) == 72L, sum(correlations$cause == "Stroke") == 18L)

  panel_theme <- theme_minimal(base_size = 11, base_family = sans_family) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = grid_colour, linewidth = .28),
          axis.text = element_text(size = 8, colour = muted),
          axis.title = element_text(family = serif_family, face = "bold", size = 11, colour = ink),
          axis.title.x = element_text(margin = margin(t = 7)),
          axis.title.y = element_text(margin = margin(r = 5)),
          plot.title = element_text(family = serif_family, face = "bold", size = 15,
                                    colour = ink, margin = margin(b = 8)),
          plot.subtitle = element_text(size = 9, colour = muted, lineheight = 1.15,
                                       margin = margin(b = 10)),
          plot.margin = margin(4, 8, 7, 3), legend.position = "none")

  format_p <- function(value, label = "P") {
    if (value < .001) paste(label, "<0.001") else sprintf("%s = %.3f", label, value)
  }

  x_titles <- c(HDI = "Human Development Index", UHC = "UHC service coverage index",
                GII = "Gender Inequality Index (higher = worse)")
  plot_correlation <- function(endpoint, indicator) {
    outcome_name <- if (endpoint == "ratio") "log(F/M)" else paste(endpoint, "MPR")
    values <- ratios %>% filter(year == 2023, cause == "Stroke", is.finite(.data[[indicator]])) %>%
      mutate(x = .data[[indicator]], y = .data[[outcome_columns[[outcome_name]]]])
    stat <- correlations %>% filter(cause == "Stroke", outcome == outcome_name, predictor == indicator)
    stopifnot(nrow(stat) == 1L, nrow(values) == stat$n)
    is_ratio <- endpoint == "ratio"
    if (!is_ratio) values$y <- 100 * values$y
    values$cook <- cooks.distance(lm(y ~ x, data = values))
    labelled <- slice_max(values, cook, n = if (is_ratio) 2L else 3L)
    plot <- ggplot(values, aes(x, y)) +
      geom_smooth(method = "lm", formula = y ~ x, colour = "#C45B48",
                  fill = "#E6B3A8", alpha = .28, linewidth = .8)
    if (is_ratio) {
      plot <- plot + geom_hline(yintercept = 0, linetype = "dashed", colour = reference_colour, linewidth = .5)
    }
    plot <- plot +
      geom_point(aes(colour = region), size = if (is_ratio) 2.7 else 2.9,
                 alpha = if (is_ratio) 1 else .93) +
      geom_text_repel(data = labelled, aes(label = location), family = sans_family,
                      size = if (is_ratio) 2.6 else 2.7, colour = ink,
                      seed = if (is_ratio) 22L else 20L,
                      box.padding = if (is_ratio) .25 else .4,
                      min.segment.length = if (is_ratio) .5 else 0,
                      segment.color = "#A9B4BF", max.overlaps = Inf) +
      region_scale() + panel_theme

    if (is_ratio) {
      subtitle <- sprintf("n = %d   r = %.2f   %s   %s\nSpearman\u03c1 = %.2f, %s",
                          stat$n, stat$r, format_p(stat$p), format_p(stat$q_BH, "q"),
                          stat$rho, format_p(stat$p_spearman))
      plot +
        scale_y_continuous(breaks = log(c(.5, .75, 1, 1.5, 2)),
                           labels = c("0.5", "0.75", "1", "1.5", "2"),
                           expand = expansion(mult = .15)) +
        labs(title = paste("Female / male MPR ratio :", indicator), subtitle = subtitle,
             x = x_titles[[indicator]], y = "Female / male MPR (log scale)")
    } else {
      subtitle <- sprintf("n = %d   r = %.2f [%.2f, %.2f]\n%s   %s",
                          stat$n, stat$r, stat$ci_low, stat$ci_high,
                          format_p(stat$p), format_p(stat$q_BH, "q"))
      plot +
        scale_x_continuous(expand = expansion(mult = c(.07, .12))) +
        scale_y_continuous(breaks = seq(0, 30, 10), expand = expansion(mult = .02)) +
        coord_cartesian(ylim = c(0, 30)) +
        labs(title = paste(endpoint, "MPR :", indicator), subtitle = subtitle,
             x = x_titles[[indicator]], y = "MPR (ratio × 100)")
    }
  }

  panel_a <- wrap_plots(
    plot_correlation("Female", "HDI"), plot_correlation("Female", "UHC"), plot_correlation("ratio", "GII"),
    plot_correlation("Male", "HDI"), plot_correlation("Male", "UHC"), plot_correlation("ratio", "UHC"),
    ncol = 3, nrow = 2
  )

  paper_heatmap_colours <- c("#31598F", "#4575B4", "#74ADD1", "#ABD9E9", "#FAFAFA",
                             "#F1B7AA", "#E68374", "#D73027", "#B92521")
  heatmap_breaks <- seq(-1, 1, .5)
  panel_b <- suppressMessages(
    plot_heatmap(correlations, serif_family, sans_family) +
      scale_fill_gradientn(
        colours = paper_heatmap_colours, limits = c(-1, 1),
        breaks = heatmap_breaks, labels = sprintf("%.1f", heatmap_breaks), name = "Pearson r",
        guide = guide_colourbar(barwidth = grid::unit(2.25, "in"),
                                barheight = grid::unit(.24, "in"))
      )
  )

  stroke_rates <- filter(rates, cause == "Stroke")
  paired_rates <- stroke_rates %>%
    select(location, region, year, sex, HDI, MPR100) %>%
    pivot_wider(names_from = year, values_from = c(HDI, MPR100)) %>%
    filter(is.finite(HDI_2013), is.finite(HDI_2023)) %>%
    mutate(relative_change = MPR100_2023 / MPR100_2013 - 1)
  paired_ratios <- ratios %>% filter(cause == "Stroke") %>%
    select(location, region, year, FM) %>% pivot_wider(names_from = year, values_from = FM, names_prefix = "FM_") %>%
    mutate(log_change = log(FM_2023 / FM_2013))

  endpoint_theme <- panel_theme +
    theme(plot.title = element_text(size = 17, colour = ink, margin = margin(b = 12)),
          axis.text = element_text(size = 9.5),
          axis.title = element_text(size = 12),
          axis.title.x = element_text(margin = margin(t = 16)),
          plot.margin = margin(3, 9, 3, 3))

  plot_trajectory <- function(sex_name) {
    pairs <- filter(paired_rates, sex == sex_name)
    observations <- stroke_rates %>% filter(sex == sex_name, location %in% pairs$location)
    labelled <- slice_max(pairs, abs(relative_change), n = 3)
    ggplot(observations, aes(HDI, MPR100)) +
      geom_segment(data = pairs, aes(x = HDI_2013, xend = HDI_2023, y = MPR100_2013, yend = MPR100_2023,
                                     colour = region), inherit.aes = FALSE,
                   arrow = grid::arrow(length = grid::unit(.075, "in"), type = "closed"),
                   linewidth = .6, alpha = .6) +
      geom_point(aes(colour = region, shape = factor(year)), size = 2.9) +
      geom_text_repel(data = labelled, aes(x = HDI_2023, y = MPR100_2023, label = location),
                      inherit.aes = FALSE, family = sans_family, size = 3.05, seed = 31) +
      region_scale() + scale_shape_manual(values = c("2013" = 1, "2023" = 16)) +
      scale_y_continuous(breaks = seq(0, 30, 10)) + coord_cartesian(ylim = c(0, 30)) +
      labs(title = paste0(sex_name, ": paired endpoints"), x = "Human Development Index", y = "MPR (ratio × 100)") +
      endpoint_theme
  }

  ratio_breaks <- pretty(range(c(paired_ratios$FM_2013, paired_ratios$FM_2023)), n = 4)
  ratio_endpoints <- ggplot(paired_ratios, aes(FM_2013, FM_2023)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = reference_colour) +
    geom_hline(yintercept = 1, colour = grid_colour) + geom_vline(xintercept = 1, colour = grid_colour) +
    geom_point(aes(colour = region), size = 3.2) +
    geom_text_repel(data = slice_max(paired_ratios, abs(log_change), n = 3), aes(label = location),
                    family = sans_family, size = 3.05, seed = 32) +
    region_scale() + scale_x_continuous(breaks = ratio_breaks) + scale_y_continuous(breaks = ratio_breaks) +
    coord_equal(xlim = range(ratio_breaks), ylim = range(ratio_breaks)) +
    labs(title = "F/M ratio at both endpoints", x = "Female / male MPR, 2013", y = "Female / male MPR, 2023") +
    endpoint_theme

  panel_c <- wrap_plots(plot_trajectory("Female"), plot_trajectory("Male"), ratio_endpoints,
                        ncol = 3, widths = c(1, 1, 1))

  draw_panel <- function(plot, left, top, width, height) {
    grid::pushViewport(grid::viewport(x = left, y = 1 - top, width = width, height = height,
                                     just = c("left", "top")))
    grid::grid.draw(if (inherits(plot, "patchwork")) patchworkGrob(plot) else ggplotGrob(plot))
    grid::popViewport()
  }

  draw_heading <- function(letter, title, top) {
    grid::grid.text(letter, x = .033, y = 1 - top, just = "left",
                    gp = grid::gpar(fontfamily = serif_family, fontface = "bold", fontsize = 36))
    grid::grid.text(title, x = .485, y = 1 - top - .0015,
                    gp = grid::gpar(fontfamily = serif_family, fontface = "bold", fontsize = 21, col = ink))
  }

  draw_region_legend <- function() {
    regions <- names(region_colours)
    label_style <- grid::gpar(fontfamily = sans_family, fontsize = 10.5, col = ink)

    grid::pushViewport(grid::viewport(gp = label_style))
    text_widths <- grid::convertWidth(grid::stringWidth(regions), "npc", valueOnly = TRUE)
    item_widths <- text_widths + .025
    starts <- (.5 - sum(item_widths) / 2) + c(0, head(cumsum(item_widths), -1))
    grid::grid.points(x = starts, y = rep(.0245, length(regions)), pch = 16, size = grid::unit(2.6, "mm"),
                      gp = grid::gpar(col = unname(region_colours)))
    grid::grid.text(regions, x = starts + .010, y = .0245, just = "left")
    grid::popViewport()
  }

  output_directory <- file.path(mpr_dir, "paper_figure")
  dir.create(output_directory, showWarnings = FALSE)
  pdf_path <- file.path(output_directory, "Figure3_MPR_indices.pdf")
  figure_width <- 5333 / 300
  figure_height <- 6501 / 300

  draw_figure <- function() {
    grid::grid.newpage()
    draw_heading("a", "Correlations of HDI, GII and UHC with stroke MPR and its sex differences", .0155)
    draw_panel(panel_a, left = .065, top = .033, width = .882, height = .360)
    draw_heading("b", "Correlations of socioeconomic and health system indicators with stroke MPR and its sex differences", .411)
    draw_panel(panel_b, left = .060, top = .422, width = .902, height = .246)
    draw_heading("c", "Comparison of HDI, stroke MPR and its sex differences in 2013 and 2023", .678)
    draw_panel(panel_c, left = .064, top = .695, width = .91, height = .278)
    draw_region_legend()
  }

  render_figure <- function(path) {
    grDevices::cairo_pdf(filename = path, width = figure_width, height = figure_height,
                         family = sans_family, bg = "white")
    on.exit(grDevices::dev.off())
    draw_figure()
  }

  render_figure(pdf_path)

  ragg::agg_png(file.path(output_directory, "Figure3_MPR_indices.png"), width = 5333, height = 6501, units = "px", res = 300)
  tryCatch(draw_figure(), finally = grDevices::dev.off())
})
