library(tidyverse)

parser <- argparser::arg_parser("Sim parameters")

parser <- argparser::add_argument(parser, arg = "--data", type = "character", 
                       default = "./output/sims_testsim/simdata/dirsim_testsim_d50dg1_p3r3i10_o2z0.5_f0s0_t0.5_e0.15.csv",
                       help= "Simulated census data", short= "-d")
parser <- argparser::add_argument(parser, arg = "--env", type = "character", 
                       default = "./output/sims_testsim/outenv/simenv_testsim_d50dg1_p3r3i10_o2z0.5_f0s0_t0.5_e0.15.RData",
                       help= "R environment", short= "-e")

argv <- argparser::parse_args(parser)
argv 

# Load data and set out directory
load(argv$env)
df <- readr::read_csv(argv$data)

# Sink error files
error <- file(paste0(outdirs$outfiles, 'ege_', model, "_", filenm, '_stderr.txt'), open = 'a')
sink(paste0(outdirs$outfiles, 'ege_', model, "_", filenm, '_stdout.txt'), append= FALSE, type= 'output')
sink(error, append= FALSE, type= 'message')

if(any(fit == 'notreat')) {
  # Scale time to get growthrate in /day units
  timediff = 1
  
  df$time <- df$time * timediff
  df$n <- df$representation 
  
  # Calculate ege growthrates
  ## growth rate per time interval then average rates
  df_ege <- df %>%
    group_by(i, effect, donor, replicate) %>%
    arrange(time) %>%
    mutate(
      ege_growth_rate = log(lead(n) / n),  # Calculate ratio of next count to current count
      ege_growth_rate = ifelse(lead(time) - time == timediff, (ege_growth_rate/timediff), NA),
      time_start = time,
      time_end = lead(time), 
    ) %>%
    filter(!is.na(ege_growth_rate)) %>%  # Remove rows with NA growth rate
    select(i, effect, effectscale, donor, donorid, growthrate, donor_cov, d, p, r, iter, g, o, z, f, s, t, time_start, time_end, ege_growth_rate)
  
  df_ege_gr <- df_ege |> 
    group_by(i, effect, effectscale, d, p, r, iter, g, o, z, f, s, t, donor, donorid, donor_cov, growthrate) |> 
    summarise(ege_gr=mean(ege_growth_rate))
  
 
  
  ## averaged growthrates
  df_results <- df_ege_gr %>%
    group_by(i, effect, effectscale, d, p, r, iter, g, o, z, f, s, t) %>%
    summarise(
      pvalue = t.test(ege_gr[donor_cov == 1], 
                      ege_gr[donor_cov == 0], 
                      alternative = 'two.sided')$p.value,
      tstat = t.test(ege_gr[donor_cov == 1], 
                     ege_gr[donor_cov == 0], 
                     alternative = 'two.sided')$statistic[["t"]],
      Spearman = cor(ege_gr, growthrate, method = 'spearman'),
      Pearson = cor(ege_gr, growthrate, method = 'pearson')
    )
} else {
  timediff = 1
  
  df$time <- df$time * timediff
  df$n <- df$representation 
  
  # Calculate ege growthrates
  ## growth rate per time interval then average rates
  df_ege <- df %>%
    group_by(i, effect, donor, beta_tr, replicate, treat_dose) %>%
    arrange(time) %>%
    mutate(
      ege_growth_rate = log(lead(n) / n),  # Calculate ratio of next count to current count
      ege_growth_rate = ifelse(lead(time) - time == timediff, (ege_growth_rate/timediff), NA),
      time_start = time,
      time_end = lead(time), 
    ) %>%
    filter(!is.na(ege_growth_rate)) %>%  # Remove rows with NA growth rate
    select(i, effect, effectscale, donor, donorid, growthrate, donor_cov, treat_dose, replicate, d, p, r, iter, g, o, z, f, s, t, time_start, time_end, ege_growth_rate) |> 
    ungroup()
  
  df_ege_gr <- df_ege |> 
    group_by(i, effect, effectscale, d, p, r, iter, g, o, z, f, s, t, donor, donorid, donor_cov, treat_dose, growthrate, beta_tr) |> 
    summarise(ege_gr=mean(ege_growth_rate)) |> 
    ungroup()
  
  df_summary <- df_ege_gr |>
    select(i, effect, effectscale, d, p, r, iter, g, o, z, f, s, t, donor, donorid, donor_cov, beta_tr) |>
    distinct()
  
  grouped_data <- df_ege_gr %>%
    group_by(i, effect, effectscale, d, p, r, iter, g, o, z, f, s, t) %>%
    group_split()
  
  # Step 2: Run the model and contrasts per group
  contr_gr_emm_all <- map_dfr(grouped_data, function(group_df) {
    # Ensure treat_dose is numeric
    group_df$treat_dose <- as.numeric(group_df$treat_dose)
    
    # Fit model
    model <- tryCatch(aov(ege_gr ~ donor * treat_dose, data = group_df), error = function(e) return(NULL))
    if (is.null(model)) return(NULL)
    
    # Run emmeans only for specified doses
    emms <- emmeans::emmeans(model, ~ donor) #, at = list(treat_dose = c(0.3, 1)))
    
    # Contrast donors vs average
    contrast_df <- emmeans::contrast(emms, method = "eff") %>%
      summary(infer = TRUE, adjust = "bonferroni") %>%
      as.data.frame()
    
    # Clean donor name
    contrast_df$donor <- gsub(" effect", "", contrast_df$contrast)
    
    # Add identifying group variables (from first row of group)
    contrast_df <- contrast_df %>%
      mutate(
        i = group_df$i[1],
        significance_label = case_when(
          p.value < 0.001 ~ "***",
          p.value < 0.01  ~ "**",
          p.value < 0.05  ~ "*",
          TRUE            ~ ""
        )
      )
    
    return(contrast_df)
  })
  
  df_results <- df_summary %>%
    left_join(contr_gr_emm_all, by = c("i", "donor"))
  
  df_results <- df_results %>%
    arrange(i, donorid) %>%
    as.data.frame()  # in case it's a tibble
  
  rownames(df_results) <- NULL
  
  df_results$model <- 'EGE+ANOVA'

}

print(paste0('Saving ege benchmark to', outdirs$outbench))

write_csv(df_ege, paste0(outdirs$outbench, "dirsim_ege_models_", model, '_', filenm, ".csv"))
write_csv(df_results, paste0(outdirs$outbench, "dirsim_ege_results_", model, '_', filenm, ".csv"))

sink(NULL, type = 'message')
sink(NULL, type = 'output')
