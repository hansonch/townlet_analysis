library(tidyverse)

parser <- argparser::arg_parser("Sim parameters")

parser <- argparser::add_argument(parser, arg = "--data", type = "character", 
                       default = "./output/sims_d12p3t4r3_b1_RUES1/simdata/dirsim_d12p3t4r3_b1_RUES1_d50dg1_p3r3i4_o2z0.5_f0s0_t1_e2.csv",
                       help= "Simulated census data", short= "-d")
parser <- argparser::add_argument(parser, arg = "--env", type = "character", 
                       default = "./output/sims_d12p3t4r3_b1_RUES1/outenv/simenv_d12p3t4r3_b1_RUES1_d50dg1_p3r3i4_o2z0.5_f0s0_t1_e2.RData",
                       help= "R environment", short= "-e")

argv <- argparser::parse_args(parser)
argv 

# Load data and set out directory
load(argv$env)
df <- readr::read_csv(argv$data)


# Sink error files
error <- file(paste0(outdirs$outfiles, 'anova_', model, "_", filenm, '_stderr.txt'), open = 'a')
sink(paste0(outdirs$outfiles, 'anova_', model, "_", filenm, '_stdout.txt'), append= FALSE, type= 'output')
sink(error, append= FALSE, type= 'message')

# Fit linear model per donor and iteration
df_anova <- df %>%
  group_by(i, effect, effectscale, donor, donorid, growthrate, donor_cov, d, p, r, iter, g, o, z, f, s, t) %>%
  group_modify(~ {
    tryCatch({
      if (nrow(.x) < 2) {
        # Not enough data points to fit a model
        return(tibble(
          term = c("time", "Residuals"),
          df = NA_real_,
          sumsq = NA_real_,
          meansq = NA_real_,
          statistic = NA_real_,
          p.value = NA_real_
        ))
      }
      
      model <- aov(representation ~ time, data = .x)
      broom::tidy(model) %>%
        mutate(term = ifelse(term == "(Intercept)", "intercept", "slope"))
    }, error = function(e) {
      group_info <- paste(names(.x), .x[1,], sep = "=", collapse = ", ")
      warning(paste("Error in group:", group_info, "\nError message:", e$message))
      tibble(
        term = c("time", "Residuals"),
        df = NA_real_,
        sumsq = NA_real_,
        meansq = NA_real_,
        statistic = NA_real_,
        p.value = NA_real_
      )
    })
  }) %>%
  ungroup() %>%
  pivot_wider(names_from = term, values_from = c(df, sumsq, meansq, statistic, p.value))


# Calculate correlation between set vs. estimated growth rates
# Perform t-test

df_results <- df_anova %>%
  group_by(i, effect, effectscale, d, p, r, iter, g, o, z, f, s, t) %>%
  summarise(
    pvalue = t.test(estimate_slope[donor_cov == 1], 
                    estimate_slope[donor_cov == 0], 
                    alternative = 'two.sided')$p.value,
    tstat = t.test(estimate_slope[donor_cov == 1], 
                   estimate_slope[donor_cov == 0], 
                   alternative = 'two.sided')$statistic[["t"]],
    Spearman = cor(estimate_slope, growthrate, method = 'spearman'),
    Pearson = cor(estimate_slope, growthrate, method = 'pearson')
  )

print(paste0('Saving frequentist anova benchmark to', outdirs$outbench))

write_csv(df_anova, paste0(outdirs$outbench, "dirsim_anova_models_", model, '_', filenm, ".csv"))
write_csv(df_results, paste0(outdirs$outbench, "dirsim_anova_results_", model, '_', filenm, ".csv"))

sink(NULL, type = 'message')
sink(NULL, type = 'output')
