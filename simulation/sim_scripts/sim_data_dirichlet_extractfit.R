library(tidyverse)
library(argparser)
library(rstan)

parser <- argparser::arg_parser("Sim_parameters")

parser <- argparser::add_argument(parser, arg = "--model", type = "character", default =  "testsim", 
                       help= "Model name to be used to generate out directory and file names", short= "-m")

parser <- argparser::add_argument(parser, arg = "--village", type = "character", default =  "./fig4_lead/fits/lead_d38p1t3r3_day2_lead/lead_d38p1t3r3_day2_lead.RDS", 
                       help= "Village dirichlet model output RDS", short= "-v")

argv <- argparser::parse_args(parser)

outdir <- paste0('./output/sims_', argv$model, '/')
TAF::mkdir(outdir)

# Read model output RDS
village <- readRDS(argv$village)

# Extract data & summary statistics

df_census <- village$data
df_sumstat <- rstan::summary(village$fit)$summary |> as.data.frame()
df_sumstat <- df_sumstat[!startsWith(rownames(df_sumstat), 'post'), 'mean', drop = FALSE]

alt_donors <- village$alt_baseline

##Parameter data set up
df_draws <- as.data.frame(village$fit)
df_draws <- df_draws[, !startsWith(colnames(df_draws), 'post')]

# SD of all betas 
sd_betas <- unlist(df_draws[,startsWith(colnames(df_draws), 'beta[')]) |> sd()

# Fit normal for treatment effects
if (length(village$treatcol) == 1) {
  df_beta <- unlist(df_draws[, startsWith(colnames(df_draws), 'tau_d')])
  fit <- MASS::fitdistr(df_beta, densfun = "normal")
} else {
  fit <- 'notreat'
}

print(paste0('Saving:', outdir, "modeldata_", argv$model, ".RData"))
model = argv$model
save(df_sumstat, df_draws, df_census, sd_betas, outdir, model, fit, alt_donors, file= paste0(outdir, "data_", model, ".RData"))
