library(tidyverse)

parser <- argparser::arg_parser("Sim parameters")
parser <- argparser::add_argument(parser, arg = "--outdir", type = "character", 
                                  default = "./output/sims_testsim/bench/",
                                  help= "Out directory", short= "-o")
parser <- argparser::add_argument(parser, arg = "--model", type = "character", 
                                  default = 'd50dg1_p3r3i10-10_o2z0.5_f0s0_t1_e0.15',
                                  help= "model name", short= "-e")
parser <- argparser::add_argument(parser, arg = "--env", type = "character", 
                                  default = "./output/sims_testsim/outenv/simenv_testsim_d50dg1_p3r3i10_o2z0.5_f0s0_t1_e0.15.RData",
                                  help= "R environment", short= "-e")
argv <- argparser::parse_args(parser)
argv

load(argv$env)
source("./village_growth/sim_scripts/sim_func_bench.R") # bench_functions_v2.R")

model <- argv$model
outdir <- argv$outdir

setwd(outdir)

# Cutoffs for defining tp/fn/fp/tn
cutoff <- c(0, 0.001, 0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.000001)


#%%%%%%%%%%%%%%% RUN MERGE (BAYESIAN) %%%%%%%%%%%%%%
####################################################

# Bayesian sim result files to merge
mod <- 'bayes'
files <- list.files(path = "./", 
                    pattern = "^bayesdir_results", 
                    full.names = TRUE)


if (length(files) > 1) {
  if(any(fit == 'notreat')) {
    
    df <- read.csv(files[1])
    
    # merge all sim results
    df <- rbind_simresults(df, files, mod)
    
    # Separate positive and zero effect results
    df0 <- df[df$effect == 0, ]
    df <- df[df$effect != 0, ]
    
    # Positive effect: define tp/fn 
    df <- df |>
      dplyr::bind_cols(purrr::map_dfc(cutoff, function(cut) {
        tibble(
          !!paste0("tp_", cut) := case_when(
            df$lfsr <= cut &  df$pos > df$neg ~ 1,
            df$lfsr > cut | df$pos < df$neg ~ 0
          ),
          !!paste0("fn_", cut) := case_when(
            df$lfsr <= cut &  df$pos > df$neg ~ 0,
            df$lfsr > cut | df$pos < df$neg ~ 1
          )
        )
      }))
    
    # Positive effect: effect level sensitivity
    df_effsens <- sensitivity_eff(df)
    
    
    # Zero effect: fp/tn
    df0 <- df0 |>
      dplyr::bind_cols(purrr::map_dfc(cutoff, function(cut) {
        tibble(
          !!paste0("fp_", cut) := case_when(
            df0$lfsr <= cut ~ 1,
            df0$lfsr > cut ~ 0
          ),
          !!paste0("tn_", cut) := case_when(
            df0$lfsr <= cut ~ 0,
            df0$lfsr > cut ~ 1
          )
        )
      }))
    # Initiate FDR/all effect sensitivity df
    df_fdr <- init_fdr_df(df0, df_effsens)
    
    # calculate FDR
    df_fdr <- calc_fdr(df_fdr, cutoff)
    
    # Zero effect: specificity
    df_spec <- calc_specificity(df0)
    
    save(df, df0, df_effsens, df_fdr, df_spec, cutoff, file= paste0('./allbench_bayes_dirsim_', model, '.RData'))
    
  } else{
    df <- read.csv(files[1])
    
    # merge all sim results
    df <- rbind_simresults(df, files, mod)
    
    # Separate positive and zero effect results
    df0 <- df[df$beta_tr == 0, ]
    df <- df[df$beta_tr != 0, ]
    
    # Positive effect: define tp/fn 
    df <- df |> 
      dplyr::bind_cols(purrr::map_dfc(cutoff, function(cut) {
        tibble(
          !!paste0("tp_", cut) := case_when(
            df$lfsr <= cut &  df$beta_tr > 0 & df$pos > df$neg ~ 1,
            df$lfsr <= cut &  df$beta_tr < 0 & df$pos < df$neg ~ 1,
            df$lfsr > cut ~ 0,
            df$lfsr <= cut &  df$beta_tr > 0 & df$neg > df$pos ~ 0,
            df$lfsr <= cut &  df$beta_tr < 0 & df$pos > df$neg ~ 0,
            
          ),
          !!paste0("fn_", cut) := case_when(
            df$lfsr <= cut &  df$beta_tr > 0 & df$pos > df$neg ~ 0,
            df$lfsr <= cut &  df$beta_tr < 0 & df$pos < df$neg ~ 0,
            df$lfsr > cut ~ 1, 
            df$lfsr <= cut &  df$beta_tr > 0 & df$neg > df$pos ~ 1,
            df$lfsr <= cut &  df$beta_tr < 0 & df$pos > df$neg ~ 1,
          )
        )
      }))
    
    # Positive effect: effect level sensitivity
    df_effsens <- sensitivity_eff(df)
    
    
    # Zero effect: fp/tn
    df0 <- df0 |>
      dplyr::bind_cols(purrr::map_dfc(cutoff, function(cut) {
        tibble(
          !!paste0("fp_", cut) := case_when(
            df0$lfsr <= cut ~ 1,
            df0$lfsr > cut ~ 0
          ),
          !!paste0("tn_", cut) := case_when(
            df0$lfsr <= cut ~ 0,
            df0$lfsr > cut ~ 1
          )
        )
      }))
    # Initiate FDR/all effect sensitivity df
    df_fdr <- init_fdr_df(df0, df_effsens)
    
    # calculate FDR
    df_fdr <- calc_fdr(df_fdr, cutoff)
    
    # Zero effect: specificity
    df_spec <- calc_specificity(df0)
    
    save(df, df0, df_effsens, df_fdr, df_spec, cutoff, file= paste0('./allbench_bayes_dirsim_', model, '.RData'))
  }
}
