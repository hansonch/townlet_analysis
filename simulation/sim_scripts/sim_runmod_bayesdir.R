library(tidyverse)
# source('./Village.R')
# Change this to load my package library instead of sourcing script when package is built
source('./village_growth/Village.R')
# source('../../village_growth/Village.R')

parser <- argparser::arg_parser("Sim parameters")
parser <- argparser::add_argument(parser, arg = "--data", type = "character", 
                                  default = "./output/sims_testsim/simdata/dirsim_testsim_d50dg1_p3r3i10_o2z0.5_f0s0_t0.5_e0.15.csv",
                                  help= "Simulated census data", short= "-d")

parser <- argparser::add_argument(parser, arg = "--env", type = "character", 
                                  default = "./output/sims_testsim/outenv/simenv_testsim_d50dg1_p3r3i10_o2z0.5_f0s0_t0.5_e0.15.RData",
                                  help= "R environment", short= "-e")
parser <- argparser::add_argument(parser, arg = "--iter", type = "character",
                                  default = 9, help= "simulation iteration", short= "-i")
argv <- argparser::parse_args(parser)
argv 

load(argv$env)


filenm <- sub("(i)(\\d+)", paste0("\\1", argv$iter, "-", "\\2"), filenm)


# Sink error files
error <- file(paste0(outdirs$outfiles, 'bayesdir_', model, "_", filenm, '_stderr.txt'), open = 'a')
sink(paste0(outdirs$outfiles, 'bayesdir_', model, "_", filenm, '_stdout.txt'), append= FALSE, type= 'output')
sink(error, append= FALSE, type= 'message')

df <- readr::read_csv(argv$data)
df <- df[df$i == as.numeric(argv$i),]
df <- df |> rename(treatment_dose=treat_dose)
readr::write_csv(df, paste0(outdirs$outdata, 'temp_dirbayes_data_', filenm))


if(any(fit == 'notreat')) {

  # Fit model 
  simvill <- init_village(datapath = paste0(outdirs$outdata, 'temp_dirbayes_data_', filenm), 
                          outdir = outdirs$outbench, 
                          name=paste0('bayesdir_', model, '_', filenm), 
                          normalize=FALSE,
                          alldonors=TRUE, 
                          sim=TRUE, 
                          model='~donor_cov')  
  
  file.remove(paste0(outdirs$outdata, 'temp_dirbayes_data_', filenm))
  
  simvill <- run_model(village=simvill, cores=4, chains = 4, comp = 1, ppck=FALSE)
  
  # Calculate growthrate correlation
  df_results <- simvill$df_growtheffect |> select(-donorid)
  df_results$fit_b0 <- simvill$summary_params$mean[startsWith(simvill$summary_params$paramname, 'beta0[')]
  
  df <- merge(df, df_results)
  
  gr_column <- colnames(df)[startsWith(colnames(df), "gr_")]
  df <- df |> rename(fit_growthrate = !!gr_column)
  df_results <- df |> 
    select(-replicate, -time, -representation) %>%
    distinct() |> 
    mutate(beta0=growthrate-donor_cov*effect)
  
  
  df_results <- df_results |> 
    group_by(across(!c(donorid, donor, sim_donorid, growthrate, fit_b0, beta0, donor_cov, fit_growthrate))) |> 
    summarise(Spearman_gr = round(cor(fit_growthrate, growthrate, method = 'spearman'), 2),
              Pearson_gr = round(cor(fit_growthrate, growthrate, method = 'pearson'), 2),
              Spearman_b0 = round(cor(fit_b0, beta0, method = 'spearman'), 2),
              Pearson_b0 = round(cor(fit_b0, beta0, method = 'pearson'), 2))
              
  # Calculate lfsr
  draws <- rstan::extract(simvill$fit, pars= 'beta[1,1]', permuted=FALSE) %>% as.list()
  
  df_results$pos <- length(draws[draws > 0])/length(draws)
  df_results$neg <- length(draws[draws < 0])/length(draws)
  df_results$zero <- length(draws[draws == 0])/length(draws)
  
  pos_lfsr <- round(length(draws[draws >= 0])/length(draws), 2)
  neg_lfsr <- round(length(draws[draws <= 0])/length(draws), 2)
  
  df_results$lfsr <- min(pos_lfsr, neg_lfsr)
  
  # Model metrics
  df_results$divergent <- simvill$num_divergent
  df_results$treedepth <- simvill$num_maxtreedepth
  df_results$min_ebfmi <- round(min(simvill$bfmi), 2)
  df_results$rhat_1.01 <- length(simvill$summary_params$Rhat[!is.na(simvill$summary_params$Rhat) & simvill$summary_params$Rhat > 1.01])
  df_results$min_ESS <- round(min(simvill$summary_params$n_eff[!is.na(simvill$summary_params$n_eff)]), 2)
  df_results$ppck <- simvill$ppck_ratio
} else {
  # Fit model 
  simvill <- init_village(datapath = paste0(outdirs$outdata, 'temp_dirbayes_data_', filenm), 
                          outdir = outdirs$outbench, 
                          name=paste0('bayesdir_', model, '_', filenm), 
                          normalize=FALSE,
                          alldonors=TRUE, 
                          sim=TRUE, 
                          model='~treatment_dose')  
  
  file.remove(paste0(outdirs$outdata, 'temp_dirbayes_data_', filenm))
  
  simvill <- run_model(village=simvill, cores=4, chains = 4, comp = 1, ppck=FALSE)
  
  # Calculate growthrate correlation
   
  df_results <- simvill$df_growtheffect |> select(-donorid)
  df_results$fit_b0 <- simvill$summary_params$mean[startsWith(simvill$summary_params$paramname, 'beta0[')]
  df_results$fit_beta_tr <- simvill$summary_params$mean[startsWith(simvill$summary_params$paramname, 'beta_treat')]
  df <- merge(df, df_results)
  
  gr_column <- colnames(df)[startsWith(colnames(df), "gr_")]
  df <- df |> rename(fit_growthrate = !!gr_column)
  df_results <- df |>
    select(-replicate, -time, -representation) %>%
    distinct() |>
    mutate(beta0=growthrate-donor_cov*effect)
  
  # Calculate lfsr
  param_names <- rstan::extract(simvill$fit, permuted = FALSE)
  all_params <- dimnames(param_names)[[3]]
  
  # 2. Find names starting with 'beta_treat'
  beta_params <- all_params[startsWith(all_params, "beta_treat")]
  
  # 3. Extract draws for those parameters
  # Extract matching parameters (3D array: iter x chain x param)
  draws_array <- rstan::extract(simvill$fit, pars = beta_params, permuted = FALSE)
  
  # Reshape to 2D: [iterations * chains, parameters]
  n_iter <- dim(draws_array)[1]
  n_chains <- dim(draws_array)[2]
  n_param <- dim(draws_array)[3]
  
  # Preallocate matrix to store draws
  reshaped_mat <- matrix(NA, nrow = n_iter * n_chains, ncol = n_param)
  
  # Combine all chains for each parameter
  for (i in seq_len(n_param)) {
    param_draws <- draws_array[, , i]  # matrix [iterations x chains]
    reshaped_mat[, i] <- as.vector(param_draws)  # stack columns (chains)
  }
  
  # Assign parameter names
  colnames(reshaped_mat) <- dimnames(draws_array)[[3]]
  
  # Convert to data frame
  df_draws <- as.data.frame(reshaped_mat)
  
  
  stats <- df_draws %>%
    map_df(function(draws) {
      pos_prop <- mean(draws > 0)
      neg_prop <- mean(draws < 0)
      zero_prop <- mean(draws == 0)
      
      pos_lfsr <- round(mean(draws >= 0), 2)
      neg_lfsr <- round(mean(draws <= 0), 2)
      lfsr <- min(pos_lfsr, neg_lfsr)
      
      tibble(pos = pos_prop, neg = neg_prop, zero = zero_prop, lfsr = lfsr)
    })
  
  # Bind these columns to the existing df_results
  readr::write_csv(df_results, paste0(outdirs$outbench, "bayesdir_allresults_", model, '_', filenm, ".csv"))
  df_results <- df_results |> select(-treatment_dose, -beta0) |> distinct()
  
  df_results <- df_results |> select(-growthrate, -fit_growthrate1, -fit_growthrate2, -fit_growthrate3, -fit_b0) |> distinct()
  df_results <- df_results[order(df_results$donorid),] 
  rownames(df_results) <- NULL
  df_results <- bind_cols(df_results, stats)

  
  # Model metrics
  df_results$divergent <- simvill$num_divergent
  df_results$treedepth <- simvill$num_maxtreedepth
  df_results$min_ebfmi <- round(min(simvill$bfmi), 2)
  df_results$rhat_1.01 <- length(simvill$summary_params$Rhat[!is.na(simvill$summary_params$Rhat) & simvill$summary_params$Rhat > 1.01])
  df_results$min_ESS <- round(min(simvill$summary_params$n_eff[!is.na(simvill$summary_params$n_eff)]), 2)
  df_results$ppck <- simvill$ppck_ratio

}
  
# Save files
print(paste0('Saving Bayesian Dirichlet benchmark to', outdirs$outbench))

readr::write_csv(df_results, paste0(outdirs$outbench, "bayesdir_results_", model, '_', filenm, ".csv"))

sink(NULL, type = 'message')
sink(NULL, type = 'output')

