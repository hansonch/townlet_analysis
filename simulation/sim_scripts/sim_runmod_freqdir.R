library(tidyverse)

parser <- argparser::arg_parser("Sim parameters")

parser <- argparser::add_argument(parser, arg = "--data", type = "character", 
                                  default = "./output/sims_testsim/simdata/dirsim_testsim_d10dg1_p3r3i10_o2z0.5_f0s0_t1_e0.4.csv",
                                  help= "Simulated census data", short= "-d")
parser <- argparser::add_argument(parser, arg = "--env", type = "character", 
                                  default = "./output/sims_testsim/outenv/simenv_testsim_d10dg1_p3r3i10_o2z0.5_f0s0_t1_e0.4.RData",
                                  help= "R environment", short= "-e")

argv <- argparser::parse_args(parser)
argv 

# Load data and set out directory
load(argv$env)
df <- readr::read_csv(argv$data)


# Sink error files
error <- file(paste0(outdirs$outfiles, 'freqdir_', model, "_", filenm, '_stderr.txt'), open = 'a')
sink(paste0(outdirs$outfiles, 'freqdir_', model, "_", filenm, '_stdout.txt'), append= FALSE, type= 'output')
sink(error, append= FALSE, type= 'message')

# Set up donor/sim information for results df
df_donor <- df |> 
  select(-replicate, -time, -representation) |> 
  distinct()

duplicated_rows <- do.call("rbind", replicate(simparams$i, df_donor[nrow(df_donor),], simplify = FALSE))
duplicated_rows$i <- 1:simparams$i
duplicated_rows[,c('donor', 'donorid', 'growthrate', 'donor_cov')] <- NA   
df_donor <- rbind(df_donor, duplicated_rows)

D = simparams$d
data <- df |> 
  select(i, effect, time, replicate, donor, representation) |> 
  pivot_wider(names_from = donor, values_from = representation)


# Fitting frequentist Dirichlet
df_freqdir <- data |> 
  group_by(i, effect) |> 
  group_modify(~ {
    # Set up data
    response_data <- .x[, !(colnames(.x) %in% c("time", "replicate"))]
    pred_data <- .x[, c("time", "replicate")]
    
    print(response_data)
    print(pred_data)
    
    if (nrow(response_data) == 0) {
      return(data.frame(value = NA_real_, param = NA_character_, donor = NA_real_))
    }
    
    # Fit model
    result <- tryCatch({
      
      smp <- DirichletReg::DR_data(response_data, 
                                   base = D)
      fit <- DirichletReg::DirichReg(
        formula = smp ~ time | 1, 
        data = pred_data, 
        model = 'alternative'
      )
    
      print(str(smp))
      # Extract fit parameters
      params <- unlist(coef(fit)) |> as.data.frame()
      
      params$param <- rownames(params)
      print(params)
      
      params <- params |> 
        mutate(donor = str_extract(param, "d\\d+")) |> 
        mutate(param = str_replace(param, ".*Intercept.*", "Intercept")) |> 
        mutate(param = str_replace(param, ".*time.*", "time")) |> 
        rename(value = `unlist(coef(fit))`)
      params <- params |> add_row(value= c(0,0), param=c('Intercept', 'time'), donor = rep(setdiff(paste0('d', 1:D), unique(params$donor)),2))
      params <- params[order(params$donor),]
      rownames(params) <- NULL
      params$param[is.na(params$donor)] <- 'overdispersion'
      params <- as.data.frame(params)
      print(params)
      
    }, error = function(e) {
      warning(paste("Error in group:", paste(names(.y), .y, sep = "=", collapse = ", "), "\nError message:", e$message))
      data.frame(value = NA_real_, param = NA_character_, donor = NA_real_)
    })
      
    return(result)
  })

df_freqdir <- merge(df_freqdir, df_donor)

# Calculate correlation/run t-test
df_results <- df_freqdir[df_freqdir$param == 'time', ]

df_results <- df_results %>%
  group_by(i, effect, effectscale, d, p, r, iter, g, o, z, f, s, t) |> 
  summarise(
    pvalue = t.test(value[donor_cov == 1], 
                    value[donor_cov == 0], 
                    alternative = 'two.sided')$p.value,
    tstat = t.test(value[donor_cov == 1], 
                   value[donor_cov == 0], 
                   alternative = 'two.sided')$statistic[["t"]],
    Spearman = cor(value, growthrate, method = 'spearman'),
    Pearson = cor(value, growthrate, method = 'pearson')
  )

print(paste0('Saving frequentist dirichlet benchmark to', outdirs$outbench))

write_csv(df_freqdir, paste0(outdirs$outbench, "dirsim_freqdir_models_", model, '_', filenm, ".csv"))
write_csv(df_results, paste0(outdirs$outbench, "dirsim_freqdir_results_", model, '_', filenm, ".csv"))

sink(NULL, type = 'message')
sink(NULL, type = 'output')
