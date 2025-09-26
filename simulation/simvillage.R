simvillage <- function(model="16pdel_w1p3r3", 
                       donors=c(25, 50, 75, 100),
                       psg=c(1,2,3,4,5), 
                       reps=c(1,2,3,4,5), 
                       iter=100, 
                       effect=c(0, 0.1, 0.25, 0.5, 0.75, 1, 1.5, 2), 
                       dg_all=1, 
                       dg_outslow=0.75, 
                       dg_outfast=1.5, 
                       out_fast=0, 
                       out_slow=0, 
                       tech=1, 
                       cores = 1,
                       version = 'dir', #'dir', 'both',
                       outdir = '/u/home/h/hansonc/project-hjp/cellvillage/growthrate/',
                       runid = 'sim1'
                       ) {
  
  # Check for census/model fit for Dirichlet sims
  if (version == 'dir' | version == 'both') {
    rds = paste0(outdir, model, ".RDS") 
    
    if (!file.exists(rds)) {
      stop(paste0("Village model" , outdir, model,".RDS file does not exist. Existing files: ", ))
    }
    
    len_params <- sapply(list(donors, psg, reps, iter, effect, dg_all, dg_outslow, dg_outfast, out_fast, out_slow, tech), length)
    sim <- ifelse(any(len_params > 1), TRUE, FALSE)
  }
  
  
  # Create config list
  config <- list(
    MODEL = as.character(model),
    RDS = as.character(rds),
    DONORS = as.list(as.integer(donors)),
    PSG = as.list(psg),
    REPS = as.list(as.integer(reps)),
    I = as.list(as.integer(1:iter)),
    ITER = as.list(as.integer(iter)),
    EFFECT = as.list(effect),
    DG_ALL = as.list(dg_all),
    DG_OUTSLOW = as.list(dg_outslow),
    DG_OUTFAST = as.list(dg_outfast),
    OUT_FAST = as.list(as.integer(out_fast)),
    OUT_SLOW = as.list(as.integer(out_slow)),
    TECH = as.list(tech)#,
    # SIM = sim
  )
  
  round_numbers <- function(x) {
      if (is.numeric(x)) {
          if (abs(x - round(x)) < .Machine$double.eps^0.5) {
              return(as.integer(x))
          }
      }
      if (is.list(x)) {
          return(lapply(x, round_numbers))
      }
      return(x)
  }
  
  config <- round_numbers(config)

  # Write config to YAML file
  filenm <- paste0(outdir, "config_", runid, ".yaml")
  yaml::write_yaml(config, filenm)

  # Prepare Snakemake command
  cmd <- paste(
    "cd ", outdir, "&&",
    "snakemake",
    "--cores ", cores,
    "--snakefile village_growth/sim_scripts/sim_village_snakefile.smk", 
    "--configfile ", filenm
  )
  
  # Run Snakemake
  system(cmd)
}
