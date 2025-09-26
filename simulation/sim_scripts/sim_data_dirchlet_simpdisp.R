library(tidyverse)

parser <- argparser::arg_parser("Sim parameters")

parser <- argparser::add_argument(parser, 
                       arg = "--rdata", 
                       type = "character", 
                       default = './output/sims_testsim/data_testsim.RData',
                       help= "RData from previous sim rule", 
                       short= "-d") 
parser <- argparser::add_argument(parser, 
                       arg = "--donors", 
                       type = "integer", 
                       default = 50,
                       help= "Number of donors to simulate", 
                       short= "-n")
parser <- argparser::add_argument(parser, 
                       arg = "--psg", 
                       type = "integer", 
                       default = 3,
                       help= "Number of sample time points to simulate", 
                       short= "-p")
parser <- argparser::add_argument(parser, 
                       arg = "--reps", 
                       type = "integer", 
                       default = 3,
                       help= "Number of replicates to simulate", 
                       short= "-r")
parser <- argparser::add_argument(parser, 
                       arg = "--iter", 
                       type = "integer", 
                       default = 10,
                       help= "Number of simluted experiments", 
                       short= "-i")
parser <- argparser::add_argument(parser, 
                       arg = "--effect", 
                       type = "double",
                       default = 0.15,
                       help= "Scale effect size", 
                       short= "-e")
parser <- argparser::add_argument(parser, 
                       arg = "--dg_all", 
                       type = "double", 
                       default = 1,
                       help= "Scale all donors growth (<1 narrower range of growth, >1 wider range of growth between donors", 
                       short= "-g")
parser <- argparser::add_argument(parser, 
                       arg= "--dg_outfast", 
                       type = "double", 
                       default = 2,
                       help= "Scale faster outlier donors growth (>1)",
                       short= "-o")
parser <- argparser::add_argument(parser, 
                       arg= "--dg_outslow", 
                       type = "double", 
                       default = 0.5,
                       help= "Scale slow outlier donors growth (<1)",
                       short= "-z")
parser <- argparser::add_argument(parser, 
                       arg = "--out_fast", 
                       type = "integer", 
                       default = 0,
                       help= "Number of fast outlier donors", 
                       short= "-f")
parser <- argparser::add_argument(parser, 
                       arg = "--out_slow", 
                       type = "integer", 
                       default = 0,
                       help= "Number of slow outlier donors", 
                       short= "-s")
parser <- argparser::add_argument(parser, 
                       arg = "--tech", 
                       type = "double", 
                       default = 1,
                       help= "Scale technical variation", 
                       short= "-t")

argv <- argparser::parse_args(parser)
print(argv)

# Set sim parameters and load data
load(argv$rdata)

simparams <- list(d = argv$donors,
                  p = argv$psg,
                  r = argv$reps,
                  i = argv$iter,
                  e = argv$effect, 
                  eff = argv$effect,
                  g = argv$dg_all,
                  o = argv$dg_outfast,
                  z = argv$dg_outslow,
                  f= argv$out_fast,
                  s= argv$out_slow,
                  t= argv$tech,
                  N = argv$reps*argv$psg
)

                  
# Set up out directories 
filenm <- paste0('d', simparams$d, 'dg', simparams$g, '_p', simparams$p, 'r', simparams$r, 'i', simparams$i, '_o', 
                 simparams$o, 'z', simparams$z, '_f', simparams$f, 's', simparams$s, '_t', simparams$t, '_e', simparams$e)

outdirs <- list(outdir = outdir, 
                outdata = paste0(outdir, 'simdata/'),
                outfiles = paste0(outdir, 'outfiles/'),
                outenv = paste0(outdir, 'outenv/'),
                outbench = paste0(outdir, 'bench/')
                )

lapply(outdirs, function(dir) {
  path <- TAF::mkdir(dir)
  })

# Sink stdout/stderr files

error <- file(paste0(outdirs$outfiles, model, "_", filenm, '_stderr.txt'), open = 'a')
sink(paste0(outdirs$outfiles, model, "_", filenm, '_stdout.txt'), append=FALSE, type= 'output')
sink(error, append=FALSE, type= 'message')


# original experiment parameters
D = length(unique(df_census$donor))
R = max(df_census$replicate)

# Set up sim df
df <- data.frame(i = rep(1:simparams$i, each=simparams$d), 
                 effect = simparams$eff,
                 effectscale = simparams$e,
                 d = simparams$d,
                 p = simparams$p,
                 r = simparams$r,
                 iter = simparams$i, 
                 g = simparams$g,
                 o = simparams$o,
                 z = simparams$z,
                 f= simparams$f,
                 s= simparams$s,
                 t= simparams$t,
                 donor = rep(1:simparams$d, times=simparams$i),
                 donorid = rep(1:simparams$d, times=simparams$i),
                 outlier_scale = 1
                 )
# samp_donors <- c(1:7,9:(D-1))
samp_donors <- c(1:2,4:6,9,11)

# Set donor id (including outlier donors)
if(simparams$d == D & simparams$f == 0 & simparams$s == 0) {
  df$sim_donorid <- rep(1:simparams$d, times=simparams$i)
} else {
  # sample new donors
  donorid <- matrix(sample(samp_donors, (simparams$d-1)*simparams$i, replace = TRUE), nrow = (simparams$d-1), ncol = simparams$i)
  donorid <- rbind(donorid, rep(D, each=simparams$i))
  donorid <- as.data.frame(donorid)
  colnames(donorid) <- 1:simparams$i
  donorid$donor <- 1:simparams$d
  donorid <-pivot_longer(donorid, cols=!c(donor), names_to = "i", values_to = 'sim_donorid')
  
  df <- merge(df, donorid)
  df <- df[order(df$i, df$donor),]
  
  rownames(df) <- NULL
  # extract outlier donor id 
  donnum <- function(x) {
    str_extract(x, "\\d+") |> as.numeric()
  }
  
  print('set fast outlier donors')
  # set fast outlier donors
  if (simparams$f != 0) {
    df_beta0 <- subset(df_sumstat, startsWith(rownames(df_sumstat), 'beta0['))
    df_beta0 <- df_beta0[order(df_beta0$mean, decreasing = TRUE),]
    outdonors_f <- df_beta0[1:simparams$f]
    outdonors_f <- lapply(names(outdonors_f), donnum) |> unlist()
    df <- df |> 
      group_by(i) |> 
      mutate(sim_donorid = if_else(donor <= simparams$f,
                               outdonors_f[donor],
                               donorid),
             outlier_scale = if_else(donor <= simparams$f,
                                     simparams$o,
                                     1)) |> 
      ungroup()
  }
  
  print('set slow outlier donors')
  # set slow outlier donors  
  if (simparams$s != 0) {
    df_beta0 <- subset(df_sumstat, startsWith(rownames(df_sumstat), 'beta0['))
    df_beta0 <- df_beta0[order(df_beta0$mean, decreasing = FALSE),]
    
    outdonors_s <- df_beta0[1:simparams$s]
    outdonors_s <- lapply(names(outdonors_s), donnum) |> unlist()
    if (simparams$f !=0) {
      outdonors_s <- c(rep(NA, times=simparams$f), outdonors_s)
    }
    df <- df |> 
      group_by(i) |> 
      mutate(sim_donorid = if_else(donor <= (simparams$f+simparams$s) & donor > simparams$f,
                               outdonors_s[donor],
                               donorid),
             outlier_scale = case_when(
               donor <= simparams$f ~ simparams$o,
               donor <= (simparams$f+simparams$s) & donor > simparams$f ~ simparams$z,
               donor > (simparams$f+simparams$s) ~ 1
             )
             ) |> 
      ungroup()
  }
}

print('dcov')
# Add donor covariate index
if (simparams$d %% 2 == 0) {
  donorcov <- rep(c(1,0), each= simparams$d/2)
} else {
  donorcov <- c(rep(c(1,0), each=(simparams$d-1)/2), 0)
}
df$donor_cov <- rep(donorcov, times=simparams$i)

# Add time 0 data
df$t0 <- sample(df_census$representation[df_census$time == 0], size=simparams$d*simparams$i, replace = TRUE)
df <- df |> group_by(i) |> 
  mutate(t0 = t0/sum(t0)) |> 
  ungroup()


df$beta0 <- sapply(df$sim_donorid, function(id) {
  col_name <- paste0('beta0[', id, ']')
  sample(df_draws[[col_name]], size = 1)
})

# Scale beta0
df$beta <- df$beta0 * simparams$g * df$outlier_scale

# Add replicates
l <- length(df$beta0)
df <- do.call(rbind, rep(list(df), simparams$r))
df$replicate <- rep(1:simparams$r, each=simparams$i*simparams$d)

reps <- sample(1:R, simparams$r*simparams$i, replace = TRUE)
df$rep_id <- rep(reps, each=simparams$d)

# Set initial technical variation 
df <- df[order(df$i),]
df <- df %>% mutate(theta0=rep(sample(unlist(df_draws[,colnames(df_draws) == 'theta0']), size=simparams$i), each=simparams$d*simparams$r))

# Set time effect on technical variation by replicate
df <- df %>%
  group_by(i, replicate) %>%
  mutate(phi_r = sample(unlist(df_draws[, paste0('phi_r[', rep_id, ']')]), size = 1))

# Caluclate exp(theta)
l <- length(df$beta)
df <- do.call(rbind, rep(list(df), simparams$p))
df$time <- rep(1:simparams$p, each=l)
# df <- df[order(df$i, df$donor, df$replicate),]

df$exptheta <- exp(df$phi_r)

# Calculate logits
df$growthrate <- df$beta + df$donor_cov*df$effect
df$logit_d <- exp(df$t0+ df$time*df$growthrate)
df <- df %>% group_by(time, replicate, i) %>% mutate(softmax = logit_d/sum(logit_d)) |> ungroup()

# Calculate alpha
df$alpha <- df$softmax*df$exptheta
df_alpha <- data.frame(donor=df$donor, time=df$time, replicate=df$replicate, i = df$i, effect=df$effect, alpha=df$alpha)

# Sample from Dirichlet
df_alpha <- pivot_wider(df_alpha, id_cols = c("i", "effect", "time", "replicate"), names_from = 'donor', values_from = 'alpha')


metadata_cols <- c("i", "effect", "time", "replicate")

# Separate metadata and alpha columns
alpha_matrix <- df_alpha %>%
  select(-all_of(metadata_cols)) %>%
  as.matrix()

# Generate Dirichlet samples for all rows simultaneously
dirichlet_samples <- DirichletReg::rdirichlet(n = nrow(alpha_matrix), alpha = alpha_matrix)

# Combine metadata with the generated samples
df_simcensus <- df_alpha %>%
  select(all_of(metadata_cols)) %>%
  bind_cols(as.data.frame(dirichlet_samples))

colnames(df_simcensus) <- colnames(df_alpha)

df_simcensus <- df_simcensus |> pivot_longer(cols = -c(1:4), names_to = 'donor', values_to = 'representation') 
df <- merge(df, df_simcensus)

df_t0 <- df[, !(colnames(df) %in% c('time', 'representation'))] |> 
  distinct(i, effect, effectscale, donor, donorid, sim_donorid, growthrate, donor_cov, d, p, r, iter, g, o, z, f, s, t, replicate, t0) |> 
  rename('0'=t0) |> 
  pivot_longer(cols='0', names_to = 'time', values_to = 'representation')

df_data <- rbind(df_t0, df[, intersect(names(df_t0), names(df))])

df_data$donor <- paste0('d', df_data$donor)
df$donor <- paste0('d', df$donor)

df_data <- df_data[order(df_data$i, df_data$time, df_data$replicate, df_data$donorid),]

print(paste('Saving simulated data to:', outdirs$outdata))
print(paste('Saving stdout/stderr files to:', outdirs$outfiles))

write.csv(df, file = paste0(outdirs$outdata, "dirsim_data_", model, '_', filenm, ".csv"), row.names = FALSE)
write.csv(df_data, file = paste0(outdirs$outdata, "dirsim_", model, '_', filenm, ".csv"), row.names = FALSE)

save(simparams, model, filenm, outdirs, file= paste0(outdirs$outenv, "simenv_", model, '_', filenm, ".RData"))

sink(NULL, type = 'message')
sink(NULL, type = 'output')
