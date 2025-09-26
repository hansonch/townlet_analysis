library(tidyverse)
library(townlet)

outplt <- './fig5_35donor/'
TAF::mkdir(outplt)

##############################################
# Run model

datapath <- # See source data (save csv file of composition data)
baseline <- 'HUES45'

for (i in 1:3) { 
  village <- init_village(datapath = datapath, 
                          outdir= outplt),
                          name = paste0('35donor_NULL_', baseline),
                          model= NULL,
                          alldonors = TRUE,
                          normalize = FALSE, 
                          baseline = baseline)
  
  village <- run_model(village, cores=4, samples=2e3, warmup=1e3, chains=4, credinterval=0.95, ppck=TRUE, comp=0)
}

#####################################
# Source data
####################################

df_gr <- fig5_village$df_proliferation
df_gr <- df_gr |> rename(total_proliferation_effect=eta)
df_gr$donorid <- NULL
write_csv(df_gr, './Source_data_manuscript/Source_Data_fig5.csv')

#####################################
# Figure 5b
####################################


df_all <- extractbeta(fig5_village)[[1]]

df_donor <- fig5_village$data_noT0 |> 
  ungroup() |> 
  select(donor, donorid, !!!syms(fig5_village$donorcols)) |> 
  distinct(donor, donorid, !!!syms(fig5_village$donorcols))

df_all <- merge(df_all, df_donor, by = 'donorid')

lowci <- (1-fig5_village$credinterval)/2
highci <- 1-lowci

df_beta_stats <- df_all %>% group_by(donor, donorid, name) %>% summarise(mean=mean(value), median=median(value), 
                                                                         low_ci=quantile(value, probs = c(lowci)),
                                                                         high_ci=quantile(value, probs = c(highci)), 
                                                                         .groups = "keep")
donor_order <- df_beta_stats$donor[df_beta_stats$name == 'beta_control' & order(df_beta_stats$mean)]
donor_order <- df_beta_stats$donor[df_beta_stats$name == 'beta_control'][order(df_beta_stats$mean[df_beta_stats$name == 'beta_control'])]


df_all$donor <- factor(df_all$donor, levels=donor_order)

df_beta_stats$donor <- factor(df_beta_stats$donor, levels=donor_order)


df_beta_stats$point <- 16
pltwidth <- 0.2*fig5_village$num_donors

p <- ggplot(df_all) + 
  geom_violin(aes(x=donor, y=value, fill=donor)) +
  geom_point(data=df_beta_stats, aes(x=donor, y=mean, shape=as.factor(point)), shape=df_beta_stats$point, size=1) +
  geom_errorbar(data=df_beta_stats, aes(x=donor, ymin=low_ci, ymax=high_ci), width =0, lwd=0.4, , color='black') +
  geom_hline(yintercept = 0, linetype = 'FF', lwd = 0.1, color='black') +
  ylab('Proliferation effect') +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text = element_text(size = 12),
        axis.title = element_text(size = 12),
        legend.text = element_text(size=12),
        legend.title = element_blank(),
        legend.position = c(0, 1), 
        legend.justification = c(0, 1)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = 'none') 

if(is.null(fig5_village$color) == FALSE) {
  p <- p + scale_fill_manual(values= fig5_village$color)
}
p
ggsave(paste0('./fig5_35donor_proliferation/', 'fig5_proliferationeffect.png'), bg = 'white', width = pltwidth, height = 4, units = 'in')
ggsave(paste0('./fig5_35donor_proliferation/', 'fig5_proliferationeffect.svg'), bg = 'transparent', width = pltwidth, height = 4, units = 'in')