library(tidyverse)
setwd("/Users/chloehanson/Documents/ucla/research/cellvillage/growthmodel/village_growth/")

# load freq bench
# load('./output/sims_d12p3t4r3_b1_RUES1/bench/allbench_freq_dirsim_npc_d12t3r3_b1.RData')
load('./output/sims_testsim/bench/allbench_freq_dirsim_lead_d38p1t3r3_day2_lead.RData')
TAF::mkdir('./plots/')

# Get all objects in the current environment
old_df_names <- ls()[startsWith(ls(), 'df')]

for (i in old_df_names) {
  new_name <- paste0(i, "_freq")
  assign(new_name, get(i))
  rm(list = i)
}

# load bayes bench
# load('./output/sims_d12p3t4r3_b1_RUES1/bench/allbench_bayes_dirsim_npc_d12t3r3_b1.RData')
load('./output/sims_testsim/bench/allbench_bayes_dirsim_lead_d38p1t3r3_day2_lead.RData')
source('./sim_scripts/sim_func_plt.R')

df <- df |> rename(Spearman=Spearman_gr, Pearson=Pearson_gr)
df0 <- df0 |> rename(Spearman=Spearman_gr, Pearson=Pearson_gr)

# Plot correlation of set vs estimated growth metrics
df <- df[ ,c('i', 'effect', 'effectscale', 'd', 'p', 'r', 'iter', 'g', 'o', 'z', 'f', 's', 't', 'model', 'Spearman', 'Pearson')]
df_freq <- df_freq[ ,c('i', 'effect', 'effectscale', 'd', 'p', 'r', 'iter', 'g', 'o', 'z', 'f', 's', 't', 'model', 'Spearman', 'Pearson')]
df0 <- df0[ ,c('i', 'effect', 'effectscale', 'd', 'p', 'r', 'iter', 'g', 'o', 'z', 'f', 's', 't', 'model', 'Spearman', 'Pearson')]
df0_freq <- df0_freq[ ,c('i', 'effect', 'effectscale', 'd', 'p', 'r', 'iter', 'g', 'o', 'z', 'f', 's', 't', 'model', 'Spearman', 'Pearson')]

df <- rbind(df, df_freq, df0, df0_freq)

plt_corr(data=df, reps=3, timepts = 3, donors=NULL, facet='d')



# plot effect level sensitivity by effectscale
df_effsens <- rbind(df_effsens, df_effsens_freq)

df_effsens <- df_effsens %>%
  pivot_longer(
    cols = starts_with("sens"),   
    names_to = "cutoff",    
    values_to = "Sensitivity"    
  ) |> 
  mutate(cutoff= str_remove(cutoff, ".*_"))

plt_effsens(data=df_effsens, reps=NULL, timepts=3, donors=50, facet='r', cutoff= 0.05)
plt_effsens(data=df_effsens, reps=3, timepts=NULL, donors=50, facet='p', cutoff= 0.05)
plt_effsens(data=df_effsens, reps=3, timepts=3, donors=NULL, facet='d', cutoff= 0.05)



# plot fdr by effect 

df_fdr <- rbind(df_fdr, df_fdr_freq)

df_fdr <- df_fdr %>%
  pivot_longer(
    cols = c(starts_with("fdr"), starts_with("sensitivity"), starts_with("specificity")),
    names_to = c(".value", "cutoff"),
    names_pattern = "(.*)_(.*)"
  ) %>%
  mutate(cutoff = as.numeric(cutoff))

df_fdr <- df_fdr |> rename(FDR=fdr, Sensitivity=sensitivity, Specificity=specificity)

cols <- setdiff(c(colnames(df_fdr)[1:12], 'cutoff'), "i")

df_summary <- df_fdr %>%
  group_by(across(all_of(cols))) %>%
  summarise(
    mean_fdr = mean(FDR, na.rm = TRUE),
    mean_Sensitivity = mean(Sensitivity, na.rm = TRUE),
    mean_Specificity = mean(Specificity, na.rm = TRUE),
    .groups = "drop"
  )


df_summary$cutoffshape <- df_summary$cutoff
df_summary$cutoffshape[df_summary$cutoff > 0.1] <- 0.2 
df_summary$cutoffshape[df_summary$cutoff <= 0.1] <- 0.1
df_summary_pts <- df_summary[df_summary$cutoff <= 0.1,]
print(unique(df_summary_pts$cutoff))
print(head(df_summary_pts))
print(colnames(df_summary_pts))

## Make plot of set vs predicted beta_tr values
## Make FDR average by effect size (beta_tr??)

p <- ggplot() + #interaction(model, effect))) +
  geom_point(data=df_summary, 
             aes(x = cutoff, y = mean_fdr, color = model), size=0.01) +
  geom_line(data=df_summary, 
            aes(x = cutoff, y = mean_fdr, color = model), lwd=0.25) +
  geom_point(data=df_summary_pts, aes(x = cutoff, y = mean_fdr, shape=as.factor(cutoff), color=model), size=1) +
  scale_color_manual(values = c('#1f77b4', '#ff7f0e')) +
  theme_classic() +
  xlab('Significance threshold') +
  ylab('FDR') +
  labs(shape= "threshold") +
  theme(
    panel.grid.major = element_line(color = "gray90", size = 0.25),
    panel.grid.minor = element_line(color = "gray95", size = 0.15),
    panel.grid.major.x = element_line(),  # enable vertical major grid
    panel.grid.major.y = element_line(),  # enable horizontal major grid
    panel.grid.minor.x = element_line(),  # enable vertical minor grid
    panel.grid.minor.y = element_line()   # enable horizontal minor grid
  ) +
  ylim(c(0, 1)) +
  xlim(c(0,1))
p <- plt_theme(p) + theme(legend.background = element_blank(), 
                          legend.box.background = element_blank(),
                          legend.key = element_blank(),
                          legend.title = element_text(size = 7),
                          legend.text = element_text(size = 7),
                          legend.spacing.y = unit(0.1, "cm"),    # controls spacing between legend items
                          legend.key.height = unit(0.2, "cm")    # controls the height of each item key
                          )
p

filenm <- '../manuscript/analysis/sims/plots_finalsimfigs/treament_fdr'
exts <- c('.png', '.svg')
sapply(exts, function(ext) {
  print(paste0(filenm, ext))
  ggsave(paste0(filenm, ext), plot = p, height = 1.5, width = 2.5, units = 'in')
})    

p <- ggplot() + 
  geom_point(data=df_summary, 
             aes(x = (1-mean_Specificity), y = mean_Sensitivity, color = model), size=0.01) +
  geom_line(data=df_summary, 
            aes(x = (1-mean_Specificity), y = mean_Sensitivity, color = model), lwd=0.25) +
  geom_point(data=df_summary_pts, aes(x = (1-mean_Specificity), y = mean_Sensitivity, shape=as.factor(cutoff), color=model), size=1) +
  theme_classic() +
  theme(
    panel.grid.major = element_line(color = "gray90", size = 0.25),
    panel.grid.minor = element_line(color = "gray95", size = 0.15),
    panel.grid.major.x = element_line(),  # enable vertical major grid
    panel.grid.major.y = element_line(),  # enable horizontal major grid
    panel.grid.minor.x = element_line(),  # enable vertical minor grid
    panel.grid.minor.y = element_line()   # enable horizontal minor grid
  ) +
  ylim(c(0, 1)) +
  xlim(c(0,1))

p
p <- plt_theme(p)

filenm <- '../manuscript/analysis/sims/plots_finalsimfigs/treament_roc'
# Save both PNG and SVG files
exts <- c('.png') #, '.svg')
sapply(exts, function(ext) {
  print(paste0(filenm, ext))
  ggsave(paste0(filenm, ext), plot = p, height = 6, width = 6, units = 'in')
})    




# CORRELATION PLOT
data <- rbind(df[,c("beta_tr", "fit_beta_tr")], df0[,c("beta_tr", "fit_beta_tr")])


library(ggplot2)
library(ggpointdensity)
library(ggExtra)

# Your base plot with density-colored points
p <- ggplot(data, aes(x = fit_beta_tr, y = beta_tr)) +
  geom_pointdensity(adjust = 1.5, alpha=0.3) +  # control smoothing if needed
  scale_color_viridis_c() +         # optional: use a perceptually uniform color scale
  ylab("Set treatment effect") +
  xlab("Predicted treatment effect") +
  theme_classic()

# Add marginal histograms
ggMarginal(p, type = "histogram", margins = "both", size = 4, bins = 30)

p <- plt_theme(p) +
  theme(
    legend.position = c(0, 1),  # top-left in normalized coordinates
    legend.justification = c(0, 1),  # anchor the legend to the top-left
    legend.title = element_blank(),  # remove legend title
    legend.key.size = unit(0.4, "cm"),
    legend.background = element_blank(), 
    legend.box.background = element_blank(),
    legend.key = element_blank(),
    panel.background = element_rect(fill = "white"),
    plot.background = element_rect(fill = "white")
  )
# Add marginal histograms with custom fill
p <- ggMarginal(
  p,
  type = "histogram",
  margins = "both",
  bins = 30,
  fill = "lavender",     # fill color of histogram bars
  color = "black"         # border color of histogram bars
)


p
filenm <- '../manuscript/analysis/sims/plots_finalsimfigs/treatment_correlation'
# Save both PNG and SVG files
exts <- c('.png','.svg')
sapply(exts, function(ext) {
  print(paste0(filenm, ext))
  ggsave(paste0(filenm, ext), plot = p, height = 3, width = 3, units = 'in')
})    



plt_roc(data=df_fdr, reps=3, timepts=3, donors=NULL, facet='d', cutoff= 'all', effect="all")
plt_roc(data=df_fdr, reps=NULL, timepts=3, donors=25, facet='r', cutoff= '0.05', effect="all")
plt_roc(data=df_fdr, reps=3, timepts=NULL, donors=25, facet='p', cutoff= '0.05', effect="all")


plt_spec(df_fdr, reps=3, timepts=3, donors=NULL, facet='d', cutoff= 0.05, xaxis = 'd')
plt_spec(df_fdr, reps=3, timepts=NULL, donors=25, facet='p', cutoff= 0.05, xaxis = 'p')
plt_spec(df_fdr, reps=NULL, timepts=3, donors=25, facet='r', cutoff= 0.05, xaxis = 'r')




