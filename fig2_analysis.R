library(townlet)
library(tidyverse)
library(svglite)

source('./finalanalysis_functions.R')

outplt <- './fig2_12donor/plots/'
TAF::mkdir(outplt)
TAF::mkdir('./fig2_12donor/fits/')
TAF::mkdir('./Source_data_manuscript/')


### Plot aesthetics
textsize <- 7
altsize = 3
plt_theme <- function(plot) {
  plot <- plot + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), 
                       axis.text = element_text(size = textsize), 
                       axis.title = element_text(size = textsize), 
                       strip.text = element_text(size = textsize), 
                       axis.line = element_line(linewidth = 0.5),
                       axis.ticks = element_line(linewidth = 0.5),
                       # panel.grid.major = element_line(size = 0.5),
                       # panel.grid.minor = element_line(size = 0.25),
                       text = element_text(family = "Arial", size=textsize),
                       strip.background = element_rect(fill = "transparent", colour = "black", linewidth = 0.25), 
                       panel.background = element_rect(fill = "transparent", colour = NA),
                       plot.background = element_rect(fill = "transparent", colour = NA),
                       legend.background = element_rect(fill = "transparent"),
                       legend.box.background = element_rect(fill = "transparent"))
  return(plot)
}

# Donor colors
cls <- read_csv('./data/colors/colors_12donor.csv')

##############################################
# Run models (12 donor, 3 batches)

data_name <- 'd12p3t4r3_b'
baseline <- 'RUES1'

for (i in 1:3) { 
  village <- init_village(datapath = paste0('./data/census_', dataname, i, '.csv'), 
                          outdir= paste0('./fig2_12donor/fits/', baseline, '/',  dataname, i, '_NULL/'),
                          name = paste0(dataname, i, '_NULL_', baseline),
                          model= NULL,
                          alldonors = TRUE,
                          normalize = FALSE, 
                          baseline = baseline)
  
  village <- run_model(village, cores=4, samples=2e3, warmup=1e3, chains=4, credinterval=0.95, ppck=TRUE, comp=0)
}


################################
# Fig 2a-b
### Equal donors simulation figures

source('./sim_scripts/sim_func_plt.R')

# Fig 2c Sensitivity

load('./equal_allbench_freq_dirsim_fig2a_b0_normcauchy1cauchy2.5t2p5pr2.RData')

# Get all objects in the current environment
old_df_names <- ls()[startsWith(ls(), 'df')]

for (i in old_df_names) {
  new_name <- paste0(i, "_freq")
  assign(new_name, get(i))
  rm(list = i)
}

# load bayes bench
# No treatment frequentist data 
load('./equal_allbench_bayes_dirsim_fig2a_b0_normcauchy1cauchy2.5t2p5pr2.RData')


# plot effect level sensitivity by effectscale
df_effsens <- rbind(df_effsens, df_effsens_freq)

df_effsens <- df_effsens %>%
  pivot_longer(
    cols = starts_with("sens"),   
    names_to = "cutoff",    
    values_to = "Sensitivity"    
  ) |> 
  mutate(cutoff= str_remove(cutoff, ".*_"))

# Paper main fig
df_effsens <- df_effsens[df_effsens$d != 25 & df_effsens$d != 75,]
df_effsens$color <- 'Townlet'
df_effsens$color[df_effsens$model != "bayes"] <- 'Frequentist'

plt_effsens_equal(data=df_effsens, reps=3, timepts=3, donors=NULL, facet='d', cutoff= 0.05)

# Fig 2b stacked bar plt
df <- read_csv('./dirsim_fig2a_b0_normcauchy1cauchy2.5t2p5pr2_d10dg1_p3r3i50_o1.5z0.75_f0s0_t1_e0.1.csv')
df$time <- paste0('T', df$time)
df <- df[df$i == 1,]

df <- df |> 
  arrange(time, replicate, donorid) |> 
  group_by(time, replicate) |> 
  mutate(
    ymin = c(0, head(cumsum(representation), -1)),
    ymax = cumsum(representation)
  ) |> 
  ungroup()


my_colors <- c(
  "#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e",
  "#e6ab02", "#a6761d", "#666666", "#1f78b4", "#b2df8a"
)

outlined_ids <- c(6:10)

p <- ggplot(df, aes(x = replicate, y = representation, fill = as.factor(donorid))) +
  geom_bar(stat = "identity", position = "stack") +
  geom_bar(
    data = df[df$donorid %in% outlined_ids, ],
    aes(x = replicate, y = representation, group = as.factor(donorid)),
    stat = "identity", position = "stack",
    fill = NA, color = "black", linewidth = 0.2
  ) +
  scale_fill_manual(values = my_colors) +
  facet_grid(. ~ time, labeller = label_value) +
  theme_classic() +
  theme(
    legend.position = "none",
    text = element_text(color = "black", size = 7),
    axis.text = element_text(color = "black", size = 7),
    axis.title = element_text(color = "black", size = 7),
    strip.text = element_text(color = "black", size = 7),
    strip.background = element_blank(),           # no facet label box
    panel.border = element_blank(),               # no border around facet panels
    axis.line = element_line(color = "black", linewidth = 0.25),
    axis.ticks = element_line(color = "black", linewidth = 0.25),
    panel.spacing.x = unit(0, "pt")
  ) +
  labs(x = "Replicate", y = "Representation")


p

# Save both PNG and SVG files
filenm <- 'outplt/stackbar_fig2b'
exts <- c('.png', '.svg')
sapply(exts, function(ext) {
  ggsave(paste0(filenm, ext), plot = p, height = 1.5, width = 1.75, units = 'in')
})


##################################
# Fig 2g
### Plot array vs batch 3
## Need to adjust text size manually

village <- readRDS('./fig2_12donor/fits/RUES1/d12p3t7r3_b3_null/d12p3t7r3_b3_null_RUES1.RDS')

df_array <- read_csv('./fig2_12donor/12donor_wave3_array.csv') # See supplemnentary data files
df_array$donors <- df_array$donor
df_array$donor <- sub("_.*", "", df_array$donor)

df_array <- merge(df_array, village$proliferation, by = 'donor')

pearscor <- paste(' Pearson', round(cor(df_array$eta, df_array$daily_growth_rate_percent_change, method='pearson'), 2))
spearcor <- paste(' Spearman', round(cor(df_array$eta, df_array$daily_growth_rate_percent_change, method='spearman'), 2))

cor.test(df_array$gr_control, df_array$daily_growth_rate_percent_change, method='pearson')
cor.test(df_array$gr_control, df_array$daily_growth_rate_percent_change, method='spearman')

altsize2 = 2
library(ggrepel)

p <- ggplot(data=df_array, aes(x=gr_control, y=daily_growth_rate_percent_change)) +
  geom_smooth(method = "lm", se = TRUE, color = 'cadetblue', fill = "lightblue", fullrange = TRUE) +
  geom_point(size = 1) +
  geom_text(aes(x = -Inf, y = Inf, size= altsize2, label = pearscor), 
            hjust = 0, vjust = 1.2, color = "black") +
  geom_text(aes(x = -Inf, y = Inf, size= altsize2, label = spearcor), 
            hjust = 0, vjust = 2.5, color = "black") +
  scale_x_continuous(expand = c(0, 0), limits = c(-1.5, 0.55)) +
  ylim(c(-5, 60)) +
  coord_cartesian(xlim = c((min(df_array$gr_control) - 0.1), (max(df_array$gr_control) + 0.05))) +
  geom_label_repel(aes(label = donor), 
                   fill='lavenderblush1', 
                   box.padding = 0.55, 
                   nudge_x = 0, 
                   nudge_y=0, 
                   direction = 'both', 
                   max.overlaps = Inf, 
                   size = altsize) +
  xlab('Village donor growth effect') +
  ylab('Array daily growth rate (% change)') +
  theme_classic() +
  theme(legend.position = 'none',
        axis.line = element_line(color = "black", size = 0.5), 
        axis.title.x = element_text(hjust = 0.5),
        axis.title.y = element_text(hjust = 0.5))

p <- plt_theme(p)
p

ggsave(paste0(outplt, 'fig2f_arraycor_percent.png'), device=svglite, bg = 'white', width = 2.5, height = 2.5, units = 'in')
ggsave(paste0(outplt, 'fig2f_arraycor_percent.svg'), bg = 'white', width = 3, height = 3, units = 'in')


##############################################
# Fig 2f
### Plot batch correlation

extract_growthmetric <- function(village, df_donor) {
  df <- rstan::extract(village$fit,
                       pars= village$summary_params$paramname[startsWith(village$summary_params$paramname, 'beta[')],
                       permuted=FALSE) %>% as.data.frame()
  df <- pivot_longer(df, cols=1:ncol(df))
  df$chain <- df$name |> str_remove('chain:') |> str_remove("\\..*$")
  
  df$name <- df$name |> stringr::str_remove('.*\\[') |>  str_remove("]") %>% as.numeric()
  df <- df |> rename(donorid=name, beta=value)
  df$iter <- rep(1:1000, each=4*12)
  df <- merge(df, df_donor, by='donorid')
  
  df <- df[order(df$chain, df$donor, df$iter), ]
  return(df)
}

b1 <- paste0('./fig2_12donor/fits/', d, '/d12p3t4r3_b1_null/d12p3t4r3_b1_null_', d, '.RDS')
b2 <- paste0('./fig2_12donor/fits/', d, '/d12p3t4r3_b2_null/d12p3t4r3_b2_null_', d, '.RDS')

# Extract batch 1
village <- readRDS(b1)

df_donor <- village$df_proliferation
df_donor <- merge(cls, df_donor, by ='donor')
# df_donor <- merge(village$df_dcov[,c(1,3)], df_donor, by='donor')

# df_donor$sexmale <- model.matrix(~sex, data=df_donor)[, "sexmale"]
df <- extract_growthmetric(village, df_donor)
df$batch <- 1


# Extract batch 2
village <- readRDS(b2)
df_b2 <- extract_growthmetric(village, df_donor)
df_b2$batch <- 2

df <- rbind(df, df_b2)
df <- merge(df, df_donor)

# Save df
write_csv(df, paste('./data/12donor_growthmetrics_', d, '.csv'))

# batch correlation
spearman_corr <- round(cor(df_array_b1$gr_control, df_array_b2$gr_control, method='spearman'), 3)
pearson_corr <- round(cor(df_array_b1$gr_control, df_array_b2$gr_control, method='pearson'), 3)

# batch correlation
# df_corr[d, 'Spear_pvalue'] <- 
cor.test(df_array_b1$gr_control, df_array_b2$gr_control, method='spearman')$p.value
# df_corr[d, 'Pear_pvalue'] <- 
cor.test(df_array_b1$gr_control, df_array_b2$gr_control, method='pearson')$p.value


##############################################
# Fig 2d & 2f 
### Plot split violin and batch correlation plots
### Run python script


################################
# Fig 2e
### Plot overdispersion
df <- rstan::extract(village$fit,
                     pars= village$summary_params$paramname[startsWith(village$summary_params$paramname, 'theta')],
                     permuted=FALSE) %>% as.data.frame()
df <- pivot_longer(df, cols=1:ncol(df)) |> rename(theta0=value) 
df <- df[,-1]

df <- rbind(df, df, df)

df_phi <- rstan::extract(village$fit,
                         pars= village$summary_params$paramname[startsWith(village$summary_params$paramname, 'phi')],
                         permuted=FALSE) %>% as.data.frame()
df_phi <- pivot_longer(df_phi, cols=1:ncol(df_phi)) 

df_phi <- df_phi[grep("\\[", df_phi$name), ]
df_phi$name <- str_remove(df_phi$name, "^.*?\\[") |> str_remove("]")
df_phi$name <- paste('Rep', df_phi$name)
df_phi <- df_phi[order(df_phi$name),]

df <- cbind(df, df_phi)

df <- df |> rename(Replicate = name)
df$Replicate <- str_remove(df$Replicate, 'Rep ')

for (i in 0:3) {
  df[, paste0(i)] <- df$theta0 + df$value * i
}

df <- pivot_longer(df, cols=4:ncol(df), names_to = 'Time', values_to = 'theta') 

p <- ggplot(df, aes(x=Time, y= theta, fill = Replicate)) +
  geom_boxplot() +
  ylab(expression(paste("\u2193", "Theta (", "\u2191", ' overdispersion)'))) + 
  xlab("Time (cell passage)") +
  theme_classic()

p <- ggplot(df, aes(x=Time, y= theta, fill = Replicate)) +
  geom_boxplot(linewidth=0.1, outlier.shape = NA) +
  scale_fill_manual(values = c("#56B4E9", "#009E73", "#0072B2"))+
  ylab(expression(paste("\u2193", "Theta (", "\u2191", ' overdispersion)'))) + 
  xlab("Time (cell passage)") +
  theme_classic() +
  theme(legend.position = c(1, 1),
        legend.justification = c(1, 1),
        legend.key.size = unit(0.8, "lines"))


p <- plt_theme(p) + guides(fill = guide_legend(nrow = 1)) + 
  theme(legend.title.align = 0.5,
        legend.box.background = element_rect(linewidth = 0),
        axis.line = element_line(color = "black", size = 0.3))
p

ggsave(paste0(outplt, '12donor_overdispersion.png'), bg = 'white', width = 2.75, height = 2.25, units = 'in')
ggsave(paste0(outplt, '12donor_overdispersion.svg'), bg = 'white', width = 2.5, height = 1.75, units = 'in')


##############################################
# Source data Fig 2

village <- readRDS(b1)
df_gr <- village$df_proliferation
df_gr <- df_gr |> rename(batch1 = eta)

village <- readRDS(b2)
df_gr <- merge(df_gr, village$df_proliferation, by=c('donor', 'donorid'))
df_gr <- df_gr |> rename(batch2 = eta)

village <- readRDS('./fig2_12donor/fits/RUES1/d12p3t7r3_b3_null/d12p3t7r3_b3_null_RUES1.RDS')
df_gr <- merge(df_gr, village$df_proliferation, by=c('donor', 'donorid'))
df_gr <- df_gr |> rename(batch3 = eta)

df_gr$donorid <- NULL
write_csv(df_gr, './Source_data_manuscript/Source_Data_Figure_2.csv')


#################
# Supplement Figure 2a-b
### posterior predictive checks

for (i in 1:2) {
  village <- readRDS(paste0('b', i))
  p <- plot_ppck(village)
  p <- plt_theme(p) 
  ggsave(paste0(outplt, 'figS2_b', i, '_ppck.svg'), bg = 'transparent', width = 2.5, height = 4, units = 'in')
  
}