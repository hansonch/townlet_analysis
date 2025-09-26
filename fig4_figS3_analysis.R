library(tidyverse)
library(townlet)

source('./finalanalysis_functions.R')

outplt <- './fig3_16p/plots/'
TAF::mkdir(outplt)
TAF::mkdir('./fig3_16p/fits/')

### Set plotting aesthetics
textsize <- 7
altsize = 3
plt_theme <- function(plot) {
  plot <- plot + theme(axis.text = element_text(size = textsize),
                       axis.title = element_text(size = textsize), 
                       strip.text = element_text(size = textsize), 
                       axis.line = element_line(linewidth = 0.25),
                       axis.ticks = element_line(linewidth = 0.25),
                       text = element_text(family = "Arial", size=textsize),
                       panel.background = element_rect(fill = "transparent", colour = NA),
                       plot.background = element_rect(fill = "transparent", colour = NA))
  return(plot)
}

#################################
# Run 16p models
### With and without NFID (fast deletion donor)
normalize <- c(FALSE, TRUE)
alldonors <- c(TRUE, FALSE)
modelname <- c('16p11_d23p3t7r3','16p11_d23p3t7r3_noNFID') # See Source data files
for (i in 1:length(modelname)) {
  village <- init_village(datapath = paste0('./data/census_', modelname[i],'.csv'), 
                          outdir= paste0('./fig3_16p/fits/', modelname[i], '_', modelname[i], '_', 'SCBB-1340', '/'),
                          name = paste0(modelname[i], '_', modelname[i],'_base-', 'SCBB-1340'),
                          model= '~deletion',
                          alldonors = alldonors[i],
                          normalize = normalize[i], 
                          baseline = 'SCBB-1340')
  
  village <- run_model(village, cores = 4)
}

######################
# Source data
######################

village <- readRDS('./fig3_16p/fits/16p11_d23p3t7r3_del_SCBB-1340/16p11_d23p3t7r3_del_base-SCBB-1340.RDS')

df_gr <- village$df_proliferation
df_gr <- df_gr |> rename(total_proliferation_effect=eta)
df_gr$donorid <- NULL
write_csv(df_gr, './Source_data_manuscript/Source_Data_fig4.csv')


######################
# Fig 5b  & Supplementary Fig3d: Plot 16p total growth effect
#######################

# Repeat with NFID excluded
#village <- readRDS('./fig3_16p/fits/16p11_d23p3t7r3_noNFID_del_SCBB-1340/16p11_d23p3t7r3_noNFID_del_base-SCBB-1340.RDS')

pltname = '_growthrates'
#pltname = '_growthrates_noNFID'

df_all <- extractbeta(village)

df_cont <- df_all[[2]]
df_all <- df_all[[1]]

df_donor <- village$data_noT0 |> 
  ungroup() |> 
  select(donor, donorid, !!!syms(village$donorcols)) |> 
  distinct(donor, donorid, !!!syms(village$donorcols))

model <- stringr::str_remove(village$model, '\\s*treatment_scaled\\s*\\+\\s*')
df_predictors <- model.matrix(as.formula(model), data=df_donor)

df_donor <- cbind(df_donor, df_predictors[,-1])

lowci <- (1-village$credinterval)/2
highci <- 1-lowci

# Extract predictor samples

df_dcov <- plot_donorcov(village, lowci, highci)$data
df_dcov$chain <- df_dcov$name %>%
  str_remove("^.*:") %>%
  str_remove("\\..*$")
df_dcov <- df_dcov |> 
  group_by(cov.id, cov, chain) |> 
  mutate(iter = row_number())  |> 
  ungroup()

df_dcov <- df_dcov[, c('iter', 'chain', 'value', 'cov')] |> 
  pivot_wider(names_from = cov, values_from = 'value')

### Check what is df_dcov

pltwidth <- 0.2 * village$num_donors

df_cont$chain <- rep(1:village$mcmc_chains, times=(village$mcmc_samples-village$mcmc_warmup)*village$num_donors) 
df_cont <- df_cont |> 
  group_by(donorid, chain) |> 
  mutate(iter = row_number())  |> 
  ungroup()
df_cont <- merge(df_cont, df_dcov, by=c('iter', 'chain'))

df_lfsr <- df_cont %>%
  distinct(iter, across(all_of(village$predictors))) %>%
  summarise(across(all_of(village$predictors),
                   ~min(mean(. >= 0), mean(. < 0)),
                   .names = "lfsr_{.col}"))

colnames(df_cont) [6:ncol(df_cont)] <- paste0(colnames(df_cont)[6:ncol(df_cont)], '_pred')

df_cont <- merge(df_cont, df_donor, by = 'donorid')


df_cont$growthrate <- df_cont$value 
predcols <- colnames(df_cont)[endsWith(colnames(df_cont), '_pred')]
designcols <- colnames(df_cont)[startsWith(colnames(df_cont),'df_predictors')]

for(p in 1:length(village$predictors)) {
  df_cont$growthrate <- df_cont$growthrate + df_cont[,designcols[p]] * df_cont[,predcols[p]]
}


df_cont <- merge(df_cont, village$df_growtheffect)  

df_beta_stats <- df_cont %>% group_by(donor, donorid, deletion) %>% summarise(mean=mean(growthrate), 
                                                                              median=median(growthrate), 
                                                                              low_ci=quantile(growthrate, probs = c(lowci)),
                                                                              high_ci=quantile(growthrate, probs = c(highci)),
                                                                              .groups = "keep")
donor_order <- unique(df_cont$donor[order(df_cont$deletion, df_cont$gr_control)])
df_cont$donor <- factor(df_cont$donor, levels=donor_order)

df_beta_stats$donor <- factor(df_beta_stats$donor, levels=donor_order)


pltheight <- 4
p <- ggplot(df_cont) + 
  geom_violin(aes(x=donor, y=growthrate, fill=factor(deletion, levels=c("CTRL", "DEL"), labels=c("Control", "16p11.2"))), linewidth=0.25) + 
  scale_fill_manual(values = c('royalblue3', 'tan1')) +
  geom_point(data=df_beta_stats, aes(x=donor, y=mean), size=0.5) +
  geom_errorbar(data=df_beta_stats, aes(x=donor, ymin=low_ci, ymax=high_ci), width =0, lwd=0.25, , color='black') +
  geom_hline(yintercept = 0, linetype = 'FF', lwd = 0.1, color='black') +
  ylab('Total growth effect') +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text = element_text(size = 12),
        axis.title = element_text(size = 12),
        legend.text = element_text(size=12),
        legend.title = element_blank(),
        legend.position = c(0, 1), 
        legend.justification = c(0, 1)) 

p <- plt_theme(p) + theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust=1))

p

ggsave(paste0(outplt, village$name, pltname, '.png'), bg = 'white', width = 3.5, height = 2.5, units = 'in')
ggsave(paste0(outplt, village$name, pltname, '.svg'), bg = 'white', width = 3.5, height = 2.5, units = 'in')


#######################
# Fig 4c/Supplementary Fig 3e (no NFID): Plot deletion effect
#########################

df <- rstan::extract(village$fit,
                     pars= village$summary_params$paramname[startsWith(village$summary_params$paramname, 'beta[')],
                     permuted=FALSE) %>% as.data.frame()
df <- pivot_longer(df, cols=1:ncol(df))
df$cov.id <- df$name |> stringr::str_remove('.*\\[') |>  str_remove(",.*") %>% as.numeric()
df$cov <- unlist(village$donorcov[df$cov.id]) |> as.factor()

df <- df |> group_by(cov) |> mutate(mean= mean(value), 
                                    low_ci=quantile(value, probs = c(lowci)), 
                                    high_ci=quantile(value, probs = c(highci)))

pltwidth <- 0.5 + length(village$predictors)
p <- ggplot(df) +
  geom_violin(aes(x=cov, y=value, fill=cov), fill='tan1', linewidth = 0.1) +
  geom_point(aes(x=cov, y=mean), size = 0.5) +
  geom_errorbar(aes(x=cov, ymin=low_ci, ymax=high_ci), width =0, lwd=0.1, , color='black') +
  ylab('Proliferation effect') +
  xlab(NULL) +
  theme_classic() +
  theme(axis.text = element_text(size = 15),
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = 'none')



p <- plt_theme(p) + theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust=1))
p

pltname = '_regressors'


ggsave(paste0(outplt, village$name, village$model, pltname,'.png'), bg = 'white', width = 0.75, height = 2, units = 'in')
ggsave(paste0(outplt, village$name, village$model, pltname, '.svg'), bg = 'white', width = 0.75, height = 2, units = 'in')


################################
# Supplementary 3c: Plot overdispersion
###############################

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
  theme_classic()

p <- plt_theme(p) + 
  theme(legend.title.align = 0.5,
        legend.box.background = element_rect(linewidth = 0)) +
  guides(fill = guide_legend(override.aes = list(size = 1))) 
p

ggsave(paste0(outplt, village$name, village$model, '_overdispersion.png'), bg = 'white', width = 2.5, height = 1.5, units = 'in')
ggsave(paste0(outplt, village$name, village$model, '_overdispersion.svg'), bg = 'white', width = 2.5, height = 1.5, units = 'in')

###################################################
# Fig 4d: Plot array vs batch 3
##################################

df_array <- read_csv('./fig3_16p/16p_array.csv') # See source data for array growth rates

df_array$donor <- df_array$Donor |> str_remove( "_.*$")

df_array <- merge(df_array, village$df_growtheffect, by = 'donor')

pearscor <- paste(' Pearson', round(cor(df_array$gr_control, df_array$daily_growth_rate_percent_change, method='pearson'), 3))
spearcor <- paste(' Spearman', round(cor(df_array$gr_control, df_array$daily_growth_rate_percent_change, method='spearman'), 3))

cor.test(df_array$gr_control, df_array$daily_growth_rate_percent_change, method='pearson')
cor.test(df_array$gr_control, df_array$daily_growth_rate_percent_change, method='spearman')

library(ggrepel)
altsize = 1
p <- ggplot(data=df_array, aes(x=gr_control, y=daily_growth_rate_percent_change)) +
  geom_smooth(method = "lm", se = TRUE, color = 'cadetblue', fill = "lightblue", fullrange = TRUE, linewidth= 0.5) +
  geom_point(size = 0.5) +
  geom_text(aes(x = -Inf, y = Inf, size= altsize, label = pearscor), 
            hjust = 0, vjust = 1.2, color = "black") +
  geom_text(aes(x = -Inf, y = Inf, size= altsize, label = spearcor), 
            hjust = 0, vjust = 2.5, color = "black") +
  coord_cartesian(xlim = c((min(df_array$gr_control) - 0.2), (max(df_array$gr_control) + 0.05))) +
  scale_x_continuous(expand = c(0, 0), limits = c(-1.5, 1.5)) +
  xlab('Village proliferation effects') +
  ylab('Array daily growth rate (% change)') +
  theme_classic() +
  theme(legend.position = 'none')

p <- plt_theme(p) + theme()
p
ggsave(paste0(outplt, village$name, 'fig2f_arraycor.png'), bg = 'white', width = 2.25, height = 2.25, units = 'in')
ggsave(paste0(outplt, village$name, 'fig2f_arraycor_percent.svg'), bg = 'transparent', width = 2.25, height = 2.25, units = 'in')


