library(tidyverse)
library(townlet)


outplt <- './fig4_lead_35/plots/'
TAF::mkdir(outplt)
TAF::mkdir('./fig4_lead_35/fits/outfiles/')
TAF::mkdir('./fig4_lead_35/fitstats/')

### Set global plot theme function
textsize <- 7
altsize = 3
plt_theme <- function(plot) {
  plot <- plot + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), 
                       axis.text = element_text(size = textsize), 
                       axis.title = element_text(size = textsize), 
                       strip.text = element_text(size = textsize), 
                       axis.line = element_line(linewidth = 0.25),
                       axis.ticks = element_line(linewidth = 0.25),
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

donor_colors_darker <- c(
  "#195f91", "#cc660b", "#239023", "#ab2020", "#7a55a0",
  "#73463f", "#b360a7", "#666666", "#99991b", "#1399a7",
  "#8ba5ba", "#cc9963", "#7bc878", "#cc7b7d", "#a095b0",
  "#a38279", "#cf92b6", "#a3a3a3", "#bcbc70", "#7bb2be",
  "#2e2f61", "#50602e", "#705827", "#6c3231", "#672f5e",
  "#43438a", "#5759a6", "#7f80b1", "#6d8242", "#94ab57",
  "#997f30", "#b49443", "#903c3d", "#ab505a", "#a4579b",
  "#b17eac", "#555555", "#7f7f7f"
)


#########################
# Run townlet model
#######################

data_name <- 'lead_d35p1t3r3'
baseline <- 'ESI017'

village <- init_village(datapath = paste0('./data/census_', dataname, i, '.csv'), 
                        outdir= paste0('./fig2_12donor/fits/', baseline, '/',  dataname, i, '_NULL/'),
                        name = paste0( dataname, i, '_NULL_', baseline),
                        model= NULL,
                        alldonors = TRUE,
                        normalize = FALSE, 
                        baseline = baseline)

village <- run_model(village, cores=4, samples=2e3, warmup=1e3, chains=4, credinterval=0.95, ppck=TRUE, comp=0)

####################
# Source data
###################
df_gr <- village$df_proliferation
df_gr$donorid <- NULL
write_csv(df_gr, './Source_data_manuscript/Source_Data_Figure_2.csv')

#########################
# Plot 6b: Lead effect 
#######################

timeunit=village$timeunit
data <- village$data  

df_treat <- extractbeta(village)[[2]]

df_donor <- village$data_noT0[,c('donor', 'donorid')] |> distinct(donor, donorid)
df_treat <- merge(df_treat, df_donor, by = 'donorid')

lowci <- (1-village$credinterval)/2
highci <- 1-lowci

df_treat$name <- 'Lead_Effect'

df_beta_stats <- df_treat %>% group_by(donor, donorid, name) %>% summarise(mean=mean(value), median=median(value), 
                                                                           low_ci=quantile(value, probs = c(lowci)),
                                                                           high_ci=quantile(value, probs = c(highci)), 
                                                                           .groups = "keep")


df_sigdonors <- village$df_lfsr_treat
df_sigdonors$point <- 23
df_sigdonors$point[df_sigdonors$lfsr > 0.05] <- 16
df_beta_stats <- merge(df_beta_stats, df_sigdonors, by=c('donor', 'donorid'))
pltheight <- 0.2*village$num_donors

donor_order <- df_beta_stats$donor[order(df_beta_stats$mean, decreasing = FALSE)]
df_treat$donor <- factor(df_treat$donor, levels = donor_order)

df_beta_stats$donor <- factor(df_beta_stats$donor, levels = donor_order)

p <- ggplot(df_treat) +
  geom_violin(aes(x = donor, y = value, fill = donor), linewidth = 0.1) +
  geom_errorbar(data = df_beta_stats, aes(ymin = low_ci, ymax = high_ci, x = donor),
                width = 0, linewidth = 0.2, color = 'black') +
  geom_point(data = df_beta_stats, aes(x = donor, y = mean, shape = as.factor(point)),
             shape = df_beta_stats$point, size = 0.75, fill = 'white') +
  geom_vline(xintercept = 0, linetype = 'FF', linewidth = 0.1, color = 'black') +
  ylab('Lead effect') +
  xlab(NULL) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = 'none'
  )
p <- plt_theme(p)

p <- if(is.null(village$color) == FALSE) {
  p + scale_fill_manual(values= donor_colors_darker)
}
p
ggsave(paste0(outplt, '_beta_lead.png'), bg = 'white', width = pltheight, height = 4, units = 'in')
ggsave(paste0(outplt, '_beta_lead.svg'), bg = 'white', width = 3.85, height = 1.75, units = 'in')

#####################################################
# Plot Supplement 5d: Lead dose proliferation effects 
#####################################################

df_all <- extractbeta(village)[[1]]
df_treat <- extractbeta(village)[[2]]
df_cont <- extractbeta(village)[[3]]

df_donor <- village$data_noT0[,c('donor', 'donorid')] |> distinct(donor, donorid)
df_all <- merge(df_all, df_donor, by = 'donorid')

lowci <- (1-village$credinterval)/2
highci <- 1-lowci


if(village$num_donorcov >0){
  df_dcov <- plot_donorcov(lead, lowci, highci)
  df_dcov <- df_dcov |> 
    group_by(cov.id, cov) |> 
    mutate(iter = row_number())  |> 
    ungroup()
  df_dcov <- df_dcov[, c('iter', 'value', 'cov')] |> 
    pivot_wider(names_from = cov, values_from = 'value')
}

df_treat$control <- df_cont$value
df_treat$iter <-rep(1:(length(df_treat$name)/(4*35)), each = 4*35)
doses_scaled <- unique(village$data_noT0$treatment_scaled)
doses <- sort(village$doses)

if(village$num_donorcov >0){
  print(paste0('Plotting growthrates including donor covariates: ', lead$dcov))
  df_treat <- merge(df_treat, df_dcov, by='iter')
  df_treat <- merge(df_treat, lead$df_dcov, by = 'donorid')
} else {
  df_treat <- merge(df_treat, df_donor)
}

for(d in 1:village$num_doses) {
  df_treat[, paste0(doses[d])] <- df_treat$control + df_treat$value * doses_scaled[d]
  if(village$num_donorcov > 0){
    for(dc in lead$dcov) {
      df_treat[, paste0(village$doses[d], '_sex')] <- df_treat[, paste0(lead$doses[d])] + df_treat[,dc] * df_treat[,paste0('donor_', dc)]
    }
  }
}
df_treat$Treatment <- village$treatment
df_treat <- df_treat |> pivot_longer(cols = as.character(village$doses), names_to = 'Dose', values_to = 'growthrate')
df_treat$Dose <- as.numeric(df_treat$Dose)
df_treat <- df_treat[order(df_treat$Dose),] 

df_beta_stats <- df_treat %>% group_by(donor, donorid, Treatment, Dose) %>% summarise(mean=mean(growthrate), median=median(growthrate), 
                                                                                      low_ci=quantile(growthrate, probs = c(lowci)),
                                                                                      high_ci=quantile(growthrate, probs = c(highci)), 
                                                                                      .groups = "keep")

df_treat$donor <- factor(df_treat$donor, levels = donor_order)

df_beta_stats$donor <- factor(df_beta_stats$donor, levels = donor_order)

p <- ggplot(df_treat) +
  geom_errorbar(data = df_beta_stats, aes(xmin = low_ci, xmax = high_ci, y = as.factor(Dose), color = donor),
                width = 0, linewidth = 0.4) +
  geom_point(data = df_beta_stats, aes(x = mean, y = as.factor(Dose), shape = as.factor(Dose)),
             size = 1, fill = 'white') +
  geom_vline(xintercept = 0, linetype = 'FF', linewidth = 0.1, color = 'black') +
  ylab(NULL) +
  xlab(NULL) +
  theme_classic() +
  ggh4x::facet_grid2(
    rows = vars(donor),
    cols = vars(name),
    labeller = labeller(name = c("beta_lead" = "Dose-specific proliferation effect")),
    switch = 'y',
    scales = 'free_y',
    strip = strip_themed(
      text_y = element_text(angle = 0, size = 7),
      background_y = element_blank(),  # remove row facet box
      text_x = element_text(size = 7),
      background_x = element_rect(color = "black", linewidth = 0.25)
    )
  ) +
  theme(
    axis.text.x = element_text(angle = 0),
    axis.text = element_blank(),
    axis.ticks.y = element_blank(),
    panel.spacing = unit(0.005, "cm"),
    strip.placement = "outside",
    axis.ticks.length.y = unit(0, "pt"),
    legend.position = c(1, 1),
    legend.justification = c("right", "top"),
    axis.line = element_line(linewidth = 0.25)
  ) +
  guides(color = 'none') +
  labs(shape = expression(paste("Dose (", mu, "M)")))

p <- if(is.null(village$color) == FALSE) {
  p + scale_color_manual(values= donor_colors_darker)
}

ggsave(paste0(outplt, '_growthrates_errorbar.png'), bg = 'white', width = 4, height = pltheight, units = 'in')
ggsave(paste0(outplt, '_growthrates_errorbar.svg'), bg = 'transparent', width = 4, height = 8, units = 'in')
