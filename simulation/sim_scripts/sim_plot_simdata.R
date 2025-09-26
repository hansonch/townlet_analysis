library(tidyverse)
filepath <- "/Users/chloehanson/Documents/ucla/research/cellvillage/growthmodel/village_growth/output/sims_d12p3t4r3_b1_RUES1/"
setwd(filepath)

simdir <- 'simdata/limited_donors/'

simfiles <- list.files(paste0(filepath, simdir), pattern = '^dirsim_data')

library(RColorBrewer)
cls <- RColorBrewer::brewer.pal(8, 'Dark2')
cls <- c(rep(cls, times= 6), cls[1:2])

for (f in simfiles) {
  df_sim <- read_csv(paste0('./', simdir, f))
  
  if(!exists('df_allsim')) {
    df_allsim <- df_sim
  } else {
    df_allsim <- rbind(df_allsim, df_sim)
  }
}


df_sum <- df_allsim |> group_by(i, d, effect, time, replicate, donor_cov) |> summarise(sumrep = sum(representation))
df_sum <- df_sum |> rename(Donor=d)
df_means <- df_sum %>%
  filter(donor_cov == 1, time == 3) %>%
  group_by(Donor, effect) %>%
  summarize(mean_sumrep = mean(sumrep, na.rm = TRUE), .groups = "drop")

# 2. Plot histogram with vertical line at mean per facet
ggplot(df_sum[df_sum$donor_cov == 1 & df_sum$time == 3, ], aes(x = sumrep)) +
  geom_histogram(bins = 30, fill = "steelblue", alpha = 0.7) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "gray50", linewidth = 0.5) +  # static line
  geom_vline(data = df_means,
             aes(xintercept = mean_sumrep),
             color = "red",
             linewidth = 0.5) +  # mean per facet
  facet_grid(cols = vars(Donor), rows = vars(effect), labeller=label_both) +
  theme_classic() +
  xlab('Sum representation of donor group at final timepoint') +
  xlim(0,1)



