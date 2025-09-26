
#%%%%%%%%%%%%%%% BENCHMARK FUNCTIONS %%%%%%%%%%%%%%
###################################################


# Create df for merging sim result files
create_df <- function(data) {
  cols <- c('model', colnames(data))
  data <- data.frame(matrix(ncol=length(cols), nrow=0))
  colnames(data) <- cols
  
  return(data)
}

# Adds model name column to df
add_modelcol <- function(file, data) {
  if (grepl("lm", file, ignore.case = TRUE)) {
    data$model <- "lm"
  } else if (grepl("freqdir", file, ignore.case = TRUE)) {
    data$model <- "freqdir"
  } else if (grepl("ege", file, ignore.case = TRUE)) {
    data$model <- "ege"
  } else if (grepl("dirttest", file, ignore.case = TRUE)) {
    data$model <- "bayes/t-test"
  } else {
    data$model <- NA  
  }
  return(data)
}

# Append sim results to the correct df by effect size
rbind_simresults <- function(data, filelist, model) {
  # Create empty df for merging sim results
  data <- create_df(data)
  
  # Merge files
  for (f in filelist) {
    df_to_merge <- read.csv(f)
    if(model == 'freq'){
      df_to_merge <- add_modelcol(f, df_to_merge)  
    } 
    data <- rbind(data, df_to_merge)
  }
  
  if(model == 'bayes'){
    data$model <- 'bayes'
  }
  
  return(data)
}

# Calculate effect level sensitivity
sensitivity_eff <- function(data) {
  
  if('beta_tr' %in% names(data)) {
    data <- data %>% 
      group_by(effect, effectscale, d, p, r, iter, g, o, z, f, s, t, i, model) %>%
      summarise(across(starts_with(c("tp_", "fn_")), sum),
                .groups = "drop") %>%
      mutate(
        across(starts_with("tp_"), 
               ~.x / (.x + get(paste0("fn_", substr(cur_column(), 4, nchar(cur_column()))))),
               .names = "sensitivity_{substr(.col, 4, nchar(.col))}")
      )
  } else {
    data <- data %>% 
      group_by(effect, effectscale, d, p, r, iter, g, o, z, f, s, t, model) %>%
      summarise(across(starts_with(c("tp_", "fn_")), sum),
                .groups = "drop") %>%
      mutate(
        across(starts_with("tp_"), 
               ~.x / (.x + get(paste0("fn_", substr(cur_column(), 4, nchar(cur_column()))))),
               .names = "sensitivity_{substr(.col, 4, nchar(.col))}")
      )
  }
  
  return(data)
}

# Initiate FDR/all effect sensitivity df
init_fdr_df <- function(data0, data) {
  
  if('beta_tr' %in% names(data0)) {
    data0 <- data0 %>% 
      group_by(d, p, r, iter, g, o, z, f, s, t, i, model) %>% 
      summarise(across(starts_with("fp_"), sum), 
                across(starts_with("tn_"), sum),
                .groups = "drop")
    data0 <- merge(data0, data)
  } else {
    data0 <- data0 %>% 
      group_by(d, p, r, iter, g, o, z, f, s, t, model) %>% 
      summarise(across(starts_with("fp_"), sum), 
                across(starts_with("tn_"), sum),
                .groups = "drop")
    data0 <- merge(data0, data)
  }

  return(data0)
}

# Calculate specificity from zero effect data
calc_specificity <- function(data) {
  if('beta_tr' %in% names(data)) {
    data <- data %>% 
      group_by(effect, effectscale, d, p, r, iter, g, o, z, f, s, t, i, model) %>% 
      summarise(across(starts_with(c("fp_", "tn_")), sum),
                .groups = "drop") %>%
      mutate(across(starts_with("tn_"), 
                    ~.x / (.x + get(paste0("fp_", substr(cur_column(), 4, nchar(cur_column()))))),
                    .names = "specificity_{substr(.col, 4, nchar(.col))}"))
  } else {
    data <- data %>% 
      group_by(effect, effectscale, d, p, r, iter, g, o, z, f, s, t, model) %>% 
      summarise(across(starts_with(c("fp_", "tn_")), sum),
                .groups = "drop") %>%
      mutate(across(starts_with("tn_"), 
                    ~.x / (.x + get(paste0("fp_", substr(cur_column(), 4, nchar(cur_column()))))),
                    .names = "specificity_{substr(.col, 4, nchar(.col))}"))
  }
  return(data)
}

# Merge fp sums by cutoff and calculate FDR
calc_fdr <- function(data, cutoffs) {
  if('beta_tr' %in% names(data)) {
    data <- data |> group_by(effect, effectscale, d, p, r, iter, g, o, z, f, s, t, i, model) |> 
      mutate(across(paste0("fp_", cutoffs), 
                    ~ . / (. + get(paste0("tp_", substr(cur_column(), 4, nchar(cur_column()))))),
                    .names = "fdr_{substr(.col, 4, nchar(.col))}")) |> 
      mutate(across(paste0("tn_", cutoffs), 
                    ~ . / (. + get(paste0("fp_", substr(cur_column(), 4, nchar(cur_column()))))),
                    .names = "specificity_{substr(.col, 4, nchar(.col))}"))
  } else {
    data <- data |> group_by(effect, effectscale, d, p, r, iter, g, o, z, f, s, t, model) |> 
      mutate(across(paste0("fp_", cutoffs), 
                    ~ . / (. + get(paste0("tp_", substr(cur_column(), 4, nchar(cur_column()))))),
                    .names = "fdr_{substr(.col, 4, nchar(.col))}")) |> 
      mutate(across(paste0("tn_", cutoffs), 
                    ~ . / (. + get(paste0("fp_", substr(cur_column(), 4, nchar(cur_column()))))),
                    .names = "specificity_{substr(.col, 4, nchar(.col))}"))
  }
  
  
  return(data)
}
