
# Global set up plot data
plt_data <- function(data, reps, timepts, donors, facet, cutoff, plt) {
  if (plt == 'sens') {pltnm = 'effsens'
  } else {
    if(plt == 'fdr') {pltnm = 'fdrsens'
    } else {
      if(plt == 'corr') {pltnm = 'corr'}
      else{
        if(plt == 'spec') {pltnm = 'spec'}
      }
      }
    }
  
  if (facet == 'd') {
    label = 'D'
    label2 = paste0('R=', reps, ',T=', timepts)
    filenm <- paste0('./plots/', pltnm, label, '_p', timepts, 'r', reps, '_', cutoff)
    data <- data[data$r == reps & data$p == timepts,]
  } else{
    if (facet == 'r') {
      label = 'R'
      label2 = paste0('D=', donors, ',T=', timepts)
      filenm <- paste0('./plots/', pltnm, label, '_p', timepts, 'd', donors, '_', cutoff)
      data <- data[data$d == donors & data$p == timepts,]
    } else{
      if (facet == 'p') {
        label = 'T'
        label2 = paste0('D=', donors, ',R=', reps)
        filenm <- paste0('./plots/', pltnm, label, '_p', reps, 'd', donors, '_', cutoff)
        data <- data[data$d == donors & data$r == reps,]
      } 
    }
  }
  
  if(cutoff != 'all') {
    data <- data[data$cutoff == cutoff,]
  }
  
  return(list(data, filenm, label, label2))
}

# Global plot theme 
plt_theme <- function(plot) {
  plot <- plot + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), 
                       # legend.position = 'none', 
                       axis.text = element_text(size = 7), 
                       axis.title = element_text(size = 7), 
                       strip.text = element_text(size = 7), 
                       axis.line = element_line(size = 0.25),
                       axis.ticks = element_line(size = 0.25),
                       # panel.grid.major = element_line(size = 0.5),
                       # panel.grid.minor = element_line(size = 0.25),
                       text = element_text(family = "Helvetica"),
                       # strip.background = element_rect(fill = "transparent", colour = "black", size = 0.25), 
                       # panel.background = element_rect(fill = "transparent", colour = NA),
                       # plot.background = element_rect(fill = "transparent", colour = NA),
                       # legend.background = element_rect(fill = "transparent"),
                       legend.box.background = element_rect(fill = "transparent"))
  return(plot)
}


# Correlation plots
plt_corr <- function(data, reps, timepts, donors, facet, cutoff=0.05, plot) {
  data <- plt_data(data, reps, timepts, donors, facet, cutoff= 'all', plt='corr')
  filenm <- data[[2]]
  label <- data[[3]]
  label2 <- data[[4]]
  data <- data[[1]]
  
  methods <- c('Spearman', 'Pearson')
  exts <- c('.png', '.svg')
  
  # Create plots and save them for each method and each extension
  lapply(methods, function(method) {
    # Create a new column for correlation based on the method
    data$cor <- data[[method]]
    
    facet_var <- rlang::sym(facet)
    
    # Generate the plot
    p <- ggplot(data, 
                aes(x = as.factor(effectscale), y = cor, fill = model)) +
      geom_boxplot(outlier.shape = NA, lwd=0.25) +
      theme_classic() +
      xlab('Effect scale') +
      ylab(method) +
      ylim(c(-0.025, 1.0)) +
      facet_grid(cols = vars(!!facet_var),
                 labeller = labeller(.cols = function(x) paste(paste(label, x, sep = '='), label2, sep=','))) 
    
    p <- plt_theme(p)
    
    # Save both PNG and SVG files
    ggsave(paste0(filenm, '_', method, '.png'), plot = p, height = 2, width = 3.5, dpi=300, bg = "transparent")
    # ggsave(paste0(filenm, '_', method, '.svg'), plot = p, height = 2, width = 3.5, bg = "transparent")
  })
}

# FDR Plots
plt_fdrsens <- function(data=df_fdr, reps=NULL, timepts=NULL, donors=NULL, facet='d', cutoff=0.05, effect=0.04) {
  data <- plt_data(data, reps, timepts, donors, facet, cutoff, plt='fdr')
  filenm <- data[[2]]
  label <- data[[3]]
  label2 <- data[[4]]
  data <- data[[1]]
  
  facet_var <- sym(facet)

  p <- ggplot(data, 
              aes(x = FDR, y = Sensitivity, color = model, shape=as.factor(cutoff), group = interaction(model, effect))) +
    geom_point() +
    geom_line(lwd=0.25) +
    theme_classic() +
    ylim(c(0, 1)) +
    xlim(c(0,1)) +
    facet_grid(cols = vars(!!facet_var),
               labeller = labeller(.cols = function(x) paste(paste(label, x, sep = '='), label2, sep=','))) 
  
  p <- plt_theme(p)
  
  
  # Save both PNG and SVG files
  exts <- c('.png') #, '.svg')
  sapply(exts, function(ext) {
    print(paste0(filenm, ext))
    ggsave(paste0(filenm, ext), plot = p, height = 2, width = 3.5)
  })
  return(p)
}

# FDR Plots
plt_roc <- function(data=df_fdr, reps=NULL, timepts=NULL, donors=NULL, facet='d', cutoff=0.05, effect=0.04) {
  data <- plt_data(data, reps, timepts, donors, facet, cutoff, plt='fdr')
  filenm <- data[[2]]
  label <- data[[3]]
  label2 <- data[[4]]
  data <- data[[1]]
  
  # ncuts <- length(unique(data$cutoff))
  facet_var <- sym(facet)
  if(effect != 'all') {
    data = data[data$effect==effect,]
  }
  
  data$cutoffshape <- data$cutoff
  data$cutoffshape[data$cutoff > 0.1] <- 0.2 
  data$cutoffshape[data$cutoff <= 0.1] <- 0.1
  data$effect <- as.factor(data$effect)
  data_pts <- data[data$cutoff <= 0.1,]
  print(unique(data_pts$cutoff))
  print(head(data_pts))
  print(colnames(data_pts))
  
  p <- ggplot() + 
    geom_point(data=data, 
               aes(x = 1-Specificity, y = Sensitivity, color = model), size=0.01) +
    geom_line(data=data, 
              aes(x = 1-Specificity, y = Sensitivity, color = model), lwd=0.25) +
    geom_point(data=data_pts, aes(x = 1-Specificity, y = Sensitivity, shape=as.factor(cutoff), color=model), size=1) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
    facet_grid(cols = vars(!!facet_var), rows = vars(effect), labeller = label_both) +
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
  
  p <- plt_theme(p)
  
  
  # Save both PNG and SVG files
  exts <- c('.png') #, '.svg')
  sapply(exts, function(ext) {
    print(paste0(filenm, ext))
    ggsave(paste0(filenm, ext), plot = p, height = 6, width = 6, units = 'in')
  })
  return(p)
}

plt_fdreff <- function(data=df_fdr, reps=NULL, timepts=NULL, donors=NULL, facet='d', cutoff=0.05) {
  data <- plt_data(data, reps, timepts, donors, facet, cutoff, plt='fdr')
  filenm <- data[[2]]
  label <- data[[3]]
  label2 <- data[[4]]
  data <- data[[1]]
  
  facet_var <- sym(facet)
  
  p <- ggplot(data, 
              aes(x = as.factor(effect), y = FDR, color = model, shape=as.factor(cutoff), group = interaction(model, cutoff))) +
    geom_point() +
    geom_line(lwd=0.25) +
    theme_classic() +
    ylim(c(0, 1)) +
    facet_grid(cols = vars(!!facet_var),
               labeller = labeller(.cols = function(x) paste(paste(label, x, sep = '='), label2, sep=','))) 
  
  p <- plt_theme(p)
  
  
  # Save both PNG and SVG files
  exts <- c('.png') #, '.svg')
  sapply(exts, function(ext) {
    print(paste0(filenm, ext))
    ggsave(paste0(filenm, ext), plot = p, height = 2, width = 3.5)
  })
  return(p)
}


# Sensitivity Plots
plt_effsens <- function(data=df_effsens, reps=NULL, timepts=NULL, donors=NULL, facet='d', cutoff= 'all') {
  
  data <- plt_data(data, reps, timepts, donors, facet, cutoff, plt='sens')
  filenm <- data[[2]]
  label <- data[[3]]
  label2 <- data[[4]]
  data <- data[[1]]
  print(label)
  
  ncuts <- length(unique(data$cutoff))
  data <- data[data$cutoff < 0.4,]
  
  p <- ggplot(data, 
              aes(x = as.factor(effectscale), y = Sensitivity, color = model, group=model)) +
    geom_point(size=0.5) +
    geom_line(lwd=0.25) +
    theme_classic() +
    xlab('Effect') +
    ylim(c(0, 1)) 
  
  facet_var <- sym(facet)
  
  if (cutoff == 'all') {
    p <- p + facet_grid(cols = vars(!!facet_var), rows=vars(cutoff),  
                        labeller = labeller(.cols = function(x) paste(paste(label, x, sep = '='), label2, sep= ', '),
                                            cutoff=function(x) paste(x, sep = ' = '))) 
    
  } else {
    p <- p + facet_grid(cols = vars(!!facet_var),  
                        labeller = labeller(.cols = function(x) paste(paste(label, x, sep = '='), label2, sep= ', '))) 
  }
  
  p <- plt_theme(p) 
  
  # Save both PNG and SVG files
  exts <- c('.png', '.svg')
  sapply(exts, function(ext) {
    ggsave(paste0(filenm, ext), plot = p, height = 1.5, width = 4.53, units = 'in')
  })
  return(p)
}

# Sensitivity Plots
plt_effsens_equal <- function(data=df_effsens, reps=NULL, timepts=NULL, donors=NULL, facet='d', cutoff= 'all') {
  
  data <- plt_data(data, reps, timepts, donors, facet, cutoff, plt='sens')
  filenm <- data[[2]]
  label <- data[[3]]
  label2 <- data[[4]]
  data <- data[[1]]
  print(label)
  
  ncuts <- length(unique(data$cutoff))
  data <- data[data$cutoff < 0.4,]
  


p <- ggplot(data,
            aes(x = as.factor(effectscale), y = Sensitivity, color = color, group = model)) +
  geom_point(size = 0.5) +
  geom_line(linewidth = 0.25) +
  scale_colour_manual(values = c('black', 'tomato'), name = NULL) +  
  theme_classic() +
  xlab('Effect') +
  ylim(c(0, 1)) +
  scale_x_discrete(
    expand = c(0, 0.05)  # Remove padding between the axis and the first tick
  ) +
  theme(
    panel.grid.major = element_line(color = "gray90", size = 0.25),
    panel.grid.minor = element_line(color = "gray95", size = 0.15),
    panel.grid.major.x = element_line(),
    panel.grid.major.y = element_line(),
    panel.grid.minor.x = element_line(),
    panel.grid.minor.y = element_line(),
    # Legend inside bottom right
    legend.position = c(0.98, 0.05),
    legend.justification = c(1, 0),
    legend.spacing.y = unit(0.25, "mm"),  # Adjust vertical spacing (smaller value means tighter)
    legend.spacing.x = unit(1, "mm"),  # Adjust horizontal spacing if needed
    legend.key.size = unit(3, "mm"),
    legend.text = element_text(size=7)
  )
  
  p <- plt_theme(p) 
  p <- p + theme(text = element_text(color = "black"),                 
                            axis.text = element_text(color = "black"),            
                            axis.title = element_text(color = "black"),          
                            plot.title = element_text(color = "black"),         
                            strip.text = element_text(color = "black"),         
                            legend.text = element_text(color = "black"),        
                            legend.title = element_text(color = "black"))       
  
  # Save both PNG and SVG files
  exts <- c('.png', '.svg')
  sapply(exts, function(ext) {
    ggsave(paste0(filenm, ext), plot = p, height = 1.75, width = 1.75, units = 'in')
  })
  return(p)
}
# #################### OLD FUNCTIONS #########################

# Specificity Plots
plt_spec <- function(data, cutoff=0.05, xaxis='d', reps, timepts, donors, facet) {
  
  data <- plt_data(data, reps, timepts, donors, facet, cutoff, plt='spec')
  filenm <- data[[2]]
  label <- data[[3]]
  label2 <- data[[4]]
  data <- data[[1]]
  print(label)
  
  if (facet == 'd') {
    xlabel = 'Donors'
  } else {
    if (facet == 'r') {
      xlabel = 'Replicates'
    }
    if (facet == 'p') {
      xlabel = 'Time points'
    }
  }
  
  data <- data[data$cutoff == cutoff,]
  
  p <- ggplot(data, aes(x = !!sym(facet), y = Specificity, color = model)) +
    geom_point(size=0.5) +
    geom_line(linewidth=0.25) +
    xlab(xlabel) +
    theme_classic() +
    ylim(c(0, 1)) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1) )
    
  p <- plt_theme(p) + theme(legend.position = "none")
  # Save both PNG and SVG files
  exts <- c('.png', '.svg')
  sapply(exts, function(ext) {
    ggsave(paste0(filenm, ext), plot = p, height = 1.5, width = 1.5, units = 'in')
  })
  return(p)
}
