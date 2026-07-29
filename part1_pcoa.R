library(permute)
library(lattice)
library(vegan)
library(ggplot2)
library(ggpubr)
library(ggrepel)
library(dplyr)
library(readxl)
options(warn=-1)

filter_group <- function(sample_map, group=NA, cut_rate = NA, cut_num=NA){
  cut_off = cut_num
  if(is.finite(cut_rate)){
    if(cut_rate>1 || cut_rate < 0){
      stopifnot("cut_rate should range(0,1)" = 1)
    }else{
      cut_off = sample_map %>%
        dplyr::select(!!sym(group)) %>%
        dplyr::group_by(!!sym(group)) %>%
        dplyr::summarise(count=n()) %>%
        pull(count) %>%
        max() * cut_rate
      cut_off = as.integer(cut_off)
    }
  }
  
  select_grps <- sample_map %>%
    dplyr::select(!!sym(group)) %>%
    dplyr::group_by(!!sym(group)) %>%
    dplyr::summarise(count=n()) %>%
    dplyr::filter(count > cut_off) %>%
    dplyr::pull(!!sym(group))
  message("???????????")
  sample_map %>%
    dplyr::mutate( !!sym(group) := ifelse( !!sym(group) %in% select_grps, !!sym(group), paste("less_",cut_off, sep="")))
}

align_dt_sample <- function(dt, sample_map, ID=NA){
  intersect_id = intersect(sample_map[,ID],colnames(dt))
  if(length(intersect_id) != nrow(sample_map)){
    message("\033[31m警告\n\tdt和sample_map有数据不匹配\033[0m")
    message("\033[31m\t一共有",length(intersect_id),"个样本可以匹配\033[0m")
    sample_map = sample_map[sample_map[,ID] %in% intersect_id,]
  }
  dt = dt[,sample_map[,ID]] %>% filter(rowSums(.) !=0)
  list(dt=dt, sample_map=sample_map)
}

align_dist_sample <- function(dist, sample_map, ID=NA){
  dist = as.matrix(dist)
  intersect_id = intersect(sample_map[,ID], colnames(dist))
  if(length(intersect_id) != nrow(sample_map)){
    message("\033[31m警告\n\tdt和sample_map有数据不匹配\033[0m")
    message("\033[31m\t一共有",length(intersect_id),"个样本可以匹配\033[0m")
    sample_map = sample_map[sample_map[,ID] %in% intersect_id,]
  }
  dist = dist[ sample_map[,ID], sample_map[,ID] ]
  list(dist=as.dist(dist), sample_map=sample_map)
}

zy_pcoa <- function(dt=NA, sample_map=NA, group=NA, ID=NA, sample.color=NULL,
                    ado_method="bray", pca_method="bray",
                    levels=0.95, star_plot=F, ellipse_plot=T,
                    cut_rate = NA, cut_num=NA,
                    title="PCoA", x=1, y=2, ados=T, mydist=NULL){
  
  if(typeof(mydist) != "NULL"){
    fmt_profile = align_dist_sample(mydist, sample_map, ID=ID)
    mydist = fmt_profile$dist
  }else{
    fmt_profile = align_dt_sample(dt, sample_map, ID=ID)
    dt = fmt_profile$dt
  }
  sample_map = fmt_profile$sample_map
  
  if(is.finite(cut_rate) || is.finite(cut_num)){
    sample_map = filter_group(sample_map, group=group, cut_rate = cut_rate, cut_num=cut_num)
  }
  
  ## colors 
  if ( typeof(sample.color) == "NULL" ){
    sample.color = rainbow(length(unique(sample_map[,group])))
  }
  group_summ <- sample_map %>%
    dplyr::select(all_of(group)) %>%
    dplyr::group_by(across({{group}})) %>%
    dplyr::summarise(count=n()) %>%
    dplyr::mutate(new_label=paste(!!sym(group), " (", count, ")", sep=""))
  stopifnot(length(group_summ$new_label) == length(group_summ[[group]]))
  new_label <- setNames(as.character(group_summ$new_label), as.character(group_summ[[group]]))
  message(paste(length(unique(sample_map[,group])), "of groups to plot"))
  if(typeof(mydist) == "NULL"){
    mydist = vegdist(t(dt), method = pca_method)
  }else{
    mydist = as.dist(mydist)
  }
  ado_r2 = ado_p = NA
  if (isTRUE(ados)){
    if(length(unique(sample_map[,group])) > 1){
      ## adonis
      ado = adonis2(mydist ~ sample_map[,group])
      ado_r2 = round(ado$R2[1], digits = 4)
      ado_p = ado$`Pr(>F)`[1]
    }
  }
  pcoa = cmdscale(mydist, k=min(10, dim(mydist)[1]-1), eig=T)
  eigs = signif(pcoa$eig/sum(pcoa$eig), 4)*100
  point = pcoa$points
  
  colnames(point) = paste("pcoa.", 1:ncol(point),sep="")
  
  xlab = paste("PCoA", x, " (",eigs[x],"%)", sep="")
  ylab = paste("PCoA", y, " (",eigs[y],"%)", sep="")
  substitle <- paste0("'R'^2~'='~'", ado_r2, "'~~italic('p')~'='~'", ado_p, "'") %>% 
    as.formula() %>% 
    eval()
  
  dm = merge(point, sample_map, by.x='row.names', by.y=ID)

  if (typeof(sample.color) == "NULL"){
    sample.color = rainbow(length(unique(sample_map[,group]))) # 原来是 Group，可以保留
  }
  
  unique_prjs <- unique(dm$PRJ)
  n_prj <- length(unique_prjs)
  
  base_shapes <- c(15,16,2, 1, 5, 6, 3, 4)
  
  if (n_prj > length(base_shapes)) {
    stop("Too many PRJ groups! Only support up to 10 different shapes.")
  }
  
  selected_shapes <- base_shapes[seq_len(n_prj)]
  
  shapes <- setNames(selected_shapes, as.character(unique_prjs))
  
  p1 <- ggscatter(
    data = dm,
    x = paste0("pcoa.", x),
    y = paste0("pcoa.", y),
    color = "Group",
    shape = "PRJ",
    star.plot = star_plot,
    ellipse.level = levels,
    ellipse = ellipse_plot
  ) +
    theme_bw() +
    geom_vline(xintercept = 0, color = "gray", linetype = "dashed") +
    geom_hline(yintercept = 0, color = "gray", linetype = "dashed") +
    theme(
      panel.grid = element_blank(),
      text = element_text(color = "black"),
      axis.text = element_text(color = "black"),
      axis.ticks = element_line(color = "black", linewidth = 0.25),
      panel.border = element_rect(colour = "black", linewidth = 0.25)
    ) +
    scale_color_manual(values = sample.color, labels = new_label) +
    scale_shape_manual(values = shapes) + 
    labs(x = xlab, y = ylab, title = title, subtitle = substitle)
  
  list(plot = p1, new_label = new_label, dm = dm, dist_matrix = mydist)
}

bac_dt <- read.table("bacteria_profile.txt", header = T,  sep = "\t")
vir_dt <- read.table("virus_profile.txt", header = T,  sep = "\t")

sample_map = read.table("re_Sample.txt", header = T,  sep = "\t")

sample_map <- sample_map%>%
  select(Sample,Group,Type)
names(sample_map) <- c("Sample", "PRJ","Group")

desired_order <- c("Donor", "0 months-Effect","6 months-Effect","12 months-Effect", 
                   "0-NO-Effect","6-NO-Effect","12-NO-Effect")

sample_map$Group <- factor(sample_map$Group, levels = desired_order, ordered = TRUE)

colors <- c( "#0077B5","#e31a1c","#fdbf6f","#ff7f00", "#6a3d9a", "#cab2d6","#bc80bd")

result <- zy_pcoa(
  dt = dt,
  sample_map = sample_map,
  group = "Group",
  ID = "Sample",
  pca_method = "bray",
  ellipse_plot = FALSE,
  sample.color = colors
)

p_main <- result$plot +
  theme(axis.text.x = element_text(size = 17),
        axis.text.y = element_text(size = 17),
        axis.title.x = element_text(size = 19),
        axis.title.y = element_text(size = 19),
        aspect.ratio = 1 )
p1 <- p_main
p2 <- p_main

combined_plot <- (p1 / p2 ) + plot_layout(heights = c(1, 1))

print(combined_plot)

#####################
zy_pcoa_se_sd <- function(dt=NA, sample_map=NA, group=NA, ID=NA, sample.color=NULL,
                          ado_method="bray", pca_method="bray",
                          err_bar_type="se",
                          cut_rate = NA, cut_num=NA,
                          err_width=0.01,
                          title="PCoA", x=1, y=2){
  
  fmt_profile = align_dt_sample(dt, sample_map, ID=ID)
  dt = fmt_profile$dt
  sample_map = fmt_profile$sample_map
  
  if(is.finite(cut_rate) || is.finite(cut_num)){
    sample_map = filter_group(sample_map, group=group, cut_rate = cut_rate, cut_num=cut_num)
  }
  
  ## colors 
  if ( typeof(sample.color) == "NULL" ){
    sample.color = c(1:length(unique(sample_map[,group])))
  }
  group_summ <- sample_map %>%
    dplyr::select(all_of(group)) %>%
    dplyr::group_by(across({{group}})) %>%
    dplyr::summarise(count=n()) %>%
    dplyr::mutate(new_label=paste(!!sym(group), " (", count, ")", sep=""))
  
  new_label <- structure(group_summ$new_label,names=as.character(unlist(group_summ[,group])))
  
  message(paste(length(unique(sample_map[,group])), "of groups to plot"))
  
  otu.dist = vegdist(t(dt), method = pca_method) # calc dist matrix
  
  if(length(unique(sample_map[,group])) > 1){
    ## adonis
    ado = adonis2(otu.dist~sample_map[,group], method = ado_method)
    ado_r2 = round(ado$R2[1], digits = 4)
    ado_p = ado$`Pr(>F)`[1]
  }else{
    ado_r2 = NA
    ado_p = NA
  }
  
  pcoa = cmdscale(otu.dist, k=10, eig=T)
  eigs = signif(pcoa$eig/sum(pcoa$eig), 4)*100
  point = pcoa$points
  
  colnames(point) = paste("pcoa.", 1:ncol(point),sep="")
  
  xlab = paste("PCoA", x, " (",eigs[x],"%)", sep="")
  ylab = paste("PCoA", y, " (",eigs[y],"%)", sep="")
  
  substitle <- paste0("'R'^2~'='~'", ado_r2, "'~~italic('p')~'='~'", ado_p, "'") %>% 
    as.formula() %>% 
    eval()
  group = ifelse(length(unique(sample_map[,group])) == 1, sample.color[1], group)
  point = point[sample_map[,ID], ]
  dm = merge(point, sample_map, by.x='row.names', by.y=ID)
  tmp_mean = aggregate(point, by=list(c(sample_map[,group])), mean)
  tmp_sd  = aggregate(point, by=list(c(sample_map[,group])), sd)
  tmp_sd  = aggregate(point, by=list(c(sample_map[,group])), sd)
  
  
  plot_data = do.call(data.frame, aggregate(point, by=list(c(sample_map[,group])), 
                                            FUN = function(x){
                                              c(mean = mean(x), sd = sd(x), se = sd(x)/sqrt(length(x)))
                                            }))
  
  plot_x = paste("pcoa.", x, ".mean", sep="")
  plot_y = paste("pcoa.", y, ".mean", sep="")
  
  x_offset = paste("pcoa.", x, ".", err_bar_type, sep="")
  y_offset = paste("pcoa.", y, ".", err_bar_type, sep="")
  
  p1 <- ggplot(data=plot_data, aes(x = .data[[plot_x]], y = .data[[plot_y]], color = Group.1))+
    geom_point(size=10) +
    geom_errorbar(aes( xmin = .data[[plot_x]] - .data[[x_offset]],
                       xmax = .data[[plot_x]] + .data[[x_offset]]),
                  width=err_width
    )+
    geom_errorbar(aes( ymin = .data[[plot_y]] - .data[[y_offset]],
                       ymax = .data[[plot_y]] + .data[[y_offset]]),
                  width=err_width
    )+
    theme_bw()+
    theme(panel.grid = element_blank(),
          text = element_text(color="black"),
          axis.text = element_text(color="black"),
          axis.ticks = element_line(color="black", linewidth=0.25),
          panel.border = element_rect(colour="black", linewidth=0.25))+
    scale_fill_manual(values=sample.color, guide="none")+
    scale_color_manual(values=sample.color, labels=new_label)+
    labs(x=xlab, y=ylab, title=title, subtitle = substitle)
  list(plot=p1, new_label=new_label)
}

result_plot <- zy_pcoa_se_sd(dt=vir_dt, sample_map=sample_map, group="Group", ID="Sample", pca_method="bray", err_bar_type="se", sample.color=colors)
p_main <- result_plot$plot +
  theme(axis.text.x = element_text(size = 17),
        axis.text.y = element_text(size = 17),
        axis.title.x = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        aspect.ratio = 1 )
p1 <- p_main
p2 <- p_main

combined_plot <- (p1 / p2 ) + plot_layout(heights = c(1, 1))

print(combined_plot)

##########################
pairwise_adonis <- function(dt, 
                            group, 
                            method = "bray",
                            p_adjust_method = "fdr") {
  
  if (!is.data.frame(dt) && !is.matrix(dt)) 
    stop("dt must be a data frame or matrix")
  if (length(group) != nrow(dt)) 
    stop("length of group must equal nrow(dt)")
  names(group) <- rownames(dt)
  
  groups <- unique(group)
  if (length(groups) < 2) 
    stop("At least 2 groups are needed for pairwise comparison")
  
  pairs <- combn(groups, 2, simplify = FALSE)
  result <- data.frame(
    group1 = character(),
    group2 = character(),
    distance = character(),
    r2 = numeric(),
    r2_adj = numeric(),   # 新增：校正 R²
    p.value = numeric(),
    p.adj = numeric(),
    stringsAsFactors = FALSE
  )

  dist_mat <- vegdist(dt, method = method)
  dist_mat <- as.matrix(dist_mat)
  
  # 逐对比较
  for (pair in pairs) {
    g1 <- pair[1]
    g2 <- pair[2]
    selected_samples <- group %in% c(g1, g2)
    
    sub_group <- group[selected_samples]
    sub_dist_matrix <- dist_mat[selected_samples, selected_samples]
    sub_dist <- as.dist(sub_dist_matrix)
    
    test <- adonis2(sub_dist ~ sub_group, permutations = 999)
    r2 <- test$R2[1]
    p <- test$`Pr(>F)`[1]
    
    n <- sum(selected_samples)
    k <- length(unique(sub_group)) 
    r2_adj <- 1 - (1 - r2) * (n - 1) / (n - k)
    r2_adj <- max(r2_adj, 0) 
    
    result <- rbind(result, data.frame(
      group1 = g1,
      group2 = g2,
      distance = method,
      r2 = round(r2, 4),
      r2_adj = round(r2_adj, 4),
      p.value = round(p, 4),
      p.adj = NA
    ))
  }

  result$p.adj <- p.adjust(result$p.value, method = p_adjust_method)
  result$p.adj <- round(result$p.adj, 4)
  
  rownames(result) <- NULL
  return(result)
}

group_vector <- sample_map$Group 
names(group_vector) <- sample_map$Sample 
dt2 <- t(vir_dt)

identical(rownames(dt2), names(group_vector)[match(rownames(dt2), names(group_vector))])
pw_result <- pairwise_adonis(dt = dt2, group = group_vector, method = "bray")

levels_order <- c("Donor", "0 months-Effect","6 months-Effect","12 months-Effect", 
                  "0-NO-Effect","6-NO-Effect","12-NO-Effect")
pw_result$group1 <- factor(pw_result$group1, levels = rev(levels_order))
pw_result$group2 <- factor(pw_result$group2, levels = rev(levels_order))

assign_stars <- function(p) {
  ifelse(p < 0.001, "***", 
         ifelse(p < 0.01, "** ", 
                ifelse(p < 0.05, "*  ", "")))
}

pw_result$stars <- assign_stars(pw_result$p.adj)

data_plot <- pw_result %>%
  mutate(
    x = as.numeric(group1), 
    y = as.numeric(group2)
  )

labels <- levels(factor(c(pw_result$group1, pw_result$group2)))

p <- ggplot(data_plot, aes(x = x, y = y)) +
  geom_point(aes(size = r2_adj), alpha = 0.8, color = "steelblue") +
  geom_text(aes(label = stars), vjust = 0.5, hjust = 0.5, size = 4) +
  scale_size_continuous(range = c(3, 12), name = "Adjusted R²") +
  scale_x_continuous(
    breaks = 1:length(levels_order),
    labels = levels_order,
    name = "",
    expand = c(0.3, 0.3)
  ) +
  scale_y_continuous(
    breaks = 1:length(levels_order),
    labels = levels_order,
    name = "",
    expand = c(0.3, 0.3)
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    axis.text.y = element_text(hjust = 1, size = 12),
    panel.grid.major = element_line(color = "lightgray"),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    legend.position = "right",
    aspect.ratio = 1
  )

p1 <- p
p2 <- p

combined_plot <- (p1 / p2 ) + plot_layout(heights = c(1, 1))

print(combined_plot)
