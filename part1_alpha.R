library(permute)
library(lattice)
library(vegan)
library(ggplot2)
library(ggpubr)
library(tibble)
get_pan_data=function(dd,permutations){
  dd.curve=specaccum(t(dd), method = "random",permutations=permutations)
  dd.curve.data=data.frame(Sites=dd.curve$sites, Richness=dd.curve$richness, SD=dd.curve$sd)
  #dd.curve.data$label=rep(nm, nrow(dd.curve.data))
  dd.curve.data
}

zy_nspecies = function(dt=NA, sample_map = NA,
                       group="Group", ID="Sample",
                       sample.color=NA,
                       title="Rarefaction curve analysis",
                       permutations=10){
  
  if (missing(sample.color)){
    sample.color = rainbow(length(unique(sample_map[,group])))
  }
  message(paste(length(sample.color), "of groups to plot"))
  
  dt = dt[,sample_map[,ID], drop=F]
  
  grps = unique(sample_map[,group])
  ngs = length(grps)
  result = data.frame()
  ig = 1
  
  for(g in grps){
    cat("\r", ig," / ", ngs)
    ig = ig + 1
    
    temp_map = sample_map[which(sample_map[,group]==g),]
    temp_dt = dt[,temp_map[,ID], drop=F]
    
    if(ncol(temp_dt) > 1){
      temp_result = get_pan_data(temp_dt, permutations)
      temp_result[,group] = g
      result = rbind(result, temp_result)
    } else {
      warning(paste("Not enough samples in group", g, "to perform analysis."))
    }
  }
  
  if(is.factor(sample_map[,group])){
    result[,group] = factor(result[,group], levels = levels(sample_map[,group]))
  }
  
  p = ggplot(data=result, aes(x=Sites, y=Richness, color=.data[[group]])) +
    geom_line(size=1) +
    geom_errorbar(aes(ymax=Richness+SD, ymin=Richness-SD), width=.25) +
    theme_bw() +
    theme(panel.grid = element_blank()) +
    scale_color_manual(values=sample.color) +
    xlab("Number of samples") +
    ylab("Number of species") +
    ggtitle(title)
  
  print(p)
}

####绘制α多样性箱线图
sigFunc = function(x){
  if(x < 0.001){"***"} 
  else if(x < 0.01){"**"}
  else if(x < 0.05){"*"}
  else{NA}}

numFunc = function(x){
  if(x < 0.001){formatC(x, digits = 1, width = 1, format = "e", flag = "0")}
  else if(x<0.05){formatC(x, digits = 3, width = 1, format = "f", flag = "0")}
  else{NA}
}

zy_alpha = function(dt=NA, sample_map=NA, group="Group", ID="Sample", # 必须参数
                    index="shannon", # 计算参数
                    sample.color=NA, # 美化参数
                    box_width=0.5, # 箱式图宽度
                    title="alpha diversity", # 文字参数,
                    violin = F
){
  if (any(is.na(sample.color))){
    sample.color = c(1:length(unique(sample_map[,group])))
  }
  message(paste(length(sample.color), "of groups to plot"))
  
  dt = dt[,sample_map[,ID]]
  dt = dt[rowSums(dt)!=0,]
  
  if(tolower(index) == "obs"){
    alpha = data.frame(alpha=colSums((dt>0)+0))
  }else{
    alpha = data.frame(alpha = vegan::diversity(t(dt),index=index))
  }
  
  dm = merge(alpha,sample_map, by.x='row.names', by.y=ID)
  comp = combn(as.character(unique(dm[,group])),2,list)
  
  p = ggplot(dm, aes(x=.data[[group]], y=alpha,fill=.data[[group]]))
  if(isTRUE(violin)){
    p <- p+
      geom_violin()+
      geom_boxplot(width=box_width, fill="white",
                   position = position_dodge2(preserve = 'single')
                   ,outlier.shape = 21,outlier.fill=NA, outlier.colour = NA)
  }else{
    p <- p+ 
      geom_boxplot(position = position_dodge2(preserve = 'single')
                   ,outlier.shape = 21,outlier.fill=NA, outlier.color="#c1c1c1")
  }
  
  ylabs = structure(c("Number of OTUs","Shannon index", "1 - Simpson index", "Invsimpson index"),
                    names=c("obs", "shannon", "simpson","invsimpson"))
  ylab = ylabs[tolower(index)]
  
  
  p <- p+
    theme_bw()+
    theme(panel.grid = element_blank())+
    scale_fill_manual(values=sample.color)+
    geom_signif(comparisons =comp,test='wilcox.test',test.args=list(exact=F),step_increase = 0.1,map_signif_level=numFunc)+
    # geom_signif(comparisons =comp,test='wilcox.test',test.args=list(exact=F),step_increase = 0.1)+
    labs(title=title, y = ylab, x=NULL)
  
  p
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

library(vegan)

calculate_alpha_by_sample <- function(dt, sample_map) {
  # 确保只保留丰度表和 sample_map 中都存在的样本
  common_samples <- intersect(colnames(dt), sample_map$Sample)
  dt <- dt[, common_samples]
  sample_map <- sample_map[sample_map$Sample %in% common_samples, , drop = FALSE]
  
  # 计算每个样本的 alpha 指数
  alpha <- list()
  alpha$obs <- colSums(dt > 0)                    
  alpha$shannon <- diversity(t(dt), index = "shannon")
  alpha$simpson <- diversity(t(dt), index = "simpson")
  alpha$invsimpson <- diversity(t(dt), index = "invsimpson")
  
  alpha_df <- data.frame(
    Sample = names(alpha$obs),
    obs = alpha$obs,
    shannon = alpha$shannon,
    simpson = alpha$simpson,
    invsimpson = alpha$invsimpson
  )
  
  alpha_df <- merge(alpha_df, sample_map, by.x = "Sample", by.y = "Sample")
  
  alpha_df <- alpha_df[, c("Sample","Group", "Timepoint","People","Type", "obs", "shannon", "simpson", "invsimpson")]
  
  return(alpha_df)
}

dt <- read.table("virus_profile.txt", header = T,  sep = "\t")#bacteria_profile.txt
sample_map = read.table("re_Sample.txt", header = T,  sep = "\t")
sample_map$Timepoint[sample_map$Timepoint == "pre-FMT"] <- "0"
alpha_result <- calculate_alpha_by_sample(dt, sample_map)
alpha_result <- alpha_result[,1:7]
#write.csv(alpha_result, "vir_alpha_summary.csv",sep="\t", quote = F,row.names = FALSE)

data <- alpha_result
data$Type <- as.factor(data$Type)

desc_stats <- data %>%
  group_by(Type) %>%
  summarise(
    n = n(),
    obs_mean = mean(obs),
    obs_sd = sd(obs),
    shannon_mean = mean(shannon),
    shannon_sd = sd(shannon)
  ) %>%
  mutate(
    obs_mean_sd = paste0(round(obs_mean, 2), " ± ", round(obs_sd, 2)),
    shannon_mean_sd = paste0(round(shannon_mean, 3), " ± ", round(shannon_sd, 3))
  )
print(desc_stats)

shapiro_shannon <- data %>%
  group_by(Type) %>%
  summarise(shapiro_p = shapiro.test(shannon)$p.value)

if (length(unique(data$Type)) > 1) {
  
  # Shannon 多样性
  kruskal_shannon <- data %>%
    kruskal_test(shannon ~ Type)
  print(kruskal_shannon)
  
  # 成对比较（Dunn 检验）
  dunn_shannon <- data %>%
    dunn_test(shannon ~ Type, p.adjust.method = "bonferroni")
  print(dunn_shannon)
  
  # obs 物种数
  kruskal_obs <- data %>%
    kruskal_test(obs ~ Type)
  print(kruskal_obs)
  
  dunn_obs <- data %>%
    dunn_test(obs ~ Type, p.adjust.method = "bonferroni")
  print(dunn_obs)
  
} else {
  cat("⚠️ 只有一个 Type (", unique(data$Type), ")，无法进行组间显著性检验。\n")
  cat("请提供包含多个 Type 的完整数据。\n")
}

##############多样性
bac_dt <- read.table("bac_alpha_summary.csv", header = T,  sep = ",")
bac_dt$Class <- "Bacteria"
vir_dt <- read.table("vir_alpha_summary.csv", header = T,  sep = ",")
vir_dt$Class <- "Viruses"

dt <- rbind(bac_dt,vir_dt)

desired_order <- c("Donor", "0 months-Effect","6 months-Effect","12 months-Effect", 
                   "0-NO-Effect","6-NO-Effect","12-NO-Effect")

dt$Type <- factor(dt$Type, levels = desired_order, ordered = TRUE)

colors <- c( "#0077B5","#e31a1c","#fdbf6f","#ff7f00", "#6a3d9a", "#cab2d6","#bc80bd")

p <- ggplot(dt, aes(x = Type, y = shannon, fill = Type)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(color = "black", position = position_jitter(width = 0.2), 
              size = 0.5, alpha = 0.7) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    strip.background = element_rect(fill = "white"),
    strip.text = element_text( size = 19),
    axis.text = element_text(size = 17),
    axis.title = element_text(size = 19),
    axis.title.x = element_blank(),           # 👈 去掉 x 轴标题
    axis.ticks.x = element_blank(),           # 👈 去掉 x 轴刻度线
    axis.text.x = element_blank(),            # 👈 如果你也想隐藏 x 轴标签文字（可选）
    legend.text = element_text(size = 14),
    legend.title = element_text(size = 16),
    aspect.ratio = 0.5
  ) +
  facet_wrap(~ Class,scales = "free_y", ncol = 1) + 
  labs(title = "",
       x = NULL,                               # 👈 确保不显示 x 标签
       y = "shannon diversity index") +
  scale_fill_manual(values = colors) + 
  scale_color_manual(values = colors) + 
  guides(color = FALSE, fill = guide_legend(override.aes = list(alpha = 1)))

p

###########细菌和病毒相关性
bac_dt <- read.table("bac_alpha_summary.csv", header = T,  sep = ",")
bac_dt$Class <- "Bacteria"
vir_dt <- read.table("vir_alpha_summary.csv", header = T,  sep = ",")
vir_dt$Class <- "Viruses"

df_combined <- rbind(bac_dt, vir_dt)

df_combined$Class <- as.factor(df_combined$Class)
df_combined$Type <- as.factor(df_combined$Type)  # 确保 Type 是因子类型

# 确认 bac_df 和 vir_df 是否正确过滤
bac_df <- df_combined %>% filter(Class == "Bacteria")
vir_df <- df_combined %>% filter(Class == "Viruses")

# 在 inner_join 之后，确保选择了所有需要的列
matched_df <- bac_df %>%
  inner_join(vir_df, by = c("Sample", "Group", "Timepoint", "People", "Type"), suffix = c("_bac", "_vir")) %>%
  select(Sample, Group, Timepoint, People, Type,
         obs_bac = obs_vir, 
         obs_vir = obs_bac, 
         shannon_bac = shannon_vir, 
         shannon_vir = shannon_bac)  # 根据实际列名调整

desired_order <- c("Donor", "0 months-Effect","6 months-Effect","12 months-Effect", 
                   "0-NO-Effect","6-NO-Effect","12-NO-Effect")

matched_df$Type <- factor(matched_df$Type, levels = desired_order, ordered = TRUE)

colors <- c( "#0077B5","#e31a1c","#fdbf6f","#ff7f00", "#6a3d9a", "#cab2d6","#bc80bd")


p_obs <- ggplot(matched_df, aes(x = obs_vir, y = obs_bac, color = Type)) +
  geom_point(size = 2) +  # 散点图
  
  # 添加线性回归线 + 置信区间
  geom_smooth(method = "lm", se = TRUE, alpha = 0.3) +
  
  # 在图中添加 R² 和 p-value（每个 facet 一个）
  stat_cor(aes(label = paste(..rr.label.., ..p.label.., sep = "~`,`~")),
           label.x.npc = 0.05, label.y.npc = 0.9,
           size = 3, parse = TRUE) +  # 显示 R² 和 p
  
  # 分面
  facet_wrap(~ Type, scales = "free",ncol = 4) +
  
  # 坐标轴标签和标题
  labs(
    x = "Observed Species (Viruses)",
    y = "Observed Species (Bacteria)",
    color = "Group",
    title = "Comparison of Observed Species between Bacteria and Viruses"
  ) +
  scale_color_manual(values = colors) +
  theme_minimal() +
  theme(
    # 标题、副标题、轴标签、图例等字体大小
    plot.title = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 17),
    axis.text = element_text(size = 17),
    legend.title = element_text(size = 20),
    legend.text = element_text(size = 14),
    strip.text = element_text(size = 16, face = "bold"),
    
    # 添加边框（关键：使用 panel.border）
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    panel.grid = element_blank(),
    panel.spacing = unit(1, "lines")
  )

p_obs

################
# 绘制带 R² 的散点图
p_shannon <- ggplot(matched_df, aes(x = shannon_vir, y = shannon_bac, color = Type)) +
  geom_point(size = 2) +  # 散点图
  
  # 添加线性回归线 + 置信区间
  geom_smooth(method = "lm", se = TRUE, alpha = 0.3) +
  
  # 在图中添加 R² 和 p-value（每个 facet 一个）
  stat_cor(aes(label = paste(..rr.label.., ..p.label.., sep = "~`,`~")),
           label.x.npc = 0.05, label.y.npc = 0.9,
           size = 3, parse = TRUE) +  # 显示 R² 和 p
  
  # 分面
  facet_wrap(~ Type, scales = "free",ncol = 4) +
  
  # 坐标轴标签和标题
  labs(
    x = "Shannon (Viruses)",
    y = "Shannon (Bacteria)",
    color = "Group",
    title = "Comparison of Shannon between Bacteria and Viruses"
  ) +
  scale_color_manual(values = colors) +
  theme_minimal() +
  theme(
    # 标题、副标题、轴标签、图例等字体大小
    plot.title = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 17),
    axis.text = element_text(size = 17),
    legend.title = element_text(size = 20),
    legend.text = element_text(size = 14),
    strip.text = element_text(size = 16, face = "bold"),
    
    # 添加边框（关键：使用 panel.border）
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    panel.grid = element_blank(),
    panel.spacing = unit(1, "lines")
  )

p_shannon
