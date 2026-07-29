library(ggplot2)
library(pROC)
library(dplyr)
library(data.table) 

my_join <- function(dt, group, join_str="zysplitstr"){
  dt[,group] = lapply(dt[,group],as.character)
  dt$zy_tmp_group = apply(dt[,group], 1, function(x)paste(x, collapse = join_str))
  return(dt)
}

my_split <- function(dt, column, into, sep="zysplitstr"){
  splits <- strsplit(dt[[column]], sep)
  split_dt <- do.call(rbind, splits)
  colnames(split_dt) <- into
  dt[, into] <- split_dt
  return(dt)
}

map_name <- function(roc.list){
  oc = c() # old name
  nc = c() # new name
  for(rb in names(roc.list)){
    # b = signif(ci(roc.list[[rb]], of="auc")*100, digits=3)
    b = sprintf("%0.1f",ci(roc.list[[rb]], of="auc")*100)
    c = paste(rb, " (",b[2], "%)\t95% CI: " , b[1],"%-",b[3],"%", sep="")
    oc = c(oc,rb)
    nc = c(nc,c)
  }
  names(nc) = oc
  nc
}

calc_auc <- function(dt, pred=NA, true=NA, group=NULL,acc=F,levels=NA,
                     boot_n=2000){
  roc.list = list()
  
  if(typeof(group) == "NULL"){
    if(sum(is.na(levels)) == 1){
      levels = unique(dt[,true])
    }
    roc.list['AUC'] = list( roc(dt[,true], dt[,pred], levels=levels))
    grps = "AUC"
    
  }else{
    if(length(group) > 1){
      old_group = group
      dt = my_join(dt, group)
      group = "zy_tmp_group"
    }
    grps = unique(dt[,group])
    if(length(grps) == 1){
      if(sum(is.na(levels)) == 1){
        levels = unique(dt[,true])
      }
      roc.list['AUC'] = list(roc(dt[,true], dt[,pred], levels=levels))
    }else{
      for(g in grps){
        temp_dt = dt[dt[,group]==g,]
        if(sum(is.na(levels)) == 1){
          levels = unique(temp_dt[,true])
        }
        roc.list[as.character(g)] = list(  roc(temp_dt[,true], temp_dt[,pred], levels=levels))
      }
    }
  }
  names_ = names(roc.list)
  result_auc = matrix(NA, ncol=6,nrow=length(grps),
                      dimnames=list(names_, c("low","auc","high","low_acc","acc","high_acc")))
  for(i in names_){
    b = sprintf("%0.4f",ci(roc.list[[i]], of="auc")*100)
    result_auc[i,c(1,2,3)] = as.numeric(b)
    if(isTRUE(acc)){
      ac = ci.coords(roc.list[[i]], x="best", ret="accuracy", transpose=F)
      ac = sprintf("%0.4f",unlist(ac)*100)
      ac[2] = sprintf("%0.4f",coords(roc.list[[i]], x="best", ret="accuracy", transpose=F)*100)
      result_auc[i,c(4,5,6)] = ac
    }
  }
  
  result_auc = as.data.frame(result_auc)
  if(exists("old_group")){
    result_auc$zy_tmp_group = rownames(result_auc)
    result_auc = my_split(result_auc, group, old_group)
    result_auc$zy_tmp_group <- NULL
    rownames(result_auc) = NULL
  } else if( typeof(group) != "NULL" ){
    result_auc[,group] = rownames(result_auc)
    rownames(result_auc) = NULL
  }
  list(table=result_auc)
}

plot_roc <- function(dt, pred=NA, true=NA, group=NULL, levels=NA,
                     fill=FALSE,
                     cols = NA, conf_level=0.95, boot_n=2000){
  old_scipen = getOption("scipen")
  old_digits = getOption("digits")
  options(scipen=0)
  options(digits=7)
  
  roc.list = list()
  if(typeof(group) == "NULL"){
    if(sum(is.na(cols)) == 1){cols = "darkblue"}
    if(sum(is.na(levels)) == 1){levels = unique(dt[,true])}
    roc.list['AUC'] = list(roc(dt[,true], dt[,pred], levels=levels))
  }else{
    if(length(group) > 1){
      old_group = group
      dt = my_join(dt, group, " - ")
      group = "zy_tmp_group"
    }
    grps = unique(dt[,group])
    if(sum(is.na(cols)) == 1){
      cols=c(1:length(grps))
    }
    for(g in grps){
      if(sum(is.na(levels)) == 1){levels = unique(dt[,true])}
      temp_dt = dt[dt[,group]==g,] %>% droplevels
      roc.list[as.character(g)] = list(  roc(temp_dt[,true], temp_dt[,pred], levels=levels))
    }
  }
  new_name_map <- map_name(roc.list)
  p <- ggroc(roc.list)+
    theme_bw()+
    geom_segment(data = data.frame(x = 0, y = 1),
                 aes(x = x, y = y, xend = 1, yend = 0),
                 color = "#d9d9d9", lwd = .4, inherit.aes = F)+
    scale_color_manual(values=cols, labels=new_name_map)+
    theme(
      panel.grid.minor = element_blank()
      ,panel.grid = element_line(linetype="dashed", color="black", linewidth = 0.2)
      ,panel.border = element_rect(color="black", linewidth = 0.5)
      ,axis.ticks = element_line(color="black", linewidth = 0.5)
      ,axis.ticks.length = unit(2,"mm")
      ,axis.text  = element_text(color="black")
    )
  
  if(isTRUE(fill)){
    ci.list <- lapply(roc.list, function(rocobj)
      setDT(
        data.frame(
          ci.se(rocobj, specificities=seq(0, 1, 0.1)), check.names=F)
        ,keep.rownames = T)
    )
    data_ci <- bind_rows(ci.list, .id="plot_group")
    data_ci$rn = as.numeric(data_ci$rn)
    p <- p+
      geom_ribbon(data=data_ci,aes(x=rn, ymin=`2.5%`, ymax=`97.5%`, fill=plot_group),
                  alpha=.3,
                  inherit.aes = F)+ 
      scale_fill_manual(values=cols, labels=new_name_map)
  }
  
  options(scipen = old_scipen)
  options(digits = old_digits)
  list(plot=p, ROC=roc.list, labels=new_name_map)
}

###############用randomforest.py进行随机森林分析
##################pre和post6
auc1 <- read.table('../post12/03.importance/auc/Bacteria_auc.txt', sep = '\t', header = TRUE, fill = TRUE)
auc2 <- read.table('../post12/03.importance/auc/Virus_auc.txt', sep = '\t', header = TRUE, fill = TRUE)

auc_list <- list(
  auc1 = auc1,
  auc2 = auc2
)

summarize_by_X <- function(data) {
  data %>%
    group_by(X) %>%
    summarise(
      avg_auc = mean(auc, na.rm = TRUE),
      avg_high = mean(high, na.rm = TRUE),
      avg_low = mean(low, na.rm = TRUE)
    )
}

summary_list <- lapply(auc_list, summarize_by_X)

summary_list_named <- lapply(names(summary_list), function(name) {
  summary_list[[name]]$source <- name
  summary_list[[name]]
})

all_data <- bind_rows(summary_list_named)

sources_map <- c("auc1" = "Bacteria", 
                 "auc2" = "Virus")

all_data <- all_data %>%
  mutate(source = case_when(
    source %in% names(sources_map) ~ sources_map[source],
    TRUE ~ source 
  ))

keep_x <- c(1, seq(5, 100, by = 5))
#keep_x <- seq(from = 1, to = 50, by = 1)
filtered_data <- all_data %>%
  filter(X %in% keep_x)

filtered_data <- filtered_data %>% mutate(X = factor(X))

my_colors <- c("#49B192", "#E64B35", "#4DBBD5", "#3C5488")

filtered_data$source <- factor(filtered_data$source, levels = unique(filtered_data$source))

p <- ggplot(filtered_data, aes(x = X, y = avg_auc, color = source, group = source)) +
  
  geom_line(size = 1) +
  geom_point(size = 1.5) +
  
  scale_color_manual(values = my_colors) +
  
  ylim(50, 100) +
  
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black"),
    panel.border = element_rect(colour = "black", fill = NA),
    
    axis.title = element_text(size = 20), 
    axis.text = element_text(size = 14), 
    legend.position = "right",
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 14), 
    plot.title = element_text(hjust = 0.5, size = 16),
    aspect.ratio = 0.5
  ) +
  
  labs(
    title = "OTUs vs AUC",
    x = "Number of OTUs",
    y = "%AUC mean",
    color = "Project"
  )

print(p)

#################
data <- read.table("../post12/03.importance/Virus",header = T,sep = "\t")

# 取前 30 行
data2 <- data[1:15,-2]

tax <- read.table("/share/data1/limin/FMT/obesity/Analysis/00.data/final_taxonomy.tsv", header = T,  sep = "\t")
data3 <- left_join(data2,tax ,by = c("Feature" = "name"))
data3 <- data3 %>%
  dplyr::select(species,Mean_Importance,Std_Importance)
names(data3)[1] <- "Feature"

data4 <- data3 %>%
  arrange(desc(Mean_Importance)) %>%
  mutate(Feature = factor(Feature, levels = rev(Feature)))

ggplot(data4, aes(x = Mean_Importance, y = Feature)) +
  geom_col(aes(fill = Mean_Importance), show.legend = FALSE) +
  labs(
    title = "Top Features: Random Forest Importance",
    x = "Mean Importance",
    y = "Feature"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 11),
    panel.grid.major = element_blank(), 
    panel.grid.minor = element_blank(), 
    axis.line = element_line(colour = "black"), 
    panel.border = element_rect(colour = "black", fill=NA, size=0.5), 
    axis.ticks = element_line(colour = "black"), 
    aspect.ratio = 2
  ) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.1))) 