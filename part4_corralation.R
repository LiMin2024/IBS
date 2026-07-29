source("zy_corr.R")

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

bac_dt <- read.table("bacteria_profile.txt", header = T,  sep = "\t")
vir_dt <- read.table("virus_profile.txt", header = T,  sep = "\t")

sample_map <- read.table("re_Sample.txt", header = T,  sep = "\t")
sample_map <- sample_map[sample_map$Group != "Donor",]

effect0 <- sample_map[sample_map$Type == "0 months-Effect",]
noeffect0 <- sample_map[sample_map$Type == "0-NO-Effect",]
effect6 <- sample_map[sample_map$Type == "6 months-Effect",]
noeffect6 <- sample_map[sample_map$Type == "6-NO-Effect",]
effect12 <- sample_map[sample_map$Type == "12 months-Effect",]
noeffect12 <- sample_map[sample_map$Type == "12-NO-Effect",]

result <- align_dt_sample(bac_dt,noeffect0,ID="Sample")
bac_dt <- result$dt
result <- align_dt_sample(vir_dt,noeffect0,ID="Sample")
vir_dt <- result$dt

feature1 <- read.table("time_inconsistent_bac.txt",header = T,sep = "\t")
feature2 <- read.table("time_inconsistent_vir.txt",header = T,sep = "\t")

################
bac_dt <- bac_dt[rownames(bac_dt) %in% feature1$feature, ]
vir_dt <- vir_dt[rownames(vir_dt) %in% feature2$feature, ]

#################病毒和细菌的相关性
vir_dt <- vir_dt[, colnames(bac_dt) ]

rcorr_result <- zy_corr(x=vir_dt, y=bac_dt, method="spearman", type="matrix")

cor_matrix <- rcorr_result$c   # 相关系数 ρ
p_matrix   <- rcorr_result$p

virus_cols <- rownames(vir_dt)
bac_cols  <- rownames(bac_dt)

virus_bac_cor <- cor_matrix[virus_cols, bac_cols]
virus_bac_p   <- p_matrix[virus_cols, bac_cols]

cor_long <- melt(virus_bac_cor, value.name = "rho", 
                 varnames = c("Virus", "Bacteria"))

pval_long <- melt(virus_bac_p, value.name = "p_value", 
                  varnames = c("Virus", "Bacteria"))

cor_pval <- merge(cor_long, pval_long, by = c("Virus", "Bacteria"))

cor_pval$q_value <- p.adjust(cor_pval$p_value, method = "fdr")

cor_pval$r.label  <- ifelse(cor_pval$rho > 0, "positive", "negative")
cor_pval$r.value  <- abs(cor_pval$rho)

threshold <- cor_pval %>%
  filter(q_value > 0 & q_value < 0.05 & r.value > 0.6) 

tax <- read.table("taxonomy.tsv", header = T,  sep = "\t")
result2 <- threshold
names(result2)[1:2] <- c("Virus","Bacteria")
result3 <- result2 %>%
  left_join(
    tax %>% rename(Virus = name, Virus_species = species),
    by = "Virus"
  ) %>%
  left_join(
    tax %>% rename(Bacteria = name, Bacteria_species = species),
    by = "Bacteria"
  )

#result_annotated <- result3[,c(14,21,3:7,12,16)]
result_annotated <- result3[,c(14,21,3:7,12,19)]
names(result_annotated)[1:2] <- c("Virus","Bacteria")
names(result_annotated)[8] <- c("Family")
#names(result_annotated)[9] <- c("Phylum")
names(result_annotated)[9] <- c("Family2")

result_annotated$name <- sub("^.+_", "", result_annotated$Bacteria)
result_annotated$Bacteria <- sub("_[^_]+$", "", result_annotated$Bacteria)
result_annotated$Virus <- sub("^.+_", "", result_annotated$Virus)

result_annotated <- result_annotated %>%
  mutate(Family = case_when(
    is.na(Family) ~ "Unknown",
    Family == "" ~ "Unknown",
    TRUE ~ Family
  ))
#write.csv(result_annotated, "noeffect0_edge_name.csv", quote = F, row.names = FALSE)

edge_table <- result_annotated %>%
  select(Virus, Bacteria, rho, p_value, q_value, r.label, r.value) %>%
  rename(
    correlation = rho,
    p_value = p_value,
    q_value = q_value,
    correlation_type = r.label,
    correlation_abs = r.value
  )

edge_table$interaction <- paste(edge_table$Virus, edge_table$Bacteria, sep = " - ")

edge_table <- edge_table %>%
  rename(
    source = Virus,
    target = Bacteria
  )

edge_table$source <- as.character(edge_table$source)
edge_table$target <- as.character(edge_table$target)
#write.csv(edge_table, "noeffect6_edge.csv", quote = F, row.names = FALSE)

viruses <- data.frame(
  name = result_annotated$Virus,
  feature = result_annotated$Virus,
  type = "virus",
  family = result_annotated$Family
  
)

bacteria <- data.frame(
  name = result_annotated$name,
  feature = result_annotated$Bacteria,
  type = "bacteria",
  family = result_annotated$Family2
)

node_table <- unique(rbind(viruses, bacteria))

virus_lifestyle <- read.table("/share/data1/limin/FMT/Virus/7.lifestyle/votu.lifestyle",header = T,sep = "\t")
virus_lifestyle$lifestyle <- ifelse(virus_lifestyle$Virulent > virus_lifestyle$Temperate, 
                                    "Virulent", "Temperate")

node_table2 <- left_join(node_table,virus_lifestyle[,c(1,4)], by = c("feature"="name"))
##########
feature3 <- rbind(feature1,feature2)
feature_bac <- read.table("/share/data1/limin/FMT/IBS/03.keystone/0.01_0.2/maaslin_bac/significant_results.tsv",header = T,sep = "\t")
feature_vir <- read.table("/share/data1/limin/FMT/IBS/03.keystone/0.01_0.2/maaslin_vir/significant_results.tsv",header = T,sep = "\t")
feature <- rbind(feature_bac,feature_vir)
feature <- feature %>%
  mutate(enriched = case_when(
    coef < 0 ~ "Donor",
    coef > 0 ~ "pre-FMT",
    TRUE ~ ""
  ))%>%
  select(feature,enriched)
feature <-  left_join(feature3,feature)
node_table3 <- left_join(node_table2,feature[,c(1,14)], by = c("name"="feature"))
node_table3$lable <- node_table3$feature
node_table3$lable[node_table3$type == "virus"] <- ""
#node_table3 <- node_table3[,-1]
#write.csv(node_table3, "noeffect0_node_name.csv", quote = F,row.names = FALSE)


################统计有相关性的细菌和病毒
library(circlize)
library(ComplexHeatmap)

edge1 <- read.table("effect0_edge_name.csv",header = T,sep = ",")
edge1$group <- paste(edge1$Virus, edge1$name, sep = "-")
edge1$sampletype <- "effect0"
edge2 <- read.table("effect6_edge_name.csv",header = T,sep = ",")
edge2$group <- paste(edge2$Virus, edge2$name, sep = "-")
edge2$sampletype <- "effect6"
edge3 <- read.table("effect12_edge_name.csv",header = T,sep = ",")
edge3$group <- paste(edge3$Virus, edge3$name, sep = "-")
edge3$sampletype <- "effect12"
edge4 <- read.table("noeffect0_edge_name.csv",header = T,sep = ",")
edge4$group <- paste(edge4$Virus, edge4$name, sep = "-")
edge4$sampletype <- "noeffect0"
edge5 <- read.table("noeffect6_edge_name.csv",header = T,sep = ",")
edge5$group <- paste(edge5$Virus, edge5$name, sep = "-")
edge5$sampletype <- "noeffect6"
edge6 <- read.table("noeffect12_edge_name.csv",header = T,sep = ",")
edge6$group <- paste(edge6$Virus, edge6$name, sep = "-")
edge6$sampletype <- "noeffect12"

Edge <- list(edge1[,11:12], edge2[,11:12], edge3[,11:12], edge4[,11:12], edge5[,11:12], edge6[,11:12]) %>%
  reduce(full_join, by = "group")
names(Edge) <- c("group","effect0","effect6","effect12","noeffect0","noeffect6","noeffect12")
#Edge <- Edge[!duplicated(Edge$group),]

common_0 <- inner_join(edge1, edge4, by = "group")
common_0$delta_rho <- common_0$rho.x - common_0$rho.y
only_in_edge1 <- anti_join(edge1, edge4, by = "group")
only_in_edge4 <- anti_join(edge4, edge1, by = "group")

common_6 <- inner_join(edge2, edge5, by = "group")
common_6$delta_rho <- common_6$rho.x - common_6$rho.y
only_in_edge2 <- anti_join(edge2, edge5, by = "group")
only_in_edge5 <- anti_join(edge5, edge2, by = "group")

common_12 <- inner_join(edge3, edge6, by = "group")
common_12$delta_rho <- common_12$rho.x - common_12$rho.y
only_in_edge3 <- anti_join(edge3, edge6, by = "group")
only_in_edge6 <- anti_join(edge6, edge3, by = "group")

common_all <- inner_join(common_0, common_6, by = "group")
common_all <- inner_join(common_all,common_12, by = "group")
common_all <- common_all[,c(11,24,47,70)]
names(common_all) <- c("group","0 month", "6 month", "12 month")
common_all2 <- left_join(common_all,common_0[,c(1:2,11)],by="group")
common_all2$group <- paste(common_all2$Virus.x, common_all2$Bacteria.x, sep = "-")
common_all2 <- common_all2[,-c(5:6)]
common_all2_filtered <- common_all2 %>%
  # 使用 separate() 按第一个 '-' 拆分
  separate(
    col = group,                    # 要拆分的列
    into = c("Virus", "Bacteria"),     # 拆成的两列名
    sep = "-",                      # 分隔符
    extra = "merge",                # 如果有多余的 '-'，合并到右边（species）
    fill = "right"                  # 如果某行缺少 '-'，用 NA 填充
  )
common_all2_filtered2 <- common_all2_filtered %>%
  filter(
    !grepl("[0-9]", Bacteria),            
    !grepl("unknown", Bacteria, ignore.case = TRUE),
    !grepl("sp\\.", Bacteria, ignore.case = TRUE) 
  )
common_all2_filtered$group <- paste(common_all2_filtered$Virus, common_all2_filtered$Bacteria, sep = "-")
common_all2_filtered3 <- common_all2_filtered[,-c(1:2)]

##################有效组和无效组单独存在
common_resp <- Reduce(intersect, list(only_in_edge1$group, only_in_edge2$group, only_in_edge3$group))
common_resp_table <- edge1 %>%
  filter(group %in% common_resp) %>%
  select(Virus, Bacteria, group) %>%
  distinct()       
common_resp_full <- common_resp_table %>%
  left_join(select(edge1,Virus,Bacteria, group, '0 month' = rho), by = "group") %>%
  left_join(select(edge2,Virus,Bacteria, group, '6 month' = rho), by = "group") %>%
  left_join(select(edge3,Virus,Bacteria, group, '12 month' = rho), by = "group")
common_resp_full <- common_resp_full[,c(1:3,6,9,12)]
names(common_resp_full) <- c("Virus","Bacteria","group","0 month", "6 month", "12 month")
common_resp_full$group <- paste(common_resp_full$Virus, common_resp_full$Bacteria, sep = "-")
common_resp_full <- common_resp_full[,-c(1:2)]

common_nonresp <- Reduce(intersect, list(only_in_edge4$group, only_in_edge5$group, only_in_edge6$group))
common_nonresp_table <- edge4 %>%
  filter(group %in% common_nonresp) %>%
  select(Virus, Bacteria, group) %>%
  distinct()       
common_nonresp_full <- common_nonresp_table %>%
  left_join(select(edge4, Virus,Bacteria,group, '0 month' = rho), by = "group") %>%
  left_join(select(edge5, Virus,Bacteria, group, '6 month' = rho), by = "group") %>%
  left_join(select(edge6,  Virus,Bacteria,group, '12 month' = rho), by = "group")
common_nonresp_full <- common_nonresp_full[,c(1:3,6,9,12)]
names(common_nonresp_full) <- c("Virus","Bacteria","group","0 month", "6 month", "12 month")
common_nonresp_full$group <- paste(common_nonresp_full$Virus, common_nonresp_full$Bacteria, sep = "-")
common_nonresp_full <- common_nonresp_full[,-c(1:2)]

df_plot_scaled <- common_nonresp_full %>%
  pivot_longer(
    cols = c("0 month", "6 month", "12 month"),
    names_to = "time",
    values_to = "rho"
  ) %>%
  group_by(group) %>%
  mutate(rho_scaled = scale(rho)[,1]) %>% 
  ungroup() %>%
  mutate(time = factor(time, levels = c("0 month", "6 month", "12 month")))

df_for_order <- common_nonresp_full %>%
  mutate(
    delta_0_to_12 = `12 month` - `0 month`,
    group_unique = make.unique(as.character(group), sep = ".")
  ) %>%
  select(group_unique, delta_0_to_12) %>%
  arrange(delta_0_to_12) %>%
  pull(group_unique)

df_plot_ordered <- df_plot_scaled %>%
  mutate(group = factor(group, levels = df_for_order))

ggplot(df_plot_ordered, aes(x = time, y = group, fill = rho_scaled)) +
  geom_tile(color = "white", linewidth = 0.1) +
  scale_fill_gradient2(
    low = "#0077B5", mid = "white", high = "#e31a1c",
    midpoint = 0, name = expression(italic("Row-scaled")~rho)
  ) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.title = element_blank(),
    axis.text.y = element_text(size = 16),
    axis.text.x = element_text(size = 16),
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, size = 12, face = "bold")
  ) +
  labs(title = "Bacterial–Viral Correlations Ordered by 0→12m Trend (NonResponders)")

############在有效组和无效组都存在的
data_0 <- common_0[,c(1,2,24)]
names(data_0) <- c("Virus","Bacteria","delta_rho")
data_0_filtered <- data_0 %>%
  filter(
    !grepl("[0-9]", Bacteria),            
    !grepl("unknown", Bacteria, ignore.case = TRUE),
    !grepl("sp\\.", Bacteria, ignore.case = TRUE) 
  )

data_0_filtered2 <- merge(data_0_filtered,node,by.x="Virus",by.y="feature")

data_6 <- common_6[,c(1,2,24)]
names(data_6) <- c("Virus","Bacteria","delta_rho")
data_6_filtered <- data_6 %>%
  filter(
    !grepl("[0-9]", Bacteria),            
    !grepl("unknown", Bacteria, ignore.case = TRUE),
    !grepl("sp\\.", Bacteria, ignore.case = TRUE) 
  )
data_6_filtered2 <- merge(data_6_filtered,node,by.x="Virus",by.y="feature")

data_12 <- common_12[,c(1,2,24)]
names(data_12) <- c("Virus","Bacteria","delta_rho")
data_12_filtered <- data_12 %>%
  filter(
    !grepl("[0-9]", Bacteria),            
    !grepl("unknown", Bacteria, ignore.case = TRUE),
    !grepl("sp\\.", Bacteria, ignore.case = TRUE) 
  )
data_12_filtered2 <- merge(data_12_filtered,node,by.x="Virus",by.y="feature")

ggplot(data_12_filtered, aes(x = Virus, y = Bacteria, fill = delta_rho)) +
  geom_tile(color = "white", linewidth = 0.1) +
  scale_fill_gradient2(
    low = "#0077B5",
    mid = "white",
    high = "#e31a1c",
    midpoint = 0,
    name = expression(Delta~rho)
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 16),
  ) +
  labs(
    x = "Virus",
    y = "Bacteria",
    title = "Δρ (Effective − Ineffective) at 12 Months"
  )