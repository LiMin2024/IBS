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

dt <- read.table("virus_profile.txt", header = T,  sep = "\t")#bacteria_profile.txt
sample_map = read.table("re_Sample.txt", header = T,  sep = "\t")
sample_map <- sample_map[sample_map$Group != "post-FMT",]

result <- align_dt_sample(dt,sample_map,ID="Sample")
aligned_dt <- result$dt
aligned_sample <- result$sample_map

dt2 <- aligned_dt %>%
  rownames_to_column(var = "name")

################
dt_long <- dt2 %>%
  pivot_longer(cols = -name, names_to = "Sample", values_to = "Abundance")

dt_grouped <- dt_long %>%
  left_join(sample_map, by = "Sample")

##############先过滤丰度再过滤流行率
mean_abundance <- dt_grouped %>%
  group_by(name, Group) %>%
  summarise(MeanAbundance = mean(Abundance, na.rm = TRUE)) %>%
  ungroup()

mean_abundance_wide <- mean_abundance %>%
  pivot_wider(names_from = Group, values_from = MeanAbundance) %>%
  replace(is.na(.), 0)  # 缺失值补零（如果某 fungi 在某组中无样本）
#write.table(mean_abundance_wide,file = "vir_0.01_0.2_abun.txt", sep = "\t", row.names = F, quote = FALSE)

filtered_names1 <- mean_abundance_wide %>%
  filter(Donor > 0.01 | `pre-FMT` > 0.01) %>%
  pull(name)

prevalence <- dt_grouped %>%
  group_by(name, Group) %>%
  summarise(
    total_samples = n(),
    present_samples = sum(Abundance > 0, na.rm = TRUE),
    .groups = 'drop'
  ) %>%
  pivot_wider(
    names_from = Group,
    values_from = c(total_samples, present_samples),
    names_sep = "_"
  ) %>%
  mutate(
    Donor_prevalence = present_samples_Donor / total_samples_Donor,
    preFMT_prevalence = `present_samples_pre-FMT` / `total_samples_pre-FMT`
  )

tax <- read.table("taxonomy.tsv", header = T,  sep = "\t")

prevalence_dt <- merge(prevalence,tax,by="name")

prevalence_dt2 <- prevalence_dt %>%
  filter(Donor_prevalence > 0.2 | `preFMT_prevalence` > 0.2)

filtered_names2 <- prevalence_dt2$name

filtered_names <- intersect(filtered_names1, filtered_names2)

dt_filtered <- dt2 %>%
  filter(name %in% filtered_names)

dt_filtered <- column_to_rownames(dt_filtered,var="name")
result <- align_dt_sample(dt_filtered,sample_map,ID="Sample")
aligned_dt <- result$dt
aligned_sample <- result$sample_map

##########
intersect_id = intersect(colnames(aligned_dt), sample_map$Sample)
sampf = unique(subset(sample_map, Sample %in% intersect_id, c("Group","Sample")))
rownames(sampf) = sampf$Sample
dtf = t(aligned_dt[,sampf$Sample])
dtf <- as.data.frame(dtf)
rownames(dtf) = rownames(sampf)

library(Maaslin2)
output_dir <- "maaslin_vir"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# 运行 MaAsLin2，Day 为固定效应，PRJ 作为协变量
fit_data <- Maaslin2(
  input_data = dtf,
  input_metadata = sampf,
  output = output_dir,
  min_prevalence = 0,
  normalization = "NONE",
  fixed_effects = c("Group"),       
  random_effects = c(),           
  reference = c("Group,Donor"), 
  plot_heatmap = FALSE,
  plot_scatter = FALSE
)

##############biomarker filter -by timepoint
bac_dt <- read.table("bacteria_profile.txt", header = T,  sep = "\t")
vir_dt <- read.table("virus_profile.txt", header = T,  sep = "\t")

feature1 <- read.table("maaslin_bac/all_results.tsv",header = T,sep = "\t")
feature1 <- feature1[feature1$qval < 0.05,]

feature2 <- read.table("maaslin_vir/all_results.tsv",header = T,sep = "\t")
feature2 <- feature2[feature2$qval < 0.05,]

bac_dt <- bac_dt[rownames(bac_dt) %in% feature1$feature, ]
vir_dt <- vir_dt[rownames(vir_dt) %in% feature2$feature, ]

sample_map <- read.table("re_Sample.txt", header = T,  sep = "\t")

result <- align_dt_sample(vir_dt,sample_map,ID="Sample")
aligned_dt <- result$dt
aligned_sample <- result$sample_map

intersect_id = intersect(colnames(aligned_dt), sample_map$Sample)
sampf = unique(subset(sample_map, Sample %in% intersect_id, c("Type","Sample")))
rownames(sampf) = sampf$Sample
dtf = t(aligned_dt[,sampf$Sample])
dtf <- as.data.frame(dtf)
rownames(dtf) = rownames(sampf)

library(Maaslin2)
output_dir <- "vir"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

fit_data <- Maaslin2(
  input_data = dtf,
  input_metadata = sampf,
  output = output_dir,
  min_prevalence = 0,
  normalization = "NONE",
  fixed_effects = c("Type"),       
  random_effects = c(),           
  reference = c("Type,Donor"), 
  plot_heatmap = FALSE,
  plot_scatter = FALSE
)

###########
feature <- fit_data
result_wide <- feature %>%
  filter(value %in% c("0 months-Effect", "6 months-Effect", "12 months-Effect",
                      "0-NO-Effect", "6-NO-Effect", "12-NO-Effect")) %>%
  select(feature, value, coef, qval) %>%
  pivot_wider(
    names_from = value,
    values_from = c(coef, qval),
    names_sep = "_"
  ) %>%
  arrange(feature)

value_order <- c("0 months-Effect", "6 months-Effect", "12 months-Effect",
                 "0-NO-Effect", "6-NO-Effect", "12-NO-Effect")
select_order <- c(
  "feature",
  paste0("coef_", value_order),
  paste0("qval_", value_order)
)
result_wide <- result_wide %>% 
  select(all_of(select_order))

################
get_trend <- function(c0, c6, c12) {
  v1 <- ifelse(c0 > 0, 1, -1)
  v2 <- ifelse(c6 > c0, 1, -1)
  v3 <- ifelse(c12 > c6, 1, -1)
  return(c(v1, v2, v3))
}

result <- result_wide %>%
  rowwise() %>%
  mutate(
    Effect_vec = list(get_trend(`coef_0 months-Effect`, 
                                `coef_6 months-Effect`, 
                                `coef_12 months-Effect`)),
    NO_vec = list(get_trend(`coef_0-NO-Effect`, 
                            `coef_6-NO-Effect`, 
                            `coef_12-NO-Effect`)),
    is_consistent = identical(Effect_vec, NO_vec)
  ) %>%
  ungroup()

consistent_rows <- result[result$is_consistent, ]
inconsistent_rows <- result[!result$is_consistent, ]
inconsistent_rows <- inconsistent_rows[, !(names(inconsistent_rows) %in% c("Effect_vec", "NO_vec", "is_consistent"))]
#write.table(inconsistent_rows,file = "time_inconsistent_vir.txt", sep = "\t", row.names = T, quote = FALSE)
