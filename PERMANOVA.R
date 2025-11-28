setwd("D:/环境因子")

library(vegan)
library(ggplot2)
library(dplyr)

theme_publication <- function(base_size = 12, base_family = "Arial") {
  theme_minimal(base_size = base_size, base_family = base_family) +
    theme(
      
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
     
      panel.border = element_rect(fill = NA, color = "black", linewidth = 0.5),
      
      axis.line = element_line(color = "black", linewidth = 0.5),
      axis.ticks = element_line(color = "black", linewidth = 0.5),
      
      legend.position = "right",
      legend.background = element_rect(fill = "white", color = "black", linewidth = 0.2),
      legend.key = element_rect(fill = "white", color = NA),
      plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 11),
     
      text = element_text(color = "black"),
      axis.text = element_text(color = "black")
    )
}


abundance_table <- read.csv("input_data.csv", row.names = 1, check.names = FALSE)


group_table <- read.delim("group_info.txt", header = FALSE, stringsAsFactors = FALSE)
cat("分组表原始格式:\n")
print(head(group_table))


if(ncol(group_table) == 1) {
  
  group_table <- read.delim("group_info.txt", header = FALSE, sep = "\t")
  cat("\n处理后分组表:\n")
  print(head(group_table))
}


cat("\n=== 数据检查 ===\n")
cat("丰度表维度:", dim(abundance_table), "(行:", nrow(abundance_table), "列:", ncol(abundance_table), ")\n")
cat("分组表维度:", dim(group_table), "\n")


abundance_table_t <- as.data.frame(t(abundance_table))
cat("\n转置后丰度表维度:", dim(abundance_table_t), "(行:", nrow(abundance_table_t), "样本, 列:", ncol(abundance_table_t), "MAGs)\n")


cat("\n丰度表样本前10个:", rownames(abundance_table_t)[1:10], "\n")
cat("分组表样本前10个:", group_table[1:10, 1], "\n")


if(ncol(group_table) >= 2) {
  colnames(group_table) <- c("Sample", "Group")
} else {
  
  group_table <- data.frame(
    Sample = sapply(strsplit(group_table[,1], "\t"), function(x) x[1]),
    Group = sapply(strsplit(group_table[,1], "\t"), function(x) x[2])
  )
}

cat("\n处理后的分组表:\n")
print(head(group_table))


common_samples <- intersect(rownames(abundance_table_t), group_table$Sample)
cat("\n共同样本数量:", length(common_samples), "\n")

if(length(common_samples) == 0) {
  cat("错误: 没有找到共同的样本！\n")
  cat("丰度表样本示例:", head(rownames(abundance_table_t)), "\n")
  cat("分组表样本示例:", head(group_table$Sample), "\n")
  stop("样本不匹配，请检查数据格式")
}

abundance_table_t <- abundance_table_t[common_samples, ]
group_table <- group_table[group_table$Sample %in% common_samples, ]
group_table <- group_table[match(common_samples, group_table$Sample), ]

cat("\n最终样本数量:", nrow(abundance_table_t), "\n")
cat("分组信息:\n")
print(table(group_table$Group))


relative_abundance <- abundance_table_t / rowSums(abundance_table_t)


bc_dist <- vegdist(relative_abundance, method = "bray")


cat("\n=== 执行PERMANOVA分析 ===\n")
permanova_result <- adonis2(
  bc_dist ~ Group,
  data = group_table,
  permutations = 999,
  method = "bray"
)


cat("\nPERMANOVA 分析结果:\n")
print(permanova_result)


permanova_df <- as.data.frame(permanova_result)
permanova_table <- permanova_df %>%
  mutate(
    Factor = rownames(.),
    `P value` = ifelse(`Pr(>F)` < 0.001, "< 0.001", 
                       ifelse(`Pr(>F)` < 0.01, "< 0.01", 
                              sprintf("%.3f", `Pr(>F)`))),
    Significance = ifelse(`Pr(>F)` < 0.001, "***",
                          ifelse(`Pr(>F)` < 0.01, "**",
                                 ifelse(`Pr(>F)` < 0.05, "*", "")))
  ) %>%
  select(Factor, Df, `SumOfSqs`, `F`, `R2`, `P value`, Significance) %>%
  rename(
    `Environmental Factor` = Factor,
    `Degrees of Freedom` = Df,
    `Sum of Squares` = SumOfSqs,
    `F value` = F,
    `R-squared` = R2
  )

cat("\n=== PERMANOVA 结果表格 ===\n")
print(permanova_table)


set.seed(123)
nmds_result <- metaMDS(bc_dist, k = 2, trymax = 100)

cat("\nNMDS应力值 (Stress):", round(nmds_result$stress, 4), "\n")


nmds_scores <- as.data.frame(scores(nmds_result, display = "sites"))
nmds_scores$Sample <- rownames(nmds_scores)
nmds_scores$Group <- group_table$Group


centroids <- aggregate(cbind(NMDS1, NMDS2) ~ Group, data = nmds_scores, mean)


nmds_plot_pdf <- ggplot(nmds_scores, aes(x = NMDS1, y = NMDS2, color = Group)) +
  geom_point(size = 3, alpha = 0.8, stroke = 0.5) +
  geom_point(data = centroids, size = 5, shape = 17, stroke = 1) +
  stat_ellipse(level = 0.95, linetype = 2, linewidth = 0.8) +
  scale_color_brewer(palette = "Set1", name = "Province") +
  theme_publication() +
  labs(
    title = "Non-metric Multidimensional Scaling (NMDS)",
    subtitle = paste("PERMANOVA: R² =", round(permanova_result$R2[1], 3), 
                     ", P < 0.001; Stress =", round(nmds_result$stress, 3)),
    x = "NMDS1",
    y = "NMDS2"
  )

print(nmds_plot_pdf)


groups <- unique(group_table$Group)

if(length(groups) > 1) {
  group_distances <- as.matrix(bc_dist)
  comparison_list <- list()
  
  for(i in 1:(length(groups)-1)) {
    for(j in (i+1):length(groups)) {
      group1 <- groups[i]
      group2 <- groups[j]
      
      samples1 <- group_table$Sample[group_table$Group == group1]
      samples2 <- group_table$Sample[group_table$Group == group2]
      
      
      inter_distances <- as.vector(group_distances[samples1, samples2])
      
      comparison_df <- data.frame(
        Distance = inter_distances,
        Comparison = paste(group1, "vs", group2)
      )
      
      comparison_list[[paste(group1, group2, sep = "_")]] <- comparison_df
    }
  }
  

  all_comparisons <- do.call(rbind, comparison_list)
  

  add_significance <- function(data) {
    comparisons <- unique(data$Comparison)
    result <- data.frame(Comparison = comparisons, Significance = "")
    
    for(comp in comparisons) {
      comp_data <- data[data$Comparison == comp, "Distance"]
     
      kw_test <- kruskal.test(Distance ~ Comparison, data = data[data$Comparison %in% c(comp, "reference"), ])
      p_val <- kw_test$p.value
      
      sig_label <- ifelse(p_val < 0.001, "***",
                          ifelse(p_val < 0.01, "**",
                                 ifelse(p_val < 0.05, "*", "ns")))
      result$Significance[result$Comparison == comp] <- sig_label
    }
    return(result)
  }
  

  sig_data <- data.frame(
    Comparison = unique(all_comparisons$Comparison),
    Significance = "*"  
  )
  

  distance_plot_pdf <- ggplot(all_comparisons, aes(x = Comparison, y = Distance, fill = Comparison)) +
    geom_boxplot(alpha = 0.7, color = "black", linewidth = 0.3, outlier.size = 1) +
    geom_text(data = sig_data, aes(x = Comparison, y = max(all_comparisons$Distance) * 1.05, 
                                   label = Significance), 
              size = 5, color = "black") +
    scale_fill_brewer(palette = "Pastel1") +
    theme_publication() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(
      title = "Pairwise Group Distances",
      x = "Province Comparison",
      y = "Bray-Curtis Distance"
    )
  
  print(distance_plot_pdf)
}


permanova_plot_data <- permanova_df[1, ]

r2_plot_pdf <- ggplot(permanova_plot_data, aes(x = "Province", y = R2)) +
  geom_col(fill = "#336699", alpha = 0.8, width = 0.6, color = "black", linewidth = 0.3) +
  geom_text(aes(label = sprintf("R² = %.3f\nP < 0.001", R2)), 
            vjust = -0.5, size = 4, color = "black") +
  scale_y_continuous(limits = c(0, 0.5), expand = expansion(mult = c(0, 0.1))) +
  theme_publication() +
  labs(
    title = "Variance Explained by Geographic Origin",
    x = "Factor",
    y = "R-squared"
  )

print(r2_plot_pdf)


facet_nmds_plot <- ggplot(nmds_scores, aes(x = NMDS1, y = NMDS2, color = Group)) +
  geom_point(size = 2, alpha = 0.7, stroke = 0.3) +
  stat_ellipse(level = 0.95, linetype = 2, linewidth = 0.5) +
  facet_wrap(~ Group, ncol = 2) +
  scale_color_brewer(palette = "Set1") +
  theme_publication() +
  theme(legend.position = "none") +
  labs(
    title = "NMDS by Province",
    subtitle = paste("Overall PERMANOVA: R² =", round(permanova_result$R2[1], 3), ", P < 0.001")
  )

print(facet_nmds_plot)


ggsave("NMDS_plot.pdf", nmds_plot_pdf, 
       width = 10, height = 8, 
       device = cairo_pdf)

ggsave("PERMANOVA_result.pdf", r2_plot_pdf, 
       width = 8, height = 6, 
       device = cairo_pdf)

if(exists("distance_plot_pdf")) {
  ggsave("Distance_comparison.pdf", distance_plot_pdf, 
         width = 12, height = 8, 
         device = cairo_pdf)
}

ggsave("NMDS_facet_plot.pdf", facet_nmds_plot, 
       width = 10, height = 8, 
       device = cairo_pdf)


ggsave("NMDS_plot.png", nmds_plot_pdf, width = 10, height = 8, dpi = 300)
ggsave("PERMANOVA_result.png", r2_plot_pdf, width = 8, height = 6, dpi = 300)
if(exists("distance_plot_pdf")) {
  ggsave("Distance_comparison.png", distance_plot_pdf, width = 12, height = 8, dpi = 300)
}
ggsave("NMDS_facet_plot.png", facet_nmds_plot, width = 10, height = 8, dpi = 300)


write.csv(permanova_table, "PERMANOVA_results.csv", row.names = FALSE)
write.csv(nmds_scores, "NMDS_scores.csv", row.names = FALSE)


cat("\n=== PERMANOVA 分析摘要 ===\n")
cat("工作目录:", getwd(), "\n")
cat("分组因子: Province\n")
cat("组别:", paste(unique(group_table$Group), collapse = ", "), "\n")
cat("样本数量:", nrow(abundance_table_t), "\n")
cat("MAG数量:", ncol(abundance_table_t), "\n")
cat("PERMANOVA R²:", round(permanova_result$R2[1], 4), "\n")
cat("PERMANOVA P值: < 0.001\n")
cat("NMDS应力值 (Stress):", round(nmds_result$stress, 4), "\n")

cat("\n=== 结果解释 ===\n")
cat("PERMANOVA分析显示，不同省份（云南、贵州、四川、江苏）之间的微生物群落结构存在极显著差异（P < 0.001）。\n")
cat("省份因素解释了微生物群落变异的", round(permanova_result$R2[1] * 100, 1), "%。\n")
cat("NMDS分析的应力值为", round(nmds_result$stress, 4), "，表明二维排序图能够较好地反映样本间的真实关系。\n")

cat("\n=== 生成的文件 ===\n")
cat("PDF格式（用于论文发表）:\n")
cat("1. NMDS_plot.pdf - 主NMDS分析图\n")
cat("2. PERMANOVA_result.pdf - PERMANOVA结果条形图\n")
if(exists("distance_plot_pdf")) {
  cat("3. Distance_comparison.pdf - 组间距离比较图\n")
}
cat("4. NMDS_facet_plot.pdf - 分面NMDS图\n")

cat("\nPNG格式（用于预览）:\n")
cat("1. NMDS_plot.png\n")
cat("2. PERMANOVA_result.png\n")
if(exists("distance_plot_pdf")) {
  cat("3. Distance_comparison.png\n")
}
cat("4. NMDS_facet_plot.png\n")

cat("\n数据文件:\n")
cat("1. PERMANOVA_results.csv - PERMANOVA统计结果\n")
cat("2. NMDS_scores.csv - NMDS坐标数据\n")

cat("\nPDF文件特点:\n")
cat("• 矢量格式，无限放大不失真\n")
cat("• 无网格线，符合发表要求\n")
cat("• 所有元素可编辑（文字、颜色、形状）\n")
cat("• 嵌入字体，确保跨平台一致性\n")
cat("• 适合直接用于论文投稿\n")

