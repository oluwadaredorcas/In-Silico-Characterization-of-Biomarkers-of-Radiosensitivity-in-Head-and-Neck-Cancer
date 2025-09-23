library(ggVennDiagram)
#sig at 0.05
gene_list_intersect1 <- list(
  GSE116162_0.05 = gene_df$ID,
  GSE173161_0.05 = gene_df_oct4$Gene
  )


ggVennDiagram(gene_list_intersect1, label_alpha = 0, label = "count") +
  ggplot2::scale_fill_gradient(low = "white", high = "red")

# Step 3: Make sure both vectors are characters with no white space
gene_list_intersect1 <- lapply(gene_list_intersect1, function(x) trimws(as.character(x)))

# Step 4: Find common gene IDs
common_genes <- Reduce(intersect, gene_list_intersect1)
gene
# Step 5: Check length
cat("Number of common genes:", length(common_genes), "\n")
print(common_genes)
common_genes <- as.character(common_genes)
# Step 6: Clean the Gene column in gene_df_oct4_0.01
gene_df_oct4_0.01$Gene <- trimws(as.character(gene_df_oct4_0.01$Gene))

# Step 7: Filter data frame
common_genes_df_1 <- gene_df_oct4_0.01 %>%
  filter(Gene %in% common_genes)

# Step 8: View result
cat("Number of matched rows in gene_df_oct4_0.01:", nrow(common_genes_df_1), "\n")
print(common_genes_df_1)


write.csv(gene_df_oct4, file ="Gene table")








# 0.01 sig
  gene_list_intersect2 <- list(
    GSE116162_0.01 = gene_df0.01$ID,
    GSE173161_0.01 = gene_df_oct4_0.01$Gene
  )
  

  ggVennDiagram(gene_list_intersect2, label_alpha = 0, label = "count") +
    ggplot2::scale_fill_gradient(low = "white", high = "red")
  
  common_genes2 <- Reduce(intersect, gene_list_intersect2)
  
  # View result
  print(common_genes2)
  
  
  common_genes_df_2 <- gene_df_oct4_0.01 %>% 
    filter(Gene %in% c("26281", "50620"))
  
 common_genes_df_2
  #0.001 sig 
  gene_list_intersect3 <- list(
    GSE116162_0.001 = gene_df0.001$ID,
    GSE173161_0.001 = gene_df_oct4_0.001$Gene
  )
  
  
  ggVennDiagram(gene_list_intersect3, label_alpha = 0, label = "count") +
    ggplot2::scale_fill_gradient(low = "white", high = "red")
  
  #Heat map of 22 identified genes
  GSE116162_heatmap <- gene_df %>% 
    filter(GENE_SYMBOL %in% c("FRZB", "OR4F29", "POM121L4P", "CERS1", "SPDYE8P", "lnc-PKLR-2", "lnc-BBOX1-1","MAGEA2B", "lnc-CSRP1-1", "CCDC160", "EPHA8", "GUCY1B2", "KCTD14", "EDN2","SYTL5", "HAPLN4", "LOC283112", "CDRT1",
                              "BCL11B", "PCDH1", "INSC"))
GSE173161_heatmap <- gene_df_oct4   %>% 
  filter(GENE_SYMBOL %in% c("FRZB", "OR4F29", "POM121L4P", "CERS1", "SPDYE8P", "lnc-PKLR-2", "lnc-BBOX1-1","MAGEA2B", "lnc-CSRP1-1", "CCDC160", "EPHA8", "GUCY1B2", "KCTD14", "EDN2","SYTL5", "HAPLN4", "LOC283112", "CDRT1",
                            "BCL11B", "PCDH1", "INSC"))

library(dplyr)
library(pheatmap)

# Step 1: Select genes of interest
genes_of_interest <- c("FRZB", "OR4F29", "POM121L4P", "CERS1", "SPDYE8P", "lnc-PKLR-2", "lnc-BBOX1-1",
                       "MAGEA2B", "lnc-CSRP1-1", "CCDC160", "EPHA8", "GUCY1B2", "KCTD14", "EDN2",
                       "SYTL5", "HAPLN4", "LOC283112", "CDRT1", "BCL11B", "PCDH1", "INSC")

# Step 2: Filter both datasets for genes of interest
GSE116162_heatmap <- gene_df %>%
  filter(GENE_SYMBOL %in% genes_of_interest) %>%
  select(GENE_SYMBOL, logFC) %>%
  rename(GSE116162 = logFC)

GSE173161_heatmap <- gene_df_oct4 %>%
  filter(GENE_SYMBOL %in% genes_of_interest) %>%
  select(GENE_SYMBOL, logFC) %>%
  rename(GSE173161 = logFC)

# Step 3: Merge the two datasets by gene
heatmap_data <- full_join(GSE116162_heatmap, GSE173161_heatmap, by = "GENE_SYMBOL")


heatmap_data_unique <- heatmap_data[!duplicated(heatmap_data$GENE_SYMBOL), ]


rownames(heatmap_data_unique) <- heatmap_data_unique$GENE_SYMBOL


heatmap_matrix <- as.matrix(heatmap_data_unique[, -1])

heatmap_matrix <- apply(heatmap_matrix, 2, as.numeric)
rownames(heatmap_matrix) <- heatmap_data_unique$GENE_SYMBOL

pheatmap(heatmap_matrix,
         cluster_rows = TRUE,
         cluster_cols = FALSE,
         color = colorRampPalette(c("blue", "white", "red"))(50),
         main = "Log2 Fold Change of Radiosensitivity Genes",
         display_numbers = TRUE,
         fontsize_row = 10,
         fontsize_col = 10,
         na_col = "grey")

