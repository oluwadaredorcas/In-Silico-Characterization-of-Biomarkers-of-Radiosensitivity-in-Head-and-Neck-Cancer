library(tidyverse)

#Data significant at 0.05

GSE173161_0.05_data <- read_tsv("GSE173161.table at 0.05.tsv")
colnames(GSE173161_0.05_data)
GSE173161_0.05 <- GSE173161_0.05_data %>% 
  filter(P.Value < 0.05, logFC >1 | logFC < -1)


GSE173161_0.05 <- na.omit(GSE173161_0.05)

#Gene dataset containing only symbols from both cell lines
genes0ct4_0.05 <- unique(GSE173161_0.05$GENE_SYMBOL)


#Find significantly up regulated genes

GSE173161_0.05up <- GSE173161_0.05 %>% 
  filter(logFC >1)
GSE173161_0.05up <- GSE173161_0.05up[order(-GSE173161_0.05up$logFC), ]

genes0ct4_0.05up <- unique(GSE173161_0.05up$GENE_SYMBOL)


#Find significantly down regulated genes


GSE173161_0.05down <- GSE173161_0.05 %>% 
  filter(logFC < -1)
GSE173161_0.05down <- GSE173161_0.05down[order(GSE173161_0.05down$logFC), ]


genes0ct4_0.05down <- unique(GSE173161_0.05down$GENE_SYMBOL)




up_genes_oct4 <- GSE173161_0.05up
down_genes_oct4 <- GSE173161_0.05down

# make a bar chart that summarizes the dataset
up_genes_oct4$Status <- "Upregulated"
down_genes_oct4$Status <- "Downregulated"


colnames(up_genes_oct4)
colnames(down_genes_oct4)

# check colnames before binding
colnames(up_genes_oct4)[1] <- "Gene"
colnames(down_genes_oct4)[1] <- "Gene"


gene_df_oct4 <- rbind(up_genes_oct4, down_genes_oct4)


# volcano plot data 


ggplot(gene_df_oct4, aes(x = Status, fill = Status)) +
  geom_bar() +
  theme_minimal() +
  labs(title = "Gene Regulation Counts", y = "Gene Count") +
  scale_fill_manual(values = c("Upregulated" = "red", "Downregulated" = "blue"))

#make a volcano plot

volcano_data_oct4 <- GSE173161_0.05_data %>%
  mutate(
    logFC = logFC,
    P.Value = P.Value,
    significance = case_when(
      logFC > 1 & P.Value < 0.05 ~ "Upregulated",
      logFC < -1 & P.Value < 0.05 ~ "Downregulated",
      TRUE ~ "Not Significant"
    )
  )

# Volcano plot
ggplot(volcano_data_oct4, aes(x = logFC, y = P.Value)) +
  geom_point(aes(color = significance), alpha = 0.8, size = 2) +
  scale_color_manual(values = c("Upregulated" = "red", "Downregulated" = "blue", "Not Significant" = "gray")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black") +
  geom_hline(yintercept = 1.3, linetype = "dashed", color = "black") +
  labs(
    title = "Volcano Plot of Differential Expression",
    x = "log2(Fold Change)",
    y = "P. value",
    color = "Regulation"
  ) +
  theme_minimal()



# significance at 0.01

GSE173161_0.01_data <- read_tsv("GSE173161.table at 0.01.tsv")
colnames(GSE173161_0.01_data)
GSE173161_0.01 <- GSE173161_0.01_data %>% 
  filter(P.Value < 0.01, logFC >1 | logFC < -1)


GSE173161_0.01 <- na.omit(GSE173161_0.01)

#Gene dataset containing only symbols from both cell lines
genes0ct4_0.01 <- unique(GSE173161_0.01$GENE_SYMBOL)


#Find significantly up regulated genes

GSE173161_0.01up <- GSE173161_0.01 %>% 
  filter(logFC >1)
GSE173161_0.01up <- GSE173161_0.01up[order(-GSE173161_0.01up$logFC), ]

genes0ct4_0.01up <- unique(GSE173161_0.01up$GENE_SYMBOL)


#Find significantly down regulated genes


GSE173161_0.01down <- GSE173161_0.01 %>% 
  filter(logFC < -1)
GSE173161_0.01down <- GSE173161_0.01down[order(GSE173161_0.01down$logFC), ]


genes0ct4_0.01down <- unique(GSE173161_0.01down$GENE_SYMBOL)




up_genes_oct4_0.01 <- GSE173161_0.01up
down_genes_oct4_0.01 <- GSE173161_0.01down

# make a bar chart that summarizes the dataset
up_genes_oct4_0.01$Status <- "Upregulated"
down_genes_oct4_0.01$Status <- "Downregulated"

# check colnames before binding
colnames(up_genes_oct4_0.01)
colnames(down_genes_oct4_0.01)


colnames(up_genes_oct4_0.01)[1] <- "Gene"
colnames(down_genes_oct4_0.01)[1] <- "Gene"


gene_df_oct4_0.01 <- rbind(up_genes_oct4_0.01, down_genes_oct4_0.01)


# volcano plot data 


ggplot(gene_df_oct4_0.01, aes(x = Status, fill = Status)) +
  geom_bar() +
  theme_minimal() +
  labs(title = "Gene Regulation Counts", y = "Gene Count") +
  scale_fill_manual(values = c("Upregulated" = "red", "Downregulated" = "blue"))

#make a volcano plot

volcano_data_oct4_0.01 <- GSE173161_0.01_data %>%
  mutate(
    logFC = logFC,
    P.Value = P.Value,
    significance = case_when(
      logFC > 1 & P.Value < 0.01 ~ "Upregulated",
      logFC < -1 & P.Value < 0.01 ~ "Downregulated",
      TRUE ~ "Not Significant"
    )
  )

# Volcano plot
ggplot(volcano_data_oct4_0.01, aes(x = logFC, y = P.Value)) +
  geom_point(aes(color = significance), alpha = 0.8, size = 2) +
  scale_color_manual(values = c("Upregulated" = "red", "Downregulated" = "blue", "Not Significant" = "gray")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black") +
  geom_hline(yintercept = 1.3, linetype = "dashed", color = "black") +
  labs(
    title = "Volcano Plot of Differential Expression",
    x = "log2(Fold Change)",
    y = "P. value",
    color = "Regulation"
  ) +
  theme_minimal()


# significance at 0.001
GSE173161_0.001_data <- read_tsv("GSE173161.table at 0.001.tsv")
colnames(GSE173161_0.001_data)
GSE173161_0.001 <- GSE173161_0.001_data %>% 
  filter(P.Value < 0.001, logFC >1 | logFC < -1)


GSE173161_0.001 <- na.omit(GSE173161_0.001)

#Gene dataset containing only symbols from both cell lines
genes0ct4_0.001 <- unique(GSE173161_0.001$GENE_SYMBOL)


#Find significantly up regulated genes

GSE173161_0.001up <- GSE173161_0.001 %>% 
  filter(logFC >1)
GSE173161_0.001up <- GSE173161_0.001up[order(-GSE173161_0.001up$logFC), ]

genes0ct4_0.001up <- unique(GSE173161_0.001up$GENE_SYMBOL)


#Find significantly down regulated genes


GSE173161_0.001down <- GSE173161_0.001 %>% 
  filter(logFC < -1)
GSE173161_0.001down <- GSE173161_0.001down[order(GSE173161_0.001down$logFC), ]


genes0ct4_0.001down <- unique(GSE173161_0.001down$GENE_SYMBOL)




up_genes_oct4_0.001 <- GSE173161_0.001up
down_genes_oct4_0.001 <- GSE173161_0.001down

# make a bar chart that summarizes the dataset
up_genes_oct4_0.001$Status <- "Upregulated"
down_genes_oct4_0.001$Status <- "Downregulated"

# check colnames before binding
colnames(up_genes_oct4_0.001)
colnames(down_genes_oct4_0.001)


colnames(up_genes_oct4_0.001)[1] <- "Gene"
colnames(down_genes_oct4_0.001)[1] <- "Gene"


gene_df_oct4_0.001 <- rbind(up_genes_oct4_0.001, down_genes_oct4_0.001)


# volcano plot data 


ggplot(gene_df_oct4_0.001, aes(x = Status, fill = Status)) +
  geom_bar() +
  theme_minimal() +
  labs(title = "Gene Regulation Counts", y = "Gene Count") +
  scale_fill_manual(values = c("Upregulated" = "red", "Downregulated" = "blue"))

#make a volcano plot

volcano_data_oct4_0.001 <- GSE173161_0.01_data %>%
  mutate(
    logFC = logFC,
    P.Value = P.Value,
    significance = case_when(
      logFC > 1 & P.Value < 0.01 ~ "Upregulated",
      logFC < -1 & P.Value < 0.01 ~ "Downregulated",
      TRUE ~ "Not Significant"
    )
  )

# Volcano plot
ggplot(volcano_data_oct4_0.001, aes(x = logFC, y = P.Value)) +
  geom_point(aes(color = significance), alpha = 0.8, size = 2) +
  scale_color_manual(values = c("Upregulated" = "red", "Downregulated" = "blue", "Not Significant" = "gray")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black") +
  geom_hline(yintercept = 1.3, linetype = "dashed", color = "black") +
  labs(
    title = "Volcano Plot of Differential Expression",
    x = "log2(Fold Change)",
    y = "P. value",
    color = "Regulation"
  ) +
  theme_minimal()

# intersect to find the common genes
gene_lists3_oct4 <- list(
  Sig_0.05 = gene_df_oct4$Gene,
  Sig_0.01 = gene_df_oct4_0.01$Gene,
  Sig_0.001 = gene_df_oct4_0.001$Gene
)

library(ggVennDiagram)
ggVennDiagram(gene_lists3_oct4, label_alpha = 0, label = "count") +
  ggplot2::scale_fill_gradient(low = "white", high = "red")

#View Genes
# Find common genes in all three lists
common_genes_GSE17361 <- Reduce(intersect, gene_lists3_oct4)

# View them
common_genes_GSE17361

filtered_DEgs_GSE17361 <- GSE173161_0.05_data %>% 
  filter(ID %in% common_genes_GSE17361)

write.csv(filtered_DEgs_GSE17361, file = "filtered_DEgs_GSE17361")
