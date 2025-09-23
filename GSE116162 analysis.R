library(tidyverse)
#Data significant at 0.05


GSE116162_WT0.05 <- read_tsv("GSE116162.table at 0.05.tsv")
colnames(GSE116162_WT0.05)
GSE116162_WT0.05 <- GSE116162_WT0.05 %>% 
  filter(P.Value < 0.05, logFC >1 | logFC < -1)


GSE116162_WT0.05 <- na.omit(GSE116162_WT0.05)
#Gene dataset containing only symbols from both cell lines
genesWT_0.05 <- unique(GSE116162_WT0.05$GENE_SYMBOL)
                       

#Find significantly up regulated genes


GSE116162_WT0.05up <- GSE116162_WT0.05 %>% 
  filter(logFC >1)
GSE116162_WT0.05up <- GSE116162_WT0.05up[order(-GSE116162_WT0.05up$logFC), ]

genesWT_0.05up <- unique(GSE116162_WT0.05up$GENE_SYMBOL)




#Find significantly down regulated genes


GSE116162_WT0.05_down <- GSE116162_WT0.05 %>% 
  filter(logFC < -1)
GSE116162_WT0.05_down <- GSE116162_WT0.05_down[order(GSE116162_WT0.05_down$logFC), ]


genesWT_0.05down <- unique(GSE116162_WT0.05_down$GENE_SYMBOL)




up_genes <- na.omit(GSE116162_WT0.05up)
down_genes <- na.omit(GSE116162_WT0.05_down)

# make a bar chart that summarizes the dataset
up_genes$Status <- "Upregulated"
down_genes$Status <- "Downregulated"


colnames(up_genes)
colnames(down_genes)

# Rename the first column in both data frames to "Gene"
colnames(up_genes)[1] <- "Gene"
colnames(down_genes)[1] <- "Gene"


gene_df <- rbind(up_genes, down_genes)


# volcano plot data 


ggplot(gene_df, aes(x = Status, fill = Status)) +
  geom_bar() +
  theme_minimal() +
  labs(title = "Gene Regulation Counts", y = "Gene Count") +
  scale_fill_manual(values = c("Upregulated" = "red", "Downregulated" = "blue"))

#make a volcano plot
GSE116162_WT0.05_data <- read_tsv("GSE116162.table at 0.05.tsv")
volcano_data <- GSE116162_WT0.05_data %>%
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
ggplot(volcano_data, aes(x = logFC, y = P.Value)) +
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




# GSE116162 at 0.01 signifcance
GSE116162_WT0.01_data <- read_tsv("GSE116162.table at 0.01.tsv")
colnames(GSE116162_WT0.01_data)
GSE116162_WT0.01 <- GSE116162_WT0.01_data %>% 
  filter(P.Value < 0.01, logFC >1 | logFC < -1)


GSE116162_WT0.01 <- na.omit(GSE116162_WT0.01)
#Gene dataset containing only symbols from both cell lines
genesWT_0.01 <- unique(GSE116162_WT0.01$GENE_SYMBOL)


#Find significantly up regulated genes


GSE116162_WT0.01up <- GSE116162_WT0.01 %>% 
  filter(logFC >1)
GSE116162_WT0.01up <- GSE116162_WT0.01up[order(-GSE116162_WT0.01up$logFC), ]

genesWT_0.01up <- unique(GSE116162_WT0.01up$GENE_SYMBOL)




#Find significantly down regulated genes


GSE116162_WT0.01_down <- GSE116162_WT0.01 %>% 
  filter(logFC < -1)
GSE116162_WT0.01_down <- GSE116162_WT0.01_down[order(GSE116162_WT0.01_down$logFC), ]


genesWT_0.01down <- unique(GSE116162_WT0.01_down$GENE_SYMBOL)




up_genes0.01 <- GSE116162_WT0.01up
down_genes0.01 <- GSE116162_WT0.01_down

# make a bar chart that summarizes the dataset
up_genes0.01$Status <- "Upregulated"
down_genes0.01$Status <- "Downregulated"


colnames(up_genes0.01)
colnames(down_genes0.01)




gene_df0.01 <- rbind(up_genes0.01, down_genes0.01)


# make plots


ggplot(gene_df0.01, aes(x = Status, fill = Status)) +
  geom_bar() +
  theme_minimal() +
  labs(title = "Gene Regulation Counts", y = "Gene Count") +
  scale_fill_manual(values = c("Upregulated" = "red", "Downregulated" = "blue"))

#make a volcano plot

volcano_data0.01 <- GSE116162_WT0.01_data %>%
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
ggplot(volcano_data, aes(x = logFC, y = P.Value)) +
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







# Make list
gene_lists1 <- list(
  Sig_0.05 = gene_df$ID,
  Sig_0.01 = gene_df0.01$ID
)

# Plot
library(ggVennDiagram)
ggVennDiagram(gene_lists1, label_alpha = 0, label = "count") +
  ggplot2::scale_fill_gradient(low = "white", high = "red")


# significance at 0.001
GSE116162_WT0.001_data <- read_tsv("GSE116162.table at 0.001.tsv")
colnames(GSE116162_WT0.001_data)
GSE116162_WT0.001 <- GSE116162_WT0.001_data %>% 
  filter(P.Value < 0.001, logFC >1 | logFC < -1)


GSE116162_WT0.001 <- na.omit(GSE116162_WT0.001)
#Gene dataset containing only symbols from both cell lines
genesWT_0.001 <- unique(GSE116162_WT0.001$GENE_SYMBOL)


#Find significantly up regulated genes


GSE116162_WT0.001up <- GSE116162_WT0.001 %>% 
  filter(logFC >1)
GSE116162_WT0.001up <- GSE116162_WT0.001up[order(-GSE116162_WT0.001up$logFC), ]

genesWT_0.001up <- unique(GSE116162_WT0.001up$GENE_SYMBOL)



#Find significantly down regulated genes


GSE116162_WT0.001_down <- GSE116162_WT0.001 %>% 
  filter(logFC < -1)
GSE116162_WT0.001_down <- GSE116162_WT0.001_down[order(GSE116162_WT0.001_down$logFC), ]


genesWT_0.001down <- unique(GSE116162_WT0.001_down$GENE_SYMBOL)




up_genes0.001 <- GSE116162_WT0.001up
down_genes0.001 <- GSE116162_WT0.001_down

# make a bar chart that summarizes the dataset
up_genes0.001$Status <- "Upregulated"
down_genes0.001$Status <- "Downregulated"


colnames(up_genes0.001)
colnames(down_genes0.001)




gene_df0.001 <- rbind(up_genes0.001, down_genes0.001)


# volcano plot data 
volcano_data0.001 <- GSE116162_WT0.001_data %>%
  mutate(
    logFC = logFC,
    P.Value = P.Value,
    significance = case_when(
      logFC > 1 & P.Value < 0.001 ~ "Upregulated",
      logFC < -1 & P.Value < 0.001 ~ "Downregulated",
      TRUE ~ "Not Significant"
    )
  )

# Volcano plot
ggplot(volcano_data0.001, aes(x = logFC, y = P.Value)) +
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


ggplot(gene_df0.001, aes(x = Status, fill = Status)) +
  geom_bar() +
  theme_minimal() +
  labs(title = "Gene Regulation Counts", y = "Gene Count") +
  scale_fill_manual(values = c("Upregulated" = "red", "Downregulated" = "blue"))



# Make list
gene_lists2 <- list(
  Sig_0.05 = gene_df$Gene,
  Sig_0.01 = gene_df0.01$ID,
  Sig_0.001 = gene_df0.001$ID
)



# Plot
ggVennDiagram(gene_lists2, label_alpha = 0, label = "count") +
  ggplot2::scale_fill_gradient(low = "white", high = "red")

#View Genes
# Find common genes in all three lists
common_genes_GSE116162 <- Reduce(intersect, gene_lists2)

# View them
common_genes_GSE116162



filtered_DEgs_GSE116162 <- GSE116162_WT0.05_data %>% 
  filter(ID %in% common_genes_GSE116162)

write.csv(filtered_DEgs_GSE116162, file = "filtered_DEgs_GSE116162")




