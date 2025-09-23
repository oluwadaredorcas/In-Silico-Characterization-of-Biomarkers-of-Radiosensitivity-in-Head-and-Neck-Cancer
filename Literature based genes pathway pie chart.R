# Load required libraries
library(tidyverse)

 # import files
Reactome_pathway_analysis_0_001 <- read_csv("Reactome pathway analysis 0.001.csv")
View(Reactome_pathway_analysis_0_001)

Reactome_pathway_analysis_0_01 <- read_csv("Reactome pathway analysis 0.01.csv")
View(Reactome_pathway_analysis_0_01)

Reactome_pathway_analysis_0_05 <- read_csv("Reactome pathway analysis 0.05.csv")
View(Reactome_pathway_analysis_0_05)
#  filter genes
df_001 <- Reactome_pathway_analysis_0_001 %>% 
  filter(`Entities pValue` < 0.001)
df_01 <- Reactome_pathway_analysis_0_01 %>% 
  filter(`Entities pValue` < 0.01)
df_05 <- Reactome_pathway_analysis_0_05 %>% 
  filter(`Entities pValue` < 0.5)
# Get pathway identifiers
ids_001 <- df_001$`Pathway identifier`
ids_01  <- df_01$`Pathway identifier`
ids_05  <- df_05$`Pathway identifier`

#  Find common identifiers across all files
common_ids <- Reduce(intersect, list(ids_001, ids_01, ids_05))

#  Filter each dataframe to keep only common pathways
df_common_001 <- df_001 %>% filter(`Pathway identifier` %in% common_ids)
df_common_01  <- df_01  %>% filter(`Pathway identifier` %in% common_ids)
df_common_05  <- df_05  %>% filter(`Pathway identifier` %in% common_ids)

#  Combine and remove duplicates
df_common_all <- bind_rows(df_common_001, df_common_01, df_common_05) %>%
  distinct(`Pathway identifier`, .keep_all = TRUE)

#  Select summary columns (optional)
df_summary <- df_common_all %>%
  select(`Pathway identifier`, `Pathway name`, `Submitted entities found`)

# View result
print(df_summary)
library(openxlsx)
write.xlsx(df_01, "Common_Reactome_Pathways at 0.1.xlsx")



# Split the semicolon-separated strings into a list
gene_list <- unlist(strsplit(df_01$`Submitted entities found`, ";"))

# Remove any leading/trailing spaces (optional cleanup)
gene_list <- trimws(gene_list)

# Get unique genes
unique_genes <- unique(gene_list)

# Count unique genes
length(unique_genes)

write_


