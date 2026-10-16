##-------------------------------------------------------------------------------------------------
## Finding downregulated genes that are near to a MER11
##-------------------------------------------------------------------------------------------------

## libraries
  library(tidyverse)
  library(tibble)
  library(ggplot2)
  library(patchwork)
  library(viridis)
  library(GenomicRanges)
  library(ggthemes)
  library(enrichR)
  
  set.seed(1234)
  
  source("../../Analysis/smg_functions/Function_Overlaps_Output_Bed.R")
  source("../catlas_enrichment/Function_Pairwise_fishers.R")
  source("../catlas_enrichment/Function_enrichment_wide_df.R")
  source("../catlas_enrichment/Function_enrichment_fishers.R")

## loading the bulk degs and all mer11:
  degs <- read.delim("../hg38_data/bulk_rna_degs.tsv", sep = "\t", header = TRUE)
  all_mer11 <- read.delim("../hg38_data/all_mer11_hg38.bed", header = FALSE)
  
## filtering to only include the downregulated genes:
  degs_down <- degs %>%
    filter(dsig==-1)
  
## loading the mid-TSS:
  tss_file <- read.delim("../hg38_data/gencode.v47.annotation_filtered.midtss.tsv", sep = "\t", header = TRUE)
  
## joining the down genes with the mid tss
  std_chr <- c(paste0("chr", 1:22), "chrX", "chrY")
  
  degs_tss <- degs %>%
    mutate(Category= case_when(dsig==1 ~ "Up",
                               dsig==-1 ~"Down",
                               TRUE ~"None")) %>%
    select(GeneName, Stage, Category) %>%
    left_join(tss_file[,c("GeneName","chrom","MidTSS")], by="GeneName") %>%
    drop_na(MidTSS) %>%
    filter(chrom %in% std_chr)
  
  all_mer11 <- all_mer11 %>%
    filter(V1 %in% std_chr)
  
## a few genes have duplicated entries in the tss file:
  dup_genes_in_tss <- unique(tss_file[duplicated(tss_file$GeneName),]$GeneName)
  degs_down[which(degs_down$GeneName %in% dup_genes_in_tss),]
  
## making a  Granges obj:
  degs_down_GR <- makeGRangesFromDataFrame(degs_tss, 
                                           seqnames.field = "chrom",
                                           start.field = "MidTSS",
                                           end.field = "MidTSS",
                                           keep.extra.columns = TRUE)
## MER11 granges:
  mer11_GR <- makeGRangesFromDataFrame(all_mer11,
                                       seqnames.field = "V1",
                                       start.field = "V2",
                                       end.field = "V3")
  
## finding distance of each of these genes to a mer11
  deg_mer_dist_2 <- distanceToNearest(x = degs_down_GR, subject = mer11_GR)
  
  mcols(mer11_GR)$index <- seq_along(mer11_GR)
  mer11_df <- as.data.frame(mer11_GR)
  
  degs_dist <- as.data.frame(degs_down_GR) %>%
    mutate(distance= mcols(deg_mer_dist_2)$distance,
           index= subjectHits(deg_mer_dist_2)) %>%
    left_join(mer11_df, by = "index") %>%
    mutate(mer11= paste(seqnames.y, start.y,end.y, sep="_")) %>%
    select(!grep("strand",colnames(.)))
  
## finding genes near to a mer11
  dist_thresh <- 10^5.5
  
  degs_dist <- degs_dist %>%
    mutate(proximity= ifelse(distance < dist_thresh, "Near","Not_near"))
  
  
## GSEA of all genes down and near a mer11 per stage:
  
  stages <- unique(degs_dist$Stage)
  results <- list()
  
  for (i in stages){
    
    df <- degs_dist %>%
      filter(Stage==i & Category=="Down" & proximity=="Near") %>%
      pull(GeneName)
    results[[i]] <- df
    
  }
  
## GSEA of each of the marker gene list using enrichR 
  
  dbs <- c("WikiPathway_2023_Human", "BioPlanet_2019", 
           "GO_Biological_Process_2025", "KEGG_2021_Human")
  
## 
  gsea_list <- list()
  
  for (stage in stages){
    gsea_res <- enrichr(results[[stage]], dbs)
    
    for (db_name in names(gsea_res)){
      df <- gsea_res[[db_name]]
      df$Database <- db_name
      gsea_res[[db_name]] <- df
    }
    gsea_df <- bind_rows(gsea_res)
    gsea_list[[stage]] <- gsea_df
    
  }
  
  plotEnrich(gsea_list[['D0']],
             showTerms = 40, 
             numChar = 40, 
             y = "Count",
             orderBy = "Adjusted.P.value") +
    scale_fill_viridis(direction = -1) +
    facet_wrap(~Database)
  
  
## plotting the distance distribution:
  
  ggplot(degs_dist, aes(x = log10(distance + 1))) +
    geom_density(fill = "steelblue", alpha = 0.5, color = "darkblue", linewidth = 0.8) +
    geom_vline(xintercept = 5.5, linetype = "dashed", color = "firebrick", linewidth = 1) +
    annotate("text", x = 5.7, y = 0.1, label = "~316 kb threshold", color = "firebrick", hjust = 0) +
    labs(
      title = "Distance of Genes to Nearest MER11",
      x = "log10(Distance to Nearest TE + 1 bp)",
      y = "Density"
    ) +
    facet_wrap(~Category)+
    theme_few(base_size = 12)
  
  # Assuming you have a 'Status' column separating "Downregulated" vs "Unchanged"
  ggplot(degs_dist[degs_dist$Category !="None",], aes(x = log10(distance + 1), fill = Category)) +
    geom_density(alpha = 0.4, color = NA) +
    scale_fill_manual(values = c("Down" = "firebrick", "Up" = "grey50")) +
    labs(
      title = "TE Proximity: Downregulated vs. Unchanged Genes",
      x = "log10(Distance to Nearest TE + 1)",
      y = "Density"
    ) +
    theme_classic(base_size = 14) +
    theme(legend.position = "top")
  
  
  ggplot(degs_dist[degs_dist$Category !="None",], aes(x = log10(distance + 1), color = Category)) +
    stat_ecdf(linewidth = 1) +
    scale_color_manual(values = c("Down" = "firebrick", "Up" = "black")) +
    scale_y_continuous(labels = scales::percent) +
    labs(
      title = "Cumulative Distribution of Gene-to-TE Distances",
      x = "log10(Distance to Nearest TE + 1)",
      y = "Percentage of Total Genes"
    ) +
    theme_minimal(base_size = 14)
  
  