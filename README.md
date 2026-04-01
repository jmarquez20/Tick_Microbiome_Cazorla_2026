## SCRIPT 1. ----
## PROJECT: TICK BACTERIOME ANALYSIS - CAZORLA (SPAIN)
# PART 1: SEQUENCE PROCESSING AND PHYLOSEQ OBJECT CONSTRUCTION
# -------------------------------------------------------------

# 1. LOAD LIBRARIES ----
# Ensure all packages are installed before running
library(tidyverse)
library(phyloseq)
library(dada2)
library(DECIPHER)
library(phangorn)
library(BiocManager)
library(microbiome)

# 2. PATH CONFIGURATION ----
# Using relative paths for GitHub portability
input_path <- "Data/Reads_Cazorla"
filtered_path <- file.path(input_path, "filtered")
metadata_path <- "Data/Metadatos_Cazorla_mod.csv"
silva_db_path <- "Data/silva_nr99_v138.1_train_set.fa"

# List files and extract sample names
fnFs <- sort(list.files(input_path, pattern="_R1_001.fastq", full.names = TRUE))
fnRs <- sort(list.files(input_path, pattern="_R2_001.fastq", full.names = TRUE))
sampleNames <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)

# 3. QUALITY CONTROL AND FILTERING ----
# Visualize quality profiles (First 2 samples)
# plotQualityProfile(fnFs[1:2])
# plotQualityProfile(fnRs[1:2])

if(!file_test("-d", filtered_path)) dir.create(filtered_path)
filtFs <- file.path(filtered_path, paste0(sampleNames, "_F_filt.fastq.gz"))
filtRs <- file.path(filtered_path, paste0(sampleNames, "_R_filt.fastq.gz"))

# Filtering parameters adjusted for Illumina data
# trimLeft (17,21) removes primers/oligos
out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs, 
                     truncLen=c(250,230), 
                     trimLeft = c(17,21), 
                     maxN=0, maxEE=c(2,2), truncQ=2, 
                     rm.phix=TRUE, compress=TRUE, multithread=FALSE) 
head(out)

# 4. ERROR MODELING AND DENOISING (DADA2) ----
derepFs <- derepFastq(filtFs, verbose=TRUE)
derepRs <- derepFastq(filtRs, verbose=TRUE)
names(derepFs) <- sampleNames
names(derepRs) <- sampleNames

# Learn error rates
errF <- learnErrors(filtFs, multithread=FALSE)
errR <- learnErrors(filtRs, multithread=FALSE)

# Sample Inference (Denoising) using pooled approach for better sensitivity
dadaFs <- dada(derepFs, err=errF, multithread = FALSE, pool = TRUE)
dadaRs <- dada(derepRs, err=errR, multithread = FALSE, pool = TRUE)

# Merge pairs
mergers <- mergePairs(dadaFs, derepFs, dadaRs, derepRs, verbose=TRUE, minOverlap = 5)

# 5. SEQUENCE TABLE AND CHIMERA REMOVAL ----
seqtab.all <- makeSequenceTable(mergers[!grepl("Mock", names(mergers))])

# Remove bimeras (denovo chimeras)
seqtab.nochim <- removeBimeraDenovo(seqtab.all, method="consensus", 
                                    multithread=FALSE, verbose=TRUE)

# Check the percentage of kept reads (should be > 80%)
cat("Percentage of non-chimeric reads:", sum(seqtab.nochim)/sum(seqtab.all)*100, "%\n")

# 6. TAXONOMIC ASSIGNMENT (SILVA v138.1) ----
taxTab <- assignTaxonomy(seqtab.nochim, refFasta = silva_db_path, multithread=FALSE)

# 7. TRACK READS THROUGH PIPELINE ----
getN <- function(x) sum(getUniques(x))
track <- cbind(out, sapply(dadaFs, getN), sapply(dadaRs, getN), 
               sapply(mergers, getN), rowSums(seqtab.nochim))
colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track) <- sampleNames
write.csv(track, "Data/read_tracking_stats.csv")

# 8. CONSTRUCT PHYLOSEQ OBJECT ----
# Load metadata
samdf <- read.csv(metadata_path, sep = ",", header=TRUE, row.names = 1)

# Ensure sample names match between sequence table and metadata
ps3 <- phyloseq(otu_table(seqtab.nochim, taxa_are_rows=FALSE), 
                sample_data(samdf), 
                tax_table(taxTab))

# Remove potential Mock/Control samples
ps3 <- prune_samples(sample_names(ps3) != "Mock", ps3) 

# 9. EXPORT RESULTS ----
# Exporting for Part 2 and for public repository availability
save(ps3, file = "Data/ps3_final_object.RData")
write.csv(as.data.frame(otu_table(ps3)), "Data/ABUNDANCE_FILE.csv")
write.csv(as.data.frame(tax_table(ps3)), "Data/TAXONOMY_FILE.csv")

print("Part 1 completed successfully. Results saved in Data/ folder.")

### SCRIPT 2. ----
## =========================================================================
## PROJECT: TICK BACTERIOME ANALYSIS - CAZORLA (SPAIN)
## FINAL REFACTORED SCRIPT: PRE-PROCESSING, DIVERSITY, AND STATISTICS
## =========================================================================

# -------------------------------------------------------------
# 1. LOAD ALL LIBRARIES ----
# -------------------------------------------------------------
pkgs <- c("tidyverse", "phyloseq", "microbiome", "ggpubr", "vegan", 
          "RColorBrewer", "reshape2", "knitr", "patchwork", "FSA", 
          "dunn.test", "fantaxtic", "eulerr", "Biostrings", "writexl", 
          "janitor")

# Install missing packages automatically (optional but recommended)
# missing_pkgs <- pkgs[!(pkgs %in% installed.packages()[,"Package"])]
# if(length(missing_pkgs)) install.packages(missing_pkgs)

invisible(lapply(pkgs, library, character.only = TRUE))

# Global variables (Colors and Species order)
species_to_analyze <- c("Dm", "Hl", "Hp", "Hs", "Ir", "Rb")
species_names <- c(Dm = "D. marginatus", Hl = "Hy. lusitanicum", Hp = "H. punctata", 
                   Hs = "H. sulcata", Ir = "I. ricinus", Rb = "R. bursa")
tick_colors <- c("Dm" = "#a6cee3", "Hl" = "#b2df8a", "Hp" = "#fdbf6f", 
                 "Hs" = "#caff70", "Ir" = "#00ffff", "Rb" = "#ee2c2c")

# DEFINING GLOBAL RESOLUTION: 600 dpi 
MY_DPI <- 600

# -------------------------------------------------------------
# 2. DATA LOADING & INITIAL FILTERING ----
# -------------------------------------------------------------
load("Data/ps3_final_object.RData") 
psd1 <- ps3

# 2.1. Remove specific samples (Quality control / Experimental replicas)
samples_to_remove <- c("12", "13", "42", "54", "56", "57", "58", "59", 
                       "60", "61", "62","63", "96", "97", "98", "99")
psd1.1 <- subset_samples(psd1, !(Orden_R %in% samples_to_remove))

# 2.2. Taxonomic Filtering
filter_taxa_list <- c("Chloroplast", "Mitochondria", "Eukaryota", "Unknown")
unwanted_phyla <- c("Dependentiae", "Elusimicrobiota", "Halobacterota", "Synergistota", "Thermoplasmatota", "WS2")

psd1.2 <- psd1.1 %>%
  subset_taxa(!Phylum %in% unwanted_phyla) %>%
  subset_taxa(!Kingdom %in% filter_taxa_list & !Phylum %in% filter_taxa_list & 
                !Class %in% filter_taxa_list & !Order %in% filter_taxa_list & 
                !Family %in% filter_taxa_list & !Genus %in% filter_taxa_list) %>%
  subset_taxa(!is.na(Phylum))

# 2.3. Abundance and Prevalence Filtering
psd2 <- filter_taxa(psd1.2, function(x) mean(x) > 1e-5, TRUE)
psd3 <- filter_taxa(psd2, function(x) sum(x > 2) > (0.075 * length(x)), TRUE)
psd4 <- prune_samples(sample_sums(psd3) > 1000, psd3)

# Final Prevalence Threshold (5%)
prevalence_threshold <- 0.05 * nsamples(psd4)
prevdf <- apply(X = otu_table(psd4), MARGIN = ifelse(taxa_are_rows(psd4), 1, 2), FUN = function(x){sum(x > 0)})
psd5 <- prune_taxa(names(prevdf)[prevdf >= prevalence_threshold], psd4)

# Rename ASVs and format metadata
taxa_names(psd5) <- paste0("ASV", seq(ntaxa(psd5)))
sample_data(psd5)$specie <- factor(sample_data(psd5)$specie, levels = species_to_analyze)

# 2.4. Create Derived Objects (Relative abundance and Genus agglomerated)
psd5_rel <- microbiome::transform(psd5, "compositional")
psd5_genus <- tax_glom(psd5, taxrank = "Genus", NArm = TRUE)
psd5_genus_rel <- microbiome::transform(psd5_genus, "compositional")

dir.create("Figures", showWarnings = FALSE)
dir.create("Data", showWarnings = FALSE)


# -------------------------------------------------------------
# 3. RAREFACTION CURVES ----
# -------------------------------------------------------------
png("Figures/Rarefaction_Curves.png", width = 800, height = 600, res = MY_DPI)
otu_tab_rc <- as.data.frame(otu_table(psd5))
if (!taxa_are_rows(psd5)) { otu_tab_rc <- t(otu_tab_rc) }
rarecurve(t(otu_tab_rc), step = 100, col = "blue", label = FALSE, 
          main = "Rarefaction Curves by Sample", xlab = "Reads", ylab = "ASVs")
dev.off()


# -------------------------------------------------------------
# 4. ALPHA DIVERSITY & DIVERGENCE ----
# -------------------------------------------------------------
# 4.1. Calculate Metrics
alpha_tab <- microbiome::alpha(psd5, index = c("observed", "shannon", "inverse_simpson", "pielou"))
sample_data(psd5) <- cbind(sample_data(psd5), alpha_tab)
alpha_data <- data.frame(sample_data(psd5))

# 4.2. Statistical Analysis (Kruskal-Wallis & Dunn)
run_alpha_stats <- function(metric, df) {
  cat("\n--- Statistics for:", metric, "---\n")
  kw <- kruskal.test(as.formula(paste(metric, "~ specie")), data = df)
  print(kw)
  if (kw$p.value < 0.05) print(dunnTest(as.formula(paste(metric, "~ specie")), data = df, method = "bonferroni"))
}
run_alpha_stats("shannon", alpha_data)
run_alpha_stats("observed", alpha_data)

# 4.3. Combined Plot (Observed + Shannon)
p_obs <- ggboxplot(alpha_data, x = "specie", y = "observed", fill = "specie", palette = tick_colors, outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.3, size = 1) + theme_minimal() + theme(legend.position = "none") + labs(title="Observed ASVs", x="", y="")

p_sha <- ggboxplot(alpha_data, x = "specie", y = "shannon", fill = "specie", palette = tick_colors, outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.3, size = 1) + theme_minimal() + theme(legend.position = "none") + labs(title="Shannon Index", x="", y="")

combined_alpha <- p_obs + p_sha + plot_layout(ncol = 2)
ggsave("Figures/Alpha_Diversity_Combined.png", plot = combined_alpha, width = 10, height = 5, dpi = 600, bg = "white")

# 4.4. Divergence (Beta dispersion equivalent)
div_list <- lapply(species_to_analyze, function(sp) {
  ps_sub <- subset_samples(psd5, specie == sp)
  if(nsamples(ps_sub) > 1) {
    ref <- apply(abundances(ps_sub), 1, median)
    return(data.frame(divergence = divergence(ps_sub, ref, method = "bray"), specie = sp))
  }
})
div_boxplot <- bind_rows(div_list) %>% mutate(specie = factor(specie, levels = species_to_analyze))

p_div <- ggboxplot(div_boxplot, x = "specie", y = "divergence", fill = "specie", palette = tick_colors) +
  labs(title = "Microbiome Divergence within Tick Species", x="", y="Divergence (Bray-Curtis)") + theme_minimal()
ggsave("Figures/Divergence_Plot.png", p_div, width = 6, height = 5, dpi = 600, bg = "white")


# -------------------------------------------------------------
# 5. BETA DIVERSITY (NMDS & PERMANOVA) ----
# -------------------------------------------------------------
set.seed(42)
dist_bray <- phyloseq::distance(psd5_rel, method = "bray")
metadata <- as(sample_data(psd5_rel), "data.frame")

# 5.1. PERMANOVA and Dispersion
cat("\n--- PERMANOVA (Bray-Curtis) ---\n")
permanova_res <- adonis2(dist_bray ~ specie, data = metadata)
print(permanova_res)

if (permanova_res$`Pr(>F)`[1] < 0.05) {
  dispersion <- betadisper(dist_bray, metadata$specie)
  cat("\n--- Betadisper (Dispersion Homogeneity) ---\n")
  print(anova(dispersion))
}

# 5.2. NMDS Ordination
nmds_bray <- ordinate(psd5_rel, method = "NMDS", distance = dist_bray)
plot_nmds <- plot_ordination(psd5_rel, nmds_bray, color = "specie", shape = "specie") +
  geom_point(size = 3, alpha = 0.8) +
  stat_ellipse(aes(fill = specie), geom = "polygon", alpha = 0.2, level = 0.95) +
  scale_color_manual(values = tick_colors) + scale_fill_manual(values = tick_colors) +
  labs(title = "Beta Diversity (NMDS)", subtitle = paste("Bray-Curtis | Stress:", round(nmds_bray$stress, 3))) +
  theme_minimal()
ggsave("Figures/Beta_Diversity_NMDS.png", plot_nmds, width = 8, height = 6, dpi = 600, bg = "white")



# -------------------------------------------------------------
# 6. TAXONOMIC COMPOSITION (CONSISTENT BARS & MASTER LEGEND) ----
# -------------------------------------------------------------
# Definir la resolución global
MY_DPI <- 600 

cat("\n--- Generando Taxonomía Global y Leyenda Maestra ---\n")

# 6.1. Calcular el Top 20 GLOBAL (Asegura que los colores y taxones sean idénticos para todas las gráficas)
top_nested_global <- nested_top_taxa(psd5, 
                                     top_tax_level = "Family", 
                                     nested_tax_level = "Genus", 
                                     n_top_taxa = 20, 
                                     n_nested_taxa = 3)

# Generar la paleta global anclada a esos taxones específicos
paleta_global <- taxon_colours(top_nested_global$ps_obj, tax_level = "Family")

# 6.2. Extraer y guardar UNA ÚNICA LEYENDA MAESTRA
plot_master <- plot_nested_bar(top_nested_global$ps_obj, top_level = "Family", nested_level = "Genus", palette = paleta_global)
leyenda_extraida <- get_legend(plot_master)

ggsave("Figures/Taxonomy_MASTER_Legend.png", 
       plot = as_ggplot(leyenda_extraida), 
       width = 12, height = 8, dpi = MY_DPI, bg = "white")


# 6.3. Generar los Barplots por Especie con Ancho Constante
pulgadas_por_muestra <- 0.15 
margen_base_lienzo <- 1.5    

for (sp in species_to_analyze) {
  
  # LA SOLUCIÓN: Filtrado seguro dentro de un bucle evitando subset_samples()
  nombres_muestras_sp <- sample_names(top_nested_global$ps_obj)[sample_data(top_nested_global$ps_obj)$specie == sp]
  sp_subset <- prune_samples(nombres_muestras_sp, top_nested_global$ps_obj)
  
  num_muestras <- nsamples(sp_subset)
  
  if(num_muestras > 0) {
    
    ancho_dinamico <- margen_base_lienzo + (num_muestras * pulgadas_por_muestra)
    
    plot_solo_barras <- plot_nested_bar(sp_subset, top_level = "Family", nested_level = "Genus", palette = paleta_global) +
      labs(title = species_names[sp]) + 
      theme_minimal() +
      theme(
        plot.title = element_text(face = "bold", hjust = 0.5, size = 10),
        axis.text.x = element_blank(), 
        axis.ticks.x = element_blank(),
        axis.title.x = element_blank(), 
        legend.position = "none",       
        panel.grid = element_blank()    
      )
    
    ggsave(paste0("Figures/Taxonomy_BarsOnly_", sp, ".png"), 
           plot = plot_solo_barras, 
           width = ancho_dinamico, height = 5, dpi = MY_DPI, bg = "white")
  }
}

# -------------------------------------------------------------
# 7. DIFFERENTIAL ABUNDANCE (KRUSKAL-WALLIS & DUNN) ----
# -------------------------------------------------------------
df_stats <- cbind(specie = sample_data(psd5_genus)$specie, as.data.frame(otu_table(psd5_genus)))
if (taxa_are_rows(psd5_genus)) df_stats <- cbind(specie = sample_data(psd5_genus)$specie, as.data.frame(t(otu_table(psd5_genus))))
df_stats$specie <- as.factor(df_stats$specie)
tax_tab_gen <- as.data.frame(tax_table(psd5_genus))

results_list <- list()
dunn_outputs <- list()

for (i in 2:ncol(df_stats)) {
  taxon_id <- colnames(df_stats)[i]
  genus_name <- as.character(tax_tab_gen[taxon_id, "Genus"])
  
  if (n_distinct(df_stats[, i]) > 1 && sum(df_stats[, i]) > 0) {
    kw_test <- kruskal.test(df_stats[, i] ~ df_stats$specie)
    results_list[[taxon_id]] <- data.frame(Taxon_ID = taxon_id, Genus = genus_name, p_value = kw_test$p.value)
    
    if (kw_test$p.value < 0.05) {
      dunn_res <- dunn.test(x = df_stats[[taxon_id]], g = df_stats$specie, method = "bonferroni", list = FALSE)
      
      temp_df <- data.frame(
        Genus = genus_name, 
        Comparison = dunn_res$comparisons, 
        P_adj = dunn_res$P.adjusted
      )
      
      # Filtramos primero
      temp_filtered <- temp_df %>% filter(P_adj < 0.05)
      
      # SOLO añadimos a la lista si quedaron resultados tras el filtro
      if(nrow(temp_filtered) > 0) {
        dunn_outputs[[taxon_id]] <- temp_filtered %>% 
          mutate(
            P_adjusted_log10 = -log10(P_adj), 
            Significance = ifelse(P_adj < 0.001, "***", ifelse(P_adj < 0.01, "**", "*"))
          )
      }
    }
  }
}

kw_results_all <- bind_rows(results_list) %>% mutate(p_adj_BH = p.adjust(p_value, method = "BH"))
write.csv(kw_results_all, "Data/Differential_Abundance_KW.csv", row.names = FALSE)

dunn_data_for_plot <- bind_rows(dunn_outputs)

# Solo graficar si realmente hubo diferencias significativas en el post-hoc global
if(nrow(dunn_data_for_plot) > 0) {
  write.csv(dunn_data_for_plot, "Data/Differential_Abundance_Dunn.csv", row.names = FALSE)
  
  heatmap_plot <- ggplot(dunn_data_for_plot, aes(x = Genus, y = Comparison, fill = P_adjusted_log10)) +
    geom_tile(color = "white") + 
    geom_text(aes(label = Significance), color = "white", size = 4) +
    scale_fill_gradient(low = "#9ecae1", high = "#08306b", name = "-log10(P-adj)") +
    theme_minimal() + 
    theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic")) +
    labs(title = "Significant differences (Dunn's Test)", x = "Bacterial Genus", y = "Comparison")
  
  ggsave("Figures/Heatmap_Differential_Genera.png", heatmap_plot, width = 10, height = 8, dpi = 600, bg = "white")
} else {
  cat("\nNota: No se encontraron diferencias significativas post-hoc para generar el Heatmap.\n")
}

# -------------------------------------------------------------
# 8. CORE MICROBIOME (VENN DIAGRAM - EXCLUDING I. ricinus) ----
# -------------------------------------------------------------
cat("\n--- Calculating Core Microbiome and generating Venn Diagram ---\n")

# 1. Excluimos 'Ir' de la lista de especies para este análisis
species_venn <- species_to_analyze[species_to_analyze != "Ir"]

# 2. Filtramos la paleta de colores para que coincida exactamente con las 5 especies
colors_venn <- tick_colors[species_venn]

list_core <- list()
for (sp in species_venn) {
  
  # Filtrado seguro evitando subset_samples
  nombres_muestras_sp <- sample_names(psd5_genus_rel)[sample_data(psd5_genus_rel)$specie == sp]
  ps_sub <- prune_samples(nombres_muestras_sp, psd5_genus_rel)
  
  if (nsamples(ps_sub) > 0) {
    core_taxa <- core_members(ps_sub, detection = 0.0001, prevalence = 0.40)
    
    if(length(core_taxa) > 0){
      # Guardamos usando el nombre completo de la especie
      list_core[[species_names[sp]]] <- core_taxa
    }
  }
}

# 3. Generar el gráfico si hay suficientes datos
if(length(list_core) >= 2) {
  
  png("Figures/Core_Microbiome_Venn.png", width = 2400, height = 2400, res = 600)
  
  # Generamos el Venn. R lo permitirá porque ahora son 5 o menos conjuntos.
  # Nota: dependiendo del paquete venn que uses, el comando exacto puede ser plot(venn(...)) o solo venn(...)
  # Usamos el formato que tenías en tu script original:
  print(plot(venn(list_core), fills = colors_venn, labels = list(cex = 0.7)))
  
  dev.off()
  
} else {
  cat("\nNote: Not enough shared Core taxa to generate the plot.\n")
}


# ALTERNATIVE TO VENN DIAGRAM 
# -------------------------------------------------------------
# 9. CORE MICROBIOME (UPSET PLOT FOR >5 GROUPS) ----
# -------------------------------------------------------------
if (!require("UpSetR", quietly = TRUE)) install.packages("UpSetR")
library(UpSetR)

cat("\n--- Calculating Core Microbiome and generating UpSet Plot ---\n")

list_core <- list()
for (sp in species_to_analyze) {
  
  nombres_muestras_sp <- sample_names(psd5_genus_rel)[sample_data(psd5_genus_rel)$specie == sp]
  ps_sub <- prune_samples(nombres_muestras_sp, psd5_genus_rel)
  
  if (nsamples(ps_sub) > 0) {
    core_taxa <- core_members(ps_sub, detection = 0.0001, prevalence = 0.40)
    
    if(length(core_taxa) > 0){
      list_core[[species_names[sp]]] <- core_taxa
    }
  }
}

if(length(list_core) >= 2) {
  upset_data <- fromList(list_core)
  
  png("Figures/Core_Microbiome_UpSet.png", width = 10, height = 7, units = "in", res = 600)
  
  print(upset(upset_data, 
              nsets = length(list_core), 
              nintersects = NA, 
              order.by = "freq", 
              text.scale = 1.2,
              mainbar.y.label = "Number of Shared Genera", # <--- Traducido
              sets.x.label = "Core Genera per Species",    # <--- Traducido
              matrix.color = "blue",
              main.bar.color = "black"))
  
  dev.off()
  
} else {
  cat("\nNote: Not enough shared Core taxa to generate the plot.\n")
}

# -------------------------------------------------------------
# EXTRAER NOMBRES DEL UPSET PLOT
# -------------------------------------------------------------

# 1. Primero, le pedimos a R que nos diga EXACTAMENTE cómo ha llamado a los grupos
nombres_exactos <- names(list_core)
cat("Nombres en la lista:\n")
print(nombres_exactos)

# 2. Buscamos el nombre exacto que contiene "ricinus"
nombre_Ir <- grep("ricinus", nombres_exactos, value = TRUE)

# Si por alguna razón usaste "Ir" y no aparece "ricinus", lo forzamos:
if(length(nombre_Ir) == 0) nombre_Ir <- species_names["Ir"]

# 3. Separamos a I. ricinus del resto
nombres_otras <- setdiff(nombres_exactos, nombre_Ir)
core_otras_garrapatas <- unique(unlist(list_core[nombres_otras]))

# 4. Ahora sí, extraemos las 16 exclusivas
exclusivos_Ir <- setdiff(list_core[[nombre_Ir]], core_otras_garrapatas)

cat("\n--- EXCLUSIVOS DE I. ricinus (Las 16) ---\n")
print(exclusivos_Ir)

# Extraemos la tabla de taxonomía completa
tabla_taxonomia <- as.data.frame(tax_table(psd5_genus_rel))

# 1. Traducimos el Core Universal (las 7 compartidas)
cat("\n--- GÉNEROS DEL CORE UNIVERSAL (7) ---\n")
generos_universales <- tabla_taxonomia[core_universal, "Genus"]
# Quitamos duplicados por si acaso y mostramos
print(unique(generos_universales))

# 2. Traducimos los exclusivos de I. ricinus (las 16)
cat("\n--- GÉNEROS EXCLUSIVOS DE I. ricinus (16) ---\n")
generos_exclusivos_Ir <- tabla_taxonomia[exclusivos_Ir, "Genus"]
print(unique(generos_exclusivos_Ir))

# -------------------------------------------------------------
# 10. EXPORT DATA (EXCEL, FASTA & RDATA) ----
# -------------------------------------------------------------
# 10.1. Save Environment
save(psd5, psd5_rel, psd5_genus, file = "Data/ps5_filtered_ready.RData")

# 10.2. Extract FASTA (e.g., Rickettsia)
genero_de_interes <- "Rickettsia"
asvs_genero <- rownames(tax_tab_gen)[which(tax_tab_gen$Genus == genero_de_interes)]
if (length(asvs_genero) > 0) {
  writeXStringSet(refseq(psd5)[names(refseq(psd5)) %in% asvs_genero], 
                  filepath = paste0("Data/Secuencias_", genero_de_interes, ".fasta"))
}

# 9.3. Export massive Excel Table
asv_df <- as.data.frame(otu_table(psd5)) %>% rownames_to_column("ASV_ID")
tax_df <- as.data.frame(tax_table(psd5)) %>% rownames_to_column("ASV_ID") %>% select(ASV_ID, Kingdom:Genus)
meta_df <- data.frame(sample_data(psd5)) %>% rownames_to_column("sample_id") %>% clean_names() %>% select(sample_id, specie, sex)

nuevos_nombres <- setNames(paste(meta_df$sample_id, meta_df$specie, meta_df$sex, sep = "_"), meta_df$sample_id)
colnames(asv_df)[-1] <- nuevos_nombres[colnames(asv_df)[-1]]

write_xlsx(list("Tabla_Maestra" = left_join(asv_df, tax_df, by = "ASV_ID") %>% relocate(Kingdom:Genus, .after = ASV_ID),
                "Metadatos" = meta_df), path = "Data/Resultados_Completos_psd5.xlsx")

cat("\n======================================================\n")
cat("SUCCESS: All analyses completed and files saved in /Data and /Figures.\n")
cat("======================================================\n")

## SCRIPT 3. ----
# ==============================================================================
# TICK MICROBIOME PROJECT
# PART 3: CO-OCCURRENCE NETWORKS & TOPOLOGICAL ANALYSIS
# ==============================================================================
# ==============================================================================
# CREACIÓN DE DIRECTORIOS DE SALIDA
# ==============================================================================
cat("\n--- Comprobando y creando directorios de salida ---\n")

if(!dir.exists("datos_cooc")) {
  dir.create("datos_cooc")
  cat("  📁 Carpeta 'datos_cooc' creada.\n")
}

if(!dir.exists("imagenes_cooc")) {
  dir.create("imagenes_cooc")
  cat("  📁 Carpeta 'imagenes_cooc' creada.\n")
}
if(!dir.exists("Figures")) {
  dir.create("Figures")
  cat("  📁 Carpeta 'Figures' creada.\n")
}
# ===
# 1. LIBRARIES INITIALIZATION ----
# ===
# Automatically install and load required packages
required_packages <- c("Hmisc", "igraph", "ggraph", "dplyr", "ggplot2", "tibble", "writexl", "readr")
for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    install.packages(pkg)
    library(pkg, character.only = TRUE)
  }
}

# ===
# 2. PARAMETERS & DATA PREPARATION ----
# ===

# --- Statistical Parameters ---
R_THRESHOLD <- 0.6             # Correlation threshold (edge weight)
P_THRESHOLD <- 0.01            # Significance threshold (FDR)
PERCENT_PRESENCE_THRESHOLD <- 0.10 # Prevalence threshold

# --- Target Species ---
species_to_analyze <- c("Dm", "Rb", "Hs", "Hp", "Hl") 

# --- Filter Out Low-Quality ASVs ---
asv_to_remove <- c("ASV117", "ASV408", "ASV387", "ASV363", "ASV359", "ASV307", "ASV305", "ASV304", "ASV299", "ASV288", "ASV282", "ASV275", "ASV256", "ASV251", "ASV248", "ASV246", "ASV238", "ASV231", "ASV209", "ASV206", "ASV183", "ASV242", "ASV361", "ASV309", "ASV388", "ASV191", "ASV189", "ASV250", "ASV228", "ASV392", "ASV364", "ASV290", "ASV245", "ASV162", "ASV132", "ASV169", "ASV166", "ASV344", "ASV243", "ASV214", "ASV353", "ASV338", "ASV277", "ASV264", "ASV241", "ASV232", "ASV217", "ASV270", "ASV399", "ASV294", "ASV281", "ASV278", "ASV271", "ASV175", "ASV382", "ASV313", "ASV295", "ASV286", "ASV265", "ASV404", "ASV384", "ASV230", "ASV225", "ASV220", "ASV181", "ASV300", "ASV403", "ASV83", "ASV79", "ASV72", "ASV65", "ASV61", "ASV58", "ASV55", "ASV52", "ASV5", "ASV42", "ASV176", "ASV164", "ASV156", "ASV150", "ASV145", "ASV140", "ASV139", "ASV134", "ASV131", "ASV129", "ASV121", "ASV116", "ASV111", "ASV108", "ASV104", "ASV381", "ASV204", "ASV44", "ASV159", "ASV356", "ASV263", "ASV180", "ASV160", "ASV372", "ASV394", "ASV379", "ASV211", "ASV385", "ASV296", "ASV259", "ASV92", "ASV66", "ASV54", "ASV53", "ASV406", "ASV397", "ASV383", "ASV380", "ASV366", "ASV389", "ASV255", "ASV340", "ASV240", "ASV407", "ASV357", "ASV396", "ASV391", "ASV377", "ASV362", "ASV360", "ASV351", "ASV349", "ASV348", "ASV347", "ASV333", "ASV331", "ASV325", "ASV312", "ASV317", "ASV402", "ASV398", "ASV365", "ASV343", "ASV342", "ASV334", "ASV321", "ASV308", "ASV306", "ASV293", "ASV285", "ASV276", "ASV274", "ASV267", "ASV254", "ASV249", "ASV237", "ASV236", "ASV218", "ASV197", "ASV195", "ASV369", "ASV376", "ASV409", "ASV322", "ASV298", "ASV291", "ASV244", "ASV154")

filtered_abundance_df <- tick_data[ , !(colnames(tick_data) %in% asv_to_remove) ]
cat(paste("Original columns:", ncol(tick_data), "| Filtered columns:", ncol(filtered_abundance_df), "\n"))

# --- Preprocessing ---
raw_data <- tibble::column_to_rownames(filtered_abundance_df, var = "NGS_ID") 
metadata <- raw_data[, c("species", "sex")]
abundance_cols <- names(raw_data)[grep("^ASV", names(raw_data))] 
full_abundance_matrix <- as.matrix(raw_data[, abundance_cols])

taxonomy_data <- tibble::column_to_rownames(tabla_taxonomia_2, var = "ASV_ID")

# ===
# 3. CORE FUNCTION: BUILD SPECIES NETWORKS ---- 
# ===
build_network_by_species <- function(species_code, full_abundance_matrix, metadata, taxonomy_data, R_THRESHOLD, P_THRESHOLD, PERCENT_PRESENCE_THRESHOLD) {
  
  # 3.1. Filter samples by host species
  row_indices <- which(metadata$species == species_code)
  N_SAMPLES_SPECIES <- length(row_indices)
  MIN_PRESENCE <- ceiling(N_SAMPLES_SPECIES * PERCENT_PRESENCE_THRESHOLD)
  
  if (N_SAMPLES_SPECIES < MIN_PRESENCE) {
    cat(paste("Warning:", species_code, "has too few samples (", N_SAMPLES_SPECIES, "). Skipping network.\n"))
    return(NULL)
  }
  
  abundance_filtered <- full_abundance_matrix[row_indices, ]
  
  # 3.2. Filter low abundance taxa
  taxa_filter <- colSums(abundance_filtered > 0) >= MIN_PRESENCE
  abundance_for_cor <- abundance_filtered[, taxa_filter]
  
  if (ncol(abundance_for_cor) < 2) {
    cat(paste("Warning:", species_code, "does not have enough ASVs after filtering.\n"))
    return(NULL)
  }
  
  # 3.3. Correlation and Adjacency calculation
  cor_results <- Hmisc::rcorr(abundance_for_cor, type = "spearman")
  correlation_matrix <- cor_results$r
  p_matrix <- cor_results$P
  
  p_adj_vector <- p.adjust(as.vector(p_matrix), method = "fdr")
  p_adj_matrix <- matrix(p_adj_vector, nrow = nrow(p_matrix), ncol = ncol(p_matrix), dimnames = dimnames(p_matrix))
  
  adj_matrix <- correlation_matrix
  adj_matrix[abs(correlation_matrix) < R_THRESHOLD | p_adj_matrix > P_THRESHOLD] <- 0
  diag(adj_matrix) <- 0
  adj_matrix[is.na(adj_matrix)] <- 0
  
  # 3.4. Create graph
  net <- graph_from_adjacency_matrix(adj_matrix, mode = "undirected", weighted = TRUE, diag = FALSE)
  net <- delete_vertices(net, degree(net) == 0) 
  
  # Edge attributes
  E(net)$correlation <- E(net)$weight
  E(net)$Interaction <- ifelse(E(net)$correlation > 0, "Positive", "Negative")
  
  # Node attributes
  taxa_in_net <- V(net)$name
  taxon_info_subset <- taxonomy_data[taxa_in_net, ]
  
  genus_vals <- taxon_info_subset$Genus
  genus_vals[is.na(genus_vals) | genus_vals == ""] <- "Unclassified"
  
  V(net)$Genus <- genus_vals
  V(net)$NGS_ID <- taxa_in_net
  V(net)$size <- degree(net) 
  
  return(net)
}

# ===
# 4. EXECUTION: BUILDING NETWORKS ----
# ===
species_networks <- list()
cat("\n--- Computing Networks by Species ---\n")

for (sp in species_to_analyze) {
  network <- build_network_by_species(sp, full_abundance_matrix, metadata, taxonomy_data, R_THRESHOLD, P_THRESHOLD, PERCENT_PRESENCE_THRESHOLD)
  if (!is.null(network)) {
    species_networks[[sp]] <- network
    cat(paste("✅ Network for", sp, "created:", vcount(network), "nodes and", ecount(network), "edges.\n"))
  }
}

# ===
# 5. CORE FUNCTION: TOPOLOGICAL FEATURES & HUBS ----
# ===
analyze_topological_features <- function(network, species_code) {
  if (is.null(network) || vcount(network) < 2) return(NULL)
  
  node_strength <- strength(network)
  node_betweenness <- betweenness(network, weights = NA, normalized = TRUE)
  node_clustering <- transitivity(network, type = "local")
  
  features_df <- data.frame(
    Species = species_code,
    NGS_ID = V(network)$name,
    Genus = V(network)$Genus,
    Strength = node_strength[V(network)$name], 
    Betweenness = node_betweenness[V(network)$name],
    Clustering_Coef = node_clustering[V(network)$name]
  )
  
  # Identify Hubs (90th percentile locally)
  strength_threshold <- quantile(features_df$Strength, probs = 0.90, na.rm = TRUE)
  betweenness_threshold <- quantile(features_df$Betweenness, probs = 0.90, na.rm = TRUE)
  
  features_df <- features_df %>%
    mutate(
      is_strength_hub = ifelse(Strength >= strength_threshold, TRUE, FALSE),
      is_betweenness_hub = ifelse(Betweenness >= betweenness_threshold, TRUE, FALSE),
      is_hub_general = ifelse(is_strength_hub & is_betweenness_hub, TRUE, FALSE)
    )
  
  cat(paste("⭐ Topological analysis for", species_code, "completed. Identified", sum(features_df$is_hub_general), "general hubs.\n"))
  return(features_df)
}

# ===
# 6. EXECUTION: TOPOLOGICAL FEATURES ----
# ===
all_topological_features <- list()
cat("\n--- Computing Topological Features ---\n")

for (sp in names(species_networks)) {
  features_table <- analyze_topological_features(species_networks[[sp]], sp)
  if (!is.null(features_table)) all_topological_features[[sp]] <- features_table
}

final_features_table <- bind_rows(all_topological_features)

# Group topological metrics by Genus
hubs_por_genero_table <- final_features_table %>%
  group_by(Species, Genus) %>%
  summarise(
    Total_Strength = sum(Strength, na.rm = TRUE),
    Mean_Betweenness = mean(Betweenness, na.rm = TRUE),
    Mean_Clustering_Coef = mean(Clustering_Coef, na.rm = TRUE),
    ASV_Count = n(),
    Has_Critical_ASV = any(is_hub_general),
    .groups = 'drop' 
  ) %>%
  arrange(Species, desc(Total_Strength))

# ===
# 7. CORE FUNCTION: GLOBAL NETWORK METRICS ----
# ===
calculate_network_metrics <- function(network, species_code) {
  if (is.null(network) || vcount(network) < 2) return(NULL)
  
  num_nodes <- vcount(network)
  num_edges <- ecount(network)
  positive_edges <- sum(E(network)$weight > 0)
  negative_edges <- sum(E(network)$weight < 0)
  
  # Absolute weights for Modularity
  network_abs_weights <- network
  E(network_abs_weights)$weight <- abs(E(network_abs_weights)$weight)
  community_structure <- cluster_louvain(network_abs_weights)
  modularity_value <- modularity(community_structure)
  
  network_diameter <- diameter(network, weights = NA)
  avg_degree <- mean(degree(network))
  avg_weighted_degree <- mean(strength(network))
  clustering_coef <- transitivity(network, type = "global") 
  connectivity_density <- num_edges / (num_nodes * (num_nodes - 1) / 2)
  
  data.frame(
    Species = species_code,
    Num_Nodes = num_nodes,
    Num_Edges = num_edges,
    Positive_Interactions = positive_edges,
    Negative_Interactions = negative_edges,
    Modularity = round(modularity_value, 2),
    Network_Diameter = round(network_diameter, 2),
    Average_Degree = round(avg_degree, 2),
    Average_Weighted_Degree = round(avg_weighted_degree, 2),
    Clustering_Coefficient = round(clustering_coef, 2),
    Connectivity_Density = round(connectivity_density, 4)
  )
}

# ===
# 8. EXECUTION: GLOBAL METRICS & EXPORT ----
# ===
cat("\n--- Computing Global Network Metrics ---\n")
all_network_metrics <- list()
for (sp in names(species_networks)) {
  metrics_table <- calculate_network_metrics(species_networks[[sp]], sp)
  if (!is.null(metrics_table)) all_network_metrics[[sp]] <- metrics_table
}

global_metrics_results <- bind_rows(all_network_metrics) %>%
  mutate(PPT = PERCENT_PRESENCE_THRESHOLD) %>%
  select(PPT, everything())

# Export global metrics
write_csv(global_metrics_results, paste0("Global_Network_Metrics_PPT_", PERCENT_PRESENCE_THRESHOLD, ".csv"))
write_xlsx(global_metrics_results, paste0("Global_Network_Metrics_PPT_", PERCENT_PRESENCE_THRESHOLD, ".xlsx"))
cat("✅ Global metrics saved to CSV and Excel.\n")

# ===
# 9. VISUALIZATION: HUB SCATTER PLOTS (600 DPI) ----
# ===
cat("\n=============== GENERATING HIGH-RES PLOTS (600 DPI) ===============\n")
if(!dir.exists("Figures")) dir.create("Figures")

for (sp_code in species_to_analyze) {
  features_intraespecie <- final_features_table %>% filter(Species == sp_code)
  
  if (nrow(features_intraespecie) > 0) {
    plot_hubs <- ggplot(features_intraespecie, 
                        aes(x = Betweenness, y = Strength, 
                            color = is_hub_general, size = Strength, 
                            label = ifelse(is_hub_general, as.character(Genus), ""))) +
      geom_point(alpha = 0.7) +
      scale_color_manual(values = c("FALSE" = "gray", "TRUE" = "red"), 
                         name = "Critical Hub (Top 10%)") +
      geom_text(size = 3, vjust = -1, color = "black") +
      labs(title = paste("Centrality and Connectivity in", sp_code, "(ASV Level)"),
           x = "Betweenness Centrality (Bridging)",
           y = "Strength (Total Connection Strength)") +
      theme_minimal() +
      theme(legend.position = "bottom")
    
    # Save the plot at 600 DPI
    plot_filename <- paste0("imagenes_cooc/Network_Hubs_Scatter_", sp_code, ".png")
    ggsave(plot_filename, plot = plot_hubs, width = 8, height = 6, dpi = 600, bg = "white")
    cat(paste("📈 Saved plot for", sp_code, "->", plot_filename, "\n"))
  }
}

# ===
# 10. FINAL DATA EXPORT: DETAILED HUBS TO EXCEL ----
# ===
cat("\n--- Exporting Topological Summaries to Excel ---\n")

summary_hubs_by_species <- final_features_table %>%
  group_by(Species, is_hub_general) %>%
  summarise(
    Count = n(),
    Avg_Strength = mean(Strength, na.rm = TRUE),
    Avg_Betweenness = mean(Betweenness, na.rm = TRUE),
    Avg_Clustering = mean(Clustering_Coef, na.rm = TRUE),
    .groups = 'drop' 
  ) %>%
  mutate(Category = ifelse(is_hub_general, "Critical Hub", "Non-Hub")) %>%
  select(Species, Category, Count, starts_with("Avg_"))

lista_hubs_detallada <- final_features_table %>%
  filter(is_hub_general == TRUE) %>%
  arrange(Species, desc(Strength)) %>%
  select(Species, "ASV_Hub" = NGS_ID, Strength, Betweenness, Clustering_Coef)

tabla_completa_hubs_y_nohubs <- final_features_table %>%
  select(Species, "ASV" = NGS_ID, is_hub_general, Strength, Betweenness, Clustering_Coef) %>%
  arrange(Species, desc(Strength))

lista_para_excel <- list(
  "Averages_Summary" = summary_hubs_by_species,
  "Detailed_Hubs_List" = lista_hubs_detallada,
  "Full_Topological_Data" = tabla_completa_hubs_y_nohubs
)

write_xlsx(lista_para_excel, path = "Topological_Analysis_Hubs_by_Species.xlsx")
cat("\n✅ Success! Saved detailed topological tables to 'Topological_Analysis_Hubs_by_Species.xlsx'\n")

# ==============================================================================
# MASTER SCRIPT: CO-OCCURRENCE NETWORK ANALYSIS & TOPOLOGICAL ROLES (Zi-Pi)
# ==============================================================================

# ===
# 0. LOAD LIBRARIES ----
# ===
required_packages <- c("igraph", "dplyr", "ggplot2", "ggraph", "RColorBrewer", "scales", "ggrepel")
for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    install.packages(pkg)
    library(pkg, character.only = TRUE)
  }
}
cat("--- Libraries successfully loaded ---\n")

# Sanity check for the required input object
if (!exists("species_networks") || !is.list(species_networks)) {
  stop("ERROR: The object 'species_networks' is missing. Please run Part 3 first.")
} else {
  cat("✅ 'species_networks' object found in environment.\n")
}

# Ensure imagenes_cooc directory exists
if(!dir.exists("imagenes_cooc")) dir.create("imagenes_cooc")

# Ensure Figures directory exists
if(!dir.exists("Figues")) dir.create("Figures")
# ===
# 1. CORE FUNCTION: TOPOLOGICAL ROLES (Zi-Pi) ----
# ===
cat("\n--- Section 1: Calculating Zi and Pi metrics ---\n")

ZiPi_from_igraph <- function(net_graph, modularity_function = "cluster_louvain") {
  if (is.null(net_graph) || vcount(net_graph) < 2) return(NULL)
  
  # Module Detection
  net_abs_weights <- net_graph
  E(net_abs_weights)$weight <- abs(E(net_abs_weights)$weight)
  communities <- suppressWarnings(do.call(modularity_function, list(net_abs_weights)))
  
  nodes_data <- data.frame(
    ASV_ID = V(net_graph)$name,
    Module = communities$membership,
    ki = strength(net_graph, weights = abs(E(net_graph)$weight)),
    kis = 0.0, Pi = 0.0, Zi = 0.0
  )
  
  # Calculate Pi and kis
  for (i in 1:vcount(net_graph)) {
    node_i <- V(net_graph)[i]
    module_i <- nodes_data$Module[i]
    ki_i <- nodes_data$ki[i]
    
    if (ki_i == 0) next
    edges_i <- incident(net_graph, node_i)
    if (length(edges_i) == 0) next
    
    other_nodes_indices <- as.numeric(ends(net_graph, edges_i)[, 2])
    neighbor_modules <- communities$membership[other_nodes_indices]
    edge_weights <- abs(E(net_graph)$weight[edges_i])
    sum_by_module <- tapply(edge_weights, neighbor_modules, sum)
    
    kis_i <- sum_by_module[as.character(module_i)]
    nodes_data$kis[i] <- ifelse(is.na(kis_i), 0, kis_i)
    
    Pi_sum_sq <- sum((sum_by_module / ki_i)^2, na.rm = TRUE)
    nodes_data$Pi[i] <- 1 - Pi_sum_sq
  }
  
  # Calculate Zi
  nodes_data <- nodes_data %>%
    group_by(Module) %>%
    mutate(
      mean_kis = mean(kis, na.rm = TRUE),
      sd_kis = sd(kis, na.rm = TRUE),
      Zi = ifelse(sd_kis > 0, (kis - mean_kis) / sd_kis, 0)
    ) %>%
    ungroup() %>%
    select(ASV_ID, Module, Zi, Pi, kis)
  
  return(nodes_data)
}

# --- Build Master Features Table ---
all_features_list <- list()

for (sp in names(species_networks)) {
  current_network <- species_networks[[sp]]
  if (is.null(current_network) || vcount(current_network) == 0) next
  
  zi_pi_table <- ZiPi_from_igraph(current_network)
  
  if (!is.null(zi_pi_table)) {
    genus_name <- V(current_network)$Genus[match(zi_pi_table$ASV_ID, V(current_network)$name)]
    asv_name <- zi_pi_table$ASV_ID
    
    # Create Labels
    label_full <- paste(genus_name, asv_name, sep = "_")
    genus_clean <- genus_name
    
    label_full[is.na(genus_name) | genus_name == "Unclassified"] <- "Unclassified"
    genus_clean[is.na(genus_name) | genus_name == "Unclassified"] <- "Unclassified"
    
    full_features <- zi_pi_table %>%
      mutate(
        Species = sp,
        Genus = label_full,        # e.g., "Coxiella_ASV123"
        Genus_Clean = genus_clean, # e.g., "Coxiella"
        Strength = strength(current_network, weights = E(current_network)$weight),
        Betweenness = betweenness(current_network, weights = NA, normalized = TRUE)
      )
    
    all_features_list[[sp]] <- full_features
    cat(paste("✅ Topological roles computed for", sp, "\n"))
  }
}

complete_features_table <- bind_rows(all_features_list) %>%
  mutate(
    Role = case_when(
      Zi > 2.5 & Pi > 0.62 ~ "Network Hub",
      Zi > 2.5 & Pi <= 0.62 ~ "Module Hub",
      Zi <= 2.5 & Pi > 0.62 ~ "Connector",
      TRUE ~ "Peripheral"
    ),
    Role = factor(Role, levels = c("Network Hub", "Module Hub", "Connector", "Peripheral"))
  )

cat("✅ Section 1 Complete: Master feature table generated.\n")

# ===
# 2. DYNAMIC COLOR PALETTE GENERATION ----
# ===
cat("\n--- Section 2: Generating Vibrant Color Legend ---\n")

all_genera_global <- complete_features_table %>% pull(Genus_Clean) %>% unique() %>% sort()
n_genera <- length(all_genera_global)

color_palette_base <- unique(c(brewer.pal(9, "Set1"), brewer.pal(8, "Dark2")))

if (n_genera > length(color_palette_base)) {
  n_needed <- n_genera - length(color_palette_base)
  new_colors <- hcl.colors(n_needed, "Dynamic") 
  palette_colors <- sample(c(color_palette_base, new_colors), n_genera)
} else {
  palette_colors <- color_palette_base[1:n_genera]
}

genus_colors <- setNames(palette_colors, all_genera_global)

# Prepare dataframe for Legend Plot
color_df <- data.frame(Genus = names(genus_colors), Color = unname(genus_colors), stringsAsFactors = FALSE)

# Compute Luminance for text readability (White text for dark backgrounds, Black for light)
rgb_colors <- col2rgb(color_df$Color)
luminance <- (0.299 * rgb_colors[1,] + 0.587 * rgb_colors[2,] + 0.114 * rgb_colors[3,])
color_df$text_color <- ifelse(luminance < 128, "white", "black")

color_df <- color_df[order(color_df$Genus), ]
color_df$Genus <- factor(color_df$Genus, levels = color_df$Genus)

col_size <- ceiling(nrow(color_df) / 3) 
color_df$Group <- factor(rep(1:3, each = col_size)[1:nrow(color_df)], labels = c("Column 1", "Column 2", "Column 3"))

color_df <- color_df %>% group_by(Group) %>% mutate(pos_y = row_number()) %>% ungroup()

# Generate Legend Plot
legend_plot <- ggplot(color_df, aes(x = 1, y = pos_y)) + 
  geom_tile(aes(fill = Genus), color = "black", width = 1) + 
  scale_fill_manual(values = genus_colors, guide = "none") + 
  scale_y_reverse() + 
  geom_text(aes(label = Genus, color = text_color), x = 1, hjust = 0.5, vjust = 0.5, size = 3.0) + 
  scale_color_identity(guide = "none") +
  facet_wrap(~Group, ncol = 3, scales = "free_y") + 
  theme_minimal() +
  theme(
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA), 
    axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank(),
    strip.text = element_text(face = "bold", color = "black"),
    plot.title = element_text(hjust = 0.5, color = "black"), panel.spacing.x = unit(1.5, "lines")
  ) +
  labs(title = paste("Vibrant Color Palette for", n_genera, "Genera"))

ggsave("Figures/Color_Palette_Legend.png", plot = legend_plot, width = 10, height = 12, dpi = 600, bg = "white")
cat("✅ High-Res Color Legend saved to 'Figures/Color_Palette_Legend.png'\n")

# ===
# 3. 2D MODULAR NETWORK VISUALIZATION (GGRAPH) ----
# ===
cat("\n--- Section 3: Plotting 2D Modular Networks (600 DPI) ---\n")

for (sp_code in names(species_networks)) {
  cat(paste("  Processing network for:", sp_code, "...\n"))
  
  net_to_plot <- species_networks[[sp_code]]
  features_to_merge <- complete_features_table %>% filter(Species == sp_code)
  
  if (is.null(net_to_plot) || vcount(net_to_plot) == 0 || nrow(features_to_merge) == 0) {
    cat(paste("  Warning: Missing data for", sp_code, "- Skipping.\n"))
    next 
  }
  
  # Inject node attributes
  V(net_to_plot)$Genus <- features_to_merge$Genus[match(V(net_to_plot)$name, features_to_merge$ASV_ID)]
  V(net_to_plot)$Genus_Clean <- features_to_merge$Genus_Clean[match(V(net_to_plot)$name, features_to_merge$ASV_ID)]
  V(net_to_plot)$Role <- features_to_merge$Role[match(V(net_to_plot)$name, features_to_merge$ASV_ID)]
  V(net_to_plot)$LabelFont <- ifelse(V(net_to_plot)$Role == 'Peripheral', 'plain', 'bold')
  V(net_to_plot)$Strength_Size <- features_to_merge$Strength[match(V(net_to_plot)$name, features_to_merge$ASV_ID)]
  
  # Identify Hubs for subtitle
  hub_genera <- features_to_merge %>% filter(Role != 'Peripheral') %>% pull(Genus) %>% unique() %>% sort()
  subtitle_text <- if(length(hub_genera) > 0) paste("Hub Genera (Bold):", paste(hub_genera, collapse = ", ")) else "No hub genera identified."
  
  set.seed(123) 
  network_plot <- ggraph(net_to_plot, layout = 'fr', weights = NA) + 
    geom_edge_link(aes(color = Interaction, alpha = abs(correlation)), width = 0.5, show.legend = FALSE) +
    scale_edge_color_manual(values = c("Positive" = "blue", "Negative" = "red")) +
    geom_node_point(aes(color = Genus_Clean, size = Strength_Size), show.legend = FALSE) +
    scale_color_manual(values = genus_colors) + 
    scale_size_continuous(range = c(2, 10)) +
    
    # Label only non-peripheral nodes (Hubs & Connectors)
    geom_node_text(
      data = . %>% filter(Role != "Peripheral"), 
      aes(label = Genus, fontface = LabelFont),
      repel = TRUE, size = 3.0, color = "black", bg.color = "white", bg.r = 0.1, max.overlaps = 50 
    ) +
    theme_graph(base_family = 'sans') +
    labs(
      title = paste("Modular Network Structure for", sp_code, "(Colored by Genus)"),
      subtitle = subtitle_text
    )
  
  plot_filename <- paste0("imagenes_cooc/Network_Modular_Structure_", sp_code, ".png")
  ggsave(plot_filename, plot = network_plot, width = 10, height = 8, dpi = 600, bg = "white")
  cat(paste("  ✅ 2D network saved:", plot_filename, "\n"))
}

cat("\n================ ALL TASKS COMPLETED SUCCESSFULLY ================\n")

# ==============================================================================
# 5. 2D ARC PLOT VISUALIZATION (GGRAPH)
# ==============================================================================
cat("\n--- Section 5: Generating 2D Arc Plots (Adjustable Distance) ---\n")

for (sp_code in names(species_networks)) {
  cat(paste("  Processing Arc Plot for:", sp_code, "...\n"))
  
  net_to_plot <- species_networks[[sp_code]]
  features_to_merge <- complete_features_table %>% filter(Species == sp_code)
  
  if (is.null(net_to_plot) || vcount(net_to_plot) == 0 || nrow(features_to_merge) == 0) {
    cat(paste("  Warning: Missing data for", sp_code, "- Skipping.\n"))
    next
  }
  
  # Inject node attributes
  V(net_to_plot)$Genus <- features_to_merge$Genus[match(V(net_to_plot)$name, features_to_merge$ASV_ID)]
  V(net_to_plot)$Genus_Clean <- features_to_merge$Genus_Clean[match(V(net_to_plot)$name, features_to_merge$ASV_ID)]
  V(net_to_plot)$Strength_Size <- features_to_merge$Strength[match(V(net_to_plot)$name, features_to_merge$ASV_ID)]
  
  # Label distance multiplier (1.0 = on the node, 1.3 = 30% further out)
  label_distance_factor <- 1.3
  
  arc_plot <- ggraph(net_to_plot, layout = 'circle') + 
    geom_edge_arc(aes(color = Interaction, alpha = abs(correlation), width = abs(correlation)),
                  show.legend = FALSE, strength = 0.1) + 
    scale_edge_width_continuous(range = c(0.01, 1)) +
    scale_edge_color_manual(values = c("Positive" = "blue", "Negative" = "red")) +
    
    geom_node_point(aes(color = Genus_Clean, size = Strength_Size), show.legend = FALSE) +
    scale_size_continuous(range = c(3, 12)) +
    scale_color_manual(values = genus_colors) + 
    
    # Text Layer with adjusted x/y anchor points
    geom_node_text(
      aes(
        label = Genus, 
        angle = ifelse(x < 0, (atan2(y, x) * 180 / pi) + 180, (atan2(y, x) * 180 / pi)),
        x = x * label_distance_factor,
        y = y * label_distance_factor
      ),
      hjust = 0.5, vjust = 0.5, size = 2.5, color = "black", show.legend = FALSE
    ) +
    theme_graph() +
    labs(title = paste("Circular Network for", sp_code)) +
    coord_fixed() +
    expand_limits(x = c(-(label_distance_factor + 0.3), (label_distance_factor + 0.3)), 
                  y = c(-(label_distance_factor + 0.3), (label_distance_factor + 0.3))) 
  
  plot_filename <- paste0("imagenes_cooc/Network_ArcPlot_", sp_code, ".png")
  ggsave(plot_filename, plot = arc_plot, width = 10, height = 10, dpi = 600, bg = "white")
  cat(paste("  ✅ Arc Plot saved:", plot_filename, "\n"))
}

# ==============================================================================
# 6. 3D INTERACTIVE VISUALIZATION (THREEJS)
# ==============================================================================
cat("\n--- Section 6: Generating 3D Interactive Plots (threejs) ---\n")
library(threejs)
library(htmlwidgets)

for (sp_code in names(species_networks)) {
  cat(paste("  Processing 3D Plot for:", sp_code, "...\n"))
  
  net_to_plot <- species_networks[[sp_code]]
  features_to_merge <- complete_features_table %>% filter(Species == sp_code)
  
  if (is.null(net_to_plot) || vcount(net_to_plot) == 0 || nrow(features_to_merge) == 0) next 
  
  V(net_to_plot)$Genus <- features_to_merge$Genus[match(V(net_to_plot)$name, features_to_merge$ASV_ID)]
  V(net_to_plot)$Genus_Clean <- features_to_merge$Genus_Clean[match(V(net_to_plot)$name, features_to_merge$ASV_ID)]
  V(net_to_plot)$Strength <- features_to_merge$Strength[match(V(net_to_plot)$name, features_to_merge$ASV_ID)]
  
  V(net_to_plot)$size <- rescale(V(net_to_plot)$Strength, to = c(0.15, 2)) # size of bubbles
  
  node_colors <- genus_colors[V(net_to_plot)$Genus_Clean]
  node_colors[is.na(node_colors)] <- "#808080" # Gray for NAs
  V(net_to_plot)$color <- node_colors
  
  set.seed(123)
  layout_3d <- layout_with_fr(net_to_plot, dim = 3, weights = NA)
  
  graph_3d <- graphjs(
    net_to_plot, layout = layout_3d, vertex.color = V(net_to_plot)$color, 
    vertex.size = V(net_to_plot)$size, vertex.label = V(net_to_plot)$Genus, bg = "black"
  )
  
  html_filename <- paste0("Figures/Network_3D_Interactive_", sp_code, ".html")
  saveWidget(graph_3d, file = html_filename, selfcontained = TRUE)
  cat(paste("  ✅ 3D Interactive Plot saved:", html_filename, "\n"))
}

# ==============================================================================
# 7. ASV STATISTICAL REPORT GENERATION
# ==============================================================================
cat("\n--- Section 7: ASV Statistical Report Generation ---\n")
library(tidyr)
if(!dir.exists("datos_cooc")) dir.create("datos_cooc")

if (!exists("tick_data") || !exists("tabla_taxonomia_2")) {
  stop("ERROR: 'tick_data' or 'tabla_taxonomia_2' missing.")
}

tax_map <- tabla_taxonomia_2 %>%
  select(ASV_ID, Genus) %>%
  mutate(Genus = ifelse(is.na(Genus) | Genus == "", "Unclassified", Genus))

abundance_long <- tick_data %>%
  pivot_longer(cols = starts_with("ASV"), names_to = "ASV_ID", values_to = "Abundance") %>%
  left_join(tax_map, by = "ASV_ID") %>%
  mutate(Genero_ASV = paste(Genus, ASV_ID, sep = "_"), is_present = ifelse(Abundance > 0, 1, 0))

global_stats <- abundance_long %>%
  group_by(ASV_ID, Genus, Genero_ASV) %>%
  summarise(
    N_NGS_Present_Global = sum(is_present, na.rm = TRUE),
    Mean_Global = mean(Abundance, na.rm = TRUE),
    Variance_Global = var(Abundance, na.rm = TRUE),
    .groups = 'drop'
  )

species_stats_wide <- abundance_long %>%
  filter(species %in% c("Dm", "Hl", "Hp", "Hs", "Ir", "Rb")) %>%
  group_by(ASV_ID, Genus, Genero_ASV, species) %>%
  summarise(
    N_Present = sum(is_present, na.rm = TRUE),
    Total_Count = sum(Abundance, na.rm = TRUE),
    Mean = mean(Abundance, na.rm = TRUE),
    Variance = var(Abundance, na.rm = TRUE), 
    .groups = 'drop'
  ) %>%
  pivot_wider(
    id_cols = c(ASV_ID, Genus, Genero_ASV), names_from = species,
    values_from = c(N_Present, Total_Count, Mean, Variance), names_glue = "{species}_{.value}",
    values_fill = list(N_Present = 0, Total_Count = 0, Mean = 0)
  )

final_report_table <- global_stats %>%
  left_join(species_stats_wide, by = c("ASV_ID", "Genus", "Genero_ASV")) %>%
  select(ASV_ID, Genus, Genero_ASV, N_NGS_Present_Global, Mean_Global, Variance_Global, 
         starts_with("Dm"), starts_with("Hl"), starts_with("Hp"), starts_with("Hs"), starts_with("Ir"), starts_with("Rb")) %>%
  arrange(Genus, ASV_ID)

write.csv(final_report_table, "Tables/ASV_Statistical_Report.csv", row.names = FALSE, fileEncoding = "UTF-8")
cat("✅ ASV Statistical Report saved to 'Tables/ASV_Statistical_Report.csv'\n")

# ==============================================================================
# 8. STATISTICAL HEATMAPS (Kruskal-Wallis & Dunn's Test)
# ==============================================================================
cat("\n--- Section 8: Statistical Heatmaps ---\n")
library(pheatmap)
library(dunn.test)
library(rstatix)

# Normalization (Relative Abundance)
abundance_rel <- sweep(full_abundance_matrix, 1, rowSums(full_abundance_matrix), "/")
group_factor <- as.factor(metadata$species)

# --- Part A: Kruskal-Wallis Test (Overall Significance) ---
raw_kw_p_values <- numeric(ncol(abundance_rel))
names(raw_kw_p_values) <- colnames(abundance_rel)

for (i in 1:ncol(abundance_rel)) {
  asv_vector <- abundance_rel[, i]
  if (var(asv_vector) == 0 || length(unique(group_factor)) < 2) {
    raw_kw_p_values[i] <- 1
  } else {
    raw_kw_p_values[i] <- kruskal.test(asv_vector ~ group_factor)$p.value
  }
}

adjusted_kw_p_values <- p.adjust(raw_kw_p_values, method = "BH")
kw_significant_asvs <- names(adjusted_kw_p_values)[adjusted_kw_p_values < 0.05]

if (length(kw_significant_asvs) == 0) {
  stop("No ASVs were significant by Kruskal-Wallis. Halting heatmap generation.")
}

# Heatmap 1: Significant ASV Abundances
heatmap_matrix_t <- t(abundance_rel[, kw_significant_asvs, drop=FALSE])
annotation_col_df <- data.frame(Species = group_factor, row.names = colnames(heatmap_matrix_t))

pheatmap(heatmap_matrix_t, scale = "row", cluster_rows = TRUE, cluster_cols = TRUE,
         clustering_distance_rows = "euclidean", clustering_method = "complete",
         annotation_col = annotation_col_df, show_colnames = FALSE, show_rownames = TRUE,
         fontsize_row = 8, border_color = NA, 
         main = paste("Significant ASVs (Kruskal-Wallis BH < 0.05) -", length(kw_significant_asvs), "ASVs"),
         filename = "imagenes_cooc/Heatmap_Abundance_Significant_ASVs.png", width = 12, height = 10)

cat("✅ Heatmap 1 (Abundances) saved.\n")

# --- Part B: Pairwise Comparisons (Dunn's Test + Bonferroni) ---
all_dunn_results <- list()

for (asv_name in kw_significant_asvs) {
  asv_data <- abundance_rel[, asv_name]
  if (length(unique(asv_data)) < 2) next
  
  dunn_res <- dunn_test(data.frame(abundance = asv_data, group = group_factor),
                        abundance ~ group, p.adjust.method = "bonferroni")
  
  for (j in 1:nrow(dunn_res)) {
    comp_name <- paste0(dunn_res$group1[j], " - ", dunn_res$group2[j])
    all_dunn_results[[asv_name]][[comp_name]] <- dunn_res$p.adj[j]
  }
}

all_comparisons <- sort(unique(unlist(lapply(all_dunn_results, names))))
p_value_matrix <- matrix(NA, nrow = length(all_comparisons), ncol = length(kw_significant_asvs),
                         dimnames = list(all_comparisons, kw_significant_asvs))

for (asv_name in kw_significant_asvs) {
  for (comp_name in names(all_dunn_results[[asv_name]])) {
    p_value_matrix[comp_name, asv_name] <- all_dunn_results[[asv_name]][[comp_name]]
  }
}

# Create Significance Labels
sig_labels_matrix <- matrix("", nrow = nrow(p_value_matrix), ncol = ncol(p_value_matrix), dimnames = dimnames(p_value_matrix))
sig_labels_matrix[p_value_matrix < 0.001] <- "***"
sig_labels_matrix[p_value_matrix >= 0.001 & p_value_matrix < 0.01] <- "**"
sig_labels_matrix[p_value_matrix >= 0.01 & p_value_matrix < 0.05] <- "*"

# Log transform for color scale (handling 0s)
p_value_matrix[p_value_matrix == 0] <- min(p_value_matrix[p_value_matrix > 0], na.rm = TRUE) / 10
log_p_value_matrix <- -log10(p_value_matrix)

# Heatmap 2: Pairwise Significance with Asterisks
pheatmap(log_p_value_matrix, 
         cluster_rows = FALSE, cluster_cols = TRUE,
         display_numbers = sig_labels_matrix, # THIS ADDS THE ASTERISKS!
         fontsize_number = 12,
         color = colorRampPalette(c("white", "firebrick3"))(50),
         show_colnames = TRUE, show_rownames = TRUE,
         main = "Pairwise Comparisons (Dunn's Test, -log10 p.adj)\n* <0.05, ** <0.01, *** <0.001",
         filename = "imagenes_cooc/Heatmap_Pairwise_Dunn_Significance.png", width = 14, height = 8)

cat("✅ Heatmap 2 (Pairwise Significance) saved.\n")
cat("\n================ MASTER SCRIPT FULLY COMPLETED ================\n")

# ==============================================================================
# 9. ENHANCED HEATMAPS: GENUS LABELS & "WINNER" SPECIES
# ==============================================================================
cat("\n--- Section 9: Enhanced Heatmaps (Genus Labels & Dominant Species) ---\n")

# --- Part A: Rename X-Axis Labels (Genus + ASV) ---
cat("  Updating labels to include Genus...\n")

# We use the 'tax_map' created in Section 7 to match ASVs to their Genus
matched_tax <- tax_map[match(kw_significant_asvs, tax_map$ASV_ID), ]
clean_genus <- matched_tax$Genus

# Handle missing or empty Genus names
clean_genus[is.na(clean_genus) | clean_genus == ""] <- "Unclassified"

# Create the new labels: "Genus (ASV_ID)"
new_x_labels <- paste0(clean_genus, " (", kw_significant_asvs, ")")

# Assign these new labels to our existing matrices
colnames(log_p_value_matrix) <- new_x_labels
colnames(sig_labels_matrix) <- new_x_labels

# --- Part B: Generate Dunn's Heatmap with New Labels ---
cat("  Generating Enhanced Dunn's Heatmap...\n")

my_colors_pheatmap <- colorRampPalette(c("lightblue", "darkblue"))(100)

pheatmap(log_p_value_matrix,
         color = my_colors_pheatmap,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         labels_col = new_x_labels, 
         display_numbers = sig_labels_matrix,
         number_color = "black",
         fontsize_number = 8,
         fontsize_row = 10,
         fontsize_col = 8, 
         na_col = "grey90",
         border_color = "white",
         angle_col = 90, 
         main = paste("Pairwise Comparison (Dunn's Test)\n", length(kw_significant_asvs), "Significant ASVs"),
         filename = "Figures/Heatmap_Dunn_Test_Genus_Labels.png", 
         width = 14, height = 10)

cat("  ✅ Enhanced Dunn's Heatmap saved.\n")


# --- Part C: "Winner" Heatmap (Color by Dominant Species) ---
cat("  Calculating dominant species for 'Winner' Heatmap...\n")

unique_species <- unique(as.character(metadata$species))

# 1. Define Species Colors (Requested Palette)
my_species_colors <- c(
  "Dm" = "#a6cee3", 
  "Rb" = "#ee2c2c", 
  "Hs" = "#caff70", 
  "Hp" = "#fdbf6f", 
  "Hl" = "#b2df8a", 
  "Ir" = "#00ffff"  
)

# 2. Map species names to numbers for the matrix
species_to_number <- setNames(1:length(unique_species), unique_species)

# Initialize matrix with 0 (No Significance)
winner_matrix <- matrix(0,
                        nrow = length(all_comparisons),
                        ncol = length(kw_significant_asvs),
                        dimnames = list(all_comparisons, new_x_labels)) # Using the new labels here

# 3. Determine the "Winner" for significant comparisons
for (asv_name_index in 1:length(kw_significant_asvs)) {
  
  original_asv_name <- kw_significant_asvs[asv_name_index]
  new_label_name <- new_x_labels[asv_name_index]
  asv_data <- abundance_rel[, original_asv_name]
  
  for (comp_name in names(all_dunn_results[[original_asv_name]])) {
    p_adj <- all_dunn_results[[original_asv_name]][[comp_name]]
    
    # If significant, find out who has the higher mean
    if (!is.na(p_adj) && p_adj < 0.05) {
      groups <- strsplit(comp_name, " - ")[[1]]
      g1 <- groups[1]
      g2 <- groups[2]
      
      mean_g1 <- mean(asv_data[group_factor == g1], na.rm=TRUE)
      mean_g2 <- mean(asv_data[group_factor == g2], na.rm=TRUE)
      
      winner_name <- ifelse(mean_g1 > mean_g2, g1, g2)
      winner_matrix[comp_name, new_label_name] <- species_to_number[winner_name]
    }
  }
}

# 4. Prepare Heatmap Visualization Colors
# "white" is for 0 (Not Significant), followed by species colors in numeric order
palette_colors <- c("white", my_species_colors[names(species_to_number)])
my_breaks <- seq(-0.5, length(unique_species) + 0.5, by = 1)

# 5. Generate the "Winner" Heatmap
pheatmap(winner_matrix,
         color = palette_colors,
         breaks = my_breaks,
         legend_breaks = 0:length(unique_species),
         legend_labels = c("Non-Sig", names(species_to_number)),
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         display_numbers = sig_labels_matrix, 
         number_color = "black", 
         border_color = "grey80",
         fontsize_row = 10,
         fontsize_col = 8,
         angle_col = 90,
         main = "Dominant Species Heatmap (Who has significantly more?)\nColors indicate the species with higher abundance",
         filename = "imagenes_cooc/Heatmap_Dominant_Species_Winner.png",
         width = 14, height = 10)

cat("  ✅ Dominant Species 'Winner' Heatmap saved.\n")
cat("\n================ SECTIONS 8 & 9 COMPLETELY FINISHED ================\n")


