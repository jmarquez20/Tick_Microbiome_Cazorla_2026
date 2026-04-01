Tick Bacteriome Analysis - Sierra de Cazorla
This repository contains the data and analytical workflows for the study of the bacteriome in ticks collected from the Sierra de Cazorla Natural Park (Spain). The project aims to characterize the microbial diversity and its relationship with environmental and host-related factors.

Repository Structure
data/: 
File TICK_GEO_articulo.pdf. Contains the capture metadata (ID,NGS, Orden_R, X.ilumina, Loc_code, X_UTM, Y_UTM, Altitude, date, specie, sex).
scripts/:
Cazorla_Microbiome_Part1.R Pre-processing and merging metadata with sequencing counts.
Cazorla_Microbiome_Part2.R: Analysis of microbial richness and community composition.
Cazorla_Microbiome_Part3: Identification of key taxa associated with specific metadata variables.
Requirements
To run the scripts, you will need R (version 4.5.2 or higher) and the following libraries:
phyloseq: For microbiome data handling.
ggplot2: For data visualization.
vegan: For ecological statistics.
DESeq2 or ANCOM-BC: For differential abundance testing.
You can install the dependencies using:
R
install.packages(c("ggplot2", "vegan", "dplyr"))
# Bioconductor packages
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("phyloseq", "DESeq2"))
Methodology
The analysis follows a standard microbial ecology pipeline:
Metadata Integration: Linking field capture data with taxonomic tables.
Alpha Diversity: Calculating Shannon and Chao1 indices to measure intra-sample diversity.
Beta Diversity: Using PCoA/NMDS plots based on Bray-Curtis or Unifrac distances.
Taxonomic Profiling: Visualizing the relative abundance of bacterial phyla and genera.

Usage
Clone the repository:
Bash
git clone https://github.com/jmarquez20/tick-bacteriome-cazorla.git

Execute the scripts in numerical order to reproduce the results.
Contact
For any questions regarding the code or data, please contact:
Name: Francisco J. Marquez
Email: jmarquez@ujaen.es
Institution: Universidad de Jaen
