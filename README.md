Tick Bacteriome Analysis - Sierra de Cazorla
This repository contains the data and analytical workflows for the study of the bacteriome in ticks collected from the Sierra de Cazorla Natural Park (Spain). The project aims to characterize the microbial diversity and its relationship with environmental and host-related factors.

## Associated Publication

If you use the scripts, workflows, or datasets from this repository, please cite our published paper:

> **Beyond Dominant Symbionts: Low-Abundance Taxa Govern Microbial Network Topology in Sympatric Ticks**  
> F.J. Márquez, Y. Perez-Llano, S.A. Sánchez-Carrión, M. De Rojas, & A. Caruz.  
> *Microbial Ecology* **89**, 189 (2026).  
> **DOI:** [10.1007/s00248-026-02842-y](https://doi.org/10.1007/s00248-026-02842-y) | **PMID:** [42474711](https://pubmed.ncbi.nlm.nih.gov/42474711/)

---

## Data Availability

All raw sequence reads and associated environmental metadata generated in this study have been deposited in the NCBI Short Read Archive (SRA) / BioProject database.

* **BioProject Accession:** [`PRJNA1544814`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1544814)
* **Submission ID:** `SUB16538299`
* **Direct Repository Link:** [https://www.ncbi.nlm.nih.gov/bioproject/1544814](http://www.ncbi.nlm.nih.gov/bioproject/1544814)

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
