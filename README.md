# Bee Urbanisation – Urban Affinity and Ecological Traits

## Overview
This repository contains an R workflow to investigate the relationship between bee species and urban environments in Europe, focusing on urban affinity, habitat breadth and temporal changes, as well as their ecological and phylogenetic drivers.

**Associated publication:**

Title: To be added

Authors: To be added

Journal: To be added

Year: To be added

DOI: To be added

Repository: To be added

## Workflow

The script is organised into seven main modules:

### 0 – Environment Preparation
- Install and load required R packages.
- Set up the working directory and output folders.

### 1 – Raw Data
- Download European bee occurrence records from GBIF.
- Clean and filter records based on taxonomic identification, location and date.
- Remove rare species and high-altitude records.

### 2 – Land Use and Urban Affinity
- Extract built-up land cover around occurrence records.
- Calculate species-level urban affinity, urban breadth and urban preference.
- Assess temporal changes in urban affinity.

### 3 – Bee Traits
- Import and standardise ecological and morphological traits.
- Classify species according to sociality, nesting, lecty, voltinism and body size.

### 4 – Descriptive Plots
- Generate distribution maps and descriptive statistics.
- Visualise urban metrics across genera and families.
- Explore correlations among ecological traits and urban metrics.

### 5 – Phylogenetic Models
- Prepare and visualise the phylogenetic tree.
- Fit phylogenetic models to investigate the drivers of urban metrics.
- Reconstruct ancestral states and generate model plots.

### 6 – Statistical Models
- Fit stepwise linear models to identify predictors of urban metrics.
- Compare urban metrics between parasites and their hosts.
- Test differences among bee families using ANOVA and post-hoc comparisons.

## Required Files

The following files must be available in the working directory:

- **bee_traits.csv** – Available at the referenced publication
- **Final-dataset.xlsx** – Final species-level dataset, including ecological traits and urban metrics (with a `Parasites` sheet).
- **Tree.nwk** – Phylogenetic tree used for phylogenetic analyses.

GBIF credentials are also required to download occurrence records.

## Output

The script automatically creates three folders:

- `rawdata/` – Downloaded, cleaned and processed datasets.
- `figures/` – Distribution maps, descriptive plots and model visualisations.
- `results/` – Statistical and modelling outputs.

## Requirements

The workflow uses several R packages, including:

- **Data handling:** `tidyverse`, `dplyr`, `readxl`, `openxlsx`
- **Occurrence data:** `rgbif`
- **Spatial analyses:** `terra`, `sf`, `geodata`, `rnaturalearth`, `exactextractr`
- **Phylogenetic analyses:** `ape`, `phylolm`, `phytools`
- **Visualisation:** `ggplot2`, `viridis`, `corrplot`

All required packages are installed automatically in Section 0.

## Contact
a.ferrari.research@gmail.com

## Citation
Please cite:
