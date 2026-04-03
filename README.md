# Overview

RNA Velocity Module is designed for analyzing RNA velocity in single-cell RNA-Seq data. It generates spliced and unspliced count matrices from cellranger output and use it alongside Seurat-analyzed data to compute and visualize cellular differentiation trajectories, fate probabilities, and transition dynamics.

### Key Use Cases:

- **[RNA Velocity Analysis]**: Compute RNA velocity to infer cell state transitions and differentiation trajectories
- **[Fate Mapping]**: Identify terminal cell states and calculate fate probabilities for each cell
- **[Trajectory Analysis]**: Visualize developmental paths using PAGA graphs and transition matrices
- **[Condition Comparison]**: Compare velocity patterns and lineage trajectories across experimental conditions

---

## Features

- **Integrated Workflow**: Seamlessly merges Seurat h5ad objects with velocyto loom files based on matching barcodes
- **Multi-Sample Support**: Processes multiple samples simultaneously while maintaining sample identity and metadata
- **Advanced Velocity Computation**: Implements scVelo's dynamical, stochastic, and steady-state velocity models
- **CellRank Integration**: Computes terminal states, fate probabilities, and lineage trajectories using CellRank
- **Condition-Based Analysis**: Splits analysis by experimental conditions for comparative studies
- **Interactive Visualization**: Web-based Shiny application for exploring velocity embeddings, PAGA graphs, and fate probabilities
- **Flexible Export**: Download plots in multiple formats (PDF, SVG, PNG) for publication-ready figures
- **Batch Processing**: Nextflow-based pipeline for automated, reproducible analysis at scale

---

## Interactive Visualization App

The pipeline includes a Shiny-based web application (`app9.py`) for interactive exploration of results.

### App Features:

#### **1. Velocity Visualization Tab**
- Stream plots showing velocity flow
- Arrow plots for directional velocity vectors
- Velocity graph visualization
- Customizable by cluster filtering and embedding type (UMAP, t-SNE, PCA)

#### **2. PAGA Trajectory Tab**
- PAGA (Partition-based Graph Abstraction) trajectory graphs
- Cluster-level connectivity and transition strengths
- Interactive threshold adjustment

#### **3. Terminal & Root States Tab**
- Identification of differentiation endpoints and progenitor states
- Fate probability heatmaps
- Terminal state visualization on embeddings

#### **4. Fate Probabilities Tab**
- Individual fate probability plots for each terminal state
- Condition-specific fate mapping
- Downloadable plots in PDF/SVG formats

#### **5. Transition Analysis Tab**
- Cluster-to-cluster transition matrices
- Source-to-target transition detailed analysis
- Transition probability heatmaps

#### **6. Condition Comparisons Tab**
- Side-by-side condition distribution plots
- Log-odds visualization for differential fate analysis
- Statistical comparison of trajectories between conditions

#### **7. Gene Analysis Tab**
- Phase portraits for individual genes
- Velocity vs expression correlation
- Gene-specific dynamics visualization

#### **8. Cell Cycle Tab**
- Cell cycle phase scoring
- S-phase and G2M-phase score distributions
- Cell cycle effects on velocity

---