#⭐Hsctime

Hsctime is an R package that integrates Monocle3 pseudotime and UCell gene set scoring to evaluate pathway activity dynamics along differentiation/activation trajectories, with a user-friendly interface for one-click visualization.
It is designed for single-trajectory cell populations (e.g., hepatic stellate cell activation from quiescent to activated states, fibroblast activation, etc.).

##⭐Features

Custom GMT support: read_gmt()

UCell scoring on Monocle3 CellDataSet: ucell_score_from_gmt_on_cds()

Trajectory-based trend visualization: plot_gmt_trends() (supports all/selected sets, faceting, long-format export)

Windows-friendly: automatic SnowParam parallelization with progress indication

###🚦Note: Current version focuses on clearly defined trajectories (e.g., HSC, fibroblasts). Complex branching lineages (such as T cells or myeloid cells) are under active optimization.

##⭐Installation

Dependencies: R (≥ 4.2), monocle3, Seurat, UCell, Matrix, dplyr, ggplot2.

Install via remotes (or devtools):

```
# install.packages("remotes")
remotes::install_github("YOUR_GITHUB_ID/Hsctime")
```
##⭐Example Workflow
```
# =========================================
# Hsctime demo: Monocle3 pseudotime + GMT pathway scoring and trend visualization
# Input: a Monocle3 CellDataSet with pseudotime
# Dependencies: Hsctime, monocle3, Seurat, Matrix, dplyr, ggplot2
# =========================================

suppressPackageStartupMessages({
  library(Matrix)
  library(dplyr)
  library(ggplot2)
  library(Seurat)
  library(monocle3)
  library(Hsctime)   # read_gmt / ucell_score_from_gmt_on_cds / plot_gmt_trends
})

# Paths (please modify)
cds_dir    <- "PATH/TO/cds_monocle3_dir"
gmt_file   <- "PATH/TO/XX_PTMs.gmt"
out_dir    <- "outputs/hsctime_demo"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# 1) Load cds
cds <- load_monocle_objects(cds_dir)

# 2) Check pseudotime
stopifnot(!is.null(pseudotime(cds)))

# 3) Read GMT and compute UCell scores
gmt <- read_gmt(gmt_file)
scores <- ucell_score_from_gmt_on_cds(
  cds, gmt,
  min_genes = 3,
  ncores    = 8,
  progress  = TRUE
)
saveRDS(scores, file.path(out_dir, "hsctime_scores_from_gmt.rds"))

# 4) Plot trends
p_all <- plot_gmt_trends(cds, scores, facet_ncol = 2)
ggsave(file.path(out_dir, "XX_PTMs_trends_all.pdf"), p_all, width = 10, height = 6)

p_sub <- plot_gmt_trends(cds, scores, sets = c("XX_PATHWAY_A","XX_PATHWAY_B"))
ggsave(file.path(out_dir, "XX_PTMs_trends_subset.pdf"), p_sub, width = 8, height = 5)

# 5) Export long-format table
trend_df <- attr(p_all, "data")
if (!is.null(trend_df)) {
  write.csv(trend_df, file.path(out_dir, "XX_PTMs_trends_all_long.csv"), row.names = FALSE)
}

```
##⭐Input and Output

###Input

cds: Monocle3 CellDataSet with computed pseudotime(cds)

GMT: custom gene set file (tab-delimited, GSEA-compatible format)

###Output

Seurat object with scores: hsctime_scores_from_gmt.rds

Trajectory trend plots: PDF/PNG

Long-format tables for statistics or secondary visualization: *_long.csv

Additional visualization utilities are under development

##⭐FAQ

###Q1: Can it run in parallel on Windows?
Yes. ucell_score_from_gmt_on_cds() automatically uses SnowParam on Windows and provides progress messages. Use ncores to control threads.

###Q2: Error: pseudotime is NULL?
Please complete learn_graph() and order_cells() in Monocle3 to ensure pseudotime(cds) is available.

###Q3: No gene hits in GMT file?
Check the gene naming convention (Symbol vs Ensembl). You may relax min_genes, or inspect/clean the GMT file in Excel.
The GMT must strictly follow the GSEA website format (tab-delimited). The Hsctime package also provides utilities to reformat GMT files if needed.

##⭐Citation & Acknowledgments

If Hsctime contributes to your research, please cite this GitHub repository in your methods.

This project is inspired by and depends on the Monocle3, UCell, and Seurat ecosystems.

Special thanks to Prof. Liang Deng and Dr. Shan Li from the Department of Gastroenterology, The First Affiliated Hospital of Chongqing Medical University, for their guidance and support.
![7979ce55900cb2140210aca82330d15e](https://github.com/user-attachments/assets/5c491934-3d89-4c5f-bcfb-32991c1b073b)

##⭐
I will continue to develop more aesthetically pleasing visualizations in future updates, and suggestions are always welcome.
