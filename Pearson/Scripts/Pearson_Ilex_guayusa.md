Pearson correlation between antioxidant assays and quantification in
*Ilex guayusa*
================
Gabriela Salazar, Thomas Garzón
2025-08-19

- [Introduction](#introduction)
- [Objectives](#objectives)
- [Basic Pearson computation
  (assays)](#basic-pearson-computation-assays)
- [Simple heatmap of correlations among
  assays](#simple-heatmap-of-correlations-among-assays)
- [Metabolites](#metabolites)
  - [Packages for the metabolites
    section](#packages-for-the-metabolites-section)
  - [Data import (metabolites and
    assays)](#data-import-metabolites-and-assays)
  - [Name normalization and column
    checks](#name-normalization-and-column-checks)
  - [Aggregation: group mean for
    metabolites](#aggregation-group-mean-for-metabolites)
  - [Metabolite–assay correlations and heatmap (metabolites ×
    assays)](#metaboliteassay-correlations-and-heatmap-metabolites--assays)
  - [Heatmap with pheatmap and Class
    annotation](#heatmap-with-pheatmap-and-class-annotation)
  - [Reordering by Family and heatmap without
    dendrograms](#reordering-by-family-and-heatmap-without-dendrograms)
  - [Heatmap with Family colors and saving
    utilities](#heatmap-with-family-colors-and-saving-utilities)
- [Biplot](#biplot)
  - [Loadings biplot (PCA) for assays vs
    metabolites](#loadings-biplot-pca-for-assays-vs-metabolites)

## Introduction

This notebook quantifies and visualizes **Pearson correlations** among
antioxidant assays (TPC, TFC, DPPH, α-glucosidase) and subsequently
extends the analysis to **metabolites aggregated by group** in *Ilex
guayusa*. It builds tables annotated with statistical significance and
**heatmaps** to facilitate interpretation of association patterns and
magnitudes; finally, it produces a **loadings biplot** (PCA) to jointly
position metabolites and assays.

## Objectives

1.  Estimate the **correlation matrix (r)** and **p-values** among
    antioxidant assays and report it with significance notation.  
2.  Visualize the associations using **heatmaps** with color coding and
    annotated labels.  
3.  Compute **metabolite–assay correlations** at the group level and
    represent their patterns.  
4.  Incorporate **taxonomic/chemical annotations** (Class/Family) into
    the heatmaps.  
5.  Explore the **multivariate structure** with a **loadings biplot**
    (PCA) contrasting assay variables versus metabolites.

------------------------------------------------------------------------

## Basic Pearson computation (assays)

**Purpose.** Load assay data, select quantitative variables, compute
Pearson’s r and p-values with `Hmisc::rcorr`, and format an annotated
table with stars (p\<0.05, p\<0.01).

``` r
# Install packages if not yet installed:
# install.packages(c("readxl", "Hmisc"))

library(readxl)  # to read Excel files
library(Hmisc)   # for rcorr(), which computes correlations and p-values
```

    ## 
    ## Adjuntando el paquete: 'Hmisc'

    ## The following objects are masked from 'package:base':
    ## 
    ##     format.pval, units

``` r
ppath <- "../ANOVA"


# Read the "PEARSON" sheet from the Excel file
ruta_archivo <- "../Data/PEARSON.xlsx"
datos <- read_excel(ruta_archivo, sheet = 1)

# Select only the numeric columns of interest
variables <- c("TPC", "TFC", "DPPH", "ABTS", "α-glucosidase")
df <- datos[variables]

# Compute the correlation matrix and p-values
resultado <- rcorr(as.matrix(df), type = "pearson")
matriz_correl <- resultado$r    # correlation coefficients
matriz_p     <- resultado$P    # associated p-values

# Function to add stars according to significance level
agrega_estrellas <- function(p) {
  ifelse(p < 0.01, "**",
         ifelse(p < 0.05, "*", ""))
}

# Build a character matrix with coefficients and stars
matriz_formateada <- matrix(nrow = nrow(matriz_correl), ncol = ncol(matriz_correl))
for (i in seq_len(nrow(matriz_correl))) {
  for (j in seq_len(ncol(matriz_correl))) {
    # Include coefficient with three decimals and stars by p-value
    matriz_formateada[i, j] <- sprintf("%.3f%s", matriz_correl[i, j], agrega_estrellas(matriz_p[i, j]))
  }
}
rownames(matriz_formateada) <- colnames(matriz_formateada) <- variables

# Show the table
print(as.data.frame(matriz_formateada))
```

    ##                   TPC     TFC    DPPH    ABTS α-glucosidase
    ## TPC           1.000NA   0.413   0.184 0.982**        -0.293
    ## TFC             0.413 1.000NA   0.310   0.452        -0.677
    ## DPPH            0.184   0.310 1.000NA   0.341        -0.365
    ## ABTS          0.982**   0.452   0.341 1.000NA        -0.349
    ## α-glucosidase  -0.293  -0.677  -0.365  -0.349       1.000NA

## Simple heatmap of correlations among assays

**Purpose.** Display the correlation matrix among assays in a heatmap
with annotations (coefficients + significance), using the lower triangle
to avoid duplicate visuals.

``` r
# ---- Correlation heatmap (simple and reproducible) --------------------------
# Required packages (install if needed):
# install.packages(c("ggplot2","dplyr","tidyr"))

library(ggplot2)
library(dplyr)
```

    ## 
    ## Adjuntando el paquete: 'dplyr'

    ## The following objects are masked from 'package:Hmisc':
    ## 
    ##     src, summarize

    ## The following objects are masked from 'package:stats':
    ## 
    ##     filter, lag

    ## The following objects are masked from 'package:base':
    ## 
    ##     intersect, setdiff, setequal, union

``` r
library(tidyr)

# Take r and p matrices from your `resultado` object
R  <- resultado$r[variables, variables, drop = FALSE]
P  <- resultado$P[variables, variables, drop = FALSE]

# (Optional) use only the lower triangle to avoid duplicates:
mask_upper <- upper.tri(R, diag = FALSE)
R[mask_upper] <- NA
P[mask_upper] <- NA

# Convert to long format for ggplot
df_long <- as.data.frame(R) |>
  mutate(var1 = rownames(R)) |>
  pivot_longer(-var1, names_to = "var2", values_to = "r") |>
  left_join(
    as.data.frame(P) |>
      mutate(var1 = rownames(P)) |>
      pivot_longer(-var1, names_to = "var2", values_to = "p"),
    by = c("var1","var2")
  ) |>
  # remove NAs from the upper triangle
  filter(!is.na(r)) |>
  # Label: coefficient with 2 decimals + stars by p-value
  mutate(sig = case_when(
           p < 0.01 ~ "**",
           p < 0.05 ~ "*",
           TRUE     ~ ""
         ),
         label = sprintf("%.2f%s", r, sig),
         # If you prefer comma as decimal separator:
         label = gsub("\\.", ",", label))

# Optional order: keep the order in `variables`
df_long$var1 <- factor(df_long$var1, levels = rev(variables))
df_long$var2 <- factor(df_long$var2, levels = variables)

# Plot
ggplot(df_long, aes(var2, var1, fill = r)) +
  geom_tile(color = "grey85", linewidth = 0.3) +
  geom_text(aes(label = label), size = 3.8) +
  scale_fill_gradient2(
    limits = c(-1, 1), midpoint = 0,
    low = "#2B6CB0", mid = "white", high = "#E53E3E",
    name = "r of Pearson"
  ) +
  labs(x = NULL, y = NULL, title = "Correlation matrix (Pearson)") +
  coord_fixed() +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(face = "bold", hjust = 0.5)
  )
```

![](Pearson_Ilex_guayusa_files/figure-gfm/unnamed-chunk-2-1.png)<!-- -->

``` r
# (Optional) save to file
# ggsave("heatmap_pearson.png", width = 6, height = 5, dpi = 300)
# ggsave("heatmap_pearson.pdf", width = 6, height = 5, dpi = 300)
```

# Metabolites

## Packages for the metabolites section

**Purpose.** Load the packages required for reading, transforming, and
visualizing metabolite and assay data.

``` r
# ---- Packages ----
# install.packages(c("readxl","dplyr","tidyr","purrr","ggplot2"))
library(readxl)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
```

## Data import (metabolites and assays)

**Purpose.** Import metabolite matrices (with replicates per group) and
assay matrices (group means/values), making sure paths and sheet names
are correct.

``` r
# ---- 1) DATA IMPORT ----
# Metabolites with replicates per group
ruta_metab <- "../Data/Muestras_MetaboAnalyst_KMGC_ARTICULO_INGLES.xlsx"
# Adjust the sheet name if different:
metab_raw <- read_excel(ruta_metab, sheet = 2)

# Assays already averaged by group (or with 1 value/group)
ruta_ens  <- "../Data/PEARSON.xlsx"
ensayos   <- read_excel(ruta_ens, sheet = "PEARSON")
```

## Name normalization and column checks

**Purpose.** Inspect and detect key columns (metabolite, group,
abundance) and standardize names in both datasets. Throw informative
errors if expected columns are missing.

``` r
# --- Quick inspection of discovered column names ---
cat("\nColumns in 'METABOLITOS':\n"); print(names(metab_raw))
```

    ## 
    ## Columns in 'METABOLITOS':

    ## [1] "Metabolites" "Group"       "ubicación"   "Edad"        "Abundance"  
    ## [6] "Metabolite"  "Family"      "clase"       "Subclass"

``` r
cat("\nColumns in 'PEARSON':\n");     print(names(ensayos))
```

    ## 
    ## Columns in 'PEARSON':

    ## [1] "group"         "ubicacion"     "edad"          "TPC"          
    ## [5] "TFC"           "DPPH"          "α-glucosidase" "ABTS"

``` r
# --- Helper to find the 1st column matching a set of patterns ---
find_first_col <- function(df, patterns) {
  nm <- names(df)
  hits <- unique(unlist(lapply(patterns, function(p) grep(p, nm, ignore.case = TRUE, value = TRUE))))
  if (length(hits) == 0) return(NA_character_)
  hits[1]
}

# --- Detect likely names in METABOLITOS ---
col_metabolito <- find_first_col(metab_raw, c("^metab", "compound", "name", "feature"))
col_grupo      <- find_first_col(metab_raw, c("^grupo$", "group", "trat", "ubic", "site", "loca", "edad", "age"))
col_abund      <- find_first_col(metab_raw, c("abund", "intens", "area", "peak", "height", "response", "value"))

# Helpful message if something is missing
if (is.na(col_metabolito) || is.na(col_grupo) || is.na(col_abund)) {
  stop(paste0(
    "Could not detect all required columns in METABOLITOS.\n",
    "Detected -> metabolito: ", col_metabolito, 
    " | grupo: ", col_grupo, 
    " | abundancia: ", col_abund, 
    "\nReview the printed names above and adjust patterns if needed."
  ))
}

# --- Rename to the standard names used by the pipeline ---
metab_raw <- metab_raw %>%
  rename(
    metabolito = !!sym(col_metabolito),
    grupo      = !!sym(col_grupo),
    abundancia = !!sym(col_abund)
  )

# --- Normalize expected names in assays ---
# Detect/ensure the 'grupo' column and the assay columns
col_grupo_ens <- find_first_col(ensayos, c("^grupo$", "group"))
if (is.na(col_grupo_ens)) stop("In 'PEARSON' I cannot find a group column (grupo/group).")

ensayos <- ensayos %>%
  rename(grupo = !!sym(col_grupo_ens))

# Try to map assay names to the expected ones
mapa_ens <- c("ABTS"="ABTS","DPPH"="DPPH","TPC"="TPC","TFC"="TFC",
              "α-glucosidase"="α-glucosidase")
# For each expected one, if missing, try to find a similar name
for (dest in names(mapa_ens)) {
  if (!dest %in% names(ensayos)) {
    cand <- find_first_col(ensayos, c(dest, tolower(dest), toupper(dest)))
    if (!is.na(cand)) ensayos <- ensayos %>% rename(!!dest := !!sym(cand))
  }
}
# Final check
faltan <- setdiff(names(mapa_ens), names(ensayos))
if (length(faltan) > 0) {
  stop(paste0("In 'PEARSON' the following assay columns are missing: ", paste(faltan, collapse=", "),
              ". Review the printed names above."))
}

cat("\nStandardization OK. Using columns:\n")
```

    ## 
    ## Standardization OK. Using columns:

``` r
cat("METABOLITOS -> metabolito:", col_metabolito, 
    "| grupo:", col_grupo, 
    "| abundancia:", col_abund, "\n")
```

    ## METABOLITOS -> metabolito: Metabolites | grupo: Group | abundancia: Abundance

``` r
cat("PEARSON -> grupo +", paste(names(mapa_ens), collapse=", "), "\n")
```

    ## PEARSON -> grupo + ABTS, DPPH, TPC, TFC, α-glucosidase

## Aggregation: group mean for metabolites

**Purpose.** Average metabolite abundances per group to obtain a
consistent matrix (metabolite × group) that can be correlated with the
assays.

``` r
# ---- 2) GROUP MEAN FOR METABOLITES ----
metab_grp <- metab_raw %>%
  group_by(metabolito, grupo) %>%
  summarise(abund_mean = mean(abundancia, na.rm = TRUE), .groups = "drop")
```

## Metabolite–assay correlations and heatmap (metabolites × assays)

**Purpose.** Join group-level mean abundances with assays; for each
metabolite, compute r and p versus each assay; build `R_mat` and `P_mat`
and visualize an annotated heatmap (coefficient + stars), ordering
metabolites by mean \|r\|.

``` r
# Sanity check: you should have 6 rows per metabolite (A0…C1)
# count(metab_grp, metabolito)  # optional

# If your assays have replicates per group rather than means:
# ensayos <- ensayos %>% group_by(grupo) %>% summarise(across(c(ABTS,DPPH,TPC,TFC,α-glucosidase), mean, na.rm=TRUE), .groups="drop")

# ---- 3) MERGE BY GROUP AND COMPUTE CORRELATIONS ----
ens_cols <- c("ABTS","DPPH","TPC","TFC","α-glucosidase")

# Join by 'grupo' to align points (n = 6 for each correlation)
joined <- metab_grp %>%
  dplyr::left_join(
    dplyr::select(ensayos, grupo, dplyr::all_of(ens_cols)),
    by = "grupo"
  )

# Function returning r and p for y (abund_mean) vs each assay
corr_one_metab <- function(df_metab) {
  y <- df_metab$abund_mean
  map_dfr(ens_cols, function(x) {
    xvec <- df_metab[[x]]
    # cor.test requires >=3 non-NA pairs; here we expect 6
    ct <- suppressWarnings(cor.test(xvec, y, method = "pearson"))
    tibble(ensayo = x, r = unname(ct$estimate), p = ct$p.value)
  })
}

corr_tbl <- joined %>%
  group_by(metabolito) %>%
  group_modify(~ corr_one_metab(.x)) %>%
  ungroup()

# Build r and p matrices (rows: metabolites; columns: assays)
R_mat <- corr_tbl %>%
  select(metabolito, ensayo, r) %>%
  pivot_wider(names_from = ensayo, values_from = r) %>%
  as.data.frame()
rownames(R_mat) <- R_mat$metabolito; R_mat$metabolito <- NULL
P_mat <- corr_tbl %>%
  select(metabolito, ensayo, p) %>%
  pivot_wider(names_from = ensayo, values_from = p) %>%
  as.data.frame()
rownames(P_mat) <- P_mat$metabolito; P_mat$metabolito <- NULL

# ---- 4) HEATMAP (metabolites × assays) with r and stars ----
# Long format
df_hm <- R_mat %>%
  mutate(metabolito = rownames(R_mat)) %>%
  pivot_longer(-metabolito, names_to = "ensayo", values_to = "r") %>%
  left_join(
    P_mat %>% mutate(metabolito = rownames(P_mat)) %>%
      pivot_longer(-metabolito, names_to = "ensayo", values_to = "p"),
    by = c("metabolito","ensayo")
  ) %>%
  mutate(sig = case_when(p < 0.01 ~ "**",
                         p < 0.05 ~ "*",
                         TRUE     ~ ""),
         label = sprintf("%.2f%s", r, sig))

# Optional order: assays in desired order and metabolites by mean |r|
df_hm$ensayo <- factor(df_hm$ensayo, levels = ens_cols)
metab_order <- df_hm %>% group_by(metabolito) %>% summarise(m = mean(abs(r), na.rm=TRUE)) %>%
  arrange(desc(m)) %>% pull(metabolito)
df_hm$metabolito <- factor(df_hm$metabolito, levels = rev(metab_order))

ggplot(df_hm, aes(ensayo, metabolito, fill = r)) +
  geom_tile(color = "grey85", linewidth = 0.3) +
  geom_text(aes(label = label), size = 3.5) +
  scale_fill_gradient2(limits = c(-1,1), midpoint = 0,
                       low = "#2B6CB0", mid = "white", high = "#E53E3E",
                       name = "r (Pearson)") +
  labs(x = NULL, y = NULL,
       title = "Correlación (metabolitos vs. ensayos) a nivel de grupo") +
  coord_fixed() +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(face = "bold", angle = 45, hjust = 1),
        plot.title = element_text(face = "bold", hjust = 0.5))
```

![](Pearson_Ilex_guayusa_files/figure-gfm/unnamed-chunk-7-1.png)<!-- -->

``` r
# (Optional) save file
# ggsave("heatmap_metabolitos_ensayos.png", width = 7, height = 10, dpi = 300)
```

## Heatmap with pheatmap and Class annotation

**Purpose.** Generate a clustered heatmap (by correlation) using
`pheatmap`, incorporating a Class annotation and significance labels,
with adaptive sizes.

``` r
#install.packages("pheatmap") # if needed
library(pheatmap)
library(dplyr)

# --- If your matrices came with 'glucosidase' and you now want 'α-glucosidase', rename:
colnames(R_mat) <- sub("^glucosidase$", "α-glucosidase", colnames(R_mat))
colnames(P_mat) <- sub("^glucosidase$", "α-glucosidase", colnames(P_mat))

# --- Ensure column order:
ens_cols <- c("ABTS","DPPH","TPC","TFC","α-glucosidase")
R_mat <- R_mat[, ens_cols, drop = FALSE]
P_mat <- P_mat[, ens_cols, drop = FALSE]

# --- Labels with stars (p<0.05 = *, p<0.01 = **) ---
num_lab <- sprintf("%.2f", as.matrix(R_mat))
sig_mat <- ifelse(P_mat < 0.01, "**", ifelse(P_mat < 0.05, "*", ""))
num_lab <- matrix(paste0(num_lab, sig_mat), nrow = nrow(R_mat), dimnames = dimnames(R_mat))

# --- Class annotation (make sure 'clase' exists in metab_raw) ---
fila_clase <- metab_raw |>
  distinct(metabolito, clase) |>
  filter(metabolito %in% rownames(R_mat))
anno_row <- data.frame(Clase = fila_clase$clase)
rownames(anno_row) <- fila_clase$metabolito
anno_row <- anno_row[rownames(R_mat), , drop = FALSE]

# --- Dynamic sizes (numbers vs. cell box) ---
n_rows <- nrow(R_mat)
fs_num <- ifelse(n_rows > 60, 5, ifelse(n_rows > 40, 6, ifelse(n_rows > 25, 7, 8)))
cell_h <- ifelse(n_rows > 60, 9, ifelse(n_rows > 40, 11, ifelse(n_rows > 25, 13, 16)))

# --- Palette and breaks ---
brks <- seq(-1, 1, length.out = 201)
cols <- colorRampPalette(c("#2B6CB0", "white", "#E53E3E"))(length(brks)-1)

pheatmap(
  mat = as.matrix(R_mat),
  color = cols, breaks = brks,
  cluster_rows = TRUE,
  clustering_distance_rows = "correlation",
  cluster_cols = FALSE,
  annotation_row = anno_row,
  border_color = "grey85",
  display_numbers = num_lab,
  number_color = "black",
  fontsize_number = fs_num,
  fontsize_row = 8, fontsize_col = 10,
  cellheight = cell_h, cellwidth = 28,
  angle_col = "90",                    # <- keep as character
  legend_breaks = c(-1,-0.5,0,0.5,1),
  legend_labels = c("-1.0","-0.5","0","0.5","1.0"),
  main = "Heat correlation map"
)
```

![](Pearson_Ilex_guayusa_files/figure-gfm/unnamed-chunk-8-1.png)<!-- -->

``` r
# Optional save:
# pheatmap(..., filename = "heatmap_metabolitos_pheatmap.pdf", width = 7, height = 10)
```

## Reordering by Family and heatmap without dendrograms

**Purpose.** Order metabolites by Family (row annotation), rebuild
significance labels, and render a heatmap without dendrograms to
emphasize family blocks.

``` r
# --- Family annotation ---
fila_family <- metab_raw |>
  distinct(metabolito, Family) |>     # <-- use Family
  filter(metabolito %in% rownames(R_mat))

anno_row <- data.frame(Family = fila_family$Family)
rownames(anno_row) <- fila_family$metabolito

# --- Reorder metabolites by Family ---
ordenado <- fila_family %>%
  arrange(Family) %>%
  pull(metabolito)

R_mat <- R_mat[ordenado, , drop = FALSE]
P_mat <- P_mat[ordenado, , drop = FALSE]
anno_row <- anno_row[ordenado, , drop = FALSE]

# --- Labels with stars (same as before) ---
num_lab <- sprintf("%.2f", as.matrix(R_mat))
sig_mat <- ifelse(P_mat < 0.01, "**", ifelse(P_mat < 0.05, "*", ""))
num_lab <- matrix(paste0(num_lab, sig_mat), 
                  nrow = nrow(R_mat), dimnames = dimnames(R_mat))

# --- Heatmap without dendrogram ---
f_map<- pheatmap(
  mat = as.matrix(R_mat),
  color = cols, breaks = brks,
  cluster_rows = FALSE,    # <- remove row dendrogram
  cluster_cols = FALSE,    # <- remove column dendrogram
  annotation_row = anno_row,
  border_color = "grey85",
  display_numbers = num_lab,
  number_color = "black",
  fontsize_number = fs_num,
  fontsize_row = 8, fontsize_col = 10,
  cellheight = cell_h, cellwidth = 28,
  angle_col = "90",
  legend_breaks = c(-1,-0.5,0,0.5,1),
  legend_labels = c("-1.0","-0.5","0","0.5","1.0"),
  main = "Heat correlation map (grouped by Family)"
)

f_map
```

![](Pearson_Ilex_guayusa_files/figure-gfm/unnamed-chunk-9-1.png)<!-- -->

## Heatmap with Family colors and saving utilities

**Purpose.** Apply a discrete palette by Family in the row annotation,
keep a continuous scale for r, and provide saving templates (commented)
for vector or high-resolution raster export.

``` r
# --- Family annotation ---
fila_family <- metab_raw |>
  distinct(metabolito, Family) |>     
  filter(metabolito %in% rownames(R_mat))

anno_row <- data.frame(Family = fila_family$Family)
rownames(anno_row) <- fila_family$metabolito

# --- Reorder metabolites by Family ---
ordenado <- fila_family %>%
  arrange(Family) %>%
  pull(metabolito)

R_mat <- R_mat[ordenado, , drop = FALSE]
P_mat <- P_mat[ordenado, , drop = FALSE]
anno_row <- anno_row[ordenado, , drop = FALSE]

# --- Labels with stars ---
num_lab <- sprintf("%.2f", as.matrix(R_mat))
sig_mat <- ifelse(P_mat < 0.01, "**", ifelse(P_mat < 0.05, "*", ""))
num_lab <- matrix(paste0(num_lab, sig_mat), 
                  nrow = nrow(R_mat), dimnames = dimnames(R_mat))

# --- Colors by Family (example palette; adjust as needed) ---
colores_family <- c(
  "Flavonoids" = "#1b9e77",
  "Oxygenated heterocycles" = "#d95f02",
  "Fatty acids and derivatives" = "#7570b3",
  "Hydrocarbons" = "#e7298a",
  "Terpenoids" = "#66a61e",
  "Phenols" = "#e6ab02",
  "Alcohols and aldehydes" = "#a6761d",
  "Nitrogen heterocycles" = "#666666"
)

# --- Heatmap without dendrogram ---
f_map <- pheatmap(
  mat = as.matrix(R_mat),
  color = cols, breaks = brks,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  annotation_row = anno_row,
  annotation_colors = list(Family = colores_family),  # <- Family colors
  border_color = "grey85",
  display_numbers = num_lab,
  number_color = "black",
  fontsize_number = fs_num,
  fontsize_row = 10, fontsize_col = 10,
  cellheight = cell_h, cellwidth = 28,
  angle_col = "90",
  legend_breaks = c(-1,-0.5,0,0.5,1),
  legend_labels = c("-1.0","-0.5","0","0.5","1.0"),
  main = "Heat correlation map (by Family)",  # <- title kept
  legend = TRUE
  #legend_labels_row = list(Family = "Family") # <- change annotation legend label
)

f_map
```

![](Pearson_Ilex_guayusa_files/figure-gfm/unnamed-chunk-10-1.png)<!-- -->

``` r
#library(ComplexHeatmap)
#library(grid)

#save_complexheatmap <- function(ht,
#                                filename = "Heatmap_metabolites_corr.pdf",
#                                width = 7, height = 8, units = "in",
#                                type = c("pdf", "png", "tiff", "svg"),
#                                res = 300, bg = "white",
#                                heatmap_legend_side = "right",
#                                annotation_legend_side = "bottom",
#                                merge_legend = TRUE) {
#  type <- match.arg(type)

  # Open device according to type
#  if (type == "pdf") {
#    grDevices::pdf(filename, width = width, height = height,
#                   onefile = FALSE, paper = "special", useDingbats = FALSE)
#  } else if (type == "png") {
#    grDevices::png(filename, width = width, height = height,
#                   units = units, res = res, bg = bg)
#  } else if (type == "tiff") {
#    grDevices::tiff(filename, width = width, height = height,
#                    units = units, res = res, compression = "lzw", bg = bg)
#  } else if (type == "svg") {
#    grDevices::svg(filename, width = width, height = height, bg = bg)
#  }
#
#  # Final drawing of the heatmap (compose legends and annotations)
#  ComplexHeatmap::draw(ht,
#                       heatmap_legend_side = heatmap_legend_side,
#                       annotation_legend_side = annotation_legend_side,
#                       merge_legend = merge_legend)

  # Close device
#  grDevices::dev.off()
#}

# Usage (vector PDF recommended for manuscripts)
#save_complexheatmap(f_map, "Heatmap_metabolites_corr.pdf", width = 7, height = 8, type = "pdf")

# Or high-resolution raster (PNG)
#save_complexheatmap(f_map, "Heatmap_metabolites_corr.png",  width = 7, height = 8, type = "png",  res = 600)
```

# Biplot

## Loadings biplot (PCA) for assays vs metabolites

**Purpose.** Build a group × variables matrix (assays + metabolites),
standardize, run PCA and plot a loadings biplot: large vectors for
assays and small ones for metabolites, using `ggrepel` to minimize label
overlap. The plot prioritizes metabolites with higher contribution
(loading norm).

``` r
# --- Variable biplot: metabolites (small) vs assays (large) ----
# Requires: metab_grp (metabolito, grupo, abund_mean) and ensayos (grupo + ens_cols)
# install.packages(c("ggrepel")) # if needed
library(tidyr); library(dplyr); library(ggplot2); library(ggrepel); library(grid)

ens_cols <- c("ABTS","DPPH","TPC","TFC","α-glucosidase")

# 1) Groups × (metabolites + assays) matrix
X_metab <- metab_grp %>%
  tidyr::pivot_wider(names_from = metabolito, values_from = abund_mean)

X <- X_metab %>%
  inner_join(ensayos %>% select(grupo, all_of(ens_cols)), by = "grupo") %>%
  tibble::column_to_rownames("grupo")

# Remove columns with NA or zero variance (avoid PCA failures)
X <- X[, colSums(is.na(X)) == 0, drop = FALSE]
X <- X[, apply(X, 2, function(z) sd(z, na.rm = TRUE) > 0), drop = FALSE]

# 2) PCA on columns (variables); column-wise centering-scaling
X_sc <- scale(X)
pca  <- prcomp(X_sc, center = FALSE, scale. = FALSE)
var_expl <- (pca$sdev^2) / sum(pca$sdev^2)

# 3) Loadings PC1–PC2
load <- as.data.frame(pca$rotation[, 1:2])
names(load) <- c("PC1","PC2")
load$var  <- rownames(load)
load$type <- ifelse(load$var %in% ens_cols, "Ensayo", "Metabolito")
load$norm <- sqrt(load$PC1^2 + load$PC2^2)

# (Optional) if there are too many metabolites, limit to the most “informative”
# Always keeps the assays; adjust the maximum as you wish.
# Change this value according to plot density; use Inf for all.
max_met_labels <- if (sum(load$type == "Metabolito") > 120) 120 else Inf

met_rows <- load %>% 
  filter(type == "Metabolito") %>% 
  arrange(desc(norm))

# n_keep must be a SCALAR (constant) for slice/head
n_keep <- if (is.infinite(max_met_labels)) nrow(met_rows) else min(nrow(met_rows), max_met_labels)

# You can use head() (base R) or slice_head(n = n_keep)
metab_sel <- head(met_rows, n_keep)
# Equivalent alternative with dplyr:
# metab_sel <- dplyr::slice_head(met_rows, n = n_keep)
# or prioritizing by 'norm':
# metab_sel <- dplyr::slice_max(met_rows, order_by = norm, n = n_keep, with_ties = FALSE)

load_plot <- dplyr::bind_rows(
  load %>% filter(type == "Ensayo"),
  metab_sel
)

# 4) Ranges and aspect to keep it “square-ish”
xr <- range(load$PC1); yr <- range(load$PC2)
pad <- 0.05
xr <- xr + c(-1, 1) * diff(xr) * pad
yr <- yr + c(-1, 1) * diff(yr) * pad

# 5) Plot
biplop <- ggplot(load_plot) +
  geom_hline(yintercept = 0, color = "grey80", linewidth = 0.4) +
  geom_vline(xintercept = 0, color = "grey80", linewidth = 0.4) +
  # vectors from the origin
  geom_segment(aes(x = 0, y = 0, xend = PC1, yend = PC2, color = type,
                   size = type, alpha = type),
               arrow = arrow(length = unit(0.015, "npc"), type = "closed"),
               lineend = "round") +
  # metabolite labels (small, with white box)
  geom_label_repel(
    data = subset(load_plot, type == "Metabolito"),
    aes(PC1, PC2, label = var),
    size = 2.5, fill = "white", color = "black",
    label.padding = unit(0.05, "lines"),
    label.r = unit(0.05, "lines"),
    label.size = 0.15,
    box.padding = 0.1,   # <<--- tighter labels
    point.padding = 0.05,
    max.overlaps = 300, min.segment.length = 0
  ) +
  # assay labels (larger, highlighted)
  geom_label_repel(
    data = subset(load_plot, type == "Ensayo"),
    aes(PC1, PC2, label = var),
    size = 4.8, fontface = "bold", fill = "#FFF", color = "#000",
    label.padding = unit(0.12, "lines"),
    label.r = unit(0.12, "lines"),
    label.size = 0.3,
    max.overlaps = 100
  ) +
  scale_color_manual(values = c(Metabolito = "#6B7280", Ensayo = "#B91C1C")) +
  scale_size_manual(values  = c(Metabolito = 0.35,    Ensayo = 0.9), guide = "none") +
  scale_alpha_manual(values = c(Metabolito = 0.6,     Ensayo = 1.0), guide = "none") +
  # Wider aspect
  coord_fixed(ratio = 0.6, xlim = xr, ylim = yr) +
  labs(
    x = sprintf("PC1 (%.1f%%)", 100 * var_expl[1]),
    y = sprintf("PC2 (%.1f%%)", 100 * var_expl[2]),
    title = "Biplot of variables (loadings): metabolites vs. assays"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", hjust = 0.5)
  )
```

    ## Warning: Using `size` aesthetic for lines was deprecated in ggplot2 3.4.0.
    ## ℹ Please use `linewidth` instead.
    ## This warning is displayed once every 8 hours.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

``` r
# Save plot (wider)
# ggsave(filename = "Biplop.pdf", plot = biplop,
#       width = 12, height = 8, units = "in", dpi = 300)

#ggsave(filename = "Biplop.png", plot = biplop,
#       width = 12, height = 8, units = "in", dpi = 300)

biplop
```

![](Pearson_Ilex_guayusa_files/figure-gfm/unnamed-chunk-11-1.png)<!-- -->

``` r
# --- Variable biplot: metabolites (small) vs assays (large) ----
# Requires: metab_grp (metabolito, grupo, abund_mean) and ensayos (grupo + ens_cols)
# install.packages(c("ggrepel")) # if needed
library(tidyr); library(dplyr); library(ggplot2); library(ggrepel); library(grid)

ens_cols <- c("ABTS","DPPH","TPC","TFC","α-glucosidase")

# 1) Groups × (metabolites + assays) matrix
X_metab <- metab_grp %>%
  tidyr::pivot_wider(names_from = metabolito, values_from = abund_mean)

X <- X_metab %>%
  inner_join(ensayos %>% select(grupo, all_of(ens_cols)), by = "grupo") %>%
  tibble::column_to_rownames("grupo")

# Remove columns with NA or zero variance (avoid PCA failures)
X <- X[, colSums(is.na(X)) == 0, drop = FALSE]
X <- X[, apply(X, 2, function(z) sd(z, na.rm = TRUE) > 0), drop = FALSE]

# 2) PCA on columns (variables); column-wise centering-scaling
#    >>> Invert α-glucosidase BEFORE PCA to align its direction with metabolites <<<
X_sc <- scale(X)
if ("α-glucosidase" %in% colnames(X_sc)) {
  X_sc[, "α-glucosidase"] <- -1 * X_sc[, "α-glucosidase"]
} else {
  warning("Column 'α-glucosidase' not found in X_sc; sign inversion not applied.")
}
pca  <- prcomp(X_sc, center = FALSE, scale. = FALSE)
var_expl <- (pca$sdev^2) / sum(pca$sdev^2)

# 3) Loadings PC1–PC2
load <- as.data.frame(pca$rotation[, 1:2])
names(load) <- c("PC1","PC2")
load$var  <- rownames(load)
load$type <- ifelse(load$var %in% ens_cols, "Ensayo", "Metabolito")
load$norm <- sqrt(load$PC1^2 + load$PC2^2)

# Clear label for the inverted variable (aesthetics only)
load$var_plot <- load$var
load$var_plot[load$var == "α-glucosidase"] <- "α-glucosidase"

# (Optional) if there are too many metabolites, limit to the most “informative”
max_met_labels <- if (sum(load$type == "Metabolito") > 120) 120 else Inf

met_rows <- load %>% 
  filter(type == "Metabolito") %>% 
  arrange(desc(norm))

# n_keep must be a SCALAR (constant) for slice/head
n_keep <- if (is.infinite(max_met_labels)) nrow(met_rows) else min(nrow(met_rows), max_met_labels)

metab_sel <- head(met_rows, n_keep)

load_plot <- dplyr::bind_rows(
  load %>% filter(type == "Ensayo"),
  metab_sel
)

# 4) Ranges and aspect
xr <- range(load$PC1); yr <- range(load$PC2)
pad <- 0.05
xr <- xr + c(-1, 1) * diff(xr) * pad
yr <- yr + c(-1, 1) * diff(yr) * pad

# 5) Plot
biplop <- ggplot(load_plot) +
  geom_hline(yintercept = 0, color = "grey80", linewidth = 0.4) +
  geom_vline(xintercept = 0, color = "grey80", linewidth = 0.4) +
  # vectors from the origin
  geom_segment(aes(x = 0, y = 0, xend = PC1, yend = PC2, color = type,
                   size = type, alpha = type),
               arrow = arrow(length = unit(0.015, "npc"), type = "closed"),
               lineend = "round") +
  # metabolite labels (small, with white box)
  geom_label_repel(
    data = subset(load_plot, type == "Metabolito"),
    aes(PC1, PC2, label = var_plot),
    size = 4.5, fill = "white", color = "black",
    label.padding = unit(0.05, "lines"),
    label.r = unit(0.05, "lines"),
    label.size = 0.15,
    box.padding = 0.8,
    point.padding = 0.4,
    max.overlaps = 300, min.segment.length = 0
  ) +
  # assay labels (large, emphasized)
  geom_label_repel(
    data = subset(load_plot, type == "Ensayo"),
    aes(PC1, PC2, label = var_plot),
    size =5.0, fontface = "bold", fill = "#FFF", color = "black",
    label.padding = unit(0.12, "lines"),
    label.r = unit(0.12, "lines"),
    label.size = 0.3,
    max.overlaps = 15
  ) +
  scale_color_manual(values = c(Metabolito = "#6B7280", Ensayo = "#B91C1C")) +
  scale_size_manual(values  = c(Metabolito = 0.35,    Ensayo = 0.9), guide = "none") +
  scale_alpha_manual(values = c(Metabolito = 0.6,     Ensayo = 1.0), guide = "none") +
  coord_fixed(ratio = 0.6, xlim = xr, ylim = yr) +
  labs(
    x = sprintf("PC1 (%.1f%%)", 100 * var_expl[1]),
    y = sprintf("PC2 (%.1f%%)", 100 * var_expl[2]),
    title = "Biplot of variables (loadings): metabolites vs. assays"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", hjust = 0.5)
  )

# Optional saving
ggsave(filename = "Biplop.pdf", plot = biplop, width = 12, height = 8, units = "in", dpi = 300)
ggsave(filename = "Biplop.png", plot = biplop, width = 12, height = 8, units = "in", dpi = 300)

biplop
```

![](Pearson_Ilex_guayusa_files/figure-gfm/unnamed-chunk-12-1.png)<!-- -->
