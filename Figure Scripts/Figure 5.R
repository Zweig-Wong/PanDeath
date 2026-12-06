source("Function/Plot/Plot_Heatmap.R", echo=F)
source("Function/Phenotype/Signature_Profile.R", echo=F)

## Figure 5A
Cell_cmap <- c(
    "Epithelial" = "#fe4f79",
    "Fibroblast" = "#9f776f",
    "Pericyte" = "#e3ba86",
    "Endothelial" = "#f9c8c9",

    "CD8T" = "#ef8fa2",
    "CD4T" = "#4fb3c9",
    "NK" = "#b36fab",

    "Plasma" = "#00a248",
    "Bcell" = "#a3d768",

    "DC" = "#146fab",
    "Mast" = "#6a8ec9",
    "Mono_Mphi" = "#1e8b9a"
)
Major_umap <- DimPlot(object, reduction = 'umap', group.by = "CellType", label = TRUE, pt.size = 0.75) +
    scale_color_manual(values = Cell_cmap) 

## Figure 5C
Signature_Landscape(
    object = SC_PANCAN, 
    Signature_name = c("PCD_Score"),
    Group_name = "PCD_Subtype", Group_item = "Subtype", 
    test_method = "wilcox.test", 
    dir = "Output/Fig5C_PCD_subtype/", plot_name = "Landscape",
    wh = 0.81,
    scale = 1
)

## Figure 5D
for (item in c("Proliferation", "Stemness", "Cellular_Senescence", "EMT")) {
    Signature_Profile_S4(
        SC_PANCAN, 
        Signature_name = "Tumor_pathway_sample", Signature_item = item,
        Group_name = "PCD_Subtype", Group_item = "Subtype", 
        plot = T, cmap = Cluster_cmap, save = T, plot_style = "violin_split", plot_name = item, dir = "Output/Fig5D_Tumor/", wh = 1
    )
}

## Figure 5E
SC_PANCAN@Signature$DC_marker_sample <- SC_PANCAN@Signature$DC_marker_sample[, c("ID_sample",
    "CLEC9A", "XCR1",  # cDC1
    "CD1C", "SIRPA", # cDC2
    "CCR7", "CLEC4C",  # pDC
    "IRF7", "LAMP3", # migDC
    "TLR2", "NLRP3", "CGAS", # DAMPRs
    "HLA_A", "HLA_B", "HLA_C" # HLA
)]
Signature_Landscape(
    object = SC_PANCAN, 
    Signature_name = c("DC_marker_sample"), 
    Group_name = "PCD_Subtype", Group_item = "Subtype", 
    test_method = "wilcox.test", 
    dir = "Output/Fig5E_DC/", plot_name = "Marker",
    wh = 0.35,
    scale = 2
)
for (item in c("DAMPR", "AP_KEGG")) {
    Signature_Profile_S4(
        SC_PANCAN, 
        Signature_name = "DC_pathway_sample", Signature_item = item,
        Group_name = "PCD_Subtype", Group_item = "Subtype", 
        plot = T, cmap = Cluster_cmap, save = T, plot_style = "violin_split", plot_name = item, dir = "Output/Fig5E_DC/", wh = 1
    )
}

## Figure 5F
SC_PANCAN@Signature$CD8T_marker_sample <- SC_PANCAN@Signature$CD8T_marker_sample[, c("ID_sample",
    "GZMA", "GZMB", "GZMH", "GZMK", "PRF1", "GNLY", # Cytotoxicity
    "ICOS", "TNFRSF9", # Co-stimulator
    "PDCD1", "CTLA4", # Exhausted
    "IFNG", "TGFB1", # Cytokine
    "IL7R", "TCF7" # Naive
)]
Signature_Landscape(
    object = SC_PANCAN, 
    Signature_name = c("CD8T_marker_sample"), 
    Group_name = "PCD_Subtype", Group_item = "Subtype", 
    test_method = "wilcox.test", 
    dir = "Output/Fig5F_CD8T/", plot_name = "Marker2",
    wh = 0.35,
    scale = 2
)
for (item in c("Cytotoxicity", "IFNg")) {
    Signature_Profile_S4(
        SC_PANCAN, 
        Signature_name = "CD8T_pathway_sample", Signature_item = item,
        Group_name = "PCD_Subtype", Group_item = "Subtype", 
        plot = T, cmap = Cluster_cmap, save = T, plot_style = "violin_split", plot_name = item, dir = "Output/Fig5F_CD8T/", wh = 1
    )
}

## Figure 5G
SC_PANCAN@Signature$CD4T_marker_sample <- SC_PANCAN@Signature$CD4T_marker_sample[, c("ID_sample",
    "TNF", "IL2", # Th1
    "CXCL13", "IL21", #Tfh
    "FOXP3", "IL2RA", # Treg
    "ICOS", "TNFRSF9", # Co-stimulator
    "PDCD1", "CTLA4", # Exhausted
    "IFNG", "TGFB1", # Cytokine
    "IL7R", "TCF7" # Naive
)]
Signature_Landscape(
    object = SC_PANCAN, 
    Signature_name = c("CD4T_marker_sample"), 
    Group_name = "PCD_Subtype", Group_item = "Subtype", 
    test_method = "wilcox.test", 
    dir = "Output/Fig5G_CD4T/", plot_name = "Marker2",
    wh = 0.35,
    scale = 2
)
for (item in c("Th1", "IFNg")) {
    Signature_Profile_S4(
        SC_PANCAN, 
        Signature_name = "CD4T_pathway_sample", Signature_item = item,
        Group_name = "PCD_Subtype", Group_item = "Subtype", 
        plot = T, cmap = Cluster_cmap, save = T, plot_style = "violin_split", plot_name = item, dir = "Output/Fig5G_CD4T/", wh = 1
    )
}

## Figure 5H
SC_PANCAN@Signature$CAF_marker_sample <- SC_PANCAN@Signature$CAF_marker_sample[, c("ID_sample",
    "FAP", "DCN",
    "COL1A1", "COL1A2", 
    "TGFB1", "TGFB2", "TGFB3", "LTBP1", "LTBP2",
    "TGFBR1", "TGFBR2", "TGFBR3", "SMAD2", "SMAD3"
)]
Signature_Landscape(
    object = SC_PANCAN, 
    Signature_name = c("CAF_marker_sample"), 
    Group_name = "PCD_Subtype", Group_item = "Subtype", 
    test_method = "wilcox.test", 
    dir = "Output/Fig5H_CAF/", plot_name = "Marker2",
    wh = 0.35,
    scale = 2
)
for (item in c("CAF", "TGFb")) {
    Signature_Profile_S4(
        SC_PANCAN, 
        Signature_name = "CAF_pathway_sample", Signature_item = item,
        Group_name = "PCD_Subtype", Group_item = "Subtype", 
        plot = T, cmap = Cluster_cmap, save = T, plot_style = "violin_split", plot_name = item, dir = "Output/Fig5H_CAF/", wh = 1
    )
}

## Figure 5I
Monocle_time <- plot_cells(
    cds_CD8T, color_cells_by = "pseudotime", 
    label_groups_by_cluster = FALSE, label_cell_groups = FALSE,
    label_branch_points = FALSE, label_roots = TRUE, label_leaves = TRUE, graph_label_size = 1.5, 
    show_trajectory_graph = TRUE, trajectory_graph_color = "black", trajectory_graph_segment_size = 0.75,
    cell_size = 1.25, alpha = 0.5
) + theme(
    axis.text.x = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.x = element_blank(),
    axis.ticks.y = element_blank(),
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.line.x = element_blank(),
    axis.line.y = element_blank(),
    legend.position = "none"
)
Monocle_time$layers[[1]]$aes_params$colour <- "white"
metadata <- as.data.table(colData(cds_CD8T), keep.rownames = "Cell")
metadata[, Subtype2 := fcase(
    Subtype == "PCD-P", "PCD-P",
    Subtype == "PCD-A", "PCD-A",
    default = "Others"
)]
colData(cds_CD8T)$Subtype2 <- metadata$Subtype2
Monocle_subtype <- plot_cells(
    cds_CD8T, color_cells_by = "Subtype2",
    label_groups_by_cluster = FALSE, label_cell_groups = FALSE,
    label_branch_points = FALSE, label_roots = TRUE, label_leaves = TRUE, graph_label_size = 1.5, 
    show_trajectory_graph = TRUE, trajectory_graph_color = "black", trajectory_graph_segment_size = 0.75,
    cell_size = 1.25, alpha = 0.5
) + scale_color_manual(values = c("PCD-P" = "#fdcc83", "PCD-A" = "#6292b0", "Others" = "transparent")) + theme(
    axis.text.x = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.x = element_blank(),
    axis.ticks.y = element_blank(),
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.line.x = element_blank(),
    axis.line.y = element_blank(),
    legend.position = "none"
)
Monocle_subtype$layers[[1]]$aes_params$colour <- "white"

Signature_Profile_S4(
    SC_PANCAN, 
    Signature_name = "CD8T_pathway_sample", Signature_item = "Naive",
    Group_name = "PCD_Subtype", Group_item = "Subtype", 
    plot = T, cmap = Cluster_cmap, save = T, plot_style = "violin_split", plot_name = item, dir = dir, wh = 1
)

Pseudotime <- merge(
    as.data.table(colData(cds_CD8T), keep.rownames = "Cell")[, .(Cell, ID_sample)],
    as.data.table(pseudotime(cds_CD8T), 
    keep.rownames = "Cell"
)[, .(Cell = V1, Pseudotime = V2)], by = "Cell", all.x = T)[, Cell := NULL][, lapply(.SD, median, na.rm = TRUE), by = "ID_sample"]
Pseudotime[sapply(Pseudotime, is.infinite)] <- NA
Pseudotime$Pseudotime_scaled <- scale(Pseudotime$Pseudotime)
Pseudotime <- merge(Pseudotime, PCD_Subtype, by = "ID_sample", all.x = T)[order(Subtype)]
setcolorder(Pseudotime, c("ID_sample", "Subtype"))
save2(data = Pseudotime, dir = dir, mode = "w", format = "tsv")
Signature_Profile(
    Signature_dt = Pseudotime, Signature_name = "Pseudotime", Signature_item = "Pseudotime_scaled",
    Group_dt = PCD_Subtype, Group_name = "PCD_Subtype", Group_item = "Subtype", 
    plot = T, cmap = Cluster_cmap, save = T, plot_style = "violin_split", plot_name = "Subtype_Pseudotime", dir = dir, wh = 1
)

## Figure 5J
Monocle_time <- plot_cells(
    cds_CD4T, color_cells_by = "pseudotime", 
    label_groups_by_cluster = FALSE, label_cell_groups = FALSE,
    label_branch_points = FALSE, label_roots = TRUE, label_leaves = TRUE, graph_label_size = 1.5, 
    show_trajectory_graph = TRUE, trajectory_graph_color = "black", trajectory_graph_segment_size = 0.75,
    cell_size = 1.25, alpha = 0.5
) + theme(
    axis.text.x = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.x = element_blank(),
    axis.ticks.y = element_blank(),
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.line.x = element_blank(),
    axis.line.y = element_blank(),
    legend.position = "none"
)
Monocle_time$layers[[1]]$aes_params$colour <- "white"
metadata <- as.data.table(colData(cds_CD4T), keep.rownames = "Cell")
metadata[, Subtype2 := fcase(
    Subtype == "PCD-P", "PCD-P",
    Subtype == "PCD-A", "PCD-A",
    default = "Others"
)]
colData(cds_CD4T)$Subtype2 <- metadata$Subtype2
Monocle_subtype <- plot_cells(
    cds_CD4T, color_cells_by = "Subtype2",
    label_groups_by_cluster = FALSE, label_cell_groups = FALSE,
    label_branch_points = FALSE, label_roots = TRUE, label_leaves = TRUE, graph_label_size = 1.5, 
    show_trajectory_graph = TRUE, trajectory_graph_color = "black", trajectory_graph_segment_size = 0.75,
    cell_size = 1.25, alpha = 0.5
) + scale_color_manual(values = c("PCD-P" = "#fdcc83", "PCD-A" = "#6292b0", "Others" = "transparent")) + theme(
    axis.text.x = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.x = element_blank(),
    axis.ticks.y = element_blank(),
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.line.x = element_blank(),
    axis.line.y = element_blank(),
    legend.position = "none"
)
Monocle_subtype$layers[[1]]$aes_params$colour <- "white"

Signature_Profile_S4(
    SC_PANCAN, 
    Signature_name = "CD4T_pathway_sample", Signature_item = "Naive",
    Group_name = "PCD_Subtype", Group_item = "Subtype", 
    plot = T, cmap = Cluster_cmap, save = T, plot_style = "violin_split", plot_name = item, dir = dir, wh = 1
)

Pseudotime <- merge(
    as.data.table(colData(cds_CD4T), keep.rownames = "Cell")[, .(Cell, ID_sample)],
    as.data.table(pseudotime(cds_CD4T), 
    keep.rownames = "Cell"
)[, .(Cell = V1, Pseudotime = V2)], by = "Cell", all.x = T)[, Cell := NULL][, lapply(.SD, median, na.rm = TRUE), by = "ID_sample"]
Pseudotime[sapply(Pseudotime, is.infinite)] <- NA
Pseudotime$Pseudotime_scaled <- scale(Pseudotime$Pseudotime)
Pseudotime <- merge(Pseudotime, PCD_Subtype, by = "ID_sample", all.x = T)[order(Subtype)]
setcolorder(Pseudotime, c("ID_sample", "Subtype"))
save2(data = Pseudotime, dir = dir, mode = "w", format = "tsv")
Signature_Profile(
    Signature_dt = Pseudotime, Signature_name = "Pseudotime", Signature_item = "Pseudotime_scaled",
    Group_dt = PCD_Subtype, Group_name = "PCD_Subtype", Group_item = "Subtype", 
    plot = T, cmap = Cluster_cmap, save = T, plot_style = "violin_split", plot_name = "Subtype_Pseudotime", dir = dir, wh = 1
)