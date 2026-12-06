source("Function/Plot/Plot_Heatmap.R", echo=F)
source("Function/Phenotype/Signature_Profile.R", echo=F)

## Figure 4A
DAMPR_marker <- Get_marker(DAMPR, subset = list(
    Receptor = "[Category == 'Receptor']"
))
DAMPR_expr <- RNA[, c("ID_sample", DAMPR_marker$Gene), with = FALSE]

DAMPR_expr_mat <- DAMPR_expr %>% column_to_rownames("ID_sample") %>% as.matrix() %>% scale() %>% t()
Annotation_row_df <- DAMPR_marker[, .(Gene, Term)] %>% 
    column_to_rownames("Gene")
Annotation_column_df <- TCGA_PANCAN_nmf@Group$nmf_CD_predict[, .(ID_sample, CD_subtype)] %>% 
    column_to_rownames("ID_sample")    
Heatmap <- Plot_Heatmap(
    DAMPR_expr_mat, 
    Annotation_cell_color = colorRamp2(
        seq(-1.5, 1.5, length.out = 10), 
        c("#374f97", "#5377ae", "#85a7cb", "#bacfe2", "#e3eaef", 
            "#f0e5da", "#e4bea2", "#c88467", "#a1493d", "#811925")
    ),
    Annotation_row_df = Annotation_row_df,
    Annotation_column_df = Annotation_column_df,
    Column_name = F, Row_name = T,
    Row_split = Annotation_row_df[["Term"]], Row_cluster = T,
    Column_split = Annotation_column_df[["CD_subtype"]], Column_cluster = F,
    plot_name = "DAMPR_heatmap", save = T, dir = "Output/Fig4A-DAMPR/", wh = 1.1, scale = 2.5
)

## Figure 4B
IM_marker <- Get_marker(Immune_Modulator)
IM_expr <- TCGA_PANCAN_RNA@Signature$RNA_raw[, c("ID_sample", IM_marker$Gene), with = FALSE]
IM_expr <- merge(IM_expr, TCGA_PANCAN_nmf@Group$nmf_CD_predict, by = "ID_sample")[, -c("ID_sample")]
IM_expr <- IM_expr[, lapply(.SD, median, na.rm = TRUE), by = "CD_subtype", .SDcols = -c("CD_subtype")][order(CD_subtype)]
IM_expr_mat <- IM_expr %>% column_to_rownames("CD_subtype") %>% as.matrix() %>% scale() %>% t()
Annotation_row_df <- IM_marker[, .(Gene, Term)] %>% 
    column_to_rownames("Gene")
Annotation_row_df$Term <- factor(Annotation_row_df$Term, levels = unique(Annotation_row_df$Term))
Heatmap <- Plot_Heatmap(
    IM_expr_mat, 
    Annotation_cell_color = colorRamp2(
        seq(-1.5, 1.5, length.out = 10), 
        c("#374f97", "#5377ae", "#85a7cb", "#bacfe2", "#e3eaef", "#f0e5da", "#e4bea2", "#c88467", "#a1493d", "#811925")
    ),
    Annotation_row_df = Annotation_row_df,
    Column_name = T, Row_name = T,
    Row_split = Annotation_row_df[["Term"]], Row_cluster = F,
    plot_name = "Immune Modulator", save = T, dir = "Output/Fig4B-Modulators/", wh = 1/2, scale = 2
)

## Figure 4C
Immune_cell <- c(
    "Neutrophils",
    "T_Cells_CD8", 
    "T_Cells_CD4", 
    "NK_Cells",
    "B_Cells", 
    "Plasma_Cells", 
    "Dendritic_Cells",
    "Macrophages"
)
Data <- merge(TCGA_PANCAN_nmf@Group$nmf_CD_predict, TCGA_PANCAN_nmf@Signature$Immune_cell[, c("ID_sample", Immune_cell), with = FALSE], all.x = T, by = "ID_sample")
Mean <- Data[, lapply(.SD, mean, na.rm = TRUE), .SDcols = Immune_cell, by = "CD_subtype"] 
Immune_cell_value_mat <- Mean[, c("CD_subtype", ..Immune_cell)] %>% 
    column_to_rownames("CD_subtype") %>% as.matrix() %>% scale() %>% t()
Immune_cell_value_mat <- Immune_cell_value_mat[, paste0("Cluster_", 1:5)]

CompareGroups <- function(dt, Group_item, Signature_item) {
    results <- rbindlist(lapply(unique(dt[[Group_item]]), function(g) {data.table(
        Group = g, p.value = t.test(
        dt[get(Group_item) == g, get(Signature_item)],
        dt[get(Group_item) != g, get(Signature_item)],
        alternative = "two.sided", exact = FALSE
    )$p.value)}))
    results[, p.adj := p.adjust(p.value, method = "BH")]
    results[, signif := fcase(p.adj < 0.0001, "****", p.adj < 0.001, "***", p.adj < 0.01, "**", p.adj < 0.05, "*", default = "ns")]
    results <- results[order(Group)]
    return(results)
}
Test_list <- list()
for (Cell in Immune_cell) {
    Test_list[[Cell]] <- CompareGroups(Data, "CD_subtype", Cell)
}
Test <- rbindlist(Test_list, idcol = "Signature")[, p_adj_scale := fcase(
    p.adj >= 0.05, 0.25,
    p.adj < 0.05 & p.adj >= 0.01, 0.5,
    p.adj < 0.01 & p.adj >= 0.001, 0.75,
    p.adj < 0.001, 1
)]

Immune_cell_p_mat <- dcast(Test, Group ~ Signature, value.var = "p_adj_scale")[
    paste0("Cluster_", 1:5), on = "Group"][, c("Group", ..Immune_cell)] %>% 
    column_to_rownames("Group") %>% 
    as.matrix() %>% 
    t()
Immune_cell_p_mat <- Immune_cell_p_mat[, paste0("Cluster_", 1:5)]

col_fun <- colorRamp2(
        seq(-1, 1, length.out = 10), 
        c("#374f97", "#5377ae", "#85a7cb", "#bacfe2", "#e3eaef", 
            "#f0e5da", "#e4bea2", "#c88467", "#a1493d", "#811925")
    )
cell_fun <- function(j, i, x, y, width, height, fill){
    grid.circle(x = x, y = y, r = abs(Immune_cell_p_mat[i, j]/3) * min(unit.c(width, height)), 
        gp = gpar(fill = col_fun(Immune_cell_value_mat[i, j]), col = NA))
}
Immune_cell_Summary <- Heatmap(
    Immune_cell_value_mat, 
    name = "Immune_cell", 
    col = col_fun, na_col = "white",
    rect_gp = gpar(type = "none"), 
    cell_fun = cell_fun,
    cluster_columns = F,
    cluster_rows = F,
    row_names_side = 'left',
    border = T,
    show_heatmap_legend = T
)

## Figure 4D
CTL <- TCGA_PANCAN_Immune$Immune_thearapy[, c("ID_sample", "TIDE_CTL")]
TCGA_PANCAN_nmf <- Add_signature(TCGA_PANCAN_nmf, Signature_dt = CTL)
Signature_Profile_S4(
    TCGA_PANCAN_nmf, 
    Signature_name = "CTL", 
    Group_name = "nmf_CD_predict", 
    plot = T, cmap = Cluster_cmap, save = T, plot_style = "violin_split", plot_name = "CTL", dir = "Output/Fig4D/", wh = 1
)
CAF <- TCGA_PANCAN_Immune$Immune_thearapy[, c("ID_sample", "TIDE_CAF")]
TCGA_PANCAN_nmf <- Add_signature(TCGA_PANCAN_nmf, Signature_dt = CAF)
Signature_Profile_S4(
    TCGA_PANCAN_nmf, 
    Signature_name = "CAF", 
    Group_name = "nmf_CD_predict", 
    plot = T, cmap = Cluster_cmap, save = T, plot_style = "violin_split", plot_name = "CAF", dir = "Output/Fig4D/", wh = 1
)
for (pathway in c("TGFb", "INFg")) {
    Score <- Calculate_Score(Marker = Immune_Pathway@Marker[pathway, on = "Term"], Expr = RNA, method = "ssGSEA", save = F)
    sourcedata_list[[pathway]] <- Score
    TCGA_PANCAN_nmf <- Add_signature(TCGA_PANCAN_nmf, Signature_dt = Score, Signature_name = pathway)
    Signature_Profile_S4(
        TCGA_PANCAN_nmf, 
        Signature_name = pathway, 
        Group_name = "nmf_CD_predict", 
        plot = T, cmap = Cluster_cmap, save = T, plot_style = "violin_split", plot_name = pathway, dir = "Output/Fig4D/", wh = 1
    )
}
