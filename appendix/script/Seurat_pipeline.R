library("Seurat")
library("dplyr")
library("ggplot2")
library("ggpubr")
library("rtracklayer")
library("optparse")
library("tidyr")
rm(list=ls())

mycolors <- c('#FF6C0C','#D11D13','#3E676F','#4A639D','#775F9B','#7E8988','#F36B4F','#93CDD8',
  '#DCA6B2','#875C56','#708771','#7FB1A6','#224F50','#3F3F3F','#E64C2E','#7A98A3','#1EB2B9',
  '#2596A3','#3A4A98','#A71358','#296484','#957384','#E19986','#9392AA','#8CB1BE','#9E9F92','#D81518')


#=================================================================
#+++++++++++++++++++++++Step 0 Passing Parameter +++++++++++++++++
#=================================================================
option_list <- list(
  make_option(c("-t", "--tsv_path"), type = "character", default = NULL,
              help = "Path to the input TSV file", metavar = "character"),
  make_option(c("-o", "--output"), type = "character", default = NULL,
              help = "Path to the output directory", metavar = "character"),
  make_option(c("-g", "--gff_file"), type = "character", default = NULL,
              help = "Path to the GFF file", metavar = "character"),
  make_option(c("-d", "--dim_num"), type = "integer", default = 10,
              help = "Number of dimensions for PCA/UMAP (default: 10)", metavar = "integer"),
  make_option(c("-l", "--overlap"), type = "character", default = NULL,
              help = "Optional: Overlap parameter", metavar = "character")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

if (is.null(opt$tsv_path) || is.null(opt$output) || is.null(opt$gff_file)) {
  print_help(opt_parser)
  stop("All arguments must be supplied (tsv_path, output, gff_file).", call. = FALSE)
}

tsv_path <- opt$tsv_path
output <- opt$output
gff_file <- opt$gff_file
dim_num <- opt$dim_num
overlap <- opt$overlap

print(paste(("==========The parameters are: ==========")))
print(paste("Input TSV file:", tsv_path))
print(paste("Output directory:", output))
print(paste("GFF file:", gff_file))
print(paste("Number of dimensions for PCA/UMAP:", dim_num))
print(paste("Overlap:", overlap))
print(paste(("==========================================")))

# tsv_path <- "/research/groups/ma1grp/home/zyu/work_2025/scRNA_11_Nov/BacDrop_Long_v1/test/output_test/new_out/4_extract_mapping_10k/0_3_umi_gene_count/new_trimmed_Cntt.gene.tsv.gz"
# output <- "/research/groups/ma1grp/home/zyu/work_2025/scRNA_11_Nov/BacDrop_Long_v1/test/output_test/new_out/4_extract_mapping_10k/Seurat"
# gff_file <- "/research/groups/ma1grp/home/zyu/work_2025/ref/Ma_L5H_1_polished_original.gff3"
# dim_num <- 10
# overlap <- "T"

file_name <- basename(tsv_path)
sample_name <- strsplit(file_name, "\\.")[[1]][1]

result_save_path <- paste0(output,"/",sample_name)
if (!dir.exists(result_save_path)) {
  dir.create(result_save_path, showWarnings = FALSE, recursive = TRUE)
}

setwd(result_save_path)

print(paste(("The sample name is: "), sample_name))
#=================================================================
#+++++++++++++++++++++++Step 1 read count table and split ++++++++
#=================================================================

data <- read.table(tsv_path, header = TRUE, sep = "\t", row.names = 1)
if (overlap == "T") {
  print("Overlap analysis is enabled.")
new_data <- NULL
for (i in 1:ncol(data)) {
  df <- data.frame(id=row.names(data), count=data[, i])
  colname <- colnames(data)[i]
  multi_table <- subset(df, grepl(",", id))
  no_zero_multi_table <- subset(multi_table, count != 0)
  single_table <- subset(df, !grepl(",", id))
  no_zero_multi_table_sep <- no_zero_multi_table %>% separate_rows(id, sep = ",") 
  single_table$count <- single_table$count + ifelse(single_table$id %in% no_zero_multi_table_sep$id, no_zero_multi_table_sep$count[match(single_table$id, no_zero_multi_table_sep$id)], 0)
  colnames(single_table)[2] <- colname
  row.names(single_table) <- single_table$id
  single_table <- subset(single_table, select = -id)
  if (is.null(new_data)) {
    # first iteration, just assign
    new_data <- single_table
  } else {
    # next iterations, cbind by rownames match
    new_data <- cbind(new_data, single_table[rownames(new_data), , drop = FALSE])
  }

}

data_obj <- CreateSeuratObject(counts = new_data,project=sample_name,min.cells = 1, min.features = 1)

} else {
  print("No overlap analysis.")
  data_obj <- CreateSeuratObject(counts = data,project=sample_name,min.cells = 1, min.features = 1)
}


# if (overlap == "T") {
#   print("Overlap analysis is enabled.")

# } else {
#   print("No overlap analysis.")

# }


#=================================================================
#+++++++++++++++++++++++Step 2-1 Histogram ++++++++++++++++++++++++
#=================================================================
scRNA <- data_obj
feature_counts <- scRNA@meta.data$nFeature_RNA

metadata <- scRNA@meta.data

median_nFeature_RNA <- median(metadata$nFeature_RNA)
median_nCount_RNA <- median(metadata$nCount_RNA)

p <- gghistogram(metadata, x = "nFeature_RNA", add = "median", rug = TRUE,
  color = "orig.ident", fill = "orig.ident", legend = "none",
  palette = c("#00AFBB"), xlim = c(0, 150), title = paste("The median nFeature: ", median_nFeature_RNA)) 
ggsave(paste0("1-1_nFeature_",sample_name,".jpg"), p, width = 5, height = 4, dpi = 300)

p <- gghistogram(metadata, x = "nCount_RNA", add = "median", rug = TRUE,
  color = "orig.ident", fill = "orig.ident", legend = "none",
  palette = c("#E7B800"), xlim = c(0, 200), title = paste("The median nCount: ", median_nCount_RNA))
ggsave(paste0("1-2_nCount_",sample_name,".jpg"), p, width = 5, height = 4, dpi = 300)

print("======================================================")
print(paste("Median nFeature_RNA: ", median_nFeature_RNA))
print(paste("Median nCount_RNA: ", median_nCount_RNA))
print("======================================================")
#=================================================================
#+++++++++++++++++++++++Step 2-2 mutiple_gene percentage +++++++++
#=================================================================

if (overlap == "T") {
  print("Overlap analysis is enabled.")
rowsum <- rowSums(data)
rowsum_data <- data.frame(rowsum=rowsum)
single_comma <- subset(rowsum_data, !grepl(",", rownames(rowsum_data)))
multi_table <- subset(rowsum_data, grepl(",", rownames(rowsum_data)))


single_gene <- sum(single_comma$rowsum)
multi_gene <- sum(multi_table$rowsum)

# Create a pie chart to visualize the proportion of single and multi-gene counts
gene_counts <- c(single_gene, multi_gene)
names(gene_counts) <- c("Single Gene", "Multi Gene")



# Prepare data for ggplot2 pie chart
pie_data <- data.frame(
  category = names(gene_counts),
  count = as.numeric(gene_counts)
)
pie_data$percent <- round(pie_data$count / sum(pie_data$count) * 100, 1)
pie_data$label <- paste0(pie_data$category, " (", pie_data$percent, "%)")

# Create pie chart with ggplot2
p <- ggplot(pie_data, aes(x = "", y = count, fill = category)) +
  geom_bar(stat = "identity", width = 1) +
  coord_polar(theta = "y") +
  theme_bw() +
  scale_fill_manual(values = c("skyblue", "orange")) +
  geom_text(aes(label = label), position = position_stack(vjust = 0.5), size = 5) +
  ggtitle("Proportion of Single vs Multi Gene Mapping reads")

ggsave(paste0("1-3_gene_count_pie_",sample_name,".jpg"), p, width = 5, height = 4, dpi = 300)

} else {
  print("No overlap analysis.")

}


#=================================================================
#+++++++++++++++++++++++Step 3 nFeature threshold ++++++++++++++++
#=================================================================
meta_nfeature <- data.frame(nFeature_RNA = scRNA$nFeature_RNA,group = scRNA$orig.ident)

n_5 <- subset(meta_nfeature, nFeature_RNA >= 5)
n_10 <- subset(meta_nfeature, nFeature_RNA >= 10)
n_15 <- subset(meta_nfeature, nFeature_RNA >= 15)
n_20 <- subset(meta_nfeature, nFeature_RNA >= 20)
n_30 <- subset(meta_nfeature, nFeature_RNA >= 30)
n_40 <- subset(meta_nfeature, nFeature_RNA >= 40)
n_50 <- subset(meta_nfeature, nFeature_RNA >= 50)

before_cell_Nums <- data.frame(table(meta_nfeature$group)) 
before_cell_Nums$Filter <- "1"
after_cell_Nums_5 <- data.frame(table(n_5$group))
after_cell_Nums_5$Filter <- "5"
after_cell_Nums_10 <- data.frame(table(n_10$group))
after_cell_Nums_10$Filter <- "10"
after_cell_Nums_15 <- data.frame(table(n_15$group))
after_cell_Nums_15$Filter <- "15"
after_cell_Nums_20 <- data.frame(table(n_20$group))
after_cell_Nums_20$Filter <- "20"
after_cell_Nums_30 <- data.frame(table(n_30$group))
after_cell_Nums_30$Filter <- "30"
after_cell_Nums_40 <- data.frame(table(n_40$group))
after_cell_Nums_40$Filter <- "40"
after_cell_Nums_50 <- data.frame(table(n_50$group))
after_cell_Nums_50$Filter <- "50"

# Create a data frame for plotting
filter_data <- rbind(before_cell_Nums, after_cell_Nums_5, after_cell_Nums_10, after_cell_Nums_15, after_cell_Nums_20, after_cell_Nums_30, after_cell_Nums_40, after_cell_Nums_50)
print(filter_data)

p <- ggbarplot(filter_data, x = "Filter", y = "Freq",
    fill = "Var1", color = "Var1",
    position = position_dodge(0.8), lable=TRUE,
    palette = c("#33A02C", "#E31A1C")) + 
    xlab("nFeature Threshold") + 
    ylab("Cell Numbers")+theme(legend.text = element_text(size = 16), #图例文本字号
          legend.title = element_text(size = 18), #图例标题字号
          axis.text = element_text(size = 16), #坐标轴标签字号
          axis.title = element_text(size = 18)
    )
ggsave(paste0("1-3_Filter_nFeature",sample_name,".jpg"), p, width = 5, height = 4, dpi = 300)

#=================================================================
#+++++++++++++++++++++++Step 4 Single cell analysis ++++++++++++++
#=================================================================
if (median_nFeature_RNA > 10) {
  print("The median nFeature greater than 10, processing downstream analysis.")
 

#1. Expression Matrix
if (overlap == "T") {
  print("Overlap downstream analysis.")
  data_obj <- CreateSeuratObject(counts = new_data,project=sample_name,min.cells = 1, min.features = 15)
} else {
  data_obj <- CreateSeuratObject(counts = data,project=sample_name,min.cells = 1, min.features = 15)
  print("No overlap downstream analysis analysis.")

}

print("======================================================")
print(paste("The number of cells is: ", ncol(data_obj)))
print(paste("The number of genes is: ", nrow(data_obj)))
print("======================================================")
#2 Normalization and scaling

scRNA <- NormalizeData(data_obj)

#4 Scaling
scRNA.genes <- rownames(scRNA)
scRNA <- ScaleData(scRNA, features = scRNA.genes)

#3 Feature selection
scRNA <- FindVariableFeatures(scRNA, selection.method = "vst", nfeatures = 2000)


#5 Dimensional reduction and Clustering
scRNA_cluster <-  RunPCA(scRNA, features = VariableFeatures(object = scRNA))  %>%
                  RunUMAP(dims = 1:dim_num)  %>%
                  FindNeighbors(dims = 1:dim_num)  %>%
                  FindClusters(resolution = c(0.2, 0.4, 0.6))

p <- Seurat::DimPlot(scRNA_cluster, reduction = "umap", group.by = "RNA_snn_res.0.2",pt.size = 1)+
  theme(legend.text = element_text(size = 20), #图例文本字号
        axis.text = element_text(size = 18), #坐标轴标签字号
        axis.title = element_text(size = 18))+ scale_color_manual(values = mycolors)
ggsave(paste0("2-1_UMAP_0.2_",sample_name,".jpg"), p, width = 8, height = 6, dpi = 300)

p <- Seurat::DimPlot(scRNA_cluster, reduction = "umap", group.by = "RNA_snn_res.0.2",pt.size = 1,label= TRUE, label.size = 8)+
  theme(legend.text = element_text(size = 20), #图例文本字号
        axis.text = element_text(size = 18), #坐标轴标签字号
        axis.title = element_text(size = 18))+ scale_color_manual(values = mycolors)
ggsave(paste0("2-1-1_UMAP_0.2_label_",sample_name,".jpg"), p, width = 8, height = 6, dpi = 300)

p <- Seurat::DimPlot(scRNA_cluster, reduction = "umap", group.by = "RNA_snn_res.0.4",pt.size = 1)+
  theme(legend.text = element_text(size = 20), #图例文本字号
        axis.text = element_text(size = 18), #坐标轴标签字号
        axis.title = element_text(size = 18))+ scale_color_manual(values = mycolors)
ggsave(paste0("2-2_UMAP_0.4_",sample_name,".jpg"), p, width = 8, height = 6, dpi = 300)

p <- Seurat::DimPlot(scRNA_cluster, reduction = "umap", group.by = "RNA_snn_res.0.4",pt.size = 1,label= TRUE, label.size = 8)+
  theme(legend.text = element_text(size = 20), #图例文本字号
        axis.text = element_text(size = 18), #坐标轴标签字号
        axis.title = element_text(size = 18))+ scale_color_manual(values = mycolors)
ggsave(paste0("2-2-1_UMAP_0.4_label_",sample_name,".jpg"), p, width = 8, height = 6, dpi = 300)

P <- Seurat::DimPlot(scRNA_cluster, reduction = "umap", group.by = "RNA_snn_res.0.6",pt.size = 1)+
  theme(legend.text = element_text(size = 20), #图例文本字号
        axis.text = element_text(size = 18), #坐标轴标签字号
        axis.title = element_text(size = 18))+ scale_color_manual(values = mycolors)
ggsave(paste0("2-3_UMAP_0.6_",sample_name,".jpg"), P, width = 8, height = 6, dpi = 300)

p <- Seurat::DimPlot(scRNA_cluster, reduction = "umap", group.by = "RNA_snn_res.0.6",pt.size = 1,label= TRUE, label.size = 8)+
  theme(legend.text = element_text(size = 20), #图例文本字号
        axis.text = element_text(size = 18), #坐标轴标签字号
        axis.title = element_text(size = 18))+ scale_color_manual(values = mycolors)
ggsave(paste0("2-3-1_UMAP_0.6_label_",sample_name,".jpg"), p, width = 8, height = 6, dpi = 300)



#1. FeatureScatter
p <- FeatureScatter(scRNA_cluster, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")+theme_bw()
ggsave(paste0("2-0-1_FeatureScatter_",sample_name,".jpg"), p, width = 5, height = 4, dpi = 300)

#2. VariableFeatures
# Identify the 10 most highly variable genes
top10 <- head(VariableFeatures(scRNA_cluster), 10)
# plot variable features with and without labels
plot1 <- VariableFeaturePlot(scRNA_cluster)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)+theme_bw()

ggsave(paste0("2-0-2_VariableFeatures_",sample_name,".jpg"), plot2, width = 6, height = 4, dpi = 300)

#3. ElbowPlot
p <- ElbowPlot(scRNA_cluster,ndims = 50)+theme_bw()
ggsave(paste0("2-0-3_ElbowPlot_",sample_name,".jpg"), p, width = 5, height = 4, dpi = 300)


#=================================================================
#+++++++++++++++++++++++Step 5 Marker genes ++++++++++++++++++++++
#=================================================================

gff_data <- import(gff_file)
gff_info <- gff_data %>% as.data.frame() %>% select(locus_tag, gene, product) %>% filter(!is.na(locus_tag))


#Step 5-1 RNA_snn_res.0.2
cluster_num <- length(unique(scRNA_cluster$RNA_snn_res.0.2))
print(paste("The number of clusters in RNA_snn_res.0.2 is: ", cluster_num))
if (cluster_num < 2 || cluster_num > 15) {
  print("The number of clusters in RNA_snn_res.0.2 is less than 2 or more than 15, please check the clustering result.")
} else {
  print("The clustering result is valid.")
Idents(scRNA_cluster) <- "RNA_snn_res.0.2"
markers <- FindAllMarkers(scRNA_cluster)
markers$locus_tag <- sub("-", "_", markers$gene)
markers <- left_join(markers, gff_info, by = "locus_tag")
markers_df <- markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)
write.csv(markers_df, file = paste0("markers_top5_0.2_",sample_name,".csv"), quote = FALSE, row.names = FALSE)
write.csv(markers, file = paste0("marker_0.2_",sample_name,".csv"), quote = FALSE, row.names = FALSE)


features <- unique(markers_df$gene.x)
genes <- unique(markers_df$gene.y)
cluster_num <- length(unique(markers_df$cluster))
df <- DotPlot(scRNA_cluster, features = features) + RotatedAxis() +theme_bw() +
theme(legend.text = element_text(size = 15), 
      legend.title = element_text(size = 15), 
      axis.text = element_text(size = 16), 
      axis.title = element_text(size = 18), 
      axis.text.x = element_text(vjust = 0.5,angle=90) 
)+scale_color_gradient(low = "blue", high = "red") +scale_x_discrete(labels = genes)
ggsave(paste0("3-1_DotPlot_marker_0.2_",sample_name,".jpg"), df, width = 8, height = cluster_num, dpi = 300)
}



#Step 5-2 RNA_snn_res.0.4
cluster_num <- length(unique(scRNA_cluster$RNA_snn_res.0.4))
print(paste("The number of clusters in RNA_snn_res.0.4 is: ", cluster_num))
if (cluster_num < 2 || cluster_num > 15) {
  print("The number of clusters in RNA_snn_res.0.4 is less than 2 or more than 15, please check the clustering result.")
} else {
  print("The clustering result is valid.")
Idents(scRNA_cluster) <- "RNA_snn_res.0.4"
markers <- FindAllMarkers(scRNA_cluster)
markers$locus_tag <- sub("-", "_", markers$gene)
markers <- left_join(markers, gff_info, by = "locus_tag")
markers_df <- markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)

write.csv(markers_df, file = paste0("markers_top5_0.4_",sample_name,".csv"), quote = FALSE, row.names = FALSE)
write.csv(markers, file = paste0("marker_0.4_",sample_name,".csv"), quote = FALSE, row.names = FALSE)

features <- unique(markers_df$gene.x)
genes <- unique(markers_df$gene.y)
cluster_num <- length(unique(markers_df$cluster))
df <- DotPlot(scRNA_cluster, features = features) + RotatedAxis() +theme_bw() +
theme(legend.text = element_text(size = 15), 
      legend.title = element_text(size = 15), 
      axis.text = element_text(size = 16), 
      axis.title = element_text(size = 18), 
      axis.text.x = element_text(vjust = 0.5,angle=90) 
)+scale_color_gradient(low = "blue", high = "red") +scale_x_discrete(labels = genes)
ggsave(paste0("3-2_DotPlot_marker_0.4_",sample_name,".jpg"), df, width = cluster_num *1.8, height = cluster_num, dpi = 300)
}

#Step 5-3 RNA_snn_res.0.6
cluster_num <- length(unique(scRNA_cluster$RNA_snn_res.0.6))
print(paste("The number of clusters in RNA_snn_res.0.6 is: ", cluster_num))
if (cluster_num < 2 || cluster_num > 15) {
  print("The number of clusters in RNA_snn_res.0.6 is less than 2 or more than 15, please check the clustering result.")
} else {
  print("The clustering result is valid.")
Idents(scRNA_cluster) <- "RNA_snn_res.0.6"
markers <- FindAllMarkers(scRNA_cluster)
markers$locus_tag <- sub("-", "_", markers$gene)
markers <- left_join(markers, gff_info, by = "locus_tag")
markers_df <- markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)
write.csv(markers_df, file = paste0("markers_top5_0.6_",sample_name,".csv"), quote = FALSE, row.names = FALSE)
write.csv(markers, file = paste0("marker_0.6_",sample_name,".csv"), quote = FALSE, row.names = FALSE)

features <- unique(markers_df$gene.x)
genes <- unique(markers_df$gene.y)
cluster_num <- length(unique(markers_df$cluster))
df <- DotPlot(scRNA_cluster, features = features) + RotatedAxis() +theme_bw() +
theme(legend.text = element_text(size = 15), 
      legend.title = element_text(size = 15), 
      axis.text = element_text(size = 16), 
      axis.title = element_text(size = 18), 
      axis.text.x = element_text(vjust = 0.5,angle=90) 
)+scale_color_gradient(low = "blue", high = "red") +scale_x_discrete(labels = genes)
ggsave(paste0("3-3_DotPlot_marker_0.6_",sample_name,".jpg"), df, width = cluster_num *1.8, height = cluster_num, dpi = 300)

}
} else {
  print("The median nFeature is less than or equal to 10, don't perform downstream analysis.")
  
}