# ============================================================================
# 单细胞聚类分析完整教程
# 从最底层的单细胞数据结构到完成聚类分析
# ============================================================================
# 
# 本脚本将带你从最基础的单细胞数据开始，一步步完成聚类分析
# 按照"输入数据 → 中间步骤 → 聚类结果"三个层次进行
#
# ============================================================================

# ============================================================================
# 第一部分：环境准备和包安装
# ============================================================================

# 设置随机种子，确保结果可重复
set.seed(12345)

# 检查并安装必要的R包
# Seurat是最流行的单细胞分析包，功能全面
cat("正在检查并安装必要的R包...\n")

# 检查Seurat包
if (!require("Seurat", quietly = TRUE)) {
  install.packages("Seurat")
  library(Seurat)
}

# 检查其他辅助包
if (!require("dplyr", quietly = TRUE)) {
  install.packages("dplyr")
  library(dplyr)
}

if (!require("ggplot2", quietly = TRUE)) {
  install.packages("ggplot2")
  library(ggplot2)
}

cat("所有必要的包已加载完成！\n\n")

# 创建输出目录（如果不存在）
output_figures_dir <- "../output/figures"
output_tables_dir <- "../output/tables"
if (!dir.exists(output_figures_dir)) {
  dir.create(output_figures_dir, recursive = TRUE)
  cat("已创建输出目录：", output_figures_dir, "\n")
}
if (!dir.exists(output_tables_dir)) {
  dir.create(output_tables_dir, recursive = TRUE)
  cat("已创建输出目录：", output_tables_dir, "\n")
}
cat("\n")

# ============================================================================
# 第二部分：创建原始数据矩阵（细胞×基因）
# ============================================================================

separator_line <- paste0(rep("=", 20), collapse = "")
cat(separator_line, "\n")
cat("第二部分：创建原始数据矩阵（细胞×基因）\n")
cat(separator_line, "\n\n")

# ----------------------------------------------------------------------------
# 核心概念：原始数据是一个大矩阵
# ----------------------------------------------------------------------------
# 
# 单细胞测序的原始数据本质上就是一个巨大的矩阵：
# - 行（rows）：代表细胞（cell），每个细胞是一个样本
# - 列（columns）：代表基因（gene），每个基因是一个特征
# - 矩阵中的数值：每个细胞中每个基因的表达量
# 
# 可以想象成一个巨大的Excel表格：
# 每一行是一名"病人"（细胞），每一列是一个"化验指标"（基因）
# 
# 例如：
#           基因1  基因2  基因3  ...  基因10000
# 细胞1      5      0      12    ...    3
# 细胞2      8      2      0     ...    15
# 细胞3      1      10     5     ...    0
# ...
# 细胞5000   20     3      8     ...    7
# 
# ----------------------------------------------------------------------------

# 生成模拟的单细胞表达矩阵
# 为了教学目的，我们创建一个包含多个细胞类型的模拟数据

cat("正在生成模拟的单细胞表达矩阵...\n")

# 设置参数
n_cells <- 1000      # 细胞数量：1000个细胞
n_genes <- 2000      # 基因数量：2000个基因
n_clusters <- 4      # 我们将模拟4种不同的细胞类型

# 创建基因名称（Gene1, Gene2, ..., Gene2000）
gene_names <- paste0("Gene", 1:n_genes)

# 创建细胞名称（Cell1, Cell2, ..., Cell1000）
cell_names <- paste0("Cell", 1:n_cells)

# 初始化表达矩阵（全零矩阵）
# 这是一个 n_cells 行 × n_genes 列的矩阵
expression_matrix <- matrix(0, nrow = n_cells, ncol = n_genes)

# 设置行名和列名
rownames(expression_matrix) <- cell_names
colnames(expression_matrix) <- gene_names

# 为了模拟真实的单细胞数据，我们需要：
# 1. 每个细胞类型有特定的"特征基因"（高表达）
# 2. 大部分基因表达量很低（符合真实情况）
# 3. 添加一些随机噪声

cat("正在模拟不同细胞类型的表达模式...\n")

# 将细胞分成4组，每组代表一种细胞类型
cells_per_cluster <- n_cells / n_clusters

for (cluster_id in 1:n_clusters) {
  # 确定这个簇的细胞范围
  start_idx <- (cluster_id - 1) * cells_per_cluster + 1
  end_idx <- cluster_id * cells_per_cluster
  
  # 为这个细胞类型定义特征基因（每个类型有50个特征基因）
  marker_genes_start <- (cluster_id - 1) * 50 + 1
  marker_genes_end <- cluster_id * 50
  
  # 对于这个细胞类型：
  # - 特征基因：高表达（模拟值在50-100之间）
  # - 其他基因：低表达（模拟值在0-5之间）
  
  for (cell_idx in start_idx:end_idx) {
    # 特征基因：高表达
    expression_matrix[cell_idx, marker_genes_start:marker_genes_end] <- 
      rpois(50, lambda = 75)  # 泊松分布，平均表达量75
    
    # 其他基因：低表达（大部分为0，少数有低表达）
    other_genes <- setdiff(1:n_genes, marker_genes_start:marker_genes_end)
    expression_matrix[cell_idx, other_genes] <- 
      rpois(length(other_genes), lambda = 0.5)  # 平均表达量0.5
  }
}

# 查看原始数据矩阵的基本信息
cat("\n原始表达矩阵的基本信息：\n")
cat("矩阵维度（行数 × 列数）：", dim(expression_matrix), "\n")
cat("行数（细胞数量）：", nrow(expression_matrix), "\n")
cat("列数（基因数量）：", ncol(expression_matrix), "\n")
cat("矩阵中总元素数：", length(expression_matrix), "\n")
cat("矩阵中非零元素数：", sum(expression_matrix > 0), "\n")
cat("矩阵中非零元素比例：", round(100 * sum(expression_matrix > 0) / length(expression_matrix), 2), "%\n")

# 查看矩阵的前几行和前几列
cat("\n矩阵的前5行、前5列：\n")
print(expression_matrix[1:5, 1:5])

# 查看每个基因在所有细胞中的总表达量
cat("\n每个基因在所有细胞中的总表达量（前10个基因）：\n")
gene_totals <- colSums(expression_matrix)
print(head(gene_totals, 10))

# 查看每个细胞中检测到的基因总数（非零基因数）
cat("\n每个细胞中检测到的基因数量（前10个细胞）：\n")
genes_per_cell <- rowSums(expression_matrix > 0)
print(head(genes_per_cell, 10))

cat("\n原始数据矩阵创建完成！\n")
cat("这是一个典型的单细胞表达矩阵：", n_cells, "个细胞 ×", n_genes, "个基因\n\n")

# ============================================================================
# 第三部分：数据预处理和标准化
# ============================================================================

cat(separator_line, "\n")
cat("第三部分：数据预处理和标准化\n")
cat(separator_line, "\n")

# ----------------------------------------------------------------------------
# 核心概念：Seurat对象
# ----------------------------------------------------------------------------
# 
# Seurat是单细胞分析中最流行的R包，它使用一种特殊的数据结构来存储单细胞数据
# 这个结构叫做"Seurat对象"
# 
# Seurat对象包含：
# 1. 原始表达矩阵（我们刚创建的）
# 2. 标准化后的表达矩阵
# 3. 细胞的元数据（metadata）：每个细胞的各种信息
# 4. 基因的元数据：每个基因的各种信息
# 5. 降维结果（PCA、UMAP等）
# 6. 聚类结果
# 
# 可以把它想象成一个"数据容器"，把所有相关信息都装在一起
# 
# ----------------------------------------------------------------------------

cat("正在创建Seurat对象...\n")

# 创建Seurat对象
# 注意：Seurat要求矩阵的格式是"基因×细胞"（行是基因，列是细胞）
# 而我们的矩阵是"细胞×基因"（行是细胞，列是基因）
# 所以需要转置（transpose）
seurat_obj <- CreateSeuratObject(
  counts = t(expression_matrix),  # 转置：从"细胞×基因"变成"基因×细胞"
  project = "SingleCellTutorial", # 项目名称
  min.cells = 3,                  # 至少在3个细胞中表达的基因才保留
  min.features = 200             # 每个细胞至少表达200个基因才保留
)

cat("Seurat对象创建完成！\n")
cat("Seurat对象的基本信息：\n")
print(seurat_obj)

# 查看Seurat对象中存储了什么
cat("\nSeurat对象包含的数据：\n")
# Seurat 5.x使用layers而不是@counts和@data
if ("counts" %in% names(seurat_obj@assays$RNA@layers)) {
  cat("- 原始表达矩阵（counts）：", dim(seurat_obj@assays$RNA@layers[["counts"]]), "\n")
} else {
  cat("- 原始表达矩阵（counts）：", dim(seurat_obj@assays$RNA@layers[[1]]), "\n")
}
if ("data" %in% names(seurat_obj@assays$RNA@layers)) {
  cat("- 标准化表达矩阵（data）：", dim(seurat_obj@assays$RNA@layers[["data"]]), "\n")
} else {
  cat("- 标准化表达矩阵（data）：尚未标准化\n")
}
cat("- 细胞数量：", ncol(seurat_obj), "\n")
cat("- 基因数量：", nrow(seurat_obj), "\n")

# ----------------------------------------------------------------------------
# 数据标准化（Normalization）
# ----------------------------------------------------------------------------
# 
# 为什么需要标准化？
# 不同细胞的测序深度（sequencing depth）可能不同
# 也就是说，有些细胞测到的RNA总量多，有些少
# 如果不标准化，我们无法公平地比较不同细胞之间的基因表达
# 
# 标准化后的矩阵仍然是"基因×细胞"的格式
# 但数值经过了校正，使得不同细胞之间可以公平比较
# 
# ----------------------------------------------------------------------------

cat("\n正在进行数据标准化...\n")

# 标准化数据
# 默认使用LogNormalize方法：
# 1. 对每个细胞，计算总表达量
# 2. 将每个基因的表达量除以总表达量，再乘以一个缩放因子（默认10000）
# 3. 取对数（log转换）
seurat_obj <- NormalizeData(
  object = seurat_obj,
  normalization.method = "LogNormalize",
  scale.factor = 10000
)

cat("数据标准化完成！\n")
# Seurat 5.x使用layers
if ("data" %in% names(seurat_obj@assays$RNA@layers)) {
  cat("标准化后的表达矩阵维度：", dim(seurat_obj@assays$RNA@layers[["data"]]), "\n")
} else {
  cat("标准化后的表达矩阵维度：", dim(seurat_obj@assays$RNA@layers[[1]]), "\n")
}

# 查看标准化前后的数据对比
cat("\n标准化前后的数据对比（第一个基因，前5个细胞）：\n")
cat("标准化前（原始counts）：\n")
# Seurat 5.x使用layers
if ("counts" %in% names(seurat_obj@assays$RNA@layers)) {
  print(as.vector(seurat_obj@assays$RNA@layers[["counts"]][1, 1:5]))
} else {
  print(as.vector(seurat_obj@assays$RNA@layers[[1]][1, 1:5]))
}
cat("标准化后（data）：\n")
if ("data" %in% names(seurat_obj@assays$RNA@layers)) {
  print(as.vector(seurat_obj@assays$RNA@layers[["data"]][1, 1:5]))
} else {
  print(as.vector(seurat_obj@assays$RNA@layers[[1]][1, 1:5]))
}

# ----------------------------------------------------------------------------
# 识别高变基因（Highly Variable Features）
# ----------------------------------------------------------------------------
# 
# 为什么需要高变基因？
# 在单细胞数据中，有成千上万个基因
# 但并不是所有基因都对区分不同细胞类型有用
# 
# 高变基因（Highly Variable Features, HVF）是指：
# - 在不同细胞之间表达量变化很大的基因
# - 这些基因通常能帮助我们区分不同的细胞类型
# 
# 例如：
# - 基因A在所有细胞中表达量都差不多 → 不是高变基因，对聚类帮助不大
# - 基因B在某些细胞中高表达，某些细胞中低表达 → 是高变基因，对聚类很有用
# 
# 通常我们会选择2000-3000个高变基因用于后续分析
# 
# ----------------------------------------------------------------------------

cat("\n正在识别高变基因...\n")

# 识别高变基因
seurat_obj <- FindVariableFeatures(
  object = seurat_obj,
  selection.method = "vst",  # 使用vst方法
  nfeatures = 2000           # 选择2000个高变基因
)

cat("高变基因识别完成！\n")

# 查看高变基因
variable_genes <- VariableFeatures(seurat_obj)
cat("识别到的高变基因数量：", length(variable_genes), "\n")
cat("前10个高变基因：\n")
print(head(variable_genes, 10))

# 可视化：高变基因的识别结果
# 这个图展示了每个基因的：
# - 平均表达量（x轴）
# - 表达量变异程度（y轴）
# - 红色点表示被选为高变基因的基因
cat("\n正在生成高变基因可视化图...\n")
png(file.path(output_figures_dir, "variable_features_plot.png"), width = 800, height = 600)
print(LabelPoints(
  plot = VariableFeaturePlot(seurat_obj),
  points = head(variable_genes, 10),
  repel = TRUE
))
dev.off()
cat("高变基因可视化图已保存为：", file.path(output_figures_dir, "variable_features_plot.png"), "\n")

# ----------------------------------------------------------------------------
# 数据缩放（Scaling）
# ----------------------------------------------------------------------------
# 
# 缩放（Scaling）是将数据标准化到均值为0、标准差为1
# 这对于PCA等降维方法很重要
# 
# 缩放后的数据仍然是"基因×细胞"的格式
# 
# ----------------------------------------------------------------------------

cat("\n正在进行数据缩放...\n")

# 缩放数据（只对高变基因进行缩放）
seurat_obj <- ScaleData(
  object = seurat_obj,
  features = variable_genes
)

cat("数据缩放完成！\n")
# Seurat 5.x使用layers
if ("scale.data" %in% names(seurat_obj@assays$RNA@layers)) {
  cat("缩放后的表达矩阵维度：", dim(seurat_obj@assays$RNA@layers[["scale.data"]]), "\n")
} else {
  cat("缩放后的表达矩阵维度：", "已缩放（存储在layers中）\n")
}

cat("\n数据预处理和标准化完成！\n\n")

# ============================================================================
# 第四部分：降维分析
# ============================================================================

cat(separator_line, "\n")
cat("第四部分：降维分析\n")
cat(separator_line, "\n")

# ----------------------------------------------------------------------------
# 核心概念：降维（Dimensionality Reduction）
# ----------------------------------------------------------------------------
# 
# 问题：我们有2000个基因，每个细胞需要用2000个数字来描述
# 这太多了！我们无法在2000维空间中可视化数据
# 
# 解决方案：降维
# 将每个细胞从"2000维空间"映射到"低维空间"（比如2维或50维）
# 
# 降维后的数据结构：
# - 每个细胞不再用2000个基因来描述
# - 而是用2-50个数字（坐标）来描述
# - 可以想象成：每个细胞变成了"平面/空间中的一个点"
# 
# 常见的降维方法：
# 1. PCA（主成分分析）：线性降维，得到主成分（Principal Components）
# 2. UMAP：非线性降维，得到2D或3D坐标，适合可视化
# 3. t-SNE：非线性降维，类似UMAP
# 
# ----------------------------------------------------------------------------

# ----------------------------------------------------------------------------
# PCA降维
# ----------------------------------------------------------------------------
# 
# PCA（Principal Component Analysis，主成分分析）
# 
# PCA的结果是一个"细胞×主成分"的矩阵
# 例如，如果我们选择50个主成分：
# - 矩阵有 n_cells 行（每个细胞一行）
# - 矩阵有 50 列（每个主成分一列）
# - 每个数值表示：这个细胞在这个主成分上的"得分"
# 
# 主成分1（PC1）通常捕获最大的变异
# 主成分2（PC2）捕获第二大的变异
# 以此类推
# 
# ----------------------------------------------------------------------------

cat("正在进行PCA降维...\n")

# 运行PCA
# 只使用高变基因进行PCA
seurat_obj <- RunPCA(
  object = seurat_obj,
  features = variable_genes,
  npcs = 50  # 计算前50个主成分
)

cat("PCA降维完成！\n")

# 查看PCA结果
# PCA结果存储在 seurat_obj@reductions$pca@cell.embeddings
# 这是一个"细胞×主成分"的矩阵
pca_coords <- seurat_obj@reductions$pca@cell.embeddings
cat("PCA坐标矩阵维度：", dim(pca_coords), "\n")
cat("行数（细胞数）：", nrow(pca_coords), "\n")
cat("列数（主成分数）：", ncol(pca_coords), "\n")
cat("前5个细胞在前5个主成分上的坐标：\n")
print(pca_coords[1:5, 1:5])

# 查看每个主成分解释的变异比例
pca_var <- seurat_obj@reductions$pca@stdev^2
pca_var_percent <- 100 * pca_var / sum(pca_var)
cat("\n前10个主成分解释的变异比例：\n")
print(round(pca_var_percent[1:10], 2))
cat("前10个主成分累计解释的变异比例：", 
    round(sum(pca_var_percent[1:10]), 2), "%\n")

# 可视化PCA结果
cat("\n正在生成PCA可视化图...\n")
png(file.path(output_figures_dir, "pca_plot.png"), width = 1200, height = 400)
print(DimPlot(seurat_obj, reduction = "pca", dims = c(1, 2)))
dev.off()
cat("PCA可视化图已保存为：", file.path(output_figures_dir, "pca_plot.png"), "\n")

# 查看哪些基因对每个主成分贡献最大
cat("\n对PC1贡献最大的前5个基因：\n")
top_pc1_genes <- head(VariableFeatures(seurat_obj)[order(
  abs(seurat_obj@reductions$pca@feature.loadings[, 1]), 
  decreasing = TRUE
)], 5)
print(top_pc1_genes)

# ----------------------------------------------------------------------------
# UMAP降维
# ----------------------------------------------------------------------------
# 
# UMAP（Uniform Manifold Approximation and Projection）
# 
# UMAP是一种非线性降维方法，特别适合可视化
# 它将高维数据映射到2D或3D空间
# 
# UMAP的结果是一个"细胞×坐标"的矩阵
# 对于2D UMAP：
# - 矩阵有 n_cells 行（每个细胞一行）
# - 矩阵有 2 列（UMAP_1 和 UMAP_2）
# - 每个数值表示：这个细胞在2D空间中的位置
# 
# 在UMAP图中：
# - 每个点代表一个细胞
# - 距离近的点表示相似的细胞
# - 距离远的点表示不同的细胞
# 
# ----------------------------------------------------------------------------

cat("\n正在进行UMAP降维...\n")

# 运行UMAP
# UMAP基于PCA结果进行计算（使用前30个主成分）
seurat_obj <- RunUMAP(
  object = seurat_obj,
  dims = 1:30,  # 使用前30个主成分
  reduction = "pca"
)

cat("UMAP降维完成！\n")

# 查看UMAP结果
# UMAP结果存储在 seurat_obj@reductions$umap@cell.embeddings
# 这是一个"细胞×坐标"的矩阵（2列：UMAP_1 和 UMAP_2）
umap_coords <- seurat_obj@reductions$umap@cell.embeddings
cat("UMAP坐标矩阵维度：", dim(umap_coords), "\n")
cat("行数（细胞数）：", nrow(umap_coords), "\n")
cat("列数（坐标维度）：", ncol(umap_coords), "\n")
cat("前5个细胞的UMAP坐标：\n")
print(umap_coords[1:5, ])

# 可视化UMAP结果
cat("\n正在生成UMAP可视化图...\n")
png(file.path(output_figures_dir, "umap_plot.png"), width = 800, height = 600)
print(DimPlot(seurat_obj, reduction = "umap", label = TRUE))
dev.off()
cat("UMAP可视化图已保存为：", file.path(output_figures_dir, "umap_plot.png"), "\n")

cat("\n降维分析完成！\n")
cat("现在每个细胞可以用2个数字（UMAP坐标）来描述，而不是2000个基因！\n\n")

# ============================================================================
# 第五部分：聚类分析
# ============================================================================

cat(separator_line, "\n")
cat("第五部分：聚类分析\n")
cat(separator_line, "\n")

# ----------------------------------------------------------------------------
# 核心概念：聚类（Clustering）
# ----------------------------------------------------------------------------
# 
# 聚类的目标：将相似的细胞分组
# 
# 聚类过程：
# 1. 构建KNN图（K-Nearest Neighbors Graph）
#    - 找到每个细胞的"邻居"（最相似的细胞）
#    - 形成一个"细胞网络图"
# 
# 2. 聚类算法（如Louvain算法）
#    - 在这个网络上找到"社区"（communities）
#    - 每个社区就是一个"簇"（cluster）
# 
# 聚类结果：
# - 一个"聚类标签向量"
# - 长度 = 细胞数量
# - 第 i 个元素 = 第 i 个细胞属于第几类
# - 例如：[0, 0, 1, 1, 2, 0, 1, ...]
#   表示：细胞1和细胞2属于簇0，细胞3和细胞4属于簇1，等等
# 
# ----------------------------------------------------------------------------

# ----------------------------------------------------------------------------
# 构建KNN图（K-Nearest Neighbors Graph）
# ----------------------------------------------------------------------------
# 
# KNN图是一个"细胞网络"
# - 每个细胞是一个"节点"
# - 如果两个细胞相似，它们之间有一条"边"
# 
# 这个图基于PCA结果构建（使用前30个主成分）
# 
# ----------------------------------------------------------------------------

cat("正在构建KNN图...\n")

# 构建KNN图
seurat_obj <- FindNeighbors(
  object = seurat_obj,
  dims = 1:30,  # 使用前30个主成分
  reduction = "pca"
)

cat("KNN图构建完成！\n")

# KNN图存储在 seurat_obj@graphs 中
# 主要有两个图：
# - RNA_nn：最近邻图（Nearest Neighbors）
# - RNA_snn：共享最近邻图（Shared Nearest Neighbors）
cat("KNN图已存储在Seurat对象中\n")

# ----------------------------------------------------------------------------
# 聚类分析
# ----------------------------------------------------------------------------
# 
# 使用Louvain算法进行聚类
# 这个算法会在KNN图上找到"社区"
# 
# resolution参数控制聚类的"精细程度"：
# - resolution 小 → 簇的数量少，每个簇包含更多细胞
# - resolution 大 → 簇的数量多，每个簇包含更少细胞
# 
# ----------------------------------------------------------------------------

cat("\n正在进行聚类分析...\n")

# 聚类分析
seurat_obj <- FindClusters(
  object = seurat_obj,
  resolution = 0.5  # 分辨率参数，可以调整
)

cat("聚类分析完成！\n")

# ----------------------------------------------------------------------------
# 查看聚类结果
# ----------------------------------------------------------------------------
# 
# 聚类结果存储在 seurat_obj@meta.data$seurat_clusters
# 这是一个"聚类标签向量"
# 
# 数据结构：
# - 长度 = 细胞数量
# - 每个元素是一个因子（factor），表示该细胞属于哪个簇
# - 簇的编号通常是 0, 1, 2, 3, ...
# 
# ----------------------------------------------------------------------------

# 提取聚类标签
cluster_labels <- seurat_obj@meta.data$seurat_clusters

cat("\n聚类结果：\n")
cat("聚类标签向量的长度（细胞数）：", length(cluster_labels), "\n")
cat("识别到的簇数量：", length(unique(cluster_labels)), "\n")
cat("每个簇包含的细胞数量：\n")
print(table(cluster_labels))

# 查看前20个细胞的聚类标签
cat("\n前20个细胞的聚类标签：\n")
print(head(cluster_labels, 20))

# 查看每个簇的细胞名称（前5个细胞）
cat("\n每个簇的前5个细胞：\n")
for (cluster_id in sort(unique(cluster_labels))) {
  cells_in_cluster <- names(cluster_labels)[cluster_labels == cluster_id]
  cat("簇", cluster_id, "的前5个细胞：", 
      paste(head(cells_in_cluster, 5), collapse = ", "), "\n")
}

# 可视化聚类结果
cat("\n正在生成聚类结果可视化图...\n")
png(file.path(output_figures_dir, "clustering_plot.png"), width = 800, height = 600)
print(DimPlot(seurat_obj, reduction = "umap", label = TRUE, pt.size = 0.5))
dev.off()
cat("聚类结果可视化图已保存为：", file.path(output_figures_dir, "clustering_plot.png"), "\n")

cat("\n聚类分析完成！\n")
cat("每个细胞现在都有一个'簇标签'，表示它属于哪个细胞类型组。\n\n")

# ============================================================================
# 第六部分：结果分析和可视化
# ============================================================================

cat(separator_line, "\n")
cat("第六部分：结果分析和可视化\n")
cat(separator_line, "\n")

# ----------------------------------------------------------------------------
# 在UMAP图上用颜色表示不同簇
# ----------------------------------------------------------------------------

cat("正在生成带聚类标签的UMAP图...\n")

# 创建更美观的UMAP图
png(file.path(output_figures_dir, "umap_with_clusters.png"), width = 1000, height = 800)
print(DimPlot(
  seurat_obj, 
  reduction = "umap", 
  label = TRUE,           # 显示簇标签
  label.size = 4,         # 标签大小
  pt.size = 0.5,          # 点的大小
  group.by = "seurat_clusters"  # 按聚类结果分组
))
dev.off()
cat("带聚类标签的UMAP图已保存为：", file.path(output_figures_dir, "umap_with_clusters.png"), "\n")

# ----------------------------------------------------------------------------
# 识别每个簇的特征基因
# ----------------------------------------------------------------------------
# 
# 特征基因（Marker Genes）是指：
# - 在某个簇中高表达的基因
# - 在其他簇中低表达的基因
# 
# 这些基因可以帮助我们理解：
# - 这个簇可能是什么细胞类型
# - 这个簇有什么特殊功能
# 
# 特征基因列表的数据结构：
# - 一个数据框（data.frame）
# - 每一行代表一个基因
# - 列包括：
#   - gene：基因名称
#   - cluster：属于哪个簇
#   - p_val：统计显著性（p值）
#   - avg_log2FC：平均log2倍数变化（这个簇相对于其他簇）
#   - pct.1：在这个簇中表达该基因的细胞比例
#   - pct.2：在其他簇中表达该基因的细胞比例
# 
# ----------------------------------------------------------------------------

cat("\n正在识别每个簇的特征基因...\n")
cat("这可能需要一些时间，请耐心等待...\n")

# 识别所有簇的特征基因
# 只使用正标记（positive markers）：在这个簇中高表达的基因
all_markers <- FindAllMarkers(
  object = seurat_obj,
  only.pos = TRUE,        # 只找正标记（高表达的基因）
  min.pct = 0.25,         # 至少在25%的细胞中表达
  logfc.threshold = 0.25  # log2倍数变化阈值
)

cat("特征基因识别完成！\n")

# 查看特征基因结果
cat("\n特征基因列表的基本信息：\n")
cat("总基因数：", nrow(all_markers), "\n")
cat("数据框的列：", paste(colnames(all_markers), collapse = ", "), "\n")
cat("\n前10个特征基因：\n")
print(head(all_markers, 10))

# 查看每个簇的特征基因数量
cat("\n每个簇的特征基因数量：\n")
markers_per_cluster <- table(all_markers$cluster)
print(markers_per_cluster)

# 查看每个簇的top 5特征基因
cat("\n每个簇的top 5特征基因：\n")
for (cluster_id in sort(unique(all_markers$cluster))) {
  cluster_markers <- all_markers[all_markers$cluster == cluster_id, ]
  # 按p值排序，选择top 5
  top_markers <- head(cluster_markers[order(cluster_markers$p_val_adj), ], 5)
  cat("\n簇", cluster_id, "的top 5特征基因：\n")
  print(top_markers[, c("gene", "p_val_adj", "avg_log2FC", "pct.1", "pct.2")])
}

# ----------------------------------------------------------------------------
# 可视化特征基因的表达
# ----------------------------------------------------------------------------

cat("\n正在生成特征基因表达热图...\n")

# 选择每个簇的top 3特征基因
top_markers_per_cluster <- all_markers %>%
  group_by(cluster) %>%
  top_n(n = 3, wt = avg_log2FC)

# 创建热图
png(file.path(output_figures_dir, "marker_genes_heatmap.png"), width = 1200, height = 800)
print(DoHeatmap(
  seurat_obj,
  features = top_markers_per_cluster$gene,
  group.by = "seurat_clusters",
  size = 3
))
dev.off()
cat("特征基因表达热图已保存为：", file.path(output_figures_dir, "marker_genes_heatmap.png"), "\n")

# 创建特征基因的UMAP表达图
cat("\n正在生成特征基因UMAP表达图...\n")

# 选择每个簇的top 1特征基因
top1_markers <- all_markers %>%
  group_by(cluster) %>%
  top_n(n = 1, wt = avg_log2FC)

# 可视化前4个特征基因
if (length(top1_markers$gene) >= 4) {
  png(file.path(output_figures_dir, "marker_genes_umap.png"), width = 1600, height = 1200)
  print(FeaturePlot(
    seurat_obj,
    features = head(top1_markers$gene, 4),
    reduction = "umap",
    ncol = 2,
    pt.size = 0.3
  ))
  dev.off()
  cat("特征基因UMAP表达图已保存为：", file.path(output_figures_dir, "marker_genes_umap.png"), "\n")
}

cat("\n结果分析和可视化完成！\n\n")

# ============================================================================
# 第七部分：数据导出和总结
# ============================================================================

cat(separator_line, "\n")
cat("第七部分：数据导出和总结\n")
cat(separator_line, "\n")

# ----------------------------------------------------------------------------
# 提取关键结果
# ----------------------------------------------------------------------------
# 
# 聚类分析完成后，我们通常需要提取以下关键结果：
# 
# 1. 聚类标签向量
#    - 每个细胞属于哪个簇
#    - 格式：一个向量，长度 = 细胞数
# 
# 2. 每个簇的特征基因列表
#    - 每个簇的代表性基因
#    - 格式：一个数据框，包含基因名、簇编号、统计信息等
# 
# 3. 可视化坐标 + 簇标签
#    - UMAP坐标（2D坐标）
#    - 加上每个细胞的簇标签
#    - 格式：一个数据框，列包括：细胞名、UMAP_1、UMAP_2、cluster
# 
# ----------------------------------------------------------------------------

cat("正在提取关键结果...\n")

# 1. 提取聚类标签向量
cluster_labels_vector <- as.character(seurat_obj@meta.data$seurat_clusters)
names(cluster_labels_vector) <- rownames(seurat_obj@meta.data)

cat("\n1. 聚类标签向量：\n")
cat("   长度（细胞数）：", length(cluster_labels_vector), "\n")
cat("   前10个细胞的标签：\n")
print(head(cluster_labels_vector, 10))

# 2. 提取特征基因列表（已经在上一步计算了）
cat("\n2. 每个簇的特征基因列表：\n")
cat("   总基因数：", nrow(all_markers), "\n")
cat("   数据框结构：\n")
print(str(all_markers))

# 3. 提取可视化坐标 + 簇标签
umap_with_clusters <- data.frame(
  cell = rownames(umap_coords),
  UMAP_1 = umap_coords[, 1],
  UMAP_2 = umap_coords[, 2],
  cluster = cluster_labels_vector
)

cat("\n3. 可视化坐标 + 簇标签：\n")
cat("   数据框维度：", dim(umap_with_clusters), "\n")
cat("   前5行：\n")
print(head(umap_with_clusters, 5))

# 保存结果到文件
cat("\n正在保存结果到文件...\n")

# 保存聚类标签
write.csv(
  data.frame(cell = names(cluster_labels_vector), 
             cluster = cluster_labels_vector),
  file = file.path(output_tables_dir, "cluster_labels.csv"),
  row.names = FALSE
)
cat("   聚类标签已保存为：", file.path(output_tables_dir, "cluster_labels.csv"), "\n")

# 保存特征基因列表
write.csv(
  all_markers,
  file = file.path(output_tables_dir, "marker_genes.csv"),
  row.names = FALSE
)
cat("   特征基因列表已保存为：", file.path(output_tables_dir, "marker_genes.csv"), "\n")

# 保存可视化坐标
write.csv(
  umap_with_clusters,
  file = file.path(output_tables_dir, "umap_coordinates_with_clusters.csv"),
  row.names = FALSE
)
cat("   可视化坐标已保存为：", file.path(output_tables_dir, "umap_coordinates_with_clusters.csv"), "\n")

# ----------------------------------------------------------------------------
# 总结：数据转换过程
# ----------------------------------------------------------------------------
# 
# 让我们回顾一下整个流程中数据是如何转换的：
# 
# 1. 输入数据：细胞 × 基因 的大矩阵
#    - 1000个细胞 × 2000个基因
#    - 每个数值是原始表达量（counts）
# 
# 2. 标准化后的表达矩阵
#    - 仍然是 细胞 × 基因 的格式（在Seurat中存储为 基因 × 细胞）
#    - 数值经过了校正、缩放，方便比较不同细胞
# 
# 3. 降维后的坐标（低维表示）
#    - PCA：细胞 × 50个主成分
#    - UMAP：细胞 × 2个坐标（UMAP_1, UMAP_2）
#    - 每个细胞不再用2000个基因来描述，而是用2-50个数字坐标来描述
# 
# 4. 聚类后的结果
#    - 聚类标签向量：长度 = 细胞数，每个元素是簇编号
#    - 特征基因列表：每个簇的代表性基因
#    - 可视化坐标 + 簇标签：细胞 × (UMAP_1, UMAP_2, cluster)
# 
# ----------------------------------------------------------------------------

cat("\n", separator_line, "\n")
cat("数据转换过程总结\n")
cat(separator_line, "\n\n")

cat("1. 输入数据：\n")
cat("   格式：细胞 × 基因 的大矩阵\n")
cat("   维度：", n_cells, "个细胞 ×", n_genes, "个基因\n")
cat("   内容：每个细胞中每个基因的原始表达量\n\n")

cat("2. 标准化后的表达矩阵：\n")
cat("   格式：仍然是 细胞 × 基因（在Seurat中为 基因 × 细胞）\n")
cat("   维度：", ncol(seurat_obj), "个细胞 ×", nrow(seurat_obj), "个基因\n")
cat("   内容：经过标准化和缩放后的表达量，方便比较不同细胞\n\n")

cat("3. 降维后的坐标：\n")
cat("   PCA：", nrow(pca_coords), "个细胞 ×", ncol(pca_coords), "个主成分\n")
cat("   UMAP：", nrow(umap_coords), "个细胞 ×", ncol(umap_coords), "个坐标\n")
cat("   内容：每个细胞在低维空间中的位置\n\n")

cat("4. 聚类后的结果：\n")
cat("   聚类标签向量：长度 =", length(cluster_labels_vector), "（每个细胞一个标签）\n")
cat("   特征基因列表：", nrow(all_markers), "个基因-簇对\n")
cat("   可视化坐标 + 簇标签：", nrow(umap_with_clusters), "个细胞 × 4列\n")
cat("   内容：每个细胞属于哪个簇，以及每个簇的代表性基因\n\n")

cat(separator_line, "\n")
cat("单细胞聚类分析教程完成！\n")
cat(separator_line, "\n\n")

cat("生成的文件：\n")
cat("  图表文件（保存在 output/figures/）：\n")
cat("    - variable_features_plot.png：高变基因识别图\n")
cat("    - pca_plot.png：PCA降维结果图\n")
cat("    - umap_plot.png：UMAP降维结果图\n")
cat("    - clustering_plot.png：聚类结果图\n")
cat("    - umap_with_clusters.png：带聚类标签的UMAP图\n")
cat("    - marker_genes_heatmap.png：特征基因表达热图\n")
cat("    - marker_genes_umap.png：特征基因UMAP表达图\n")
cat("  数据文件（保存在 output/tables/）：\n")
cat("    - cluster_labels.csv：聚类标签\n")
cat("    - marker_genes.csv：特征基因列表\n")
cat("    - umap_coordinates_with_clusters.csv：可视化坐标和簇标签\n\n")

cat("感谢使用本教程！\n")

