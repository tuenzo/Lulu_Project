separator <- paste0(rep("=", 20), collapse = "")
# ============================================================================
# 自动安装必要的R包
# ============================================================================
# 
# 这个脚本会自动检查并安装运行单细胞聚类分析所需的所有R包
# 运行方法：在R或RStudio中运行 source("install_packages.R")
#
# ============================================================================

cat(separator, "\n")
cat("开始安装必要的R包...\n")
cat(separator, "\n")

# 设置CRAN镜像（使用清华镜像，国内用户更快）
options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))

# 定义需要安装的包列表
required_packages <- c(
  "Seurat",      # 单细胞分析主包
  "dplyr",       # 数据处理
  "ggplot2"      # 数据可视化
)

# 安装函数
install_if_missing <- function(package_name) {
  if (!require(package_name, character.only = TRUE, quietly = TRUE)) {
    cat("正在安装", package_name, "...\n")
    install.packages(package_name, dependencies = TRUE)
    if (require(package_name, character.only = TRUE, quietly = TRUE)) {
      cat("✓", package_name, "安装成功！\n\n")
      return(TRUE)
    } else {
      cat("✗", package_name, "安装失败！\n\n")
      return(FALSE)
    }
  } else {
    cat("✓", package_name, "已经安装\n\n")
    return(TRUE)
  }
}

# 安装Seurat的特殊处理
install_seurat <- function() {
  if (!require("Seurat", quietly = TRUE)) {
    cat("正在安装Seurat及其依赖包...\n")
    cat("这可能需要几分钟，请耐心等待...\n\n")
    
    # 先安装devtools（如果需要）
    if (!require("devtools", quietly = TRUE)) {
      cat("正在安装devtools...\n")
      install.packages("devtools")
    }
    
    # 安装BiocManager（如果需要）
    if (!require("BiocManager", quietly = TRUE)) {
      cat("正在安装BiocManager...\n")
      install.packages("BiocManager")
    }
    
    # 安装Seurat的Bioconductor依赖（如果需要）
    bioc_packages <- c("Biobase", "S4Vectors", "IRanges", "GenomicRanges")
    for (pkg in bioc_packages) {
      if (!require(pkg, quietly = TRUE)) {
        cat("正在安装", pkg, "...\n")
        BiocManager::install(pkg, update = FALSE, ask = FALSE)
      }
    }
    
    # 安装Seurat
    cat("正在安装Seurat主包...\n")
    install.packages("Seurat", dependencies = TRUE)
    
    # 验证安装
    if (require("Seurat", quietly = TRUE)) {
      cat("✓ Seurat安装成功！\n\n")
      return(TRUE)
    } else {
      cat("✗ Seurat安装失败！\n")
      cat("请尝试手动安装：install.packages('Seurat')\n\n")
      return(FALSE)
    }
  } else {
    cat("✓ Seurat已经安装\n\n")
    return(TRUE)
  }
}

# 开始安装
cat("检查并安装必要的R包...\n\n")

# 先安装Seurat（最复杂）
seurat_ok <- install_seurat()

# 安装其他包
for (pkg in required_packages[-1]) {  # 跳过Seurat，因为已经处理了
  install_if_missing(pkg)
}

# 最终检查
cat(separator, "\n")
cat("安装完成！正在验证所有包...\n")
cat(separator, "\n")

all_installed <- TRUE
for (pkg in required_packages) {
  if (require(pkg, character.only = TRUE, quietly = TRUE)) {
    cat("✓", pkg, "- 已安装并可用\n")
  } else {
    cat("✗", pkg, "- 未安装或不可用\n")
    all_installed <- FALSE
  }
}

cat("\n")
if (all_installed) {
cat(separator, "\n")
  cat("所有必要的包已成功安装！\n")
  cat("现在可以运行 single_cell_clustering_tutorial.R 了！\n")
cat(separator, "\n")
} else {
cat(separator, "\n")
  cat("部分包安装失败，请检查上面的错误信息\n")
  cat("可以尝试手动安装失败的包\n")
cat(separator, "\n")
}

