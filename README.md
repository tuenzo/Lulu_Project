# Lulu Project - 单细胞分析项目

这是一个单细胞测序数据分析项目，包含从原始数据到聚类分析的完整流程。

## 项目结构

```
Lulu_Project/
├── single_cell_clustering/      # 单细胞聚类分析脚本和文档
│   ├── single_cell_clustering_tutorial.R  # 主分析脚本
│   ├── install_packages.R      # 包安装脚本
│   ├── README.md               # 详细说明文档
│   ├── 快速开始.md             # 快速开始指南
│   └── 运行指南.md             # 完整运行指南
├── data/                        # 数据目录
│   ├── raw/                    # 原始数据（不提交到git）
│   └── processed/              # 处理后的数据（不提交到git）
├── output/                      # 输出目录（不提交到git）
│   ├── figures/               # 图表输出
│   └── tables/                # 表格输出
├── docs/                        # 文档目录
└── README.md                    # 本文件
```

## 快速开始

1. **安装R和必要的包**
   ```bash
   cd single_cell_clustering
   Rscript install_packages.R
   ```

2. **运行分析脚本**
   ```bash
   Rscript single_cell_clustering_tutorial.R
   ```

详细说明请查看 `single_cell_clustering/README.md` 和 `single_cell_clustering/快速开始.md`。

## 环境要求

- R >= 4.0
- Seurat >= 5.0
- dplyr
- ggplot2

## 输出文件

运行脚本后，输出文件将保存在 `output/` 目录下：
- `output/figures/` - 所有可视化图表（PNG格式）
- `output/tables/` - 所有数据表格（CSV格式）

## 注意事项

- 本项目使用模拟数据进行教学演示
- 真实数据分析可能需要额外的质量控制步骤
- 所有输出文件已添加到 `.gitignore`，不会被提交到版本控制

## 许可证

本项目仅供学习和研究使用。

