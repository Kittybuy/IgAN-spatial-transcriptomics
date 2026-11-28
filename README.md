# IgAN Spatial Transcriptomics Analysis

IgA肾病（IgAN）空间转录组数据分析流程：质控 → 降维聚类 → 空间可视化 → 纤维化生态位（fibrotic niche）相关基因分析（TGFB1 / COL1A1 / COL3A1 / CXCL12-CXCR4 等）。

## 数据来源
原始文件 `OMIX022119-02.h5ad`（10x Genomics Visium，IgAN 及正常肾组织），受控访问，需向数据提供方申请，获取后放在仓库根目录。

## 环境
Python 3.10，依赖见 `requirements.txt`

## 运行
