# LAB Probiotic Screener

**Genome-based functional prediction for lactic acid bacteria (LAB) probiotic screening**  
**基于基因组的乳酸菌益生功能预测系统**

[![Python 3.8+](https://img.shields.io/badge/python-3.8+-blue.svg)](https://www.python.org/downloads/)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)
[![XGBoost](https://img.shields.io/badge/XGBoost-1.7+-orange.svg)](https://xgboost.readthedocs.io)
[![Streamlit](https://img.shields.io/badge/Streamlit-1.28+-red.svg)](https://streamlit.io)

---

## What It Does / 功能简介

Given a LAB genome sequence (FASTA), this tool predicts **88 functional gene presence/absence** across 12 probiotic-relevant categories — without requiring any experimental measurements.

```
Genome FASTA ──► 88 XGBoost models ──► Functional gene predictions
                                        + Category scores (0–100)
                                        + Safety assessment
                                        + Overall probiotic score
```

输入一条 LAB 基因组序列（FASTA 格式），本工具可预测 **88 个功能基因的存在/缺失**，覆盖 12 个益生菌相关功能类别，无需任何实验测量数据。

---

## Quick Start / 快速开始

### Installation / 安装

```bash
# Clone repository / 克隆仓库
git clone https://github.com/caco0618/probiotic-screener.git
cd probiotic-screener

# Install dependencies / 安装依赖
pip install -r requirements.txt

# Or install as package / 或作为包安装
pip install -e .
```

### Usage / 使用方法

**1. Web UI (Streamlit) / Web 界面**

```bash
streamlit run app.py
```

**2. Command Line / 命令行**

```bash
# Predict single genome / 预测单个基因组
probiotic-screener predict --fasta genome.fna --output result.json

# Batch prediction / 批量预测
probiotic-screener predict-batch --fasta-dir genomes/ --output results.csv

# Train second-layer model (requires ≥30 strains with phenotype data)
# 训练第二层模型（需要 ≥30 株菌的表型数据）
probiotic-screener retrain --phenotype-data data/phenotype_data.csv --output models/custom/
```

**3. Python API**

```python
from src.ml.predictor import predict

result = predict(
    fasta_path="genome.fna",
    faa_path="proteins.faa",  # Optional / 可选
    model_dir="models/v2"
)

print(f"Overall score: {result['overall_score']}/100")
print(f"Safety: {result['safety']['overall_safety']}")
print(f"Category scores: {result['category_scores']}")
```

---

## Architecture / 系统架构

```
┌─────────────────────────────────────────────────────────────────┐
│                    INPUT / 输入                                  │
│  Genome FASTA (.fna) + Optional Protein FASTA (.faa)            │
└────────────────────────┬────────────────────────────────────────┘
                         │
                         ▼
┌─────────────────────────────────────────────────────────────────┐
│              FEATURE ENGINEERING / 特征工程                      │
│  • 4-mer frequency (256 dims) / 4-mer 频率（256维）              │
│  • Functional gene presence (214 genes) / 功能基因存在（214基因） │
│  • GC%, genome size / GC含量、基因组大小                          │
└────────────────────────┬────────────────────────────────────────┘
                         │
                         ▼
┌─────────────────────────────────────────────────────────────────┐
│          LAYER 1: GENE-LEVEL PREDICTION / 第一层：基因级预测      │
│  88 XGBoost binary classifiers (one per gene)                   │
│  88 个 XGBoost 二分类器（每个基因一个模型）                        │
│  Output: Gene presence probability (0-1) / 输出：基因存在概率      │
└────────────────────────┬────────────────────────────────────────┘
                         │
                         ▼
┌─────────────────────────────────────────────────────────────────┐
│       LAYER 2 (Optional): PHENOTYPE REGRESSION / 第二层（可选）   │
│  User-trained regression models (requires ≥30 strains)          │
│  用户训练的回归模型（需要 ≥30 株菌的实验数据）                      │
│  Output: Actual phenotype values / 输出：实际表型值                │
└────────────────────────┬────────────────────────────────────────┘
                         │
                         ▼
┌─────────────────────────────────────────────────────────────────┐
│                  OUTPUT / 输出                                   │
│  • 12 category scores (0-100) / 12 个类别评分（0-100）           │
│  • Safety assessment (SAFE/CAUTION/UNSAFE) / 安全评估            │
│  • Overall probiotic score (0-100) / 综合益生菌评分（0-100）      │
│  • Recommendation tier (Excellent/Good/Moderate/Poor)           │
│    推荐等级（优秀/良好/中等/差）                                   │
└─────────────────────────────────────────────────────────────────┘
```

---

## Performance / 性能表现

Trained on 260 LAB reference genomes (10 genera), 5-fold cross-validation:  
基于 260 个 LAB 参考基因组（10 个属）训练，5 折交叉验证：

| Metric / 指标       | Value / 值                         |
| ----------------- | --------------------------------- |
| Models / 模型数      | 88 XGBoost classifiers / 分类器      |
| Mean AUC-ROC / 平均 | **0.804**                         |
| Mean F1 / 平均      | **0.696**                         |
| AUC ≥ 0.7         | 80.7% of models / 80.7% 的模型       |
| Best model / 最佳   | `bacteriocin__plnA` (AUC = 0.987) |

### Performance by Category / 各类别性能

| Category / 类别                | Genes / 基因数 | Mean AUC / 平均 |
| ---------------------------- | ----------- | ------------- |
| Bacteriocin / 细菌素            | 5           | 0.875         |
| Stress Survival / 应激存活       | 5           | 0.872         |
| Safety (Virulence) / 安全（毒力）  | 2           | 0.868         |
| Cholesterol Reduction / 降胆固醇 | 4           | 0.868         |
| Oxidative Stress / 氧化应激      | 9           | 0.849         |
| Vitamin Production / 维生素合成   | 15          | 0.838         |
| Lactose Metabolism / 乳糖代谢    | 8           | 0.817         |
| EPS Production / EPS 产生      | 6           | 0.800         |
| Bile Tolerance / 胆盐耐受        | 6           | 0.769         |
| Adhesion / 黏附                | 9           | 0.756         |
| Safety (Antibiotic) / 安全（耐药） | 4           | 0.744         |
| Acid Tolerance / 胃酸耐受        | 15          | 0.722         |

---

## 12 Functional Categories / 12 个功能类别

| Category / 类别             | Description / 描述                                                     |
| ------------------------- | -------------------------------------------------------------------- |
| **Acid Tolerance**        | Survival at pH 2-3 (F0F1-ATPase, GAD system) / 胃酸耐受（pH 2-3 存活）       |
| **Bile Tolerance**        | Survival in 0.3-1% bile salts (BSH, efflux pumps) / 胆盐耐受（BSH、外排泵）    |
| **Adhesion**              | Intestinal colonization (MUB, pili, S-layer) / 肠道黏附定植（MUB、菌毛、S层蛋白）   |
| **Bacteriocin**           | Antimicrobial peptides (nisin, plantaricin) / 抑菌肽（nisin、plantaricin） |
| **EPS Production**        | Exopolysaccharide synthesis / 胞外多糖合成                                 |
| **Safety (Antibiotic)**   | Antibiotic resistance genes / 抗生素耐药基因                                |
| **Safety (Virulence)**    | Virulence factors / 毒力因子                                             |
| **Oxidative Stress**      | ROS defense (SOD, catalase) / 氧化应激防御（SOD、过氧化氢酶）                      |
| **Stress Survival**       | Cold shock, osmotic stress / 冷休克、渗透压应激                               |
| **Vitamin Production**    | Folate, riboflavin biosynthesis / 叶酸、核黄素合成                           |
| **Lactose Metabolism**    | Lactose utilization (lac operon) / 乳糖利用（lac 操纵子）                     |
| **Cholesterol Reduction** | BSH-mediated deconjugation / BSH 介导的胆盐解偶联                            |

---

## Documentation / 文档

- [Model Architecture / 模型架构](docs/MODEL_ARCHITECTURE.md)
- [Data Format / 数据格式](docs/DATA_FORMAT.md)
- [API Reference / API 参考](docs/API_REFERENCE.md)
- [Deployment Guide / 部署指南](docs/DEPLOYMENT.md)
- [Training Guide / 训练指南](docs/TRAINING_GUIDE.md)

---

## Training Data / 训练数据

The `training_data/` directory contains all datasets used to train the models:  
`training_data/` 目录包含训练模型所用的全部数据集：

| File / 文件                                                   | Description / 描述                                                        |
| ----------------------------------------------------------- | ----------------------------------------------------------------------- |
| `features_kmer4.csv`                                        | 4-mer frequency features for all training genomes / 所有训练基因组的 4-mer 频率特征 |
| `features_v2.csv`                                           | Combined feature matrix (kmer + functional genes) / 组合特征矩阵（kmer + 功能基因） |
| `genome_metadata.csv`                                       | Genome accessions and taxonomy / 基因组登录号与分类信息                            |
| `genome_metadata_prelabeled.csv`                            | Metadata with preliminary labels / 含初步标注的元数据                            |
| `labels.csv`                                                | Binary probiotic labels / 二分类益生菌标签                                      |
| `category_labels_useful.csv`                                | Functional category labels / 功能类别标签                                     |
| `functional_gene_labels.csv`                                | Gene-level binary labels / 基因级二分类标签                                     |
| `functional_gene_labels_v2.csv` | Gene-level labels v2 / 基因级标签 v2                                         |
| `functional_gene_detail.csv`                                | Detailed gene annotation results / 详细基因注释结果                             |
| `gene_level_cv_results.csv`                                 | Cross-validation results per gene / 每个基因的交叉验证结果                         |

---

## License / 许可证

This project is licensed under the **GNU General Public License v3.0** - see the [LICENSE](LICENSE) file for details.  
本项目采用 **GNU 通用公共许可证 v3.0** 授权 - 详见 [LICENSE](LICENSE) 文件。

---

## Changelog / 更新日志

See [CHANGELOG.md](CHANGELOG.md) for version history.  
查看 [CHANGELOG.md](CHANGELOG.md) 了解版本历史。

---
