# Model Architecture / 模型架构

**LAB Probiotic Screener v3.0 Dual-Layer Architecture**  
**LAB 益生菌智能筛选系统 v3.0 双层架构**

---

## Overview / 概述

The system uses a **two-layer prediction architecture**:  
系统采用**双层预测架构**：

1. **Layer 1 (Gene-level)**: 88 independent XGBoost binary classifiers predict functional gene presence/absence  
   **第一层（基因级）**：88 个独立 XGBoost 二分类器预测功能基因存在/缺失

2. **Layer 2 (Phenotype-level, optional)**: User-trained regression models map gene presence to actual phenotype values  
   **第二层（表型级，可选）**：用户训练的回归模型将基因存在映射到实际表型值

---

## Architecture Diagram / 架构图

```
┌─────────────────────────────────────────────────────────────────────────┐
│                         INPUT / 输入                                     │
│  • Genome FASTA (.fna, .fa, .fasta, optionally .gz)                    │
│  • Optional: Protein FASTA (.faa) for full mode                        │
│    基因组 FASTA（.fna, .fa, .fasta，可选 .gz 压缩）                      │
│    可选：蛋白质 FASTA（.faa）用于完整模式                                 │
└────────────────────────────┬────────────────────────────────────────────┘
                             │
                             ▼
┌─────────────────────────────────────────────────────────────────────────┐
│                   FEATURE ENGINEERING / 特征工程                         │
│                                                                          │
│  ┌──────────────────────┐  ┌──────────────────────┐  ┌────────────────┐│
│  │  4-mer Frequency     │  │ Functional Gene      │  │ Genome Stats   ││
│  │  4-mer 频率          │  │ Presence             │  │ 基因组统计     ││
│  │                      │  │ 功能基因存在         │  │                ││
│  │  • All 256 4-mers    │  │ • 214 genes from     │  │ • GC%          ││
│  │    所有 256 个 4-mer │  │   protein annotation │  │   GC 含量      ││
│  │  • Normalized freq   │  │   从蛋白质注释提取   │  │ • Genome size  ││
│  │    归一化频率        │  │   214 个基因         │  │   基因组大小   ││
│  └──────────────────────┘  └──────────────────────┘  └────────────────┘│
│                                                                          │
│  Total: 256 + 214 + 2 = 472 features / 总计：472 个特征                  │
└────────────────────────────┬────────────────────────────────────────────┘
                             │
                             ▼
┌─────────────────────────────────────────────────────────────────────────┐
│                STANDARDIZATION / 标准化                                  │
│  StandardScaler (mean=0, std=1) / 标准化缩放器（均值=0，标准差=1）       │
└────────────────────────────┬────────────────────────────────────────────┘
                             │
                             ▼
┌─────────────────────────────────────────────────────────────────────────┐
│          LAYER 1: GENE-LEVEL PREDICTION / 第一层：基因级预测              │
│                                                                          │
│  88 Independent XGBoost Binary Classifiers / 88 个独立 XGBoost 二分类器  │
│                                                                          │
│  ┌────────────────────────────────────────────────────────────────────┐ │
│  │  Model per gene / 每个基因一个模型:                                 │ │
│  │  • n_estimators=200, max_depth=4, learning_rate=0.05              │ │
│  │  • subsample=0.8, colsample_bytree=0.8                            │ │
│  │  • scale_pos_weight=auto (class imbalance handling)               │ │
│  │    自动类别不平衡处理                                               │ │
│  │  • 5-fold stratified cross-validation / 5 折分层交叉验证           │ │
│  └────────────────────────────────────────────────────────────────────┘ │
│                                                                          │
│  Output: 88 gene presence probabilities (0-1) / 输出：88 个基因存在概率   │
└────────────────────────────┬────────────────────────────────────────────┘
                             │
                             ▼
┌─────────────────────────────────────────────────────────────────────────┐
│          CATEGORY AGGREGATION / 类别聚合                                 │
│                                                                          │
│  12 functional categories / 12 个功能类别:                               │
│  • acid_tolerance (15 genes) / 胃酸耐受（15 个基因）                     │
│  • bile_tolerance (6 genes) / 胆盐耐受（6 个基因）                       │
│  • adhesion (9 genes) / 黏附（9 个基因）                                 │
│  • bacteriocin (5 genes) / 细菌素（5 个基因）                            │
│  • eps_production (6 genes) / EPS 产生（6 个基因）                       │
│  • safety_antibiotic (4 genes) / 安全性-耐药（4 个基因）                 │
│  • safety_virulence (2 genes) / 安全性-毒力（2 个基因）                  │
│  • oxidative_stress (9 genes) / 氧化应激（9 个基因）                     │
│  • stress_survival (5 genes) / 应激存活（5 个基因）                      │
│  • vitamin_production (15 genes) / 维生素合成（15 个基因）               │
│  • lactose_metabolism (8 genes) / 乳糖代谢（8 个基因）                   │
│  • cholesterol_reduction (4 genes) / 降胆固醇（4 个基因）                │
│                                                                          │
│  Category score = mean(gene probabilities) × 100 / 类别评分 = 平均概率×100│
└────────────────────────────┬────────────────────────────────────────────┘
                             │
                             ▼
┌─────────────────────────────────────────────────────────────────────────┐
│          SAFETY ASSESSMENT / 安全评估                                    │
│                                                                          │
│  Antibiotic Resistance Risk / 抗生素耐药风险:                            │
│  • HIGH: ≥2 AR genes detected / 高：检测到 ≥2 个耐药基因                 │
│  • MEDIUM: 1 AR gene detected / 中：检测到 1 个耐药基因                  │
│  • LOW: 0 AR genes / 低：0 个耐药基因                                    │
│                                                                          │
│  Virulence Risk / 毒力风险:                                              │
│  • HIGH: ≥2 virulence genes / 高：≥2 个毒力基因                          │
│  • MEDIUM: 1 virulence gene / 中：1 个毒力基因                           │
│  • LOW: 0 virulence genes / 低：0 个毒力基因                             │
│                                                                          │
│  Overall Safety / 总体安全性:                                            │
│  • UNSAFE: AR=HIGH or Vir=HIGH / 不安全：耐药=高 或 毒力=高              │
│  • CAUTION: AR=MEDIUM or Vir=MEDIUM / 警告：耐药=中 或 毒力=中           │
│  • SAFE: AR=LOW and Vir=LOW / 安全：耐药=低 且 毒力=低                   │
└────────────────────────────┬────────────────────────────────────────────┘
                             │
                             ▼
┌─────────────────────────────────────────────────────────────────────────┐
│          OVERALL PROBIOTIC SCORE / 综合益生菌评分                        │
│                                                                          │
│  Weighted average of category scores / 类别评分的加权平均:               │
│  • bile_tolerance: 15% / 胆盐耐受：15%                                   │
│  • adhesion: 15% / 黏附：15%                                             │
│  • bacteriocin: 10% / 细菌素：10%                                        │
│  • eps_production: 10% / EPS 产生：10%                                   │
│  • oxidative_stress: 10% / 氧化应激：10%                                 │
│  • stress_survival: 10% / 应激存活：10%                                  │
│  • vitamin_production: 10% / 维生素合成：10%                             │
│  • lactose_metabolism: 10% / 乳糖代谢：10%                               │
│  • cholesterol_reduction: 10% / 降胆固醇：10%                            │
│                                                                          │
│  Safety penalty / 安全惩罚:                                              │
│  • UNSAFE: score × 0.5 / 不安全：评分 × 0.5                              │
│  • CAUTION: score × 0.8 / 警告：评分 × 0.8                               │
│  • SAFE: no penalty / 安全：无惩罚                                       │
└────────────────────────────┬────────────────────────────────────────────┘
                             │
                             ▼
┌─────────────────────────────────────────────────────────────────────────┐
│   LAYER 2 (Optional): PHENOTYPE REGRESSION / 第二层（可选）：表型回归    │
│                                                                          │
│  Requires ≥30 strains with experimental phenotype data                  │
│  需要 ≥30 株菌的实验表型数据                                             │
│                                                                          │
│  Input: 88 gene presence probabilities / 输入：88 个基因存在概率          │
│  Output: Actual phenotype values / 输出：实际表型值                      │
│                                                                          │
│  Models: GradientBoostingRegressor, RandomForest, Ridge, ElasticNet    │
│  模型：梯度提升回归、随机森林、岭回归、弹性网络                           │
│                                                                          │
│  Phenotypes / 表型:                                                      │
│  • acid_survival_rate_ph2_3h (%) / 胃酸存活率 pH 2 3h (%)                │
│  • bile_survival_rate_0.3pct_24h (%) / 胆盐存活率 0.3% 24h (%)           │
│  • adhesion_rate_caco2 (%) / Caco-2 黏附率 (%)                           │
│  • antagonism_zone_ecoli_mm / 大肠杆菌抑菌圈 (mm)                        │
│  • eps_yield_g_per_L / EPS 产量 (g/L)                                    │
│  • freeze_dry_survival_rate (%) / 冻干存活率 (%)                         │
│  • cholesterol_reduction (%) / 降胆固醇率 (%)                            │
│  • ... (13 phenotypes total) / ...（共 13 个表型）                       │
└────────────────────────────┬────────────────────────────────────────────┘
                             │
                             ▼
┌─────────────────────────────────────────────────────────────────────────┐
│                      OUTPUT / 输出                                       │
│                                                                          │
│  JSON structure / JSON 结构:                                             │
│  {                                                                       │
│    "mode": "kmer_only" | "full",                                        │
│    "gene_predictions": {                                                │
│      "acid_tolerance__atpA": {"probability": 0.85, "binary": 1},       │
│      ...                                                                │
│    },                                                                   │
│    "category_scores": {                                                 │
│      "bile_tolerance": 72.5,                                            │
│      "adhesion": 68.3,                                                  │
│      ...                                                                │
│    },                                                                   │
│    "safety": {                                                          │
│      "antibiotic_resistance_risk": "LOW",                               │
│      "antibiotic_resistance_genes": {},                                 │
│      "virulence_risk": "LOW",                                           │
│      "virulence_genes": {},                                             │
│      "overall_safety": "SAFE"                                           │
│    },                                                                   │
│    "overall_score": 68.7,                                               │
│    "recommendation": "Good",                                            │
│    "feature_vector_shape": [1, 472],                                    │
│    "n_genes_predicted": 88                                              │
│  }                                                                       │
└─────────────────────────────────────────────────────────────────────────┘
```

---

## Feature Engineering Details / 特征工程详解

### 1. 4-mer Frequency Features / 4-mer 频率特征

- **Total**: 256 features (4^4 = 256 possible 4-mers)  
  **总计**：256 个特征（4^4 = 256 种可能的 4-mer）

- **Calculation** / **计算方法**:
  ```python
  for each 4-mer in {AAAA, AAAC, ..., TTTT}:
      count = number of occurrences in genome
      frequency = count / total_valid_kmers
  ```

- **Normalization**: Frequencies sum to 1.0  
  **归一化**：频率总和为 1.0

### 2. Functional Gene Presence Features / 功能基因存在特征

- **Total**: 214 features (binary: 0 or 1)  
  **总计**：214 个特征（二进制：0 或 1）

- **Extraction** / **提取方法**:
  - Parse protein FASTA (.faa) headers  
    解析蛋白质 FASTA（.faa）文件头
  - Match against functional gene database (keyword-based)  
    与功能基因数据库匹配（基于关键词）
  - Example: "ATP synthase subunit alpha" → `acid_tolerance__atpA = 1`  
    示例："ATP synthase subunit alpha" → `acid_tolerance__atpA = 1`

- **Fallback**: If no .faa provided, all gene features = 0 (k-mer only mode)  
  **回退**：如果未提供 .faa，所有基因特征 = 0（仅 k-mer 模式）

### 3. Genome Statistics / 基因组统计

- **GC%**: (G + C) / total_bases  
  **GC 含量**：(G + C) / 总碱基数

- **Genome size (MB)**: total_bases / 1,000,000  
  **基因组大小（MB）**：总碱基数 / 1,000,000

---

## Model Performance / 模型性能

### Cross-Validation Results / 交叉验证结果

| Metric / 指标       | Value / 值 |
| ------------------- | ---------- |
| Mean AUC-ROC / 平均 | 0.804      |
| Mean F1 / 平均      | 0.696      |
| Mean Precision / 平均精度 | 0.712      |
| Mean Recall / 平均召回率 | 0.683      |

### Top 10 Best-Performing Genes / 表现最佳的 10 个基因

| Gene / 基因                      | Category / 类别       | AUC-ROC |
| -------------------------------- | --------------------- | ------- |
| bacteriocin__plnA                | Bacteriocin / 细菌素  | 0.987   |
| stress_survival__cspA            | Stress Survival / 应激存活 | 0.952   |
| cholesterol_reduction__bsh       | Cholesterol / 降胆固醇 | 0.941   |
| vitamin_production__folC         | Vitamin / 维生素      | 0.928   |
| oxidative_stress__sodA           | Oxidative Stress / 氧化应激 | 0.915   |
| bacteriocin__nisin               | Bacteriocin / 细菌素  | 0.908   |
| lactose_metabolism__lacZ         | Lactose / 乳糖        | 0.897   |
| eps_production__gtfB             | EPS                   | 0.886   |
| bile_tolerance__bsh              | Bile / 胆盐           | 0.875   |
| adhesion__mub                    | Adhesion / 黏附       | 0.864   |

---

## Training Data / 训练数据

- **Total genomes**: 260 LAB reference genomes  
  **总基因组数**：260 个 LAB 参考基因组

- **Genera** / **属**:
  - *Lactobacillus* (120 genomes)
  - *Lactococcus* (45 genomes)
  - *Streptococcus* (30 genomes)
  - *Enterococcus* (25 genomes)
  - *Pediococcus* (15 genomes)
  - *Leuconostoc* (10 genomes)
  - *Weissella* (5 genomes)
  - *Oenococcus* (5 genomes)
  - *Carnobacterium* (3 genomes)
  - *Tetragenococcus* (2 genomes)

- **Label source**: Manual curation from literature + NCBI RefSeq annotations  
  **标签来源**：文献手工整理 + NCBI RefSeq 注释

---

## References / 参考文献

1. Cotter, P. D., & Hill, C. (2003). Surviving the acid test: responses of gram-positive bacteria to low pH. *Microbiology and Molecular Biology Reviews*, 67(3), 429-453.

2. Begley, M., Gahan, C. G., & Hill, C. (2006). The interaction between bacteria and bile. *FEMS Microbiology Reviews*, 29(4), 625-651.

3. Lebeer, S., Vanderleyden, J., & De Keersmaecker, S. C. (2010). Host interactions of probiotic bacterial surface molecules: comparison with commensals and pathogens. *Nature Reviews Microbiology*, 8(3), 171-184.

4. EFSA Panel on Biological Hazards (BIOHAZ). (2018). Statement on the update of the list of QPS-recommended biological agents intentionally added to food or feed as notified to EFSA. *EFSA Journal*, 16(3), e05131.

---

## See Also / 另见

- [Data Format](DATA_FORMAT.md)
- [API Reference](API_REFERENCE.md)
- [Training Guide](TRAINING_GUIDE.md)
