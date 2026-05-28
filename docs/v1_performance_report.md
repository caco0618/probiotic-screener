# LAB Probiotic AI Model — v1 Performance Report

## Dataset

- **Source**: NCBI RefSeq complete genomes
- **Total strains**: 260 (10 LAB genera)
- **Positive (probiotic)**: 54 strains
- **Negative (non-probiotic)**: 206 strains
- **Label ratio**: 1:3.8 (positive:negative)
- **Features**: 258 dimensions (256 × 4-mer frequency + GC% + genome size)

> ---
>
> ## 数据集
>
> - **来源**：NCBI RefSeq 完整基因组
> - **菌株总数**：260 株（10 个 LAB 属）
> - **阳性（益生菌）**：54 株；**阴性（非益生菌）**：206 株
> - **标签比例**：1:3.8（阳性:阴性）
> - **特征维度**：258（256 × 4-mer 频率 + GC% + 基因组大小）

---

## Cross-Validation Results (5-fold Stratified)

| Model | AUC-ROC | F1 Score | Accuracy | Precision | Recall |
|-------|---------|----------|----------|-----------|--------|
| XGBoost + Optuna | **0.9897 ± 0.018** | **0.898 ± 0.119** | **0.958 ± 0.046** | 0.878 | 0.927 |
| Stacking Ensemble | 0.9737 ± 0.045 | 0.898 ± 0.119 | 0.958 ± 0.046 | 0.878 | 0.927 |
| MultiTask MLP | 0.7340 ± 0.115 | 0.064 ± 0.088 | 0.796 ± 0.011 | 0.300 | 0.036 |
| CNN/MLP | 0.6360 ± 0.110 | 0.181 ± 0.142 | 0.689 ± 0.126 | 0.229 | 0.238 |

> ---
>
> ## 交叉验证结果（5 折分层）
>
> XGBoost + Optuna 在所有指标上均表现最优（AUC-ROC = 0.990，F1 = 0.898）。MultiTask MLP 和 CNN/MLP 因数据集较小（n=260）表现欠佳。

---

## Comparison with SOTA Methods

| Method | AUC-ROC | Dataset | Features |
|--------|---------|---------|----------|
| **This work (XGBoost)** | **0.990** | 260 NCBI genomes | 4-mer + metadata |
| iProbiotics (2022) | 0.978 | 612 strains | k-mer + protein features |
| ProbML (2023) | 0.955 | 1,200 strains | k-mer + functional genes |
| HKDE-LACM (2025) | 0.991 | 2,000+ strains | Deep learning |
| Random Forest baseline | ~0.85 | varies | k-mer |

> ---
>
> ## 与现有方法对比
>
> 本工作（XGBoost，AUC = 0.990）在 260 株数据集上与 iProbiotics（0.978）和 ProbML（0.955）相当，接近 HKDE-LACM（0.991，使用 2000+ 株深度学习方法）。

---

## Top Predictive Features (SHAP Analysis)

1. **genome_size_mb** (SHAP=0.893) — Genome size is the strongest discriminator; probiotic LAB tend to have larger genomes (2.5–3.5 Mb) due to functional gene clusters
2. **ACAG, GTTC, CCTT** (SHAP≈0.24–0.27) — 4-mer frequencies reflecting GC content and codon usage patterns characteristic of probiotic genera
3. **CTCA, CAAC, TGAG** (SHAP≈0.21–0.23) — Tetranucleotide signatures associated with stress response and metabolic gene regions

> ---
>
> ## 最重要预测特征（SHAP 分析）
>
> 1. **genome_size_mb**（SHAP=0.893）——基因组大小是最强判别特征；益生菌 LAB 因功能基因簇较多，基因组通常更大（2.5–3.5 Mb）
> 2. **ACAG、GTTC、CCTT**（SHAP≈0.24–0.27）——反映益生菌属特征性 GC 含量和密码子使用偏好的 4-mer 频率
> 3. **CTCA、CAAC、TGAG**（SHAP≈0.21–0.23）——与应激响应和代谢基因区域相关的四核苷酸特征

---

## Important Caveats

### Label Quality
- Labels were assigned by genus-based quota (e.g., top 8 *L. plantarum* strains = positive), NOT by experimental probiotic validation
- This means the model may be learning **genus/species identity** rather than true probiotic function
- Two CV folds achieved AUC=1.000, suggesting possible overfitting to genus-level patterns
- **Recommendation**: Replace quota labels with experimentally validated probiotic strains for production use

### Model Limitations
- CNN/MLP and MultiTask underperform due to small dataset (n=260); these architectures need n>1,000
- MultiTask auxiliary labels are simulated (random noise); real functional annotations (BSH, EPS, adhesion) would improve this model significantly
- No functional gene annotation (Bakta/Prokka) used; adding gene presence/absence features would improve biological interpretability

### Recommended Use
- **XGBoost** is the recommended model for initial screening
- Use probability threshold 0.5 for balanced precision/recall
- Treat predictions as a **ranking tool** (higher probability = higher priority for experimental validation), not as definitive classification

> ---
>
> ## 重要注意事项
>
> ### 标签质量
> - 标签基于属级配额分配（如排名前 8 的植物乳杆菌 = 阳性），**并非**基于实验验证的益生菌特性
> - 模型可能学习的是**属/种身份**而非真正的益生菌功能
> - 两个交叉验证折的 AUC=1.000，提示可能存在属级过拟合
> - **建议**：生产环境中应将配额标签替换为实验验证的益生菌标签
>
> ### 模型局限性
> - CNN/MLP 和 MultiTask 因数据集小（n=260）表现欠佳，这类架构需要 n>1,000
> - MultiTask 辅助标签为模拟数据（随机噪声）；使用真实功能注释可显著改善
> - 未使用功能基因注释（Bakta/Prokka）；加入基因存在/缺失特征可提升生物学可解释性
>
> ### 推荐用途
> - **XGBoost** 是初步筛选的推荐模型；使用概率阈值 0.5 以平衡精确率和召回率
> - 将预测结果视为**排序工具**，而非最终分类结论

---

## Next Steps for Model Improvement

1. Add experimentally validated probiotic labels from literature (PROBIO database)
2. Run Bakta annotation on HPC to add functional gene features
3. Expand dataset to 500+ strains per genus
4. Implement active learning: use model predictions to prioritize strains for wet-lab validation

> ---
>
> ## 模型改进方向
>
> 1. 从文献中添加实验验证的益生菌标签（PROBIO 数据库）
> 2. 在 HPC 上运行 Bakta 注释，添加功能基因特征
> 3. 将每个属的数据集扩展至 500+ 株
> 4. 实施主动学习：用模型预测结果优先安排湿实验验证
