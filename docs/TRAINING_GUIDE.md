# Training Guide / 训练指南

**Model Training and Fine-Tuning for LAB Probiotic Screener v3.0**  
**LAB 益生菌智能筛选系统 v3.0 模型训练和微调指南**

---

## Overview / 概述

The system supports two levels of training:  
系统支持两层训练：

1. **Layer 1 (Gene-level)**: Train 88 XGBoost classifiers from scratch using genome sequences + functional gene labels  
   **第一层（基因级）**：使用基因组序列 + 功能基因标签从头训练 88 个 XGBoost 分类器

2. **Layer 2 (Phenotype-level)**: Fine-tune regression models using ≥30 strains with experimental phenotype data  
   **第二层（表型级）**：使用 ≥30 株菌的实验表型数据微调回归模型

---

## Layer 1: Gene-Level Training / 第一层：基因级训练

### Data Requirements / 数据要求

**Minimum dataset** / **最小数据集**:
- ≥100 genome sequences (FASTA) / ≥100 个基因组序列（FASTA）
- ≥100 protein annotation files (FAA) / ≥100 个蛋白质注释文件（FAA）
- Functional gene labels (CSV) / 功能基因标签（CSV）

**Recommended dataset** / **推荐数据集**:
- ≥200 genomes for robust training / ≥200 个基因组以实现稳健训练
- Balanced across genera (Lactobacillus, Lactococcus, etc.) / 跨属平衡（乳杆菌、乳球菌等）
- Diverse functional profiles / 多样化的功能特征

### Data Preparation / 数据准备

**1. Collect genome sequences** / **1. 收集基因组序列**

```bash
# Download from NCBI RefSeq / 从 NCBI RefSeq 下载
# Example: Lactobacillus genomes / 示例：乳杆菌基因组
ncbi-genome-download bacteria \
    --genera "Lactobacillus" \
    --assembly-levels complete,chromosome \
    --formats fasta \
    --output-folder genomes/
```

**2. Annotate proteins** / **2. 注释蛋白质**

```bash
# Using Prokka / 使用 Prokka
for genome in genomes/*.fna; do
    strain=$(basename $genome .fna)
    prokka --outdir prokka_output/$strain \
           --prefix $strain \
           --cpus 4 \
           $genome
done

# Collect all .faa files / 收集所有 .faa 文件
mkdir proteins/
cp prokka_output/*/*.faa proteins/
```

**3. Build functional gene labels** / **3. 构建功能基因标签**

```python
from src.ml.label_builder import build_functional_gene_labels
import pandas as pd

# Build labels from protein annotations / 从蛋白质注释构建标签
labels_df = build_functional_gene_labels(
    faa_dir="proteins/",
    output_path="training_data/functional_gene_labels.csv"
)

print(f"Built labels for {len(labels_df)} genomes")
print(f"Columns: {labels_df.columns.tolist()}")
```

**4. Extract features** / **4. 提取特征**

```python
from src.ml.feature_engineer import build_feature_vector
import pandas as pd
import os

feature_rows = []
for fasta in os.listdir("genomes/"):
    if not fasta.endswith(".fna"):
        continue
    
    strain_id = fasta.replace(".fna", "")
    faa_path = f"proteins/{strain_id}.faa"
    
    X, feature_cols = build_feature_vector(
        fasta_path=f"genomes/{fasta}",
        faa_path=faa_path if os.path.exists(faa_path) else None
    )
    
    feature_rows.append({
        'strain_id': strain_id,
        **{col: X[0, i] for i, col in enumerate(feature_cols)}
    })

features_df = pd.DataFrame(feature_rows)
features_df.to_csv("training_data/features_v2.csv", index=False)
```

### Training / 训练

**Command-line** / **命令行**:

```bash
probiotic-screener train \
    --features training_data/features_v2.csv \
    --labels training_data/functional_gene_labels.csv \
    --output models/custom \
    --cv-folds 5 \
    --min-positives 5 \
    --verbose
```

**Python API** / **Python API**:

```python
from src.ml.trainer import train_gene_level_models
import pandas as pd

# Load data / 加载数据
X = pd.read_csv("training_data/features_v2.csv", index_col=0)
Y = pd.read_csv("training_data/functional_gene_labels.csv", index_col=0)

# Train models / 训练模型
results = train_gene_level_models(
    X=X,
    Y=Y,
    output_dir="models/custom",
    min_positives=5,
    cv_folds=5,
    verbose=True
)

# Save results / 保存结果
results['results_df'].to_csv("models/custom/cv_results.csv", index=False)
print(f"Trained {len(results['models'])} models")
print(f"Mean AUC: {results['results_df']['auc_roc'].mean():.3f}")
```

### Hyperparameter Tuning / 超参数调优

**Using Optuna** / **使用 Optuna**:

```python
import optuna
from sklearn.model_selection import cross_val_score
import xgboost as xgb

def objective(trial):
    params = {
        'n_estimators': trial.suggest_int('n_estimators', 100, 500),
        'max_depth': trial.suggest_int('max_depth', 3, 10),
        'learning_rate': trial.suggest_float('learning_rate', 0.01, 0.3),
        'subsample': trial.suggest_float('subsample', 0.6, 1.0),
        'colsample_bytree': trial.suggest_float('colsample_bytree', 0.6, 1.0),
    }
    
    clf = xgb.XGBClassifier(**params, random_state=42)
    scores = cross_val_score(clf, X_scaled, y, cv=5, scoring='roc_auc')
    return scores.mean()

# Run optimization / 运行优化
study = optuna.create_study(direction='maximize')
study.optimize(objective, n_trials=100)

print(f"Best AUC: {study.best_value:.3f}")
print(f"Best params: {study.best_params}")
```

---

## Layer 2: Phenotype Regression Training / 第二层：表型回归训练

### Data Requirements / 数据要求

**Minimum dataset** / **最小数据集**:
- ≥30 strains with both genome sequences AND experimental phenotype measurements  
  ≥30 株菌同时具有基因组序列和实验表型测量数据
- At least 3 phenotypes measured / 至少测量 3 个表型

**Recommended dataset** / **推荐数据集**:
- ≥50 strains for robust regression / ≥50 株菌以实现稳健回归
- All 13 phenotypes measured / 测量所有 13 个表型
- Replicate measurements for each strain / 每株菌的重复测量

### Phenotype Measurements / 表型测量

| Phenotype / 表型                      | Method / 方法                                  | Unit / 单位 |
| ------------------------------------- | ---------------------------------------------- | ----------- |
| Acid survival (pH 2, 3h)              | Plate counting after acid exposure / 酸暴露后平板计数 | %           |
| Bile survival (0.3%, 24h)             | Plate counting after bile exposure / 胆盐暴露后平板计数 | %           |
| Adhesion (Caco-2 cells)               | CFU counting after washing / 洗涤后 CFU 计数   | %           |
| Antagonism (E. coli)                  | Inhibition zone diameter / 抑菌圈直径          | mm          |
| EPS yield                             | Phenol-sulfuric acid method / 苯酚-硫酸法      | g/L         |
| Freeze-dry survival                   | Plate counting after lyophilization / 冻干后平板计数 | %           |
| Cholesterol reduction                 | o-phthalaldehyde method / 邻苯二甲醛法         | %           |

### Data Format / 数据格式

**phenotype_data.csv**:

```csv
strain_id,acid_survival_rate_ph2_3h (%),bile_survival_rate_0.3pct_24h (%),adhesion_rate_caco2 (%),antagonism_zone_ecoli_mm,eps_yield_g_per_L,freeze_dry_survival_rate (%),cholesterol_reduction (%)
LAB001,85.3,72.1,45.6,12.5,2.3,88.9,35.2
LAB002,78.9,68.4,52.3,15.2,1.8,82.1,28.7
LAB003,92.1,81.5,38.9,10.8,3.1,91.3,42.5
...
```

### Training / 训练

**Command-line** / **命令行**:

```bash
probiotic-screener retrain \
    --phenotype-data data/phenotype_data.csv \
    --genome-dir genomes/ \
    --output models/custom_layer2 \
    --min-samples 30 \
    --cv-folds 5
```

**Python API** / **Python API**:

```python
from src.ml.second_layer_trainer import retrain_with_user_data

results = retrain_with_user_data(
    phenotype_csv="data/phenotype_data.csv",
    genome_dir="genomes/",
    output_dir="models/custom_layer2",
    min_samples=30,
    cv_folds=5
)

# Check results / 检查结果
print(results['cv_results'])
print(f"Mean R²: {results['cv_results']['r2'].mean():.3f}")
```

### Model Selection / 模型选择

The system automatically tests 4 regression models:  
系统自动测试 4 个回归模型：

1. **GradientBoostingRegressor** (default) / 梯度提升回归（默认）
2. **RandomForestRegressor** / 随机森林回归
3. **Ridge** / 岭回归
4. **ElasticNet** / 弹性网络

The best model (highest R²) is selected for each phenotype.  
为每个表型选择最佳模型（最高 R²）。

---

## Evaluation / 评估

### Cross-Validation Metrics / 交叉验证指标

```python
from src.ml.evaluator import ModelEvaluator

evaluator = ModelEvaluator(output_dir="output/evaluation")

# Run full evaluation / 运行完整评估
evaluator.run_full_evaluation(
    models=results['models'],
    X_test=X_test,
    y_test=y_test,
    feature_names=feature_cols,
    label_names=label_cols
)

# Outputs / 输出:
# - cv_comparison.png: Model comparison / 模型比较
# - roc_curves.png: ROC curves / ROC 曲线
# - shap_summary.png: Feature importance / 特征重要性
# - confusion_matrices.png: Confusion matrices / 混淆矩阵
```

### Performance Benchmarks / 性能基准

**Layer 1 (Gene-level)** / **第一层（基因级）**:
- Target AUC-ROC: ≥0.75 / 目标 AUC-ROC：≥0.75
- Target F1: ≥0.65 / 目标 F1：≥0.65

**Layer 2 (Phenotype-level)** / **第二层（表型级）**:
- Target R²: ≥0.60 / 目标 R²：≥0.60
- Target MAE: ≤15% of phenotype range / 目标 MAE：≤表型范围的 15%

---

## Training Data Sources / 训练数据来源

### Public Databases / 公共数据库

1. **NCBI RefSeq** / **NCBI 参考序列**
   - URL: https://www.ncbi.nlm.nih.gov/refseq/
   - Genomes: Complete LAB genomes / 完整 LAB 基因组
   - Annotations: Protein sequences / 蛋白质序列

2. **PATRIC** / **PATRIC 数据库**
   - URL: https://www.patricbrc.org/
   - Genomes: Annotated bacterial genomes / 注释的细菌基因组

3. **Literature** / **文献**
   - Phenotype data from published studies / 已发表研究的表型数据
   - Manual curation required / 需要手工整理

### Zenodo Dataset / Zenodo 数据集

The original training dataset (260 genomes) is available on Zenodo:  
原始训练数据集（260 个基因组）可在 Zenodo 上获取：

```bash
# Download training data / 下载训练数据
wget https://doi.org/10.5281/zenodo.XXXXXXX -O training_data.tar.gz
tar -xzf training_data.tar.gz
```

---

## Best Practices / 最佳实践

1. **Data Quality** / **数据质量**
   - Use complete genomes (not draft assemblies) / 使用完整基因组（非草图组装）
   - Verify species identification (ANI ≥95%) / 验证物种鉴定（ANI ≥95%）
   - Remove contaminated genomes / 移除污染的基因组

2. **Class Imbalance** / **类别不平衡**
   - Use `scale_pos_weight` in XGBoost / 在 XGBoost 中使用 `scale_pos_weight`
   - Consider SMOTE for severe imbalance / 对于严重不平衡考虑 SMOTE

3. **Feature Selection** / **特征选择**
   - Remove low-variance features / 移除低方差特征
   - Use SHAP for feature importance / 使用 SHAP 进行特征重要性分析

4. **Validation** / **验证**
   - Always use stratified k-fold CV / 始终使用分层 k 折交叉验证
   - Hold out 20% for final testing / 保留 20% 用于最终测试
   - Test on independent dataset if available / 如果可用，在独立数据集上测试

---

## Troubleshooting / 故障排除

### Common Issues / 常见问题

**1. Low AUC (<0.6)**

- **Cause** / **原因**: Insufficient training data or noisy labels / 训练数据不足或标签噪声
- **Solution** / **解决方案**: Increase dataset size, verify label quality / 增加数据集大小，验证标签质量

**2. Overfitting (train AUC >> test AUC)**

- **Cause** / **原因**: Model too complex / 模型过于复杂
- **Solution** / **解决方案**: Reduce `max_depth`, increase `min_child_weight` / 减少 `max_depth`，增加 `min_child_weight`

**3. Class imbalance warning**

- **Cause** / **原因**: Too few positive samples / 正样本太少
- **Solution** / **解决方案**: Collect more positive samples or use SMOTE / 收集更多正样本或使用 SMOTE

---

## See Also / 另见

- [Model Architecture](MODEL_ARCHITECTURE.md)
- [Data Format](DATA_FORMAT.md)
- [API Reference](API_REFERENCE.md)
- [Deployment Guide](DEPLOYMENT.md)
