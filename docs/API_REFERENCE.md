# API Reference / API 参考

**Python API for LAB Probiotic Screener v3.0**  
**LAB 益生菌智能筛选系统 v3.0 Python API**

---

## Core Prediction API / 核心预测 API

### `predict()`

Predict probiotic functional profile for a single genome.  
预测单个基因组的益生功能特征。

```python
from src.ml.predictor import predict

result = predict(
    fasta_path="genome.fna",
    faa_path="proteins.faa",  # Optional
    model_dir="models/v2"
)
```

**Parameters** / **参数**:
- `fasta_path` (str): Path to genome FASTA file (required) / 基因组 FASTA 文件路径（必需）
- `faa_path` (str, optional): Path to protein FASTA file / 蛋白质 FASTA 文件路径（可选）
- `model_dir` (str): Directory containing trained models (default: "models/v2") / 训练模型目录（默认："models/v2"）

**Returns** / **返回值**:
```python
{
    'mode': 'full',  # or 'kmer_only'
    'gene_predictions': {
        'acid_tolerance__atpA': {'probability': 0.85, 'binary': 1},
        ...
    },
    'category_scores': {
        'bile_tolerance': 72.5,
        ...
    },
    'safety': {
        'antibiotic_resistance_risk': 'LOW',
        'virulence_risk': 'LOW',
        'overall_safety': 'SAFE'
    },
    'overall_score': 68.7,
    'recommendation': 'Good',
    'feature_vector_shape': (1, 472),
    'n_genes_predicted': 88
}
```

---

### `predict_batch()`

Batch prediction for multiple genomes.  
批量预测多个基因组。

```python
from src.ml.predictor import predict_batch

results_df = predict_batch(
    fasta_paths=["genome1.fna", "genome2.fna", "genome3.fna"],
    faa_paths=["proteins1.faa", "proteins2.faa", None],  # Optional
    model_dir="models/v2"
)
```

**Parameters** / **参数**:
- `fasta_paths` (list of str): List of genome FASTA paths / 基因组 FASTA 路径列表
- `faa_paths` (list of str, optional): List of protein FASTA paths (same order) / 蛋白质 FASTA 路径列表（相同顺序）
- `model_dir` (str): Directory containing trained models / 训练模型目录

**Returns** / **返回值**:
```python
pd.DataFrame with columns:
    - genome: str
    - mode: str
    - overall_score: float
    - recommendation: str
    - safety: str
    - cat_bile_tolerance: float
    - cat_adhesion: float
    - ...
```

---

## Feature Engineering API / 特征工程 API

### `extract_kmer_features()`

Extract k-mer frequency features from a genome FASTA.  
从基因组 FASTA 提取 k-mer 频率特征。

```python
from src.ml.feature_engineer import extract_kmer_features

features = extract_kmer_features(
    fasta_path="genome.fna",
    k=4
)
```

**Parameters** / **参数**:
- `fasta_path` (str): Path to genome FASTA / 基因组 FASTA 路径
- `k` (int): k-mer length (default: 4) / k-mer 长度（默认：4）

**Returns** / **返回值**:
```python
{
    'AAAA': 0.0023,
    'AAAC': 0.0018,
    ...,
    'gc_percent': 45.2,
    'genome_size_mb': 2.3
}
```

---

### `extract_protein_features()`

Extract functional gene presence from protein FASTA.  
从蛋白质 FASTA 提取功能基因存在。

```python
from src.ml.feature_engineer import extract_protein_features

features = extract_protein_features(
    faa_path="proteins.faa"
)
```

**Parameters** / **参数**:
- `faa_path` (str): Path to protein FASTA / 蛋白质 FASTA 路径

**Returns** / **返回值**:
```python
{
    'acid_tolerance__atpA': 1,
    'acid_tolerance__atpB': 1,
    'bile_tolerance__bsh': 0,
    ...
}
```

---

### `build_feature_vector()`

Build complete feature vector for prediction.  
构建用于预测的完整特征向量。

```python
from src.ml.feature_engineer import build_feature_vector

X, feature_cols = build_feature_vector(
    fasta_path="genome.fna",
    faa_path="proteins.faa",  # Optional
    feature_cols_path="models/v2/feature_cols.pkl"
)
```

**Parameters** / **参数**:
- `fasta_path` (str): Path to genome FASTA / 基因组 FASTA 路径
- `faa_path` (str, optional): Path to protein FASTA / 蛋白质 FASTA 路径
- `feature_cols_path` (str): Path to saved feature column order / 保存的特征列顺序路径

**Returns** / **返回值**:
- `X` (np.ndarray): Feature matrix (1 × 472) / 特征矩阵（1 × 472）
- `feature_cols` (list): Feature column names / 特征列名

---

## Training API / 训练 API

### `train_gene_level_models()`

Train gene-level XGBoost models.  
训练基因级 XGBoost 模型。

```python
from src.ml.trainer import train_gene_level_models
import pandas as pd

X = pd.read_csv("training_data/features_v2.csv", index_col=0)
Y = pd.read_csv("training_data/functional_gene_labels_v2.csv", index_col=0)

results = train_gene_level_models(
    X=X,
    Y=Y,
    output_dir="models/custom",
    min_positives=5,
    cv_folds=5,
    verbose=True
)
```

**Parameters** / **参数**:
- `X` (pd.DataFrame): Feature matrix (n_samples × n_features) / 特征矩阵
- `Y` (pd.DataFrame): Binary label matrix (n_samples × n_genes) / 二进制标签矩阵
- `output_dir` (str): Output directory for models / 模型输出目录
- `min_positives` (int): Minimum positive samples per gene (default: 5) / 每个基因的最小正样本数
- `cv_folds` (int): Cross-validation folds (default: 5) / 交叉验证折数
- `verbose` (bool): Print progress (default: True) / 打印进度

**Returns** / **返回值**:
```python
{
    'models': dict,  # {gene_name: XGBClassifier}
    'scaler': StandardScaler,
    'results_df': pd.DataFrame,  # CV results
    'feature_cols': list,
    'label_cols': list
}
```

---

### `retrain_with_user_data()`

Train second-layer regression models with user phenotype data.  
使用用户表型数据训练第二层回归模型。

```python
from src.ml.second_layer_trainer import retrain_with_user_data

results = retrain_with_user_data(
    phenotype_csv="data/phenotype_data.csv",
    genome_dir="genomes/",
    output_dir="models/custom_layer2",
    min_samples=30
)
```

**Parameters** / **参数**:
- `phenotype_csv` (str): Path to phenotype data CSV / 表型数据 CSV 路径
- `genome_dir` (str): Directory containing genome FASTA files / 基因组 FASTA 文件目录
- `output_dir` (str): Output directory for models / 模型输出目录
- `min_samples` (int): Minimum samples required (default: 30) / 所需最小样本数

**Returns** / **返回值**:
```python
{
    'models': dict,  # {phenotype: regressor}
    'cv_results': pd.DataFrame,
    'feature_importance': pd.DataFrame
}
```

---

## Evaluation API / 评估 API

### `ModelEvaluator.run_full_evaluation()`

Run comprehensive model evaluation.  
运行全面的模型评估。

```python
from src.ml.evaluator import ModelEvaluator

evaluator = ModelEvaluator(output_dir="output/evaluation")

evaluator.run_full_evaluation(
    models=models,
    X_test=X_test,
    y_test=y_test,
    feature_names=feature_cols,
    label_names=label_cols
)
```

**Parameters** / **参数**:
- `models` (dict): Trained models / 训练模型
- `X_test` (np.ndarray): Test features / 测试特征
- `y_test` (np.ndarray): Test labels / 测试标签
- `feature_names` (list): Feature names / 特征名
- `label_names` (list): Label names / 标签名

**Outputs** / **输出**:
- `cv_comparison.png`: Cross-validation comparison / 交叉验证比较
- `roc_curves.png`: ROC curves / ROC 曲线
- `shap_summary.png`: SHAP feature importance / SHAP 特征重要性
- `confusion_matrices.png`: Confusion matrices / 混淆矩阵
- `evaluation_report.csv`: Detailed metrics / 详细指标

---

## Utility Functions / 实用函数

### `io_utils.read_csv()`

Read CSV with encoding support.  
读取 CSV，支持编码。

```python
from src.io_utils import read_csv

df = read_csv("data.csv", encoding="utf-8")
```

---

### `io_utils.save_csv()`

Save DataFrame to CSV.  
保存 DataFrame 到 CSV。

```python
from src.io_utils import save_csv

save_csv(df, "output/results.csv", encoding="utf-8")
```

---

### `validators.validate_columns()`

Validate required columns in DataFrame.  
验证 DataFrame 中的必需列。

```python
from src.validators import validate_columns

validate_columns(
    df=df,
    required_columns=["strain_id", "species"],
    table_name="metadata"
)
```

---

### `validators.validate_value_ranges()`

Check numeric value ranges.  
检查数值范围。

```python
from src.validators import validate_value_ranges

validate_value_ranges(df=df, table_name="phenotype")
```

---

## Complete Example / 完整示例

```python
#!/usr/bin/env python3
"""
Complete workflow: predict → evaluate → retrain
完整工作流：预测 → 评估 → 重新训练
"""

from src.ml.predictor import predict, predict_batch
from src.ml.trainer import train_gene_level_models
from src.ml.second_layer_trainer import retrain_with_user_data
from src.ml.evaluator import ModelEvaluator
import pandas as pd

# 1. Single genome prediction / 单基因组预测
result = predict(
    fasta_path="genome.fna",
    faa_path="proteins.faa",
    model_dir="models/v2"
)
print(f"Overall score: {result['overall_score']}/100")
print(f"Safety: {result['safety']['overall_safety']}")

# 2. Batch prediction / 批量预测
fasta_files = ["genome1.fna", "genome2.fna", "genome3.fna"]
results_df = predict_batch(fasta_paths=fasta_files)
results_df.to_csv("output/batch_results.csv", index=False)

# 3. Train custom models / 训练自定义模型
X = pd.read_csv("training_data/features_v2.csv", index_col=0)
Y = pd.read_csv("training_data/functional_gene_labels_v2.csv", index_col=0)

train_results = train_gene_level_models(
    X=X,
    Y=Y,
    output_dir="models/custom",
    cv_folds=5
)
print(f"Trained {len(train_results['models'])} models")

# 4. Second-layer training / 第二层训练
layer2_results = retrain_with_user_data(
    phenotype_csv="data/phenotype_data.csv",
    genome_dir="genomes/",
    output_dir="models/custom_layer2"
)
print(f"Trained {len(layer2_results['models'])} phenotype models")

# 5. Evaluation / 评估
evaluator = ModelEvaluator(output_dir="output/evaluation")
evaluator.run_full_evaluation(
    models=train_results['models'],
    X_test=X,
    y_test=Y,
    feature_names=train_results['feature_cols'],
    label_names=train_results['label_cols']
)
print("Evaluation complete. See output/evaluation/")
```

---

## See Also / 另见

- [Model Architecture](MODEL_ARCHITECTURE.md)
- [Data Format](DATA_FORMAT.md)
- [Training Guide](TRAINING_GUIDE.md)
- [Deployment Guide](DEPLOYMENT.md)
