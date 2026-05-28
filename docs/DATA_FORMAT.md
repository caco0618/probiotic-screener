# Data Format / 数据格式

**Input and Output Specifications for LAB Probiotic Screener v3.0**  
**LAB 益生菌智能筛选系统 v3.0 输入输出格式说明**

---

## Input Formats / 输入格式

### 1. Genome FASTA (Required) / 基因组 FASTA（必需）

**File extensions** / **文件扩展名**: `.fna`, `.fa`, `.fasta`, `.fna.gz`, `.fa.gz`, `.fasta.gz`

**Format** / **格式**:
```
>contig_1
ATGCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG
ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGA
>contig_2
GCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAG
...
```

**Requirements** / **要求**:
- Standard nucleotide FASTA format / 标准核苷酸 FASTA 格式
- Supports multi-contig genomes / 支持多 contig 基因组
- Gzip compression supported / 支持 gzip 压缩
- Ambiguous bases (N, R, Y, etc.) are skipped in k-mer counting / 模糊碱基（N, R, Y 等）在 k-mer 计数时跳过

**Example** / **示例**:
```bash
# Uncompressed / 未压缩
genome.fna

# Gzip compressed / gzip 压缩
genome.fna.gz
```

---

### 2. Protein FASTA (Optional, for Full Mode) / 蛋白质 FASTA（可选，用于完整模式）

**File extensions** / **文件扩展名**: `.faa`, `.faa.gz`

**Format** / **格式**:
```
>protein_1 ATP synthase subunit alpha
MTKIAVDSLVPIGRGQRELIIGDRQTGKTAIAIDTIINQKTSQYQTDTATIQDGASIKV
FVGQEGVLKMPNQNIQTANPALEIAYPTGVVFADLVVQAEGKKLRGETAMTDAGQIVS
...
>protein_2 60 kDa chaperonin GroEL
MAKDVKFGADARALMLQGVDLLLADAVAVTMGPKGRTVIIEQSWGSPKVTKDGVTVAKS
IDLKDKYKNIGAKLVQDVANNTNEEAGDGTTTATVLARSIAKEGFEKISKGANPVEIRR
...
```

**Requirements** / **要求**:
- Standard protein FASTA format / 标准蛋白质 FASTA 格式
- Headers must contain functional annotations (gene names, product descriptions) / 文件头必须包含功能注释（基因名、产物描述）
- Used for functional gene presence detection / 用于功能基因存在检测
- If not provided, system runs in "k-mer only" mode (lower accuracy) / 如果未提供，系统以"仅 k-mer"模式运行（准确度较低）

**How to generate** / **如何生成**:
```bash
# Using Prokka (recommended for bacteria) / 使用 Prokka（推荐用于细菌）
prokka --outdir prokka_output --prefix strain_name genome.fna
# Output: prokka_output/strain_name.faa

# Using Prodigal / 使用 Prodigal
prodigal -i genome.fna -a proteins.faa -f gff
```

---

### 3. Phenotype Data (Optional, for Second-Layer Training) / 表型数据（可选，用于第二层训练）

**File**: `phenotype_data.csv`

**Format** / **格式**:
```csv
strain_id,acid_survival_rate_ph2_3h (%),bile_survival_rate_0.3pct_24h (%),adhesion_rate_caco2 (%),antagonism_zone_ecoli_mm,eps_yield_g_per_L,freeze_dry_survival_rate (%),cholesterol_reduction (%)
strain_001,85.3,72.1,45.6,12.5,2.3,88.9,35.2
strain_002,78.9,68.4,52.3,15.2,1.8,82.1,28.7
strain_003,92.1,81.5,38.9,10.8,3.1,91.3,42.5
...
```

**Requirements** / **要求**:
- CSV format with header row / CSV 格式，带标题行
- `strain_id` column must match genome file names / `strain_id` 列必须与基因组文件名匹配
- Minimum 30 strains required for training / 训练至少需要 30 株菌
- Missing values allowed (will be imputed or skipped) / 允许缺失值（将被填充或跳过）

**Available phenotype columns** / **可用表型列**:
- `acid_survival_rate_ph2_3h (%)` / 胃酸存活率 pH 2 3h (%)
- `acid_survival_rate_ph3_3h (%)` / 胃酸存活率 pH 3 3h (%)
- `bile_survival_rate_0.3pct_24h (%)` / 胆盐存活率 0.3% 24h (%)
- `bile_survival_rate_1pct_24h (%)` / 胆盐存活率 1% 24h (%)
- `adhesion_rate_caco2 (%)` / Caco-2 黏附率 (%)
- `adhesion_rate_hct116 (%)` / HCT-116 黏附率 (%)
- `antagonism_zone_ecoli_mm` / 大肠杆菌抑菌圈 (mm)
- `antagonism_zone_salmonella_mm` / 沙门氏菌抑菌圈 (mm)
- `antagonism_zone_listeria_mm` / 李斯特菌抑菌圈 (mm)
- `eps_yield_g_per_L` / EPS 产量 (g/L)
- `freeze_dry_survival_rate (%)` / 冻干存活率 (%)
- `antioxidant_dpph (%)` / 抗氧化活性 DPPH (%)
- `cholesterol_reduction (%)` / 降胆固醇率 (%)

**Templates** / **模板**:
See `data/templates/phenotype_data_template.csv` for a blank template.  
查看 `data/templates/phenotype_data_template.csv` 获取空白模板。

---

## Output Formats / 输出格式

### 1. JSON Output (Default) / JSON 输出（默认）

**File**: `result.json`

**Structure** / **结构**:
```json
{
  "mode": "full",
  "gene_predictions": {
    "acid_tolerance__atpA": {
      "probability": 0.8523,
      "binary": 1
    },
    "acid_tolerance__atpB": {
      "probability": 0.7891,
      "binary": 1
    },
    "bile_tolerance__bsh": {
      "probability": 0.9234,
      "binary": 1
    },
    ...
  },
  "category_scores": {
    "acid_tolerance": 72.5,
    "bile_tolerance": 81.3,
    "adhesion": 68.9,
    "bacteriocin": 45.2,
    "eps_production": 55.7,
    "safety_antibiotic": 12.3,
    "safety_virulence": 8.1,
    "oxidative_stress": 78.4,
    "stress_survival": 82.6,
    "vitamin_production": 65.3,
    "lactose_metabolism": 71.2,
    "cholesterol_reduction": 88.9
  },
  "safety": {
    "antibiotic_resistance_risk": "LOW",
    "antibiotic_resistance_genes": {},
    "virulence_risk": "LOW",
    "virulence_genes": {},
    "overall_safety": "SAFE"
  },
  "overall_score": 68.7,
  "recommendation": "Good",
  "feature_vector_shape": [1, 472],
  "n_genes_predicted": 88
}
```

**Field descriptions** / **字段说明**:
- `mode`: "kmer_only" or "full" / "仅 k-mer" 或 "完整"
- `gene_predictions`: 88 gene-level predictions / 88 个基因级预测
  - `probability`: 0-1 (probability of gene presence) / 0-1（基因存在概率）
  - `binary`: 0 or 1 (threshold = 0.5) / 0 或 1（阈值 = 0.5）
- `category_scores`: 12 category scores (0-100) / 12 个类别评分（0-100）
- `safety`: Safety assessment / 安全评估
  - `antibiotic_resistance_risk`: "LOW" / "MEDIUM" / "HIGH"
  - `virulence_risk`: "LOW" / "MEDIUM" / "HIGH"
  - `overall_safety`: "SAFE" / "CAUTION" / "UNSAFE"
- `overall_score`: Weighted average of category scores (0-100) / 类别评分的加权平均（0-100）
- `recommendation`: "Excellent" / "Good" / "Moderate" / "Poor"

---

### 2. CSV Output (Batch Mode) / CSV 输出（批量模式）

**File**: `results.csv`

**Format** / **格式**:
```csv
genome,mode,overall_score,recommendation,safety,cat_bile_tolerance,cat_adhesion,cat_bacteriocin,cat_eps_production,cat_oxidative_stress,cat_stress_survival,cat_vitamin_production,cat_lactose_metabolism,cat_cholesterol_reduction
genome_001.fna,full,68.7,Good,SAFE,81.3,68.9,45.2,55.7,78.4,82.6,65.3,71.2,88.9
genome_002.fna,full,72.3,Good,SAFE,85.1,72.4,52.8,61.3,81.2,85.9,68.7,74.5,91.2
genome_003.fna,kmer_only,45.2,Moderate,CAUTION,52.3,41.8,28.9,35.2,48.7,51.3,42.1,45.6,58.3
...
```

**Columns** / **列**:
- `genome`: Genome file name / 基因组文件名
- `mode`: Prediction mode / 预测模式
- `overall_score`: Overall probiotic score (0-100) / 综合益生菌评分（0-100）
- `recommendation`: Recommendation tier / 推荐等级
- `safety`: Overall safety assessment / 总体安全评估
- `cat_*`: Category scores (0-100) / 类别评分（0-100）

---

### 3. Text Report (CLI Mode) / 文本报告（CLI 模式）

**File**: `report.txt`

**Format** / **格式**:
```
LAB益生菌智能筛选系统 v3.0 预测报告
==================================================
基因组: genome_001.fna
模式: full
综合评分: 68.7/100
推荐等级: Good
安全评级: SAFE

类别评分:
  bile_tolerance: 81.3
  adhesion: 68.9
  bacteriocin: 45.2
  eps_production: 55.7
  oxidative_stress: 78.4
  stress_survival: 82.6
  vitamin_production: 65.3
  lactose_metabolism: 71.2
  cholesterol_reduction: 88.9

检测到的功能基因 (top 10):
  bile_tolerance__bsh: 0.92
  cholesterol_reduction__bsh: 0.92
  stress_survival__cspA: 0.89
  acid_tolerance__atpA: 0.85
  oxidative_stress__sodA: 0.83
  ...

安全评估:
  抗生素耐药风险: LOW
  毒力风险: LOW
  总体安全性: SAFE
```

---

## CSV Templates / CSV 模板

The repository includes blank CSV templates in `data/templates/`:  
仓库在 `data/templates/` 中包含空白 CSV 模板：

1. **strains_metadata_template.csv** / **菌株元数据模板**
   - Columns: `strain_id`, `species`, `source`, `sample_type`, `preservation_id`

2. **genome_features_template.csv** / **基因组特征模板**
   - Columns: `strain_id`, `genome_size_bp`, `gc_content`, `ani_identity`, `bsh_gene_count`, `eps_cluster_present`, `bacteriocin_cluster_count`, `adhesion_gene_count`, `stress_response_gene_count`

3. **safety_features_template.csv** / **安全特征模板**
   - Columns: `strain_id`, `amr_gene_count`, `mobile_amr_gene_count`, `virulence_gene_count`, `hemolysis_result`, `biogenic_amine_risk`, `plasmid_risk_level`

4. **phenotype_features_template.csv** / **表型特征模板**
   - Columns: `strain_id`, `acid_survival_rate`, `bile_survival_rate`, `adhesion_rate`, `antagonism_score`, `bsh_activity`, `eps_yield`, `freeze_dry_survival_rate`

5. **phenotype_data_template.csv** / **表型数据模板**
   - Columns: All 13 phenotype columns listed above / 上述所有 13 个表型列

**Example files** / **示例文件**:
See `data/examples/` for filled examples.  
查看 `data/examples/` 获取填写示例。

---

## File Size Limits / 文件大小限制

| File Type / 文件类型 | Recommended Size / 推荐大小 | Maximum Size / 最大大小 |
| -------------------- | --------------------------- | ----------------------- |
| Genome FASTA         | 1-5 MB                      | 50 MB                   |
| Protein FASTA        | 0.5-2 MB                    | 20 MB                   |
| Phenotype CSV        | < 1 MB                      | 10 MB                   |

**Note** / **注意**: Larger files may require more processing time.  
更大的文件可能需要更长的处理时间。

---

## See Also / 另见

- [Model Architecture](MODEL_ARCHITECTURE.md)
- [API Reference](API_REFERENCE.md)
- [Training Guide](TRAINING_GUIDE.md)
