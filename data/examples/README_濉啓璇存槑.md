# Real Strain Data Guide

## Overview

This directory stores your laboratory's real strain data. Once filled in, copy the 4 CSV files to the `data/` directory (overwriting the template files), then run the pipeline.

```bash
# Copy your data to the data/ directory
cp data/real_strains/strains_metadata_EXAMPLE.csv data/strains_metadata_template.csv
cp data/real_strains/genome_features_EXAMPLE.csv data/genome_features_template.csv
cp data/real_strains/safety_features_EXAMPLE.csv data/safety_features_template.csv
cp data/real_strains/phenotype_features_EXAMPLE.csv data/phenotype_features_template.csv

# Run the pipeline (with AI prediction)
python run_pipeline.py --use-ml --models-dir models
```

> ---
>
> ## 概述
>
> 本目录用于存放您实验室的真实菌株数据。填写完成后，将 4 个 CSV 文件复制到 `data/` 目录（覆盖模板文件），然后运行流水线即可。

---

## File Descriptions

### 1. `strains_metadata_EXAMPLE.csv` — Strain Basic Information

| Field | Type | Description | Example |
|-------|------|-------------|---------|
| `strain_id` | string | **Unique identifier** (no duplicates) | `LP_001` |
| `species` | string | Species name (Latin) | `Lactiplantibacillus plantarum` |
| `source` | string | Isolation source | `Human intestine` |
| `sample_type` | string | Sample type | `feces` / `milk` / `fermented food` |
| `preservation_id` | string | Culture collection number (optional) | `CGMCC 1.2345` |
| `notes` | string | Notes (optional) | Any text |

### 2. `genome_features_EXAMPLE.csv` — Genomic Features

| Field | Type | Description | Typical Range |
|-------|------|-------------|---------------|
| `strain_id` | string | Must match metadata | — |
| `genome_size_bp` | integer | Genome size (bp) | 1,500,000–4,000,000 |
| `gc_content` | float | GC content (%) | 30.0–65.0 |
| `ani_identity` | float | ANI similarity (%) | 95.0–100.0 |
| `bsh_gene_count` | integer | Bile salt hydrolase gene count | 0–5 |
| `eps_cluster_present` | 0/1 | EPS biosynthesis cluster present | 0 or 1 |
| `bacteriocin_cluster_count` | integer | Bacteriocin gene cluster count | 0–5 |
| `adhesion_gene_count` | integer | Adhesion-related gene count | 0–15 |
| `stress_response_gene_count` | integer | Stress response gene count | 0–20 |
| `notes` | string | Notes (optional) | — |

**How to obtain genomic features:** Annotate with Prokka or Bakta, then search the `.gff` file by keyword. Or use the pipeline's `--prokka-dir` parameter for automatic parsing. If no annotation data is available, fill in 0.

### 3. `safety_features_EXAMPLE.csv` — Safety Features

| Field | Type | Description | Typical Values |
|-------|------|-------------|----------------|
| `strain_id` | string | Must match metadata | — |
| `amr_gene_count` | integer | Total AMR genes (CARD database) | 0–5 |
| `mobile_amr_gene_count` | integer | Mobile AMR genes (plasmid/transposon) | 0–3 |
| `virulence_gene_count` | integer | Virulence genes (VFDB database) | 0–5 |
| `hemolysis_result` | string | Hemolysis test result | `negative` / `alpha` / `beta` |
| `biogenic_amine_risk` | string | Biogenic amine production risk | `low` / `medium` / `high` |
| `plasmid_risk_level` | string | Plasmid risk level | `none` / `low` / `medium` / `high` |
| `notes` | string | Notes (optional) | — |

**Notes:** `hemolysis_result = "negative"` is a mandatory hard-filter criterion. `mobile_amr_gene_count > 0` triggers a safety warning.

### 4. `phenotype_features_EXAMPLE.csv` — Phenotype Functional Features

| Field | Type | Description | Typical Range |
|-------|------|-------------|---------------|
| `strain_id` | string | Must match metadata | — |
| `acid_survival_rate` | float | Acid tolerance survival (%, pH 2.5, 2 h) | 0–100 |
| `bile_survival_rate` | float | Bile salt tolerance survival (%, 0.3% bile, 4 h) | 0–100 |
| `adhesion_rate` | float | Intestinal epithelial adhesion rate (%, Caco-2) | 0–50 |
| `antagonism_score` | float | Inhibition zone diameter vs. pathogens (mm) | 0–35 |
| `bsh_activity` | 0/1 | Bile salt hydrolase activity (in vitro) | 0 or 1 |
| `eps_yield` | float | Exopolysaccharide yield (mg/L) | 0–500 |
| `freeze_dry_survival_rate` | float | Freeze-drying survival rate (%) | 0–100 |
| `notes` | string | Notes (optional) | — |

> ---
>
> ## 文件说明
>
> ### 1. `strains_metadata_EXAMPLE.csv` — 菌株基本信息
>
> | 字段 | 类型 | 说明 | 示例 |
> |------|------|------|------|
> | `strain_id` | 字符串 | **唯一标识符**（不可重复） | `LP_001` |
> | `species` | 字符串 | 物种名（拉丁文） | `Lactiplantibacillus plantarum` |
> | `source` | 字符串 | 分离来源 | `Human intestine` |
> | `sample_type` | 字符串 | 样品类型 | `feces` / `milk` / `fermented food` |
> | `preservation_id` | 字符串 | 保藏编号（可选） | `CGMCC 1.2345` |
> | `notes` | 字符串 | 备注（可选） | 任意文字 |
>
> ### 2. `genome_features_EXAMPLE.csv` — 基因组特征
>
> 字段含义见上表。如无注释数据，可填写估计值（0 表示未检测到）。可使用 Prokka 或 Bakta 注释基因组后搜索 `.gff` 文件获取各字段值。
>
> ### 3. `safety_features_EXAMPLE.csv` — 安全性特征
>
> - `hemolysis_result = "negative"` 为通过硬筛选的必要条件
> - `mobile_amr_gene_count > 0` 会触发安全警告
> - 如无 CARD/VFDB 数据，`amr_gene_count` 和 `virulence_gene_count` 可填 0
>
> ### 4. `phenotype_features_EXAMPLE.csv` — 表型功能特征
>
> 字段含义见上表。

---

## Quick Fill Guide

**Must fill (hard-filter dependencies):**
- `strain_id` (all tables), `species` (metadata), `hemolysis_result` (safety), `acid_survival_rate` + `bile_survival_rate` (phenotype)

**Strongly recommended (affects scoring):**
- `genome_size_bp`, `gc_content`, `bsh_gene_count`, `eps_cluster_present`, `adhesion_rate`, `antagonism_score`

**If a field is temporarily unavailable:** integer → `0`; float → `0.0`; `hemolysis_result` → `negative`; `biogenic_amine_risk` → `low`; `plasmid_risk_level` → `none`

> ---
>
> ## 快速填写指南
>
> **必填（硬筛选依赖）：** `strain_id`（所有表）、`species`（metadata）、`hemolysis_result`（safety）、`acid_survival_rate` + `bile_survival_rate`（phenotype）
>
> **强烈建议填写（影响评分）：** `genome_size_bp`、`gc_content`、`bsh_gene_count`、`eps_cluster_present`、`adhesion_rate`、`antagonism_score`
>
> **如果某项数据暂时没有：** 整数填 `0`；浮点数填 `0.0`；`hemolysis_result` 填 `negative`；`biogenic_amine_risk` 填 `low`；`plasmid_risk_level` 填 `none`

---

## Example Data

The `*_EXAMPLE.csv` files contain real parameters for 5 classic probiotic strains:

| Strain ID | Species | Reference |
|-----------|---------|-----------|
| LP_WCFS1 | *L. plantarum* WCFS1 | Kleerebezem et al. 2003 *PNAS* |
| LR_GG | *L. rhamnosus* GG | Gorbach & Goldin 1989 |
| LA_NCFM | *L. acidophilus* NCFM | Altermann et al. 2005 *PNAS* |
| BL_NCC2705 | *B. longum* NCC2705 | Schell et al. 2002 *PNAS* |
| LRE_DSM20016 | *L. reuteri* DSM 20016 | Casas & Dobrogosz 2000 |

Use these as **positive controls** to calibrate scores for your own strains.

> ---
>
> ## 示范数据说明
>
> 本目录中的 `*_EXAMPLE.csv` 文件包含 5 株经典益生菌的真实参数（见上表）。这些数据可作为**阳性对照**，帮助您校准自己菌株的评分。

---

## FAQ

**Q: What format requirements does strain_id have?**
A: Unique within the same file; use alphanumeric combinations, avoid spaces and special characters.

**Q: What if my strains don't have genome sequencing data?**
A: Set all genome feature fields to 0. The pipeline will skip genome scoring and use only phenotype data.

**Q: What input does the AI prediction require?**
A: The AI model uses genome features. Without genome data, the AI prediction score will be 0.5 (uncertain).

**Q: How do I add more strains?**
A: Add new rows to the CSV files. Ensure `strain_id` is exactly consistent across all 4 files.

> ---
>
> ## 常见问题
>
> **Q: strain_id 有什么格式要求？** 只要在同一文件内唯一即可，建议字母+数字组合，避免空格和特殊字符。
>
> **Q: 我的菌株没有基因组测序数据怎么办？** 基因组特征字段全部填 0，流水线会跳过基因组评分维度，仅用表型数据评分。
>
> **Q: AI 预测需要什么输入？** AI 模型使用基因组特征，如无基因组数据，AI 预测分数将为 0.5（不确定）。
>
> **Q: 如何添加更多菌株？** 直接在 CSV 文件中添加新行，确保 4 个文件中的 `strain_id` 完全一致。
