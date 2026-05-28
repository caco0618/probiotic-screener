# User Phenotype Data Guide

## Overview

This system supports uploading your own experimental measurement data to train a second-layer regression model.
When you have genome sequences and experimental measurements for **≥30 strains**, the system can train a regression model mapping functional gene presence/absence → actual phenotype values, providing more accurate predictions.

> ---
>
> ## 概述
>
> 本系统支持用户上传自己的实验测量数据，用于训练第二层回归模型。
> 当您拥有 **≥30 株**菌株的基因组序列和实验测量数据时，系统可以训练从功能基因存在/缺失 → 实际表型值的回归模型，提供更精确的预测。

---

## Data Format

Use `phenotype_data_template.csv` as a template. Fill in the following columns:

### Required Columns

| Column | Description | Example |
|--------|-------------|---------|
| `strain_id` | Unique strain identifier | LGG, WCFS1 |
| `genome_accession` | NCBI genome accession | GCA_000196555.1 |
| `genome_fasta_path` | Path to genome FASTA file | /path/to/genome.fna.gz |

### Phenotype Measurement Columns (optional, fill as many as possible)

| Column | Description | Unit | Method |
|--------|-------------|------|--------|
| `acid_survival_rate_ph2_3h (%)` | Survival rate at pH 2 for 3 h | % | Viable count |
| `acid_survival_rate_ph3_3h (%)` | Survival rate at pH 3 for 3 h | % | Viable count |
| `bile_survival_rate_0.3pct_24h (%)` | Survival in 0.3% bile salts for 24 h | % | Viable count |
| `bile_survival_rate_1pct_24h (%)` | Survival in 1% bile salts for 24 h | % | Viable count |
| `adhesion_rate_caco2 (%)` | Adhesion rate to Caco-2 cells | % | Fluorescence labeling |
| `adhesion_rate_hct116 (%)` | Adhesion rate to HCT116 cells | % | Fluorescence labeling |
| `antagonism_zone_ecoli_mm` | Inhibition zone vs. *E. coli* (mm) | mm | Agar diffusion |
| `antagonism_zone_salmonella_mm` | Inhibition zone vs. *Salmonella* (mm) | mm | Agar diffusion |
| `antagonism_zone_listeria_mm` | Inhibition zone vs. *Listeria* (mm) | mm | Agar diffusion |
| `eps_yield_g_per_L` | Exopolysaccharide yield | g/L | Phenol-sulfuric acid |
| `freeze_dry_survival_rate (%)` | Freeze-drying survival rate | % | Viable count |
| `antioxidant_dpph (%)` | DPPH radical scavenging rate | % | Spectrophotometry |
| `cholesterol_reduction (%)` | Cholesterol reduction rate | % | Enzymatic assay |
| `notes` | Notes | — | Strain source, culture conditions, etc. |

> ---
>
> ## 数据格式
>
> 请使用 `phenotype_data_template.csv` 作为模板，填写以下列：
>
> ### 必填列
>
> | 列名 | 说明 | 示例 |
> |------|------|------|
> | `strain_id` | 菌株唯一标识符 | LGG, WCFS1 |
> | `genome_accession` | NCBI 基因组登录号 | GCA_000196555.1 |
> | `genome_fasta_path` | 基因组 FASTA 文件路径 | /path/to/genome.fna.gz |
>
> ### 表型测量列（选填，建议尽量填写）
>
> | 列名 | 说明 | 单位 | 测量方法 |
> |------|------|------|---------|
> | `acid_survival_rate_ph2_3h (%)` | pH 2 条件下 3 小时存活率 | % | 活菌计数法 |
> | `acid_survival_rate_ph3_3h (%)` | pH 3 条件下 3 小时存活率 | % | 活菌计数法 |
> | `bile_survival_rate_0.3pct_24h (%)` | 0.3% 胆盐 24 小时存活率 | % | 活菌计数法 |
> | `bile_survival_rate_1pct_24h (%)` | 1% 胆盐 24 小时存活率 | % | 活菌计数法 |
> | `adhesion_rate_caco2 (%)` | 对 Caco-2 细胞的黏附率 | % | 荧光标记法 |
> | `adhesion_rate_hct116 (%)` | 对 HCT116 细胞的黏附率 | % | 荧光标记法 |
> | `antagonism_zone_ecoli_mm` | 对大肠杆菌的抑菌圈直径 | mm | 琼脂扩散法 |
> | `antagonism_zone_salmonella_mm` | 对沙门氏菌的抑菌圈直径 | mm | 琼脂扩散法 |
> | `antagonism_zone_listeria_mm` | 对李斯特菌的抑菌圈直径 | mm | 琼脂扩散法 |
> | `eps_yield_g_per_L` | 胞外多糖产量 | g/L | 苯酚-硫酸法 |
> | `freeze_dry_survival_rate (%)` | 冻干存活率 | % | 活菌计数法 |
> | `antioxidant_dpph (%)` | DPPH 自由基清除率 | % | 分光光度法 |
> | `cholesterol_reduction (%)` | 胆固醇降低率 | % | 酶法 |
> | `notes` | 备注信息 | — | 可填写菌株来源、培养条件等 |

---

## Data Quality Requirements

1. **Sample size**: Each phenotype metric needs at least **30 valid measurements** to train a reliable regression model
2. **Value ranges**: survival/adhesion rates 0–100%; inhibition zone 0–30 mm (0 = no activity); EPS yield 0–5 g/L
3. **Missing values**: leave cells empty for unmeasured metrics (do not fill with 0)
4. **Replicates**: at least 3 replicates per metric recommended; enter the mean value

> ---
>
> ## 数据质量要求
>
> 1. **样本量**：每个表型指标至少需要 **30 个有效测量值**才能训练可靠的回归模型
> 2. **数值范围**：存活率/黏附率 0–100%；抑菌圈直径 0–30 mm（0 表示无抑菌活性）；EPS 产量 0–5 g/L
> 3. **缺失值**：未测量的指标请留空（不要填 0）
> 4. **重复测量**：建议每个指标至少 3 次重复，填写平均值

---

## Experimental Protocols

### Gastric Acid Tolerance
- Medium: MRS broth, pH 2.0 or 3.0 (HCl); inoculum: 10⁸ CFU/mL; 37°C, 3 h
- Survival (%) = (viable count after / initial viable count) × 100

### Bile Salt Tolerance
- Medium: MRS broth + 0.3% or 1% porcine bile salts; inoculum: 10⁸ CFU/mL; 37°C, 24 h

### Cell Adhesion
- Cell line: Caco-2 or HCT116 (passage < 30); 10⁵ cells/well; 10⁸ CFU/mL bacteria; 2 h, 37°C, 5% CO₂

### Antimicrobial Activity
- Agar diffusion (Oxford cup); indicator strains: *E. coli* ATCC 25922, *Salmonella* ATCC 14028, *L. monocytogenes* ATCC 19115; 37°C, 24 h

> ---
>
> ## 实验标准化建议
>
> - **胃酸耐受**：MRS 肉汤 pH 2.0/3.0，10⁸ CFU/mL，37°C 3 h，活菌计数
> - **胆盐耐受**：MRS + 0.3%/1% 猪胆盐，10⁸ CFU/mL，37°C 24 h
> - **细胞黏附**：Caco-2/HCT116（传代 <30），10⁵ cells/well，10⁸ CFU/mL，37°C 2 h，5% CO₂
> - **抑菌活性**：琼脂扩散法（牛津杯），指示菌见上，37°C 24 h，测量抑菌圈直径（mm）

---

## Workflow

1. Download the `phenotype_data_template.csv` template
2. Fill in experimental data following the guidelines above
3. Upload the completed CSV on the "Model Training" page
4. The system checks data quality and trains the second-layer model
5. After training, the system uses your data for more accurate phenotype predictions

> ---
>
> ## 使用流程
>
> 1. 下载 `phenotype_data_template.csv` 模板
> 2. 按照上述说明填写实验数据
> 3. 在系统"模型训练"页面上传填写好的 CSV 文件
> 4. 系统自动检查数据质量并训练第二层模型
> 5. 训练完成后，系统将使用您的数据提供更精确的表型预测

---

## References

- FAO/WHO (2002). Guidelines for the Evaluation of Probiotics in Food.
- EFSA (2018). Update of the list of QPS-recommended biological agents.
- Lebeer et al. (2010). Host interactions of probiotic bacterial surface molecules. *Nature Reviews Microbiology*.
- Hill et al. (2014). Expert consensus document. *Nature Reviews Gastroenterology & Hepatology*.
