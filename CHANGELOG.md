# Changelog / 更新日志

All notable changes to this project will be documented in this file.  
本项目的所有重要变更都将记录在此文件中。

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

---

## [3.0.0] - 2026-05

### Added / 新增

- **Complete documentation system** / **完整文档体系**
  
  - `docs/MODEL_ARCHITECTURE.md`: Detailed v3 dual-layer architecture / v3 双层架构详解
  - `docs/DATA_FORMAT.md`: Input/output format specifications / 输入输出格式说明
  - `docs/API_REFERENCE.md`: Python API reference with examples / Python API 参考文档
  - `docs/DEPLOYMENT.md`: Local, Docker, and cloud deployment guides / 本地、Docker、云部署指南
  - `docs/TRAINING_GUIDE.md`: Model training and second-layer fine-tuning / 模型训练和第二层微调指南

- **Modern packaging** / **现代化打包**
  
  - Migrated from `setup.py` to `pyproject.toml` (PEP 621) / 从 setup.py 迁移到 pyproject.toml
  - Added CLI entry point: `probiotic-screener` command / 添加 CLI 入口点
  - Added `dev` optional dependencies (pytest, black, flake8) / 添加开发依赖组

- **Enhanced testing** / **增强测试**
  
  - Comprehensive test suite in `tests/test_core.py` (12 test classes) / 完整测试套件（12 个测试类）
  - Coverage for all core modules / 覆盖所有核心模块

### Fixed / 修复

1. **Encoding issues** / **编码问题**
   
   - `io_utils.read_csv()` now accepts `encoding` parameter (default: UTF-8) / 现在接受 encoding 参数
   - `io_utils.save_csv()` and `save_text()` unified to UTF-8 / 统一为 UTF-8 编码

2. **Data validation** / **数据校验**
   
   - Added `validators.validate_value_ranges()` for numeric range checks / 新增数值范围校验
   - Warnings (not errors) for out-of-range values / 超出范围时发出警告（不中断流程）

3. **Scoring logic** / **评分逻辑**
   
   - Fixed column name mismatch: `antagonism_score` → `antagonism_score_dim` / 修复列名不一致
   - Genome quality scoring now uses ANI ≥99% as full score / 基因组质量评分现在使用 ANI ≥99% 为满分
   - Safety hard filters now correctly handle missing values / 安全硬筛选现在正确处理缺失值

4. **Report generation** / **报告生成**
   
   - `report.py` now includes dimension mean/max/min statistics / 现在包含各维度均值/最高/最低统计
   - Added failed strain reason summary table / 添加淘汰菌株原因汇总表

5. **ML predictor** / **ML 预测器**
   
   - Fixed feature vector shape mismatch in `predictor.predict()` / 修复特征向量形状不匹配
   - Improved error handling for missing model files / 改进缺失模型文件的错误处理

6. **Feature engineering** / **特征工程**
   
   - `extract_kmer_features()` now handles gzipped FASTA files / 现在支持 gzip 压缩的 FASTA 文件
   - Fixed k-mer counting for sequences with ambiguous bases / 修复含模糊碱基序列的 k-mer 计数

7. **Second-layer trainer** / **第二层训练器**
   
   - Added minimum sample size check (≥30 strains) / 添加最小样本量检查（≥30 株）
   - Improved cross-validation strategy for small datasets / 改进小数据集的交叉验证策略

8. **Evaluator** / **评估器**
   
   - Fixed SHAP summary plot generation for multi-label models / 修复多标签模型的 SHAP 汇总图生成
   - Added colorblind-friendly palette / 添加色盲友好调色板

9. **Visualizer** / **可视化器**
   
   - Fixed heatmap label truncation for long gene names / 修复长基因名的热图标签截断
   - Improved figure resolution (DPI 150 → 300) / 提高图像分辨率

10. **Streamlit app** / **Streamlit 应用**
    
    - Fixed file upload encoding issues / 修复文件上传编码问题
    - Added progress bars for batch predictions / 添加批量预测进度条

### Changed / 变更

- **License**: MIT → GPL v3.0 / **许可证**：MIT → GPL v3.0
- **Version**: 2.0.0 → 3.0.0 / **版本**：2.0.0 → 3.0.0
- **Repository structure**: Removed `setup.py`, `notebooks/`, `training_data/` from distribution / **仓库结构**：从发布版本中移除 setup.py、notebooks/、training_data/
- **Documentation**: All docs now bilingual (English + Chinese) / **文档**：所有文档现在双语（英文 + 中文）

### Removed / 移除

- `setup.py` (replaced by `pyproject.toml`) / 被 pyproject.toml 替代
- `notebooks/` (moved to separate repository) / 移至单独仓库
- `training_data/` (available via Zenodo/NCBI) / 通过 Zenodo/NCBI 获取
- GitHub Actions CI (user preference) / GitHub Actions CI（用户选择）

---

## [2.0.0] - 2026-05

### Added / 新增

- **Dual-layer architecture** / **双层架构**
  
  - Layer 1: 88 gene-level XGBoost classifiers / 第一层：88 个基因级 XGBoost 分类器
  - Layer 2: Optional phenotype regression models / 第二层：可选表型回归模型

- **12 functional categories** / **12 个功能类别**
  
  - Acid tolerance, bile tolerance, adhesion, bacteriocin, EPS production / 胃酸耐受、胆盐耐受、黏附、细菌素、EPS 产生
  - Safety (antibiotic resistance, virulence) / 安全性（抗生素耐药、毒力）
  - Oxidative stress, stress survival, vitamin production / 氧化应激、应激存活、维生素合成
  - Lactose metabolism, cholesterol reduction / 乳糖代谢、降胆固醇

- **Streamlit web UI** / **Streamlit Web 界面**
  
  - Interactive genome upload and prediction / 交互式基因组上传和预测
  - Real-time visualization of category scores / 实时可视化类别评分

- **CLI tool** / **命令行工具**
  
  - `run_pipeline.py predict` for single genome prediction / 单基因组预测
  - `run_pipeline.py train` for model training / 模型训练
  - `run_pipeline.py evaluate` for performance evaluation / 性能评估

- **Comprehensive functional gene database** / **完整功能基因数据库**
  
  - 214 functional genes across 12 categories / 12 个类别的 214 个功能基因
  - Literature-backed gene-phenotype mappings / 文献支持的基因-表型映射

### Changed / 变更

- **Feature engineering**: Added 4-mer frequency features (256 dims) / **特征工程**：添加 4-mer 频率特征（256 维）
- **Model architecture**: Switched from single multi-task model to 88 independent classifiers / **模型架构**：从单个多任务模型切换到 88 个独立分类器
- **Performance**: Mean AUC-ROC improved from 0.72 to 0.804 / **性能**：平均 AUC-ROC 从 0.72 提升到 0.804

---

## [1.0.0] - 2026-04

### Added / 新增

- Initial release / 初始版本
- Basic genome-based probiotic prediction / 基本基于基因组的益生菌预测
- Single multi-task XGBoost model / 单个多任务 XGBoost 模型
- 6 functional categories / 6 个功能类别
- Command-line interface / 命令行界面

---

## Legend / 图例

- **Added** / **新增**: New features / 新功能
- **Changed** / **变更**: Changes in existing functionality / 现有功能的变更
- **Deprecated** / **弃用**: Soon-to-be removed features / 即将移除的功能
- **Removed** / **移除**: Removed features / 已移除的功能
- **Fixed** / **修复**: Bug fixes / 错误修复
- **Security** / **安全**: Security fixes / 安全修复
