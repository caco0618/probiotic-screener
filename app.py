"""
LAB益生菌智能筛选系统 v3.0 - Streamlit Web应用
"""
import os
import io
import json
import zipfile
import tempfile
import pickle
import numpy as np
import pandas as pd
import streamlit as st
import plotly.graph_objects as go
import plotly.express as px

st.set_page_config(
    page_title="LAB益生菌智能筛选系统 v3.0",
    page_icon="🦠",
    layout="wide",
    initial_sidebar_state="expanded",
)

MODEL_DIR = "models/v2"
DATA_DIR = "training_data"


@st.cache_resource
def load_models():
    """Load trained models (cached)."""
    try:
        with open(os.path.join(MODEL_DIR, "xgb_models.pkl"), "rb") as f:
            models = pickle.load(f)
        with open(os.path.join(MODEL_DIR, "scaler.pkl"), "rb") as f:
            scaler = pickle.load(f)
        with open(os.path.join(MODEL_DIR, "feature_cols.pkl"), "rb") as f:
            feature_cols = pickle.load(f)
        with open(os.path.join(MODEL_DIR, "label_cols.pkl"), "rb") as f:
            label_cols = pickle.load(f)
        return models, scaler, feature_cols, label_cols, True
    except Exception as e:
        return None, None, None, None, False


@st.cache_data
def load_reference_data():
    """Load reference database."""
    try:
        meta = pd.read_csv(os.path.join(DATA_DIR, "genome_metadata.csv"), index_col=0)
        meta.index = meta.index.str.replace("^NCBI_", "", regex=True)
        cat = pd.read_csv(os.path.join(DATA_DIR, "category_labels_useful.csv"), index_col=0)
        merged = meta.join(cat, how="inner")
        return merged
    except Exception:
        return None


def models_available():
    _, _, _, _, ok = load_models()
    return ok


def run_prediction(fasta_bytes: bytes, faa_bytes: bytes = None):
    """Run prediction on uploaded file bytes."""
    models, scaler, feature_cols, label_cols, ok = load_models()
    if not ok:
        return None, "模型文件未找到，请先训练模型"

    with tempfile.TemporaryDirectory() as tmpdir:
        fasta_path = os.path.join(tmpdir, "genome.fna")
        with open(fasta_path, "wb") as f:
            f.write(fasta_bytes)

        faa_path = None
        if faa_bytes:
            faa_path = os.path.join(tmpdir, "proteins.faa")
            with open(faa_path, "wb") as f:
                f.write(faa_bytes)

        try:
            import sys
            sys.path.insert(0, ".")
            from src.ml.feature_engineer import build_feature_vector

            X_raw, _ = build_feature_vector(
                fasta_path, faa_path=faa_path,
                feature_cols_path=os.path.join(MODEL_DIR, "feature_cols.pkl")
            )
            X_scaled = scaler.transform(X_raw)

            gene_predictions = {}
            gene_probs = {}
            for label in label_cols:
                if label in models:
                    prob = float(models[label].predict_proba(X_scaled)[0, 1])
                    gene_predictions[label] = {"probability": round(prob, 4), "binary": int(prob >= 0.5)}
                    gene_probs[label] = prob

            cat_scores = {}
            for gene_key, prob in gene_probs.items():
                cat = gene_key.split("__")[0]
                cat_scores.setdefault(cat, []).append(prob)
            category_scores = {cat: round(float(np.mean(probs)) * 100, 1) for cat, probs in cat_scores.items()}

            AR_GENES = ["safety_antibiotic__aphA", "safety_antibiotic__catA",
                        "safety_antibiotic__blaZ", "safety_antibiotic__mecA",
                        "safety_antibiotic__tetM", "safety_antibiotic__vanA",
                        "safety_antibiotic__ermB"]
            VIR_GENES = ["safety_virulence__odc", "safety_virulence__cpd",
                         "safety_virulence__hyl", "safety_virulence__gelE"]
            ar_found = {g: gene_probs[g] for g in AR_GENES if g in gene_probs and gene_probs[g] > 0.5}
            vir_found = {g: gene_probs[g] for g in VIR_GENES if g in gene_probs and gene_probs[g] > 0.5}
            ar_risk = "HIGH" if len(ar_found) >= 2 else "MEDIUM" if len(ar_found) == 1 else "LOW"
            vir_risk = "HIGH" if len(vir_found) >= 2 else "MEDIUM" if len(vir_found) == 1 else "LOW"
            overall_safety = ("UNSAFE" if ar_risk == "HIGH" or vir_risk == "HIGH"
                              else "CAUTION" if ar_risk == "MEDIUM" or vir_risk == "MEDIUM"
                              else "SAFE")

            WEIGHTS = {"bile_tolerance": 0.15, "adhesion": 0.15, "bacteriocin": 0.10,
                       "eps_production": 0.10, "oxidative_stress": 0.10, "stress_survival": 0.10,
                       "vitamin_production": 0.10, "lactose_metabolism": 0.10, "cholesterol_reduction": 0.10}
            ws, tw = 0.0, 0.0
            for cat, w in WEIGHTS.items():
                if cat in category_scores:
                    ws += category_scores[cat] * w
                    tw += w
            base_score = ws / tw if tw > 0 else 50.0
            if overall_safety == "UNSAFE":
                base_score *= 0.5
            elif overall_safety == "CAUTION":
                base_score *= 0.8
            overall_score = round(min(100.0, max(0.0, base_score)), 1)

            if overall_safety == "UNSAFE":
                rec = "Poor"
            elif overall_score >= 75:
                rec = "Excellent"
            elif overall_score >= 60:
                rec = "Good"
            elif overall_score >= 45:
                rec = "Moderate"
            else:
                rec = "Poor"

            return {
                "mode": "full" if faa_bytes else "kmer_only",
                "gene_predictions": gene_predictions,
                "category_scores": category_scores,
                "safety": {
                    "antibiotic_resistance_risk": ar_risk,
                    "antibiotic_resistance_genes": ar_found,
                    "virulence_risk": vir_risk,
                    "virulence_genes": vir_found,
                    "overall_safety": overall_safety,
                },
                "overall_score": overall_score,
                "recommendation": rec,
            }, None
        except Exception as e:
            return None, f"预测失败: {str(e)}"


def make_radar_chart(category_scores: dict):
    """Create plotly radar chart for category scores."""
    cats = list(category_scores.keys())
    vals = [category_scores[c] for c in cats]
    vals_closed = vals + [vals[0]]
    cats_closed = cats + [cats[0]]

    fig = go.Figure()
    fig.add_trace(go.Scatterpolar(
        r=vals_closed, theta=cats_closed,
        fill="toself", name="功能评分",
        line_color="steelblue", fillcolor="rgba(70,130,180,0.3)"
    ))
    fig.update_layout(
        polar=dict(radialaxis=dict(visible=True, range=[0, 100])),
        showlegend=False, height=400,
        title="功能类别评分雷达图"
    )
    return fig


# ── Sidebar ──────────────────────────────────────────────────────────────────

st.sidebar.title("LAB益生菌系统")
st.sidebar.markdown("---")
page = st.sidebar.radio(
    "导航",
    ["首页", "单株分析", "批量筛选", "模型训练", "参考数据库"],
    label_visibility="collapsed"
)

model_ok = models_available()
if model_ok:
    st.sidebar.success("模型已加载")
else:
    st.sidebar.warning("模型未训练")

st.sidebar.markdown("---")
st.sidebar.markdown("**系统信息**")
st.sidebar.markdown("- 参考菌株: 260株")
st.sidebar.markdown("- 功能基因: 88个")
st.sidebar.markdown("- 功能类别: 12类")
st.sidebar.markdown("- 模型: XGBoost")

# ── Page 1: 首页 ─────────────────────────────────────────────────────────────

if page == "首页":
    st.title("LAB益生菌智能筛选系统 v3.0")
    st.markdown("**基于基因组序列的益生菌功能特征预测平台**")
    st.markdown("---")

    col1, col2, col3, col4 = st.columns(4)
    col1.metric("参考菌株", "260株", "LAB数据库")
    col2.metric("功能基因", "88个", "判别性基因")
    col3.metric("功能类别", "12类", "益生菌功能")
    col4.metric("平均AUC", "0.804", "5折交叉验证")

    st.markdown("---")
    st.subheader("快速开始")

    col1, col2 = st.columns(2)
    with col1:
        st.markdown("**Web界面使用步骤:**")
        st.markdown("""
1. 点击左侧 **单株分析** 上传基因组FASTA文件
2. 可选上传蛋白质序列文件(.faa)以提高精度
3. 点击 **开始预测** 获取功能评分
4. 查看雷达图、基因预测表和安全评估
5. 使用 **批量筛选** 处理多个菌株
        """)
    with col2:
        st.markdown("**命令行使用:**")
        st.code("""
# 单株预测
python run_pipeline.py predict \
  --fasta genome.fna \
  --faa proteins.faa \
  --output result.csv

# 批量预测
python run_pipeline.py batch \
  --input_dir genomes/ \
  --output batch_results.csv
        """, language="bash")

    st.markdown("---")
    st.subheader("12个功能类别说明")
    categories_info = {
        "acid_tolerance": ("耐酸性", "在低pH环境中存活的能力"),
        "bile_tolerance": ("耐胆汁性", "在胆汁盐环境中存活，胆盐水解酶(BSH)等"),
        "adhesion": ("黏附性", "黏附肠道上皮细胞的能力"),
        "bacteriocin": ("细菌素产生", "产生抑制病原菌的抗菌肽"),
        "eps_production": ("胞外多糖", "产生保护性多糖"),
        "safety_antibiotic": ("抗生素耐药", "[!] 安全性指标：携带耐药基因风险"),
        "safety_virulence": ("毒力因子", "[!] 安全性指标：携带毒力基因风险"),
        "oxidative_stress": ("氧化应激抵抗", "抵抗活性氧的能力"),
        "stress_survival": ("应激存活", "渗透压、热应激等环境适应能力"),
        "vitamin_production": ("维生素合成", "合成叶酸、核黄素、维生素K等"),
        "lactose_metabolism": ("乳糖代谢", "分解乳糖的能力"),
        "cholesterol_reduction": ("降胆固醇", "降低血清胆固醇的潜力"),
    }
    cols = st.columns(3)
    for i, (cat, (name, desc)) in enumerate(categories_info.items()):
        with cols[i % 3]:
            icon = "[!]" if "safety" in cat else "[+]"
            st.markdown(f"**{icon} {name}** (`{cat}`)")
            st.caption(desc)

# ── Page 2: 单株分析 ─────────────────────────────────────────────────────────

elif page == "单株分析":
    st.title("单株分析")
    st.markdown("上传基因组序列文件，获取全面的益生菌功能预测报告")

    if not model_ok:
        st.warning("模型文件未找到。请先在 **模型训练** 页面训练模型，或确认模型文件存在于 `models/v2/`")

    col1, col2 = st.columns([1, 1])
    with col1:
        fasta_file = st.file_uploader(
            "上传基因组FASTA文件 (必需)",
            type=["fna", "fa", "fasta", "gz"],
            help="支持 .fna, .fa, .fasta 格式，可gzip压缩"
        )
    with col2:
        faa_file = st.file_uploader(
            "上传蛋白质序列文件 (可选，提高精度)",
            type=["faa", "gz"],
            help="Prokka或NCBI注释的蛋白质序列文件"
        )

    if fasta_file:
        st.info(f"已上传: {fasta_file.name} ({fasta_file.size/1024:.1f} KB)")
    if faa_file:
        st.info(f"已上传蛋白质文件: {faa_file.name} ({faa_file.size/1024:.1f} KB)")

    if st.button("开始预测", type="primary", disabled=not model_ok):
        with st.spinner("正在分析基因组序列..."):
            fasta_bytes = fasta_file.read()
            faa_bytes = faa_file.read() if faa_file else None
            result, error = run_prediction(fasta_bytes, faa_bytes)

        if error:
            st.error(f"预测失败: {error}")
        elif result:
            st.success(f"预测完成！模式: {'全功能模式' if result['mode'] == 'full' else 'k-mer模式'}")

            score = result["overall_score"]
            rec = result["recommendation"]
            rec_cn = {"Excellent": "优秀", "Good": "良好", "Moderate": "一般", "Poor": "较差"}.get(rec, rec)

            col1, col2, col3 = st.columns(3)
            col1.metric("综合评分", f"{score}/100")
            col2.metric("推荐等级", rec_cn)
            col3.metric("安全评估", result["safety"]["overall_safety"])

            st.markdown("---")
            col1, col2 = st.columns([1, 1])
            with col1:
                st.subheader("功能类别雷达图")
                fig = make_radar_chart(result["category_scores"])
                st.plotly_chart(fig, use_container_width=True)
            with col2:
                st.subheader("类别评分详情")
                cat_df = pd.DataFrame([
                    {"类别": k, "评分": f"{v:.1f}", "状态": "OK" if v >= 50 else "LOW"}
                    for k, v in sorted(result["category_scores"].items(), key=lambda x: -x[1])
                ])
                st.dataframe(cat_df, use_container_width=True, hide_index=True)

            st.markdown("---")
            st.subheader("安全性评估")
            safety = result["safety"]
            col1, col2, col3 = st.columns(3)
            col1.metric("抗生素耐药风险", safety["antibiotic_resistance_risk"])
            col2.metric("毒力因子风险", safety["virulence_risk"])
            col3.metric("综合安全评级", safety["overall_safety"])

            if safety["antibiotic_resistance_genes"]:
                st.warning(f"检测到耐药基因: {', '.join(safety['antibiotic_resistance_genes'].keys())}")
            if safety["virulence_genes"]:
                st.warning(f"检测到毒力基因: {', '.join(safety['virulence_genes'].keys())}")

            st.markdown("---")
            st.subheader("基因级预测详情")
            gene_rows = []
            for gene_key, pred in result["gene_predictions"].items():
                cat, gene = gene_key.split("__", 1)
                gene_rows.append({
                    "类别": cat, "基因": gene,
                    "预测概率": f"{pred['probability']:.3f}",
                    "预测结果": "存在" if pred["binary"] == 1 else "缺失"
                })
            gene_df = pd.DataFrame(gene_rows)
            st.dataframe(gene_df, use_container_width=True, hide_index=True)

            result_json = json.dumps(result, indent=2, ensure_ascii=False)
            st.download_button(
                "下载预测结果 (JSON)",
                data=result_json,
                file_name="prediction_result.json",
                mime="application/json"
            )
    else:
        st.info("请上传基因组FASTA文件开始分析")

# ── Page 3: 批量筛选 ─────────────────────────────────────────────────────────

elif page == "批量筛选":
    st.title("批量筛选")
    st.markdown("上传多个基因组文件，批量预测并排名")

    if not model_ok:
        st.warning("模型文件未找到，请先训练模型")

    fasta_files = []
    uploaded = st.file_uploader(
        "上传多个FASTA文件",
        type=["fna", "fa", "fasta"],
        accept_multiple_files=True
    )
    if uploaded:
        fasta_files = uploaded
        st.info(f"已上传 {len(fasta_files)} 个文件")

    if fasta_files and st.button("开始批量预测", type="primary", disabled=not model_ok):
        progress_bar = st.progress(0)
        status_text = st.empty()
        results_list = []

        for i, f in enumerate(fasta_files):
            status_text.text(f"正在处理: {f.name} ({i+1}/{len(fasta_files)})")
            fasta_bytes = f.read()
            result, error = run_prediction(fasta_bytes)
            if result:
                row = {
                    "菌株名称": f.name,
                    "综合评分": result["overall_score"],
                    "推荐等级": result["recommendation"],
                    "安全评级": result["safety"]["overall_safety"],
                }
                row.update({k: round(v, 1) for k, v in result["category_scores"].items()})
                results_list.append(row)
            else:
                results_list.append({"菌株名称": f.name, "综合评分": None, "推荐等级": "Error", "error": error})
            progress_bar.progress((i + 1) / len(fasta_files))

        status_text.text("批量预测完成！")
        results_df = pd.DataFrame(results_list).sort_values("综合评分", ascending=False)

        st.subheader(f"批量预测结果 ({len(results_df)} 株)")
        valid = results_df[results_df["综合评分"].notna()]
        col1, col2, col3, col4 = st.columns(4)
        col1.metric("总菌株数", len(results_df))
        col2.metric("平均评分", f"{valid['综合评分'].mean():.1f}" if len(valid) > 0 else "N/A")
        col3.metric("优秀菌株", len(valid[valid["推荐等级"] == "Excellent"]))
        col4.metric("安全菌株", len(valid[valid["安全评级"] == "SAFE"]))

        if len(valid) > 0:
            fig = px.histogram(valid, x="综合评分", nbins=20,
                               title="综合评分分布", color_discrete_sequence=["steelblue"])
            st.plotly_chart(fig, use_container_width=True)

        st.dataframe(results_df, use_container_width=True, hide_index=True)

        csv_data = results_df.to_csv(index=False, encoding="utf-8-sig")
        st.download_button(
            "下载结果CSV",
            data=csv_data,
            file_name="batch_screening_results.csv",
            mime="text/csv"
        )
    elif not fasta_files:
        st.info("请上传FASTA文件开始批量筛选")

# ── Page 4: 模型训练 ─────────────────────────────────────────────────────────

elif page == "模型训练":
    st.title("模型训练 / 用户数据")
    st.markdown("上传您的实验数据，训练个性化第二层预测模型")

    st.subheader("数据格式要求")
    st.markdown("""
上传CSV文件，格式如下：
- 第一列：基因组ID（与FASTA文件名对应，不含扩展名）
- 其余列：实验测量值（如pH耐受性、胆汁耐受性等）
- 至少需要 **30株** 菌株数据
    """)

    example_df = pd.DataFrame({
        "genome_id": ["strain_001", "strain_002", "strain_003"],
        "acid_tolerance_pH3": [0.85, 0.62, 0.91],
        "bile_tolerance_0.3%": [0.78, 0.45, 0.83],
        "adhesion_rate": [0.65, 0.72, 0.58],
    })
    st.dataframe(example_df, use_container_width=True, hide_index=True)

    st.markdown("---")
    pheno_file = st.file_uploader("上传表型数据CSV", type=["csv"])

    if pheno_file:
        pheno_df = pd.read_csv(pheno_file, index_col=0)
        st.success(f"已加载数据: {pheno_df.shape[0]} 株菌, {pheno_df.shape[1]} 个表型")
        st.dataframe(pheno_df.head(10), use_container_width=True)

        st.subheader("数据验证")
        col1, col2, col3 = st.columns(3)
        col1.metric("菌株数量", pheno_df.shape[0],
                    "满足要求" if pheno_df.shape[0] >= 30 else "不足30株")
        col2.metric("表型指标数", pheno_df.shape[1])
        col3.metric("缺失值比例", f"{pheno_df.isna().mean().mean()*100:.1f}%")

        if pheno_df.shape[0] < 30:
            st.error(f"数据不足：需要至少30株菌，当前只有 {pheno_df.shape[0]} 株")
        else:
            st.success("数据验证通过，可以开始训练")

        genome_dir = st.text_input(
            "基因组FASTA文件目录",
            value="data/lab_fasta",
            help="包含基因组FASTA文件的目录路径"
        )

        if st.button("开始第二层训练", type="primary"):
            if not os.path.exists(genome_dir):
                st.error(f"目录不存在: {genome_dir}")
            else:
                with st.spinner("正在训练第二层模型..."):
                    try:
                        import sys
                        sys.path.insert(0, ".")
                        from src.ml.trainer import retrain_with_user_data

                        with tempfile.NamedTemporaryFile(suffix=".csv", delete=False) as tmp:
                            pheno_df.to_csv(tmp.name)
                            tmp_path = tmp.name

                        result = retrain_with_user_data(
                            tmp_path, genome_dir,
                            output_dir="models/user_trained",
                            verbose=False
                        )
                        os.unlink(tmp_path)

                        st.success(f"训练完成！训练了 {len(result['phenotype_cols'])} 个表型模型")
                        st.dataframe(result["results_df"], use_container_width=True)
                    except Exception as e:
                        st.error(f"训练失败: {str(e)}")
    else:
        st.info("请上传表型数据CSV文件")

    st.markdown("---")
    st.subheader("当前模型状态")
    if model_ok:
        try:
            cv_results = pd.read_csv(
                os.path.join(DATA_DIR, "gene_level_cv_results.csv"), index_col=0
            )
            cv_results["category"] = cv_results.index.str.split("__").str[0]
            st.metric("已训练基因模型数", len(cv_results))
            st.metric("平均AUC", f"{cv_results['auc_mean'].mean():.3f}")

            fig = px.box(cv_results, x="category", y="auc_mean",
                         title="各类别AUC分布",
                         labels={"auc_mean": "AUC-ROC", "category": "功能类别"})
            fig.update_xaxes(tickangle=45)
            st.plotly_chart(fig, use_container_width=True)
        except Exception:
            st.info("模型评估数据暂不可用")
    else:
        st.warning("模型尚未训练")

# ── Page 5: 参考数据库 ───────────────────────────────────────────────────────

elif page == "参考数据库":
    st.title("参考数据库")
    st.markdown("浏览260株LAB参考菌株的功能特征数据库")

    ref_data = load_reference_data()

    if ref_data is None:
        st.error("无法加载参考数据库")
    else:
        col1, col2 = st.columns([1, 3])
        with col1:
            genera = ["全部"] + sorted(ref_data["genus"].unique().tolist())
            selected_genus = st.selectbox("按属筛选", genera)

        filtered = ref_data if selected_genus == "全部" else ref_data[ref_data["genus"] == selected_genus]

        col1, col2, col3 = st.columns(3)
        col1.metric("显示菌株数", len(filtered))
        col2.metric("属数量", filtered["genus"].nunique())
        col3.metric("物种数量", filtered["species"].nunique() if "species" in filtered.columns else "N/A")

        st.subheader("属级功能特征热图")
        cat_cols = [c for c in filtered.columns if c in [
            "bile_tolerance", "adhesion", "bacteriocin", "safety_antibiotic",
            "safety_virulence", "oxidative_stress", "lactose_metabolism", "cholesterol_reduction"
        ]]
        if cat_cols:
            genus_profile = filtered.groupby("genus")[cat_cols].mean()
            fig = px.imshow(
                genus_profile,
                color_continuous_scale="YlOrRd",
                title="各属功能基因类别存在比例",
                labels={"color": "比例"},
                aspect="auto",
                zmin=0, zmax=1,
            )
            fig.update_xaxes(tickangle=45)
            st.plotly_chart(fig, use_container_width=True)

        st.subheader("菌株详细数据")
        display_cols = (["genus", "species", "strain"] + cat_cols
                        if "strain" in filtered.columns
                        else ["genus", "species"] + cat_cols)
        display_cols = [c for c in display_cols if c in filtered.columns]
        st.dataframe(filtered[display_cols], use_container_width=True)

        csv_data = filtered.to_csv(encoding="utf-8-sig")
        st.download_button(
            "下载参考数据库CSV",
            data=csv_data,
            file_name=f"reference_db_{selected_genus.replace(' ', '_')}.csv",
            mime="text/csv"
        )


if __name__ == "__main__":
    pass
