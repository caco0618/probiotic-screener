"""
evaluator.py — Model evaluation, SHAP interpretation, and performance reporting.
"""
import logging
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from typing import Optional, List
from sklearn.metrics import roc_curve, auc

logger = logging.getLogger(__name__)

MODEL_COLORS = {
    "xgboost": "#0279EE",
    "cnn": "#75A025",
    "multitask": "#FF9400",
    "stacking": "#E9ED4C",
    "random_forest": "#FD9BED",
}


class ModelEvaluator:
    """Comprehensive evaluation and visualization for trained probiotic ML models."""

    def __init__(self, output_dir: str = "output/ml_evaluation"):
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)

    def plot_cv_comparison(
        self,
        cv_results: dict,
        save_path: Optional[Path] = None,
    ) -> plt.Figure:
        """Bar chart comparing CV metrics across all models."""
        models = list(cv_results.keys())
        metrics = ["auc", "f1", "accuracy"]
        metric_labels = {"auc": "AUC-ROC", "f1": "F1 Score", "accuracy": "Accuracy"}

        fig, axes = plt.subplots(1, 3, figsize=(14, 5))
        fig.suptitle("Model Performance Comparison (5-fold CV)", fontsize=14, fontweight="bold")

        for ax, metric in zip(axes, metrics):
            means = []
            stds = []
            colors = []
            for model in models:
                res = cv_results[model]
                if metric in res:
                    means.append(res[metric]["mean"])
                    stds.append(res[metric]["std"])
                else:
                    means.append(0)
                    stds.append(0)
                colors.append(MODEL_COLORS.get(model, "#888888"))

            bars = ax.bar(models, means, yerr=stds, capsize=5,
                          color=colors, alpha=0.85, edgecolor="black", linewidth=0.8)
            ax.set_title(metric_labels[metric], fontsize=12)
            ax.set_ylim(0, 1.1)
            ax.set_ylabel("Score")
            ax.tick_params(axis="x", rotation=30)
            ax.axhline(y=0.9, color="red", linestyle="--", alpha=0.4)

            for bar, mean, std in zip(bars, means, stds):
                ax.text(
                    bar.get_x() + bar.get_width() / 2,
                    bar.get_height() + std + 0.02,
                    f"{mean:.3f}",
                    ha="center", va="bottom", fontsize=9, fontweight="bold"
                )

        plt.tight_layout()
        save_path = save_path or self.output_dir / "model_comparison.png"
        plt.savefig(save_path, dpi=150, bbox_inches="tight")
        plt.savefig(str(save_path).replace(".png", ".svg"), bbox_inches="tight")
        plt.close()
        logger.info(f"Model comparison plot saved: {save_path}")
        return fig

    def plot_roc_curves(
        self,
        models_data: dict,
        X_test: np.ndarray,
        y_test: np.ndarray,
        save_path: Optional[Path] = None,
    ) -> plt.Figure:
        """Plot ROC curves for all models on test data."""
        fig, ax = plt.subplots(figsize=(8, 7))
        ax.plot([0, 1], [0, 1], "k--", alpha=0.5, label="Random (AUC=0.50)")

        for model_name, model_obj in models_data.items():
            try:
                if hasattr(model_obj, "predict_proba"):
                    prob = model_obj.predict_proba(X_test)[:, 1]
                elif hasattr(model_obj, "decision_function"):
                    prob = model_obj.decision_function(X_test)
                else:
                    continue

                fpr, tpr, _ = roc_curve(y_test, prob)
                roc_auc = auc(fpr, tpr)
                color = MODEL_COLORS.get(model_name, "#888888")
                ax.plot(fpr, tpr, color=color, lw=2,
                        label=f"{model_name.upper()} (AUC={roc_auc:.3f})")
            except Exception as e:
                logger.warning(f"ROC curve failed for {model_name}: {e}")

        ax.set_xlabel("False Positive Rate", fontsize=12)
        ax.set_ylabel("True Positive Rate", fontsize=12)
        ax.set_title("ROC Curves — Probiotic Classification", fontsize=13, fontweight="bold")
        ax.legend(loc="lower right", fontsize=10)
        ax.grid(True, alpha=0.3)

        save_path = save_path or self.output_dir / "roc_curves.png"
        plt.savefig(save_path, dpi=150, bbox_inches="tight")
        plt.savefig(str(save_path).replace(".png", ".svg"), bbox_inches="tight")
        plt.close()
        return fig

    def plot_shap_summary(
        self,
        xgb_model,
        X: np.ndarray,
        feature_names: List[str],
        top_n: int = 20,
        save_path: Optional[Path] = None,
    ) -> Optional[plt.Figure]:
        """SHAP summary plot for XGBoost model."""
        try:
            import shap
            explainer = shap.TreeExplainer(xgb_model)
            shap_values = explainer.shap_values(X)

            mean_abs_shap = np.abs(shap_values).mean(axis=0)
            top_indices = np.argsort(mean_abs_shap)[-top_n:][::-1]

            top_shap = shap_values[:, top_indices]
            top_X = X[:, top_indices]
            top_names = [feature_names[i] for i in top_indices]

            display_names = []
            for name in top_names:
                if name.startswith("kmer_"):
                    display_names.append(f"k-mer: {name[5:]}")
                else:
                    display_names.append(name.replace("_", " ").title())

            fig, ax = plt.subplots(figsize=(10, max(6, top_n * 0.35)))

            for i, (shap_col, feat_col, name) in enumerate(
                zip(top_shap.T, top_X.T, display_names)
            ):
                y_pos = top_n - 1 - i
                scatter = ax.scatter(
                    shap_col,
                    np.full_like(shap_col, y_pos) + np.random.normal(0, 0.1, len(shap_col)),
                    c=feat_col, cmap="RdBu_r", alpha=0.6, s=15,
                    vmin=np.percentile(feat_col, 5),
                    vmax=np.percentile(feat_col, 95),
                )

            ax.set_yticks(range(top_n))
            ax.set_yticklabels(display_names[::-1], fontsize=9)
            ax.axvline(x=0, color="black", linewidth=0.8, linestyle="--")
            ax.set_xlabel("SHAP Value (impact on probiotic prediction)", fontsize=11)
            ax.set_title(f"Top {top_n} Features — SHAP Summary (XGBoost)", fontsize=12, fontweight="bold")
            ax.grid(True, axis="x", alpha=0.3)

            cbar = plt.colorbar(scatter, ax=ax, shrink=0.6)
            cbar.set_label("Feature Value", fontsize=9)

            plt.tight_layout()
            save_path = save_path or self.output_dir / "shap_summary.png"
            plt.savefig(save_path, dpi=150, bbox_inches="tight")
            plt.savefig(str(save_path).replace(".png", ".svg"), bbox_inches="tight")
            plt.close()
            return fig

        except Exception as e:
            logger.error(f"SHAP plot failed: {e}")
            return None

    def plot_feature_importance(
        self,
        xgb_model,
        feature_names: List[str],
        top_n: int = 25,
        save_path: Optional[Path] = None,
    ) -> pd.DataFrame:
        """XGBoost feature importance (gain-based) bar chart."""
        importance = xgb_model.feature_importances_
        feat_df = pd.DataFrame({
            "feature": feature_names,
            "importance": importance,
        }).sort_values("importance", ascending=False).head(top_n)

        feat_df["category"] = feat_df["feature"].apply(
            lambda x: "k-mer" if x.startswith("kmer_") else "Functional Gene"
        )

        fig, ax = plt.subplots(figsize=(10, max(6, top_n * 0.35)))
        colors = feat_df["category"].map({"k-mer": "#0279EE", "Functional Gene": "#75A025"})

        ax.barh(
            range(len(feat_df)),
            feat_df["importance"].values,
            color=colors.values,
            alpha=0.85,
            edgecolor="black",
            linewidth=0.5,
        )

        display_names = []
        for name in feat_df["feature"]:
            if name.startswith("kmer_"):
                display_names.append(f"k-mer: {name[5:]}")
            else:
                display_names.append(name.replace("_", " ").title())

        ax.set_yticks(range(len(feat_df)))
        ax.set_yticklabels(display_names, fontsize=9)
        ax.set_xlabel("Feature Importance (Gain)", fontsize=11)
        ax.set_title(f"Top {top_n} Feature Importances — XGBoost", fontsize=12, fontweight="bold")

        from matplotlib.patches import Patch
        legend_elements = [
            Patch(facecolor="#0279EE", label="k-mer features"),
            Patch(facecolor="#75A025", label="Functional gene features"),
        ]
        ax.legend(handles=legend_elements, loc="lower right", fontsize=10)
        ax.grid(True, axis="x", alpha=0.3)

        plt.tight_layout()
        save_path = save_path or self.output_dir / "feature_importance.png"
        plt.savefig(save_path, dpi=150, bbox_inches="tight")
        plt.savefig(str(save_path).replace(".png", ".svg"), bbox_inches="tight")
        plt.close()

        feat_df.to_csv(str(save_path).replace(".png", ".csv"), index=False)
        return feat_df

    def generate_performance_report(
        self,
        cv_results: dict,
        save_path: Optional[Path] = None,
    ) -> str:
        """Generate markdown performance report."""
        lines = [
            "# ML Model Performance Report",
            "",
            "## Cross-Validation Results (5-fold Stratified CV)",
            "",
            "| Model | AUC-ROC | F1 Score | Accuracy |",
            "|-------|---------|----------|----------|",
        ]

        for model_name, cv_res in cv_results.items():
            auc_m = cv_res.get("auc", {}).get("mean", 0)
            auc_s = cv_res.get("auc", {}).get("std", 0)
            f1_m = cv_res.get("f1", {}).get("mean", 0)
            f1_s = cv_res.get("f1", {}).get("std", 0)
            acc_m = cv_res.get("accuracy", {}).get("mean", 0)
            acc_s = cv_res.get("accuracy", {}).get("std", 0)
            lines.append(
                f"| {model_name.upper():15s} | {auc_m:.4f}±{auc_s:.4f} | "
                f"{f1_m:.4f}±{f1_s:.4f} | {acc_m:.4f}±{acc_s:.4f} |"
            )

        report = "\n".join(lines)
        save_path = save_path or self.output_dir / "performance_report.md"
        with open(save_path, "w") as f:
            f.write(report)
        return report

    def run_full_evaluation(
        self,
        cv_results: dict,
        xgb_model=None,
        X: Optional[np.ndarray] = None,
        feature_names: Optional[List[str]] = None,
    ):
        """Run all evaluation plots and reports."""
        logger.info("Running full model evaluation...")
        self.plot_cv_comparison(cv_results)
        if xgb_model is not None and X is not None and feature_names is not None:
            self.plot_shap_summary(xgb_model, X, feature_names)
            self.plot_feature_importance(xgb_model, feature_names)
        report = self.generate_performance_report(cv_results)
        print(report)
        logger.info(f"All evaluation outputs saved to: {self.output_dir}")
