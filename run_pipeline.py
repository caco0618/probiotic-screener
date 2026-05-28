#!/usr/bin/env python3
"""
LAB益生菌智能筛选系统 v3.0 - 命令行界面
"""
import argparse
import sys
import os
import json
import glob
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

MODEL_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "models/v2")
DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "training_data")


def cmd_predict(args):
    """预测单个基因组的功能特征"""
    if not os.path.exists(args.fasta):
        print(f"错误: FASTA文件不存在: {args.fasta}", file=sys.stderr)
        sys.exit(1)

    print(f"正在预测: {args.fasta}")
    if args.faa:
        print(f"蛋白质文件: {args.faa}")

    try:
        from src.ml.predictor import predict
        result = predict(args.fasta, faa_path=args.faa, model_dir=MODEL_DIR)
    except Exception as e:
        print(f"预测失败: {e}", file=sys.stderr)
        sys.exit(1)

    print(f"\n=== 预测结果 ===")
    print(f"模式: {result['mode']}")
    print(f"综合评分: {result['overall_score']}/100")
    print(f"推荐等级: {result['recommendation']}")
    print(f"安全评级: {result['safety']['overall_safety']}")
    print(f"\n类别评分:")
    for cat, score in sorted(result['category_scores'].items(), key=lambda x: -x[1]):
        print(f"  {cat}: {score:.1f}")

    if result['safety']['antibiotic_resistance_genes']:
        print(f"\n[!] 检测到耐药基因: {list(result['safety']['antibiotic_resistance_genes'].keys())}")
    if result['safety']['virulence_genes']:
        print(f"[!] 检测到毒力基因: {list(result['safety']['virulence_genes'].keys())}")

    output_path = args.output
    fmt = args.format

    if fmt == 'json':
        with open(output_path, 'w', encoding='utf-8') as f:
            json.dump(result, f, indent=2, ensure_ascii=False)
    elif fmt == 'txt':
        with open(output_path, 'w', encoding='utf-8') as f:
            f.write(f"LAB益生菌智能筛选系统 v3.0 预测报告\n")
            f.write(f"{'='*50}\n")
            f.write(f"基因组: {args.fasta}\n")
            f.write(f"综合评分: {result['overall_score']}/100\n")
            f.write(f"推荐等级: {result['recommendation']}\n")
            f.write(f"安全评级: {result['safety']['overall_safety']}\n\n")
            f.write(f"类别评分:\n")
            for cat, score in sorted(result['category_scores'].items(), key=lambda x: -x[1]):
                f.write(f"  {cat}: {score:.1f}\n")
            f.write(f"\n基因预测 (前20个):\n")
            for gene, pred in list(result['gene_predictions'].items())[:20]:
                status = "存在" if pred['binary'] == 1 else "缺失"
                f.write(f"  {gene}: {status} (概率={pred['probability']:.3f})\n")
    else:
        rows = []
        for gene, pred in result['gene_predictions'].items():
            cat, gene_name = gene.split('__', 1)
            rows.append({
                'genome': os.path.basename(args.fasta),
                'category': cat,
                'gene': gene_name,
                'probability': pred['probability'],
                'binary': pred['binary'],
            })
        df = pd.DataFrame(rows)
        df.to_csv(output_path, index=False, encoding='utf-8-sig')

    print(f"\n结果已保存至: {output_path}")


def cmd_batch(args):
    """批量预测多个基因组"""
    if not os.path.exists(args.input_dir):
        print(f"错误: 目录不存在: {args.input_dir}", file=sys.stderr)
        sys.exit(1)

    fasta_files = []
    for ext in ['*.fna', '*.fa', '*.fasta', '*.fna.gz']:
        fasta_files.extend(glob.glob(os.path.join(args.input_dir, ext)))
    fasta_files = sorted(fasta_files)

    if not fasta_files:
        print(f"错误: 在 {args.input_dir} 中未找到FASTA文件", file=sys.stderr)
        sys.exit(1)

    print(f"找到 {len(fasta_files)} 个FASTA文件")

    try:
        from src.ml.predictor import predict_batch
    except Exception as e:
        print(f"加载预测模块失败: {e}", file=sys.stderr)
        sys.exit(1)

    faa_paths = None
    if args.faa_dir and os.path.exists(args.faa_dir):
        faa_paths = []
        for fasta in fasta_files:
            base = os.path.splitext(os.path.basename(fasta))[0]
            faa = os.path.join(args.faa_dir, f"{base}.faa")
            faa_paths.append(faa if os.path.exists(faa) else None)

    results_df = predict_batch(fasta_files, faa_paths=faa_paths, model_dir=MODEL_DIR)
    results_df.to_csv(args.output, index=False, encoding='utf-8-sig')

    print(f"\n=== 批量预测完成 ===")
    print(f"处理菌株数: {len(results_df)}")
    if 'overall_score' in results_df.columns:
        valid = results_df[results_df['overall_score'].notna()]
        print(f"平均综合评分: {valid['overall_score'].mean():.1f}")
    if 'recommendation' in results_df.columns:
        print(f"推荐等级分布:")
        for tier, count in results_df['recommendation'].value_counts().items():
            print(f"  {tier}: {count}")
    print(f"结果已保存至: {args.output}")


def cmd_train(args):
    """使用用户数据训练第二层模型"""
    if not os.path.exists(args.phenotype_data):
        print(f"错误: 表型数据文件不存在: {args.phenotype_data}", file=sys.stderr)
        sys.exit(1)
    if not os.path.exists(args.genome_dir):
        print(f"错误: 基因组目录不存在: {args.genome_dir}", file=sys.stderr)
        sys.exit(1)

    print(f"表型数据: {args.phenotype_data}")
    print(f"基因组目录: {args.genome_dir}")
    print(f"输出目录: {args.output_dir}")

    try:
        from src.ml.trainer import retrain_with_user_data
        result = retrain_with_user_data(
            args.phenotype_data,
            args.genome_dir,
            args.output_dir,
            base_model_dir=MODEL_DIR,
            verbose=True,
        )
        print(f"\n=== 训练完成 ===")
        print(f"训练菌株数: {result['n_strains']}")
        print(f"表型模型数: {len(result['phenotype_cols'])}")
        print(f"模型已保存至: {args.output_dir}")
    except Exception as e:
        print(f"训练失败: {e}", file=sys.stderr)
        sys.exit(1)


def cmd_evaluate(args):
    """评估模型性能"""
    import pickle

    model_dir = args.model_dir
    if not os.path.exists(model_dir):
        print(f"错误: 模型目录不存在: {model_dir}", file=sys.stderr)
        sys.exit(1)

    print(f"模型目录: {model_dir}")

    try:
        with open(os.path.join(model_dir, "xgb_models.pkl"), "rb") as f:
            models = pickle.load(f)
        print(f"已加载 {len(models)} 个模型")
    except Exception as e:
        print(f"加载模型失败: {e}", file=sys.stderr)
        sys.exit(1)

    cv_results_path = os.path.join(DATA_DIR, "gene_level_cv_results.csv")
    if os.path.exists(cv_results_path):
        cv_df = pd.read_csv(cv_results_path, index_col=0)
        cv_df['category'] = cv_df.index.str.split('__').str[0]

        print(f"\n=== 模型评估报告 ===")
        print(f"总模型数: {len(cv_df)}")
        print(f"平均AUC: {cv_df['auc_mean'].mean():.3f} ± {cv_df['auc_mean'].std():.3f}")
        print(f"平均F1: {cv_df['f1_mean'].mean():.3f} ± {cv_df['f1_mean'].std():.3f}")
        print(f"AUC≥0.7的模型数: {(cv_df['auc_mean'] >= 0.7).sum()}")
        print(f"AUC≥0.8的模型数: {(cv_df['auc_mean'] >= 0.8).sum()}")

        print(f"\n各类别平均AUC:")
        cat_auc = cv_df.groupby('category')['auc_mean'].mean().sort_values(ascending=False)
        for cat, auc_val in cat_auc.items():
            print(f"  {cat}: {auc_val:.3f}")

        os.makedirs(args.output_dir, exist_ok=True)
        cv_df.to_csv(os.path.join(args.output_dir, "evaluation_results.csv"))
        print(f"\n评估结果已保存至: {args.output_dir}")
    else:
        print("未找到交叉验证结果文件")

    if args.test_data and os.path.exists(args.test_data):
        print(f"\n在测试数据上评估: {args.test_data}")
        try:
            test_df = pd.read_csv(args.test_data, index_col=0)
            print(f"测试数据: {test_df.shape}")
        except Exception as e:
            print(f"测试数据评估失败: {e}")


def main():
    parser = argparse.ArgumentParser(
        description='LAB益生菌智能筛选系统 v3.0',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
示例:
  # 单株预测
  python run_pipeline.py predict --fasta genome.fna --output result.csv

  # 全功能模式（含蛋白质注释）
  python run_pipeline.py predict --fasta genome.fna --faa proteins.faa --format json

  # 批量预测
  python run_pipeline.py batch --input_dir genomes/ --output batch_results.csv

  # 第二层训练
  python run_pipeline.py train --phenotype_data my_data.csv --genome_dir genomes/

  # 模型评估
  python run_pipeline.py evaluate --model_dir models/v2/
        """
    )
    subparsers = parser.add_subparsers(dest='command')

    pred_parser = subparsers.add_parser('predict', help='预测单个基因组')
    pred_parser.add_argument('--fasta', required=True, help='基因组FASTA文件路径')
    pred_parser.add_argument('--faa', help='蛋白质序列文件路径（可选）')
    pred_parser.add_argument('--output', default='prediction_result.csv', help='输出文件路径')
    pred_parser.add_argument('--format', choices=['csv', 'json', 'txt'], default='csv',
                             help='输出格式 (默认: csv)')

    batch_parser = subparsers.add_parser('batch', help='批量预测')
    batch_parser.add_argument('--input_dir', required=True, help='包含FASTA文件的目录')
    batch_parser.add_argument('--output', default='batch_results.csv', help='输出CSV文件路径')
    batch_parser.add_argument('--faa_dir', help='蛋白质序列文件目录（可选）')

    train_parser = subparsers.add_parser('train', help='训练第二层模型')
    train_parser.add_argument('--phenotype_data', required=True, help='用户表型数据CSV')
    train_parser.add_argument('--genome_dir', required=True, help='基因组FASTA目录')
    train_parser.add_argument('--output_dir', default='models/user_trained/',
                              help='模型输出目录')

    eval_parser = subparsers.add_parser('evaluate', help='评估模型')
    eval_parser.add_argument('--model_dir', default='models/v2/', help='模型目录')
    eval_parser.add_argument('--test_data', help='测试数据CSV（可选）')
    eval_parser.add_argument('--output_dir', default='output/evaluation/',
                             help='评估结果输出目录')

    args = parser.parse_args()

    if args.command == 'predict':
        cmd_predict(args)
    elif args.command == 'batch':
        cmd_batch(args)
    elif args.command == 'train':
        cmd_train(args)
    elif args.command == 'evaluate':
        cmd_evaluate(args)
    else:
        parser.print_help()


if __name__ == '__main__':
    main()
