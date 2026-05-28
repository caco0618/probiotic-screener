"""
Comprehensive Test Suite for LAB Probiotic Screener v3.0

Run with: pytest tests/ -v
Run with coverage: pytest tests/ -v --cov=src --cov-report=term-missing
"""
import pytest
import os
import sys
import tempfile
import numpy as np
import pandas as pd
from pathlib import Path

# Add src to path
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))


# ============================================================================
# Test 1: Feature Engineering
# ============================================================================

class TestFeatureEngineering:
    """Test k-mer extraction and protein feature extraction."""
    
    def test_all_kmers_generation(self):
        """Test that all 4-mers are generated correctly."""
        from src.ml.feature_engineer import _all_kmers
        kmers = _all_kmers(4)
        assert len(kmers) == 256, f"Expected 256 4-mers, got {len(kmers)}"
        assert all(len(k) == 4 for k in kmers), "All k-mers should be length 4"
        assert 'AAAA' in kmers
        assert 'TTTT' in kmers
        assert 'ACGT' in kmers
    
    def test_kmer_feature_extraction(self):
        """Test k-mer frequency extraction from FASTA."""
        from src.ml.feature_engineer import extract_kmer_features
        
        # Create temporary FASTA file
        with tempfile.NamedTemporaryFile(mode='w', suffix='.fna', delete=False) as f:
            f.write(">test_contig\n")
            f.write("ATGCATGCATGCATGC\n")
            fasta_path = f.name
        
        try:
            features = extract_kmer_features(fasta_path, k=4)
            assert 'ATGC' in features
            assert 'gc_percent' in features
            assert 'genome_size_mb' in features
            assert 0 <= features['gc_percent'] <= 100
            assert features['genome_size_mb'] > 0
        finally:
            os.unlink(fasta_path)
    
    def test_protein_feature_extraction(self):
        """Test functional gene presence extraction from FAA."""
        from src.ml.feature_engineer import extract_protein_features
        
        # Create temporary FAA file
        with tempfile.NamedTemporaryFile(mode='w', suffix='.faa', delete=False) as f:
            f.write(">protein1 ATP synthase subunit alpha\n")
            f.write("MTKIAVDSLVPIGRGQRELIIGDRQTGKTAIAIDTIINQK\n")
            f.write(">protein2 60 kDa chaperonin GroEL\n")
            f.write("MAKDVKFGADARALMLQGVDLLLADAVAVTMGPKGRTVIIE\n")
            faa_path = f.name
        
        try:
            features = extract_protein_features(faa_path)
            assert 'acid_tolerance__atpA' in features
            assert 'acid_tolerance__groEL' in features
            assert features['acid_tolerance__atpA'] == 1
            assert features['acid_tolerance__groEL'] == 1
        finally:
            os.unlink(faa_path)


# ============================================================================
# Test 2: Functional Gene Database
# ============================================================================

class TestFunctionalGeneDB:
    """Test functional gene database structure."""
    
    def test_database_structure(self):
        """Test that functional gene database has expected structure."""
        from src.ml.feature_engineer import FUNCTIONAL_GENES
        assert len(FUNCTIONAL_GENES) == 12, "Expected 12 functional categories"
        assert 'acid_tolerance' in FUNCTIONAL_GENES
        assert 'bile_tolerance' in FUNCTIONAL_GENES
        assert 'adhesion' in FUNCTIONAL_GENES
        assert 'bacteriocin' in FUNCTIONAL_GENES
        assert 'eps_production' in FUNCTIONAL_GENES
        assert 'safety_antibiotic' in FUNCTIONAL_GENES
        assert 'safety_virulence' in FUNCTIONAL_GENES
    
    def test_gene_keywords(self):
        """Test that gene keywords are present."""
        from src.ml.feature_engineer import FUNCTIONAL_GENES
        assert 'bsh' in FUNCTIONAL_GENES['bile_tolerance']
        assert 'atpA' in FUNCTIONAL_GENES['acid_tolerance']
        assert 'mub' in FUNCTIONAL_GENES['adhesion']


# ============================================================================
# Test 3: Model Files
# ============================================================================

class TestModelFiles:
    """Test that trained model files are present."""
    
    def test_model_files_exist(self):
        """Test that all required model files exist."""
        model_dir = Path(__file__).parent.parent / 'models' / 'v2'
        required_files = [
            'xgb_models.pkl',
            'scaler.pkl',
            'feature_cols.pkl',
            'label_cols.pkl'
        ]
        for fname in required_files:
            fpath = model_dir / fname
            assert fpath.exists(), f"Missing model file: {fname}"
    
    def test_xgboost_models_directory(self):
        """Test that XGBoost models directory exists."""
        xgb_dir = Path(__file__).parent.parent / 'models' / 'v2' / 'xgboost'
        assert xgb_dir.exists(), "XGBoost models directory missing"
        pkl_files = list(xgb_dir.glob('*.pkl'))
        assert len(pkl_files) >= 10, f"Expected ≥10 XGBoost models, found {len(pkl_files)}"


# ============================================================================
# Test 4: Predictor
# ============================================================================

class TestPredictor:
    """Test prediction functionality."""
    
    @pytest.fixture
    def sample_fasta(self):
        """Create a sample FASTA file."""
        with tempfile.NamedTemporaryFile(mode='w', suffix='.fna', delete=False) as f:
            f.write(">contig1\n")
            f.write("ATGCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG\n")
            f.write("ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGA\n")
            f.flush()
            yield f.name
        os.unlink(f.name)
    
    def test_predict_output_structure(self, sample_fasta):
        """Test that predict() returns correct structure."""
        from src.ml.predictor import predict
        
        try:
            result = predict(sample_fasta, model_dir="models/v2")
            assert 'mode' in result
            assert 'gene_predictions' in result
            assert 'category_scores' in result
            assert 'safety' in result
            assert 'overall_score' in result
            assert 'recommendation' in result
            assert result['mode'] in ['kmer_only', 'full']
            assert 0 <= result['overall_score'] <= 100
        except FileNotFoundError:
            pytest.skip("Model files not found")


# ============================================================================
# Test 5: Validators
# ============================================================================

class TestValidators:
    """Test data validation functions."""
    
    def test_validate_columns(self):
        """Test column validation."""
        from src.validators import validate_columns
        
        df = pd.DataFrame({
            'strain_id': ['A', 'B'],
            'species': ['L. plantarum', 'L. rhamnosus']
        })
        
        # Should pass
        validate_columns(df, ['strain_id', 'species'], 'test')
        
        # Should fail
        with pytest.raises(ValueError):
            validate_columns(df, ['strain_id', 'missing_col'], 'test')
    
    def test_validate_unique_key(self):
        """Test unique key validation."""
        from src.validators import validate_unique_key
        
        # Unique keys - should pass
        df = pd.DataFrame({'strain_id': ['A', 'B', 'C']})
        validate_unique_key(df, 'strain_id', 'test')
        
        # Duplicate keys - should fail
        df_dup = pd.DataFrame({'strain_id': ['A', 'B', 'A']})
        with pytest.raises(ValueError):
            validate_unique_key(df_dup, 'strain_id', 'test')
    
    def test_validate_value_ranges(self):
        """Test value range validation (should warn, not error)."""
        from src.validators import validate_value_ranges
        
        df = pd.DataFrame({
            'strain_id': ['A', 'B'],
            'gc_content': [45.0, 150.0]  # 150 is out of range
        })
        
        # Should warn but not raise error
        validate_value_ranges(df, 'test')


# ============================================================================
# Test 6: IO Utils
# ============================================================================

class TestIOUtils:
    """Test file I/O utilities."""
    
    def test_read_csv(self):
        """Test CSV reading with encoding."""
        from src.io_utils import read_csv
        
        with tempfile.NamedTemporaryFile(mode='w', suffix='.csv', delete=False, encoding='utf-8') as f:
            f.write("strain_id,species\n")
            f.write("A,L. plantarum\n")
            csv_path = f.name
        
        try:
            df = read_csv(csv_path, encoding='utf-8')
            assert len(df) == 1
            assert 'strain_id' in df.columns
        finally:
            os.unlink(csv_path)
    
    def test_save_csv(self):
        """Test CSV saving with encoding."""
        from src.io_utils import save_csv
        
        df = pd.DataFrame({'strain_id': ['A', 'B'], 'species': ['L. plantarum', 'L. rhamnosus']})
        
        with tempfile.TemporaryDirectory() as tmpdir:
            csv_path = Path(tmpdir) / 'test.csv'
            save_csv(df, csv_path, encoding='utf-8')
            assert csv_path.exists()
            
            # Read back and verify
            df_read = pd.read_csv(csv_path)
            assert len(df_read) == 2


# ============================================================================
# Test 7: Scoring
# ============================================================================

class TestScoring:
    """Test scoring module."""
    
    def test_min_max_scale(self):
        """Test min-max scaling function."""
        from src.scoring import min_max_scale
        
        assert min_max_scale(50, 0, 100) == 50.0
        assert min_max_scale(0, 0, 100) == 0.0
        assert min_max_scale(100, 0, 100) == 100.0
        assert min_max_scale(-10, 0, 100) == 0.0  # Clipped
        assert min_max_scale(150, 0, 100) == 100.0  # Clipped
    
    def test_strain_scorer_initialization(self):
        """Test StrainScorer initialization."""
        from src.scoring import StrainScorer
        import yaml
        
        config_path = Path(__file__).parent.parent / 'scoring_config.yaml'
        if config_path.exists():
            with open(config_path) as f:
                config = yaml.safe_load(f)
            scorer = StrainScorer(config)
            assert scorer.config is not None
        else:
            pytest.skip("scoring_config.yaml not found")


# ============================================================================
# Test 8: Report Generation
# ============================================================================

class TestReport:
    """Test report generation."""
    
    def test_build_markdown_summary(self):
        """Test Markdown report generation."""
        from src.report import build_markdown_summary
        
        df = pd.DataFrame({
            'strain_id': ['A', 'B', 'C'],
            'species': ['L. plantarum', 'L. rhamnosus', 'L. casei'],
            'passed_hard_filter': [True, True, False],
            'total_score': [75.0, 68.0, 0.0],
            'genome_quality_score': [80.0, 75.0, 70.0],
            'gi_survival_score': [70.0, 65.0, 60.0],
            'adhesion_score': [75.0, 70.0, 65.0],
            'antagonism_score_dim': [80.0, 75.0, 70.0],
            'functional_score': [70.0, 65.0, 60.0],
            'industrial_score': [75.0, 70.0, 65.0],
            'hard_filter_fail_reason': ['', '', 'mobile_amr_gene_count超标']
        })
        
        report = build_markdown_summary(df, top_n=2)
        assert '# 乳酸菌筛选结果摘要' in report
        assert 'Top 2 候选菌株' in report
        assert '淘汰菌株原因' in report


# ============================================================================
# Test 9: Data Templates
# ============================================================================

class TestDataTemplates:
    """Test that data templates exist."""
    
    def test_templates_exist(self):
        """Test that all CSV templates exist."""
        templates_dir = Path(__file__).parent.parent / 'data' / 'templates'
        if not templates_dir.exists():
            pytest.skip("Templates directory not found")
        
        required_templates = [
            'strains_metadata_template.csv',
            'genome_features_template.csv',
            'safety_features_template.csv',
            'phenotype_features_template.csv',
            'phenotype_data_template.csv'
        ]
        
        for template in required_templates:
            template_path = templates_dir / template
            assert template_path.exists(), f"Missing template: {template}"


# ============================================================================
# Test 10: Examples
# ============================================================================

class TestExamples:
    """Test that example files exist."""
    
    def test_examples_exist(self):
        """Test that example CSV files exist."""
        examples_dir = Path(__file__).parent.parent / 'data' / 'examples'
        if not examples_dir.exists():
            pytest.skip("Examples directory not found")
        
        example_files = list(examples_dir.glob('*_EXAMPLE.csv'))
        assert len(example_files) >= 3, f"Expected ≥3 example files, found {len(example_files)}"


# ============================================================================
# Test 11: Configuration
# ============================================================================

class TestConfiguration:
    """Test configuration files."""
    
    def test_scoring_config_exists(self):
        """Test that scoring_config.yaml exists and is valid."""
        config_path = Path(__file__).parent.parent / 'scoring_config.yaml'
        assert config_path.exists(), "scoring_config.yaml not found"
        
        import yaml
        with open(config_path) as f:
            config = yaml.safe_load(f)
        
        assert 'hard_filters' in config
        assert 'weights' in config
        assert 'normalization' in config
        assert 'scoring_rules' in config
    
    def test_pyproject_toml_exists(self):
        """Test that pyproject.toml exists."""
        pyproject_path = Path(__file__).parent.parent / 'pyproject.toml'
        assert pyproject_path.exists(), "pyproject.toml not found"


# ============================================================================
# Test 12: Integration
# ============================================================================

class TestIntegration:
    """Integration tests for end-to-end workflows."""
    
    def test_full_prediction_workflow(self):
        """Test complete prediction workflow."""
        # Create sample FASTA
        with tempfile.NamedTemporaryFile(mode='w', suffix='.fna', delete=False) as f:
            f.write(">contig1\n")
            f.write("ATGCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG\n" * 100)
            fasta_path = f.name
        
        try:
            from src.ml.predictor import predict
            result = predict(fasta_path, model_dir="models/v2")
            
            # Verify output structure
            assert 'overall_score' in result
            assert 'category_scores' in result
            assert 'safety' in result
            assert len(result['category_scores']) == 12
            
        except FileNotFoundError:
            pytest.skip("Model files not found")
        finally:
            os.unlink(fasta_path)


# ============================================================================
# Run Tests
# ============================================================================

if __name__ == '__main__':
    pytest.main([__file__, '-v', '--cov=src', '--cov-report=term-missing'])
