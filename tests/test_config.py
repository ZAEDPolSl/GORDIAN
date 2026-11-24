import yaml
from gordian_scoring import __version__
from gordian_scoring.config.config_loader import Config
from gordian_scoring.config.logging_config import save_config_snapshot
from gordian_scoring.config.run_metadata import save_run_metadata


def test_user_config_overrides_defaults(tmp_path):
    config_path = tmp_path / "config.yaml"
    config_path.write_text(
        """
    required_columns:
      gene_name: "Ensembl_Gene_ID"
    additional_columns:
      alt_index: "ALT_Index"
    options:
      discrete_genotype: true
      use_lcr_gene_fraction: true
      use_entropy: false
      MAF_threshold: 0.01
    """,
        encoding="utf-8",
    )

    cfg = Config(config_path)

    assert cfg["gene_name"] == "Ensembl_Gene_ID"
    assert cfg["alt_index"] == "ALT_Index"
    assert cfg["discrete_genotype"] is True
    assert cfg["MAF_threshold"] == 0.01
    assert "use_lcr_gene_fraction" not in cfg.options
    assert "use_entropy" not in cfg.options
    assert "use_allele_frequency" not in cfg.options
    assert "use_allele_depth" not in cfg.options


def test_scoring_config_snapshot_contains_used_options(tmp_path):
    config_path = tmp_path / "config.yaml"
    config_path.write_text(
        """
    additional_columns:
      custom_af: "AF_HD"
      alt_index: "ALT_Index"
    options:
      discrete_genotype: true
      use_lcr_gene_fraction: true
      use_entropy: false
    """,
        encoding="utf-8",
    )
    cfg = Config(config_path)

    snapshot_path = save_config_snapshot(
        cfg, tmp_path / "logs", "gordian_scoring", "20260524_120000"
    )

    saved = yaml.safe_load(snapshot_path.read_text(encoding="utf-8"))
    assert saved["additional_columns"]["custom_af"] == "AF_HD"
    assert saved["additional_columns"]["alt_index"] == "ALT_Index"
    assert saved["options"]["discrete_genotype"] is True
    assert "use_lcr_gene_fraction" not in saved["options"]
    assert "use_entropy" not in saved["options"]


def test_run_metadata_contains_code_resources_and_environment(tmp_path):
    config_path = tmp_path / "config.yaml"
    config_path.write_text(
        """
    resources:
      cadd_file: "/resources/cadd.tsv.gz"
      gnomad_dir: "/resources/gnomad"
      lcr_tree_file: "/resources/lcr.pkl"
      ensembl_file: "/resources/ensembl.txt"
      alphamissense_file: "/resources/alphamissense.tsv.gz"
    """,
        encoding="utf-8",
    )
    cfg = Config(config_path)

    metadata_path = save_run_metadata(
        cfg, tmp_path / "logs", "gordian_scoring", "20260524_120000"
    )

    saved = yaml.safe_load(metadata_path.read_text(encoding="utf-8"))
    assert saved["code"]["package"] == "gordian-scoring"
    assert saved["code"]["version"] == __version__
    assert len(saved["code"]["source_sha256"]) == 64
    assert saved["resources"]["cadd"]["version"] == "v1.7"
    assert saved["resources"]["gnomad"]["version"] == "v4.1"
    assert saved["environment"]["python"]["version"]
    assert saved["environment"]["dependencies"]["pandas"]
