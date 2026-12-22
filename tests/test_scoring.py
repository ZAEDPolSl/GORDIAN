import pandas as pd
import pytest

from gordian_scoring.config.config_loader import Config
from gordian_scoring.data.loader import GordianDataLoader
from gordian_scoring.scoring.gordian_scorer import GordianGeneScorer
from gordian_scoring.scoring.utils import (
    detect_gene_id_format,
    filter_protein_coding,
    remove_pseudogenes,
)


def _ttn_ensembl_fixture():
    gene_length_norm = 0.7190960669063275
    return pd.DataFrame(
        [
            {
                "ensembl_gene_id": "ENSG00000155657",
                "hgnc_symbol": "TTN",
                "related_ensembl_gene_id": "ENSG00000155657",
                "related_hgnc_symbol": "TTN",
                "exons_length_log": 3.65 / gene_length_norm,
                "exon_lowest_entropy": 0.8491802260281764,
                "exon_lcr_frac": 0,
                "exons_length": 1000,
                "biotype": "protein_coding",
                "is_pseudogene": False,
            }
        ]
    )


def _example_ensembl_fixture():
    return pd.DataFrame(
        [
            {
                "ensembl_gene_id": "ENSG00000186092",
                "hgnc_symbol": "OR4F5",
                "related_ensembl_gene_id": "ENSG00000186092",
                "related_hgnc_symbol": "OR4F5",
                "exons_length_log": 3.417969642214737,
                "exon_lowest_entropy": 0.8869660615116653,
                "exon_lcr_frac": 0.1294881588999236,
                "exons_length": 2618,
                "biotype": "protein_coding",
                "is_pseudogene": False,
            },
            {
                "ensembl_gene_id": "ENSG00000187634",
                "hgnc_symbol": "SAMD11",
                "related_ensembl_gene_id": "ENSG00000187634",
                "related_hgnc_symbol": "SAMD11",
                "exons_length_log": 3.6203442997544935,
                "exon_lowest_entropy": 0.8077322933660721,
                "exon_lcr_frac": 0.0196548418024928,
                "exons_length": 4172,
                "biotype": "protein_coding",
                "is_pseudogene": False,
            },
            {
                "ensembl_gene_id": "ENSG00000187583",
                "hgnc_symbol": "PLEKHN1",
                "related_ensembl_gene_id": "ENSG00000187583",
                "related_hgnc_symbol": "PLEKHN1",
                "exons_length_log": 3.5379449592914867,
                "exon_lowest_entropy": 0.8536136526848646,
                "exon_lcr_frac": 0.0562155896841495,
                "exons_length": 3451,
                "biotype": "protein_coding",
                "is_pseudogene": False,
            },
            {
                "ensembl_gene_id": "ENSG00000187608",
                "hgnc_symbol": "ISG15",
                "related_ensembl_gene_id": "ENSG00000187608",
                "related_hgnc_symbol": "ISG15",
                "exons_length_log": 2.9380190974762104,
                "exon_lowest_entropy": 0.9431123253599836,
                "exon_lcr_frac": 0,
                "exons_length": 867,
                "biotype": "protein_coding",
                "is_pseudogene": False,
            },
        ]
    )


def test_repository_example_scoring_matches_current_expected_output(examples_dir):
    cfg = Config(examples_dir / "example_raw_config.yaml")
    loader = GordianDataLoader(cfg)
    raw = loader.load_input_file(
        examples_dir / "example_outputs" / "example_raw_data_annotated.txt"
    )
    prepared = loader.prepare(raw)
    gene_id_format = detect_gene_id_format(prepared, cfg["gene_name"])
    ensembl_genes = _example_ensembl_fixture()
    coding = ensembl_genes["hgnc_symbol"].tolist()
    filtered = remove_pseudogenes(prepared, cfg["gene_name"], [], cfg["remove_pseudogenes"])
    filtered = filter_protein_coding(filtered, cfg["gene_name"], coding, cfg["only_protein_coding"])

    scorer = GordianGeneScorer(cfg, ensembl_genes, filtered, gene_id_format=gene_id_format)
    _, _, scores_per_patient, _ = scorer.compute_scoring()
    expected_scores = pd.read_csv(
        examples_dir / "example_outputs" / "example_raw_data_annotated_gordian_scoring.txt",
        sep="\t",
        index_col=0,
    )

    pd.testing.assert_frame_equal(scores_per_patient, expected_scores, check_dtype=False)


def test_scoring_on_example_annotated_fixture_matches_expected_outputs(
    edge_cases_dir, expected_dir
):

    cfg = Config(edge_cases_dir / "config.yaml")
    loader = GordianDataLoader(cfg)
    raw = loader.load_input_file(edge_cases_dir / "annotated_data.txt")
    prepared = loader.prepare(raw)

    gene_id_format = detect_gene_id_format(prepared, cfg["gene_name"])
    ensembl_genes = _ttn_ensembl_fixture()
    filtered = remove_pseudogenes(prepared, cfg["gene_name"], [], cfg["remove_pseudogenes"])
    filtered = filter_protein_coding(
        filtered, cfg["gene_name"], ["TTN"], cfg["only_protein_coding"]
    )

    assert len(filtered) == 2

    scorer = GordianGeneScorer(cfg, ensembl_genes, filtered, gene_id_format=gene_id_format)
    snp_matrix, stats_per_gene, scores_per_patient, _ = scorer.compute_scoring()

    expected_scores = pd.read_csv(
        expected_dir / "gordian_scoring.txt",
        sep="\t",
        index_col=0,
    )
    expected_stats = pd.read_csv(
        expected_dir / "stats_per_gene.txt",
        sep="\t",
        index_col=0,
    )
    expected_snp_matrix = pd.read_csv(
        expected_dir / "snp_matrix.txt",
        sep="\t",
        index_col=0,
    )

    pd.testing.assert_frame_equal(scores_per_patient, expected_scores, check_dtype=False)
    pd.testing.assert_frame_equal(stats_per_gene, expected_stats, check_dtype=False)
    pd.testing.assert_frame_equal(
        snp_matrix, expected_snp_matrix, check_dtype=False, check_names=False
    )


def test_maf_threshold_filters_variants_during_prepare(edge_cases_dir):
    cfg = Config(edge_cases_dir / "config.yaml")
    cfg.options["MAF_threshold"] = 0.0001
    loader = GordianDataLoader(cfg)
    raw = loader.load_input_file(edge_cases_dir / "annotated_data.txt")

    prepared = loader.prepare(raw)

    assert 178531432 not in set(prepared["Start_Position"])
    assert 178528662 in set(prepared["Start_Position"])


def test_remove_pseudogene_and_protein_coding_filters():
    df = pd.DataFrame(
        {
            "Gene_name": ["CODING", "PSEUDO", "NONCODING"],
            "value": [1, 2, 3],
        }
    )

    without_pseudo = remove_pseudogenes(df, "Gene_name", ["PSEUDO"], True)
    coding_only = filter_protein_coding(without_pseudo, "Gene_name", ["CODING"], True)

    assert coding_only["Gene_name"].tolist() == ["CODING"]


def test_scoring_detects_duplicate_sample_snpid_before_pivot(edge_cases_dir):
    cfg = Config(edge_cases_dir / "config.yaml")
    ensembl_genes = _ttn_ensembl_fixture()
    snpdf = pd.DataFrame(
        {
            "Sample": ["S1", "S1"],
            "ID_umap": ["snpA_A", "snpA_A"],
            "snpID": ["snpA_AG_0", "snpA_AG_0"],
            "Status": [1.0, 1.0],
            "VEP.Effect": [2.0, 2.0],
            "Gene_name": ["TTN", "TTN"],
            "allele_freq": [0.001, 0.001],
            "CADD_weight": [1, 1],
            "AlphaMissense_weights": [0.34, 0.34],
            "SNP_in_LCR": [1, 1],
            "AD_Alt": [10, 10],
        }
    )

    scorer = GordianGeneScorer(cfg, ensembl_genes, snpdf, gene_id_format="hgnc_symbol")

    with pytest.raises(ValueError, match="duplicated Sample/snpID"):
        scorer.compute_scoring()


def test_gordian_score_cli_matches_expected_output(
    examples_dir,
    tmp_path,
    monkeypatch,
):
    import sys

    import yaml

    from gordian_scoring.cli.gordian_score import main

    # Prepare a temporary Ensembl resource
    ensembl_path = tmp_path / "ensembl.txt"

    ensembl_genes = _example_ensembl_fixture().drop(columns=["exons_length_log"])

    ensembl_genes.to_csv(
        ensembl_path,
        sep="\t",
        index=False,
    )

    # Prepare a configuration file with the local Ensembl resource
    config_path = tmp_path / "config.yaml"

    with open(
        examples_dir / "example_raw_config.yaml",
        encoding="utf-8",
    ) as f:
        config = yaml.safe_load(f)

    config["resources"]["ensembl_file"] = str(ensembl_path)

    with open(config_path, "w", encoding="utf-8") as f:
        yaml.safe_dump(config, f, sort_keys=False)

    # Define input and output paths
    input_path = examples_dir / "example_outputs" / "example_raw_data_annotated.txt"

    output_dir = tmp_path / "results"

    # Simulate the command-line arguments
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "gordian-score",
            "-i",
            str(input_path),
            "-c",
            str(config_path),
            "-o",
            str(output_dir),
        ],
    )

    # Run the complete scoring workflow
    main()

    # Verify the generated output
    output_path = output_dir / "example_raw_data_annotated_gordian_scoring.txt"

    assert output_path.is_file()

    actual_scores = pd.read_csv(
        output_path,
        sep="\t",
        index_col=0,
    )

    expected_scores = pd.read_csv(
        examples_dir / "example_outputs" / "example_raw_data_annotated_gordian_scoring.txt",
        sep="\t",
        index_col=0,
    )

    pd.testing.assert_frame_equal(
        actual_scores,
        expected_scores,
        check_dtype=False,
    )

    # Verify that run logs were generated
    assert (output_dir / "logs").is_dir()
    assert any(p.is_file() for p in (output_dir / "logs").iterdir())
