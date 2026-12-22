import pickle
from pathlib import Path

import pandas as pd
import pysam
import pytest
from intervaltree import IntervalTree

from gordian_scoring.annotations.alphamissense_annotator import annotate_with_alphamissense
from gordian_scoring.annotations.cadd_annotator import annotate_with_cadd
from gordian_scoring.annotations.gnomad_annotator import annotate_with_gnomad
from gordian_scoring.annotations.lcr_annotator import annotate_snp_in_lcr, load_lcr_tree
from gordian_scoring.cli.gordian_annotate import _normalize_chromosomes
from gordian_scoring.resources.installer import compute_checksum


def _make_alphamissense_fixture(tmp_path, chrom):
    path = tmp_path / f"AlphaMissense_{chrom}.tsv"
    path.write_text(
        f"{chrom}\t100\tA\tG\tGENE1\tTX1\tP1\tp.X\t0.91\tlikely_pathogenic\n",
        encoding="utf-8",
    )
    gz_path = pysam.tabix_index(
        str(path),
        seq_col=0,
        start_col=1,
        end_col=1,
        meta_char="#",
        force=True,
    )
    return Path(gz_path)


def _make_cadd_fixture(tmp_path, chrom):
    path = tmp_path / f"CADD_{chrom}.tsv"
    path.write_text(
        f"{chrom}\t100\tA\tG\t0.5\t25.0\n",
        encoding="utf-8",
    )
    gz_path = pysam.tabix_index(
        str(path),
        seq_col=0,
        start_col=1,
        end_col=1,
        meta_char="#",
        force=True,
    )
    return Path(gz_path)


def test_chromosome_normalization_for_annotation_keeps_row_count():
    df = pd.DataFrame(
        {
            "Chromosome": ["1", "chr2", "X", "Y", "chrM"],
            "Start_Position": [1, 2, 3, 4, 5],
        }
    )

    out = _normalize_chromosomes(df, "Chromosome")

    assert len(out) == len(df)
    assert out["Chromosome"].tolist() == ["chr1", "chr2", "chrX", "chrY", "chrM"]


def test_lcr_annotation_handles_hits_missing_chromosomes_and_bad_positions():
    df = pd.DataFrame(
        {
            "Chromosome": ["chr1", "chr1", "chr2", "chr1"],
            "Start_Position": [15, 30, 15, "bad"],
        }
    )
    lcr_tree = {"chr1": IntervalTree.from_tuples([(10, 20)])}

    out = annotate_snp_in_lcr(df, lcr_tree, "Chromosome", "Start_Position")

    assert out["SNP_in_LCR"].tolist() == [True, False, False, False]


def test_lcr_checksum_is_verified_before_loading_pickle(tmp_path):
    path = tmp_path / "lcr.pkl"
    path.write_bytes(pickle.dumps({"chr1": IntervalTree()}))
    checksum = compute_checksum(path, "sha256")

    assert "chr1" in load_lcr_tree(path, checksum, "sha256")
    with pytest.raises(ValueError, match="checksum mismatch"):
        load_lcr_tree(path, "0" * 64, "sha256")


def test_alphamissense_annotation_accepts_input_chr_when_resource_has_no_chr(tmp_path):
    am_path = _make_alphamissense_fixture(tmp_path, "1")
    df = pd.DataFrame(
        {
            "Chromosome": ["chr1"],
            "Start_Position": [100],
            "Reference_Allele": ["A"],
            "Allele": ["G"],
        }
    )

    out = annotate_with_alphamissense(
        df,
        am_path,
        "Chromosome",
        "Start_Position",
        "Reference_Allele",
        "Allele",
        threads=1,
    )

    assert out.loc[0, "AlphaMissense_score"] == 0.91
    assert out.loc[0, "AlphaMissense_class"] == "likely_pathogenic"


def test_alphamissense_annotation_accepts_input_no_chr_when_resource_has_chr(tmp_path):
    am_path = _make_alphamissense_fixture(tmp_path, "chr1")
    df = pd.DataFrame(
        {
            "Chromosome": ["1"],
            "Start_Position": [100],
            "Reference_Allele": ["A"],
            "Allele": ["G"],
        }
    )

    out = annotate_with_alphamissense(
        df,
        am_path,
        "Chromosome",
        "Start_Position",
        "Reference_Allele",
        "Allele",
        threads=1,
    )

    assert out.loc[0, "AlphaMissense_score"] == 0.91
    assert out.loc[0, "AlphaMissense_class"] == "likely_pathogenic"


def test_cadd_annotation_accepts_input_chr_when_resource_has_no_chr(tmp_path):
    cadd_path = _make_cadd_fixture(tmp_path, "1")
    df = pd.DataFrame(
        {
            "Chromosome": ["chr1"],
            "Start_Position": [100],
            "Reference_Allele": ["A"],
            "Allele": ["G"],
        }
    )

    out = annotate_with_cadd(
        df,
        cadd_path,
        "Chromosome",
        "Start_Position",
        "Reference_Allele",
        "Allele",
        threads=1,
    )

    assert out.loc[0, "CADD"] == "25.0"
    assert out.loc[0, "CADD_raw"] == "0.5"


def test_cadd_annotation_accepts_input_no_chr_when_resource_has_chr(tmp_path):
    cadd_path = _make_cadd_fixture(tmp_path, "chr1")
    df = pd.DataFrame(
        {
            "Chromosome": ["1"],
            "Start_Position": [100],
            "Reference_Allele": ["A"],
            "Allele": ["G"],
        }
    )

    out = annotate_with_cadd(
        df,
        cadd_path,
        "Chromosome",
        "Start_Position",
        "Reference_Allele",
        "Allele",
        threads=1,
    )

    assert out.loc[0, "CADD"] == "25.0"
    assert out.loc[0, "CADD_raw"] == "0.5"


def test_gnomad_annotation_reads_expanded_af_columns(tmp_path):
    gnomad_dir = tmp_path / "gnomad"
    gnomad_dir.mkdir()
    path = gnomad_dir / "gnomad.exomes.v4.1.sites.chr1.tsv"
    path.write_text(
        (
            "chr1\t100\trs1\tA\tG\t0.01\t0.03\t.\t.\t.\t0.05\t.\t0.07\t.\t.\t0.09\n"
            "chr1\t200\trs2\tC\tT\t0.02\t0.04\t.\t.\t.\t0.06\t.\t0.08\t.\t.\t0.10\n"
        ),
        encoding="utf-8",
    )
    df = pd.DataFrame(
        {
            "Chromosome": ["chr1", "chr1"],
            "Start_Position": [100, 200],
            "Reference_Allele": ["A", "T"],
            "Allele": ["G", "C"],
        }
    )

    out = annotate_with_gnomad(
        df,
        gnomad_dir,
        "Chromosome",
        "Start_Position",
        "Reference_Allele",
        "Allele",
        populations=["AF_nfe", "AF_fin", "AF_afr", "AF_grpmax"],
        threads=1,
        read_chunksize=1,
    )

    assert out.loc[0, "AF_nfe"] == 0.07
    assert out.loc[0, "AF_fin"] == 0.05
    assert out.loc[0, "AF_afr"] == 0.03
    assert out.loc[0, "AF_grpmax"] == 0.09
    assert out.loc[1, "AF_nfe"] == 0.08
    assert list(out.columns[-4:]) == ["AF_nfe", "AF_fin", "AF_afr", "AF_grpmax"]
