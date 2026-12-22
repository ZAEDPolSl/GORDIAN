import pandas as pd
import pytest

from gordian_scoring.config.config_loader import Config
from gordian_scoring.data import preprocessor as pr
from gordian_scoring.data.loader import GordianDataLoader


def test_allele_specific_depth_uses_alt_index_and_gt_fallback():
    df = pd.DataFrame(
        {
            "GT": ["1/2", "1/2", "1/6", "0/1", "0/2"],
            "AD": ["10,4,7", "10,4,7", "9,0,0,0,0,0,5", "10,5,99", "16,0,5"],
            "ALT_Index": [1, 2, 6, 1, "."],
        }
    )

    out = pr.parse_genotype_columns(df, "GT", alt_index_col="ALT_Index")
    out = pr.get_alt_allele_depth(out, "AD")
    out = pr.annotate_status_continuous(out, "AD")
    out = pr.set_snp_status(out, discrete=False)

    assert out.loc[0, "AD_Alt"] == 4
    assert out.loc[0, "Status"] == pytest.approx(0.3810)
    assert out.loc[1, "AD_Alt"] == 7
    assert out.loc[1, "Status"] == pytest.approx(0.6667)
    assert out.loc[2, "AD_Alt"] == 5
    assert out.loc[2, "Status"] == pytest.approx(0.7143)
    assert out.loc[3, "AD_Alt"] == 5
    assert out.loc[4, "AD_Alt"] == 5
    assert out.loc[4, "alt_allele_index"] == 2


def test_discrete_genotype_uses_allele_dosage():
    df = pd.DataFrame(
        {
            "GT": ["0/1", "1/1", "1/2", "1/2"],
            "AD": ["10,5", "0,20", "10,4,7", "10,4,7"],
            "ALT_Index": [1, 1, 1, 2],
        }
    )

    out = pr.parse_genotype_columns(df, "GT", alt_index_col="ALT_Index")
    out = pr.set_snp_status(out, discrete=True)

    assert out["Status"].tolist() == [1, 2, 1, 1]


def test_prepare_removes_ambiguous_gt_and_keeps_valid_multiallelic_rows(edge_cases_dir):
    cfg = Config(edge_cases_dir / "config.yaml")
    loader = GordianDataLoader(cfg)
    df = loader.load_input_file(edge_cases_dir / "annotated_data.txt")

    prepared = loader.prepare(df)

    assert len(prepared) == 10
    assert not set(prepared["GT"]).intersection({"./.", "0/.", "1"})
    assert prepared["Status"].notna().all()
    assert (prepared["Status"] != 0).all()

    sample1_multiallelic = prepared[
        (prepared["Sample"] == "Sample1") & (prepared["Start_Position"] == 10135017)
    ].sort_values("ALT_Index")
    assert sample1_multiallelic["AD_Alt"].tolist() == [4, 7]

    fallback_row = prepared[
        (prepared["Sample"] == "Sample3") & (prepared["Start_Position"] == 10135017)
    ].iloc[0]
    assert fallback_row["ALT_Index"] is pd.NA or pd.isna(fallback_row["ALT_Index"])
    assert fallback_row["alt_allele_index"] == 2
    assert fallback_row["AD_Alt"] == 5

    high_index_row = prepared[prepared["GT"] == "1/6"].iloc[0]
    assert high_index_row["AD_Alt"] == 5

    generated_id_row = prepared[prepared["Start_Position"] == 178531432].iloc[0]
    assert generated_id_row["ID"] == "ns_chr2_178531432"


def test_custom_af_has_priority_and_gnomad_is_used_when_custom_af_is_none():
    df = pd.DataFrame(
        {
            "AF_nfe": [0.1, 0.2, "."],
            "AF_HD": [0.01, pd.NA, 0.03],
        }
    )

    custom = pr.handle_allele_frequency(df.copy(), "AF_nfe", "AF_HD")
    gnomad = pr.handle_allele_frequency(df.copy(), "AF_nfe", None)

    assert custom["allele_freq"].tolist() == [0.01, 0.2, 0.03]
    assert gnomad["allele_freq"].tolist() == [0.1, 0.2, 0.0]


def test_unique_snpid_assurance_makes_sample_snp_pairs_unique():
    df = pd.DataFrame(
        {
            "Sample": ["S1", "S1", "S2"],
            "snpID": ["snpA", "snpA", "snpA"],
        }
    )

    out = pr.unique_snpID_assurance(df.copy())

    assert out.attrs["duplicate_sample_snpid_rows"] == 2
    assert out.attrs["duplicate_sample_snpid_groups"] == 1
    assert not out.duplicated(["Sample", "snpID"]).any()
    assert out.loc[:1, "snpID"].tolist() == ["snpA_0", "snpA_1"]


def test_custom_af_missing_values_and_explicit_zero():
    df = pd.DataFrame(
        {
            "AF_nfe": [0.20, 0.20, 0.20, 0.20, ".", "", 0.20, "."],
            "AF_HD": [0.01, pd.NA, ".", "", pd.NA, ".", 0.0, 0.03],
        }
    )

    result = pr.handle_allele_frequency(
        df.copy(),
        "AF_nfe",
        "AF_HD",
    )

    expected = [0.01, 0.20, 0.20, 0.20, 0.0, 0.0, 0.0, 0.03]

    assert result["allele_freq"].tolist() == expected
