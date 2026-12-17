import pandas as pd

from gordian_scoring.config.config_loader import Config
from gordian_scoring.io.validator import DataFormatChecker

from .conftest import make_df


def test_example_raw_data_reports_missing_annotation_columns(examples_dir):
    cfg = Config(examples_dir / "example_raw_config.yaml")
    df = pd.read_csv(examples_dir / "example_raw_data.txt", sep="\t")

    results = DataFormatChecker(df, cfg).run_validation()

    error_fields = {item["field"] for item in results["errors"]}
    assert error_fields == {"cadd_score", "snp_in_lcr", "gnomad_af", "alpha_missense"}


def test_chromosome_validator_accepts_supported_naming_conventions(validator_config):
    df = make_df(
        [
            {"Chromosome": value, "Start_Position": i + 1}
            for i, value in enumerate(["chr1", "1", "chr22", "22", "chrX", "X", "chrY", "Y"])
        ]
    )

    assert DataFormatChecker(df, validator_config)._check_chromosome() == "✓"


def test_chromosome_validator_reports_unsupported_chromosomes(validator_config):
    df = make_df(
        [
            {"Chromosome": "chrM"},
            {"Chromosome": "MT"},
            {"Chromosome": "chr23"},
        ]
    )

    message = DataFormatChecker(df, validator_config)._check_chromosome()

    assert "Invalid chromosome format" in message
    assert "chrM" in message
    assert "MT" in message
    assert "chr23" in message


def test_genotype_validator_accepts_diploid_biallelic_and_multiallelic_calls(validator_config):
    df = make_df(
        [
            {"GT": "0/0"},
            {"GT": "0/1"},
            {"GT": "1/1"},
            {"GT": "1|1"},
            {"GT": "1/2", "AD": "10,4,7"},
            {"GT": "1/6", "AD": "9,0,0,0,0,0,5"},
        ]
    )

    assert DataFormatChecker(df, validator_config)._check_genotype() == "✓"


def test_genotype_validator_reports_ambiguous_and_haploid_calls(validator_config):
    df = make_df(
        [
            {"GT": "./."},
            {"GT": "0/."},
            {"GT": "."},
            {"GT": "1"},
        ]
    )

    message = DataFormatChecker(df, validator_config)._check_genotype()

    assert "Invalid or ambiguous genotype format" in message
    assert "./." in message
    assert "0/." in message
    assert '"1"' in message


def test_allele_depth_validator_accepts_required_and_extra_fields(validator_config):
    df = make_df(
        [
            {"GT": "0/1", "AD": "33,0"},
            {"GT": "1/2", "AD": "10,4,7"},
            {"GT": "1/6", "AD": "9,0,0,0,0,0,5"},
            {"GT": "0/1", "AD": "10,5,99"},
        ]
    )

    assert DataFormatChecker(df, validator_config)._check_allele_depth() == "✓"


def test_allele_depth_validator_reports_invalid_values_and_too_short_ad(validator_config):
    df = make_df(
        [
            {"GT": "0/1", "AD": "."},
            {"GT": "0/1", "AD": "10,."},
            {"GT": "0/1", "AD": "10,a"},
            {"GT": "1/2", "AD": "12,8"},
            {"GT": "1/6", "AD": "1,2,3"},
        ]
    )

    message = DataFormatChecker(df, validator_config)._check_allele_depth()

    assert "Invalid AD format" in message
    assert "AD does not contain enough fields" in message
    assert 'GT="1/2"' in message
    assert "expected 3 values" in message
    assert 'GT="1/6"' in message
    assert "expected 7 values" in message


def test_alt_index_validator_reports_missing_column(validator_config):
    df = make_df([{}]).drop(columns=["ALT_Index"])

    message = DataFormatChecker(df, validator_config)._check_alt_index()

    assert 'ALT allele index column "ALT_Index" is specified in config but missing' in message


def test_alt_index_validator_reports_empty_invalid_and_ad_mismatch(validator_config):
    df = make_df(
        [
            {"ALT_Index": "."},
            {"ALT_Index": 0},
            {"ALT_Index": -1},
            {"ALT_Index": 1.5},
            {"ALT_Index": "x"},
            {"ALT_Index": 2, "AD": "12,8"},
        ]
    )

    message = DataFormatChecker(df, validator_config)._check_alt_index()

    assert "Missing ALT allele index values" in message
    assert "Invalid ALT allele index values" in message
    assert "AD does not contain enough fields for the configured ALT allele index" in message
    assert "expected 3 values" in message


def test_alt_index_validator_reports_entirely_empty_column(validator_config):
    df = make_df(
        [
            {"ALT_Index": "."},
            {"ALT_Index": None},
        ]
    )

    message = DataFormatChecker(df, validator_config)._check_alt_index()

    assert 'Entire column "ALT_Index" is empty' in message


def test_allelic_complexity_counts_unique_variants(validator_config):
    df = make_df(
        [
            {
                "Chromosome": "chr1",
                "Start_Position": 1,
                "Reference_Allele": "A",
                "Allele": "G",
                "GT": "0/1",
                "AD": "10,5",
            },
            {
                "Chromosome": "chr1",
                "Start_Position": 1,
                "Reference_Allele": "A",
                "Allele": "G",
                "GT": "0/0",
                "AD": "20,0",
            },
            {
                "Chromosome": "chr1",
                "Start_Position": 2,
                "Reference_Allele": "C",
                "Allele": "T",
                "GT": "1/2",
                "AD": "7,3,4",
            },
            {
                "Chromosome": "chr1",
                "Start_Position": 3,
                "Reference_Allele": "G",
                "Allele": "A",
                "GT": "./.",
                "AD": ".",
            },
        ]
    )

    message = DataFormatChecker(df, validator_config)._check_allelic_complexity()

    assert "total=3" in message
    assert "biallelic=1" in message
    assert "multiallelic=1" in message
    assert "unknown=1" in message


def test_variant_id_validator_reports_missing_custom_and_conflicting_ids(validator_config):
    df = make_df(
        [
            {
                "ID": "rs1",
                "Chromosome": "chr1",
                "Start_Position": 1,
                "Reference_Allele": "A",
                "Allele": "G",
            },
            {
                "ID": ".",
                "Chromosome": "chr1",
                "Start_Position": 2,
                "Reference_Allele": "A",
                "Allele": "T",
            },
            {
                "ID": "custom1",
                "Chromosome": "chr1",
                "Start_Position": 3,
                "Reference_Allele": "C",
                "Allele": "T",
            },
            {
                "ID": "rs_conflict",
                "Chromosome": "chr1",
                "Start_Position": 4,
                "Reference_Allele": "G",
                "Allele": "A",
            },
            {
                "ID": "rs_conflict",
                "Chromosome": "chr1",
                "Start_Position": 5,
                "Reference_Allele": "G",
                "Allele": "C",
            },
        ]
    )

    message = DataFormatChecker(df, validator_config)._check_variant_id()

    assert "non-rsID" in message
    assert "missing variant ID" in message
    assert "assigned to more than one variant coordinate/allele" in message


def test_frequency_validator_accepts_missing_values_but_reports_out_of_range_values(
    validator_config,
):
    valid_df = make_df(
        [
            {"AF_nfe": 0},
            {"AF_nfe": 1},
            {"AF_nfe": "."},
        ]
    )
    invalid_df = make_df(
        [
            {"AF_nfe": -0.1},
            {"AF_nfe": 1.2},
            {"AF_nfe": "bad"},
        ]
    )

    assert DataFormatChecker(valid_df, validator_config)._check_gnomad_af() == "✓"
    message = DataFormatChecker(invalid_df, validator_config)._check_gnomad_af()
    assert "between 0 and 1" in message
    assert "-0.1" in message
    assert "1.2" in message
    assert "bad" in message
