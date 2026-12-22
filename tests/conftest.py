from pathlib import Path

import pandas as pd
import pytest

from gordian_scoring.config.config_loader import Config

PACKAGE_ROOT = Path(__file__).resolve().parents[1]
EXAMPLES_DIR = PACKAGE_ROOT / "examples"
EDGE_CASES_DIR = PACKAGE_ROOT / "tests" / "data" / "edge_cases"
EXPECTED_DIR = EDGE_CASES_DIR / "expected"


BASE_ROW = {
    "Sample": "Sample1",
    "Gene_name": "GENE1",
    "GT": "0/1",
    "AD": "10,5",
    "VEP.Impact": "MODERATE",
    "ID": "rs1",
    "Chromosome": "chr1",
    "Start_Position": 100,
    "Reference_Allele": "A",
    "Allele": "G",
    "CADD": 12.3,
    "SNP_in_LCR": False,
    "AF_nfe": 0.001,
    "AlphaMissense_score": 0.2,
    "Func.refGene": "exonic",
    "ALT_Index": 1,
}


@pytest.fixture
def examples_dir():
    return EXAMPLES_DIR


@pytest.fixture
def edge_cases_dir():
    return EDGE_CASES_DIR


@pytest.fixture
def expected_dir():
    return EXPECTED_DIR


@pytest.fixture
def validator_config():
    cfg = Config()
    cfg.additional_columns.update(
        {
            "custom_af": None,
            "gene_func": "Func.refGene",
            "alt_index": "ALT_Index",
        }
    )
    return cfg


def make_df(rows):
    completed = []
    for row in rows:
        base = BASE_ROW.copy()
        base.update(row)
        completed.append(base)
    return pd.DataFrame(completed)
