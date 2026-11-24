import re
import numpy as np
import pandas as pd


def ecdf(data):
    """Computed ecdf for a given data."""
    n = len(data)
    x = np.sort(data)
    y = (np.arange(1, n+1)-0.5) / n
    return x, y
    

def detect_gene_id_format(df: pd.DataFrame, column: str):
    """
    Recognizes the gene name format:
    - 'ensembl' for ENSG-xxxxx (Ensembl Gene ID)
    - 'hgnc' for HGNC gene symbols (np. TP53)
    - 'unknown' otherwise

    Args:
        df (pd.DataFrame): input dataframe
        column (str): column name with gene names/identifiers

    Returns:
        str: 'ensembl_id', 'hgnc_sumbol' or 'unknown'
    """
    if column not in df.columns:
        raise ValueError(f"Column '{column}' not found in DataFrame.")

    series = df[column].dropna().astype(str)

    # Ensembl ID: starts with ENSG and contains only numbers after the prefix
    ensembl_pattern = re.compile(r"^ENSG\d{6,}$")
    hgnc_pattern = re.compile(r"^[A-Z0-9\-]+$")

    ensembl_count = series.str.fullmatch(ensembl_pattern).sum()
    hgnc_count = series.str.fullmatch(hgnc_pattern).sum()

    total = len(series)
    
    # print(ensembl_count / total)
    # print(hgnc_count / total)
    if total == 0:
        return "unknown"

    if ensembl_count / total > 0.8:
        return "ensembl_gene_id"
    elif hgnc_count / total > 0.8:
        return "hgnc_symbol"
    else:
        return "unknown"


def get_gene_feature(ensembl_genes, gene_names, gene_id_col, feature_col):
    """Extracts precomputed stats for a given gene."""
    for gene_name in str(gene_names).split(';'):
        res = ensembl_genes[ensembl_genes[gene_id_col] == gene_name]
        if res.empty:
            res = ensembl_genes[ensembl_genes["related_" + gene_id_col] == gene_name]
        if not res.empty:
            return res[feature_col].drop_duplicates().values[0]
    return ensembl_genes[feature_col].mean()


def remove_pseudogenes(df: pd.DataFrame, gene_name_col: str, pseudogenes: list,
                       remove_pseudogenes: bool = False):
    """Removes pseudogenes if enabled."""
    if remove_pseudogenes:
        df = df.loc[~df[gene_name_col].isin(pseudogenes)]
    return df


def filter_protein_coding(df: pd.DataFrame, gene_name_col: str, 
                        protein_coding: list, only_protein_coding: bool = False):
    """Removes all non-protein-coding genes."""
    if only_protein_coding:
        df = df.loc[df[gene_name_col].isin(protein_coding)]
    return df
