import pickle
import pandas as pd
from tqdm import tqdm
from pathlib import Path
from gordian_scoring.resources.installer import verify_checksum


def load_lcr_tree(path: str, checksum: str = None, checksum_type: str = "sha256"):
    """
    Loads the IntervalTree object per chromosome.
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"LCR interval tree not found at {path}")
    if checksum and not verify_checksum(path, checksum, checksum_type):
        raise ValueError(f"LCR interval tree checksum mismatch: {path}")
    with open(path, "rb") as f:
        return pickle.load(f)


def annotate_snp_in_lcr(df: pd.DataFrame,
                        lcr_tree: dict,
                        chrom_col: str,
                        pos_col: str):
    
    """Annotates input dataframe with information whether SNP is inside low complexity region.

    Args:
        df (pd.DataFrame): input dataframe with one variant per row
        lcr_tree (dict): IntervalTree object determining the LCR positions
        chrom_col (str): name of the column with the chromosome identifier (format "chr1")
        pos_col (str): name of the column with the information about start position of the variant

    Returns:
        pd.DataFrame: input file with additional column "SNP_in_LCR".
    """    
    query_df = df[[chrom_col, pos_col]].drop_duplicates()
    
    results = []
    for _, row in tqdm(query_df.iterrows(), total=len(query_df), 
                       desc="Annotating SNPs in LCR", 
                       unit="Variants"):
        chrom = row[chrom_col]
        pos = row[pos_col]
        chrom_tree = lcr_tree.get(chrom)
        if chrom_tree is None:
            result = False
        else:
            try:
                result = bool(chrom_tree[int(pos)])
            except (TypeError, ValueError):
                result = False
        results.append(result)
    
    query_df["SNP_in_LCR"] = results
    merged = df.merge(query_df,
                      on=[chrom_col, pos_col],
                      how="left")
    
    return merged
