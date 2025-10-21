import pandas as pd
import pysam
from tqdm import tqdm
from pathlib import Path
from typing import Union

def annotate_with_cadd(df: pd.DataFrame,
                       cadd_path: Union[str, Path],
                       chrom_col: str,
                       pos_col: str,
                       ref_col: str,
                       alt_col: str) -> pd.DataFrame:
    
    """Annotates input dataframe with CADD Phred scores.
    Works only for SNVs.

    Args:
        df (pd.DataFrame): input dataframe with one variant per row
        cadd_path (Union[str, Path]): path to the file with CADD Phred scores
        chrom_col (str): name of the column with the chromosome identifier (format "chr1")
        pos_col (str): name of the column with the information about start position of the variant
        ref_col (str): name of the column with the reference allele
        alt_col (str): name of the column with the alternative allele

    Returns:
        pd.DataFrame: input file with additional column "CADD".
    """    
    cadd = pysam.TabixFile(str(cadd_path))
    query_df = df[[chrom_col, pos_col, ref_col, alt_col]].drop_duplicates()

    scores = []
    for _, row in tqdm(query_df.iterrows(), total=query_df.shape[0], desc="Annotating with CADD"):
        chrom = row[chrom_col]
        pos = int(row[pos_col])
        ref = row[ref_col]
        alt = row[alt_col]
        score = None
        try:
            for entry in cadd.fetch(chrom, pos - 1, pos):
                fields = entry.strip().split("\t")
                cadd_ref = fields[2]
                cadd_alt = fields[3]
                phred = fields[5]
                if cadd_ref == ref and cadd_alt == alt:
                    score = phred
                    break
        except Exception:
            pass
        scores.append(score)

    query_df["CADD"] = scores

    merged = df.merge(query_df,
                      on=[chrom_col, pos_col, ref_col, alt_col],
                      how="left")
    return merged
