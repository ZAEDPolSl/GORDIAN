import pandas as pd
import pysam
from tqdm import tqdm
from pathlib import Path
from typing import Union

def annotate_with_alphamissense(df: pd.DataFrame,
                                 alphamissense_path: Union[str, Path],
                                 chrom_col: str,
                                 pos_col: str,
                                 ref_col: str,
                                 alt_col: str) -> pd.DataFrame:
    
    """Annotates input dataframe with Alpha Missense scores. 
    Assumes AlphaMissense file is bgzipped and indexed (tabix).
    Only missense variants will be annotated, other variants will have empty cell.

    Args:
        df (pd.DataFrame): input dataframe with one variant per row
        alphamissense_path (Union[str, Path]): path to the file with Alpha Missense scores
        chrom_col (str): name of the column with the chromosome identifier (format "chr1")
        pos_col (str): name of the column with the information about start position of the variant
        ref_col (str): name of the column with the reference allele
        alt_col (str): name of the column with the alternative allele
    Returns:
        pd.DataFrame: input file with additional columns: AlphaMissense_score and AlphaMissense_class.
    """    
    
    am = pysam.TabixFile(str(alphamissense_path))
    query_df = df[[chrom_col, pos_col, ref_col, alt_col]].drop_duplicates()

    scores = []
    classes = []

    for _, row in tqdm(query_df.iterrows(), total=query_df.shape[0], desc="Annotating with AlphaMissense"):
        chrom = str(row[chrom_col])
        pos = int(row[pos_col])
        ref = row[ref_col]
        alt = row[alt_col]

        score = None
        am_class = None

        try:
            for entry in am.fetch(chrom, pos - 1, pos):
                
                fields = entry.strip().split("\t")
            
                am_ref = fields[2]
                am_alt = fields[3]
                am_score = fields[8]
                am_class_val = fields[9]

                if am_ref == ref and am_alt == alt:
                    
                    score = float(am_score)
                    am_class = am_class_val
                    break
        except Exception:
            pass

        scores.append(score)
        classes.append(am_class)

    query_df["AlphaMissense_score"] = scores
    query_df["AlphaMissense_class"] = classes

    merged = df.merge(query_df,
                      on=[chrom_col, pos_col, ref_col, alt_col],
                      how="left")
    return merged
