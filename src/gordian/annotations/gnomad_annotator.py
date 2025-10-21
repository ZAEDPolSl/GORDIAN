import pandas as pd
from tqdm import tqdm
from pathlib import Path
from typing import Union


def augment_af_df(df: pd.DataFrame) -> pd.DataFrame:
    """
    Add flipped info from gnomAD.
    """
    flipped = df.copy()
    flipped.rename(columns={'REF': 'ALT', 'ALT': 'REF'}, inplace=True)
    df_augmented = pd.concat([df, flipped], ignore_index=True)
    df_augmented.drop_duplicates(subset=['CHROM', 'POS', 'REF', 'ALT'], inplace=True)
    return df_augmented


def annotate_with_gnomad(df: pd.DataFrame,
                         gnomad_dir: Union[str, Path],
                         chrom_col: str,
                         pos_col: str,
                         ref_col: str,
                         alt_col: str,
                         populations: list[str] = ["AF_nfe", "AF_fin"]) -> pd.DataFrame:
    
    """Annotates input dataframe with GnomAD allele frequency (v4.1).

    Args:
        df (pd.DataFrame): input dataframe with one variant per row
        gnomad_dir (Union[str, Path]): path to the files with GnomAD allele frequency per chorosome
        chrom_col (str): name of the column with the chromosome identifier (format "chr1")
        pos_col (str): name of the column with the information about start position of the variant
        ref_col (str): name of the column with the reference allele
        alt_col (str): name of the column with the alternative allele
        populations (list[str], optional): Populations for which the allele frequency should be returned. 
                                           Defaults to non-Finnish Europeans and Finnish ["AF_nfe", "AF_fin"].

    Returns:
        pd.DataFrame: input file with additional columns for specified populations.
    """    
   
    gnomad_dir = Path(gnomad_dir)
    chromosomes = df[chrom_col].unique().tolist() 

    merged_dfs = []
    for chrom in tqdm(chromosomes, desc="Annotating with GnomAD"):
        maf_subset = df[df[chrom_col] == chrom]
        if maf_subset.empty:
            continue

        gnomad_path = gnomad_dir / f"gnomad.exomes.v4.1.sites.{chrom}.tsv"
        if not gnomad_path.exists():
            print(f"[!] Skipping missing gnomAD file: {gnomad_path}")
            continue

        af_df = pd.read_csv(gnomad_path, sep="\t", 
                            names=["CHROM", "POS", "ID", "REF", "ALT"] + populations)
        af_df = augment_af_df(af_df)

        merged = pd.merge(maf_subset, af_df,
                          left_on=[chrom_col, pos_col, ref_col, alt_col],
                          right_on=["CHROM", "POS", "REF", "ALT"],
                          how="left")
        merged_dfs.append(merged)

    final_df = pd.concat(merged_dfs, ignore_index=True)
    final_df = final_df.drop(columns=['ID_y', "CHROM", "POS", "REF", "ALT"])
    final_df = final_df.rename(columns={'ID_x':'ID'})

    return final_df
