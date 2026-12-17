import pandas as pd
from tqdm import tqdm
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed


GNOMAD_AF_COLUMNS = [
    "AF",
    "AF_afr",
    "AF_amr",
    "AF_asj",
    "AF_eas",
    "AF_fin",
    "AF_mid",
    "AF_nfe",
    "AF_remaining",
    "AF_sas",
    "AF_grpmax",
]
LEGACY_GNOMAD_AF_COLUMNS = ["AF_nfe", "AF_fin"]


def _detect_gnomad_af_columns(gnomad_path: Path):
    with open(gnomad_path, "r", encoding="utf-8") as f:
        for line in f:
            if line.strip():
                n_cols = len(line.rstrip("\n").split("\t"))
                break
        else:
            return []

    n_af_cols = max(0, n_cols - 5)
    if n_af_cols == len(LEGACY_GNOMAD_AF_COLUMNS):
        return LEGACY_GNOMAD_AF_COLUMNS
    return GNOMAD_AF_COLUMNS[:n_af_cols]


def augment_af_df(df: pd.DataFrame):
    """
    Add flipped info from gnomAD.
    """
    flipped = df.copy()
    flipped = flipped.rename(columns={"REF": "ALT", "ALT": "REF"})
    df_augmented = pd.concat([df, flipped], ignore_index=True)
    df_augmented = df_augmented.drop_duplicates(
                            subset=["CHROM", "POS", "REF", "ALT"])
    return df_augmented


def _annotate_gnomad_one_chrom(
    maf_subset: pd.DataFrame,
    gnomad_path: str,
    chrom_col: str,
    pos_col: str,
    ref_col: str,
    alt_col: str,
    populations: list[str],
    read_chunksize: int):
    
    maf_subset = maf_subset.copy()
    maf_subset["_input_order"] = maf_subset.index

    if maf_subset.empty:
        return maf_subset

    if not gnomad_path.exists():
        for pop in populations:
            maf_subset[pop] = pd.NA
        return maf_subset

    pos_series = pd.to_numeric(maf_subset[pos_col], errors="coerce")
    valid_pos = pos_series.notna()

    if not valid_pos.any():
        for pop in populations:
            maf_subset[pop] = pd.NA
        return maf_subset

    pos_values = pos_series[valid_pos].astype("int64")
    ref_values = maf_subset.loc[valid_pos, ref_col].astype(str)
    alt_values = maf_subset.loc[valid_pos, alt_col].astype(str)

    direct_keys = set(zip(pos_values.tolist(), ref_values.tolist(), alt_values.tolist()))
    flipped_keys = set(zip(pos_values.tolist(), alt_values.tolist(), ref_values.tolist()))
    all_keys = direct_keys | flipped_keys
    positions = set(pos_values.tolist())

    available_populations = _detect_gnomad_af_columns(gnomad_path)
    present_populations = [pop for pop in populations if pop in available_populations]
    missing_populations = [pop for pop in populations if pop not in available_populations]
    cols = ["CHROM", "POS", "ID", "REF", "ALT"] + available_populations

    matching_chunks = []
    reader = pd.read_csv(
        gnomad_path,
        sep="\t",
        names=cols,
        usecols=["CHROM", "POS", "ID", "REF", "ALT"] + present_populations,
        chunksize=read_chunksize,
        low_memory=False,
        na_values=[".", "NA"],
    )

    for chunk in reader:
        chunk = chunk[chunk["POS"].isin(positions)]
        if chunk.empty:
            continue

        chunk_keys = pd.MultiIndex.from_arrays(
            [
                chunk["POS"].astype("int64"),
                chunk["REF"].astype(str),
                chunk["ALT"].astype(str),
            ]
        )
        chunk = chunk.loc[chunk_keys.isin(all_keys)]
        if chunk.empty:
            continue

        chunk = chunk.drop(columns=["ID"])
        matching_chunks.append(chunk)

    if not matching_chunks:
        for pop in populations:
            maf_subset[pop] = pd.NA
        return maf_subset

    af_df = pd.concat(matching_chunks, ignore_index=True)
    af_df = af_df.drop_duplicates(subset=["CHROM", "POS", "REF", "ALT"])
    af_df = augment_af_df(af_df)

    merged = pd.merge(
        maf_subset,
        af_df,
        left_on=[chrom_col, pos_col, ref_col, alt_col],
        right_on=["CHROM", "POS", "REF", "ALT"],
        how="left",
    )
    for pop in missing_populations:
        merged[pop] = pd.NA

    return merged


def annotate_with_gnomad(
    df: pd.DataFrame,
    gnomad_dir: str,
    chrom_col: str,
    pos_col: str,
    ref_col: str,
    alt_col: str,
    populations: list[str] = ["AF_nfe", "AF_fin"],
    threads: int = 8,
    read_chunksize: int = 500_000):
    """
    Annotates input dataframe with GnomAD allele frequency.
    Expects one file per chromosome named
    gnomad.exomes.v4.1.sites.<chromosome>.tsv, where <chromosome> matches
    the chromosome values in the input dataframe, for example chr1.

    Args:
        df (pd.DataFrame): input dataframe with one variant per row
        gnomad_dir (str): path to the files with GnomAD allele frequency per chromosome
        chrom_col (str): name of the column with the chromosome identifier
        pos_col (str): name of the column with the information about start position of the variant
        ref_col (str): name of the column with the reference allele
        alt_col (str): name of the column with the alternative allele
        populations (list[str], optional): populations for which the allele frequency should be returned
        threads (int, optional): number of worker threads, default 1
        read_chunksize (int, optional): chunk size for reading GnomAD TSV files

    Returns:
        pd.DataFrame: input file with additional columns for specified populations
    """
    gnomad_dir = Path(gnomad_dir)

    chromosome_groups = [
        (chrom, group.copy())
        for chrom, group in df.groupby(chrom_col, sort=False)
    ]

    if not chromosome_groups:
        final_df = df.copy()
        for pop in populations:
            if pop not in final_df.columns:
                final_df[pop] = pd.NA
        return final_df

    merged_dfs = []

    if threads <= 1:
        iterator = tqdm(chromosome_groups, 
                        desc="Annotating with GnomAD", 
                        unit="Chromosome")
        for chrom, maf_subset in iterator:
            gnomad_path = gnomad_dir / f"gnomad.exomes.v4.1.sites.{chrom}.tsv"
            merged = _annotate_gnomad_one_chrom(
                maf_subset=maf_subset,
                gnomad_path=gnomad_path,
                chrom_col=chrom_col,
                pos_col=pos_col,
                ref_col=ref_col,
                alt_col=alt_col,
                populations=populations,
                read_chunksize=read_chunksize,
            )
            merged_dfs.append(merged)
    else:
        with ThreadPoolExecutor(max_workers=min(threads, len(chromosome_groups))) as executor:
            futures = {
                executor.submit(
                    _annotate_gnomad_one_chrom,
                    maf_subset,
                    gnomad_dir / f"gnomad.exomes.v4.1.sites.{chrom}.tsv",
                    chrom_col,
                    pos_col,
                    ref_col,
                    alt_col,
                    populations,
                    read_chunksize,
                ): chrom
                for chrom, maf_subset in chromosome_groups
            }

            for future in tqdm(as_completed(futures), total=len(futures), 
                               desc="Annotating with GnomAD", unit="Chromosome"):
                merged_dfs.append(future.result())

    final_df = pd.concat(merged_dfs, ignore_index=True, sort=False)
    final_df = final_df.sort_values("_input_order", kind="stable")
    final_df = final_df.drop(
                            columns=["CHROM", "POS", "REF", "ALT", "_input_order"],
                            errors="ignore",
                        )
    final_df = final_df.reset_index(drop=True)
    population_cols = [pop for pop in populations if pop in final_df.columns]
    other_cols = [col for col in final_df.columns if col not in population_cols]
    final_df = final_df[other_cols + population_cols]

    return final_df
