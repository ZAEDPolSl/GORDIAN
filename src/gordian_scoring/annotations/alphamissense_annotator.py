import pysam
import pandas as pd
from tqdm import tqdm
from typing import List
from concurrent.futures import ProcessPoolExecutor, as_completed


def _chunked(seq: List, chunk_size: int):
    for i in range(0, len(seq), chunk_size):
        yield seq[i:i + chunk_size]


def _chromosome_candidates(chrom, contigs: set):
    """Builds chromosome query candidates for chr/no-chr resource conventions."""
    chrom = str(chrom)
    candidates = [chrom]

    if chrom.lower().startswith("chr"):
        stripped = chrom[3:]
        candidates.append(stripped)
    else:
        candidates.append("chr" + chrom)

    deduplicated = []
    for candidate in candidates:
        if candidate not in deduplicated:
            deduplicated.append(candidate)

    if contigs:
        matching = [candidate for candidate in deduplicated if candidate in contigs]
        if matching:
            return matching
    return deduplicated


def _annotate_alphamissense_chunk(
    records: List,
    alphamissense_path: str,
    show_progress: bool = False):
    """
    Worker processing one chunk of variants.
    Each worker opens its own TabixFile handle.
    """
    am = pysam.TabixFile(alphamissense_path)
    contigs = set(am.contigs)
    results: List = []

    locus_cache = {}

    iterator = records
    if show_progress:
        iterator = tqdm(records, total=len(records), 
                        desc="Annotating with AlphaMissense", 
                        unit="Variants")

    try:
        for chrom, pos, ref, alt in iterator:
            score = None
            am_class = None

            try:
                chrom_str = str(chrom)
                pos_int = int(pos)
                entries = []
                for query_chrom in _chromosome_candidates(chrom_str, contigs):
                    locus_key = (query_chrom, pos_int)
                    entries = locus_cache.get(locus_key)
                    if entries is None:
                        try:
                            entries = list(am.fetch(query_chrom, pos_int - 1, pos_int))
                        except ValueError:
                            entries = []
                        locus_cache[locus_key] = entries

                    if entries:
                        break

                for entry in entries:
                    fields = entry.rstrip("\n").split("\t")

                    am_ref = fields[2]
                    am_alt = fields[3]
                    am_score = fields[8]
                    am_class_val = fields[9]

                    if am_ref == ref and am_alt == alt:
                        score = float(am_score)
                        am_class = am_class_val
                        break

            except (ValueError, OSError, IndexError):
                pass

            results.append((chrom, pos, ref, alt, score, am_class))
    finally:
        am.close()

    return results


def annotate_with_alphamissense(
    df: pd.DataFrame,
    alphamissense_path: str,
    chrom_col: str,
    pos_col: str,
    ref_col: str,
    alt_col: str,
    threads: int = 8,
    chunk_size: int = 5000):
    """
    Annotates input dataframe with Alpha Missense scores.
    Assumes AlphaMissense file is bgzipped and indexed (tabix).
    Only missense variants will be annotated, other variants will have empty cell.

    Args:
        df (pd.DataFrame): input dataframe with one variant per row
        alphamissense_path (str): path to the file with Alpha Missense scores
        chrom_col (str): name of the column with the chromosome identifier (format "chr1")
        pos_col (str): name of the column with the information about start position of the variant
        ref_col (str): name of the column with the reference allele
        alt_col (str): name of the column with the alternative allele
        threads (int, optional): number of worker processes; 1 means sequential mode
        chunk_size (int, optional): number of unique variants per worker chunk

    Returns:
        pd.DataFrame: input file with additional columns: AlphaMissense_score and AlphaMissense_class.
    """
    if threads is None or threads < 1:
        threads = 1

    key_cols = [chrom_col, pos_col, ref_col, alt_col]
    query_df = df[key_cols].drop_duplicates().copy()

    if query_df.empty:
        out = df.copy()
        out["AlphaMissense_score"] = None
        out["AlphaMissense_class"] = None
        return out

    records: List = list(query_df.itertuples(index=False, 
                                             name=None))

    if threads == 1:
        annotated_records = _annotate_alphamissense_chunk(
            records=records,
            alphamissense_path=str(alphamissense_path),
            show_progress=True
        )
    else:
        total_chunks = (len(records) + chunk_size - 1) // chunk_size
        annotated_records: List = []

        with ProcessPoolExecutor(max_workers=threads) as executor:
            futures = [
                executor.submit(_annotate_alphamissense_chunk, 
                                chunk, str(alphamissense_path), False)
                for chunk in _chunked(records, chunk_size)
            ]

            for future in tqdm(
                as_completed(futures),
                total=total_chunks,
                desc="Annotating with AlphaMissense",
                unit="chunk"
            ):
                annotated_records.extend(future.result())

    annotated_df = pd.DataFrame(
        annotated_records,
        columns=key_cols + ["AlphaMissense_score", "AlphaMissense_class"]
    )

    merged = df.merge(
        annotated_df,
        on=key_cols,
        how="left"
    )
    return merged
