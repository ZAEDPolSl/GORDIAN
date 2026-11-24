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
        candidates.append(chrom[3:])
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


def _annotate_cadd_chunk(
    records: List,
    cadd_path: str,
    show_progress: bool = False):
    """
    Worker processing one chunk of variants.
    Each worker opens its own TabixFile handle.
    """
    cadd = pysam.TabixFile(cadd_path)
    contigs = set(cadd.contigs)
    results: List = []

    # Optional cache for repeated lookups at the same genomic position
    locus_cache = {}

    iterator = records
    if show_progress:
        iterator = tqdm(records, total=len(records), 
                        desc="Annotating with CADD", 
                        unit="Variants")

    try:
        for chrom, pos, ref, alt in iterator:
            score = None
            score_raw = None

            try:
                pos_int = int(pos)
                entries = []
                for query_chrom in _chromosome_candidates(chrom, contigs):
                    locus_key = (query_chrom, pos_int)
                    entries = locus_cache.get(locus_key)
                    if entries is None:
                        try:
                            entries = list(cadd.fetch(query_chrom, pos_int - 1, pos_int))
                        except ValueError:
                            entries = []
                        locus_cache[locus_key] = entries

                    if entries:
                        break

                for entry in entries:
                    fields = entry.rstrip("\n").split("\t")

                    cadd_ref = fields[2]
                    cadd_alt = fields[3]
                    cadd_raw = fields[4]
                    phred = fields[5]

                    if cadd_ref == ref and cadd_alt == alt:
                        score = phred
                        score_raw = cadd_raw
                        break

            except (ValueError, OSError, IndexError):
                pass

            results.append((chrom, pos, ref, alt, score, score_raw))
    finally:
        cadd.close()

    return results


def annotate_with_cadd(
    df: pd.DataFrame,
    cadd_path: str,
    chrom_col: str,
    pos_col: str,
    ref_col: str,
    alt_col: str,
    threads: int = 8,
    chunk_size: int = 5000):
    """
    Annotates input dataframe with CADD Phred scores.
    Works only for SNVs.

    Args:
        df: input dataframe with one variant per row
        cadd_path: path to the file with CADD Phred scores
        chrom_col: column with chromosome identifier, for example 'chr1'
        pos_col: column with variant position
        ref_col: column with reference allele
        alt_col: column with alternative allele
        threads: number of worker processes; 1 means sequential mode
        chunk_size: number of unique variants per worker chunk

    Returns:
        Input dataframe with additional columns 'CADD' and 'CADD_raw'.
    """
    if threads is None or threads < 1:
        threads = 1

    key_cols = [chrom_col, pos_col, ref_col, alt_col]
    query_df = df[key_cols].drop_duplicates().copy()

    if query_df.empty:
        out = df.copy()
        out["CADD"] = None
        out["CADD_raw"] = None
        return out

    records: List = list(query_df.itertuples(index=False, 
                                             name=None))

    if threads == 1:
        annotated_records = _annotate_cadd_chunk(
            records=records,
            cadd_path=str(cadd_path),
            show_progress=True
        )
    else:
        total_chunks = (len(records) + chunk_size - 1) // chunk_size
        annotated_records: List = []

        with ProcessPoolExecutor(max_workers=threads) as executor:
            futures = [
                executor.submit(_annotate_cadd_chunk, chunk, str(cadd_path), False)
                for chunk in _chunked(records, chunk_size)
            ]

            for future in tqdm(
                as_completed(futures),
                total=total_chunks,
                desc="Annotating with CADD",
                unit="chunk"
            ):
                annotated_records.extend(future.result())

    annotated_df = pd.DataFrame(
        annotated_records,
        columns=key_cols + ["CADD", "CADD_raw"]
    )

    merged = df.merge(
        annotated_df,
        on=key_cols,
        how="left"
    )
    return merged
