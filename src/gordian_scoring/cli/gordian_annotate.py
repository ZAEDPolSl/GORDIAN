import argparse
import logging
from pathlib import Path
from gordian_scoring.config.config_loader import Config
from gordian_scoring.data import loader, saver
from gordian_scoring.annotations.cadd_annotator import annotate_with_cadd
from gordian_scoring.annotations.alphamissense_annotator import annotate_with_alphamissense
from gordian_scoring.annotations.gnomad_annotator import GNOMAD_AF_COLUMNS, annotate_with_gnomad
from gordian_scoring.annotations.lcr_annotator import annotate_snp_in_lcr, load_lcr_tree
from gordian_scoring.resources.manager import ResourceManager
from gordian_scoring.resources.installer import load_resource_manifest
from gordian_scoring.config.logging_config import (
    setup_logger, build_logs_dir, build_run_timestamp,
    build_log_path
)
from gordian_scoring.config.run_metadata import save_run_metadata

logger = logging.getLogger('annotator')


def _count_unique_variants(df, key_cols: list):
    return len(df[key_cols].drop_duplicates())


def _normalize_chromosome_value(value):
    chrom = str(value).strip()
    if chrom == "":
        return value

    if chrom.lower().startswith("chr"):
        chrom = chrom[3:]

    if chrom.upper() in ["X", "Y"]:
        return "chr" + chrom.upper()

    try:
        chrom_num = int(chrom)
    except ValueError:
        return value

    if 1 <= chrom_num <= 22:
        return f"chr{chrom_num}"

    return value


def _normalize_chromosomes(df, chrom_col: str):
    before = df[chrom_col].copy()
    after = before.apply(_normalize_chromosome_value)
    changed = before.astype(str) != after.astype(str)

    if changed.any():
        mapping = {}
        for old, new in zip(before[changed], after[changed]):
            mapping.setdefault(str(old), str(new))

        examples = ", ".join(
            f"{old}->{new}" for old, new in list(mapping.items())[:5]
        )
        suffix = "" if len(mapping) <= 5 else ", ..."
        logger.info(
            f"[i] Chromosome names normalized to chr convention for {int(changed.sum())} rows "
            f"({len(mapping)} unique values): {examples}{suffix}."
        )

    out = df.copy()
    out[chrom_col] = after
    return out


def _report_annotation_summary(name: str, df, key_cols: list, annotation_cols: list):
    annotation_cols = [col for col in annotation_cols if col in df.columns]
    if not annotation_cols:
        logger.warning(f"{name} annotation columns were not found in the output.")
        return

    queried = _count_unique_variants(df, key_cols)
    unique_annotations = df[key_cols + annotation_cols].drop_duplicates(subset=key_cols)
    annotated_variants = unique_annotations[annotation_cols].notna().any(axis=1).sum()
    annotated_rows = df[annotation_cols].notna().any(axis=1).sum()

    logger.info(
        f"[✓] {name}: annotated {annotated_variants}/{queried} unique variants "
        f"({annotated_rows}/{len(df)} rows)."
    )


def _report_lcr_summary(df, key_cols: list):
    if "SNP_in_LCR" not in df.columns:
        logger.warning("LCR annotation column was not found in the output.")
        return

    queried = _count_unique_variants(df, key_cols)
    unique_annotations = df[key_cols + ["SNP_in_LCR"]].drop_duplicates(subset=key_cols)
    variants_in_lcr = unique_annotations["SNP_in_LCR"].fillna(False).astype(bool).sum()
    rows_in_lcr = df["SNP_in_LCR"].fillna(False).astype(bool).sum()

    logger.info(
        f"[✓] LCR: checked {queried} unique variants; "
        f"{variants_in_lcr} unique variants overlap LCR ({rows_in_lcr}/{len(df)} rows)."
    )


def _warn_missing_gnomad_files(df, gnomad_dir, chrom_col: str):
    chroms = df[chrom_col].dropna().astype(str).drop_duplicates().tolist()
    missing = []
    for chrom in chroms:
        path = Path(gnomad_dir) / f"gnomad.exomes.v4.1.sites.{chrom}.tsv"
        if not path.exists():
            missing.append(path.name)

    if missing:
        examples = ", ".join(missing[:5])
        suffix = "" if len(missing) <= 5 else ", ..."
        logger.warning(
            f"Missing GnomAD resource files for {len(missing)} chromosome(s): "
            f"{examples}{suffix}. Missing chromosomes will receive empty AF values."
        )
        logger.info(
            "GnomAD files are expected as "
            "gnomad.exomes.v4.1.sites.<chromosome>.tsv, where <chromosome> matches the input chromosome values."
            )


def main():
    parser = argparse.ArgumentParser(description="Annotate input variants with CADD, GnomAD, AlphaMissense or LCR info.")
    parser.add_argument("-i", "--input", required=True, 
                        help="Path to input file with variants.")
    parser.add_argument("-c", "--config", required=True, 
                        help="Path to YAML config file.")
    parser.add_argument("--cadd", required=False, 
                        help="Annotate file with CADD Phred scores.", 
                        default=False, action='store_true')
    parser.add_argument("--alphamissense", required=False, 
                        help="Annotate file with AlphaMissense scores.", 
                        default=False, action='store_true')
    parser.add_argument("--gnomad", required=False, 
                        help="Annotate file with GnomAD allele frequencies.", 
                        default=False, action='store_true')
    parser.add_argument("--lcr", required=False, 
                        help="Annotate file with with info whether SNP is inside low complexity region.", 
                        default=False, action='store_true')
    parser.add_argument("-o", "--output", required=False, help="Path to the output folder.")
    parser.add_argument("-f", "--output_filename", required=False, 
                        help="Name for the output file with or without extension (then same as input).")
    parser.add_argument("-p", "--populations", nargs='+', required=False, 
                        choices=GNOMAD_AF_COLUMNS,
                        default=["AF_nfe", "AF_fin"],  
                        help="List of GnomAD populations to select from. Separate multiple populations with spaces.")
    parser.add_argument("-t", "--threads", required=False, type=int, default=8,
                        help="Number of worker threads/processes for CADD, AlphaMissense and GnomAD annotations.")
                        

    args = parser.parse_args()
    logs_dir = build_logs_dir(args.input, args.output)
    timestamp = build_run_timestamp()
    setup_logger('annotator', build_log_path(logs_dir, 
                                             'gordian_annotation.log', 
                                             timestamp), logging.INFO)

    threads = args.threads
    if threads is None or threads < 1:
        logger.warning("Invalid --threads value. Using 1 thread.")
        threads = 1

    cfg = Config(args.config)
    logger.info('[✓] Configuration file loaded.')
    metadata_path = save_run_metadata(cfg, logs_dir, "gordian_annotation", timestamp)
    logger.info(f"[✓] Version metadata saved to {metadata_path}.")
    gloader = loader.GordianDataLoader(cfg)
    df = gloader.load_input_file(args.input)
    logger.info(f"[✓] Input data loaded.")

    chrom_col = cfg["chromosome"]
    pos_col = cfg["position"]
    ref_col = cfg["ref_allele"]
    alt_col = cfg["alt_allele"]
    df = _normalize_chromosomes(df, chrom_col)
    key_cols = [chrom_col, pos_col, ref_col, alt_col]
    
    manager = ResourceManager(cfg)
    
    if args.cadd:
        try:
            logger.info('Loading source files for CADD annotations.')
            cadd_path = manager.get_path('cadd_file')
            manager.require_tabix_index(cadd_path)
            df = annotate_with_cadd(df, cadd_path, chrom_col, 
                                    pos_col, ref_col, alt_col,
                                    threads=threads)
            _report_annotation_summary("CADD", df, key_cols, ["CADD", "CADD_raw"])
        except Exception as e:
            logger.error(f"Error during annotating with CADD: {e}")
            logger.warning("Skipping CADD annotations. Double-check the paths in config.yaml.")
            
    if args.alphamissense:
        try:
            logger.info('Loading source files for AlphaMissense annotations.')
            alphamissense_path = manager.get_path('alphamissense_file')
            manager.require_tabix_index(alphamissense_path)
            df = annotate_with_alphamissense(df, alphamissense_path, 
                                             chrom_col, pos_col, ref_col, alt_col,
                                             threads=threads)
            _report_annotation_summary("AlphaMissense", df, key_cols, 
                                       ["AlphaMissense_score", "AlphaMissense_class"])
        except Exception as e:
            logger.error(f"Error during annotating with AlphaMissense: {e}")
            logger.warning("Skipping AlphaMissense annotations. Double-check the paths in config.yaml.")
            
    if args.gnomad:
        try:
            logger.info('Loading source files for GnomAD annotations.')
            gnomad_dir = manager.get_path('gnomad_dir')
            _warn_missing_gnomad_files(df, gnomad_dir, chrom_col)
            df = annotate_with_gnomad(df, gnomad_dir, chrom_col, pos_col, 
                                      ref_col, alt_col, populations=args.populations,
                                      threads=threads)
            _report_annotation_summary("GnomAD", df, key_cols, args.populations)
        except Exception as e:
            logger.error(f"Error during annotating with GnomAD: {e}")
            logger.warning("Skipping GnomAD annotations. Double-check the paths in config.yaml.")
              
    if args.lcr:
        try:
            logger.info('Loading source files for LCR-based annotations.')
            lcr_tree_file = manager.get_path('lcr_tree_file')
            lcr_spec = load_resource_manifest()["resources"]["lcr"]
            lcr_tree = load_lcr_tree(
                lcr_tree_file,
                lcr_spec.get("checksum"),
                lcr_spec.get("checksum_type", "sha256"),
            )
            df = annotate_snp_in_lcr(df, lcr_tree, chrom_col, pos_col)
            _report_lcr_summary(df, key_cols)
        except Exception as e:
            logger.error(f"Error during annotating SNPs in LCR: {e}")
            logger.warning("Skipping LCR-based annotations. Double-check the paths in config.yaml.")

    saver.save_dataframe(df, args.input, args.output, args.output_filename, 
                         prefix='annotated')
    logger.info(f"[✓] Output rows: {len(df)}; unique variants: {_count_unique_variants(df, key_cols)}.")
    logger.info("[✓] Data annotated successfully.")


if __name__ == "__main__":
    main()
