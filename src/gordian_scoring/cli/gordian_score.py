import argparse
import logging
import sys
import pandas as pd
from gordian_scoring.data import loader, saver
from gordian_scoring.config.config_loader import Config
from gordian_scoring.resources.manager import ResourceManager
from gordian_scoring.scoring.gordian_scorer import GordianGeneScorer
from gordian_scoring.scoring.utils import *
from gordian_scoring.config.logging_config import (
    setup_logger, build_logs_dir, build_run_timestamp,
    build_log_path, save_config_snapshot
)
from gordian_scoring.config.run_metadata import save_run_metadata


logger = logging.getLogger('gordian_scorer')


def _count_unique_variants(df: pd.DataFrame, cfg: Config):
    key_cols = [cfg['chromosome'], cfg['position'], cfg['ref_allele'], cfg['alt_allele']]
    if not all(col in df.columns for col in key_cols):
        return None
    return len(df[key_cols].drop_duplicates())


def _log_data_summary(label: str, df: pd.DataFrame, cfg: Config):
    sample_col = 'Sample' if 'Sample' in df.columns else cfg['sample_id']
    gene_col = cfg['gene_name']

    samples = df[sample_col].nunique(dropna=True) if sample_col in df.columns else "NA"
    genes = df[gene_col].nunique(dropna=True) if gene_col in df.columns else "NA"
    variants = _count_unique_variants(df, cfg)
    variants = "NA" if variants is None else variants

    logger.info(
        f"{label}: rows={len(df)}, samples={samples}, "
        f"unique_variants={variants}, genes={genes}."
    )


def _check_non_empty(df: pd.DataFrame, label: str):
    if df.empty:
        raise ValueError(f"No data left after {label}. Check input data and filtering options.")


def main():
    parser = argparse.ArgumentParser(description="GORDIAN - Compute gene-level scoring for each observation.")
    parser.add_argument("-i", "--input", required=True, 
                        help="Path to annotated input file with variants per observation.")
    parser.add_argument("-c", "--config", required=True, 
                        help="Path to YAML config file.")
    parser.add_argument("-o", "--output", required=False, help="Path to the output folder.")
    
    args = parser.parse_args()
    logs_dir = build_logs_dir(args.input, args.output)
    timestamp = build_run_timestamp()
    log_path = build_log_path(logs_dir, 'gordian_scoring.log', timestamp)
    setup_logger('gordian_scorer', log_path, logging.INFO)
    setup_logger('matrix_extractor', log_path, logging.INFO)
    setup_logger('scoring_engine', log_path, logging.INFO)

    try:
        cfg = Config(args.config)
        logger.info('[✓] Configuration file loaded.')
        config_snapshot = save_config_snapshot(cfg, logs_dir, "gordian_scoring", timestamp)
        logger.info(f"[✓] Config snapshot saved to {config_snapshot}.")
        metadata_path = save_run_metadata(cfg, logs_dir, "gordian_scoring", timestamp)
        logger.info(f"[✓] Version metadata saved to {metadata_path}.")
    
        gordian_loader = loader.GordianDataLoader(cfg)
        data_raw = gordian_loader.load_input_file(args.input)
        logger.info(f"[✓] Input data loaded.")
        _check_non_empty(data_raw, "loading input data")
        _log_data_summary("Raw data summary", data_raw, cfg)
        
        data = gordian_loader.prepare(data_raw)
        logger.info('Data has been prepared.')
        _check_non_empty(data, "initial scoring preprocessing")
        _log_data_summary("Prepared data summary", data, cfg)

        duplicated_rows = data.attrs.get('duplicate_sample_snpid_rows', 0)
        if duplicated_rows:
            duplicated_groups = data.attrs.get('duplicate_sample_snpid_groups', "NA")
            logger.warning(
                f"Detected {duplicated_rows} duplicated Sample/snpID rows "
                f"in {duplicated_groups} groups during preprocessing. "
                "They were assigned unique internal SNP identifiers before scoring."
            )
        
        manager = ResourceManager(cfg)
        ensembl_genes = manager.prepare_ensembl_df()
        gene_name_format = detect_gene_id_format(data, cfg['gene_name'])
        
        pseudo = manager.extract_pseudogenes(ensembl_genes, gene_name_format)
        coding = manager.extract_protein_coding(ensembl_genes, gene_name_format)
        
        logger.info('Precomputed stats loaded.')
        
        logger.info(f'Raw data shape: {data_raw.shape}.')
        data = remove_pseudogenes(data, cfg['gene_name'], pseudo, cfg['remove_pseudogenes'])
        data = filter_protein_coding(data, cfg['gene_name'], coding, cfg['only_protein_coding'])
        logger.info(f'Preprocessed data shape: {data.shape}.')
        _check_non_empty(data, "pseudogene/protein-coding filters")
        _log_data_summary("Filtered data summary", data, cfg)
    
        # Run scoring
        gordian = GordianGeneScorer(cfg, ensembl_genes, data, gene_id_format=gene_name_format)
        _, _, scores_per_patient, _ = gordian.compute_scoring()
        
        # Saving - main output files
        saver.save_dataframe(scores_per_patient, args.input, args.output, prefix='gordian_scoring', index=True)
        logger.info(f"[✓] Saved GORDIAN scoring.\n")
        
    except Exception as e:
        logger.exception(f"Critical error during GORDIAN scoring: {e}")
        sys.exit(1)
    
    
if __name__ == "__main__":
    main()
