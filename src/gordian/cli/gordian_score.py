import os
import argparse
import logging
import pandas as pd
from pathlib import Path
from gordian.data import loader, saver
from gordian.config.config_loader import Config
from gordian.resources.manager import ResourceManager
from gordian.scoring.gordian_scorer import GordianGeneScorer
from gordian.scoring.utils import *
import logging
from gordian.config.logging_config import setup_logger

setup_logger('gordian_scorer', 'gordian_scoring.log', logging.INFO)
logger = logging.getLogger('gordian_scorer')

def main():
    parser = argparse.ArgumentParser(description="GORDIAN - Compute gene-level scoring for each observation.")
    parser.add_argument("-i", "--input", required=True, 
                        help="Path to annotated input file with variants per observation.")
    parser.add_argument("-c", "--config", required=True, 
                        help="Path to YAML config file.")
    parser.add_argument("-o", "--output", required=False, help="Path to the output folder.")
    
    args = parser.parse_args()

    try:
        cfg = Config(args.config)
        logger.info('[✓] Configuration file loaded.')
    
        gordian_loader = loader.GordianDataLoader(cfg)
        data_raw = gordian_loader.load_input_file(args.input)
        logger.info(f"[✓] Input data loaded.")
        
        data = gordian_loader.prepare(data_raw)
        # data = data.loc[data['allele_freq']<0.03] ###################################
        logger.info('Data has been prepared.')
        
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
    
        # Run scoring
        gordian = GordianGeneScorer(cfg, ensembl_genes, data, gene_id_format=gene_name_format)
        snp_matrix_umap, stats_per_gene, scores_per_patient, _ = gordian.compute_scoring()
        
        # Saving
        saver.save_dataframe(stats_per_gene, args.input, args.output, prefix='stats_per_gene', index=True)
        logger.info(f"[✓] Saved statistics per gene.")
        saver.save_dataframe(snp_matrix_umap, args.input, args.output, prefix='snp_matrix', index=True)
        logger.info(f"[✓] Saved SNP matrix.")
        saver.save_dataframe(scores_per_patient, args.input, args.output, prefix='gordian_scoring', index=True)
        logger.info(f"[✓] Saved GORDIAN scoring.")
        
    except Exception as e:
        logger.error(e)
    
    
if __name__ == "__main__":
    main()