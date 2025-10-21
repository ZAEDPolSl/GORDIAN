import numpy as np
import pandas as pd
from scipy.stats import rankdata
import logging
from gordian.config.logging_config import setup_logger

setup_logger('matrix_extractor', 'gordian_scoring.log', logging.INFO)
logger = logging.getLogger('matrix_extractor')

class MatrixExtractor:
    """Prepares weights as vectors or matrices for SNP importance."""
    
    def __init__(self, snpdf: pd.DataFrame, config: dict):
        self.snpdf = snpdf
        self.cfg = config
        
        
    def extract_umap_matrix(self) -> pd.DataFrame:
        matrix = self.snpdf.pivot_table(index='Sample', columns='ID_umap',
                                        values='Status', fill_value=0)
        return matrix


    def extract_snp_matrix(self) -> pd.DataFrame:
        logger.info('Extracting SNP matrix with genotype data.')
        matrix = self.snpdf.pivot_table(index='Sample', columns='snpID',
                                        values='Status', fill_value=0)
        return matrix


    def extract_snp_weights(self) -> pd.Series:
        logger.info('Extracting VEP weights.')
        weights = self.snpdf.pivot_table(index='Sample', columns='snpID',
                                         values='VEP.Effect', fill_value=np.nan)
        return weights.apply(lambda col: col.dropna().unique()[0] if len(col.dropna()) > 0 else np.nan)


    def extract_genes_for_snps(self) -> pd.Series:
        logger.info('Extracting gene names for each SNP.')
        genes = self.snpdf.pivot(index='Sample', columns='snpID', values=self.cfg['gene_name'])
        return genes.apply(lambda col: col.dropna().unique()[0] if len(col.dropna()) > 0 else np.nan)


    def extract_cadd_scores(self) -> pd.Series:
        logger.info('Extracting CADD weights.')
        scores = self.snpdf.pivot(index='Sample', columns='snpID', values='CADD_weight')
        return scores.apply(lambda col: col.dropna().unique()[0] if len(col.dropna()) > 0 else np.nan)
    
    
    def extract_alpha_missense_weights(self) -> pd.Series:
        logger.info('Extracting AlphaMissense weights.')
        scores = self.snpdf.pivot(index='Sample', columns='snpID', values='AlphaMissense_weights')
        return scores.apply(lambda col: col.dropna().unique()[0] if len(col.dropna()) > 0 else np.nan)


    def check_if_snp_in_lcr(self) -> pd.DataFrame:
        logger.info('Extracting weights based on SNP presence within LCR.')
        lcrs = self.snpdf.pivot(index='Sample', columns='snpID', values='SNP_in_LCR')
        return lcrs.apply(lambda col: col.dropna().unique()[0] if len(col.dropna()) > 0 else np.nan)


    def extract_allele_frequency(self) -> pd.DataFrame:
        logger.info('Extracting allele frequency matrix.')
        af = self.snpdf.pivot(index='Sample', columns='snpID', values='allele_freq')
        return 1 - af.fillna(0)


    def extract_allele_depth(self) -> pd.DataFrame:
        logger.info('Extracting normalized allele depth matrix.')
        allele = self.snpdf.pivot_table(index='Sample', columns='snpID', values='AD_Alt',
                                        fill_value=np.nan).fillna(0)
        max_val = self.cfg['allele_depth_max']
        saturated = allele.where(allele <= max_val, max_val)
        saturated = saturated.where(saturated >= 0.1, 0.1)
        log_vals = np.log10(saturated)

        norm_vals = log_vals.apply(
            lambda row: self._normalize_percentile_per_patient(row, scale=True),
            axis=1
        )
        return pd.DataFrame(norm_vals.tolist(), index=log_vals.index, columns=log_vals.columns)


    @staticmethod
    def _normalize_percentile_per_patient(row: pd.Series, scale=False, binning=0) -> np.ndarray:
        ranks = rankdata(row, method='average')
        percentiles = (ranks - 0.5) / len(row)
        if scale:
            percentiles = (percentiles - np.min(percentiles)) / (np.max(percentiles) - np.min(percentiles))
        if binning in [5, 10]:
            percentiles = np.floor(percentiles * 100 / binning) * binning / 100
        return percentiles

