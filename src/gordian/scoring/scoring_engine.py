import pandas as pd
import logging
from gordian.config.logging_config import setup_logger

setup_logger('scoring_engine', 'gordian_scoring.log', logging.INFO)
logger = logging.getLogger('scoring_engine')

class GeneScoringEngine:
    """Converts SNP-level importances into gene-level scoring.
    """
    def __init__(
        self,
        gene_id_format: str,
        snp_matrix_filled: pd.DataFrame,
        snp_genes_vector: pd.Series,
        score_modifiers: dict,
        ensembl_genes: pd.DataFrame,
        get_gene_feature_fn: callable
    ):
        
        self.gene_id_format = gene_id_format
        self.snp_matrix_filled = snp_matrix_filled
        self.snp_genes_vector = snp_genes_vector
        self.ensembl_genes = ensembl_genes
        self.use_gene_length = score_modifiers["use_gene_length"]
        self.use_lcr_fraction = score_modifiers["use_lcr_fraction"]
        self.use_entropy = score_modifiers["use_entropy"]
        self.get_gene_feature_fn = get_gene_feature_fn


    def compute(self):
        """Computes gene-level scores based on complete SNP and gene information.
        
        Returns:
        - stats_per_gene: dataframe with gene-level information
        - scores_per_patient: patient-level, gene-level dataframe
        """
        initial_scores = self._aggregate_snp_importances()

        logger.info('Preparing gene-level statistics.')
        stats_per_gene = self._prepare_gene_level_stats(initial_scores)
        
        logger.info('Finalizing scores at the patient level.')
        scores_per_patient = self._finalize_patient_scores(initial_scores, 
                                                           stats_per_gene)
        return stats_per_gene, scores_per_patient


    def _aggregate_snp_importances(self) -> pd.DataFrame:
        """Aggregates SNP importances for each gene as a sum.

        Returns:
            pd.DataFrame: dataframe with raw gene scores.
        """
        logger.info('Converting SNP-level importances to initial gene-level scores.')
        genes = list(self.snp_genes_vector.values)
        unique_genes = list(set(genes))
        score_df = pd.DataFrame(0, index=self.snp_matrix_filled.index, columns=unique_genes)

        for gene in unique_genes:
            cols = [col for col in self.snp_matrix_filled.columns if self.snp_genes_vector[col] == gene]
            if cols:
                gene_matrix = self.snp_matrix_filled[cols]
                score_df[gene] = gene_matrix.sum(axis=1)

        self.score_df = score_df
        return score_df

    def _prepare_gene_level_stats(self, score_df: pd.DataFrame) -> pd.DataFrame:
        """Prepares gene length, local entropy and LCR fraction for gene-level scores."""
        logger.info('Calculating the average gene importance.')
        gene_avg = score_df.sum() / (score_df > 0).sum() # non-zero average
        scores = pd.DataFrame(gene_avg.fillna(0), columns=["gene_average_importance"])

        if self.use_gene_length:
            logger.info('Preparing gene length normalization.')
            # 3.65 - median of the distribution
            scores["gene_length_norm"] = scores.apply(
                lambda x: 3.65 / self.get_gene_feature_fn(self.ensembl_genes, 
                                                          x.name, 
                                                          self.gene_id_format, 
                                                          "exons_length_log"),
                axis=1
            )

        if self.use_lcr_fraction:
            logger.info('Preparing LCR fraction normalization.')
            scores["LCR_fraction_norm"] = scores.apply(
                lambda x: 1 - self.get_gene_feature_fn(self.ensembl_genes, 
                                                       x.name, 
                                                       self.gene_id_format, 
                                                       "exon_lcr_frac"),
                axis=1
            )

        if self.use_entropy:
            logger.info('Preparing local entropy normalization.')
            scores["local_entropy"] = scores.apply(
                lambda x: self.get_gene_feature_fn(self.ensembl_genes, 
                                                   x.name, 
                                                   self.gene_id_format, 
                                                   "exon_lowest_entropy"),
                axis=1
            )

        scores["n_observations"] = (score_df > 0).sum()
        return scores


    def _finalize_patient_scores(self, score_df: pd.DataFrame, 
                                 stats_per_gene: pd.DataFrame) -> pd.DataFrame:
        """Finalize per patient scores

        Args:
            score_df (pd.DataFrame): dataframe with aggregated SNP importances per observation.
            stats_per_gene (pd.DataFrame): dataframe with per gene informations.

        Returns:
            pd.DataFrame: final per patient and per gene scores.
        """
        patient_scores = score_df.copy()

        if self.use_gene_length:
            logger.info('Scores normalized based on gene length.')
            patient_scores = patient_scores * stats_per_gene["gene_length_norm"]
        if self.use_lcr_fraction:
            logger.info('Scores normalized based on LCR fraction.')
            patient_scores = patient_scores * stats_per_gene["LCR_fraction_norm"]
        if self.use_entropy:
            logger.info('Scores normalized based on local entropy.')
            patient_scores = patient_scores * stats_per_gene["local_entropy"]

        return patient_scores
