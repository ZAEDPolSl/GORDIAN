import logging

import pandas as pd

from gordian_scoring.scoring.matrix_extractor import MatrixExtractor
from gordian_scoring.scoring.scoring_engine import GeneScoringEngine
from gordian_scoring.scoring.utils import get_gene_feature

logger = logging.getLogger("gordian_scorer")

USE_LCR_GENE_FRACTION = False
USE_ENTROPY = True


class GordianGeneScorer:
    """Computes gene-level scores based on SNP info."""

    def __init__(
        self,
        cfg: dict,
        ensembl_genes: pd.DataFrame,
        snpdf: pd.DataFrame,
        gene_id_format: str = "hgnc_symbol",
    ):
        self.cfg = cfg
        self.ensembl_genes = ensembl_genes
        self._snpdf = snpdf

        self.use_gene_length = cfg["use_gene_length"]
        self.use_lcr_fraction = USE_LCR_GENE_FRACTION
        self.use_entropy = USE_ENTROPY

        self.gene_id_format = gene_id_format
        self.extractor = MatrixExtractor(self._snpdf, self.cfg)

    def compute_scoring(self):
        """Computes gene scores."""
        try:
            logger.info("Gene scoring calculation has started.")
            self._check_unique_sample_snpid()
            (
                self.snp_matrix_umap,
                self.snp_matrix_filled,
                self.snp_allele,
                self.snp_weights_vector,
                self.snp_genes_vector,
                self.snp_afreq,
                self.cadd_vector,
                self.lcr_vector,
                self.alpha_missense,
            ) = self.extract_matrices()
            logger.info("All SNP weight matrices have been successfully extracted.")

            logger.info("Calculating the SNP importance scores.")
            self._apply_weights()

            logger.info("Aggregating SNP data for each gene.")
            self.scores_per_gene, scores_per_patient = self._compute_scores()
            logger.info("[OK] Gene score calculation is complete.")

            return self.snp_matrix_umap, self.scores_per_gene, scores_per_patient, self._snpdf
        except Exception as e:
            logger.error(f"Error during calculating gene scoring: {e}")
            logger.warning("[!] Gene score calculation failed.")
            raise

    def _check_unique_sample_snpid(self):
        """Checks whether each sample/SNP pair is unique before pivoting."""
        mask = self._snpdf.duplicated(["Sample", "snpID"], keep=False)
        if mask.any():
            n_rows = int(mask.sum())
            n_groups = len(self._snpdf.loc[mask, ["Sample", "snpID"]].drop_duplicates())
            raise ValueError(
                f"Detected {n_rows} rows in {n_groups} duplicated Sample/snpID groups. "
                "SNP identifiers must be unique per sample before scoring."
            )

    def extract_matrices(self):
        """Extracts weights for each SNP"""
        snp_matrix_umap = self.extractor.extract_umap_matrix()
        snp_matrix_filled = self.extractor.extract_snp_matrix()
        snp_weights_vector = self.extractor.extract_snp_weights()
        snp_genes_vector = self.extractor.extract_genes_for_snps()
        snp_af_filled = self.extractor.extract_allele_frequency()
        cadd_vector = self.extractor.extract_cadd_scores()
        snp_in_lcr_matrix = self.extractor.check_if_snp_in_lcr()
        snp_allele = self.extractor.extract_allele_depth()
        alpha_missense = self.extractor.extract_alpha_missense_weights()

        return (
            snp_matrix_umap,
            snp_matrix_filled,
            snp_allele,
            snp_weights_vector,
            snp_genes_vector,
            snp_af_filled,
            cadd_vector,
            snp_in_lcr_matrix,
            alpha_missense,
        )

    def _apply_weights(self):
        """Multiplies weights for each SNP for the SNP importance score."""
        cols = self.snp_matrix_filled.columns
        matrix = self.snp_matrix_filled.values  # shape: (n_samples, n_snps)

        # Vectors of SNP weights (VEP, CADD, AlphaMissense, SNP in LCR)
        vep = self.snp_weights_vector.loc[cols].values
        cadd = self.cadd_vector.loc[cols].values
        lcr = self.lcr_vector.loc[cols].values
        alpha_missense = self.alpha_missense[cols].values

        # allele frequency and allele depth matrices
        af = self.snp_afreq.loc[:, cols].values
        ad = self.snp_allele.loc[:, cols].values

        # Multiply vectors and matrices
        multiplier = vep * cadd * lcr * af * ad * alpha_missense

        # Multiply by genotypes
        matrix_weighted = matrix * multiplier  # [np.newaxis, :]

        self.snp_matrix_filled = pd.DataFrame(
            matrix_weighted, index=self.snp_matrix_filled.index, columns=cols
        )

    def _compute_scores(self):
        """Converts SNP-level importances to gene-level scoring."""

        modifiers = {
            "use_gene_length": self.use_gene_length,
            "use_lcr_fraction": self.use_lcr_fraction,
            "use_entropy": self.use_entropy,
        }

        engine = GeneScoringEngine(
            gene_id_format=self.gene_id_format,
            snp_matrix_filled=self.snp_matrix_filled,
            snp_genes_vector=self.snp_genes_vector,
            score_modifiers=modifiers,
            ensembl_genes=self.ensembl_genes,
            get_gene_feature_fn=get_gene_feature,
        )
        return engine.compute()
