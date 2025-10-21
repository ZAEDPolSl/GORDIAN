# Default column names
REQUIRED_COLUMNS = {
    "sample_id": "Sample",
    "gene_name": "Gene_name",
    "genotype": "GT",
    "allele_depth": "AD",
    "vep_impact": "VEP.Impact",
    "variant_id": "ID",
    "chromosome": "Chromosome",
    "position": "Start_Position",
    "ref_allele": "Reference_Allele",
    "alt_allele": "Allele",
    "gene_func": "Func.refGene",
    "cadd_score": "CADD",
    "snp_in_lcr": "SNP_in_LCR",
    "gnomad_af": "AF_nfe",
    "alpha_missense": "AlphaMissense_score"
}

# Additional column names
ADDITIONAL_COLUMNS = {
    "custom_af": "AF_HD"
}

# VEP mapping
VEP_IMPACT_MAPPING = {
    "MODIFIER": 0,
    "LOW": 1,
    "MODERATE": 2,
    "HIGH": 3
}

# CADD thresholds
CADD_THRESHOLDS = {
    "low": 20,
    "high": 30,
    "scores": [1, 2, 3]
}

# Alpha Missense value for other variants
ALPHAMISSENSE_OTHER_VARIANTS = {
    "am_other_weight": 0.34
}

# Default scoring options
DEFAULT_SCORING_OPTIONS = {
    "use_allele_frequency": True,
    "use_allele_depth": True,
    "allele_depth_max": 20,
    "use_gene_length": True,
    "use_lcr_gene_fraction": False,
    "use_entropy": True,
    "discrete_genotype": False,
    "remove_intronic": False,
    "remove_pseudogenes": True,
    "only_protein_coding": True
}

# SNP in LCR mapping
SNP_IN_LCR_MAPPING = {
    True: 0.34,
    False: 1
}

