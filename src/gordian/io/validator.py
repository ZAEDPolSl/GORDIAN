import re
import pandas as pd


class DataFormatChecker():
    """Checks if the input file has all required columns in appropriate format."""
    
    missing_column_message = '✗ - Missing column!'
    everything_ok_message = '✓'
    
    ADVICE_MAP = {
        "cadd_score": "Run `gordian-annotate` with --cadd to add the missing column or add CADD Phred scores before using GORDIAN.",
        "snp_in_lcr": "Run `gordian-annotate` with --lcr to add the missing column.",
        "gnomad_af": "Run `gordian-annotate` with --gnomad to add the missing column or add GnomAD allele frequency before using GORDIAN.",
        "alpha_missense": "Run `gordian-annotate` with --alphamissense to add the missing column or add AlphaMissense scores before using GORDIAN."
    }
    
    def __init__(self, df: pd.DataFrame, config:dict):
        self.df = df
        self.config = config
        
    def run_validation(self):
        print('\nRunning data validation.')
        self.validate_required_columns()
        print('Checking formats of required columns.\n')
        self.validate_data_format()
        self.validate_additional_columns()
        
        
    def validate_required_columns(self) -> bool:
        print("\n[i] Required columns status:")
        cfg_dict = self.config.to_dict()
        missing_columns = []
        for key, col in cfg_dict['required_columns'].items():
            if col not in self.df.columns:
                missing_columns.append(key)

        if not missing_columns:
            print("[✓] All required columns are included in the input file.")
            return True

        print("[✗] Missing/invalid required columns:")
        for col in missing_columns:
            advice = self.ADVICE_MAP.get(col, "Add/check the missing column before running GORDIAN.")
            print(f"  - {col} → {advice}")
        print("[i] Tip: double-check that all columns are specified in the config.yaml file and that they match your data.\n")
        return False


    def validate_additional_columns(self) -> None:
        print("\n[i] Additional columns status:")
        cfg_dict = self.config.to_dict()
        for key, col in cfg_dict['additional_columns'].items():
            if col is None:
                print(f"  - {key} : [✗] Empty column. Will not be used during gene scoring.")
            elif col in self.df.columns:
                print(f"  - {key}={col} : [✓] Column will be used in scoring.")
            else:
                print(f"  - {key}={col} : [✗] Missing/invalid column.")
        print('[i] Note: Additional columns are optional, only used if specified.')
    
    def validate_data_format(self):
        print(f"Sample names (field 'sample_id'): {self._check_sample_ids()}")
        print(f"Gene names (field 'gene_name'): {self._check_gene_name()}")
        print(f"Genotype (field 'genotype'): {self._check_genotype()}")
        print(f"Allele depth (field 'allele_depth'): {self._check_allele_depth()}")
        print(f"VEP impact (field 'vep_impact'): {self._check_vep_impact()}")
        print(f"Variant IDs (field 'variant_id'): {self._check_variant_id()}")
        print(f"Chromosome (field 'chromosome'): {self._check_chromosome()}")
        print(f"Start position (field 'position'): {self._check_start_position()}")
        # TODO: gene function, ref allele, alt allele
        print(f"CADD Phred scores (field 'cadd_score'): {self._check_cadd_scores()}")
        print(f"AlphaMissense scores (field 'alpha_missense'): {self._check_alpha_missense_scores()}")
        print(f"SNP in LCR info (field 'snp_in_lcr'): {self._check_snp_in_lcr()}")
        print(f"GnomAD allele frequency (field 'gnomad_af'): {self._check_gnomad_af()}")
        
        #TODO: custom af if exists, ensembl id

    def _check_genotype(self):
        # GT: genotype should be e.g. '0/1', '1|1'
        if self.config['genotype'] in self.df.columns:
            pattern = re.compile(r'^[0-9][\/|][0-9]$')
            valid = self.df[self.config['genotype']].dropna().astype(str).apply(
                lambda x: bool(pattern.match(x))).all()
            if valid:
                return self.everything_ok_message
            else:
                '[!] Invalid format (expected e.g. "0/1" or "0|1")'
        return self.missing_column_message
        
    def _check_allele_depth(self):
        # AD: allele depth should be two integers separated by comma, e.g. '33,0'
        if self.config['allele_depth'] in self.df.columns:
            pattern = re.compile(r'^\d+,\d+$')
            valid = self.df[self.config['allele_depth']].dropna().astype(str).apply(
                lambda x: bool(pattern.match(x))).all()
            if valid:
                return self.everything_ok_message
            else:
                return '[!] Invalid format (expected e.g. "33,0")'
        return self.missing_column_message
        
    def _check_cadd_scores(self):
        # CADD: should be numeric
        if self.config['cadd_score'] in self.df.columns:
            valid = pd.to_numeric(self.df[self.config['cadd_score']], errors='coerce').notnull().all()
            if valid:
                return self.everything_ok_message
            else:
                return '[!] Invalid numeric value'
        return self.missing_column_message
    
    def _check_alpha_missense_scores(self):
        # AlphaMissense: should be numeric
        if self.config['alpha_missense'] in self.df.columns:
            valid = pd.to_numeric(self.df[self.config['alpha_missense']], errors='coerce').notnull().all()
            if valid:
                return self.everything_ok_message
            else:
                return '[!] Invalid numeric value'
        return self.missing_column_message

    def _check_chromosome(self):
        # Chromosome: should be 'chr1' to 'chr22', 'chrX', 'chrY'
        if self.config['chromosome'] in self.df.columns:
            pattern = re.compile(r'^chr(\d{1,2}|X|Y)$')
            valid = self.df[self.config['chromosome']].dropna().astype(str).apply(
                lambda x: bool(pattern.match(x))).all()
            if valid:
                return self.everything_ok_message
            else:
                return '[!] Invalid chromosome format (expected e.g. chr1, chrX)'
        return self.missing_column_message

    def _check_start_position(self):
        # Start_Position: should be integer
        if self.config['position'] in self.df.columns:
            valid = pd.to_numeric(self.df[self.config['position']], errors='coerce').notnull().all()
            if valid:
                return self.everything_ok_message
            else:
                return '[!] Invalid or missing numeric Start Position'
        return self.missing_column_message

    def _check_snp_in_lcr(self):
        # SNP_in_LCR: should be boolean or 0/1
        if self.config['snp_in_lcr'] in self.df.columns:
            valid = self.df[self.config['snp_in_lcr']].dropna().astype(str).isin(['True', 'False','TRUE', 'FALSE', '0', '1']).all()
            if valid:
                return self.everything_ok_message
            else:
                return '[!] Invalid boolean indicator'
        return self.missing_column_message
    
    def _check_gnomad_af(self):
        # AF_nfe: should be numeric (allele frequency)
        if self.config['gnomad_af'] in self.df.columns:
            valid = pd.to_numeric(self.df[self.config['gnomad_af']], errors='coerce').dropna().between(0, 1).all()
            if valid:
                return self.everything_ok_message
            else:
                return f'[!] GnomAD allele frequency should be a float between 0 and 1'
        return self.missing_column_message

    def _check_vep_impact(self):
        # VEP.Impact: should only contain allowed values
        if self.config['vep_impact'] in self.df.columns:
            allowed = {'MODIFIER', 'LOW', 'MODERATE', 'HIGH'}
            invalid_values = set(self.df[self.config['vep_col']].dropna().unique()) - allowed
            if not invalid_values:
                return self.everything_ok_message
            else:
                return f'[!] Unexpected values in VEP.Impact: {invalid_values}'
        return self.missing_column_message
    
    def _check_gene_name(self):
        # Gene_name: should be string and non-empty
        if self.config['gene_name'] in self.df.columns:
            valid = self.df[self.config['gene_name']].dropna().astype(str).apply(
                lambda x: isinstance(x, str) and x.strip() != '').all()
            if valid:
                return self.everything_ok_message
            else:
                return '[!] Invalid or empty gene_name'
        return self.missing_column_message
    
    def _check_sample_ids(self):
        # Sample ID: should be string and non-empty
        if self.config['sample_id'] in self.df.columns:
            valid = self.df[self.config['sample_id']].dropna().astype(str).apply(
                lambda x: isinstance(x, str) and x.strip() != '').all()
            if valid:
                return self.everything_ok_message
            else:
                return '[!] Invalid or empty sample_id'
        return self.missing_column_message
        
    def _check_variant_id(self):
        # ID: should start with 'rs'
        if self.config['variant_id'] in self.df.columns:
            valid = self.df[self.config['variant_id']].dropna().astype(str).apply(lambda x: x.startswith('rs')).all()
            if valid:
                return self.everything_ok_message
            else:
                return '[!] Invalid ID (should start with "rs")'
        return self.missing_column_message
