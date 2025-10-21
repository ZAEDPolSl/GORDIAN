import pandas as pd
from pathlib import Path
from gordian.data import preprocessor as pr
import warnings
warnings.filterwarnings('ignore')


class GordianDataLoader:
    """Loads input file and prepares columns for gene scoring."""
    
    def __init__(self, config: dict):
        self.config = config.to_dict()
        self.required = self.config['required_columns']
        self.additional = self.config['additional_columns']
        self.options = self.config['options']
        
    @staticmethod
    def load_input_file(path: str) -> pd.DataFrame:
        """Loads input file in .txt, .tsv or .csv format.

        Args:
            path (str): path to the input file

        Raises:
            FileNotFoundError: if the file does not exist or the path is wrong
            ValueError: if the file has wrong format

        Returns:
            pd.DataFrame: loaded input file as pandas dataframe.
        """  
              
        path = Path(path)
        if not path.exists():
            raise FileNotFoundError(f"[DataLoader] File does not exist: {path}")

        ext = path.suffix.lower()
        if ext == '.csv':
            df = pd.read_csv(path)
        elif ext in ['.tsv', '.txt']:
            df = pd.read_csv(path, sep='\t')
        else:
            raise ValueError(f"[DataLoader] Wrong file format: {ext}. Allowed formats: .csv, .tsv, .txt")
        return df
    
    
    def prepare(self, df: pd.DataFrame) -> pd.DataFrame:
        """Prepares input data for gene scoring. 
        It includes transforming values and adding new columns.

        Args:
            df (pd.DataFrame): loaded input file as pandas dataframe

        Returns:
            pd.DataFrame: preprocessed data as pandas dataframe.
        """        
        df = pr.remove_with_vep_impact(df, self.required['vep_impact'], 
                                       self.config['vep_mapping'])
        df = pr.remove_intronic_variants(df, self.required['gene_func'], 
                                         self.options['remove_intronic'])
        df = pr.remove_missing_genotypes(df, self.required['genotype'])
        df = pr.dataframe_cleanup(df, [self.required['sample_id'], self.required['variant_id']])
        df = pr.parse_genotype_columns(df, self.required['genotype'])
        df = pr.get_alt_allele_depth(df, self.required['allele_depth'])
        df = pr.annotate_status_continuous(df, self.required['allele_depth'])
        df = pr.set_snp_status(df, self.options['discrete_genotype'])
        df = pr.filter_status(df)
        df = pr.set_snp_identifiers(df, self.required['variant_id'],
                                    self.required['chromosome'], self.required['position'])
        df = pr.map_vep_impact(df, self.required['vep_impact'], self.config['vep_mapping'])
        df = pr.clean_gene_names(df, self.required['gene_name'])
        df = pr.explode_genes(df, self.required['gene_name'])
        df = pr.handle_allele_frequency(df, self.required['gnomad_af'],
                                        self.additional['custom_af'])
        df = df.rename(columns={self.required['sample_id']:'Sample'})
        df = pr.assign_cadd_weights(df, self.required['cadd_score'], 
                                    self.config['cadd_thresholds'])
        df = pr.assign_alpha_missense_weights(df, self.required['alpha_missense'], 
                                              self.config['alpha_missense_fillvalue'])
        df = pr.assign_lcr_penalty(df, self.required['snp_in_lcr'], 
                                   self.config['snp_in_lcr_mapping'])
        df = df.drop_duplicates()
        return df
