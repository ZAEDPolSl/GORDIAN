import numpy as np
import pandas as pd
from pathlib import Path


class ResourceManager:
    """Checks paths and the existance of databases for gene scoring.
    Prepares databases for gene scoring."""
    
    def __init__(self, resource_config: dict):
        self.resource_config = resource_config


    def get_path(self, key: str, must_exist: bool = True) -> Path:
        """Returns path to the specified resource.

        Args:
            key (str): name of the resource: 'gnomad_dir', 'cadd_file', 'alphamissense_file',
                       'ensembl_file' or 'lcr_tree_file'.
            must_exist (bool, optional): if the file must exist. Defaults to True.

        Raises:
            FileNotFoundError: if the resource does not exist.

        Returns:
            Path: path to the resource.
        """        
        path = Path(self.resource_config[key]).expanduser().resolve()
        if must_exist and not path.exists():
            raise FileNotFoundError(f"[ResourceManager] File or folder not found: {path}")
        
        return path


    def require(self, *keys: str):
        """Validates the existence of required paths.
        """
        for key in keys:
            self.get_path(key, must_exist=True)


    @staticmethod
    def require_tabix_index(path: Path):
        """Validates the existence of a tabix index for bgzipped resources.
        """
        path = Path(path)
        index_tbi = Path(str(path) + ".tbi")
        index_csi = Path(str(path) + ".csi")
        if not index_tbi.exists() and not index_csi.exists():
            raise FileNotFoundError(
                f"[ResourceManager] Tabix index not found for {path}. "
                f"Expected {index_tbi} or {index_csi}"
            )


    def list_all(self):
        """Returns all registered paths as Path.
        """
        return {k: Path(v).expanduser().resolve() for k, v in self.resource_config.items()}
    
    
    def prepare_ensembl_df(self):
        ensembl_path = self.get_path('ensembl_file')
        ensembl_genes = pd.read_csv(ensembl_path, sep='\t')
        ensembl_genes['exons_length'] = ensembl_genes['exons_length'].fillna(0)
        gene_lengths_ensembl = ensembl_genes['exons_length'].values
        non_zero_mean = gene_lengths_ensembl[gene_lengths_ensembl != 0].mean()
        ensembl_genes["exons_length"] = ensembl_genes["exons_length"].replace(0, non_zero_mean)
        ensembl_genes['exons_length_log'] = ensembl_genes['exons_length'].apply(
            lambda x: np.log10(x))
        return ensembl_genes
    
    
    def extract_pseudogenes(self, ensembl_genes, gene_id_format):
        """Extracts preudogenes from ensembl file."""
        pseudogenes = ensembl_genes.loc[
            ensembl_genes['is_pseudogene']==True, 
            gene_id_format].unique().tolist()
        return pseudogenes
    
    
    def extract_protein_coding(self, ensembl_genes, gene_id_format):
        """Extracts protein-coding genes from ensembl file."""
        protein_coding = ensembl_genes.loc[
            ensembl_genes['biotype'] == 'protein_coding']
        #remove short uncharacterized proteins (<116)
        protein_coding_genes = protein_coding.loc[protein_coding['exons_length']>116, 
                                                  gene_id_format].unique().tolist()
        return protein_coding_genes
