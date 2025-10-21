import pandas as pd
import numpy as np


def remove_with_vep_impact(df: pd.DataFrame, vep_col: str, vep_dict:dict) -> pd.DataFrame:
    """Removes variants with specific VEP impact, indicated in the config.yaml file with weight 0."""
    result = '|'.join([k for k, v in vep_dict.items() if v == 0])
    if result == '':
        return df
    df = df[~df[vep_col].str.contains(
        result, 
        case=False, 
        na=False)]
    return df


def remove_intronic_variants(df: pd.DataFrame, gene_func_col: str, 
                             remove_intronic: bool) -> pd.DataFrame:
    """Removes intronic variants."""
    if remove_intronic:
        df = df[~df[gene_func_col].str.contains('intron', case=False, na=False)]
    return df


def remove_missing_genotypes(df: pd.DataFrame, gt_col: str):
    """Removes missing genotypes - makes sure the genotype column is complete."""
    df = df[df[gt_col].notna()]
    return df


def dataframe_cleanup(df: pd.DataFrame, subset: list):
    """Removes duplicates based on subset of columns."""
    return df.drop_duplicates(subset=subset)


def parse_genotype_columns(df: pd.DataFrame, gt_col: str) -> pd.DataFrame:
    """Creates a column 'Genotype' with values 0, 1 or 2 depending on the GT column."""
    df[['snp1', 'snp2']] = df[gt_col].str.split('[|/]', expand=True).astype(int)
    df['Genotype'] = np.select(
        [(df['snp1'] == df['snp2']) & (df['snp2']!=0), df['snp1'] != df['snp2'], 
         df['snp2'] == 0], [2, 1, 0],
        default=np.nan
    )
    return df


def get_alt_allele_depth(df: pd.DataFrame, ad_col: str) -> pd.DataFrame:
    """Gets allele depth from the AD column."""
    df['AD_Alt'] = df.apply(lambda row: int(row[ad_col].split(',')[row['snp2']]), axis=1)
    return df
    
    
def annotate_status_continuous(df: pd.DataFrame, ad_col: str) -> pd.DataFrame:
    """Creates a continuous representation of the genotype."""
    def compute_status(row):
        vals = [int(v) for v in row[ad_col].split(',')]
        total = sum(vals)
        if total == 0:
            return 0
        alt = int(vals[row['snp2']])
        return round((alt / total if row['Genotype'] != 0 else (total - alt) / total) * 2, 4)
    
    df['Genotype_cont'] = df.apply(compute_status, axis=1)
    return df


def set_snp_status(df: pd.DataFrame, discrete: bool):
    """Creates column Status from genotype representation that was selected by user."""
    if discrete:
        return df.rename(columns={'Genotype':'Status'})
    else:
        return df.rename(columns={'Genotype_cont':'Status'})
    
    
def filter_status(df: pd.DataFrame):
    """Filters out rows with no mutation."""
    return df.loc[df['Status'] != 0.0]


def set_snp_identifiers(df: pd.DataFrame, id_col: str, 
                                 chrom_col: str, start_col: str):
    """Sets several variant identifiers."""
    df['ID'] = df[id_col].fillna('ns_' + df[chrom_col] + "_" + df[start_col].astype(str))
    df['snpID'] = df['ID'] + "_" + \
            df['snp1'].astype(str) + df['snp2'].astype(str)
    df['ID_umap'] = df[id_col] + "_" + df['snp2'].astype(str)
    return df


def map_vep_impact(df: pd.DataFrame, vep_col: str, vep_dict:dict):
    """Maps VEP impact into defined weights from config.yaml file."""
    df['VEP.Effect'] = df[vep_col].map(vep_dict).fillna(np.nan).astype(float)
    return df
    
    
def clean_gene_names(df: pd.DataFrame, gene_name_col: str):
    """Cleans gene names."""
    df[gene_name_col] = df[gene_name_col].apply(lambda x: change_gene_name(x))
    return df


def change_gene_name(gene_name: str) -> str:
    """Corrects gene names."""
    gene_name_corrected = gene_name.replace('\\x3b',';')
    return gene_name_corrected
    
    
def explode_genes(df: pd.DataFrame, gene_name_col: str, delimiter=";"):
    """Explodes the dataframe if one variant belongs to two or more genes."""
    df_expanded = df.copy()
    df_expanded[gene_name_col] = df_expanded[gene_name_col].str.split(delimiter) 
    df_expanded = df_expanded.explode(gene_name_col, ignore_index=True)
    gene_order = df_expanded.groupby('snpID')[gene_name_col].transform(lambda x:pd.factorize(x)[0])
    df_expanded['snpID'] = df_expanded['snpID'] + '_' + gene_order.astype(str)
    return df_expanded


def handle_allele_frequency(df: pd.DataFrame, gnomad_allele_freq_col: str, hd_allele_freq_col: str):
    """Prepares allele frequency column."""
    df[gnomad_allele_freq_col].replace('.',np.nan, inplace=True)
    if hd_allele_freq_col != 'None':
        df['allele_freq'] = df[hd_allele_freq_col]
        df['allele_freq'] = df['allele_freq'].fillna(df[gnomad_allele_freq_col])
    else:
        df['allele_freq'] = df[gnomad_allele_freq_col]
    df['allele_freq'].fillna(0, inplace=True) 
    df['allele_freq'] = df['allele_freq'].astype('float')
    return df


def assign_cadd_weights(df: pd.DataFrame, cadd_col: str, CADD_THRESHOLDS: dict):
    """Assigns CADD weights based on thresholds defined in the config.yaml file.""" 
    df['CADD_weight'] = np.select(
        [
            df[cadd_col] < CADD_THRESHOLDS['low'],
            (df[cadd_col] >= CADD_THRESHOLDS['low']) & (df[cadd_col] <= CADD_THRESHOLDS['high']),
            df[cadd_col] > CADD_THRESHOLDS['high']
        ],
        CADD_THRESHOLDS['scores'],
        default=CADD_THRESHOLDS['scores'][0]
    )
    return df


def assign_alpha_missense_weights(df: pd.DataFrame, alpha_missense_col, ALPHAMISSENSE_OTHER_VARIANTS: dict):
    """Assigns Alpha Missense weights based on values defined in the config.yaml file.""" 
    df['AlphaMissense_weights'] = df[alpha_missense_col].fillna(ALPHAMISSENSE_OTHER_VARIANTS['am_other_weight'])
    return df
    
    
def assign_lcr_penalty(df: pd.DataFrame, snp_in_lcr_col: str, SNP_IN_LCR_MAPPING: dict):
    """Assigns weights for SNPs inside LCR regions, as defined in the config.yaml file.""" 
    df['SNP_in_LCR'] = df[snp_in_lcr_col].map(SNP_IN_LCR_MAPPING)
    return df

