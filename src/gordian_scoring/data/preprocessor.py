import re
import pandas as pd
import numpy as np


def parse_gt_alleles(value):
    """Parses a diploid GT value into two allele indexes."""
    if pd.isna(value):
        return None

    value = str(value).strip()
    if not re.fullmatch(r"\d+[\/|]\d+", value):
        return None

    return [int(part) for part in re.split(r"[\/|]", value)]


def parse_ad_values(value):
    """Parses an AD value into a list of allele depths."""
    if pd.isna(value):
        return None

    parts = str(value).strip().split(",")
    if not parts:
        return None

    values = []
    for part in parts:
        part = part.strip()
        if not re.fullmatch(r"\d+", part):
            return None
        values.append(int(part))

    return values


def parse_alt_index(value):
    """Parses one-based VCF ALT allele index if available."""
    if pd.isna(value):
        return None

    try:
        parsed_float = float(value)
    except (TypeError, ValueError):
        return None

    if not parsed_float.is_integer():
        return None

    parsed = int(parsed_float)
    return parsed if parsed >= 1 else None


def _select_alt_allele_index(row, alt_index_col: str = None):
    """Selects which AD allele index should be used for this row."""
    gt_alleles = row.get('GT_alleles')
    if not isinstance(gt_alleles, list):
        return np.nan

    configured_index = None
    if alt_index_col and alt_index_col in row.index:
        configured_index = parse_alt_index(row[alt_index_col])

    if configured_index is not None:
        return configured_index

    non_reference_alleles = [allele for allele in gt_alleles if allele != 0]
    if non_reference_alleles:
        return max(non_reference_alleles)

    return 0


def parse_genotype_columns(df: pd.DataFrame, 
                           gt_col: str,
                           alt_index_col: str = None):
    """Creates allele-specific genotype columns based on GT."""
    df = df.copy()
    df['GT_alleles'] = df[gt_col].apply(parse_gt_alleles)
    valid_gt = df['GT_alleles'].apply(lambda alleles: isinstance(alleles, list) and len(alleles) == 2)

    df['snp1'] = np.nan
    df['snp2'] = np.nan
    df.loc[valid_gt, 'snp1'] = df.loc[valid_gt, 'GT_alleles'].apply(lambda alleles: alleles[0])
    df.loc[valid_gt, 'snp2'] = df.loc[valid_gt, 'GT_alleles'].apply(lambda alleles: alleles[1])

    if str(alt_index_col) == 'None':
        alt_index_col = None
    df['alt_allele_index'] = df.apply(
        lambda row: _select_alt_allele_index(row, alt_index_col=alt_index_col),
        axis=1
    )

    def allele_specific_dosage(row):
        gt_alleles = row['GT_alleles']
        alt_index = row['alt_allele_index']
        if not isinstance(gt_alleles, list) or pd.isna(alt_index) or alt_index == 0:
            return np.nan if not isinstance(gt_alleles, list) else 0
        return gt_alleles.count(int(alt_index))

    df['Genotype'] = df.apply(allele_specific_dosage, axis=1)
    return df


def get_alt_allele_depth(df: pd.DataFrame, 
	                         ad_col: str):
    """Gets allele depth from the AD column."""
    def extract_depth(row):
        vals = parse_ad_values(row[ad_col])
        alt_index = row.get('alt_allele_index')
        if vals is None or pd.isna(alt_index):
            return np.nan

        alt_index = int(alt_index)
        if alt_index < 0 or alt_index >= len(vals):
            return np.nan

        if row.get('Genotype', np.nan) == 0:
            return 0

        return vals[alt_index]

    df['AD_Alt'] = df.apply(extract_depth, axis=1)
    return df
    
    
def annotate_status_continuous(df: pd.DataFrame, 
                               ad_col: str):
    """Creates a continuous representation of the genotype."""
    def compute_status(row):
        vals = parse_ad_values(row[ad_col])
        alt_index = row.get('alt_allele_index')
        if vals is None or pd.isna(alt_index) or pd.isna(row['Genotype']):
            return np.nan

        total = sum(vals)
        if total == 0:
            return 0

        alt_index = int(alt_index)
        if alt_index < 0 or alt_index >= len(vals) or row['Genotype'] == 0:
            return 0

        alt = int(vals[alt_index])
        return round((alt / total) * 2, 4)
    
    df['Genotype_cont'] = df.apply(compute_status, axis=1)
    return df


def set_snp_status(df: pd.DataFrame, 
                   discrete: bool):
    """Creates column Status from genotype representation that was selected by user."""
    if discrete:
        return df.rename(columns={'Genotype':'Status'})
    else:
        return df.rename(columns={'Genotype_cont':'Status'})


def set_snp_identifiers(df: pd.DataFrame, 
                        id_col: str, 
                        chrom_col: str, 
                        start_col: str,
                        ref_allele_col: str,
                        alt_allele_col: str) -> pd.DataFrame:
    """Sets several variant identifiers."""
    df['ID'] = df[id_col].fillna('ns_' + df[chrom_col] + "_" + df[start_col].astype(str))
    df['snpID'] = df['ID'] + "_" + \
            df[ref_allele_col].astype(str) + df[alt_allele_col].astype(str)
    df['ID_umap'] = df[id_col] + "_" + df[alt_allele_col].astype(str)
    return df


def map_vep_impact(df: pd.DataFrame, 
                   vep_col: str, 
                   vep_dict:dict):
    """Maps VEP impact into defined weights from config.yaml file."""
    df['VEP.Effect'] = df[vep_col].map(vep_dict).fillna(np.nan).astype(float)
    return df
    

def explode_genes(df: pd.DataFrame, 
                  gene_name_col: str, 
                  delimiter=";"):
    """Explodes the dataframe if one variant belongs to two or more genes."""
    df_expanded = df.copy()
    df_expanded[gene_name_col] = df_expanded[gene_name_col].str.split(delimiter) 
    df_expanded = df_expanded.explode(gene_name_col, ignore_index=True)
    gene_order = df_expanded.groupby('snpID')[gene_name_col].transform(lambda x:pd.factorize(x)[0])
    df_expanded['snpID'] = df_expanded['snpID'] + '_' + gene_order.astype(str)
    return df_expanded


def handle_allele_frequency(
    df: pd.DataFrame,
    gnomad_allele_freq_col: str,
    hd_allele_freq_col: str | None,
) -> pd.DataFrame:
    """Prepares allele frequency using custom AF with gnomAD as a fallback."""

    gnomad_af = df[gnomad_allele_freq_col]
    gnomad_af = gnomad_af.mask(gnomad_af.isin([".", ""]))
    gnomad_af = pd.to_numeric(gnomad_af, errors="raise")

    if hd_allele_freq_col is not None and hd_allele_freq_col != "None":
        custom_af = df[hd_allele_freq_col]
        custom_af = custom_af.mask(custom_af.isin([".", ""]))
        custom_af = pd.to_numeric(custom_af, errors="raise")

        allele_freq = custom_af.fillna(gnomad_af)
    else:
        allele_freq = gnomad_af

    df["allele_freq"] = allele_freq.fillna(0.0).astype(float)

    return df


def assign_cadd_weights(df: pd.DataFrame, 
                        cadd_col: str, 
                        CADD_THRESHOLDS: dict):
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


def assign_alpha_missense_weights(df: pd.DataFrame, 
                                  alpha_missense_col: str, 
                                  ALPHAMISSENSE_OTHER_VARIANTS: dict):
    """Assigns Alpha Missense weights based on values defined in the config.yaml file.""" 
    df['AlphaMissense_weights'] = df[alpha_missense_col].fillna(ALPHAMISSENSE_OTHER_VARIANTS['am_other_weight'])
    return df
    
    
def assign_lcr_penalty(df: pd.DataFrame, 
                       snp_in_lcr_col: str, 
                       SNP_IN_LCR_MAPPING: dict):
    """Assigns weights for SNPs inside LCR regions, as defined in the config.yaml file.""" 
    df['SNP_in_LCR'] = df[snp_in_lcr_col].map(SNP_IN_LCR_MAPPING)
    return df


def unique_snpID_assurance(df: pd.DataFrame):
    mask = df.duplicated(['Sample', 'snpID'], keep=False)
    df.attrs['duplicate_sample_snpid_rows'] = int(mask.sum())
    if not mask.any():
        df.attrs['duplicate_sample_snpid_groups'] = 0
        return df

    df.attrs['duplicate_sample_snpid_groups'] = len(
        df.loc[mask, ['Sample', 'snpID']].drop_duplicates()
    )
    n = df.groupby(['Sample', 'snpID']).cumcount()
    df.loc[mask, 'snpID'] = df.loc[mask, 'snpID'].astype(str) + '_' + n[mask].astype(str)
    return df
