import re
import pandas as pd


def dataframe_cleanup(df: pd.DataFrame, 
                      subset: list):
    """Removes duplicates based on subset of columns."""
    return df.drop_duplicates(subset=subset)


def remove_intronic_variants(df: pd.DataFrame, 
                             gene_func_col: str, 
                             remove_intronic: bool):
    """Removes intronic variants."""
    if remove_intronic:
        df = df[~df[gene_func_col].str.contains('intron', case=False, na=False)]
    return df


def remove_missing_genotypes(df: pd.DataFrame, 
                             gt_col: str):
    """Removes missing genotypes - makes sure the genotype column is complete."""
    df = df[df[gt_col].notna()]
    return df


def remove_with_vep_impact(df: pd.DataFrame, 
                           vep_col: str, 
                           vep_dict:dict):
    """Removes variants with specific VEP impact, indicated in the config.yaml file with weight 0."""
    result = '|'.join([k for k, v in vep_dict.items() if v == 0])
    if result == '':
        return df
    df = df[~df[vep_col].str.contains(
        result, 
        case=False, 
        na=False)]
    return df


def filter_out_based_on_MAF(df: pd.DataFrame, 
                            MAF_thr: float):
    """Filters out variants with allele frequency < MAF_threshold."""
    if str(MAF_thr) != 'None':
        df = df.loc[df['allele_freq'] < MAF_thr]
    return df


def filter_status(df: pd.DataFrame):
    """Filters out rows with no mutation."""
    return df.loc[df['Status'].notna() & (df['Status'] != 0.0)]


def clean_gene_names(df: pd.DataFrame, 
                     gene_name_col: str):
    """Cleans gene names."""
    df[gene_name_col] = df[gene_name_col].apply(lambda x: change_gene_name(x))
    return df


def change_gene_name(gene_name: str):
    """Unifies separators between gene names."""
    s = str(gene_name).strip()

    s = s.replace("\\x3b", ";")
    # ; , | / \ -> ;
    s = re.sub(r"\s*(?:;|,|\||/|\\\\)\s*", ";", s)
    # ;; -> ;
    s = re.sub(r";{2,}", ";", s)
    # remove additional spaces
    s = re.sub(r"\s*;\s*", ";", s).strip("; ")
    return s


def normalize_missing_in_column(df: pd.DataFrame,
                                column: str,
                                extra_tokens: set[str],
                                missing_value=pd.NA):
    """Unifies the missing value indicators in a column."""
    missing_tokens = {
        ".", "", " ", "  ", "na", "n/a", "nan", "none", "<na>", "null",
        "nil", "missing", "unknown", "undefined", "?", "-", "--"
    }
    if extra_tokens is not None:
        missing_tokens |= {str(x).strip().casefold() for x in extra_tokens}
    s = df[column]
    def is_missing_value(x) -> bool:
        if pd.isna(x):
            return True
        if isinstance(x, str):
            normalized = x.strip().casefold()
            return normalized in missing_tokens or normalized == ""
        return False
    mask = s.map(is_missing_value)
    df[column] = s.mask(mask, missing_value)
    return df[column]


def normalize_missing_in_all_columns(df: pd.DataFrame,
                                     extra_tokens: set[str] = None,
                                     missing_value=pd.NA):
    """Runs normalize_missing_in_column() for all columns in a dataframe."""
    for col in df.columns:
        normalize_missing_in_column(
            df=df,
            column=col,
            extra_tokens=extra_tokens,
            missing_value=missing_value,
        )
    return df
