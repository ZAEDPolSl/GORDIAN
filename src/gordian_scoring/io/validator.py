import re
from pathlib import Path
from typing import ClassVar

import pandas as pd


class DataFormatChecker:
    """Checks if the input file has all required columns in appropriate format."""

    missing_column_message = "✗ - Missing column!"
    everything_ok_message = "✓"
    missing_tokens: ClassVar[set[str]] = {
        "",
        ".",
        "na",
        "n/a",
        "nan",
        "none",
        "<na>",
        "null",
        "nil",
        "missing",
        "unknown",
        "undefined",
        "?",
        "-",
        "--",
    }

    ADVICE_MAP: ClassVar[dict[str, str]] = {
        "cadd_score": "Run `gordian-annotate` with --cadd to add the missing column or add CADD Phred scores before using GORDIAN.",
        "snp_in_lcr": "Run `gordian-annotate` with --lcr to add the missing column.",
        "gnomad_af": "Run `gordian-annotate` with --gnomad to add the missing column or add GnomAD allele frequency before using GORDIAN.",
        "alpha_missense": "Run `gordian-annotate` with --alphamissense to add the missing column or add AlphaMissense scores before using GORDIAN.",
    }

    def __init__(self, df: pd.DataFrame, config: dict):
        self.df = df
        self.config = config
        self.validation_results = self._empty_validation_results()
        self._report_lines = []
        self._missing_required_fields = set()

    def run_validation(self, report_path: str | None = None):
        self.validation_results = self._empty_validation_results()
        self._report_lines = []
        self._missing_required_fields = set()

        self._emit("\nRunning data validation.")
        self.validate_required_columns()
        self._emit("\nChecking formats of required columns:\n")
        self.validate_data_format()
        self.validate_additional_columns()
        self._emit("\nChecking formats of additional columns:\n")
        self.validate_data_format_additional()
        self._emit_validation_summary()

        if report_path:
            self._emit(f"\n[i] Validation report saved to: {report_path}")
            self._write_report(report_path)

        return self.validation_results

    @staticmethod
    def _empty_validation_results():
        return {
            "errors": [],
            "warnings": [],
            "info": [],
            "ok": [],
        }

    def _emit(self, message: str = ""):
        print(message)
        self._report_lines.append(message)

    def _write_report(self, report_path: str):
        report_path = Path(report_path)
        report_path.parent.mkdir(parents=True, exist_ok=True)
        report_path.write_text("\n".join(self._report_lines) + "\n", encoding="utf-8")

    def _classify_message(self, message: str):
        if message == self.everything_ok_message or message.startswith("[✓]"):
            return "ok"
        if message.startswith(("✗", "[✗]")):
            return "errors"
        if message.startswith("[!]"):
            return "warnings"
        return "info"

    def _record_result(self, field: str, message: str):
        bucket = self._classify_message(message)
        self.validation_results[bucket].append(
            {
                "field": field,
                "message": message,
            }
        )

    def _emit_check(self, label: str, field: str, message: str):
        if not (message == self.missing_column_message and field in self._missing_required_fields):
            self._record_result(field, message)
        self._emit(f"{label}: {message}")

    def _emit_validation_summary(self):
        self._emit("\nValidation summary:")
        self._emit(f"Errors: {len(self.validation_results['errors'])}")
        self._emit(f"Warnings: {len(self.validation_results['warnings'])}")
        self._emit(f"Info: {len(self.validation_results['info'])}")
        self._emit(f"OK checks: {len(self.validation_results['ok'])}")

    def validate_required_columns(self):
        self._emit("\n[i] Required columns status:")
        cfg_dict = self.config.to_dict()
        missing_columns = []
        for key, col in cfg_dict["required_columns"].items():
            if col not in self.df.columns:
                missing_columns.append(key)
        self._missing_required_fields = set(missing_columns)

        if not missing_columns:
            message = "[✓] All required columns are included in the input file."
            self._record_result("required_columns", message)
            self._emit(message)
            return True

        self._emit("[✗] Missing/invalid required columns:")
        for col in missing_columns:
            advice = self.ADVICE_MAP.get(
                col, "Add/check the missing column before running GORDIAN."
            )
            message = f"Missing required column '{col}'. {advice}"
            self._record_result(col, f"[✗] {message}")
            self._emit(f"  - {col} → {advice}")
        self._emit(
            "[i] Tip: double-check that all columns are specified in the config.yaml file and that they match your data.\n"
        )
        return False

    def validate_additional_columns(self):
        self._emit("\n[i] Additional columns status:")
        cfg_dict = self.config.to_dict()
        for key, col in cfg_dict["additional_columns"].items():
            if str(col) == "None":
                if key == "alt_index":
                    message = "[!] Not specified. Multiallelic variants may have ambiguous allele-specific AD selection."
                else:
                    message = "[i] Not specified. Will not be used during gene scoring."
                self._record_result(key, message)
                self._emit(f"  - {key} : {message}")
            elif col in self.df.columns:
                if key == "alt_index":
                    message = "[✓] Column is specified and will be used to select allele-specific AD values."
                else:
                    message = "[✓] Column is specified therefore will be used in scoring."
                self._record_result(key, message)
                self._emit(f" - {key}={col} : {message}")
            else:
                if key == "alt_index":
                    message = "[!] Missing/invalid optional column. Multiallelic variants may have ambiguous allele-specific AD selection."
                else:
                    message = "[!] Missing/invalid optional column."
                self._record_result(key, message)
                self._emit(f"  - {key}={col} : {message}")
        self._emit("[i] Note: Additional columns are optional, only used if specified.")

    def validate_data_format(self):
        self._emit_check("Sample names (field 'sample_id')", "sample_id", self._check_sample_ids())
        self._emit_check("Gene names (field 'gene_name')", "gene_name", self._check_gene_name())
        self._emit_check("Genotype (field 'genotype')", "genotype", self._check_genotype())
        self._emit_check(
            "Allele depth (field 'allele_depth')", "allele_depth", self._check_allele_depth()
        )
        self._emit_check(
            "Allelic complexity", "allelic_complexity", self._check_allelic_complexity()
        )
        self._emit_check("VEP impact (field 'vep_impact')", "vep_impact", self._check_vep_impact())
        self._emit_check("Variant IDs (field 'variant_id')", "variant_id", self._check_variant_id())
        self._emit_check("Chromosome (field 'chromosome')", "chromosome", self._check_chromosome())
        self._emit_check(
            "Start position (field 'position')", "position", self._check_start_position()
        )
        self._emit_check(
            "CADD Phred scores (field 'cadd_score')", "cadd_score", self._check_cadd_scores()
        )
        self._emit_check(
            "AlphaMissense scores (field 'alpha_missense')",
            "alpha_missense",
            self._check_alpha_missense_scores(),
        )
        self._emit_check(
            "SNP in LCR info (field 'snp_in_lcr')", "snp_in_lcr", self._check_snp_in_lcr()
        )
        self._emit_check(
            "GnomAD allele frequency (field 'gnomad_af')", "gnomad_af", self._check_gnomad_af()
        )

    def validate_data_format_additional(self):
        self._emit_check(
            "Custom allele frequency (field 'custom_af')", "custom_af", self._check_custom_af()
        )
        self._emit_check(
            "ALT allele index (field 'alt_index')", "alt_index", self._check_alt_index()
        )
        self._emit_check("Gene function (field 'gene_func')", "gene_func", self._check_gene_func())

    def _is_missing_value(self, value):
        if pd.isna(value):
            return True
        return str(value).strip().casefold() in self.missing_tokens

    def _summarize_invalid_values(self, series: pd.Series, invalid_mask: pd.Series):
        invalid = series[invalid_mask]
        if invalid.empty:
            return ""

        summaries = []
        for value, group in invalid.groupby(invalid.astype(str).str.strip(), dropna=False):
            rows = ", ".join(str(idx) for idx in group.index.tolist()[:5])
            suffix = "" if len(group) <= 5 else ", ..."
            summaries.append(f'"{value}" (n={len(group)}; rows: {rows}{suffix})')
        return "; ".join(summaries)

    def _parse_gt_alleles(self, value):
        if self._is_missing_value(value):
            return None

        value = str(value).strip()
        if not re.fullmatch(r"\d+[\/|]\d+", value):
            return None

        return [int(part) for part in re.split(r"[\/|]", value)]

    def _parse_ad_values(self, value):
        if self._is_missing_value(value):
            return None

        parts = str(value).strip().split(",")
        if not parts:
            return None

        values = []
        for part in parts:
            part = part.strip()
            if self._is_missing_value(part) or not re.fullmatch(r"\d+", part):
                return None
            values.append(int(part))

        return values

    def _check_numeric_values(self, col: str, description: str):
        if col not in self.df.columns:
            return self.missing_column_message

        series = self.df[col]
        missing_mask = series.map(self._is_missing_value)
        if missing_mask.all():
            return f'[!] Entire column "{col}" is empty or contains only missing values.'

        numeric = pd.to_numeric(series.mask(missing_mask), errors="coerce")
        invalid_mask = numeric.isna() & ~missing_mask
        if not invalid_mask.any():
            return self.everything_ok_message

        details = self._summarize_invalid_values(series, invalid_mask)
        return f"[!] Invalid numeric values in {description}. Missing values are allowed. Values: {details}"

    def _check_frequency_values(self, col: str, description: str):
        if col not in self.df.columns:
            return self.missing_column_message

        series = self.df[col]
        missing_mask = series.map(self._is_missing_value)
        if missing_mask.all():
            return f'[!] Entire column "{col}" is empty or contains only missing values.'

        numeric = pd.to_numeric(series.mask(missing_mask), errors="coerce")
        invalid_mask = (numeric.isna() | ~numeric.between(0, 1, inclusive="both")) & ~missing_mask
        if not invalid_mask.any():
            return self.everything_ok_message

        details = self._summarize_invalid_values(series, invalid_mask)
        return f"[!] {description} should be a float between 0 and 1. Missing values are allowed. Values: {details}"

    def _variant_key_columns(self):
        key_cols = [
            self.config["chromosome"],
            self.config["position"],
            self.config["ref_allele"],
            self.config["alt_allele"],
        ]
        if all(col in self.df.columns for col in key_cols):
            return key_cols

        variant_id_col = self.config["variant_id"]
        if variant_id_col in self.df.columns:
            return [variant_id_col]

        return []

    def _check_allelic_complexity(self):
        gt_col = self.config["genotype"]
        ad_col = self.config["allele_depth"]
        key_cols = self._variant_key_columns()

        if gt_col not in self.df.columns or ad_col not in self.df.columns:
            return "[i] Cannot summarize allelic complexity because GT or AD column is missing."
        if not key_cols:
            return "[i] Cannot summarize allelic complexity because variant identifier columns are missing."

        tmp = self.df[key_cols + [gt_col, ad_col]].copy()

        def classify_group(group):
            has_valid_evidence = False
            for _, row in group.iterrows():
                gt_alleles = self._parse_gt_alleles(row[gt_col])
                ad_values = self._parse_ad_values(row[ad_col])
                if gt_alleles is None and ad_values is None:
                    continue

                has_valid_evidence = True
                if gt_alleles is not None and max(gt_alleles) > 1:
                    return "multiallelic"
                if ad_values is not None and len(ad_values) > 2:
                    return "multiallelic"

            return "biallelic" if has_valid_evidence else "unknown"

        classifications = tmp.groupby(key_cols, dropna=False, sort=False).apply(classify_group)
        counts = classifications.value_counts()
        total = len(classifications)
        biallelic = int(counts.get("biallelic", 0))
        multiallelic = int(counts.get("multiallelic", 0))
        unknown = int(counts.get("unknown", 0))

        return (
            "[i] Unique variant allelic complexity: "
            f"total={total}, biallelic={biallelic}, "
            f"multiallelic={multiallelic}, unknown={unknown}."
        )

    def _check_genotype(self):
        # GT: genotype must be a diploid genotype in format '0/1', '1|1' etc.
        col = self.config["genotype"]
        if col not in self.df.columns:
            return self.missing_column_message

        series = self.df[col]
        if series.map(self._is_missing_value).all():
            return f'[!] Entire column "{col}" is empty or contains only missing values.'

        mask_valid = series.apply(lambda x: self._parse_gt_alleles(x) is not None)

        if mask_valid.all():
            return self.everything_ok_message

        details = self._summarize_invalid_values(series, ~mask_valid)
        return (
            "[!] Invalid or ambiguous genotype format detected. Expected diploid GT such as "
            + f'"0/1", "1|1" or "1/2". Values: {details}. These rows should be reviewed before scoring.'
        )

    def _check_allele_depth(self):
        # AD: allele depth should be comma-separated integers and match GT allele indexes.
        col = self.config["allele_depth"]

        if col not in self.df.columns:
            return self.missing_column_message

        series = self.df[col]
        if series.map(self._is_missing_value).all():
            return f'[!] Entire column "{col}" is empty or contains only missing values.'

        parsed_ad = series.apply(self._parse_ad_values)
        invalid_ad_mask = parsed_ad.isna()

        too_short_records = {}
        gt_col = self.config["genotype"]
        if gt_col in self.df.columns:
            for idx, ad_values in parsed_ad.items():
                if ad_values is None:
                    continue

                gt_alleles = self._parse_gt_alleles(self.df.loc[idx, gt_col])
                if gt_alleles is None:
                    continue

                expected_count = max(max(gt_alleles) + 1, 2)
                found_count = len(ad_values)
                if found_count < expected_count:
                    key = (
                        str(self.df.loc[idx, gt_col]).strip(),
                        str(self.df.loc[idx, col]).strip(),
                        expected_count,
                        found_count,
                    )
                    too_short_records.setdefault(key, []).append(idx)

        if not invalid_ad_mask.any() and not too_short_records:
            return self.everything_ok_message

        messages = []
        if invalid_ad_mask.any():
            details = self._summarize_invalid_values(series, invalid_ad_mask)
            messages.append(
                "[!] Invalid AD format. Expected comma-separated non-negative integers, "
                f'e.g. "33,5". Values: {details}.'
            )

        if too_short_records:
            details = []
            for (gt, ad, expected_count, found_count), rows_list in too_short_records.items():
                rows = ", ".join(str(idx) for idx in rows_list[:5])
                suffix = "" if len(rows_list) <= 5 else ", ..."
                details.append(
                    f'GT="{gt}", AD="{ad}" (expected {expected_count} values, '
                    f"found {found_count}; rows: {rows}{suffix})"
                )
            messages.append(
                "[!] AD does not contain enough fields for GT allele indexes. "
                'Extra AD fields are allowed. For GT "1/2" AD must have at least 3 values; '
                'for GT "1/6" AD must have at least 7 values. Values: ' + "; ".join(details) + "."
            )

        return " ".join(messages)

    def _check_cadd_scores(self):
        # CADD score should be numeric, can have some nan values
        col = self.config["cadd_score"]
        return self._check_numeric_values(col, "CADD Phred scores")

    def _check_alpha_missense_scores(self):
        # AM score should be numeric, can have some nan values
        col = self.config["alpha_missense"]
        return self._check_numeric_values(col, "AlphaMissense scores")

    def _check_chromosome(self):
        # Chromosome: supports 1-22, X, Y with or without chr prefix.
        col = self.config["chromosome"]
        if col not in self.df.columns:
            return self.missing_column_message

        series = self.df[col]
        if series.map(self._is_missing_value).all():
            return f'[!] Entire column "{col}" is empty or contains only missing values'

        pattern = re.compile(r"^(?:chr)?(?:[1-9]|1\d|2[0-2]|X|Y)$", flags=re.IGNORECASE)
        mask_valid = ~series.map(self._is_missing_value) & series.astype(str).str.strip().apply(
            lambda x: bool(pattern.fullmatch(x))
        )

        if mask_valid.all():
            return self.everything_ok_message

        details = self._summarize_invalid_values(series, ~mask_valid)
        return (
            "[!] Invalid chromosome format. Expected 1-22, X, Y, chr1-chr22, chrX or chrY. "
            + f"Values: {details}"
        )

    def _check_start_position(self):
        # Start_Position: must be integer, no missing or dot values allowed
        col = self.config["position"]

        if col not in self.df.columns:
            return self.missing_column_message

        series = self.df[col]
        if series.isna().all() or (series.astype(str).str.strip().isin(["", "."])).all():
            return f'[!] Entire column "{col}" is empty or contains only missing values'

        numeric = pd.to_numeric(series, errors="coerce")
        valid_mask = numeric.notna() & (numeric % 1 == 0)

        if valid_mask.all():
            return self.everything_ok_message
        invalid_idx = (~valid_mask).idxmax()
        bad_value = self.df.loc[invalid_idx, col]

        return (
            "[!] Invalid or missing numeric Start Position (must be integer, no empty or dot values). "
            + f'Invalid value example: row {invalid_idx}; {col} value "{bad_value}"'
        )

    def _check_snp_in_lcr(self):
        # SNP_in_LCR: should be boolean or 0/1
        if self.config["snp_in_lcr"] in self.df.columns:
            valid = (
                self.df[self.config["snp_in_lcr"]]
                .dropna()
                .astype(str)
                .isin(["True", "False", "TRUE", "FALSE", "0", "1"])
                .all()
            )
            if valid:
                return self.everything_ok_message
            else:
                return "[!] Invalid boolean indicator"
        return self.missing_column_message

    def _check_gnomad_af(self):
        # gnomad_af: should be numeric (allele frequency)
        col = self.config["gnomad_af"]
        return self._check_frequency_values(col, "GnomAD allele frequency")

    def _check_vep_impact(self):
        # VEP.Impact: must contain only allowed values, no missing or dot placeholders
        col = self.config["vep_impact"]
        if col not in self.df.columns:
            return self.missing_column_message

        allowed = {"MODIFIER", "LOW", "MODERATE", "HIGH"}
        series = self.df[col]

        if series.isna().all() or (series.astype(str).str.strip().isin(["", "."])).all():
            return "[!] Entire column is empty or contains only missing values"

        series_clean = series.astype(str).str.strip()
        invalid_mask = series_clean.isin(["", ".", "nan", "None"]) | (~series_clean.isin(allowed))

        if not invalid_mask.any():
            return self.everything_ok_message
        invalid_idx = invalid_mask.idxmax()
        bad_value = series.loc[invalid_idx]

        return (
            f"[!] Invalid value detected in VEP.Impact (allowed values: {sorted(allowed)}). "
            + f'Invalid value example: row {invalid_idx}; {col} value "{bad_value}"'
        )

    def _check_gene_name(self):
        # Gene_name: must be non-empty string, no dots or missing values allowed
        col = self.config["gene_name"]
        if col not in self.df.columns:
            return self.missing_column_message

        series = self.df[col]
        if series.isna().all() or (series.astype(str).str.strip().isin(["", "."])).all():
            return f'[!] Entire column "{col}" is empty or contains only missing values'

        mask_valid = (
            series.notna()
            & (series.astype(str).str.strip() != "")
            & (series.astype(str).str.strip() != ".")
        )

        if mask_valid.all():
            return self.everything_ok_message
        invalid_idx = (~mask_valid).idxmax()
        bad_value = self.df.loc[invalid_idx, col]

        return (
            "[!] Invalid or empty Gene name detected (values must be non-empty strings). "
            + f'Invalid value example: row {invalid_idx}; {col} value "{bad_value}"'
        )

    def _check_sample_ids(self):
        # Sample ID: should be string and non-empty
        col = self.config["sample_id"]
        if col not in self.df.columns:
            return self.missing_column_message
        series = self.df[col]

        if series.isna().all() or (series.astype(str).str.strip() == "").all():
            return "[!] Entire column is empty or contains only missing values"

        pattern = re.compile(r"^[A-Za-z0-9].*|^.$")

        def is_valid(x):
            if pd.isna(x):
                return False
            x = str(x).strip()
            if x == "":
                return False
            if re.fullmatch(r"^[\W_]+$", x):
                return False
            return bool(pattern.match(x))

        mask_valid = series.apply(is_valid)

        if mask_valid.all():
            return self.everything_ok_message
        invalid_idx = (~mask_valid).idxmax()
        bad_value = self.df.loc[invalid_idx, col]
        return (
            "[!] Invalid or empty Sample ID detected (must be non-empty, contain at least one alphanumeric character, "
            + "and not consist solely of special symbols). "
            + f'Invalid value example: row {invalid_idx}; {col} value "{bad_value}"'
        )

    def _check_variant_id(self):
        col = self.config["variant_id"]
        if col not in self.df.columns:
            return self.missing_column_message

        series = self.df[col]
        missing_mask = series.map(self._is_missing_value)
        if missing_mask.all():
            return "[!] Entire column is empty or contains only missing values. GORDIAN will try to derive variant IDs from coordinates."

        non_empty = series[~missing_mask].astype(str).str.strip()
        starts_with_rs = non_empty.str.startswith("rs", na=False)
        messages = []

        if not starts_with_rs.any():
            messages.append(
                "No rsID identifiers detected. Custom variant identifiers are allowed, "
                "but they should uniquely and consistently identify variants."
            )
        elif not starts_with_rs.all():
            custom_count = int((~starts_with_rs).sum())
            messages.append(
                f"Detected {custom_count} non-rsID identifier values. Custom identifiers are allowed, "
                "but they should uniquely and consistently identify variants."
            )

        if missing_mask.any():
            messages.append(
                f"Detected {int(missing_mask.sum())} missing variant ID values. "
                "GORDIAN will try to derive IDs from chromosome and position for those rows."
            )

        key_cols = [
            self.config["chromosome"],
            self.config["position"],
            self.config["ref_allele"],
            self.config["alt_allele"],
        ]
        if all(key_col in self.df.columns for key_col in key_cols):
            tmp = self.df.loc[~missing_mask, [col] + key_cols].copy()
            tmp[col] = tmp[col].astype(str).str.strip()
            conflicting_ids = []
            for id_value, group in tmp.drop_duplicates().groupby(col, sort=False):
                if len(group[key_cols].drop_duplicates()) > 1:
                    conflicting_ids.append(str(id_value))

            if conflicting_ids:
                examples = ", ".join(conflicting_ids[:5])
                suffix = "" if len(conflicting_ids) <= 5 else ", ..."
                messages.append(
                    f"Detected IDs assigned to more than one variant coordinate/allele: {examples}{suffix}."
                )

        if not messages:
            return self.everything_ok_message

        return "[!] " + " ".join(messages)

    def _check_custom_af(self):
        # custom_af: should be numeric (allele frequency)
        col = self.config["custom_af"]
        if str(col) == "None":
            return "[i] Not specified. GnomAD allele frequency will be used."

        if col not in self.df.columns:
            return "[!] Custom allele frequency column is specified in config but missing from input data."

        return self._check_frequency_values(col, "Custom allele frequency")

    def _count_rows_with_multiallelic_evidence(self) -> int:
        gt_col = self.config["genotype"]
        ad_col = self.config["allele_depth"]
        multiallelic_mask = pd.Series(False, index=self.df.index)

        if gt_col in self.df.columns:

            def gt_is_multiallelic(value) -> bool:
                alleles = self._parse_gt_alleles(value)
                return alleles is not None and max(alleles) > 1

            multiallelic_mask |= self.df[gt_col].apply(gt_is_multiallelic)

        if ad_col in self.df.columns:

            def ad_is_multiallelic(value) -> bool:
                ad_values = self._parse_ad_values(value)
                return ad_values is not None and len(ad_values) > 2

            multiallelic_mask |= self.df[ad_col].apply(ad_is_multiallelic)

        return int(multiallelic_mask.sum())

    def _check_alt_index(self):
        col = self.config["alt_index"]
        multiallelic_rows = self._count_rows_with_multiallelic_evidence()
        warning = (
            "Without this column, GORDIAN will infer the allele index from GT. "
            "For multiallelic variants, allele-specific AD selection may be ambiguous."
        )

        if str(col) == "None":
            if multiallelic_rows:
                return f"[!] Not specified. Detected {multiallelic_rows} rows with multiallelic GT/AD evidence. {warning}"
            return f"[!] Not specified. {warning}"

        if col not in self.df.columns:
            return f'[!] ALT allele index column "{col}" is specified in config but missing from input data. {warning}'

        series = self.df[col]
        missing_mask = series.map(self._is_missing_value)
        if missing_mask.all():
            return f'[!] Entire column "{col}" is empty or contains only missing values. {warning}'

        numeric = pd.to_numeric(series.mask(missing_mask), errors="coerce")
        invalid_mask = (numeric.isna() | (numeric % 1 != 0) | (numeric < 1)) & ~missing_mask

        messages = []
        if missing_mask.any():
            details = self._summarize_invalid_values(series, missing_mask)
            messages.append(f"Missing ALT allele index values detected. Values: {details}.")

        if invalid_mask.any():
            details = self._summarize_invalid_values(series, invalid_mask)
            messages.append(
                "Invalid ALT allele index values detected. Expected positive integers matching VCF ALT allele numbers "
                f"(1 for first ALT allele, 2 for second ALT allele, etc.). Values: {details}."
            )

        ad_col = self.config["allele_depth"]
        if ad_col in self.df.columns:
            too_short_records = {}
            valid_index_mask = ~missing_mask & ~invalid_mask
            for idx, alt_index in numeric[valid_index_mask].items():
                ad_values = self._parse_ad_values(self.df.loc[idx, ad_col])
                if ad_values is None:
                    continue

                alt_index = int(alt_index)
                expected_count = alt_index + 1
                found_count = len(ad_values)
                if found_count < expected_count:
                    key = (
                        str(self.df.loc[idx, col]).strip(),
                        str(self.df.loc[idx, ad_col]).strip(),
                        expected_count,
                        found_count,
                    )
                    too_short_records.setdefault(key, []).append(idx)

            if too_short_records:
                details = []
                for (
                    alt_index,
                    ad,
                    expected_count,
                    found_count,
                ), rows_list in too_short_records.items():
                    rows = ", ".join(str(idx) for idx in rows_list[:5])
                    suffix = "" if len(rows_list) <= 5 else ", ..."
                    details.append(
                        f'ALT index="{alt_index}", AD="{ad}" (expected {expected_count} values, '
                        f"found {found_count}; rows: {rows}{suffix})"
                    )
                messages.append(
                    "AD does not contain enough fields for the configured ALT allele index. Values: "
                    + "; ".join(details)
                    + "."
                )

        if messages:
            return "[!] " + " ".join(messages)

        return self.everything_ok_message

    def _check_gene_func(self):
        col = self.config["gene_func"]
        remove_intronic = self.config["remove_intronic"]

        if str(col) == "None":
            if remove_intronic:
                return "[✗] Required when remove_intronic=true, but gene_func is not specified in config."
            return (
                "[i] Not specified. Intronic variants will not be removed based on gene function."
            )

        if col not in self.df.columns:
            if remove_intronic:
                return "[✗] Missing column. Required when remove_intronic=true."
            return "[!] Gene function column is specified in config but missing from input data."

        series = self.df[col]
        if series.map(self._is_missing_value).all():
            return f'[!] Entire column "{col}" is empty or contains only missing values.'

        missing_mask = series.map(self._is_missing_value)
        if missing_mask.any():
            details = self._summarize_invalid_values(series, missing_mask)
            return "[!] Missing gene function values detected. Values: " + details

        return self.everything_ok_message
