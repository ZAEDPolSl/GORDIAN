import yaml

from gordian_scoring.config.defaults import *

REMOVED_SCORING_OPTIONS = {"use_lcr_gene_fraction", "use_entropy"}


class Config:
    def __init__(self, config_path: str | None = None):
        """Config file loader from specified path. Must be .yaml format."""
        # 1. Load default params
        self.required_columns = REQUIRED_COLUMNS.copy()
        self.additional_columns = ADDITIONAL_COLUMNS.copy()
        self.vep_mapping = VEP_IMPACT_MAPPING.copy()
        self.cadd_thresholds = CADD_THRESHOLDS.copy()
        self.alpha_missense_fillvalue = ALPHAMISSENSE_OTHER_VARIANTS.copy()
        self.options = DEFAULT_SCORING_OPTIONS.copy()
        self.snp_in_lcr_mapping = SNP_IN_LCR_MAPPING.copy()
        self.resource_paths = {}

        # 2. If user specified different params - load them
        if config_path:
            self._load_user_config(config_path)

    def to_dict(self):
        """Changes Config object into dictionary."""
        return {
            "required_columns": self.required_columns,
            "additional_columns": self.additional_columns,
            "vep_mapping": self.vep_mapping,
            "cadd_thresholds": self.cadd_thresholds,
            "resource_paths": self.resource_paths,
            "options": self.options,
            "snp_in_lcr_mapping": self.snp_in_lcr_mapping,
            "alpha_missense_fillvalue": self.alpha_missense_fillvalue,
        }

    def _load_user_config(self, path: str):
        """Loads user config and updates default values."""
        with open(path) as f:
            user_cfg = yaml.safe_load(f) or {}

        self.required_columns.update(user_cfg.get("required_columns", {}))
        self.additional_columns.update(user_cfg.get("additional_columns", {}))
        self.vep_mapping.update(user_cfg.get("vep_mapping", {}))
        self.cadd_thresholds.update(user_cfg.get("cadd_thresholds", {}))
        self.alpha_missense_fillvalue.update(user_cfg.get("alpha_missense_other_variants", {}))
        self.resource_paths.update(user_cfg.get("resources", {}))
        user_options = user_cfg.get("options", {}) or {}
        self.options.update(
            {
                key: value
                for key, value in user_options.items()
                if key not in REMOVED_SCORING_OPTIONS
            }
        )
        self.snp_in_lcr_mapping.update(user_cfg.get("snp_in_lcr_mapping", {}))

    def __getitem__(self, key):
        if key in self.required_columns:
            return self.required_columns[key]
        elif key in self.additional_columns:
            return self.additional_columns[key]
        elif key in self.options:
            return self.options[key]
        elif key in self.resource_paths:
            return self.resource_paths[key]
        elif key in self.snp_in_lcr_mapping:
            return self.snp_in_lcr_mapping[key]
        elif key in self.cadd_thresholds:
            return self.cadd_thresholds[key]
        elif key in self.alpha_missense_fillvalue:
            return self.alpha_missense_fillvalue[key]
        else:
            raise KeyError(f"Key '{key}' not found in config.")

    def __repr__(self):
        all_keys = (
            list(self.required_columns.keys())
            + list(self.additional_columns.keys())
            + list(self.vep_mapping.keys())
            + list(self.cadd_thresholds.keys())
            + list(self.resource_paths.keys())
            + list(self.options.keys())
            + list(self.snp_in_lcr_mapping.keys())
            + list(self.alpha_missense_fillvalue.keys())
        )

        return "<Config with keys: " + str(all_keys) + ">"
