import hashlib
import pickle
import shutil
import urllib.request
from datetime import datetime
from importlib.resources import files
from pathlib import Path

import pandas as pd
import pysam
import yaml

MANIFEST_FILE = "resource_manifest.yaml"
GNOMAD_AF_FIELDS = [
    "AF",
    "AF_afr",
    "AF_amr",
    "AF_asj",
    "AF_eas",
    "AF_fin",
    "AF_mid",
    "AF_nfe",
    "AF_remaining",
    "AF_sas",
    "AF_grpmax",
]
DEFAULT_GNOMAD_CHROMOSOMES = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
ENSEMBL_REQUIRED_COLUMNS = {
    "ensembl_gene_id",
    "hgnc_symbol",
    "related_ensembl_gene_id",
    "related_hgnc_symbol",
    "exons_length",
    "exon_lcr_frac",
    "exon_lowest_entropy",
    "biotype",
    "is_pseudogene",
}


def load_resource_manifest():
    """Loads the built-in resource manifest."""
    manifest_path = files("gordian_scoring.resources").joinpath(MANIFEST_FILE)
    return yaml.safe_load(manifest_path.read_text()) or {}


def compute_checksum(path: Path, checksum_type: str = "md5", chunk_size: int = 1024 * 1024):
    """Computes checksum for a file."""
    path = Path(path)
    checksum_type = checksum_type.lower()
    if checksum_type not in ["md5", "sha256"]:
        raise ValueError(f"Unsupported checksum type: {checksum_type}")

    hasher = hashlib.new(checksum_type)
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(chunk_size), b""):
            hasher.update(chunk)
    return hasher.hexdigest()


def verify_checksum(path: Path, expected: str, checksum_type: str = "md5"):
    """Returns True if the file checksum matches the expected value."""
    if not expected:
        return True
    return compute_checksum(path, checksum_type) == expected


def find_tabix_index(path: Path):
    """Returns an existing tabix index path, or None."""
    path = Path(path)
    for suffix in [".tbi", ".csi"]:
        index_path = Path(str(path) + suffix)
        if index_path.exists():
            return index_path
    return None


def download_file(url: str, destination: Path, resume: bool = True):
    """Downloads a file using urllib, with basic resume support."""
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)

    headers = {}
    mode = "wb"
    existing_size = destination.stat().st_size if destination.exists() else 0
    if resume and existing_size:
        headers["Range"] = f"bytes={existing_size}-"
        mode = "ab"

    request = urllib.request.Request(url, headers=headers)
    with urllib.request.urlopen(request) as response:
        if mode == "ab" and getattr(response, "status", None) != 206:
            mode = "wb"
        with open(destination, mode) as out:
            shutil.copyfileobj(response, out)


def create_tabix_index(path: Path, seq_col: int, start_col: int, end_col: int):
    """Creates a tabix index for a bgzipped, coordinate-sorted file."""
    pysam.tabix_index(
        str(path),
        seq_col=seq_col,
        start_col=start_col,
        end_col=end_col,
        meta_char="#",
        force=True,
    )


def validate_tabix_file(path: Path):
    """Checks whether a file can be opened by pysam.TabixFile."""
    tabix_file = pysam.TabixFile(str(path))
    tabix_file.close()


def normalize_resource_chromosome(chromosome: str):
    """Normalizes a chromosome label to chr convention."""
    chrom = str(chromosome).strip()
    if chrom.lower().startswith("chr"):
        chrom = chrom[3:]
    chrom = chrom.upper()

    if chrom in ["X", "Y"]:
        return f"chr{chrom}"

    try:
        chrom_int = int(chrom)
    except ValueError:
        raise ValueError(f"Unsupported chromosome: {chromosome}")

    if chrom_int < 1 or chrom_int > 22:
        raise ValueError(f"Unsupported chromosome: {chromosome}")
    return f"chr{chrom_int}"


def parse_chromosome_selection(chromosomes=None):
    """Parses chromosome selections such as 1, 1-10, or 3,4,5,X."""
    if not chromosomes:
        return DEFAULT_GNOMAD_CHROMOSOMES.copy()

    if isinstance(chromosomes, str):
        raw_tokens = [chromosomes]
    else:
        raw_tokens = chromosomes

    parsed = []
    for raw_token in raw_tokens:
        for token in str(raw_token).replace(",", " ").split():
            token = token.strip()
            if not token:
                continue
            if "-" in token:
                start, end = token.split("-", 1)
                start_chrom = normalize_resource_chromosome(start)
                end_chrom = normalize_resource_chromosome(end)
                start_value = int(start_chrom[3:])
                end_value = int(end_chrom[3:])
                if start_value > end_value:
                    raise ValueError(f"Invalid chromosome range: {token}")
                for value in range(start_value, end_value + 1):
                    chrom = f"chr{value}"
                    if chrom not in parsed:
                        parsed.append(chrom)
            else:
                chrom = normalize_resource_chromosome(token)
                if chrom not in parsed:
                    parsed.append(chrom)
    return parsed


def _find_query_chromosome(tabix_file, chrom: str):
    contigs = set(tabix_file.contigs)
    if chrom in contigs:
        return chrom
    if chrom.lower().startswith("chr") and chrom[3:] in contigs:
        return chrom[3:]
    if not chrom.lower().startswith("chr") and f"chr{chrom}" in contigs:
        return f"chr{chrom}"
    return chrom


def _parse_selected_info_values(info: str, selected_fields: list[str]):
    selected = set(selected_fields)
    values = {}
    for item in info.split(";"):
        if "=" not in item:
            continue
        key, value = item.split("=", 1)
        if key in selected:
            values[key] = value.split(",")
    return values


def _select_info_value(values: dict, field: str, index: int):
    field_values = values.get(field)
    if not field_values or index >= len(field_values):
        return "."
    value = field_values[index]
    if value == "":
        return "."
    return value


def extract_gnomad_tsv_from_vcf(vcf_path: Path, tsv_path: Path, chrom: str, af_fields: list[str]):
    """Extracts a compact GORDIAN-compatible GnomAD TSV from a bgzipped VCF."""
    vcf_path = Path(vcf_path)
    tsv_path = Path(tsv_path)
    tsv_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = Path(str(tsv_path) + ".tmp")

    tabix_file = pysam.TabixFile(str(vcf_path))
    try:
        query_chrom = _find_query_chromosome(tabix_file, chrom)
        with open(tmp_path, "w", encoding="utf-8") as out:
            for entry in tabix_file.fetch(query_chrom):
                fields = entry.rstrip("\n").split("\t")
                if len(fields) < 8:
                    continue

                record_chrom = fields[0]
                pos = fields[1]
                variant_id = fields[2] if fields[2] else "."
                ref = fields[3]
                alts = fields[4].split(",")
                info_values = _parse_selected_info_values(fields[7], af_fields)

                for alt_index, alt in enumerate(alts):
                    row = [record_chrom, pos, variant_id, ref, alt]
                    row.extend(
                        _select_info_value(info_values, af_field, alt_index)
                        for af_field in af_fields
                    )
                    out.write("\t".join(row) + "\n")
    finally:
        tabix_file.close()

    tmp_path.replace(tsv_path)


def validate_gnomad_tsv(path: Path, af_fields: list[str], sample_lines: int = 1000):
    """Checks whether a compact GnomAD TSV has the expected column layout."""
    path = Path(path)
    if not path.exists() or path.stat().st_size == 0:
        return False

    expected_columns = 5 + len(af_fields)
    checked = 0
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if fields[0] == "CHROM":
                return False
            if len(fields) != expected_columns:
                return False
            checked += 1
            if checked >= sample_lines:
                break
    return checked > 0


def validate_lcr_file(path: Path):
    """Checks whether an LCR pickle can be loaded as chromosome-indexed intervals."""
    path = Path(path)
    if not path.exists() or path.stat().st_size == 0:
        return False

    try:
        with open(path, "rb") as f:
            lcr_tree = pickle.load(f)
    except Exception:  # noqa: BLE001
        # Treat unreadable LCR resources as invalid.
        return False

    if not isinstance(lcr_tree, dict) or not lcr_tree:
        return False
    return all(str(chrom).lower().startswith("chr") for chrom in lcr_tree)


def validate_ensembl_file(path: Path):
    """Checks whether an Ensembl statistics file has columns needed by scoring."""
    path = Path(path)
    if not path.exists() or path.stat().st_size == 0:
        return False

    try:
        ensembl_df = pd.read_csv(path, sep="\t", nrows=10)
    except Exception:  # noqa: BLE001
        # Treat unreadable Ensembl resources as invalid.
        return False

    return ENSEMBL_REQUIRED_COLUMNS.issubset(set(ensembl_df.columns))


class ResourceInstaller:
    """Installs and validates GORDIAN external resources."""

    def __init__(self, dest: str, manifest: dict | None = None):
        self.dest = Path(dest).expanduser().resolve()
        self.manifest = manifest or load_resource_manifest()

    def resource_spec(self, resource_name: str):
        resources = self.manifest.get("resources", {})
        if resource_name not in resources:
            raise KeyError(f"Unknown resource: {resource_name}")
        return resources[resource_name]

    def resource_dir(self, resource_name: str):
        return self.dest / resource_name

    def resource_path(self, resource_name: str):
        if resource_name == "gnomad":
            return self.resource_dir(resource_name)
        spec = self.resource_spec(resource_name)
        return self.resource_dir(resource_name) / spec["filename"]

    def install(
        self,
        resource_names: list[str],
        force: bool = False,
        source_url: str | None = None,
        index_url: str | None = None,
        chromosomes=None,
        keep_vcf_files: bool = False,
    ):
        installed = {}
        for resource_name in resource_names:
            if resource_name == "alphamissense":
                installed[resource_name] = self.install_alphamissense(
                    force=force,
                    source_url=source_url,
                )
            elif resource_name == "cadd":
                installed[resource_name] = self.install_cadd(
                    force=force,
                    source_url=source_url,
                    index_url=index_url,
                )
            elif resource_name == "gnomad":
                installed[resource_name] = self.install_gnomad(
                    force=force,
                    source_url=source_url,
                    index_url=index_url,
                    chromosomes=chromosomes,
                    keep_vcf_files=keep_vcf_files,
                )
            elif resource_name in ("lcr", "ensembl"):
                spec = self.resource_spec(resource_name)
                path = self.resource_path(resource_name)

                self._ensure_downloaded_file(
                    path=path,
                    urls=[source_url] if source_url else spec.get("urls", []),
                    checksum=spec["checksum"],
                    checksum_type=spec.get("checksum_type", "sha256"),
                    force=force,
                    label=spec["name"],
                )

                if resource_name == "lcr":
                    installed[resource_name] = self.prepare_lcr()
                else:
                    installed[resource_name] = self.prepare_ensembl()
            else:
                raise NotImplementedError(f"Installation is not implemented for {resource_name}.")
        return installed

    def prepare(
        self,
        resource_names: list[str],
        force: bool = False,
        chromosomes=None,
        keep_vcf_files: bool = False,
    ):
        prepared = {}
        for resource_name in resource_names:
            if resource_name == "alphamissense":
                prepared[resource_name] = self.prepare_alphamissense()
            elif resource_name == "cadd":
                prepared[resource_name] = self.prepare_cadd()
            elif resource_name == "gnomad":
                prepared[resource_name] = self.prepare_gnomad(
                    force=force,
                    chromosomes=chromosomes,
                    keep_vcf_files=keep_vcf_files,
                )
            elif resource_name == "lcr":
                prepared[resource_name] = self.prepare_lcr()
            elif resource_name == "ensembl":
                prepared[resource_name] = self.prepare_ensembl()
            else:
                raise NotImplementedError(f"Preparation is not implemented for {resource_name}.")
        return prepared

    def gnomad_tsv_path(self, chrom: str):
        spec = self.resource_spec("gnomad")
        filename = spec.get("tsv_filename_template").format(chrom=chrom)
        return self.resource_dir("gnomad") / filename

    def gnomad_vcf_path(self, chrom: str):
        spec = self.resource_spec("gnomad")
        filename = spec.get("vcf_filename_template").format(chrom=chrom)
        return self.resource_dir("gnomad") / filename

    def gnomad_index_path(self, chrom: str):
        return Path(str(self.gnomad_vcf_path(chrom)) + ".tbi")

    def install_gnomad(
        self,
        force: bool = False,
        source_url: str | None = None,
        index_url: str | None = None,
        chromosomes=None,
        keep_vcf_files: bool = False,
    ):
        spec = self.resource_spec("gnomad")
        resource_dir = self.resource_dir("gnomad")
        resource_dir.mkdir(parents=True, exist_ok=True)
        chroms = parse_chromosome_selection(chromosomes or spec.get("chromosomes"))
        af_fields = spec.get("af_fields", GNOMAD_AF_FIELDS)

        for chrom in chroms:
            tsv_path = self.gnomad_tsv_path(chrom)
            if tsv_path.exists() and not force:
                if validate_gnomad_tsv(tsv_path, af_fields):
                    if not keep_vcf_files:
                        self._remove_gnomad_source_files(chrom)
                    continue
                raise ValueError(
                    f"Existing GnomAD TSV failed validation: {tsv_path}. "
                    "Remove it or rerun with --force."
                )
            if tsv_path.exists() and force:
                tsv_path.unlink()

            vcf_path = self.gnomad_vcf_path(chrom)
            index_path = self.gnomad_index_path(chrom)
            vcf_filename = vcf_path.name
            index_filename = index_path.name

            self._ensure_downloaded_file(
                path=vcf_path,
                urls=self._format_resource_urls(
                    [source_url] if source_url else spec.get("vcf_urls", []),
                    chrom,
                    vcf_filename,
                ),
                checksum=None,
                checksum_type="md5",
                force=force,
                label=f"GnomAD {chrom} VCF",
            )
            self._ensure_downloaded_file(
                path=index_path,
                urls=self._format_resource_urls(
                    [index_url] if index_url else spec.get("index_urls", []),
                    chrom,
                    index_filename,
                ),
                checksum=None,
                checksum_type="md5",
                force=force,
                label=f"GnomAD {chrom} tabix index",
            )

            validate_tabix_file(vcf_path)
            self._prepare_gnomad_chromosome(
                chrom,
                af_fields=af_fields,
                force=True,
                keep_vcf_files=keep_vcf_files,
            )

        self._update_local_manifest(
            "gnomad",
            resource_dir,
            extra={
                "chromosomes": chroms,
                "af_fields": af_fields,
            },
        )
        return resource_dir

    def prepare_gnomad(self, force: bool = False, chromosomes=None, keep_vcf_files: bool = False):
        spec = self.resource_spec("gnomad")
        resource_dir = self.resource_dir("gnomad")
        resource_dir.mkdir(parents=True, exist_ok=True)
        chroms = (
            parse_chromosome_selection(chromosomes)
            if chromosomes
            else self._discover_gnomad_chromosomes()
        )
        if not chroms:
            raise FileNotFoundError(
                f"No GnomAD VCF or TSV files found in {resource_dir}. "
                "Place files there or pass --chromosomes to prepare specific chromosomes."
            )

        af_fields = spec.get("af_fields", GNOMAD_AF_FIELDS)
        prepared_chroms = []
        for chrom in chroms:
            self._prepare_gnomad_chromosome(
                chrom,
                af_fields=af_fields,
                force=force,
                keep_vcf_files=keep_vcf_files,
            )
            prepared_chroms.append(chrom)

        self._update_local_manifest(
            "gnomad",
            resource_dir,
            extra={
                "chromosomes": prepared_chroms,
                "af_fields": af_fields,
            },
        )
        return resource_dir

    def install_cadd(
        self, force: bool = False, source_url: str | None = None, index_url: str | None = None
    ):
        spec = self.resource_spec("cadd")
        resource_dir = self.resource_dir("cadd")
        resource_dir.mkdir(parents=True, exist_ok=True)
        path = self.resource_path("cadd")
        index_path = resource_dir / spec["index_filename"]

        self._ensure_downloaded_file(
            path=path,
            urls=[source_url] if source_url else spec.get("urls", []),
            checksum=spec.get("checksum"),
            checksum_type=spec.get("checksum_type", "md5"),
            force=force,
            label="CADD SNV",
        )
        self._ensure_downloaded_file(
            path=index_path,
            urls=[index_url] if index_url else spec.get("index_urls", []),
            checksum=spec.get("index_checksum"),
            checksum_type=spec.get("index_checksum_type", "md5"),
            force=force,
            label="CADD SNV tabix index",
        )

        validate_tabix_file(path)
        self._update_local_manifest("cadd", path)
        return path

    def prepare_cadd(self):
        spec = self.resource_spec("cadd")
        path = self.resource_path("cadd")
        index_path = self.resource_dir("cadd") / spec["index_filename"]
        self._validate_existing_file(
            path,
            checksum=spec.get("checksum"),
            checksum_type=spec.get("checksum_type", "md5"),
            label="CADD SNV",
        )
        self._validate_existing_file(
            index_path,
            checksum=spec.get("index_checksum"),
            checksum_type=spec.get("index_checksum_type", "md5"),
            label="CADD SNV tabix index",
        )
        validate_tabix_file(path)
        self._update_local_manifest("cadd", path)
        return path

    def install_alphamissense(self, force: bool = False, source_url: str | None = None):
        spec = self.resource_spec("alphamissense")
        resource_dir = self.resource_dir("alphamissense")
        resource_dir.mkdir(parents=True, exist_ok=True)
        path = self.resource_path("alphamissense")

        self._ensure_downloaded_file(
            path=path,
            urls=[source_url] if source_url else spec.get("urls", []),
            checksum=spec.get("checksum"),
            checksum_type=spec.get("checksum_type", "md5"),
            force=force,
            label="AlphaMissense",
        )

        if spec.get("tabix_required", False) and find_tabix_index(path) is None:
            create_tabix_index(
                path,
                seq_col=spec.get("tabix_seq_col", 0),
                start_col=spec.get("tabix_start_col", 1),
                end_col=spec.get("tabix_end_col", 1),
            )

        validate_tabix_file(path)
        self._update_local_manifest("alphamissense", path)
        return path

    def prepare_alphamissense(self):
        spec = self.resource_spec("alphamissense")
        path = self.resource_path("alphamissense")
        self._validate_existing_file(
            path,
            checksum=spec.get("checksum"),
            checksum_type=spec.get("checksum_type", "md5"),
            label="AlphaMissense",
        )

        if spec.get("tabix_required", False) and find_tabix_index(path) is None:
            create_tabix_index(
                path,
                seq_col=spec.get("tabix_seq_col", 0),
                start_col=spec.get("tabix_start_col", 1),
                end_col=spec.get("tabix_end_col", 1),
            )

        validate_tabix_file(path)
        self._update_local_manifest("alphamissense", path)
        return path

    def prepare_lcr(self):
        path = self.resource_path("lcr")
        spec = self.resource_spec("lcr")
        self._validate_existing_file(
            path, spec.get("checksum"), spec.get("checksum_type", "sha256"), "LCR"
        )
        if not validate_lcr_file(path):
            raise ValueError(f"LCR file failed validation: {path}")
        self._update_local_manifest("lcr", path)
        return path

    def prepare_ensembl(self):
        path = self.resource_path("ensembl")
        spec = self.resource_spec("ensembl")
        self._validate_existing_file(
            path, spec.get("checksum"), spec.get("checksum_type", "sha256"), "Ensembl"
        )
        if not validate_ensembl_file(path):
            raise ValueError(f"Ensembl file failed validation: {path}")
        self._update_local_manifest("ensembl", path)
        return path

    def check(self, resource_names: list[str] | None = None):
        """Checks selected resources known to the current manifest."""
        results = {}
        resource_names = resource_names or list(self.manifest.get("resources", {}).keys())
        for resource_name in resource_names:
            if resource_name == "gnomad":
                results[resource_name] = self._check_gnomad()
                continue
            if resource_name == "lcr":
                results[resource_name] = self._check_lcr()
                continue
            if resource_name == "ensembl":
                results[resource_name] = self._check_ensembl()
                continue

            spec = self.resource_spec(resource_name)
            path = self.resource_path(resource_name)
            ok = True
            messages = []

            if not path.exists():
                ok = False
                messages.append(f"Missing file: {path}")
            else:
                checksum = spec.get("checksum")
                checksum_type = spec.get("checksum_type", "md5")
                if checksum and not verify_checksum(path, checksum, checksum_type):
                    ok = False
                    messages.append("Checksum mismatch.")

                if spec.get("tabix_required", False):
                    index_path = find_tabix_index(path)
                    if index_path is None:
                        ok = False
                        messages.append("Missing tabix index.")
                    else:
                        index_checksum = spec.get("index_checksum")
                        if index_checksum:
                            index_checksum_type = spec.get("index_checksum_type", "md5")
                            if not verify_checksum(index_path, index_checksum, index_checksum_type):
                                ok = False
                                messages.append("Tabix index checksum mismatch.")
                        try:
                            validate_tabix_file(path)
                        except Exception as e:  # noqa: BLE001
                            # Record the failure and continue checking other resources.
                            ok = False
                            messages.append(f"Cannot open tabix file: {e}")

            results[resource_name] = {
                "ok": ok,
                "path": str(path),
                "messages": messages,
            }
        return results

    def config_block(self):
        """Builds a resources config block from installed resources."""
        resources = self.manifest.get("resources", {})
        cadd_path = self.resource_path("cadd") if "cadd" in resources else None
        gnomad_path = self.resource_path("gnomad") if "gnomad" in resources else None
        lcr_path = self.resource_path("lcr") if "lcr" in resources else None
        ensembl_path = self.resource_path("ensembl") if "ensembl" in resources else None
        alphamissense_path = (
            self.resource_path("alphamissense") if "alphamissense" in resources else None
        )
        return {
            "resources": {
                "cadd_file": str(cadd_path) if cadd_path and cadd_path.exists() else None,
                "gnomad_dir": str(gnomad_path) if self._has_gnomad_tsvs(gnomad_path) else None,
                "lcr_tree_file": str(lcr_path) if lcr_path and lcr_path.exists() else None,
                "ensembl_file": str(ensembl_path)
                if ensembl_path and ensembl_path.exists()
                else None,
                "alphamissense_file": (
                    str(alphamissense_path)
                    if alphamissense_path and alphamissense_path.exists()
                    else None
                ),
            }
        }

    def write_config(self, output: str | None = None):
        """Writes or returns a YAML resources config block."""
        config = self.config_block()
        text = yaml.safe_dump(config, sort_keys=False)
        if output:
            output_path = Path(output)
            output_path.parent.mkdir(parents=True, exist_ok=True)
            output_path.write_text(text)
        return text

    @staticmethod
    def _format_resource_urls(urls: list, chrom: str, filename: str):
        formatted = []
        for url in urls:
            if "{chrom}" in url:
                formatted.append(url.format(chrom=chrom))
            elif url.endswith("/"):
                formatted.append(url + filename)
            else:
                formatted.append(url)
        return formatted

    def _validate_existing_file(self, path: Path, checksum: str, checksum_type: str, label: str):
        path = Path(path)
        if not path.exists():
            raise FileNotFoundError(f"Missing {label} file: {path}")
        if checksum and not verify_checksum(path, checksum, checksum_type):
            raise ValueError(f"{label} file failed checksum validation: {path}")

    def _prepare_gnomad_chromosome(
        self, chrom: str, af_fields: list[str], force: bool = False, keep_vcf_files: bool = False
    ):
        tsv_path = self.gnomad_tsv_path(chrom)
        if tsv_path.exists() and not force:
            if validate_gnomad_tsv(tsv_path, af_fields):
                if not keep_vcf_files:
                    self._remove_gnomad_source_files(chrom)
                return tsv_path
            raise ValueError(
                f"Existing GnomAD TSV failed validation: {tsv_path}. "
                "Remove it or rerun with --force."
            )
        if tsv_path.exists() and force:
            tsv_path.unlink()

        vcf_path = self.gnomad_vcf_path(chrom)
        index_path = self.gnomad_index_path(chrom)
        if not vcf_path.exists():
            raise FileNotFoundError(f"Missing GnomAD VCF file: {vcf_path}")
        if not index_path.exists():
            raise FileNotFoundError(f"Missing GnomAD VCF index file: {index_path}")

        validate_tabix_file(vcf_path)
        extract_gnomad_tsv_from_vcf(vcf_path, tsv_path, chrom, af_fields)
        if not validate_gnomad_tsv(tsv_path, af_fields):
            raise ValueError(f"Generated GnomAD TSV failed validation: {tsv_path}")
        if not keep_vcf_files:
            self._remove_gnomad_source_files(chrom)
        return tsv_path

    def _discover_gnomad_chromosomes(self):
        gnomad_dir = self.resource_dir("gnomad")
        spec = self.resource_spec("gnomad")
        template = spec.get("vcf_filename_template")
        prefix, suffix = template.split("{chrom}", 1)
        discovered = []

        for path in list(gnomad_dir.glob("*.vcf.bgz")) + list(gnomad_dir.glob("*.tsv")):
            name = path.name
            if not name.startswith(prefix):
                continue
            if name.endswith(".vcf.bgz"):
                chrom = name[len(prefix) : -len(suffix)]
            elif name.endswith(".tsv"):
                tsv_suffix = ".tsv"
                chrom = name[len(prefix) : -len(tsv_suffix)]
            else:
                continue
            try:
                chrom = normalize_resource_chromosome(chrom)
            except ValueError:
                continue
            if chrom not in discovered:
                discovered.append(chrom)

        order = {chrom: i for i, chrom in enumerate(DEFAULT_GNOMAD_CHROMOSOMES)}
        return sorted(discovered, key=lambda chrom: order.get(chrom, len(order)))

    def _remove_gnomad_source_files(self, chrom: str):
        for path in [self.gnomad_vcf_path(chrom), self.gnomad_index_path(chrom)]:
            if path.exists():
                path.unlink()

    def _local_manifest_resource(self, resource_name: str):
        local_manifest_path = self.dest / "manifest.yaml"
        if not local_manifest_path.exists():
            return {}
        local_manifest = yaml.safe_load(local_manifest_path.read_text()) or {}
        return local_manifest.get("resources", {}).get(resource_name, {}) or {}

    def _check_gnomad(self):
        spec = self.resource_spec("gnomad")
        local_resource = self._local_manifest_resource("gnomad")
        chroms = local_resource.get("chromosomes") or spec.get("chromosomes")
        chroms = parse_chromosome_selection(chroms)
        af_fields = local_resource.get("af_fields") or spec.get("af_fields", GNOMAD_AF_FIELDS)
        gnomad_dir = self.resource_path("gnomad")
        ok = True
        messages = []

        if not gnomad_dir.exists():
            ok = False
            messages.append(f"Missing directory: {gnomad_dir}")
        else:
            for chrom in chroms:
                tsv_path = self.gnomad_tsv_path(chrom)
                if not tsv_path.exists():
                    ok = False
                    messages.append(f"Missing TSV: {tsv_path}")
                elif not validate_gnomad_tsv(tsv_path, af_fields):
                    ok = False
                    messages.append(f"Invalid TSV: {tsv_path}")

        return {
            "ok": ok,
            "path": str(gnomad_dir),
            "messages": messages,
        }

    def _check_lcr(self):
        path = self.resource_path("lcr")
        spec = self.resource_spec("lcr")
        ok = True
        messages = []

        if not path.exists():
            ok = False
            messages.append(f"Missing file: {path}")
        elif not verify_checksum(path, spec.get("checksum"), spec.get("checksum_type", "sha256")):
            ok = False
            messages.append("LCR file checksum mismatch.")
        elif not validate_lcr_file(path):
            ok = False
            messages.append("Invalid LCR pickle file.")

        return {
            "ok": ok,
            "path": str(path),
            "messages": messages,
        }

    def _check_ensembl(self):
        path = self.resource_path("ensembl")
        spec = self.resource_spec("ensembl")
        ok = True
        messages = []

        if not path.exists():
            ok = False
            messages.append(f"Missing file: {path}")
        elif not verify_checksum(path, spec.get("checksum"), spec.get("checksum_type", "sha256")):
            ok = False
            messages.append("Ensembl file checksum mismatch.")
        elif not validate_ensembl_file(path):
            ok = False
            messages.append("Invalid Ensembl gene statistics file.")

        return {
            "ok": ok,
            "path": str(path),
            "messages": messages,
        }

    def _has_gnomad_tsvs(self, gnomad_path: Path):
        if not gnomad_path or not gnomad_path.exists():
            return False
        return any(gnomad_path.glob("gnomad.exomes.v4.1.sites.chr*.tsv"))

    def _ensure_downloaded_file(
        self, path: Path, urls: list, checksum: str, checksum_type: str, force: bool, label: str
    ):
        if path.exists() and not force:
            if not verify_checksum(path, checksum, checksum_type):
                raise ValueError(
                    f"Existing {label} file failed checksum validation: {path}. "
                    "Remove it or rerun with --force."
                )
            return
        if path.exists() and force:
            path.unlink()

        if not urls:
            raise ValueError(f"No download URL configured for {label}.")

        last_error = None
        for url in urls:
            try:
                download_file(url, path, resume=True)
                last_error = None
                break
            except Exception as e:  # noqa: BLE001
                # Try the next available download URL.
                last_error = e

        if last_error is not None:
            raise RuntimeError(f"Could not download {label}: {last_error}")

        if not verify_checksum(path, checksum, checksum_type):
            raise ValueError(f"Downloaded {label} file failed checksum validation: {path}")

    def _update_local_manifest(self, resource_name: str, path: Path, extra: dict | None = None):
        local_manifest_path = self.dest / "manifest.yaml"
        local_manifest = {}
        if local_manifest_path.exists():
            local_manifest = yaml.safe_load(local_manifest_path.read_text()) or {}

        local_manifest.setdefault("resources", {})
        spec = self.resource_spec(resource_name)
        local_manifest["resources"][resource_name] = {
            "path": str(path),
            "version": spec.get("version"),
            "genome_build": spec.get("genome_build"),
            "checksum_type": spec.get("checksum_type"),
            "checksum": spec.get("checksum"),
            "installed_at": datetime.now().isoformat(timespec="seconds"),
        }
        if extra:
            local_manifest["resources"][resource_name].update(extra)

        self.dest.mkdir(parents=True, exist_ok=True)
        local_manifest_path.write_text(yaml.safe_dump(local_manifest, sort_keys=False))
