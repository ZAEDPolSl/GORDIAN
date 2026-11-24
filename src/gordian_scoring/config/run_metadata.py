import sys
import yaml
import hashlib
import platform
from datetime import datetime, timezone
from pathlib import Path
from importlib.metadata import version
from gordian_scoring import __version__


DEPENDENCIES = [
    "intervaltree",
    "numpy",
    "pandas",
    "pysam",
    "PyYAML",
    "scipy",
    "tqdm",
]

RESOURCE_KEYS = {
    "lcr": "lcr_tree_file",
    "ensembl": "ensembl_file",
    "gnomad": "gnomad_dir",
    "cadd": "cadd_file",
    "alphamissense": "alphamissense_file",
}


def _source_checksum():
    source_dir = Path(__file__).parents[1]
    digest = hashlib.sha256()
    for path in sorted(source_dir.rglob("*.py")):
        digest.update(path.relative_to(source_dir).as_posix().encode())
        digest.update(path.read_bytes())
    return digest.hexdigest()


def _resource_metadata(config):
    manifest_path = Path(__file__).parents[1] / "resources" / "resource_manifest.yaml"
    with open(manifest_path) as f:
        manifest = yaml.safe_load(f)["resources"]

    resources = {}
    for name, config_key in RESOURCE_KEYS.items():
        resource = manifest[name]
        resources[name] = {
            "version": resource["version"],
            "genome_build": resource["genome_build"],
            "path": str(Path(config.resource_paths[config_key]).expanduser().resolve()),
        }
    return resources


def save_run_metadata(config, logs_dir: Path, command_name: str, timestamp: str):
    logs_dir.mkdir(parents=True, exist_ok=True)
    path = logs_dir / f"{command_name}_versions_{timestamp}.yaml"
    metadata = {
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "code": {
            "package": "gordian-scoring",
            "version": __version__,
            "source_sha256": _source_checksum(),
        },
        "resources": _resource_metadata(config),
        "environment": {
            "python": {
                "version": platform.python_version(),
                "implementation": platform.python_implementation(),
                "executable": sys.executable,
            },
            "platform": platform.platform(),
            "prefix": sys.prefix,
            "conda_environment": Path(sys.prefix).name,
            "dependencies": {name: version(name) for name in DEPENDENCIES},
        },
    }
    with open(path, "w") as f:
        yaml.safe_dump(metadata, f, sort_keys=False)
    return path
