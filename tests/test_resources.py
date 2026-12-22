import pickle
from pathlib import Path

import pysam
import pytest
import yaml

from gordian_scoring.resources import installer as resource_installer
from gordian_scoring.resources.installer import (
    ResourceInstaller,
    compute_checksum,
    extract_gnomad_tsv_from_vcf,
    parse_chromosome_selection,
)


def _make_alphamissense_fixture(tmp_path, chrom="chr1"):
    path = tmp_path / "fixture_AlphaMissense_hg38.tsv"
    path.write_text(
        f"{chrom}\t100\tA\tG\tGENE1\tTX1\tP1\tp.X\t0.91\tlikely_pathogenic\n",
        encoding="utf-8",
    )
    gz_path = pysam.tabix_index(
        str(path),
        seq_col=0,
        start_col=1,
        end_col=1,
        meta_char="#",
        force=True,
    )
    return Path(gz_path)


def _make_cadd_fixture(tmp_path, chrom="chr1"):
    path = tmp_path / "fixture_CADD.tsv"
    path.write_text(
        f"{chrom}\t100\tA\tG\t0.5\t25.0\n",
        encoding="utf-8",
    )
    gz_path = pysam.tabix_index(
        str(path),
        seq_col=0,
        start_col=1,
        end_col=1,
        meta_char="#",
        force=True,
    )
    return Path(gz_path)


def test_compute_checksum_supports_sha256(tmp_path):
    path = tmp_path / "resource.txt"
    path.write_text("gordian", encoding="utf-8")

    assert compute_checksum(path, "sha256") == (
        "fcfd8b234ccb859af413366a230bf05aeaa020fb8577847801d647886da9d02a"
    )


def _make_gnomad_vcf_fixture(tmp_path, chrom="chr1"):
    path = tmp_path / "fixture_gnomad.vcf"
    path.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                f"##contig=<ID={chrom}>",
                '##INFO=<ID=AF,Number=A,Type=Float,Description="Alternate allele frequency">',
                '##INFO=<ID=AF_afr,Number=A,Type=Float,Description="AF afr">',
                '##INFO=<ID=AF_fin,Number=A,Type=Float,Description="AF fin">',
                '##INFO=<ID=AF_nfe,Number=A,Type=Float,Description="AF nfe">',
                '##INFO=<ID=AF_grpmax,Number=A,Type=Float,Description="AF grpmax">',
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
                (
                    f"{chrom}\t100\trs1\tA\tG,T\t.\tPASS\t"
                    "AF=0.01,0.02;AF_afr=0.03,0.04;AF_fin=0.05,.;"
                    "AF_nfe=0.07,0.08;AF_grpmax=0.09,0.10"
                ),
                f"{chrom}\t200\t.\tC\tA\t.\tPASS\tAC_nfe=1;AN_nfe=10",
                "",
            ]
        ),
        encoding="utf-8",
    )
    gz_path = pysam.tabix_index(str(path), preset="vcf", force=True)
    return Path(gz_path)


def _test_manifest(checksum):
    return {
        "resources": {
            "alphamissense": {
                "name": "AlphaMissense",
                "version": "test",
                "genome_build": "hg38",
                "filename": "AlphaMissense_hg38.tsv.gz",
                "checksum_type": "md5",
                "checksum": checksum,
                "urls": ["https://example.invalid/AlphaMissense_hg38.tsv.gz"],
                "tabix_required": True,
                "can_create_tabix_index": True,
                "tabix_seq_col": 0,
                "tabix_start_col": 1,
                "tabix_end_col": 1,
            }
        }
    }


def _test_gnomad_manifest(af_fields=None):
    return {
        "resources": {
            "gnomad": {
                "name": "gnomAD exomes allele frequencies",
                "version": "test",
                "genome_build": "GRCh38",
                "tsv_filename_template": "gnomad.exomes.v4.1.sites.{chrom}.tsv",
                "vcf_filename_template": "gnomad.exomes.v4.1.sites.{chrom}.vcf.bgz",
                "chromosomes": ["chr1"],
                "af_fields": af_fields or ["AF", "AF_afr", "AF_fin", "AF_nfe", "AF_grpmax"],
                "vcf_urls": ["https://example.invalid/gnomad.{chrom}.vcf.bgz"],
                "index_urls": ["https://example.invalid/gnomad.{chrom}.vcf.bgz.tbi"],
            }
        }
    }


def _test_cadd_manifest(checksum, index_checksum):
    return {
        "resources": {
            "cadd": {
                "name": "CADD SNV",
                "version": "test",
                "genome_build": "GRCh38",
                "filename": "whole_genome_SNVs.tsv.gz",
                "checksum_type": "md5",
                "checksum": checksum,
                "urls": ["https://example.invalid/whole_genome_SNVs.tsv.gz"],
                "index_filename": "whole_genome_SNVs.tsv.gz.tbi",
                "index_checksum_type": "md5",
                "index_checksum": index_checksum,
                "index_urls": ["https://example.invalid/whole_genome_SNVs.tsv.gz.tbi"],
                "tabix_required": True,
                "can_create_tabix_index": False,
            }
        }
    }


def _test_manual_resource_manifest():
    return {
        "resources": {
            "lcr": {
                "name": "LCR interval trees",
                "version": "test",
                "genome_build": "GRCh38",
                "filename": "repeatmasker_interval_trees.pkl",
            },
            "ensembl": {
                "name": "Ensembl gene/exon statistics",
                "version": "test",
                "genome_build": "GRCh38",
                "filename": "ensembl_genes_exons_stats_23-02-2025.txt",
            },
        }
    }


def _write_lcr_fixture(path: Path):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "wb") as f:
        pickle.dump({"chr1": []}, f)


def _write_ensembl_fixture(path: Path):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        (
            "ensembl_gene_id\thgnc_symbol\trelated_ensembl_gene_id\t"
            "related_hgnc_symbol\texons_length\texon_lcr_frac\t"
            "exon_lowest_entropy\tbiotype\tis_pseudogene\n"
            "ENSG000001\tGENE1\tENSG000001\tGENE1\t1000\t0.1\t0.5\tprotein_coding\tFalse\n"
        ),
        encoding="utf-8",
    )


def test_install_alphamissense_downloads_checksums_indexes_and_writes_manifest(
    tmp_path,
    monkeypatch,
):
    source = _make_alphamissense_fixture(tmp_path)
    checksum = compute_checksum(source)
    manifest = _test_manifest(checksum)
    dest = tmp_path / "resources"

    def fake_download(url, destination, resume=True):
        Path(destination).write_bytes(source.read_bytes())

    monkeypatch.setattr(resource_installer, "download_file", fake_download)

    installed_path = ResourceInstaller(dest, manifest=manifest).install_alphamissense()

    assert installed_path == dest / "alphamissense" / "AlphaMissense_hg38.tsv.gz"
    assert installed_path.exists()
    assert Path(str(installed_path) + ".tbi").exists()

    local_manifest = yaml.safe_load((dest / "manifest.yaml").read_text())
    assert local_manifest["resources"]["alphamissense"]["path"] == str(installed_path)
    assert local_manifest["resources"]["alphamissense"]["checksum"] == checksum


def test_install_cadd_downloads_file_and_index_checksums_and_writes_manifest(
    tmp_path,
    monkeypatch,
):
    source = _make_cadd_fixture(tmp_path)
    source_index = Path(str(source) + ".tbi")
    checksum = compute_checksum(source)
    index_checksum = compute_checksum(source_index)
    manifest = _test_cadd_manifest(checksum, index_checksum)
    dest = tmp_path / "resources"

    def fake_download(url, destination, resume=True):
        destination = Path(destination)
        if destination.name.endswith(".tbi"):
            destination.write_bytes(source_index.read_bytes())
        else:
            destination.write_bytes(source.read_bytes())

    monkeypatch.setattr(resource_installer, "download_file", fake_download)

    installed_path = ResourceInstaller(dest, manifest=manifest).install_cadd()

    assert installed_path == dest / "cadd" / "whole_genome_SNVs.tsv.gz"
    assert installed_path.exists()
    assert Path(str(installed_path) + ".tbi").exists()

    local_manifest = yaml.safe_load((dest / "manifest.yaml").read_text())
    assert local_manifest["resources"]["cadd"]["path"] == str(installed_path)
    assert local_manifest["resources"]["cadd"]["checksum"] == checksum


def test_parse_chromosome_selection_accepts_ranges_lists_and_chr_prefixes():
    assert parse_chromosome_selection(["1-3", "5,X", "chr2"]) == [
        "chr1",
        "chr2",
        "chr3",
        "chr5",
        "chrX",
    ]


def test_extract_gnomad_tsv_from_vcf_handles_multiallelic_and_missing_af(tmp_path):
    source = _make_gnomad_vcf_fixture(tmp_path)
    out = tmp_path / "gnomad.exomes.v4.1.sites.chr1.tsv"
    af_fields = ["AF", "AF_afr", "AF_fin", "AF_nfe", "AF_grpmax"]

    extract_gnomad_tsv_from_vcf(source, out, "chr1", af_fields)

    lines = out.read_text(encoding="utf-8").splitlines()
    assert lines == [
        "chr1\t100\trs1\tA\tG\t0.01\t0.03\t0.05\t0.07\t0.09",
        "chr1\t100\trs1\tA\tT\t0.02\t0.04\t.\t0.08\t0.10",
        "chr1\t200\t.\tC\tA\t.\t.\t.\t.\t.",
    ]


def test_install_gnomad_extracts_tsv_removes_source_files_and_writes_manifest(
    tmp_path,
    monkeypatch,
):
    source = _make_gnomad_vcf_fixture(tmp_path)
    source_index = Path(str(source) + ".tbi")
    af_fields = ["AF", "AF_afr", "AF_fin", "AF_nfe", "AF_grpmax"]
    manifest = _test_gnomad_manifest(af_fields)
    dest = tmp_path / "resources"

    def fake_download(url, destination, resume=True):
        destination = Path(destination)
        if destination.name.endswith(".tbi"):
            destination.write_bytes(source_index.read_bytes())
        else:
            destination.write_bytes(source.read_bytes())

    monkeypatch.setattr(resource_installer, "download_file", fake_download)

    installed_dir = ResourceInstaller(dest, manifest=manifest).install_gnomad(chromosomes=["1"])
    tsv_path = installed_dir / "gnomad.exomes.v4.1.sites.chr1.tsv"
    vcf_path = installed_dir / "gnomad.exomes.v4.1.sites.chr1.vcf.bgz"

    assert installed_dir == dest / "gnomad"
    assert tsv_path.exists()
    assert not vcf_path.exists()
    assert not Path(str(vcf_path) + ".tbi").exists()

    results = ResourceInstaller(dest, manifest=manifest).check(["gnomad"])
    assert results["gnomad"]["ok"] is True

    local_manifest = yaml.safe_load((dest / "manifest.yaml").read_text())
    assert local_manifest["resources"]["gnomad"]["path"] == str(installed_dir)
    assert local_manifest["resources"]["gnomad"]["chromosomes"] == ["chr1"]
    assert local_manifest["resources"]["gnomad"]["af_fields"] == af_fields


def test_install_gnomad_can_keep_source_vcf_files(
    tmp_path,
    monkeypatch,
):
    source = _make_gnomad_vcf_fixture(tmp_path)
    source_index = Path(str(source) + ".tbi")
    manifest = _test_gnomad_manifest(["AF", "AF_nfe"])
    dest = tmp_path / "resources"

    def fake_download(url, destination, resume=True):
        destination = Path(destination)
        if destination.name.endswith(".tbi"):
            destination.write_bytes(source_index.read_bytes())
        else:
            destination.write_bytes(source.read_bytes())

    monkeypatch.setattr(resource_installer, "download_file", fake_download)

    installed_dir = ResourceInstaller(dest, manifest=manifest).install_gnomad(
        chromosomes=["1"],
        keep_vcf_files=True,
    )
    vcf_path = installed_dir / "gnomad.exomes.v4.1.sites.chr1.vcf.bgz"

    assert vcf_path.exists()
    assert Path(str(vcf_path) + ".tbi").exists()


def test_prepare_gnomad_converts_manually_downloaded_files_and_removes_sources(tmp_path):
    source = _make_gnomad_vcf_fixture(tmp_path)
    source_index = Path(str(source) + ".tbi")
    manifest = _test_gnomad_manifest(["AF", "AF_nfe"])
    dest = tmp_path / "resources"
    gnomad_dir = dest / "gnomad"
    gnomad_dir.mkdir(parents=True)
    vcf_path = gnomad_dir / "gnomad.exomes.v4.1.sites.chr1.vcf.bgz"
    vcf_path.write_bytes(source.read_bytes())
    Path(str(vcf_path) + ".tbi").write_bytes(source_index.read_bytes())

    prepared_dir = ResourceInstaller(dest, manifest=manifest).prepare_gnomad()
    tsv_path = prepared_dir / "gnomad.exomes.v4.1.sites.chr1.tsv"

    assert tsv_path.exists()
    assert not vcf_path.exists()
    assert not Path(str(vcf_path) + ".tbi").exists()


def test_prepare_gnomad_can_keep_manually_downloaded_vcf_files(tmp_path):
    source = _make_gnomad_vcf_fixture(tmp_path)
    source_index = Path(str(source) + ".tbi")
    manifest = _test_gnomad_manifest(["AF", "AF_nfe"])
    dest = tmp_path / "resources"
    gnomad_dir = dest / "gnomad"
    gnomad_dir.mkdir(parents=True)
    vcf_path = gnomad_dir / "gnomad.exomes.v4.1.sites.chr1.vcf.bgz"
    vcf_path.write_bytes(source.read_bytes())
    Path(str(vcf_path) + ".tbi").write_bytes(source_index.read_bytes())

    ResourceInstaller(dest, manifest=manifest).prepare_gnomad(keep_vcf_files=True)

    assert (gnomad_dir / "gnomad.exomes.v4.1.sites.chr1.tsv").exists()
    assert vcf_path.exists()
    assert Path(str(vcf_path) + ".tbi").exists()


def test_prepare_alphamissense_validates_manual_file_and_creates_index(tmp_path):
    source = _make_alphamissense_fixture(tmp_path)
    checksum = compute_checksum(source)
    manifest = _test_manifest(checksum)
    dest = tmp_path / "resources"
    target = dest / "alphamissense" / "AlphaMissense_hg38.tsv.gz"
    target.parent.mkdir(parents=True)
    target.write_bytes(source.read_bytes())

    prepared_path = ResourceInstaller(dest, manifest=manifest).prepare_alphamissense()

    assert prepared_path == target
    assert Path(str(target) + ".tbi").exists()


def test_prepare_cadd_validates_manual_file_and_index(tmp_path):
    source = _make_cadd_fixture(tmp_path)
    source_index = Path(str(source) + ".tbi")
    checksum = compute_checksum(source)
    index_checksum = compute_checksum(source_index)
    manifest = _test_cadd_manifest(checksum, index_checksum)
    dest = tmp_path / "resources"
    target = dest / "cadd" / "whole_genome_SNVs.tsv.gz"
    target.parent.mkdir(parents=True)
    target.write_bytes(source.read_bytes())
    Path(str(target) + ".tbi").write_bytes(source_index.read_bytes())

    prepared_path = ResourceInstaller(dest, manifest=manifest).prepare_cadd()

    assert prepared_path == target


def test_check_reports_installed_alphamissense_as_valid(tmp_path):
    source = _make_alphamissense_fixture(tmp_path)
    checksum = compute_checksum(source)
    manifest = _test_manifest(checksum)
    dest = tmp_path / "resources"
    target = dest / "alphamissense" / "AlphaMissense_hg38.tsv.gz"
    target.parent.mkdir(parents=True)
    target.write_bytes(source.read_bytes())
    pysam.tabix_index(
        str(target),
        seq_col=0,
        start_col=1,
        end_col=1,
        meta_char="#",
        force=True,
    )

    results = ResourceInstaller(dest, manifest=manifest).check()

    assert results["alphamissense"]["ok"] is True
    assert results["alphamissense"]["messages"] == []


def test_check_reports_installed_cadd_as_valid(tmp_path):
    source = _make_cadd_fixture(tmp_path)
    source_index = Path(str(source) + ".tbi")
    checksum = compute_checksum(source)
    index_checksum = compute_checksum(source_index)
    manifest = _test_cadd_manifest(checksum, index_checksum)
    dest = tmp_path / "resources"
    target = dest / "cadd" / "whole_genome_SNVs.tsv.gz"
    target.parent.mkdir(parents=True)
    target.write_bytes(source.read_bytes())
    Path(str(target) + ".tbi").write_bytes(source_index.read_bytes())

    results = ResourceInstaller(dest, manifest=manifest).check(["cadd"])

    assert results["cadd"]["ok"] is True
    assert results["cadd"]["messages"] == []


def test_write_config_uses_installed_alphamissense(tmp_path):
    manifest = _test_manifest("dummy")
    dest = tmp_path / "resources"
    am_path = dest / "alphamissense" / "AlphaMissense_hg38.tsv.gz"
    am_path.parent.mkdir(parents=True)
    am_path.write_text("placeholder", encoding="utf-8")

    text = ResourceInstaller(dest, manifest=manifest).write_config()

    config = yaml.safe_load(text)
    assert config["resources"]["alphamissense_file"] == str(am_path)
    assert config["resources"]["lcr_tree_file"] is None
    assert config["resources"]["ensembl_file"] is None
    assert config["resources"]["cadd_file"] is None
    assert config["resources"]["gnomad_dir"] is None


def test_prepare_check_and_write_config_use_manual_lcr_and_ensembl(tmp_path):
    manifest = _test_manual_resource_manifest()
    dest = tmp_path / "resources"
    lcr_path = dest / "lcr" / "repeatmasker_interval_trees.pkl"
    ensembl_path = dest / "ensembl" / "ensembl_genes_exons_stats_23-02-2025.txt"
    _write_lcr_fixture(lcr_path)
    _write_ensembl_fixture(ensembl_path)

    installer = ResourceInstaller(dest, manifest=manifest)
    prepared = installer.prepare(["lcr", "ensembl"])

    assert prepared["lcr"] == lcr_path
    assert prepared["ensembl"] == ensembl_path

    results = installer.check(["lcr", "ensembl"])
    assert results["lcr"]["ok"] is True
    assert results["ensembl"]["ok"] is True

    config = yaml.safe_load(installer.write_config())
    assert config["resources"]["lcr_tree_file"] == str(lcr_path)
    assert config["resources"]["ensembl_file"] == str(ensembl_path)


def test_write_config_uses_installed_cadd(tmp_path):
    manifest = _test_cadd_manifest("dummy", "dummy")
    dest = tmp_path / "resources"
    cadd_path = dest / "cadd" / "whole_genome_SNVs.tsv.gz"
    cadd_path.parent.mkdir(parents=True)
    cadd_path.write_text("placeholder", encoding="utf-8")

    text = ResourceInstaller(dest, manifest=manifest).write_config()

    config = yaml.safe_load(text)
    assert config["resources"]["cadd_file"] == str(cadd_path)
    assert config["resources"]["alphamissense_file"] is None


def test_check_reports_missing_alphamissense(tmp_path):
    manifest = _test_manifest("dummy")

    results = ResourceInstaller(tmp_path / "resources", manifest=manifest).check()

    assert results["alphamissense"]["ok"] is False
    assert "Missing file" in results["alphamissense"]["messages"][0]


def test_prepare_ensembl_df_replaces_zero_and_missing_exon_lengths(tmp_path):
    import numpy as np
    import pandas as pd

    from gordian_scoring.resources.manager import ResourceManager

    ensembl_data = pd.DataFrame(
        {
            "gene_id": ["GENE1", "GENE2", "GENE3", "GENE4"],
            "exons_length": [100.0, 201.0, 0.0, np.nan],
        }
    )

    ensembl_path = tmp_path / "ensembl_test.txt"

    ensembl_data.to_csv(
        ensembl_path,
        sep="\t",
        index=False,
    )

    manager = ResourceManager(
        {
            "ensembl_file": str(ensembl_path),
        }
    )

    result = manager.prepare_ensembl_df()

    expected_lengths = [100.0, 201.0, 150.5, 150.5]

    np.testing.assert_allclose(
        result["exons_length"].to_numpy(),
        expected_lengths,
    )

    np.testing.assert_allclose(
        result["exons_length_log"].to_numpy(),
        np.log10(expected_lengths),
    )


def _test_installable_reference_manifest(tmp_path):
    manifest = _test_manual_resource_manifest()
    source_dir = tmp_path / "source"

    for resource_name, writer in [
        ("lcr", _write_lcr_fixture),
        ("ensembl", _write_ensembl_fixture),
    ]:
        spec = manifest["resources"][resource_name]
        source = source_dir / spec["filename"]
        writer(source)

        spec.update(
            {
                "checksum_type": "sha256",
                "checksum": compute_checksum(source, "sha256"),
                "urls": [source.as_uri()],
                "install_available": True,
            }
        )

    return manifest


def test_install_lcr_and_ensembl_downloads_and_validates_resources(tmp_path):
    manifest = _test_installable_reference_manifest(tmp_path)
    dest = tmp_path / "resources"

    installer = ResourceInstaller(dest, manifest=manifest)
    installed = installer.install(["lcr", "ensembl"])
    results = installer.check(["lcr", "ensembl"])

    local_manifest = yaml.safe_load((dest / "manifest.yaml").read_text())

    for resource_name in ["lcr", "ensembl"]:
        spec = manifest["resources"][resource_name]
        expected_path = dest / resource_name / spec["filename"]

        assert installed[resource_name] == expected_path
        assert expected_path.exists()
        assert compute_checksum(expected_path, "sha256") == spec["checksum"]
        assert results[resource_name]["ok"] is True

        metadata = local_manifest["resources"][resource_name]
        assert metadata["path"] == str(expected_path)
        assert metadata["checksum"] == spec["checksum"]
        assert metadata["checksum_type"] == "sha256"
        assert metadata["version"] == spec["version"]


@pytest.mark.parametrize("resource_name", ["lcr", "ensembl"])
def test_install_reference_resource_rejects_invalid_checksum(tmp_path, resource_name):
    manifest = _test_installable_reference_manifest(tmp_path)
    manifest["resources"][resource_name]["checksum"] = "0" * 64

    dest = tmp_path / "resources"
    installer = ResourceInstaller(dest, manifest=manifest)

    with pytest.raises(ValueError, match="failed checksum validation"):
        installer.install([resource_name])

    assert not (dest / "manifest.yaml").exists()
