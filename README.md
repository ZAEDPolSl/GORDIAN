<p align="center">
  <img src="docs/assets/GORDIAN_Vertical_Logo_Full_Color.png" alt="GORDIAN logo" width="360">
</p>

# GORDIAN Scoring

GORDIAN is a command-line tool for validating, annotating, and scoring genomic variant data at the gene level. It is intended to be run from a terminal.

GORDIAN provides four command-line interfaces:

| Command | Purpose |
| --- | --- |
| `gordian-validate` | Checks whether an input file contains the required columns and whether their values use the expected formats. |
| `gordian-annotate` | Adds CADD PHRED scores, AlphaMissense scores, gnomAD allele frequencies, and low-complexity-region annotations required for scoring. |
| `gordian-score` | Computes gene-level scores from an annotated variant file. |
| `gordian-resources` | Downloads, prepares, validates, and configures the external resources used for annotation and scoring. |

## Requirements

- Python 3.10 or later
- A command-line terminal
- Sufficient disk space for the external annotation resources

GORDIAN is a command-line application. The Python API is not intended as a stable public interface.

## Installation

Using a dedicated Python environment is recommended to avoid dependency conflicts. If required, create one with Python's built-in `venv` module before installing GORDIAN.

### From PyPI, recommended

```bash
python -m pip install --upgrade pip

python -m pip install gordian-scoring
```

### Directly from GitHub

```console
python -m pip install git+https://github.com/OWNER/REPOSITORY.git
```

### Verify the installation

Run the following commands. Each command should display its help page without an error:

```bash
gordian-validate --help

gordian-annotate --help

gordian-score --help

gordian-resources --help

gordian-resources install --help
```

## Input data

The input must be a delimited text file, such as TXT, CSV, or TSV, derived from VCF data. Each row must describe one variant observed in one sample.

Validation and annotation require the following fields:

- chromosome
- genomic position
- reference allele
- alternate allele

Scoring additionally requires all fields mapped under `required_columns` in the configuration file.

Column names in the input file do not need to match GORDIAN's internal field names. The configuration file maps each required GORDIAN field to the corresponding input column.

### Important value formats

- Allele frequencies must be numeric values from 0 to 1.
- Allele depth values must contain one comma-separated value per allele, for example `34,0,12`.
- A period (`.`) commonly represents a missing value.
- Malformed values such as `.,.,.,10,` are not equivalent to ordinary missing values. GORDIAN may remove affected entries if they are not corrected before scoring.
- If the input contains multiallelic variants, configure `alt_index` using the allele-index column produced by the annotation tool, such as VEP.

## Configuration

GORDIAN uses a YAML configuration file. The file defines the input-column mapping, resource locations, and optional scoring behavior.

The following example shows the minimum structure required for scoring:

```yaml
required_columns:
  sample_id: "Sample"
  gene_name: "Ensembl_Gene_ID"
  genotype: "GT"
  allele_depth: "AD"
  vep_impact: "VEP.Impact"
  variant_id: "ID"
  chromosome: "Chromosome"
  position: "Start_Position"
  ref_allele: "Reference_Allele"
  alt_allele: "Allele"
  cadd_score: "CADD"
  snp_in_lcr: "SNP_in_LCR"
  gnomad_af: "AF_fin"
  alpha_missense: "AlphaMissense_score"

additional_columns:
  custom_af: null
  gene_func: null
  alt_index: null

resources:
  cadd_file: "/path/to/gordian-resources/cadd/whole_genome_SNVs.tsv.gz"
  gnomad_dir: "/path/to/gordian-resources/gnomad"
  lcr_tree_file: "/path/to/gordian-resources/lcr/repeatmasker_interval_trees.pkl"
  ensembl_file: "/path/to/gordian-resources/ensembl/ensembl_genes_exons_stats_23-02-2025.txt"
  alphamissense_file: "/path/to/gordian-resources/alphamissense/AlphaMissense_hg38.tsv.gz"
```

Replace the example column names with the actual names used in the input file. Replace `/path/to/gordian-resources` with the directory containing the external resources.

If an annotation is not present in the input data, set its mapping to `null` and add it with `gordian-annotate` before scoring. Existing CADD, AlphaMissense, or gnomAD annotations may be used instead, but results can differ when their versions or preprocessing methods differ from the resources supported by GORDIAN.

### Additional column mappings

| Setting | Description |
| --- | --- |
| `custom_af` | Optional input column containing an alternative allele frequency from a selected reference population. Values must be between 0 and 1. |
| `gene_func` | Functional-region column used when intronic variants are to be removed. |
| `alt_index` | Alternate-allele index for multiallelic loci, typically produced by VEP. |

For example, to use the `AF_HD` input column as the custom allele frequency:

```yaml
additional_columns:
  custom_af: "AF_HD"
```

## External resources

Large annotation resources are not distributed with the Python package. Their paths must be declared in the configuration file. 

GORDIAN requires:

| Resource | Required form |
| --- | --- |
| CADD SNV | bgzip-compressed, tabix-indexed SNV file, for example `whole_genome_SNVs.tsv.gz` and `whole_genome_SNVs.tsv.gz.tbi` |
| AlphaMissense | bgzip-compressed, tabix-indexed file, for example `AlphaMissense_hg38.tsv.gz` with a `.tbi` or `.csi` index |
| gnomAD | Directory containing chromosome-specific GORDIAN-compatible TSV files such as `gnomad.exomes.v4.1.sites.chr1.tsv` |
| LCR | Pickled interval-tree file, for example `repeatmasker_interval_trees.pkl` |
| Ensembl | Gene and exon statistics file used during scoring, for example `ensembl_genes_exons_stats_23-02-2025.txt` |

### Automatic installation

AlphaMissense, CADD SNV, and gnomAD exome allele-frequency data can be installed automatically:

```bash
gordian-resources install --dest /path/to/gordian-resources --resources alphamissense cadd gnomad

gordian-resources check --dest /path/to/gordian-resources --resources alphamissense cadd gnomad

gordian-resources write-config --dest /path/to/gordian-resources
```

The installer downloads the selected files, verifies checksums when available, validates tabix indexes, and prepares compact TSV files when required. The `write-config` command prints a YAML block containing the installed resource paths.

For gnomAD, GORDIAN downloads chromosome-specific v4.1 exome VCF files, extracts the required allele-frequency fields, validates the resulting TSV files, and removes the source VCF files after successful conversion. The prepared TSV files contain:

`AF`, `AF_afr`, `AF_amr`, `AF_asj`, `AF_eas`, `AF_fin`, `AF_mid`, `AF_nfe`, `AF_remaining`, `AF_sas`, and `AF_grpmax`.

Resources may also be installed separately:

```bash
gordian-resources install --dest /path/to/gordian-resources --resources alphamissense

gordian-resources install --dest /path/to/gordian-resources --resources cadd

gordian-resources install --dest /path/to/gordian-resources --resources gnomad
```

By default, gnomAD installation processes chromosomes 1 through 22. Use `--chromosomes` to select a subset:

```bash
gordian-resources install --dest /path/to/gordian-resources --resources gnomad --chromosomes 1

gordian-resources install --dest /path/to/gordian-resources --resources gnomad --chromosomes 1-10

gordian-resources install --dest /path/to/gordian-resources --resources gnomad --chromosomes 3,4,5
```

To retain the downloaded source VCF files after successful TSV generation, add `--keep-vcf-files`:

```bash
gordian-resources install --dest /path/to/gordian-resources --resources gnomad --keep-vcf-files
```

### Storage requirements

Resource installation requires substantial storage capacity. The compressed CADD GRCh38 v1.7 SNV file is approximately 81 GB. Individual gnomAD chromosome VCF files can be several gigabytes. Ensure that the destination disk has sufficient free space for both source files and generated outputs before starting the installation.

### Manual download fallback

If automatic installation fails, download the source files manually and place them under the exact names and directory structure shown below:

```text
/path/to/gordian-resources/
├── alphamissense/
│   └── AlphaMissense_hg38.tsv.gz
├── cadd/
│   ├── whole_genome_SNVs.tsv.gz
│   └── whole_genome_SNVs.tsv.gz.tbi
├── gnomad/
│   ├── gnomad.exomes.v4.1.sites.chr1.vcf.bgz
│   ├── gnomad.exomes.v4.1.sites.chr1.vcf.bgz.tbi
│   ├── gnomad.exomes.v4.1.sites.chr2.vcf.bgz
│   ├── gnomad.exomes.v4.1.sites.chr2.vcf.bgz.tbi
│   ├── ...
│   ├── gnomad.exomes.v4.1.sites.chrX.vcf.bgz
│   └── gnomad.exomes.v4.1.sites.chrX.vcf.bgz.tbi
├── lcr/
│   └── repeatmasker_interval_trees.pkl
└── ensembl/
    └── ensembl_genes_exons_stats_23-02-2025.txt
```

Official source files:

- [AlphaMissense GRCh38](https://zenodo.org/records/8208688/files/AlphaMissense_hg38.tsv.gz?download=1)
- [CADD GRCh38 v1.7 SNV file](https://kircherlab.bihealth.org/download/CADD/v1.7/GRCh38/whole_genome_SNVs.tsv.gz)
- [CADD GRCh38 v1.7 tabix index](https://kircherlab.bihealth.org/download/CADD/v1.7/GRCh38/whole_genome_SNVs.tsv.gz.tbi)
- [gnomAD exomes v4.1 chromosome 1 VCF](https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes/gnomad.exomes.v4.1.sites.chr1.vcf.bgz)
- [gnomAD exomes v4.1 chromosome 1 tabix index](https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes/gnomad.exomes.v4.1.sites.chr1.vcf.bgz.tbi)

For other gnomAD chromosomes, replace `chr1` in both URLs and filenames with the required chromosome, for example `chr2`, `chr22`. The LCR and Ensembl files are supplied separately by the GORDIAN project.

After downloading the files, prepare and validate them:

```bash
gordian-resources prepare --dest /path/to/gordian-resources --resources alphamissense cadd

gordian-resources prepare --dest /path/to/gordian-resources --resources gnomad

gordian-resources prepare --dest /path/to/gordian-resources --resources lcr ensembl

gordian-resources check --dest /path/to/gordian-resources --resources alphamissense cadd gnomad lcr ensembl

gordian-resources write-config --dest /path/to/gordian-resources
```

For AlphaMissense, `prepare` validates the downloaded file and creates a tabix index if required. For CADD, it validates the compressed file and its downloaded index. For gnomAD, it converts manually downloaded VCF files into GORDIAN-compatible TSV files, validates them, and removes the source VCF files by default. For LCR and Ensembl, it validates the expected file formats.

The `--keep-vcf-files` and `--chromosomes` options work with `prepare` in the same way as with `install`:

```bash
gordian-resources prepare --dest /path/to/gordian-resources --resources gnomad --keep-vcf-files

gordian-resources prepare --dest /path/to/gordian-resources --resources gnomad --chromosomes 21,22
```

## Quick start

The following workflow validates raw data, adds missing annotations, and computes gene-level scores. Use full paths if the input, configuration, or output directory is outside the current working directory.

### 1. Validate the input

```bash
gordian-validate -i example_raw_data.txt -c example_raw_config.yaml -o /path/to/output
```

Review the generated report before proceeding. Validation warnings identify potential problems but do not all have the same severity. See [Interpreting validation results](#interpreting-validation-results).

### 2. Add missing annotations

Select the annotation flags corresponding to fields that are missing from the input. The following example adds CADD, AlphaMissense, and low-complexity-region annotations:

```bash
gordian-annotate -i example_raw_data.txt -c example_raw_config.yaml --lcr --cadd --alphamissense -o /path/to/output
```

If annotation is slow, inspect the available parallel-processing option with:

```bash
gordian-annotate --help
```

Then set `--threads` to a value appropriate for the available hardware.

### 3. Compute gene scores

Use the annotated file created in the preceding step:

```bash
gordian-score -i /path/to/output/example_raw_data_annotated.txt -c example_raw_config.yaml -o /path/to/output
```

The scoring command produces one principal output which name is derived from the input filename:

| Output suffix | Contents |
| --- | --- |
| `_gordian_scoring.txt` | Sample-by-gene matrix of GORDIAN gene scores |

Log files are written to the `logs` subdirectory within the selected output directory.

## Interpreting validation results

The validator reports both critical data-format problems and non-critical warnings. Each result should be interpreted in the context of the affected field.

For example:

```text
Variant IDs (field 'variant_id'): [!] Detected identifiers not following rsID
format. Some variants may be incorrectly assigned. Example: row 2; ID value "."
```

In this case, `.` indicates a missing variant identifier rather than a malformed rsID. The scoring module attempts to handle ordinary missing values, so no manual correction is normally required. Nevertheless, correcting missing identifiers before scoring can improve confidence in variant assignment.

Warnings caused by malformed structured values require more attention. An allele-depth value such as `.,.,.,10,` does not provide a valid depth for every allele. If it is not corrected, GORDIAN may remove the affected entry during scoring.

Recommended validation procedure:

1. Compare the input columns and representative values with the example data.
2. Distinguish ordinary missing values from malformed or structurally incomplete values.
3. Correct invalid genotype, allele-depth, coordinate, and allele-frequency values before scoring.
4. Run `gordian-validate` again after making corrections.
5. If an error remains, retain the validation report and log files when requesting support.

## Advanced scoring options

The following optional section controls methodological mappings, thresholds, and post-processing behavior:

```yaml
vep_mapping:
  MODIFIER: 0
  LOW: 1
  MODERATE: 2
  HIGH: 3

cadd_thresholds:
  low: 20
  high: 30
  scores: [1, 2, 3]

alpha_missense_other_variants:
  am_other_weight: 0.34

options:
  use_gene_length: true
  discrete_genotype: false
  remove_intronic: false
  remove_pseudogenes: true
  only_protein_coding: true
  MAF_threshold: null
```

### Methodological parameters

`vep_mapping`, `cadd_thresholds`, and `alpha_missense_other_variants` affect the contribution of annotations to the score. Although these values are configurable, changing their defaults is not recommended unless the modified scoring model is methodologically justified and independently validated. Results obtained with altered weights or thresholds may not be directly comparable with standard GORDIAN results.

### Processing options

| Option | Meaning |
| --- | --- |
| `use_gene_length` | Scales gene scores using gene length when set to `true`. |
| `discrete_genotype` | Uses a discrete genotype representation, such as 0, 1, and 2, instead of the continuous representation when set to `true`. |
| `remove_intronic` | Removes intronic variants when set to `true`. This requires a valid `gene_func` column mapping. |
| `remove_pseudogenes` | Removes pseudogenes when set to `true`. |
| `only_protein_coding` | Retains only protein-coding genes when set to `true`. |
| `MAF_threshold` | Retains variants below the specified minor allele frequency. For example, `0.01` retains variants with MAF below 1%. Use `null` to disable this filter. |

## Reproducibility considerations

Annotation and scoring results depend on the versions and preprocessing of external resources. Record the GORDIAN version, configuration file, resource versions, selected gnomAD population frequency, and all non-default options used in each analysis. Do not compare results from different resource versions or modified scoring weights without accounting for these methodological differences.

