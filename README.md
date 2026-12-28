<p align="center">
  <img src="docs/assets/GORDIAN_Vertical_Logo_Full_Color.png" alt="GORDIAN logo" width="360">
</p>

# GORDIAN

GORDIAN is a computational method for the quantitative interpretation of genetic variation at the gene level. It integrates genotype information, allele depth, population allele frequencies, and variant annotations to generate a sample-by-gene matrix of scores.

The resulting scores provide a numerical representation of genetic variation that can be used in downstream statistical analyses and machine learning.

A manuscript describing the GORDIAN methodology, implementation and validation is in preparation. For citation information, see the [Citation](#citation) section.

GORDIAN is distributed as a Python package (`gordian-scoring`) and can be run directly from the command line. No Python programming experience is required.

The package provides four commands:

| Command | Description |
| --- | --- |
| `gordian-resources` | Downloads and prepares external reference resources. |
| `gordian-validate` | Checks the structure and format of input data. |
| `gordian-annotate` | Adds annotations required for GORDIAN scoring. |
| `gordian-score` | Computes gene-level scores for individual samples. |

## Requirements

- Linux operating system.
- Python 3.11 or later.
- Internet connection for downloading the package and reference resources.
- Sufficient disk space for the external reference resources (see [Reference resources](#reference-resources)).

GORDIAN has been developed and tested on Linux. Compatibility with Windows and macOS has not yet been verified.

## Installation

### 1. Check your Python installation

Open a terminal and run:

```bash
python3 --version
```

Make sure that Python 3.11 or later is installed.

### 2. Create a Python environment (recommended)

A separate Python environment keeps GORDIAN and its dependencies isolated from other Python packages installed on your system.

Create and activate a new environment:

```bash
python3 -m venv gordian-env
source gordian-env/bin/activate
```

Once activated, `(gordian-env)` should appear at the beginning of your terminal prompt.

The environment only needs to be created once. When opening a new terminal, activate the existing environment before running GORDIAN:

```bash
source gordian-env/bin/activate
```

### 3. Install GORDIAN

With the environment activated, run:

```bash
python -m pip install --upgrade pip
python -m pip install gordian-scoring
```

The required Python dependencies will be installed automatically.

### 4. Verify the installation

Run:

```bash
gordian-score --help
```

If the installation was successful, the command should display a list of available arguments and options.

Before running your first analysis, follow the instructions in the [Reference resources](#reference-resources) section.

### Docker

GORDIAN can also be run in a Docker container, without installing Python
or its dependencies directly on the host system.

For instructions on building the Docker image, configuring resources
and running GORDIAN in a container, see the [Docker guide](docs/docker.md).

## Reference resources

GORDIAN uses external reference resources for variant annotation and gene-level scoring. Due to their size, these files are not included in the Python package and need to be prepared separately before the first analysis.

The following resources are used by GORDIAN:

| Resource | Purpose |
| --- | --- |
| CADD | Variant deleteriousness scores |
| AlphaMissense | Missense variant pathogenicity scores |
| gnomAD | Population allele frequencies |
| LCR | Identification of variants located in low-complexity regions |
| Ensembl | Gene and exon statistics used for gene-level scoring |

The supported annotation resources are based on the GRCh38 human reference genome.

### 1. Download and prepare the resources

GORDIAN provides a dedicated command for downloading and preparing
external reference resources. All five resources can be installed
automatically.

First, choose a directory where the reference files will be stored.
Make sure that the selected disk has sufficient free space.

Run:

```bash
gordian-resources install --dest /path/to/gordian-resources --resources alphamissense cadd gnomad lcr ensembl
```

Replace `/path/to/gordian-resources` with the location where you want
to store the reference files.

**Storage requirements:** The reference files are large. The
compressed CADD file alone requires approximately 81 GB of disk
space. Additional space is needed for gnomAD files and their
processing. Downloading and preparing all resources may take a
considerable amount of time, depending on your internet connection
and hardware.

By default, the gnomAD installer downloads resources for chromosomes
1–22 and X. Individual resources or selected chromosomes can also
be installed separately.

If your input data already contain the required variant annotations,
you may not need to download all annotation resources. The Ensembl
resource is required for gene-level scoring.

The precomputed LCR and Ensembl resources are available on
[Zenodo](https://doi.org/10.5281/zenodo.25537032).

If you already have the reference files, you can reuse them without
downloading additional copies. See the
[reference resources guide](docs/resources.md) for individual
downloads and manual resource preparation.

### 2. Verify the resources

Once all resources have been prepared, check their availability and validity:

```bash
gordian-resources check --dest /path/to/gordian-resources --resources alphamissense cadd gnomad lcr ensembl
```

### 3. Generate resource configuration

Run:

```bash
gordian-resources write-config --dest /path/to/gordian-resources
```

This command displays a configuration block containing the paths to the reference files. Copy this block into the `resources` section of your GORDIAN configuration file.

The reference resources only need to be prepared once and can be reused in subsequent analyses.

For manual installation, individual resource downloads, supported file formats, and troubleshooting, see the [reference resources guide](docs/resources.md).

## Input data

GORDIAN accepts genomic variant data in a tabular text format (TXT, TSV, or CSV), typically generated from annotated VCF files. Each row must represent a variant observed in a single sample.

The input data should contain the following information:

| Field | Description | Example |
| --- | --- | --- |
| Sample ID | Unique sample identifier | Sample_01 |
| Gene ID | Gene identifier | ENSG00000141510 |
| Chromosome | Chromosome containing the variant | 17 |
| Position | Genomic position | 7675088 |
| Reference allele | Reference allele at the variant position | G |
| Alternate allele | Alternate allele | A |
| Variant ID | Variant identifier | rs123456 |
| Genotype (GT) | Sample genotype | 0/1 |
| Allele depth (AD) | Read counts supporting individual alleles | 24,18 |
| VEP impact | Predicted impact of the variant | MODERATE |

Additional annotations used for scoring include:

- CADD Phred scores.
- AlphaMissense scores.
- Population allele frequencies from gnomAD.
- Low-complexity-region (LCR) annotations.

If these annotations are not available in your input data, they can be added using `gordian-annotate`.

When using the reference resources provided for GORDIAN, genomic coordinates must correspond to the GRCh38 reference genome.

### Column names

GORDIAN does not require specific column names. Instead, the correspondence between your input columns and the fields expected by GORDIAN is defined in a configuration file.

### Example data

An example dataset and its corresponding configuration file are provided in this repository:

- [Example input data](examples/example_raw_data.txt)
- [Example configuration file](examples/example_raw_config.yaml)
- [Example output files](examples/example_outputs/)

We recommend running GORDIAN on the example dataset before analysing your own data.

## Configuration file

GORDIAN uses a YAML configuration file (`.yaml`) to identify the columns in your input data, locate the reference resources, and define scoring options.

Download the [example configuration file](examples/example_raw_config.yaml) and save a copy for your analysis, for example as `config.yaml`. You can edit this file using any plain-text editor.

### 1. Map your input columns

The `required_columns` section tells GORDIAN which columns in your input file contain the information required for scoring.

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
```

The names on the left are GORDIAN field names and must not be changed. The values on the right must match the column names in your input file.

For example, if your sample identifiers are stored in a column named `Patient_ID`, change:

```yaml
sample_id: "Sample"
```

to:

```yaml
sample_id: "Patient_ID"
```

If an annotation is missing from your input data and you intend to add it using `gordian-annotate`, set its value to `null`. For example:

```yaml
cadd_score: null
```

### 2. Set the reference resource paths

The `resources` section defines the locations of the external reference files.

If you prepared the resources using `gordian-resources`, run:

```bash
gordian-resources write-config --dest /path/to/gordian-resources
```

Replace the existing `resources` section in your configuration file with the generated YAML block.

### 3. Review optional settings

GORDIAN provides additional settings for variant filtering, gene selection, allele frequencies, and score calculation.

For a standard GORDIAN analysis, we recommend keeping the default scoring parameters.

A complete description of all configuration fields and available options can be found in the [configuration guide](docs/configuration.md).

### Editing YAML files

When editing the configuration file:

- Preserve the original indentation and use spaces instead of tabs.
- Make sure that column names match your input file exactly, including uppercase and lowercase letters.
- Use `null` without quotation marks to indicate an unavailable or unused field.
- Save the file with the `.yaml` extension.

You can check your input data and column mappings using `gordian-validate` before proceeding with the analysis.

## Quick start

This example demonstrates how to run a GORDIAN analysis, from input validation to gene-level scoring.

Before starting, make sure that:

- GORDIAN is installed and your Python environment is activated.
- The required reference resources are available.
- You have downloaded the [example input data](examples/example_raw_data.txt) and the [example configuration file](examples/example_raw_config.yaml).
- The resource paths in the configuration file have been updated.

Open a terminal and navigate to the directory containing the downloaded example files.

### 1. Validate the input data

```bash
gordian-validate -i example_raw_data.txt -c example_raw_config.yaml -o results
```

This command checks whether the input file contains the required information and whether the values are in the expected formats.

Review the validation report before proceeding. Not all warnings require manual correction. See the [validation guide](docs/validation.md) for information on how to interpret the reported issues.

### 2. Add missing annotations

```bash
gordian-annotate -i example_raw_data.txt -c example_raw_config.yaml --lcr --cadd --alphamissense -o results
```

This command adds low-complexity-region annotations, CADD scores, and AlphaMissense scores to the example dataset.

Select the annotation flags according to the annotations missing from your own data:

| Flag | Annotation |
| --- | --- |
| `--lcr` | Low-complexity regions |
| `--cadd` | CADD scores |
| `--alphamissense` | AlphaMissense scores |

If your input data already contain all the required annotations, you can skip this step.

Annotation can be computationally intensive. To see the available options, including parallel processing, run:

```bash
gordian-annotate --help
```

### 3. Update the configuration file

Before running the scoring command, update the `required_columns` section to include the newly generated columns.

| Annotation flag | Configuration field | Generated column |
| --- | --- | --- |
| `--cadd` | `cadd_score` | `CADD` |
| `--alphamissense` | `alpha_missense` | `AlphaMissense_score` |
| `--lcr` | `snp_in_lcr` | `SNP_in_LCR` |
| `--gnomad` | `gnomad_af` | Population-specific allele frequency column (e.g. `AF_fin`) |

For example, after adding CADD, AlphaMissense, and LCR annotations, update the corresponding fields in your configuration file:

```yaml
cadd_score: "CADD"
alpha_missense: "AlphaMissense_score"
snp_in_lcr: "SNP_in_LCR"
```

When using gnomAD annotations, select the allele frequency column appropriate for your study population.

Make sure that all required column mappings match the annotated input file before proceeding to scoring.

If you skipped the annotation step and all required columns are already mapped correctly, no changes are needed.


### 4. Compute GORDIAN scores

```bash
gordian-score -i results/example_raw_data_annotated.txt -c example_raw_config.yaml -o results
```

If you skipped the annotation step, use your original input file instead.

### 5. Explore the results

The main output file is:

`results/example_raw_data_annotated_gordian_scoring.txt`

This file contains a sample-by-gene matrix, where each row represents a sample, each gene is represented by a column, and the corresponding values are GORDIAN scores.

The matrix can be imported into statistical software or used as input for downstream data analysis and machine learning.

Log files are available in the `logs/` subdirectory of the output directory.

The expected results for this example are available in [example outputs](examples/example_outputs/).

### Running GORDIAN on your own data

To analyse your own dataset, repeat the workflow using your input file and an appropriately configured YAML file.

The following arguments are used across the analysis commands:

| Argument | Description |
| --- | --- |
| `-i` | Path to the input data file |
| `-c` | Path to the YAML configuration file |
| `-o` | Path to the output directory |

Absolute paths can be used if your files are located outside the current working directory.

To display all available options for a command, add `--help`.

## Documentation

Additional information on data preparation, configuration, and running GORDIAN is available in the following guides:

- [Reference resources](docs/resources.md) – supported resource versions, file formats, storage requirements, and manual installation.
- [Input data](docs/input_data.md) – required fields, supported value formats, missing values, and multiallelic variants.
- [Configuration](docs/configuration.md) – column mappings, optional settings, and scoring parameters.
- [Validation](docs/validation.md) – interpretation of validation reports and common input data problems.
- [Troubleshooting](docs/troubleshooting.md) – common installation and runtime issues.
- [Examples](examples/README.md) – example input data, configuration, and expected results.

## Reproducibility

GORDIAN automatically records run metadata, including the package version and configuration used for the analysis. This information is stored in the `logs/` subdirectory of the output directory.

To ensure reproducibility, retain the input data, configuration file, reference resource versions, and generated logs for each analysis.

The installed GORDIAN version can also be checked using:

```bash
python -m pip show gordian-scoring
```

We recommend using the default scoring parameters unless changes are methodologically justified. Modifying annotation weights, scoring thresholds, or reference resource versions may affect the resulting scores and their comparability across analyses.

When comparing samples or cohorts, use consistent annotation resources, population allele frequencies, and scoring settings.

## Citation

If you use GORDIAN in your research, please cite the software:

Suwalska, A. GORDIAN (Version 1.0.0).
https://doi.org/10.5281/zenodo.25725853

The accompanying manuscript will be linked here once publicly available.

If you use the precomputed genomic reference resources provided by
GORDIAN, please also cite the corresponding
[Zenodo dataset](https://doi.org/10.5281/zenodo.25537032).

## License

GORDIAN is distributed under the MIT License. See the [LICENSE](LICENSE) file for details.

External reference resources are subject to their respective licenses and terms of use.