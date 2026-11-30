# Troubleshooting

This guide describes common problems that may occur during GORDIAN installation, resource preparation, annotation, and scoring.

## Installation problems

### GORDIAN command not found

If the terminal displays a `command not found` message when running a GORDIAN command, make sure that the Python environment in which GORDIAN was installed is activated.

```bash
source gordian-env/bin/activate
```

Adjust the path if your environment is stored in a different directory.

Check whether GORDIAN is installed in the active environment:

```bash
python -m pip show gordian-scoring
```

If the package is not installed, run:

```bash
python -m pip install gordian-scoring
```

Verify the installation:

```bash
gordian-score --help
```

### Incorrect Python version

GORDIAN requires Python 3.11 or later.

Check the Python version in your active environment:

```bash
python --version
```

If necessary, create a new environment using a supported Python version.

### Dependency installation fails

Make sure that you are using a supported Python version and that your Python environment is activated.

Update pip and retry the installation:

```bash
python -m pip install --upgrade pip
python -m pip install gordian-scoring
```

GORDIAN has been developed and tested on Linux. Compatibility with Windows and macOS has not yet been verified.

If installation still fails, retain the complete error message when reporting the problem.

## Reference resource problems

### Resource download fails

Check your internet connection, available disk space, and write permissions for the destination directory.

Resources can be installed individually. For example:

```bash
gordian-resources install --dest /path/to/gordian-resources --resources cadd
```

If automatic installation fails, follow the manual installation procedure described in the [reference resources guide](resources.md#manual-installation).

### Insufficient disk space

Reference resources may require substantial disk space, particularly during download and preparation.

On Linux, available disk space can be checked using:

```bash
df -h /path/to/gordian-resources
```

The destination directory must already exist when running this command.

To reduce storage requirements, consider:

- Installing only the resources needed for your analysis.
- Preparing gnomAD resources only for chromosomes represented in your input data.
- Allowing GORDIAN to remove source gnomAD VCF files after successful conversion.
- Using a destination directory located on a disk with more available space.

### Missing or invalid reference resource

Check the installed resources:

```bash
gordian-resources check --dest /path/to/gordian-resources --resources alphamissense cadd gnomad lcr ensembl
```

If a resource is reported as missing or invalid, check its filename, location, and format.

Compressed annotation files may also require a corresponding tabix index.

See the [reference resources guide](resources.md) for the expected directory structure and file formats.

### Resource exists but GORDIAN cannot find it

Check the paths defined in the `resources` section of your YAML configuration file.

To generate a configuration block containing the resource paths, run:

```bash
gordian-resources write-config --dest /path/to/gordian-resources
```

Copy the generated block into your configuration file.

Absolute paths are recommended, particularly when running GORDIAN from different directories.

## Input data and configuration problems

### Input file cannot be found

Check that the path provided with the `-i` argument points to an existing file.

You can display your current working directory using:

```bash
pwd
```

To avoid problems related to the current working directory, provide absolute paths:

```bash
gordian-validate -i /path/to/input_data.txt -c /path/to/config.yaml -o /path/to/results
```

If a path contains spaces, enclose it in quotation marks.

### Configuration file cannot be read

Check that:

- The file exists at the specified location.
- The file is saved as plain text.
- YAML indentation is correct.
- Spaces are used instead of tabs.
- Boolean values are written as `true` or `false`.
- Missing or unused mappings are represented as `null` without quotation marks.

Compare your configuration with the [example configuration file](../examples/example_raw_config.yaml).

For additional information, see the [configuration guide](configuration.md).

### Required column is missing

Compare the column names in the input file with the mappings in the `required_columns` section of your configuration file.

Column names must match exactly, including uppercase and lowercase letters.

If an annotation has not yet been generated, set the corresponding mapping to `null` and add the annotation using `gordian-annotate`.

After annotation, update the configuration file before running `gordian-score`.

### Validation reports warnings

Not all validation warnings require manual correction.

For example, a missing variant identifier represented by a period (`.`) does not necessarily prevent scoring.

Malformed genotype or allele depth values require more attention, as they may affect the interpretation of variants.

See the [validation guide](validation.md) for examples and recommended corrective actions.

## Annotation problems

### A large proportion of variants remain unannotated

Check the following:

- The genome assembly of the input data matches that of the reference resources.
- Genomic positions and reference and alternate alleles are correct.
- The relevant chromosome-specific resources are available.
- The variant types are covered by the selected annotation resource.

Not every variant is expected to have an annotation in every reference database. For example, AlphaMissense provides scores for missense variants, whereas the CADD SNV resource contains single-nucleotide variant scores.

A missing annotation does not necessarily indicate an annotation error.

### Annotation takes a long time

Annotation time depends on the number of variants, selected resources, available memory, CPU performance, and disk access speed.

To inspect the available parallel-processing options, run:

```bash
gordian-annotate --help
```

Adjust the `--threads` parameter according to the available hardware.

Only request annotations that are missing from your input data.

Review the generated logs to identify the annotation step responsible for the long processing time.

## Scoring problems

### Scoring fails after successful annotation

GORDIAN does not automatically update the YAML configuration file during annotation.

Make sure that newly generated columns are correctly mapped:

| Configuration field | Generated column |
| --- | --- |
| `cadd_score` | `CADD` |
| `alpha_missense` | `AlphaMissense_score` |
| `snp_in_lcr` | `SNP_in_LCR` |
| `gnomad_af` | Selected allele frequency column, e.g. `AF_fin` |

Validate the annotated input file using the updated configuration before running scoring again.

### Some genes are missing from the output

Check the gene selection and variant filtering settings in your configuration file, particularly:

- `only_protein_coding`
- `remove_pseudogenes`
- `remove_intronic`
- `MAF_threshold`

Variants classified as `MODIFIER` are also excluded from scoring when the default VEP impact mapping is used.

Review the input gene identifiers and generated log files.

### Scores differ between analyses

Differences in GORDIAN scores may result from differences in:

- GORDIAN package versions.
- Input variant data.
- Variant annotation resources or their versions.
- Selected population allele frequencies.
- Custom allele frequencies.
- Genotype representation.
- Gene length normalisation.
- Variant filtering and gene selection.
- Annotation weights and scoring thresholds.

GORDIAN records run metadata, including the package version and configuration, in the `logs/` subdirectory of the output directory.

Compare the configurations and logs from both analyses to identify potential differences.

When comparing samples or cohorts, use consistent annotation resources, scoring parameters, and data preparation procedures.

### High memory usage

Large genomic variant datasets may require substantial memory during processing.

When using the default VEP impact mapping, variants classified as `MODIFIER` can be removed from the input data before running GORDIAN without affecting the resulting scores.

This can reduce input file size and processing requirements.

Avoid introducing additional variant filtering solely to reduce memory usage without considering its effect on the resulting gene-level scores.

If memory-related problems persist, review the logs and consider running GORDIAN on a system with more available memory.

## Reporting a problem

If the problem persists, prepare the following information before reporting an issue:

- GORDIAN package version.
- Python version.
- Operating system.
- Command used to run GORDIAN.
- Relevant configuration settings.
- Complete error message.
- Relevant log files.
- A small example dataset that reproduces the problem, if possible.

The installed versions can be checked using:

```bash
python --version
python -m pip show gordian-scoring
```

Problems can be reported through [GitHub Issues](https://github.com/Aleksandra795/GORDIAN/issues).

Do not include patient identifiers, confidential genomic data, credentials, or other sensitive information in public issue reports. Check the contents of configuration and log files before sharing them. Whenever possible, provide a synthetic example that reproduces the problem.

---

[Return to the main README](../README.md)
