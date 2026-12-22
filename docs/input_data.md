# Input data

GORDIAN accepts genomic variant data in a tabular text format. The input file is typically generated from a VCF file and contains genotype information, variant annotations, and sample identifiers.

This guide describes the required input fields, supported value formats, and considerations for preparing data before annotation and scoring.

## File format

Input data must be provided as a delimited text file (TXT, TSV, or CSV) with a header containing column names.

Each row must represent a variant observed in a single sample. The input file may contain data from multiple samples.

VCF files cannot be used directly as GORDIAN input and must first be converted into a tabular format.

An example input file is available in the [examples directory](../examples/example_raw_data.txt).

## Required fields

The information required by GORDIAN depends on whether the input data are being annotated or scored.

### Variant annotation

The following fields are required to identify genomic variants during annotation:

| Configuration field | Description | Example value |
| --- | --- | --- |
| `chromosome` | Chromosome | 17 |
| `position` | Genomic position | 7675088 |
| `ref_allele` | Reference allele | G |
| `alt_allele` | Alternate allele | A |

When using the reference resources provided for GORDIAN, genomic coordinates must correspond to the GRCh38 human reference genome.

### Gene-level scoring

In addition to variant coordinates and alleles, scoring requires the following information:

| Configuration field | Description | Example value |
| --- | --- | --- |
| `sample_id` | Sample identifier | Sample_01 |
| `gene_name` | Gene identifier | ENSG00000141510 |
| `genotype` | Genotype (GT) | 0/1 |
| `allele_depth` | Allele depth (AD) | 24,18 |
| `vep_impact` | Predicted variant impact | MODERATE |
| `variant_id` | Variant identifier | rs123456 |
| `cadd_score` | CADD Phred score | 25.4 |
| `alpha_missense` | AlphaMissense score | 0.85 |
| `snp_in_lcr` | Low-complexity-region annotation | See example input |
| `gnomad_af` | Population allele frequency | 0.001 |

CADD, AlphaMissense, LCR, and gnomAD annotations can be added using `gordian-annotate` if they are not already available in the input file.

GORDIAN does not perform VEP annotation. Gene identifiers and VEP impact annotations must be provided in the input data.

## Optional fields

Additional columns may be used depending on the analysis requirements.

| Configuration field | Description |
| --- | --- |
| `custom_af` | Alternative allele frequency from a selected reference population or dataset. |
| `gene_func` | Functional-region annotation used when removing intronic variants. |
| `alt_index` | Alternate-allele index used to identify the corresponding allele at multiallelic loci. |

These fields are mapped in the `additional_columns` section of the YAML configuration file.

See the [configuration guide](configuration.md) for more information.

## Column names

GORDIAN does not require predefined column names in the input file. Instead, column names are mapped to GORDIAN fields in the YAML configuration file.

For example, an input file may contain the following columns:

| Patient_ID | Gene | GT | AD |
| --- | --- | --- | --- |
| Sample_01 | ENSG00000141510 | 0/1 | 24,18 |
| Sample_02 | ENSG00000141510 | 1/1 | 0,42 |
| Sample_01 | ENSG00000139618 | 0/1 | 31,12 |

The corresponding configuration would contain:

```yaml
required_columns:
  sample_id: "Patient_ID"
  gene_name: "Gene"
  genotype: "GT"
  allele_depth: "AD"
```

This example shows only a subset of the required fields. A complete configuration file must contain all mappings required for the analysis.

Column names in the configuration file must match those in the input file exactly.

## Value formats

### Genotype (GT)

Genotype values should follow the allele-index notation used in VCF files.

Examples:

| Value | Description |
| --- | --- |
| `0/0` | Homozygous reference genotype |
| `0/1` | Heterozygous genotype |
| `1/1` | Homozygous alternate genotype |
| `0/2` | Heterozygous genotype involving the second alternate allele |
| `1/2` | Genotype containing two different alternate alleles |

### Allele depth (AD)

Allele depth values must contain comma-separated read counts corresponding to individual alleles, with the reference allele listed first.

For example:

| AD value | Interpretation |
| --- | --- |
| `24,18` | 24 reads supporting the reference allele and 18 supporting the alternate allele |
| `0,42` | No reads supporting the reference allele and 42 supporting the alternate allele |
| `34,0,12` | 34 reads supporting the reference allele, 0 supporting the first alternate allele, and 12 supporting the second alternate allele |

The order of allele depth values must correspond to the allele indices used in the genotype.

### VEP impact

GORDIAN uses the four standard VEP impact categories:

- `MODIFIER`
- `LOW`
- `MODERATE`
- `HIGH`

The numerical mapping of these categories is defined in the scoring configuration. Changing the default mapping modifies the scoring methodology.

### Allele frequencies

Allele frequencies must be provided as numerical values between 0 and 1.

| Value | Interpretation |
| --- | --- |
| `0.001` | 0.1% |
| `0.01` | 1% |
| `0.05` | 5% |
| `0` | Allele frequency equal to zero |

The same format applies to gnomAD allele frequencies and custom allele frequencies.

A missing allele frequency should not be replaced with zero unless zero is the actual reported value.

### CADD and AlphaMissense scores

GORDIAN uses CADD Phred scores and AlphaMissense scores as additional information about variants.

CADD Phred scores should not be confused with CADD raw scores.

## Multiallelic variants

A genomic locus may contain more than one alternate allele.

For example:

| Field | Value |
| --- | --- |
| REF | A |
| ALT | C,G |
| GT | 0/2 |
| AD | 34,0,12 |

In this example, the genotype contains the reference allele and the second alternate allele (`G`).

When preparing a tabular file containing multiallelic variants, the relationship between the alternate allele, genotype, and allele depth must be preserved.

Configure `alt_index` using the column containing the alternate-allele index, such as the allele-index field generated by VEP.

```yaml
additional_columns:
  alt_index: "ALLELE_NUM"
```

Replace `ALLELE_NUM` with the actual column name in your input file.

## Missing and malformed values

A period (`.`) is commonly used to represent missing information in VCF-derived data.

Missing values and malformed values should be distinguished when preparing input data.

For example:

| Value | Context | Interpretation |
| --- | --- | --- |
| `.` | Variant ID | Missing identifier |
| `.` | Allele frequency | Missing frequency |
| `.,.,.,10,` | Allele depth | Malformed or incomplete allele-depth information |
| `24,18` | Allele depth | Valid allele-depth format |

GORDIAN can handle certain missing values during scoring. However, malformed or incomplete values may prevent correct interpretation of a variant and may result in the affected entries being removed during processing.

Do not replace missing values with arbitrary numbers simply to avoid validation warnings.

## Data preparation checklist

Before running GORDIAN, check that:

- The input file is in a tabular text format.
- The file contains column names.
- Each row represents a variant associated with a single sample.
- Sample and gene identifiers are consistent throughout the dataset.
- Genomic coordinates match the reference genome used by the annotation resources.
- Reference and alternate alleles are correctly represented.
- Genotype and allele depth values preserve their original allele relationships.
- Allele frequencies are expressed as values between 0 and 1.
- Multiallelic variants are handled appropriately.
- All required column mappings are defined in the configuration file.

## Validate the input data

We recommend validating the input file before annotation or scoring:

```bash
gordian-validate -i input_data.txt -c config.yaml -o results
```

Replace `input_data.txt` and `config.yaml` with the paths to your own files.

Review the validation report and correct invalid values before proceeding.

For information on interpreting validation warnings and errors, see the [validation guide](validation.md).

## Example files

The following files demonstrate the expected input structure and analysis workflow:

- [Example input data](../examples/example_raw_data.txt)
- [Example configuration](../examples/example_raw_config.yaml)
- [Example outputs](../examples/example_outputs/)

---

[Return to the main README](../README.md)
