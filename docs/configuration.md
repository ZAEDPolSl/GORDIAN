# Configuration

GORDIAN uses a YAML configuration file to define input column mappings, reference resource locations, data processing options, and scoring parameters.

An [example configuration file](../examples/example_raw_config.yaml) is provided in the repository. We recommend using this file as a starting point.

## Configuration structure

The configuration file is organised into the following sections:

| Section | Purpose |
| --- | --- |
| `required_columns` | Mapping of input columns required for annotation and scoring |
| `additional_columns` | Mapping of optional input columns |
| `resources` | Paths to external reference resources |
| `vep_mapping` | Numerical representation of VEP impact categories |
| `cadd_thresholds` | Thresholds and scores used for CADD annotations |
| `alpha_missense_other_variants` | Weight used for other variant types in the AlphaMissense scoring component |
| `options` | Data processing and scoring options |

The column mappings and resource paths must be adapted to your data and computing environment. The methodological parameters should generally remain unchanged.

## Required column mappings

The `required_columns` section defines the correspondence between GORDIAN fields and the column names in your input file.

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

| Field | Description |
| --- | --- |
| `sample_id` | Sample identifier |
| `gene_name` | Gene identifier |
| `genotype` | Genotype in VCF allele-index notation |
| `allele_depth` | Allele-specific read counts |
| `vep_impact` | VEP impact category |
| `variant_id` | Variant identifier |
| `chromosome` | Chromosome identifier |
| `position` | Genomic position |
| `ref_allele` | Reference allele |
| `alt_allele` | Alternate allele |
| `cadd_score` | CADD Phred score |
| `snp_in_lcr` | Low-complexity-region annotation |
| `gnomad_af` | Selected gnomAD allele frequency |
| `alpha_missense` | AlphaMissense score |

The field names on the left must not be changed. The values on the right must correspond to the column names in your input file.

For information on supported value formats, see the [input data guide](input_data.md).

### Missing annotations

If an annotation is not available in the input data and will be added using `gordian-annotate`, set the corresponding field to `null`.

For example:

```yaml
cadd_score: null
snp_in_lcr: null
alpha_missense: null
```

After annotation, update these mappings before running `gordian-score`:

```yaml
cadd_score: "CADD"
snp_in_lcr: "SNP_in_LCR"
alpha_missense: "AlphaMissense_score"
```

GORDIAN does not modify the configuration file automatically.

## Additional column mappings

The `additional_columns` section defines optional input fields.

```yaml
additional_columns:
  custom_af: null
  gene_func: null
  alt_index: null
```

| Field | Description |
| --- | --- |
| `custom_af` | Alternative allele frequency from a selected reference population or dataset |
| `gene_func` | Functional-region annotation used when removing intronic variants |
| `alt_index` | Alternate-allele index used for multiallelic variants |

Use `null` for fields that are not available or not required for your analysis.

### Custom allele frequency

GORDIAN allows users to provide their own allele frequencies, for example frequencies calculated from an independent reference cohort or a population-specific dataset.

These values must be expressed as numerical values between 0 and 1.

For example, if the input file contains a column named `AF_HD`:

```yaml
additional_columns:
  custom_af: "AF_HD"
  gene_func: null
  alt_index: null
```

When `custom_af` is provided, GORDIAN determines the allele frequency for each variant in the following order:

1. Use the custom allele frequency if available.
2. If the custom allele frequency is missing, use the selected gnomAD allele frequency.
3. If neither frequency is available, assign a value of `0.0`, treating the variant as very rare for scoring purposes.

Missing values, such as a period (`.`) or an empty field, trigger the use of the next available source.

An explicitly provided value of `0.0` is treated as a valid allele frequency, not as a missing value.

If no custom allele frequency column is provided, GORDIAN uses the selected gnomAD allele frequency directly, with the same default value for missing frequencies.

### Functional-region annotation

If intronic variants are to be removed during scoring, provide the name of the column containing the functional-region annotation.

For example:

```yaml
additional_columns:
  custom_af: null
  gene_func: "Functional_Region"
  alt_index: null
```

The `remove_intronic` option must also be enabled in the `options` section.

### Multiallelic variants

For input data containing multiallelic variants, provide the column containing the alternate-allele index.

For example, when using the `ALLELE_NUM` field generated by VEP:

```yaml
additional_columns:
  custom_af: null
  gene_func: null
  alt_index: "ALLELE_NUM"
```

This information allows GORDIAN to identify the corresponding alternate allele in genotype and allele-depth values.

## Reference resources

The `resources` section contains paths to the external files used for annotation and scoring.

```yaml
resources:
  cadd_file: "/path/to/gordian-resources/cadd/whole_genome_SNVs.tsv.gz"
  gnomad_dir: "/path/to/gordian-resources/gnomad"
  lcr_tree_file: "/path/to/gordian-resources/lcr/repeatmasker_interval_trees.pkl"
  ensembl_file: "/path/to/gordian-resources/ensembl/ensembl_genes_exons_stats_23-02-2025.txt"
  alphamissense_file: "/path/to/gordian-resources/alphamissense/AlphaMissense_hg38.tsv.gz"
```

| Field | Resource |
| --- | --- |
| `cadd_file` | Compressed CADD SNV annotation file |
| `gnomad_dir` | Directory containing chromosome-specific gnomAD TSV files |
| `lcr_tree_file` | Low-complexity-region interval-tree file |
| `ensembl_file` | Ensembl gene and exon statistics file |
| `alphamissense_file` | Compressed AlphaMissense annotation file |

If the resources were prepared using `gordian-resources`, the configuration block can be generated automatically:

```bash
gordian-resources write-config --dest /path/to/gordian-resources
```

Copy the generated YAML block into your configuration file.

Absolute paths are recommended to avoid problems when running GORDIAN from different working directories.

See the [reference resources guide](resources.md) for installation instructions and supported resource formats.

## Scoring methodology

The following parameters define components of the GORDIAN scoring methodology.

The default values are recommended for standard GORDIAN analyses.

### VEP impact mapping

VEP impact categories are represented numerically using the following default mapping:

```yaml
vep_mapping:
  MODIFIER: 0
  LOW: 1
  MODERATE: 2
  HIGH: 3
```

| VEP impact | Default value |
| --- | --- |
| `MODIFIER` | 0 |
| `LOW` | 1 |
| `MODERATE` | 2 |
| `HIGH` | 3 |

With the default mapping, variants classified as `MODIFIER` do not contribute to GORDIAN scores.

When working with large datasets, users may remove `MODIFIER` variants before running GORDIAN to reduce input file size and processing requirements. Under the default scoring methodology, this does not affect the resulting scores.

### CADD thresholds

The following parameters define the thresholds and associated numerical scores used for CADD annotations:

```yaml
cadd_thresholds:
  low: 20
  high: 30
  scores: [1, 2, 3]
```

| Parameter | Default value | Description |
| --- | --- | --- |
| `low` | 20 | Lower CADD Phred threshold |
| `high` | 30 | Upper CADD Phred threshold |
| `scores` | `[1, 2, 3]` | Numerical scores assigned to the three CADD score ranges |

### AlphaMissense weight for non-missense variants

AlphaMissense provides pathogenicity scores for missense variants. For non-missense variants, GORDIAN uses a predefined weight in the AlphaMissense component of the scoring model.

```yaml
alpha_missense_other_variants:
  am_other_weight: 0.34
```

The default weight assigned to non-missense variants is `0.34`.

## Processing and scoring options

The `options` section controls variant filtering, gene selection, genotype representation, and gene-level score calculation.

```yaml
options:
  use_gene_length: true
  discrete_genotype: false
  remove_intronic: false
  remove_pseudogenes: true
  only_protein_coding: true
  MAF_threshold: null
```

### Available options

| Option | Default | Description |
| --- | --- | --- |
| `use_gene_length` | `true` | Scales gene scores using gene length |
| `discrete_genotype` | `false` | Uses a discrete rather than continuous genotype representation when enabled |
| `remove_intronic` | `false` | Removes intronic variants when enabled |
| `remove_pseudogenes` | `true` | Removes pseudogenes when enabled |
| `only_protein_coding` | `true` | Retains only protein-coding genes when enabled |
| `MAF_threshold` | `null` | Applies a minor allele frequency threshold when specified |

### Gene length normalisation

```yaml
use_gene_length: true
```

By default, GORDIAN accounts for differences in gene length during gene-level score calculation.

Gene length is calculated based on exonic regions of a gene. The normalisation procedure is based on the distribution of gene lengths on a logarithmic scale.

A detailed description of the normalisation procedure is provided in the GORDIAN publication (see [Citation](../README.md#citation)).

To disable gene length normalisation, set:

```yaml
use_gene_length: false
```

### Genotype representation

GORDIAN supports two genotype representations: continuous and discrete.

```yaml
discrete_genotype: false
```

#### Continuous genotype representation (default)

The continuous representation is calculated using allele depth:

$$
G_{\mathrm{continuous}} = 2 \times \frac{AD_{\mathrm{alt}}}{DP}
$$

where:

- `AD_alt` is the read depth supporting the alternate allele.
- `DP` is the total read depth used in the calculation.

This representation produces a continuous value between 0 and 2, reflecting the proportion of reads supporting the alternate allele rather than relying solely on the called genotype.

For example, for a biallelic variant with an allele depth of `30,10`, where the total depth is 40:

$$
G_{\mathrm{continuous}} = 2 \times \frac{10}{40} = 0.5
$$

#### Discrete genotype representation

To use the discrete genotype representation, set:

```yaml
discrete_genotype: true
```

The discrete representation assigns one of three values based on the called genotype:

| Genotype category | Example GT values | Assigned value |
| --- | --- | --- |
| Homozygous reference | `0/0` | 0 |
| Heterozygous | `0/1`, `0/2`, `1/2` | 1 |
| Homozygous alternate | `1/1`, `2/2` | 2 |

Unlike the continuous representation, the discrete representation does not account for differences in the proportion of reads supporting the alternate allele.

When comparing samples or cohorts, use the same genotype representation throughout the analysis.

### Intronic variants

By default, intronic variants are not explicitly removed using this option.

```yaml
remove_intronic: false
```

To enable the removal of intronic variants, set:

```yaml
remove_intronic: true
```

A valid `gene_func` column mapping must also be provided in the `additional_columns` section. This column should contain functional annotations that allow intronic variants to be identified.

For example:

```yaml
additional_columns:
  gene_func: "Functional_Region"
```

Replace `Functional_Region` with the corresponding column name in your input file.

### Gene selection

The following options control which genes are included in the analysis:

```yaml
remove_pseudogenes: true
only_protein_coding: true
```

To include non-protein-coding genes, disable `only_protein_coding`.

To retain pseudogenes, disable `remove_pseudogenes`. The other gene-selection options must also allow their inclusion.

### Minor allele frequency threshold

By default, GORDIAN does not apply an explicit minor allele frequency threshold:

```yaml
MAF_threshold: null
```

An optional threshold can be specified to restrict the analysis to rare variants.

| Setting | Retained variants |
| --- | --- |
| `null` | No explicit allele frequency filtering |
| `0.05` | MAF < 5% |
| `0.01` | MAF < 1% |
| `0.001` | MAF < 0.1% |

For example:

```yaml
MAF_threshold: 0.01
```

Only variants with a minor allele frequency strictly below 0.01 are retained.

Applying a frequency threshold changes the set of variants contributing to gene-level scores. The threshold should be selected according to the objectives of the study.

## Editing the configuration file

YAML files can be edited using a plain-text editor. No Python programming is required.

When editing the file:

- Preserve the original indentation.
- Use spaces rather than tabs.
- Use `true` and `false` for Boolean settings.
- Use `null` without quotation marks for unavailable or disabled fields.
- Use a decimal point for numerical values, for example `0.01`.
- Ensure that mapped column names match the input file exactly.
- Ensure that resource paths point to existing files or directories.

Comments can be added using `#`. They are ignored when reading the configuration file.

For example:

```yaml
options:
  use_gene_length: true
  discrete_genotype: false
  remove_intronic: false
  remove_pseudogenes: true
  only_protein_coding: true
  MAF_threshold: 0.01  # Retain variants with MAF below 1%
```

## Validate your configuration and input data

Before scoring, run:

```bash
gordian-validate -i input_data.txt -c config.yaml -o results
```

This command checks the input data against the provided column mappings and reports potential problems.

See the [validation guide](validation.md) for information on interpreting the results.

## Reproducibility

Keep a copy of the configuration used for each analysis.

GORDIAN automatically records run metadata, including the package version and configuration, in the `logs/` subdirectory of the output directory.

When comparing samples or cohorts, use consistent scoring parameters, annotation resources, population allele frequencies, and processing options.

Results obtained using modified scoring parameters should not be assumed to be directly comparable with results obtained using the default GORDIAN methodology.

---

[Return to the main README](../README.md)
