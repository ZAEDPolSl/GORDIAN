# Running GORDIAN with Docker

GORDIAN can be run in a Docker container without installing Python or its dependencies directly on your system.

The Docker image contains GORDIAN and all required Python libraries. Input data and reference resources are stored outside the container.

## Requirements

- Docker installed and running.
- Access to the required reference resources.
- Sufficient disk space for input data, reference resources, and results.

The Docker workflow has been tested on Linux.

## Build the Docker image

From the root directory of the GORDIAN repository, run:

```bash
docker build -t gordian-scoring:local .
```

Verify the installation:

```bash
docker run --rm gordian-scoring:local gordian-score --help
```

## Prepare reference resources

Prepare the reference resources as described in the [reference resources guide](resources.md).

The resources are not included in the Docker image and can be reused across multiple containers and analyses.

When using Docker, resource paths in the YAML configuration file must refer to locations inside the container.

For example:

```yaml
resources:
  cadd_file: "/resources/cadd/whole_genome_SNVs.tsv.gz"
  gnomad_dir: "/resources/gnomad"
  lcr_tree_file: "/resources/lcr/repeatmasker_interval_trees.pkl"
  ensembl_file: "/resources/ensembl/ensembl_genes_exons_stats_23-02-2025.txt"
  alphamissense_file: "/resources/alphamissense/AlphaMissense_hg38.tsv.gz"
```

## Run GORDIAN scoring

The following example demonstrates scoring using the annotated dataset provided in the repository.

Create an output directory and copy the example configuration:

```bash
mkdir -p results
cp examples/example_raw_config.yaml results/config.yaml
```

Update the resource paths in `results/config.yaml` as shown above.

Run:

```bash
docker run --rm \
    --user "$(id -u):$(id -g)" \
    --mount "type=bind,source=$(pwd)/examples,target=/data,readonly" \
    --mount "type=bind,source=$(pwd)/results,target=/results" \
    --mount "type=bind,source=/path/to/gordian-resources,target=/resources,readonly" \
    gordian-scoring:local \
    gordian-score \
    -i /data/example_outputs/example_raw_data_annotated.txt \
    -c /results/config.yaml \
    -o /results
```

Replace `/path/to/gordian-resources` with the actual location of your reference resources.

The generated GORDIAN score matrix and run logs will be available in the local `results/` directory.

## Available commands

All GORDIAN commands are available inside the container:

```bash
docker run --rm gordian-scoring:local gordian-validate --help
docker run --rm gordian-scoring:local gordian-annotate --help
docker run --rm gordian-scoring:local gordian-score --help
docker run --rm gordian-scoring:local gordian-resources --help
```

See the [main README](../README.md) for the corresponding analysis workflow and command-line options.

## Understanding bind mounts

Bind mounts provide access to files stored outside the container.

| Location inside the container | Contents |
| --- | --- |
| `/data` | Input data |
| `/resources` | Reference resources |
| `/results` | Analysis results and configuration |

Input data and reference resources can be mounted in read-only mode to prevent accidental modifications.

The `--rm` option removes the container after execution. Files written to mounted directories remain available on your system.

On Linux, `--user "$(id -u):$(id -g)"` runs GORDIAN using your user and group identifiers, helping to avoid file ownership problems.

---

[Return to the main README](../README.md)
