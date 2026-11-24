# GORDIAN example

`example_raw_data.txt` contains a small valid GRCh38 input with two synthetic sample names and six real variant sites. Update the resource paths in `example_raw_config.yaml` before running the commands.

```bash
gordian-validate \
  --input examples/example_raw_data.txt \
  --config examples/example_raw_config.yaml

gordian-annotate \
  --input examples/example_raw_data.txt \
  --config examples/example_raw_config.yaml \
  --cadd --alphamissense --gnomad --lcr \
  --output example_run

gordian-score \
  --input example_run/example_raw_data_annotated.txt \
  --config examples/example_raw_config.yaml \
  --output example_run
```

`example_outputs` contains the annotation and scoring files generated with the resource versions recorded in the package resource manifest.
