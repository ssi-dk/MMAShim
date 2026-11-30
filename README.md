# MMAShim
MMAShim is a shim between MMASeq and uSymph. It abstracts the logic of running MMASeq
away so uSymph can model it as unconditionally running an opaque shell command.

The overall data flow is:
* uSymph runs a species classifier, currently rMLST and writes it to the DB
  as part of normal uSymph operation
* To invoke MMASeq it makes a JSON file with some sample metadata and the rMLST
  information.
* Then invokes MMAShim pointing to that JSON file
* MMAShim then selects the appropriate MMASeq workflow(s) to run, builds the
  MMASeq inputs, and runs MMASeq via a subprocess. Then it parses MMASeq's
  results and outputs them to a JSON
* uSymph reads the JSON, does minimal validation and puts it in the DB.

## Usage

```
MMAShim --input input.json --output result.json --outdir work/ \
    --mmaseq-manifest /path/to/mmaseq/pixi.toml --deploy-dir /path/to/deploy [--threads 4]
```

`--outdir` must be missing or empty. It receives MMASeq's samplesheet, logs and output.

Exit code 0 means `result.json` was written, including when MMASeq had nothing to run.
Any other exit code is a failure, with the reason on stderr, and no `result.json`.

## Input JSON

See `example.json`. Every key is required.

| Key | Type | Meaning |
| --- | --- | --- |
| `version` | `1` | Input schema version |
| `supplying_lab` | string or null | Lab that supplied the sample |
| `surveillance_id` | string or null | Sample's SurveillanceID |
| `declared_organism` | string or null | Organism from the sample metadata, as free text |
| `rMLST` | object or null | Bifrost's rMLST call: `match`, `rank` (string or null) and `percentage` (strings) |
| `read_paths` | two strings | Absolute paths of the paired-end FASTQ files |
| `assembly_path` | string | Absolute path of the assembly |

The rMLST call is only trusted when its percentage exceeds 80 and its rank, if given, is `Species`.

## Result JSON

```json
{
  "version": 1,
  "status": "completed",
  "reason": null,
  "configs": [{"role": "observed", "config": "K_pneumoniae.yaml"}],
  "results": [{"key": "plasmidfinder_3_plasmid", "value": "IncFIB(K)*"}]
}
```

`status` is `completed`, or `not_applicable` with a `reason` when no config applies.
Keys from the declared organism's config are prefixed with `declared_`. Keys are unique.

## Installation

Install from this GitHub. Only install from released tags.

## Releasing

Bump `version` in `pyproject.toml`, then publish a GitHub release tagged `v<version>`.
The `release.yml` workflow checks the tag matches the version, builds the sdist and
wheel, and attaches them to the release.
