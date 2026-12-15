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
* uSymph reads the JSON, does minimal validation and puts its results in the DB,
  one row `(RunID, ResultKey, ResultValue)` per result, without transforming them.
* MMAparse reads the results from uSymph's REST API, and transforms them for
  presentation, e.g. to Excel.

## Responsibility

MMAShim decides *what is kept*. MMAparse decides *how it is presented*.

If a lab changing its mind about some logic would require re-running MMASeq on every
sample, the logic belongs in MMAShim: selecting configs, validating MMASeq's output,
and filtering out low-quality hits with fixed cutoffs. Otherwise it belongs in
MMAparse: e.g. marking imprecise hits with `*`, reclassifying AMR groups, or renaming.

Therefore, every hit MMAShim keeps must carry everything MMAparse needs for its
transforms, such as the hit's identity and template coverage.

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
  "version": 2,
  "status": "completed",
  "reason": null,
  "configs": [{"role": "observed", "config": "K_pneumoniae.yaml"}],
  "results": [
    {"key": "mmashim_status", "value": "completed"},
    {"key": "mmashim_config_observed", "value": "K_pneumoniae.yaml"},
    {"key": "plasmidfinder_3_plasmid", "value": "IncFIB(K)"},
    {"key": "plasmidfinder_3_identity", "value": "0.9712"}
  ]
}
```

`status` is `completed`, or `not_applicable` with a `reason` when no config applies.
Keys are unique.

## Result keys

uSymph stores only the `results`, so their keys are the contract between MMAShim and
the consumers of uSymph's database, such as MMAparse. Values are strings.

Keys describing the run itself:

| Key | Present | Value |
| --- | --- | --- |
| `mmashim_status` | always | `completed` or `not_applicable` |
| `mmashim_reason` | when `not_applicable` | Why no config applies |
| `mmashim_config_observed` | when the observed config ran | Config file, e.g. `K_pneumoniae.yaml` |
| `mmashim_config_declared` | when the declared config ran | Config file |

Keys of MMASeq's hits have the form `(declared_)?<tool>_<row>_<field>`, e.g.
`declared_kma_operon_3_identity`:
* `declared_` marks hits of the declared organism's config. Hits of the observed
  config have no prefix.
* `<tool>` is one of the tools below. Tool names may contain `_`.
* `<row>` is the hit's row in the tool's output file.
* Identities and coverages are fractions with four decimals, e.g. `0.9712`.

| Tool | Fields |
| --- | --- |
| `plasmidfinder` | `plasmid`, `identity`, `template_coverage`, `query_contig`, `template_accession` |
| `kma` | `template`, `identity`, `template_coverage` |
| `kma_operon` | `template`, `identity`, `template_coverage` |
| `chtyper` | `template`, `identity`, `template_coverage` |
| `kleborate` | `gene_symbol`, `identity`, `template_coverage`, `drug_class` (optional), `mutation` (optional) |
| `blastn` | `identity`, `template_coverage`, `query_id`, `template_id` |

Hits below the tools' quality cutoffs are not reported. Kept hits are reported
unmodified: e.g. a hit below 98% identity is not marked.

Changing the meaning of a key requires bumping `version`, and updating MMAparse.

## Installation

Install from this GitHub. Only install from released tags.

## Releasing

Bump `version` in `pyproject.toml`, then publish a GitHub release tagged `v<version>`.
The `release.yml` workflow checks the tag matches the version, builds the sdist and
wheel, and attaches them to the release.
