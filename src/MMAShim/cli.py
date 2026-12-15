"""Command-line entry point: input JSON in, MMASeq run (or not), result JSON out.

Exit code 0 means the result JSON was written, whether or not MMASeq ran.
Any other exit code is a failure, and no result JSON is written.
"""

import argparse
import json
import logging
import os
import sys
from collections.abc import Sequence
from enum import StrEnum
from pathlib import Path
from typing import Any

from MMAShim.errors import InputError, ShimError
from MMAShim.mmaseq import MMASeqDeployment, run_mmaseq
from MMAShim.parse import read_and_parse_mmaseq_table
from MMAShim.selection import ConfigRun, NotApplicable, select_configs
from MMAShim.shim_input import load_input

__all__ = ["OUTPUT_VERSION", "main", "run"]

logger = logging.getLogger(__name__)

# The output schema version this shim writes
OUTPUT_VERSION = 2

# Prefix of the result keys that describe the run itself, rather than MMASeq's hits.
# No MMASeq tool key starts with it, so the two cannot collide.
METADATA_KEY_PREFIX = "mmashim_"


# Outcome of a run, reported in the result JSON
class Status(StrEnum):
    # MMASeq ran and its results were parsed
    COMPLETED = "completed"
    # No config applies to the sample, so MMASeq was not run
    NOT_APPLICABLE = "not_applicable"


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="MMAShim: %(levelname)s: %(message)s")
    try:
        run(
            input_path=args.input,
            output_path=args.output,
            outdir=args.outdir,
            deployment=MMASeqDeployment(args.mmaseq_manifest, args.deploy_dir),
            threads=args.threads,
        )
    except ShimError as exc:
        # Expected failures need a message, not a traceback
        print(f"MMAShim: error: {exc}", file=sys.stderr)
        return 1
    return 0


def parse_args(argv: Sequence[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        prog="MMAShim",
        description="Select MMASeq species configs for a sample, run MMASeq and "
        "write its post-processed results.",
    )
    parser.add_argument("--input", type=Path, required=True, help="Input JSON from uSymph")
    parser.add_argument("--output", type=Path, required=True, help="Result JSON to write")
    parser.add_argument(
        "--outdir",
        type=Path,
        required=True,
        help="Empty or missing directory for MMASeq's samplesheet, logs and output",
    )
    parser.add_argument(
        "--mmaseq-manifest", type=Path, required=True, help="pixi.toml of the MMASeq install"
    )
    parser.add_argument("--deploy-dir", type=Path, required=True, help="MMASeq's deploy directory")
    parser.add_argument("--threads", type=positive_int, default=4)
    return parser.parse_args(argv)


def positive_int(text: str) -> int:
    value = int(text)
    if value < 1:
        raise argparse.ArgumentTypeError(f"must be at least 1, got {value}")
    return value


def run(
    input_path: Path,
    output_path: Path,
    outdir: Path,
    deployment: MMASeqDeployment,
    threads: int,
) -> None:
    """Process one sample and write its result JSON."""
    shim_input = load_input(input_path)
    prepare_outdir(outdir)

    selection = select_configs(shim_input)
    if isinstance(selection, NotApplicable):
        # A successful no-op: MMASeq has nothing to run for this sample
        logger.info(f"Not running MMASeq: {selection.reason}")
        write_output(output_path, Status.NOT_APPLICABLE, selection.reason, [], [])
        return

    logger.info("Running MMASeq with " + ", ".join(f"{r.role}: {r.config}" for r in selection))
    long_table = run_mmaseq(
        deployment,
        selection,
        shim_input.read1,
        shim_input.read2,
        shim_input.assembly,
        outdir,
        threads,
    )
    results = read_and_parse_mmaseq_table(long_table, [r.role for r in selection])
    write_output(output_path, Status.COMPLETED, None, selection, results)


def prepare_outdir(outdir: Path) -> None:
    """Create outdir, refusing to mix this run's files with an earlier run's."""
    outdir.mkdir(parents=True, exist_ok=True)
    if any(outdir.iterdir()):
        raise InputError(f"Output directory is not empty: {outdir}")


def write_output(
    path: Path,
    status: Status,
    reason: str | None,
    runs: Sequence[ConfigRun],
    results: Sequence[tuple[str, str]],
) -> None:
    """Write the result JSON atomically, so a reader never sees a partial file."""
    all_results = [*metadata_results(status, reason, runs), *results]
    document: dict[str, Any] = {
        "version": OUTPUT_VERSION,
        "status": status,
        "reason": reason,
        "configs": [{"role": r.role.value, "config": r.config.value} for r in runs],
        "results": [{"key": key, "value": value} for key, value in all_results],
    }
    temporary = path.with_name(f".{path.name}.tmp")
    temporary.write_text(json.dumps(document, indent=2) + "\n", encoding="utf-8")
    os.replace(temporary, path)


def metadata_results(
    status: Status, reason: str | None, runs: Sequence[ConfigRun]
) -> list[tuple[str, str]]:
    """Results describing the run itself. uSymph stores only the results, so the
    status, reason and configs are repeated here for consumers of uSymph's database."""
    result = [(f"{METADATA_KEY_PREFIX}status", status.value)]
    if reason is not None:
        result.append((f"{METADATA_KEY_PREFIX}reason", reason))
    for r in runs:
        result.append((f"{METADATA_KEY_PREFIX}config_{r.role.value}", r.config.value))
    return result
