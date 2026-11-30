"""Running MMASeq on one sample, with one samplesheet row per selected config."""

import csv
import subprocess
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from pathlib import Path

from MMAShim.errors import DeploymentError, MMASeqError
from MMAShim.selection import CONFIG_DIR, ConfigRun

__all__ = ["MMASEQ_LONG_TSV_FILENAME", "MMASeqDeployment", "run_mmaseq"]

# Output file which holds all of MMASeq's results, in long format
MMASEQ_LONG_TSV_FILENAME = "MMAseq_long.tsv"


@dataclass(frozen=True)
class MMASeqDeployment:
    """The externally installed MMASeq: its Pixi project and its deploy directory."""

    manifest: Path
    deploy_dir: Path

    def check(self, runs: Iterable[ConfigRun]) -> None:
        """Fail early, with a clear message, if the deployment cannot run the configs."""
        if not self.manifest.is_file():
            raise DeploymentError(f"MMASeq Pixi manifest not found: {self.manifest}")
        # MMASeq --custom reads configs from <deploy_dir>/species_configs. It must hold
        # the shim's own configs, or the selection rules would not match what is run.
        deployed_dir = self.deploy_dir / "species_configs"
        for run in runs:
            deployed = deployed_dir / run.config
            shipped = CONFIG_DIR / run.config
            if not deployed.is_file() or not deployed.samefile(shipped):
                raise DeploymentError(
                    f"MMASeq config {deployed} is not the shim's config {shipped}. "
                    f"Link {deployed_dir} to {CONFIG_DIR}."
                )


def run_mmaseq(
    deployment: MMASeqDeployment,
    runs: Sequence[ConfigRun],
    read1: Path,
    read2: Path,
    assembly: Path,
    outdir: Path,
    threads: int,
) -> Path:
    """Run MMASeq in outdir and return the path of its long results table."""
    deployment.check(runs)

    # All rows analyse the same reads, so the rows are named by the role they serve
    samplesheet = outdir / "samplesheet.tsv"
    with samplesheet.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample_name", "read1", "read2", "assembly", "config"])
        for run in runs:
            writer.writerow([run.role.value, read1, read2, assembly, run.config.value])

    mmaseq_out = outdir / "mmaseq_out"
    command = build_command(deployment, samplesheet, mmaseq_out, threads)
    with (
        (outdir / "mmaseq.stdout.log").open("w", encoding="utf-8") as stdout,
        (outdir / "mmaseq.stderr.log").open("w", encoding="utf-8") as stderr,
    ):
        completed = subprocess.run(command, cwd=outdir, stdout=stdout, stderr=stderr, check=False)
    if completed.returncode != 0:
        raise MMASeqError(f"MMASeq exited {completed.returncode}; see logs in {outdir}")

    long_table = mmaseq_out / MMASEQ_LONG_TSV_FILENAME
    if not long_table.is_file():
        raise MMASeqError(f"MMASeq did not produce its long results table: {long_table}")
    return long_table


def build_command(
    deployment: MMASeqDeployment, samplesheet: Path, mmaseq_out: Path, threads: int
) -> list[str]:
    """Build the command which runs MMASeq in its own Pixi environment."""
    return [
        "pixi",
        "run",
        # MMASeq is installed manually, so run its environment exactly as installed:
        # do not update the lockfile or install anything at run time.
        "--as-is",
        "--manifest-path",
        str(deployment.manifest.resolve()),
        "mmaseq",
        "--samplesheet",
        str(samplesheet.resolve()),
        "--deploy_dir",
        str(deployment.deploy_dir.resolve()),
        "--outdir",
        str(mmaseq_out.resolve()),
        "--verbosity",
        "1",
        "--threads",
        str(threads),
        # Read species configs from <deploy_dir>/species_configs, and write the
        # long results table that the shim parses.
        "--custom",
        "--longtable",
        # MMASeq up to at least v2.3.4 only runs its analyses when given a target,
        # and --clean is the only CLI flag which adds one. Without it, only the
        # versions rule runs, so --longtable finds no results and fails.
        "--clean",
        # Shared file systems can take minutes to show files written by rules,
        # so give Snakemake ample time before declaring outputs missing.
        "--latency_wait",
        "180",
    ]
