import json
import subprocess
from pathlib import Path
from typing import Any

import pytest

from MMAShim import cli, mmaseq
from MMAShim.selection import CONFIG_DIR

FIXTURE_TABLE = Path(__file__).parent / "fixtures" / "ERR3528110_MMAseq_long.tsv"


@pytest.fixture
def deployment(tmp_path: Path) -> list[str]:
    """A fake MMASeq deployment whose species_configs links to the shim's configs."""
    manifest = tmp_path / "mmaseq" / "pixi.toml"
    manifest.parent.mkdir()
    manifest.write_text("")
    deploy_dir = tmp_path / "deploy"
    deploy_dir.mkdir()
    (deploy_dir / "species_configs").symlink_to(CONFIG_DIR)
    return ["--mmaseq-manifest", str(manifest), "--deploy-dir", str(deploy_dir)]


class FakeMMASeq:
    """Stand-in for subprocess.run, which writes a long table for each samplesheet row."""

    def __init__(self, returncode: int = 0) -> None:
        self.returncode = returncode
        self.commands: list[list[str]] = []
        self.samplesheets: list[list[str]] = []

    def __call__(self, command: list[str], *, cwd: Path, stdout, stderr, check) -> Any:
        self.commands.append(command)
        samplesheet = Path(command[command.index("--samplesheet") + 1])
        self.samplesheets.append(samplesheet.read_text().splitlines())
        outdir = Path(command[command.index("--outdir") + 1])
        outdir.mkdir()
        # The fixture is an observed-row table; repeat it for every row in the samplesheet
        header, *lines = FIXTURE_TABLE.read_text().splitlines()
        table = [header]
        for row in self.samplesheets[-1][1:]:
            sample = row.split("\t")[0]
            table += [sample + line.removeprefix("observed") for line in lines]
        (outdir / mmaseq.MMASEQ_LONG_TSV_FILENAME).write_text("\n".join(table) + "\n")
        return subprocess.CompletedProcess(command, self.returncode)


def run_cli(tmp_path: Path, input_data: dict[str, Any], deployment: list[str]) -> tuple[int, Path]:
    input_path = tmp_path / "input.json"
    input_path.write_text(json.dumps(input_data))
    output = tmp_path / "result.json"
    args = ["--input", str(input_path), "--output", str(output), "--outdir", str(tmp_path / "out")]
    return cli.main([*args, *deployment, "--threads", "2"]), output


def test_completed_run_writes_parsed_results(
    tmp_path: Path, input_data: dict[str, Any], deployment: list[str], monkeypatch
) -> None:
    fake = FakeMMASeq()
    monkeypatch.setattr(mmaseq.subprocess, "run", fake)

    code, output = run_cli(tmp_path, input_data, deployment)

    assert code == 0
    assert fake.commands[0][:6] == [
        "pixi",
        "run",
        "--as-is",
        "--manifest-path",
        deployment[1],
        "mmaseq",
    ]
    assert fake.commands[0][-2:] == ["--latency_wait", "180"]
    assert fake.samplesheets[0][1].split("\t")[0] == "observed"
    assert fake.samplesheets[0][1].endswith("\tK_pneumoniae.yaml")
    result = json.loads(output.read_text())
    assert result["version"] == 2
    assert result["status"] == "completed"
    assert result["reason"] is None
    assert result["configs"] == [{"role": "observed", "config": "K_pneumoniae.yaml"}]
    # The run's metadata comes first, as results, since uSymph only stores the results
    assert result["results"][:3] == [
        {"key": "mmashim_status", "value": "completed"},
        {"key": "mmashim_config_observed", "value": "K_pneumoniae.yaml"},
        {"key": "chtyper_1_template", "value": "fimH70"},
    ]
    assert (tmp_path / "out" / "mmaseq.stderr.log").is_file()


def test_both_roles_run_in_one_call_with_prefixed_declared_keys(
    tmp_path: Path, input_data: dict[str, Any], deployment: list[str], monkeypatch
) -> None:
    fake = FakeMMASeq()
    monkeypatch.setattr(mmaseq.subprocess, "run", fake)

    code, output = run_cli(tmp_path, input_data | {"declared_organism": "Salmonella"}, deployment)

    assert code == 0
    assert len(fake.commands) == 1
    assert [row.split("\t")[0] for row in fake.samplesheets[0][1:]] == ["observed", "declared"]
    keys = [r["key"] for r in json.loads(output.read_text())["results"]]
    assert "chtyper_1_template" in keys
    assert "declared_chtyper_1_template" in keys
    assert "mmashim_config_observed" in keys
    assert "mmashim_config_declared" in keys
    assert len(keys) == len(set(keys))


def test_not_applicable_is_a_successful_noop(
    tmp_path: Path, input_data: dict[str, Any], deployment: list[str], monkeypatch
) -> None:
    fake = FakeMMASeq()
    monkeypatch.setattr(mmaseq.subprocess, "run", fake)
    rmlst = {"match": "Yersinia pestis", "rank": "Species", "percentage": "99"}

    code, output = run_cli(tmp_path, input_data | {"rMLST": rmlst}, deployment)

    assert code == 0
    assert fake.commands == []
    result = json.loads(output.read_text())
    assert result["status"] == "not_applicable"
    assert "yersinia pestis" in result["reason"]
    assert result["configs"] == []
    assert result["results"] == [
        {"key": "mmashim_status", "value": "not_applicable"},
        {"key": "mmashim_reason", "value": result["reason"]},
    ]


@pytest.mark.parametrize(
    "change",
    [
        # Bad input
        {"assembly_path": "/does/not/exist"},
        # No trusted species, and no declared organism to fall back on
        {"rMLST": None},
    ],
)
def test_failures_exit_non_zero_without_output(
    tmp_path: Path, input_data: dict[str, Any], deployment: list[str], change, capsys
) -> None:
    code, output = run_cli(tmp_path, input_data | change, deployment)

    assert code == 1
    assert not output.exists()
    assert "MMAShim: error:" in capsys.readouterr().err


def test_mmaseq_failure_exits_non_zero(
    tmp_path: Path, input_data: dict[str, Any], deployment: list[str], monkeypatch
) -> None:
    monkeypatch.setattr(mmaseq.subprocess, "run", FakeMMASeq(returncode=3))

    code, output = run_cli(tmp_path, input_data, deployment)

    assert code == 1
    assert not output.exists()


def test_deployment_must_link_shipped_configs(
    tmp_path: Path, input_data: dict[str, Any], deployment: list[str], monkeypatch, capsys
) -> None:
    fake = FakeMMASeq()
    monkeypatch.setattr(mmaseq.subprocess, "run", fake)
    configs = Path(deployment[3]) / "species_configs"
    configs.unlink()
    configs.mkdir()
    (configs / "K_pneumoniae.yaml").write_text("stale copy")

    code, _ = run_cli(tmp_path, input_data, deployment)

    assert code == 1
    assert fake.commands == []
    assert "is not the shim's config" in capsys.readouterr().err


def test_non_empty_outdir_is_rejected(
    tmp_path: Path, input_data: dict[str, Any], deployment: list[str]
) -> None:
    (tmp_path / "out").mkdir()
    (tmp_path / "out" / "leftover").write_text("")

    code, _ = run_cli(tmp_path, input_data, deployment)

    assert code == 1
