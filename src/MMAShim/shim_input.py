"""Loading and validation of the input JSON written by uSymph."""

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from MMAShim.errors import InputError

__all__ = ["INPUT_VERSION", "RMLSTResult", "ShimInput", "load_input", "parse_input"]

# The input schema version this shim understands
INPUT_VERSION = 1

# Every key is required, but some may be null
INPUT_KEYS = frozenset(
    {
        "version",
        "supplying_lab",
        "surveillance_id",
        "declared_organism",
        "rMLST",
        "read_paths",
        "assembly_path",
    }
)
RMLST_KEYS = frozenset({"match", "rank", "percentage"})


@dataclass(frozen=True)
class RMLSTResult:
    """Bifrost's rMLST call, as stored by uSymph. Trust is decided by the shim."""

    match: str
    # None until Bifrost reports the rank, in which case only the percentage is checked
    rank: str | None
    # Kept as text, since it may use either comma or dot as decimal separator
    percentage: str


@dataclass(frozen=True)
class ShimInput:
    # None when the sample metadata names no supplying lab
    supplying_lab: str | None
    # None when the sample metadata has no surveillance ID
    surveillance_id: str | None
    # Free text exactly as the lab entered it, or None when the metadata has none
    declared_organism: str | None
    # None when Bifrost produced no rMLST call
    rmlst: RMLSTResult | None
    read1: Path
    read2: Path
    assembly: Path


def load_input(path: Path) -> ShimInput:
    """Read and validate the input JSON, including that the files it names exist."""
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except OSError as exc:
        raise InputError(f"Cannot read input JSON {path}: {exc}") from None
    except json.JSONDecodeError as exc:
        raise InputError(f"Input JSON {path} is not valid JSON: {exc}") from None
    return parse_input(data)


def parse_input(data: Any) -> ShimInput:
    """Validate a decoded input JSON object, including that the files it names exist."""
    require_exact_keys(data, INPUT_KEYS, "input")

    # Reject future schemas rather than misreading them. bool is excluded, since it
    # is a subclass of int.
    version = data["version"]
    if type(version) is not int or version != INPUT_VERSION:
        raise InputError(f"Unsupported input version {version!r}, expected {INPUT_VERSION}")

    supplying_lab = require_optional_str(data["supplying_lab"], "supplying_lab")
    surveillance_id = require_optional_str(data["surveillance_id"], "surveillance_id")
    declared_organism = require_optional_str(data["declared_organism"], "declared_organism")
    rmlst = None if data["rMLST"] is None else parse_rmlst(data["rMLST"])

    # MMASeq needs exactly one pair of reads and one assembly
    read_paths = data["read_paths"]
    if not isinstance(read_paths, list) or len(read_paths) != 2:
        raise InputError("Input field 'read_paths' must be a list of exactly two paths")
    read1, read2 = (
        require_existing_file(path, f"read_paths[{i}]") for i, path in enumerate(read_paths)
    )
    assembly = require_existing_file(data["assembly_path"], "assembly_path")

    return ShimInput(
        supplying_lab=supplying_lab,
        surveillance_id=surveillance_id,
        declared_organism=declared_organism,
        rmlst=rmlst,
        read1=read1,
        read2=read2,
        assembly=assembly,
    )


def parse_rmlst(data: Any) -> RMLSTResult:
    require_exact_keys(data, RMLST_KEYS, "rMLST")
    return RMLSTResult(
        match=require_str(data["match"], "rMLST.match"),
        rank=require_optional_str(data["rank"], "rMLST.rank"),
        percentage=require_str(data["percentage"], "rMLST.percentage"),
    )


def require_exact_keys(data: Any, keys: frozenset[str], name: str) -> None:
    """Require a JSON object with exactly the given keys, so typos are not silently ignored."""
    if not isinstance(data, dict):
        raise InputError(f"Input {name!r} must be a JSON object, got {type(data).__name__}")
    missing = keys - data.keys()
    unexpected = data.keys() - keys
    if missing:
        raise InputError(f"Input {name!r} is missing required keys: {sorted(missing)}")
    if unexpected:
        raise InputError(f"Input {name!r} has unexpected keys: {sorted(unexpected)}")


def require_str(value: Any, field: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise InputError(f"Input field {field!r} must be a non-empty string, got {value!r}")
    return value


def require_optional_str(value: Any, field: str) -> str | None:
    return None if value is None else require_str(value, field)


def require_existing_file(value: Any, field: str) -> Path:
    """Require an absolute path to an existing file, as MMASeq runs in another directory."""
    path = Path(require_str(value, field))
    if not path.is_absolute():
        raise InputError(f"Input field {field!r} must be an absolute path, got {value!r}")
    if not path.is_file():
        raise InputError(f"Input field {field!r} names a missing file: {path}")
    return path
