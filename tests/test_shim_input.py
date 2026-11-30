import json
from pathlib import Path
from typing import Any

import pytest

from MMAShim.errors import InputError
from MMAShim.shim_input import RMLSTResult, load_input, parse_input

EXAMPLE_JSON = Path(__file__).parents[1] / "example.json"


def test_valid_input_is_parsed(input_data: dict[str, Any]) -> None:
    parsed = parse_input(input_data)

    assert parsed.supplying_lab == "FBI"
    assert parsed.surveillance_id is None
    assert parsed.rmlst == RMLSTResult("Klebsiella pneumoniae", "Species", "99.1")
    assert parsed.read1 == Path(input_data["read_paths"][0])
    assert parsed.assembly == Path(input_data["assembly_path"])


def test_example_json_has_the_input_schema() -> None:
    # The example's paths do not exist, so only the path check may fail
    with pytest.raises(InputError, match="names a missing file"):
        load_input(EXAMPLE_JSON)


@pytest.mark.parametrize("key", ["surveillance_id", "declared_organism", "rMLST", "supplying_lab"])
def test_nullable_keys_are_still_required(input_data: dict[str, Any], key: str) -> None:
    assert parse_input(input_data | {key: None})
    del input_data[key]
    with pytest.raises(InputError, match=f"missing required keys: \\['{key}'\\]"):
        parse_input(input_data)


@pytest.mark.parametrize(
    ("change", "message"),
    [
        ({"version": 2}, "Unsupported input version 2"),
        ({"version": True}, "Unsupported input version True"),
        ({"extra": 1}, r"unexpected keys: \['extra'\]"),
        ({"supplying_lab": ""}, "'supplying_lab' must be a non-empty string"),
        ({"read_paths": ["/a"]}, "exactly two paths"),
        ({"assembly_path": "relative/contigs.fasta"}, "must be an absolute path"),
        ({"assembly_path": "/does/not/exist.fasta"}, "names a missing file"),
        ({"rMLST": {"match": "E. coli", "percentage": "90"}}, r"missing required keys: \['rank'\]"),
        (
            {"rMLST": {"match": "E. coli", "rank": "Species", "percentage": 90}},
            "'rMLST.percentage' must be a non-empty string",
        ),
    ],
)
def test_invalid_input_is_rejected(
    input_data: dict[str, Any], change: dict[str, Any], message: str
) -> None:
    with pytest.raises(InputError, match=message):
        parse_input(input_data | change)


def test_unreadable_json_is_an_input_error(tmp_path: Path) -> None:
    path = tmp_path / "input.json"
    path.write_text("{")
    with pytest.raises(InputError, match="not valid JSON"):
        load_input(path)
    with pytest.raises(InputError, match="Cannot read"):
        load_input(tmp_path / "missing.json")


def test_input_json_round_trips(tmp_path: Path, input_data: dict[str, Any]) -> None:
    path = tmp_path / "input.json"
    path.write_text(json.dumps(input_data))
    assert load_input(path) == parse_input(input_data)


def test_rmlst_rank_may_be_null(input_data: dict[str, Any]) -> None:
    rmlst = {"match": "Klebsiella pneumoniae", "rank": None, "percentage": "99"}
    assert parse_input(input_data | {"rMLST": rmlst}).rmlst == RMLSTResult(
        "Klebsiella pneumoniae", None, "99"
    )
