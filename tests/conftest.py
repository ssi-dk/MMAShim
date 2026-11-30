from pathlib import Path
from typing import Any

import pytest


@pytest.fixture
def input_files(tmp_path: Path) -> dict[str, Any]:
    """Create the read and assembly files of an input, and return the input's path fields."""
    paths = [tmp_path / "r1.fastq.gz", tmp_path / "r2.fastq.gz", tmp_path / "contigs.fasta"]
    for path in paths:
        path.write_text("")
    return {"read_paths": [str(paths[0]), str(paths[1])], "assembly_path": str(paths[2])}


@pytest.fixture
def input_data(input_files: dict[str, Any]) -> dict[str, Any]:
    """A valid input for a non-RESlab K. pneumoniae sample."""
    return {
        "version": 1,
        "supplying_lab": "FBI",
        "surveillance_id": None,
        "declared_organism": None,
        "rMLST": {"match": "Klebsiella pneumoniae", "rank": "Species", "percentage": "99.1"},
        **input_files,
    }
