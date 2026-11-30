from pathlib import Path

import pytest

from MMAShim.errors import MissingSpeciesError
from MMAShim.selection import (
    CONFIG_DIR,
    ConfigRun,
    MMAConfig,
    NotApplicable,
    SampleRole,
    get_trusted_species,
    select_configs,
)
from MMAShim.shim_input import RMLSTResult, ShimInput

OBSERVED = SampleRole.OBSERVED
DECLARED = SampleRole.DECLARED


def make_input(
    lab: str | None = "FBI",
    surveillance_id: str | None = None,
    species: str | None = None,
    declared: str | None = None,
    percentage: str = "99.0",
    rank: str | None = "Species",
) -> ShimInput:
    rmlst = None if species is None else RMLSTResult(species, rank, percentage)
    path = Path("/data/file")
    return ShimInput(lab, surveillance_id, declared, rmlst, path, path, path)


def test_shipped_configs_exist() -> None:
    for config in MMAConfig:
        assert (CONFIG_DIR / config).is_file()


@pytest.mark.parametrize(
    ("lab", "surveillance_id", "species", "expected"),
    [
        ("FBI", None, "Klebsiella pneumoniae", MMAConfig.K_PNEUMONIAE),
        ("FBI", None, "Salmonella enterica", MMAConfig.SALMONELLA),
        ("FBI", None, "Clostridioides difficile", MMAConfig.C_DIFFICILE),
        ("FBI", None, "Escherichia coli", MMAConfig.E_COLI),
        ("SEQ", None, "Neisseria meningitidis", MMAConfig.N_MENINGITIDIS),
        ("RESlab", "VRE123", None, MMAConfig.VRE),
        ("RESlab", "ESBL123", None, MMAConfig.ESBL),
        ("RESlab", "CPO123", "Escherichia coli", MMAConfig.ESBL),
        ("RESlab", "AMA123", "Klebsiella pneumoniae", MMAConfig.K_PNEUMONIAE),
        ("RESlab", "CPO123", "Klebsiella oxytoca", MMAConfig.K_OXYTOCA),
        ("RESlab", "AMA123", "Acinetobacter baumannii", MMAConfig.AMA),
        ("KMA", "VRE123", "Klebsiella oxytoca", MMAConfig.K_OXYTOCA),
        (None, None, "klebsiella OXYTOCA ", MMAConfig.K_OXYTOCA),
    ],
)
def test_observed_config_dispatches_on_lab_surveillance_id_and_species(
    lab: str | None, surveillance_id: str | None, species: str | None, expected: MMAConfig
) -> None:
    assert select_configs(make_input(lab, surveillance_id, species)) == [
        ConfigRun(OBSERVED, expected)
    ]


@pytest.mark.parametrize(
    ("lab", "surveillance_id", "species"),
    [
        ("KMA", "VRE123", "Acinetobacter baumannii"),
        (None, None, "Acinetobacter baumannii"),
        ("RESlab", "MRSA123", None),
        ("RESlab", None, "Escherichia coli"),
    ],
)
def test_inapplicable_samples_select_nothing(
    lab: str | None, surveillance_id: str | None, species: str | None
) -> None:
    assert isinstance(select_configs(make_input(lab, surveillance_id, species)), NotApplicable)


@pytest.mark.parametrize(
    ("species", "declared", "expected"),
    [
        # Same config from both sources: run once, as the observed row
        ("Klebsiella pneumoniae", "K. pneumoniae", [ConfigRun(OBSERVED, MMAConfig.K_PNEUMONIAE)]),
        # rMLST disagrees with the declaration: run both
        (
            "Klebsiella oxytoca",
            "K. pneumoniae",
            [
                ConfigRun(OBSERVED, MMAConfig.K_OXYTOCA),
                ConfigRun(DECLARED, MMAConfig.K_PNEUMONIAE),
            ],
        ),
        # Observed species without a config: only the declared organism runs
        ("Acinetobacter baumannii", " Salmonella", [ConfigRun(DECLARED, MMAConfig.SALMONELLA)]),
        # No trusted species call: only the declared organism runs
        (None, "c. difficile", [ConfigRun(DECLARED, MMAConfig.C_DIFFICILE)]),
        # Unknown declared spelling: only the observed species runs
        ("Salmonella enterica", "Salmonella spp.", [ConfigRun(OBSERVED, MMAConfig.SALMONELLA)]),
    ],
)
def test_observed_and_declared_configs_are_combined(
    species: str | None, declared: str, expected: list[ConfigRun]
) -> None:
    assert select_configs(make_input(species=species, declared=declared)) == expected


def test_not_applicable_names_both_reasons() -> None:
    selection = select_configs(make_input(species="Yersinia pestis", declared="Yersinia"))

    assert isinstance(selection, NotApplicable)
    assert "species 'yersinia pestis'" in selection.reason
    assert "declared organism 'Yersinia'" in selection.reason


@pytest.mark.parametrize("declared", [None, "unknown organism"])
def test_missing_species_without_declared_config_fails(declared: str | None) -> None:
    with pytest.raises(MissingSpeciesError):
        select_configs(make_input(species=None, declared=declared))


@pytest.mark.parametrize("percentage", ["80", "80.0", "12,5", "0"])
def test_low_support_is_not_trusted(percentage: str) -> None:
    rmlst = RMLSTResult("Escherichia coli", "Species", percentage)
    assert get_trusted_species(rmlst) is None


@pytest.mark.parametrize("percentage", ["80,01", "81", "100", "95.", "95,"])
def test_comma_and_dot_support_is_accepted(percentage: str) -> None:
    rmlst = RMLSTResult("Escherichia coli", "Species", percentage)
    assert get_trusted_species(rmlst) == "escherichia coli"


@pytest.mark.parametrize("percentage", ["", "abc", "-90", "9e1", "90.5.1", "1,000.5", "100.1"])
def test_invalid_support_warns_and_is_not_trusted(
    caplog: pytest.LogCaptureFixture, percentage: str
) -> None:
    rmlst = RMLSTResult("Escherichia coli", "Species", percentage)
    assert get_trusted_species(rmlst) is None
    assert "rMLST support" in caplog.text


@pytest.mark.parametrize("rank", ["Genus", "Family"])
def test_non_species_rank_is_not_trusted(rank: str) -> None:
    assert get_trusted_species(RMLSTResult("Klebsiella", rank, "99")) is None


def test_missing_rank_is_trusted_on_support_alone() -> None:
    assert get_trusted_species(RMLSTResult("Escherichia coli", None, "99")) == "escherichia coli"
    assert get_trusted_species(RMLSTResult("Escherichia coli", None, "50")) is None
