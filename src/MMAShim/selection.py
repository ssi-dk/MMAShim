"""Selection of the MMASeq species configs to run for a sample.

The rules are imposed by the supplying labs, who decide which analyses to run.
A sample may get one config from its observed (rMLST) species and lab, and one
from the organism declared in its metadata. Both run in one MMASeq call.
"""

import logging
import re
from dataclasses import dataclass
from enum import StrEnum
from importlib.resources import files
from pathlib import Path

from MMAShim.errors import MissingSpeciesError
from MMAShim.shim_input import RMLSTResult, ShimInput

__all__ = [
    "CONFIG_DIR",
    "ConfigRun",
    "MMAConfig",
    "NotApplicable",
    "SampleRole",
    "select_configs",
]

logger = logging.getLogger(__name__)

# Directory of the species configs shipped with the shim. MMASeq reads configs from
# <deploy_dir>/species_configs, which the deployment links to this directory.
CONFIG_DIR = Path(str(files("MMAShim").joinpath("species_configs")))

# Species calls are only trusted if their rMLST support (in percent) exceeds this
RMLST_MIN_SUPPORT = 80.0
# rMLST support values may use either comma or dot as decimal separator
RMLST_SUPPORT_PATTERN = re.compile(r"\d+([.,]\d*)?")
# Only species-level rMLST matches name a species
RMLST_SPECIES_RANK = "species"


# Filenames of the configs in CONFIG_DIR, as written to MMASeq's samplesheet
class MMAConfig(StrEnum):
    # CPO/AMA surveillance of species other than E. coli and Klebsiella
    AMA = "AMA.yaml"
    # Clostridioides difficile
    C_DIFFICILE = "C_difficile.yaml"
    # Escherichia coli outside of RESlab's surveillance programs
    E_COLI = "E_coli.yaml"
    # ESBL surveillance, also used for CPO/AMA surveillance of E. coli
    ESBL = "ESBL.yaml"
    # Klebsiella oxytoca, also used for its CPO/AMA surveillance
    K_OXYTOCA = "K_oxytoca.yaml"
    # Klebsiella pneumoniae, also used for its CPO/AMA surveillance
    K_PNEUMONIAE = "K_pneumoniae.yaml"
    # Neisseria meningitidis
    N_MENINGITIDIS = "N_meningitidis.yaml"
    # Salmonella enterica
    SALMONELLA = "Salmonella.yaml"
    # VRE surveillance
    VRE = "VRE.yaml"


# Which part of the input a config was selected from. Each role is one sample row
# in MMASeq's samplesheet, named by the role's value.
class SampleRole(StrEnum):
    # The supplying lab's rules, which mostly use the species called by rMLST
    OBSERVED = "observed"
    # The organism declared in the sample metadata
    DECLARED = "declared"

    @property
    def key_prefix(self) -> str:
        """Prefix of this role's result keys. Observed keys are unprefixed, as they were
        before the two runs were merged."""
        return "" if self is SampleRole.OBSERVED else f"{self.value}_"


# The supplying lab whose samples are dispatched on their surveillance program
RES_LAB = "RESlab"

# SurveillanceID prefixes of RESlab samples whose config does not depend on species
RES_PREFIX_TO_CONFIG = {
    "VRE": MMAConfig.VRE,
    "ESBL": MMAConfig.ESBL,
}

# SurveillanceID prefixes of RESlab samples whose config depends on species
RES_SPECIES_DEPENDENT_PREFIXES = ("CPO", "AMA")

# Species-dependent RESlab configs. Other species fall back to MMAConfig.AMA
RES_SPECIES_TO_CONFIG = {
    "escherichia coli": MMAConfig.ESBL,
    "klebsiella pneumoniae": MMAConfig.K_PNEUMONIAE,
    "klebsiella oxytoca": MMAConfig.K_OXYTOCA,
}

# Configs for samples from labs other than RESlab, keyed by lowercase rMLST species.
# Species without a config here are not analysed.
SPECIES_TO_CONFIG = {
    "clostridioides difficile": MMAConfig.C_DIFFICILE,
    "escherichia coli": MMAConfig.E_COLI,
    "klebsiella oxytoca": MMAConfig.K_OXYTOCA,
    "klebsiella pneumoniae": MMAConfig.K_PNEUMONIAE,
    "neisseria meningitidis": MMAConfig.N_MENINGITIDIS,
    "salmonella enterica": MMAConfig.SALMONELLA,
}

# Configs for organisms declared in the sample metadata, keyed by the lowercase
# declared name. The declared name is free text, so only the spellings found in
# uSymph's database are listed. Others are not analysed.
DECLARED_ORGANISM_TO_CONFIG = {
    "c. difficile": MMAConfig.C_DIFFICILE,
    "e. coli": MMAConfig.E_COLI,
    "k. oxytoca": MMAConfig.K_OXYTOCA,
    "k. pneumoniae": MMAConfig.K_PNEUMONIAE,
    "meningococcus": MMAConfig.N_MENINGITIDIS,
    "salmonella": MMAConfig.SALMONELLA,
}


@dataclass(frozen=True)
class ConfigRun:
    """One config to run, and the samplesheet row it runs as."""

    role: SampleRole
    config: MMAConfig


@dataclass(frozen=True)
class NotApplicable:
    """Marker for a selection which yields no config."""

    reason: str


def select_configs(shim_input: ShimInput) -> list[ConfigRun] | NotApplicable:
    """Choose the configs to run, each at most once.

    Raises MissingSpeciesError if the lab's rules need a species, there is no trusted
    species call, and the declared organism has no config either. Such a sample points
    to a bad Bifrost result."""
    declared = select_declared_config(shim_input)
    try:
        observed = select_observed_config(shim_input)
    except MissingSpeciesError:
        # Without a trusted species call, the declared organism is the only analysis
        if declared is None:
            raise
        observed = NotApplicable("No trusted rMLST species call")

    runs: list[ConfigRun] = []
    reasons: list[str] = []
    if isinstance(observed, MMAConfig):
        runs.append(ConfigRun(SampleRole.OBSERVED, observed))
    else:
        reasons.append(observed.reason)

    # The sample is only analysed once with each config
    if shim_input.declared_organism is None:
        reasons.append("No declared organism")
    elif declared is None:
        reasons.append(
            f"No SSP pipeline configured for declared organism {shim_input.declared_organism!r}"
        )
    elif declared != observed:
        runs.append(ConfigRun(SampleRole.DECLARED, declared))

    if not runs:
        return NotApplicable("; ".join(reasons))
    return runs


def select_observed_config(shim_input: ShimInput) -> MMAConfig | NotApplicable:
    """Choose the config from the sample's lab, surveillance ID and rMLST species."""
    lab = shim_input.supplying_lab

    # Ensure lab is defined and check supplying lab species definitions
    if type(lab) == "str":
        
        # Catch RESlab samples regardless of case typos
        if lab.lower() == RES_LAB.lower():
            # RESlab samples are dispatched on the surveillance program encoded in the
            # SurveillanceID prefix. Only some programs also depend on species.
            surveillance_id = shim_input.surveillance_id
            if surveillance_id is None:
                return NotApplicable("RESlab sample has no surveillance ID")
            for prefix, config in RES_PREFIX_TO_CONFIG.items():
                if surveillance_id.startswith(prefix):
                    return config
    
            if surveillance_id.startswith(RES_SPECIES_DEPENDENT_PREFIXES):
                species = require_trusted_species(shim_input.rmlst)
                return RES_SPECIES_TO_CONFIG.get(species, MMAConfig.AMA)
            return NotApplicable(
                f"No SSP pipeline configured for RESlab SurveillanceID {surveillance_id!r}"
            )

    # Other labs get the species' own config, if one exists
    species = require_trusted_species(shim_input.rmlst)
    config = SPECIES_TO_CONFIG.get(species)
    if config is None:
        return NotApplicable(
            f"No SSP pipeline configured for supplying lab {lab!r}, species {species!r}"
        )
    return config


def select_declared_config(shim_input: ShimInput) -> MMAConfig | None:
    """Return the config of the sample's declared organism, if it has one."""
    if shim_input.declared_organism is None:
        return None
    return DECLARED_ORGANISM_TO_CONFIG.get(shim_input.declared_organism.strip().lower())


def require_trusted_species(rmlst: RMLSTResult | None) -> str:
    """Return the normalized rMLST species, failing if it is missing or not trusted."""
    species = get_trusted_species(rmlst)
    if species is None:
        raise MissingSpeciesError(
            f"No species-rank rMLST match with support above {RMLST_MIN_SUPPORT}%"
        )
    return species


def get_trusted_species(rmlst: RMLSTResult | None) -> str | None:
    """Return the lowercase rMLST species, if it is a sufficiently supported species call."""
    if rmlst is None:
        return None
    # A missing rank is accepted, as Bifrost does not report it yet
    if rmlst.rank is not None and rmlst.rank.strip().lower() != RMLST_SPECIES_RANK:
        return None

    # A malformed support is a data problem worth logging, but it only makes the
    # call untrusted, which the caller decides whether to fail on
    try:
        support_percent = parse_rmlst_support(rmlst.percentage)
    except ValueError as exc:
        logger.warning(f"Ignoring rMLST match {rmlst.match!r}: {exc}")
        return None

    # Species calls with low rMLST support are not trusted
    if support_percent <= RMLST_MIN_SUPPORT:
        return None
    return rmlst.match.strip().lower()


def parse_rmlst_support(support: str) -> float:
    """Parse an rMLST support percentage, which may use either comma or dot as
    decimal separator due to how it was imported."""
    stripped = support.strip()
    if RMLST_SUPPORT_PATTERN.fullmatch(stripped) is None:
        raise ValueError(f"Malformed rMLST support value: {support!r}")
    value = float(stripped.replace(",", "."))
    if not 0.0 <= value <= 100.0:
        raise ValueError(f"rMLST support value out of range 0-100: {support!r}")
    return value
