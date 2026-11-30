class ShimError(Exception):
    """An expected failure, reported to the caller as a message and a non-zero exit code."""


class InputError(ShimError):
    """The input JSON or the paths it names are invalid."""


class BadDataError(ShimError):
    """MMASeq produced output which the shim cannot interpret."""


class MissingSpeciesError(ShimError):
    """A config depends on species, but there is no trusted species call."""


class DeploymentError(ShimError):
    """The MMASeq deployment cannot run the selected configs."""


class MMASeqError(ShimError):
    """MMASeq itself failed."""
