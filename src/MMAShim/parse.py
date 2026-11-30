"""Parsing of MMASeq's long output table into result key/value pairs.

The rules are highly idiosyncratic and are derived from the format that the data
consumers want it in.
"""

import re
from collections import defaultdict
from collections.abc import Iterable
from math import isfinite
from pathlib import Path

from MMAShim.errors import BadDataError
from MMAShim.selection import SampleRole

__all__ = ["MMASEQ_HEADER", "parse_mmaseq_table", "read_and_parse_mmaseq_table"]

MMASEQ_HEADER = "Sample\tModule\tFile\tRow\tColumn\tValue"
MMASEQ_HEADER_FIELDS = len(MMASEQ_HEADER.split("\t"))

# Prefixes that some MMASeq modules wrongly add to the sample name, named after the assembler
MMASEQ_SAMPLE_PREFIXES = ("unkwnAssmbly_", "shovill_")

# Records of one MMASeq output file: {row: {column: value}}
type FileRecords = dict[int, dict[str, str]]


def read_and_parse_mmaseq_table(path: Path, roles: Iterable[SampleRole]) -> list[tuple[str, str]]:
    return parse_mmaseq_table(path.read_text(encoding="utf-8"), path, roles)


def parse_mmaseq_table(data: str, path: Path, roles: Iterable[SampleRole]) -> list[tuple[str, str]]:
    """Parse the long table of an MMASeq run whose samplesheet rows are the given roles.
    Each role's keys are prefixed with its key prefix, so the roles cannot collide."""
    records_by_sample = parse_longtable_to_records(data, path, frozenset(roles))

    result: list[tuple[str, str]] = []
    for role in sorted(records_by_sample):
        for (module, file_name), records_by_row in sorted(records_by_sample[role].items()):
            # Sort records by their occurrence in the original files
            for row, record in sorted(records_by_row.items()):
                for key, value in dispatch_module(module, file_name, row, record):
                    result.append((role.key_prefix + key, value))

    # Check for duplicates (which should never happen)
    seen_keys: set[str] = set()
    for k, _ in result:
        if k in seen_keys:
            raise BadDataError(f"In MMASeq output, derived key {k!r} was produced more than once")
        seen_keys.add(k)

    return result


def parse_longtable_to_records(
    data: str, path: Path, roles: frozenset[SampleRole]
) -> dict[SampleRole, dict[tuple[str, str], FileRecords]]:
    """Group the long table's values by sample, (module, file name), row and column."""
    lines = data.splitlines()
    if not lines:
        raise BadDataError(f"MMASeq long table {path} is empty, expected a header line")
    header = lines[0]
    if header != MMASEQ_HEADER:
        raise BadDataError(
            f"In MMASeq long table {path}, line 1, expected header {MMASEQ_HEADER!r}, got {header!r}"
        )

    expected_samples = {role.value: role for role in roles}
    by_sample: dict[SampleRole, dict[tuple[str, str], FileRecords]] = defaultdict(
        lambda: defaultdict(lambda: defaultdict(dict))
    )
    for line_number, line in enumerate(lines[1:], 2):
        # Strip empty trailing lines, but require them to be trailing
        if not line:
            if any(lines[line_number:]):
                raise BadDataError(
                    f"In MMASeq long table {path}, line {line_number}, "
                    "found empty line followed by nonempty lines"
                )
            else:
                break

        fields = line.split("\t")
        if len(fields) != MMASEQ_HEADER_FIELDS:
            raise BadDataError(
                f"In MMASeq long table {path}, line {line_number}, "
                f"expected {MMASEQ_HEADER_FIELDS} tab-separated fields, got {len(fields)}"
            )

        (sample, module, file_name, rowstr, column, value) = fields
        # TODO: This works around an upstream MMASeq issue, where some modules (e.g. kleborate)
        # prefix the sample name with the assembler name. Delete this workaround when MMASeq
        # produces correct sample names.
        for prefix in MMASEQ_SAMPLE_PREFIXES:
            sample = sample.removeprefix(prefix)

        # Every line must belong to one of the samplesheet's rows
        role = expected_samples.get(sample)
        if role is None:
            raise BadDataError(
                f"In MMASeq long table {path}, line {line_number}, found sample {sample!r}, "
                f"expected only samples {sorted(expected_samples)}"
            )

        try:
            row_int = int(rowstr)
        except ValueError:
            raise BadDataError(
                f"In MMASeq long table {path}, line {line_number}, "
                f"expected field Row to be an integer, got {rowstr!r}"
            ) from None
        record = by_sample[role][(module, file_name)][row_int]
        if column in record:
            raise BadDataError(
                f"In MMASeq long table {path}, line {line_number}, found column {column!r} "
                f"for file {file_name!r}, row {row_int}, but it was already given on an earlier line"
            )
        record[column] = value

    return by_sample


def dispatch_module(
    module: str, file_name: str, row: int, record: dict[str, str]
) -> list[tuple[str, str]]:
    if module == "plasmidfinder":
        return parse_plasmidfinder(file_name, row, record)
    # blastn is skipped because MMASeq incorrectly omits the slen column from its output,
    # which parse_blastn needs to compute template coverage. It should be fixed upstream.
    # elif module == "blastn":
    #     return parse_blastn(file_name, row, record)
    # elif module == "lrefinder":
    #     return parse_lrefinder(file_name, row, record)
    elif module == "kmeraligner":
        return parse_kmeraligner(file_name, row, record)
    elif module == "chtyper":
        return parse_chtyper(file_name, row, record)
    elif module == "kleborate":
        return parse_kleborate(file_name, row, record)

    # MMASeq produces more output; we ignore anything else
    else:
        return []


def parse_plasmidfinder(file_name: str, row: int, record: dict[str, str]) -> list[tuple[str, str]]:
    if not (file_name.startswith("plasmidfinder") and file_name.endswith(".tsv")):
        raise BadDataError(
            f"In MMASeq module 'plasmidfinder', file {file_name!r}, row {row}, "
            "expected a filename starting with 'plasmidfinder' and ending with '.tsv'"
        )

    require_fields(
        record,
        ["Query / Template length", "Identity", "Plasmid", "Contig", "Accession number"],
        file_name,
        row,
    )

    # We expect a column of the format "Query / Template length": "142 / 142".
    # The name is misleading: The query name is actually the alignment length, but the template length is corredct
    match = re.search(r"^(\d+)\s/\s(\d+)$", record["Query / Template length"])
    if match is None:
        raise BadDataError(
            f"In MMASeq output, file {file_name!r}, row {row}, expected field "
            f"'Query / Template length' to be formatted as '^(\\d+)\\s/\\s(\\d+)$', "
            f"got {record['Query / Template length']!r}"
        )

    alignment_length = int(match.group(1))
    subject_length = int(match.group(2))
    if subject_length < 1:
        raise BadDataError(
            f"In MMASeq output, file {file_name!r}, row {row}, "
            f"expected template length in field 'Query / Template length' to be at least 1, got {subject_length}"
        )

    # scov could be > 1 if there are gaps in alignment, so this is only an estimate.
    # but the estimate is fine enough for our use case.
    # We clamp to one to avoid nasty surprises
    scov = min(alignment_length / subject_length, 1.0)

    identity = parse_percent_or_throw(record["Identity"], "Identity", file_name, row)

    # COL* plasmid markers are small, and so even small indels may cause lower scov,
    # so we relax coverage and identity requirement
    plasmid_name = record["Plasmid"]
    if plasmid_name.lower().startswith("col"):
        min_identity_scov = 0.8
    else:
        min_identity_scov = 0.9

    # A low-confidence hit may be reported by plasmidfinder, but we can't use it
    if min(scov, identity) < min_identity_scov:
        return []

    # Mark imprecise hits by appending "*" to the hit plasmid name.
    # Bizarre, but that is how the user wants it.
    if identity < 0.98:
        plasmid_name += "*"

    # The contig is given as its full FASTA header, e.g. "contig00068 len=3325 cov=7.5 ...",
    # but only the identifier before the first whitespace is of interest
    contig_fields = record["Contig"].split(maxsplit=1)
    contig = contig_fields[0] if contig_fields else "NA"

    return [
        (f"plasmidfinder_{row}_plasmid", plasmid_name),
        (f"plasmidfinder_{row}_identity", f"{identity:.4f}"),
        (f"plasmidfinder_{row}_template_coverage", f"{scov:.4f}"),
        (f"plasmidfinder_{row}_query_contig", contig),
        (f"plasmidfinder_{row}_template_accession", record["Accession number"]),
    ]


def parse_blastn(file_name: str, row: int, record: dict[str, str]) -> list[tuple[str, str]]:
    require_file_name("blastn", "blastn_OXAndm_UnkwnAsmblr.tsv", file_name, row)

    require_fields(
        record,
        ["sseqid", "pident", "sstart", "send", "qseqid", "slen"],
        file_name,
        row,
    )

    identity = parse_percent_or_throw(record["pident"], "pident", file_name, row)
    sstart = parse_int(record["sstart"], "sstart", file_name, row)
    send = parse_int(record["send"], "send", file_name, row)

    # sstart may be > send if it aligns to the reverse-complement
    if sstart < send:
        aln_slen = send - sstart + 1
    else:
        aln_slen = sstart - send + 1

    slen = parse_int(record["slen"], "slen", file_name, row)
    if slen < 1:
        raise BadDataError(
            f"In MMASeq output, file {file_name!r}, row {row}, "
            f"value of field 'slen' must be at least 1, but got {slen}"
        )

    scov = aln_slen / slen

    # OXA* plasmids need a near 100% match
    if min(scov, identity) < 0.99:
        return []

    return [
        (f"blastn_{row}_identity", f"{identity:.4f}"),
        (f"blastn_{row}_template_coverage", f"{scov:.4f}"),
        (f"blastn_{row}_query_id", record["qseqid"]),
        (f"blastn_{row}_template_id", record["sseqid"]),
    ]


def parse_lrefinder(file_name: str, row: int, record: dict[str, str]) -> list[tuple[str, str]]:
    raise NotImplementedError()  # TODO


def parse_kmeraligner(file_name: str, row: int, record: dict[str, str]) -> list[tuple[str, str]]:
    if not file_name.startswith("kmeraligner_vancomycin"):
        return []

    # File name may be "kmeraligner_vancomycin.tsv" or "kmeraligner_vancomycinOperon.tsv".
    # These need to be treated the same, but must be distinguishable in the output
    is_operon = file_name == "kmeraligner_vancomycinOperon.tsv"
    operon_str = "_operon" if is_operon else ""

    require_fields(
        record,
        ["#Template", "Template_Coverage", "Template_Identity"],
        file_name,
        row,
    )

    identity = parse_percent_or_throw(
        record["Template_Identity"], "Template_Identity", file_name, row
    )
    scov = parse_percent_or_throw(record["Template_Coverage"], "Template_Coverage", file_name, row)
    template = record["#Template"]

    if min(identity, scov) < 0.9:
        return []

    if min(identity, scov) < 0.98:
        template = template + "*"

    return [
        (f"kma{operon_str}_{row}_template", template),
        (f"kma{operon_str}_{row}_identity", f"{identity:.4f}"),
        (f"kma{operon_str}_{row}_template_coverage", f"{scov:.4f}"),
    ]


def parse_chtyper(file_name: str, row: int, record: dict[str, str]) -> list[tuple[str, str]]:
    require_file_name("chtyper", "chtyper_fumCH.tsv", file_name, row)

    require_fields(
        record,
        ["#Template", "Template_Coverage", "Template_Identity"],
        file_name,
        row,
    )
    identity = parse_percent_or_throw(
        record["Template_Identity"], "Template_Identity", file_name, row
    )
    scov = parse_percent_or_throw(record["Template_Coverage"], "Template_Coverage", file_name, row)
    template = record["#Template"]

    if min(identity, scov) < 0.9:
        return []

    if min(identity, scov) < 0.98:
        template = template + "*"

    return [
        (f"chtyper_{row}_template", template),
        (f"chtyper_{row}_identity", f"{identity:.4f}"),
        (f"chtyper_{row}_template_coverage", f"{scov:.4f}"),
    ]


def parse_kleborate(file_name: str, row: int, record: dict[str, str]) -> list[tuple[str, str]]:
    # We can't use this.
    if file_name in {
        "klebsiella_pneumo_complex_output.txt",
        "klebsiella_oxytoca_complex_output.txt",
    }:
        return []

    require_file_name(
        "kleborate", "klebsiella_pneumo_complex_hAMRonization_output.txt", file_name, row
    )

    require_fields(
        record,
        ["Gene_symbol", "Mutation", "Sequence_identity", "Coverage", "Drug_class"],
        file_name,
        row,
    )

    floats: list[float] = []
    for s in ["Sequence_identity", "Coverage"]:
        if not record[s].endswith("%"):
            raise BadDataError(
                f"In MMASeq output, file {file_name!r}, row {row}, "
                f"expected field {s!r} to end with '%', got {record[s]!r}"
            )
        floats.append(parse_percent_or_throw(record[s][:-1], s, file_name, row))
    (identity, scov) = floats

    template = record["Gene_symbol"]

    if min(identity, scov) < 0.9:
        return []

    if min(identity, scov) < 0.98:
        template = template + "*"

    result = [
        (f"kleborate_{row}_gene_symbol", template),
        (f"kleborate_{row}_identity", f"{identity:.4f}"),
        (f"kleborate_{row}_template_coverage", f"{scov:.4f}"),
    ]

    # Kleborate writes "-" for hits it has no drug class for, e.g. porin mutations
    drug_class = record["Drug_class"]
    if drug_class != "-":
        result.append((f"kleborate_{row}_drug_class", drug_class))

    # Gene presence and mutation hits share a gene symbol, so mutation hits are only
    # distinguishable by their mutation. Kleborate writes "-" for gene presence hits.
    mutation = record["Mutation"]
    if mutation != "-":
        result.append((f"kleborate_{row}_mutation", mutation))
    return result


def require_fields(record: dict[str, str], fields: Iterable[str], file_name: str, row: int) -> None:
    if not set(fields).issubset(record.keys()):
        missing = [i for i in fields if i not in record]
        raise BadDataError(
            f"In MMASeq output, file {file_name!r}, row {row}, "
            f"the following required fields are missing: {', '.join([repr(m) for m in missing])}"
        )


def require_file_name(
    module: str, expected_file_name: str, observed_file_name: str, row: int
) -> None:
    if expected_file_name != observed_file_name:
        raise BadDataError(
            f"In MMASeq output, file {observed_file_name!r}, row {row}, "
            f"module {module!r} expects only file {expected_file_name!r}"
        )


def parse_percent_or_throw(s: str, field: str, file_name: str, row: int) -> float:
    try:
        f = float(s)
    except ValueError:
        exc = BadDataError(
            f"In MMASeq output, file {file_name!r}, row {row}, "
            f"expected field {field!r} to be a number, got {s!r}"
        )
        raise exc from None
    else:
        if isfinite(f):
            return f / 100
        else:
            raise BadDataError(
                f"In MMASeq output, file {file_name!r}, row {row}, "
                f"expected field {field!r} to be finite, but got {f}"
            )


def parse_int(int_str: str, field: str, file_name: str, row: int) -> int:
    try:
        return int(int_str)
    except ValueError:
        exc = BadDataError(
            f"In MMASeq output, file {file_name!r}, row {row}, "
            f"expected field {field!r} to be an integer, got {int_str!r}"
        )
        raise exc from None
