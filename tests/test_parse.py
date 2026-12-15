from collections.abc import Iterable, Mapping
from pathlib import Path

import pytest

from MMAShim import parse as ssp_parse
from MMAShim.errors import BadDataError
from MMAShim.selection import SampleRole

TABLE_PATH = Path("/mmaseq_out/MMAseq_long.tsv")
# Full MMASeq output of an E. coli sample, with current assembler-suffixed filenames.
# Its sample is renamed to the observed role's samplesheet row.
ERR3528110_TABLE = Path(__file__).parent / "fixtures" / "ERR3528110_MMAseq_long.tsv"

PLASMIDFINDER_FILE = "plasmidfinder_UnkwnAsmblr.tsv"
BLASTN_FILE = "blastn_OXAndm_UnkwnAsmblr.tsv"
CHTYPER_FILE = "chtyper_fumCH.tsv"
KLEBORATE_FILE = "klebsiella_pneumo_complex_hAMRonization_output.txt"
KLEBORATE_SUMMARY_FILE = "klebsiella_pneumo_complex_output.txt"

# The records below are rows from real MMASeq output, unless stated otherwise

PLASMIDFINDER_INCFIB = {
    "Database": "enterobacteriales",
    "Plasmid": "IncFIB(K)",
    "Identity": "98.93",
    "Query / Template length": "560 / 560",
    "Contig": "contig00030 len=57890 cov=62.4 corr=0 origname=NODE_30_length_57890_cov_62.440504_pilon sw=shovill-spades/1.4.2 date=20260211",
    "Position in contig": "3575..4134",
    "Note": "",
    "Accession number": "JN233704",
}
PLASMIDFINDER_INCFII_PKP91 = {
    "Database": "enterobacteriales",
    "Plasmid": "IncFII(pKP91)",
    "Identity": "96.07",
    "Query / Template length": "229 / 230",
    "Contig": "contig00027 len=70658 cov=58.7 corr=0 origname=NODE_27_length_70658_cov_58.726264_pilon sw=shovill-spades/1.4.2 date=20260211",
    "Position in contig": "18075..18302",
    "Note": "",
    "Accession number": "CP000966",
}
PLASMIDFINDER_COL = {
    "Database": "enterobacteriales",
    "Plasmid": "Col(pHAD28)",
    "Identity": "100.0",
    "Query / Template length": "131 / 131",
    "Contig": "contig00021 len=3198 cov=632.2 corr=0 origname=NODE_21_length_3198_cov_632.196353_pilon sw=shovill-spades/1.4.2 date=20260211",
    "Position in contig": "1972..2102",
    "Note": "",
    "Accession number": "KU674895",
}

# These blastn rows predate MMASeq reporting qlen, nident and slen, so those are made
# up. The real subject length is at least 143, as other hits of the sample extend that far.
BLASTN_FORWARD_PARTIAL = {
    "qseqid": "contig00008",
    "sseqid": "Eh0003_OXA-48_right_insert",
    "pident": "100.0",
    "qlen": "4021",
    "nident": "80",
    "slen": "143",
    "length": "80",
    "mismatch": "0",
    "gapopen": "0",
    "qstart": "1",
    "qend": "80",
    "sstart": "63",
    "send": "142",
    "evalue": "2.78e-37",
    "bitscore": "148.0",
}
BLASTN_REVERSE_PARTIAL = BLASTN_FORWARD_PARTIAL | {
    "qseqid": "contig00021",
    "qlen": "120345",
    "nident": "38",
    "length": "38",
    "qstart": "96669",
    "qend": "96706",
    "sstart": "141",
    "send": "104",
    "evalue": "2.6e-14",
    "bitscore": "71.3",
}

KMA_VANA_PARTIAL = {
    "#Template": "VanA_1",
    "Score": "743",
    "Expected": "48271",
    "Template_length": "1032",
    "Template_Identity": "27.33",
    "Template_Coverage": "27.33",
    "Query_Identity": "100.0",
    "Query_Coverage": "365.96",
    "Depth": "0.84",
    "q_value": "46087.87",
    "p_value": "1e-26",
}
KMA_VANA = KMA_VANA_PARTIAL | {
    "#Template": "VanA_2",
    "Score": "582770",
    "Expected": "61",
    "Template_Identity": "99.9",
    "Template_Coverage": "100.0",
    "Query_Identity": "99.9",
    "Query_Coverage": "100.0",
    "Depth": "567.69",
    "q_value": "582585.39",
}
KMA_VANPT2_OPERON = KMA_VANA_PARTIAL | {
    "#Template": "VanPt2_4",
    "Score": "158233",
    "Expected": "28472",
    "Template_Identity": "91.76",
    "Template_Coverage": "100.0",
    "Query_Identity": "91.76",
    "Query_Coverage": "100.0",
    "Depth": "208.15",
    "q_value": "90183.26",
}

CHTYPER_FIMH = {
    "#Template": "fimH70",
    "Score": "32280",
    "Expected": "7",
    "Template_length": "489",
    "Template_Identity": "100.0",
    "Template_Coverage": "100.0",
    "Query_Identity": "100.0",
    "Query_Coverage": "100.0",
    "Depth": "65.88",
    "q_value": "32258.7",
    "p_value": "1e-26",
}

KLEBORATE_TETA = {
    "Gene_symbol": "tet(A).v1",
    "Mutation": "-",
    "Genetic_variation_type": "Gene presence detected",
    "Drug_class": "Tetracycline antibiotic",
    "Input_sequence_ID": "contig00027",
    "Input_gene_length": "70658",
    "Input_gene_start": "35168",
    "Input_gene_stop": "36443",
    "Reference_gene_length": "1275",
    "Reference_gene_start": "0",
    "Reference_gene_stop": "1275",
    "Sequence_identity": "100.00%",
    "Coverage": "100.00%",
    "Reference_accession": "ARO:3000050",
    "Strand_orientation": "-",
    "Software_name": "Kleborate",
    "Software_version": "3.2.4",
    "Reference_database_name": "CARD",
    "Reference_database_version": "3.2.9",
    "Input_protein_length": "-",
    "Reference_protein_length": "-",
    "Input_protein_start": "-",
    "Input_protein_stop": "-",
    "Antimicrobial_agent": "-",
    "Coverage_depth": "-",
    "Coverage_ratio": "-",
    "Predicted_phenotype": "-",
    "predicted_phenotype_confidence_level": "-",
    "Reference_protein_start": "-",
    "Reference_protein_stop": "-",
    "Resistance_mechanism": "-",
}
KLEBORATE_SHV = KLEBORATE_TETA | {
    "Gene_symbol": "SHV-28",
    "Drug_class": "penicillin beta-lactam",
    "Input_sequence_ID": "contig00004",
    "Input_gene_length": "281229",
    "Input_gene_start": "65950",
    "Input_gene_stop": "66811",
    "Reference_gene_length": "861",
    "Reference_gene_stop": "861",
    "Sequence_identity": "99.88%",
    "Reference_accession": "ARO:3000008",
}
# A few of the columns from Kleborate's summary output
KLEBORATE_SUMMARY = {
    "enterobacteriales__species__species": "Klebsiella pneumoniae",
    "klebsiella_pneumo_complex__mlst__ST": "ST15",
    "klebsiella_pneumo_complex__kaptive__K_locus_identity": "99.97%",
}


OBSERVED = SampleRole.OBSERVED.value
ONLY_OBSERVED = [SampleRole.OBSERVED]
BOTH_ROLES = [SampleRole.OBSERVED, SampleRole.DECLARED]


def long_table(
    records: Iterable[tuple[str, str, int, Mapping[str, str]]], sample: str = OBSERVED
) -> str:
    """Render (module, file name, row, {column: value}) records as an MMASeq long table."""
    lines = [ssp_parse.MMASEQ_HEADER]
    for module, file_name, row, record in records:
        for column, value in record.items():
            lines.append(f"{sample}\t{module}\t{file_name}\t{row}\t{column}\t{value}")
    return "\n".join(lines) + "\n"


def parse(
    records: Iterable[tuple[str, str, int, Mapping[str, str]]],
    sample: str = OBSERVED,
    roles: Iterable[SampleRole] = ONLY_OBSERVED,
) -> list[tuple[str, str]]:
    """Parse the records as the MMASeq output of a run with the given samplesheet roles."""
    return ssp_parse.parse_mmaseq_table(long_table(records, sample), TABLE_PATH, roles)


def test_real_sample_output_is_parsed() -> None:
    # Only chtyper and plasmidfinder are kept: resfinder, serotypefinder,
    # virulencefinder and kmeraligner_wrangler output is ignored
    assert ssp_parse.read_and_parse_mmaseq_table(ERR3528110_TABLE, ONLY_OBSERVED) == [
        ("chtyper_1_template", "fimH70"),
        ("chtyper_1_identity", "1.0000"),
        ("chtyper_1_template_coverage", "1.0000"),
        ("chtyper_2_template", "fumC24"),
        ("chtyper_2_identity", "1.0000"),
        ("chtyper_2_template_coverage", "1.0000"),
        ("plasmidfinder_1_plasmid", "IncI1-I(Alpha)"),
        ("plasmidfinder_1_identity", "1.0000"),
        ("plasmidfinder_1_template_coverage", "1.0000"),
        ("plasmidfinder_1_query_contig", "contig00027"),
        ("plasmidfinder_1_template_accession", "AP005147"),
    ]


def test_plasmidfinder_reports_confident_hit() -> None:
    assert parse([("plasmidfinder", PLASMIDFINDER_FILE, 1, PLASMIDFINDER_INCFIB)]) == [
        ("plasmidfinder_1_plasmid", "IncFIB(K)"),
        ("plasmidfinder_1_identity", "0.9893"),
        ("plasmidfinder_1_template_coverage", "1.0000"),
        ("plasmidfinder_1_query_contig", "contig00030"),
        ("plasmidfinder_1_template_accession", "JN233704"),
    ]


@pytest.mark.parametrize(
    "filename",
    [
        "plasmidfinder.tsv",
        "plasmidfinder_UnkwnAsmblr.tsv",
        "plasmidfinder_shovill.tsv",
        "plasmidfinderCustom.tsv",
    ],
)
def test_plasmidfinder_accepts_filename_variants(filename: str) -> None:
    assert parse([("plasmidfinder", filename, 1, PLASMIDFINDER_INCFIB)])


@pytest.mark.parametrize(
    "filename",
    [
        "other.tsv",
        "Plasmidfinder.tsv",
        "plasmidfinder",
        "plasmidfinder.tsv.bak",
    ],
)
def test_plasmidfinder_rejects_unrelated_filenames(filename: str) -> None:
    with pytest.raises(BadDataError, match="plasmidfinder.*row 1.*starting with"):
        parse([("plasmidfinder", filename, 1, PLASMIDFINDER_INCFIB)])


@pytest.mark.parametrize(
    "field",
    [
        "Query / Template length",
        "Identity",
        "Plasmid",
        "Contig",
        "Accession number",
    ],
)
def test_plasmidfinder_retains_required_field_validation(field: str) -> None:
    record = {key: value for key, value in PLASMIDFINDER_INCFIB.items() if key != field}
    with pytest.raises(BadDataError, match="required fields are missing"):
        parse([("plasmidfinder", "plasmidfinder.tsv", 1, record)])


@pytest.mark.parametrize(
    "filename",
    [
        "klebsiella_pneumo_complex_output.txt",
        "klebsiella_oxytoca_complex_output.txt",
    ],
)
def test_kleborate_ignores_summary_files(filename: str) -> None:
    assert parse([("kleborate", filename, 1, {"species": "Klebsiella"})]) == []


def test_plasmidfinder_keeps_imprecise_hit_unmarked_and_drops_low_confidence_hit() -> None:
    # Hits below 90% are dropped. Hits below 98% identity are kept as they are:
    # marking them is left to MMAparse.
    # The second record is modified from real output to fall below 90%
    results = dict(
        parse(
            [
                ("plasmidfinder", PLASMIDFINDER_FILE, 3, PLASMIDFINDER_INCFII_PKP91),
                (
                    "plasmidfinder",
                    PLASMIDFINDER_FILE,
                    4,
                    PLASMIDFINDER_INCFII_PKP91 | {"Identity": "89.0"},
                ),
            ]
        )
    )

    assert results["plasmidfinder_3_plasmid"] == "IncFII(pKP91)"
    assert results["plasmidfinder_3_template_coverage"] == "0.9957"
    assert "plasmidfinder_4_plasmid" not in results


def test_plasmidfinder_relaxes_thresholds_for_col_plasmids() -> None:
    # Modified from real output so both hits fall between the Col and non-Col thresholds
    weak_hit = {"Identity": "85.0", "Query / Template length": "112 / 131"}
    results = dict(
        parse(
            [
                ("plasmidfinder", PLASMIDFINDER_FILE, 1, PLASMIDFINDER_COL | weak_hit),
                ("plasmidfinder", PLASMIDFINDER_FILE, 2, PLASMIDFINDER_INCFIB | weak_hit),
            ]
        )
    )

    assert results["plasmidfinder_1_plasmid"] == "Col(pHAD28)"
    assert "plasmidfinder_2_plasmid" not in results


def test_plasmidfinder_rejects_malformed_lengths() -> None:
    record = PLASMIDFINDER_INCFIB | {"Query / Template length": "560/560"}

    with pytest.raises(
        BadDataError, match=r"file 'plasmidfinder_UnkwnAsmblr.tsv', row 4.*Query / Template length"
    ):
        parse([("plasmidfinder", PLASMIDFINDER_FILE, 4, record)])


@pytest.mark.parametrize("contig", ["", " ", "NA"])
def test_plasmidfinder_preserves_hits_without_contigs(contig: str) -> None:
    record = PLASMIDFINDER_INCFIB | {"Contig": contig}
    results = dict(parse([("plasmidfinder", PLASMIDFINDER_FILE, 1, record)]))
    assert results["plasmidfinder_1_query_contig"] == "NA"


def test_blastn_drops_partial_hits_and_accepts_full_hits_on_both_strands() -> None:
    # The full-length hits are synthetic: the real sample only had partial hits
    full_forward = BLASTN_FORWARD_PARTIAL | {"sstart": "1", "send": "143", "length": "143"}
    full_reverse = BLASTN_REVERSE_PARTIAL | {"sstart": "143", "send": "1", "length": "143"}
    results = parse(
        [
            ("blastn", BLASTN_FILE, 1, BLASTN_FORWARD_PARTIAL),
            ("blastn", BLASTN_FILE, 2, BLASTN_REVERSE_PARTIAL),
            ("blastn", BLASTN_FILE, 3, full_reverse),
            ("blastn", BLASTN_FILE, 4, full_forward),
        ]
    )

    # Keys are prefixed blastn_ so they cannot collide with plasmidfinder's
    assert results == [
        ("blastn_3_identity", "1.0000"),
        ("blastn_3_template_coverage", "1.0000"),
        ("blastn_3_query_id", "contig00021"),
        ("blastn_3_template_id", "Eh0003_OXA-48_right_insert"),
        ("blastn_4_identity", "1.0000"),
        ("blastn_4_template_coverage", "1.0000"),
        ("blastn_4_query_id", "contig00008"),
        ("blastn_4_template_id", "Eh0003_OXA-48_right_insert"),
    ]


def test_blastn_requires_near_perfect_hits() -> None:
    full = BLASTN_FORWARD_PARTIAL | {"sstart": "1", "send": "143", "length": "143"}
    results = dict(
        parse(
            [
                # Identity just at, and just below, the threshold
                ("blastn", BLASTN_FILE, 1, full | {"pident": "99.0"}),
                ("blastn", BLASTN_FILE, 2, full | {"pident": "98.9"}),
                # 142 of 143 bases is above the coverage threshold, 141 is below
                ("blastn", BLASTN_FILE, 3, full | {"send": "142"}),
                ("blastn", BLASTN_FILE, 4, full | {"send": "141"}),
            ]
        )
    )

    assert results["blastn_1_identity"] == "0.9900"
    assert results["blastn_3_template_coverage"] == "0.9930"
    assert not any(key.startswith(("blastn_2_", "blastn_4_")) for key in results)


@pytest.mark.parametrize(
    ("file_name", "record", "message"),
    [
        (BLASTN_FILE, BLASTN_FORWARD_PARTIAL | {"slen": "0"}, "row 1.*'slen'.*at least 1"),
        (BLASTN_FILE, BLASTN_FORWARD_PARTIAL | {"sstart": "x"}, "row 1.*'sstart'.*integer"),
        (BLASTN_FILE, BLASTN_FORWARD_PARTIAL | {"pident": "x"}, "row 1.*'pident'.*number"),
        # MMASeq used to omit slen, without which coverage cannot be computed
        (
            BLASTN_FILE,
            {k: v for k, v in BLASTN_FORWARD_PARTIAL.items() if k != "slen"},
            "row 1.*missing.*'slen'",
        ),
        # Only the OXAndm database is parsed
        ("blastn_other_UnkwnAsmblr.tsv", BLASTN_FORWARD_PARTIAL, "expects only file"),
    ],
)
def test_blastn_rejects_malformed_records(
    file_name: str, record: dict[str, str], message: str
) -> None:
    with pytest.raises(BadDataError, match=message):
        parse([("blastn", file_name, 1, record)])


def test_kmeraligner_distinguishes_operon_file_and_ignores_other_databases() -> None:
    results = parse(
        [
            ("kmeraligner", "kmeraligner_vancomycin.tsv", 1, KMA_VANA_PARTIAL),
            ("kmeraligner", "kmeraligner_vancomycin.tsv", 2, KMA_VANA),
            ("kmeraligner", "kmeraligner_vancomycinOperon.tsv", 2, KMA_VANPT2_OPERON),
            ("kmeraligner", "kmeraligner_elmDB.tsv", 1, KMA_VANA),
        ],
    )

    assert results == [
        ("kma_2_template", "VanA_2"),
        ("kma_2_identity", "0.9990"),
        ("kma_2_template_coverage", "1.0000"),
        ("kma_operon_2_template", "VanPt2_4"),
        ("kma_operon_2_identity", "0.9176"),
        ("kma_operon_2_template_coverage", "1.0000"),
    ]


def test_chtyper_reports_hit() -> None:
    assert parse([("chtyper", CHTYPER_FILE, 1, CHTYPER_FIMH)]) == [
        ("chtyper_1_template", "fimH70"),
        ("chtyper_1_identity", "1.0000"),
        ("chtyper_1_template_coverage", "1.0000"),
    ]


def test_kleborate_reports_hits_and_ignores_summary_file() -> None:
    results = parse(
        [
            ("kleborate", KLEBORATE_FILE, 1, KLEBORATE_TETA),
            ("kleborate", KLEBORATE_FILE, 2, KLEBORATE_SHV),
            ("kleborate", KLEBORATE_SUMMARY_FILE, 1, KLEBORATE_SUMMARY),
        ],
        sample="unkwnAssmbly_observed",
    )

    assert results == [
        ("kleborate_1_gene_symbol", "tet(A).v1"),
        ("kleborate_1_identity", "1.0000"),
        ("kleborate_1_template_coverage", "1.0000"),
        ("kleborate_1_drug_class", "Tetracycline antibiotic"),
        ("kleborate_2_gene_symbol", "SHV-28"),
        ("kleborate_2_identity", "0.9988"),
        ("kleborate_2_template_coverage", "1.0000"),
        ("kleborate_2_drug_class", "penicillin beta-lactam"),
    ]


@pytest.mark.parametrize("prefix", ["unkwnAssmbly_", "shovill_"])
def test_kleborate_sample_prefix_counts_as_same_sample(prefix: str) -> None:
    # As in real K. pneumoniae output: other modules report the sample as-is,
    # while kleborate prefixes it with the assembler name
    table = long_table(
        [("plasmidfinder", PLASMIDFINDER_FILE, 1, PLASMIDFINDER_INCFIB)]
    ) + long_table(
        [("kleborate", KLEBORATE_FILE, 1, KLEBORATE_TETA)], sample=f"{prefix}observed"
    ).removeprefix(f"{ssp_parse.MMASEQ_HEADER}\n")

    keys = [key for key, _ in ssp_parse.parse_mmaseq_table(table, TABLE_PATH, ONLY_OBSERVED)]

    assert "kleborate_1_gene_symbol" in keys
    assert "plasmidfinder_1_plasmid" in keys


def test_other_sample_is_rejected() -> None:
    with pytest.raises(
        BadDataError, match=r"line 2, found sample 'declared', expected only samples \['observed'\]"
    ):
        parse([("chtyper", CHTYPER_FILE, 1, CHTYPER_FIMH)], sample="declared")


def test_declared_keys_are_prefixed() -> None:
    table = long_table([("chtyper", CHTYPER_FILE, 1, CHTYPER_FIMH)]) + long_table(
        [("chtyper", CHTYPER_FILE, 1, CHTYPER_FIMH)], sample="shovill_declared"
    ).removeprefix(f"{ssp_parse.MMASEQ_HEADER}\n")

    assert ssp_parse.parse_mmaseq_table(table, TABLE_PATH, BOTH_ROLES) == [
        ("declared_chtyper_1_template", "fimH70"),
        ("declared_chtyper_1_identity", "1.0000"),
        ("declared_chtyper_1_template_coverage", "1.0000"),
        ("chtyper_1_template", "fimH70"),
        ("chtyper_1_identity", "1.0000"),
        ("chtyper_1_template_coverage", "1.0000"),
    ]


def test_kleborate_reports_mutation() -> None:
    # As in real K. pneumoniae output, where GyrA is reported with a QRDR mutation
    record = KLEBORATE_TETA | {
        "Gene_symbol": "GyrA",
        "Mutation": "p.Ser83Ile",
        "Genetic_variation_type": "Protein variant detected",
        "Drug_class": "fluoroquinolone antibiotic",
        "Sequence_identity": "99.44%",
        "Coverage": "100.00%",
    }

    assert parse([("kleborate", KLEBORATE_FILE, 1, record)]) == [
        ("kleborate_1_gene_symbol", "GyrA"),
        ("kleborate_1_identity", "0.9944"),
        ("kleborate_1_template_coverage", "1.0000"),
        ("kleborate_1_drug_class", "fluoroquinolone antibiotic"),
        ("kleborate_1_mutation", "p.Ser83Ile"),
    ]


def test_kleborate_skips_missing_drug_class() -> None:
    record = KLEBORATE_TETA | {"Drug_class": "-"}

    keys = [key for key, _ in parse([("kleborate", KLEBORATE_FILE, 1, record)])]

    assert keys == [
        "kleborate_1_gene_symbol",
        "kleborate_1_identity",
        "kleborate_1_template_coverage",
    ]


def test_kleborate_requires_percent_sign() -> None:
    record = KLEBORATE_TETA | {"Coverage": "100.00"}

    with pytest.raises(BadDataError, match="row 1, expected field 'Coverage' to end with '%'"):
        parse([("kleborate", KLEBORATE_FILE, 1, record)])


@pytest.mark.parametrize("identity", ["abc", "nan", "inf"])
def test_percentages_must_be_finite_numbers(identity: str) -> None:
    record = CHTYPER_FIMH | {"Template_Identity": identity}

    with pytest.raises(BadDataError, match="row 1, expected field 'Template_Identity'"):
        parse([("chtyper", CHTYPER_FILE, 1, record)])


def test_missing_required_field_is_reported() -> None:
    record = {k: v for k, v in KMA_VANA.items() if k != "Template_Identity"}

    with pytest.raises(
        BadDataError, match="row 5, the following required fields are missing: 'Template_Identity'"
    ):
        parse([("kmeraligner", "kmeraligner_vancomycin.tsv", 5, record)])


def test_unexpected_file_name_is_reported() -> None:
    with pytest.raises(
        BadDataError, match="module 'chtyper' expects only file 'chtyper_fumCH.tsv'"
    ):
        parse([("chtyper", "chtyper_other.tsv", 1, CHTYPER_FIMH)])


def test_results_are_ordered_numerically_by_row() -> None:
    results = parse(
        [
            ("chtyper", CHTYPER_FILE, 10, CHTYPER_FIMH),
            ("chtyper", CHTYPER_FILE, 2, CHTYPER_FIMH | {"#Template": "fumC24"}),
        ]
    )

    assert [key for key, _ in results][::3] == ["chtyper_2_template", "chtyper_10_template"]


def test_duplicate_derived_keys_are_rejected() -> None:
    # Both files are treated as the non-operon vancomycin database, so their keys collide
    with pytest.raises(
        BadDataError, match="derived key 'kma_2_template' was produced more than once"
    ):
        parse(
            [
                ("kmeraligner", "kmeraligner_vancomycin.tsv", 2, KMA_VANA),
                ("kmeraligner", "kmeraligner_vancomycin2.tsv", 2, KMA_VANA),
            ]
        )


def test_long_table_tolerates_crlf_and_trailing_empty_lines() -> None:
    table = long_table([("chtyper", CHTYPER_FILE, 1, CHTYPER_FIMH)])
    table = table.replace("\n", "\r\n") + "\r\n\r\n"

    assert len(ssp_parse.parse_mmaseq_table(table, TABLE_PATH, ONLY_OBSERVED)) == 3


HEADER = ssp_parse.MMASEQ_HEADER


@pytest.mark.parametrize(
    ("table", "message"),
    [
        ("", "is empty, expected a header line"),
        ("Sample\tModule\n", "line 1, expected header"),
        (f"{HEADER}\nobserved\tm\tf\t1\tc\n", "line 2, expected 6 tab-separated fields, got 5"),
        (
            f"{HEADER}\nobserved\tm\tf\tone\tc\tv\n",
            "line 2, expected field Row to be an integer, got 'one'",
        ),
        (
            f"{HEADER}\nobserved\tm\tf\t1\tc\tv\ndeclared\tm\tf\t1\td\tv\n",
            r"line 3, found sample 'declared', expected only samples \['observed'\]",
        ),
        (
            f"{HEADER}\nobserved\tm\tf\t1\tc\tv\nobserved\tm\tf\t1\tc\tw\n",
            "line 3, found column 'c' for file 'f', row 1",
        ),
        (
            f"{HEADER}\nobserved\tm\tf\t1\tc\tv\n\nobserved\tm\tf\t1\td\tv\n",
            "line 3, found empty line followed by nonempty lines",
        ),
    ],
)
def test_malformed_long_table_is_rejected_with_location(table: str, message: str) -> None:
    with pytest.raises(BadDataError, match=f"MMASeq long table {TABLE_PATH}.*{message}"):
        ssp_parse.parse_mmaseq_table(table, TABLE_PATH, ONLY_OBSERVED)
