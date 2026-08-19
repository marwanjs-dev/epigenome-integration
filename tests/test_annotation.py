"""TSS extraction and nearest-gene annotation.

Strand handling is the part most likely to go quietly wrong, so it gets the
most attention here.
"""

from __future__ import annotations

import pandas as pd
import pytest

from epi.annotation import annotate_peaks, extract_tss, parse_attributes
from epi.config import Promoter
from epi.tables import TableError

from conftest import integrated_peak


def gtf_row(chromosome, feature, start, end, strand, attributes):
    return "\t".join(
        [chromosome, "src", feature, str(start), str(end), ".", strand, ".", attributes]
    )


PLUS_GENE = 'gene_id "G1"; transcript_id "T1"; gene_name "Aaa"; gene_biotype "protein_coding";'
MINUS_GENE = 'gene_id "G2"; transcript_id "T2"; gene_name "Bbb"; gene_biotype "lncRNA";'


def test_parse_attributes_reads_quoted_pairs():
    assert parse_attributes(PLUS_GENE)["gene_name"] == "Aaa"


def test_tss_is_the_five_prime_end_on_each_strand():
    lines = [
        "# a comment",
        gtf_row("1", "transcript", 1000, 5000, "+", PLUS_GENE),
        gtf_row("1", "transcript", 8000, 9000, "-", MINUS_GENE),
        gtf_row("1", "exon", 1000, 1200, "+", PLUS_GENE),  # ignored
    ]

    tss = extract_tss(lines).set_index("transcript_id")

    # GTF is 1-based inclusive; BED is 0-based half-open, hence the -1.
    assert tss.loc["T1", "tss_start"] == 999  # plus strand: the left end
    assert tss.loc["T2", "tss_start"] == 8999  # minus strand: the right end
    assert tss.loc["T2", "tss_end"] == 9000


def test_missing_gene_name_falls_back_to_the_gene_id():
    lines = [gtf_row("1", "transcript", 1000, 5000, "+", 'gene_id "G9"; transcript_id "T9";')]

    assert extract_tss(lines).loc[0, "gene_name"] == "G9"


def test_gtf_with_no_transcripts_is_an_error():
    with pytest.raises(TableError, match="No transcript records"):
        extract_tss([gtf_row("1", "exon", 1, 2, "+", PLUS_GENE)])


def test_malformed_gtf_row_names_the_line():
    with pytest.raises(TableError, match="line 1"):
        extract_tss(["1\ttranscript\t1\t2\n"])


def test_unknown_strand_is_rejected():
    with pytest.raises(TableError, match="Unexpected strand"):
        extract_tss([gtf_row("1", "transcript", 1, 2, "?", PLUS_GENE)])


# ---------------------------------------------------------------------------
# Promoter windows
# ---------------------------------------------------------------------------


def test_promoter_window_follows_transcription_direction(promoter):
    assert promoter.interval(10_000, "+") == (9_500, 11_500)
    assert promoter.interval(10_000, "-") == (8_500, 10_500)


def test_promoter_window_is_clamped_at_the_chromosome_start(promoter):
    assert promoter.interval(100, "+")[0] == 0


def test_unknown_strand_has_no_promoter(promoter):
    with pytest.raises(ValueError, match="Unexpected strand"):
        promoter.interval(1000, "?")


# ---------------------------------------------------------------------------
# Nearest-gene assignment
# ---------------------------------------------------------------------------


def test_peak_over_a_tss_is_called_a_promoter(promoter, tss_table):
    peaks = pd.DataFrame([integrated_peak("p1", 900, 1100)])

    annotated = annotate_peaks(peaks, tss_table, promoter).iloc[0]

    assert annotated["region_type"] == "promoter"
    assert annotated["nearest_gene_id"] == "ENSG_PLUS"
    assert annotated["promoter_overlap_bp"] > 0


def test_peak_far_from_any_tss_is_called_distal(promoter, tss_table):
    peaks = pd.DataFrame([integrated_peak("p1", 20_000, 20_200)])

    annotated = annotate_peaks(peaks, tss_table, promoter).iloc[0]

    assert annotated["region_type"] == "distal"
    assert annotated["distance_to_tss_bp"] == 20_100 - 999


def test_distance_sign_marks_upstream_and_downstream(promoter, tss_table):
    # Midpoint 20,100 is to the right of both TSSs. On the plus-strand gene
    # that is downstream; on the minus-strand gene it is upstream.
    peaks = pd.DataFrame(
        [
            integrated_peak("plus_side", 20_000, 20_200),
            integrated_peak("minus_side", 40_000, 40_200),
        ]
    )

    annotated = annotate_peaks(peaks, tss_table, promoter).set_index("atac_peak_id")

    assert annotated.loc["plus_side", "nearest_gene_id"] == "ENSG_PLUS"
    assert annotated.loc["plus_side", "relative_distance_to_tss_bp"] > 0
    assert annotated.loc["minus_side", "nearest_gene_id"] == "ENSG_MINUS"
    assert annotated.loc["minus_side", "relative_distance_to_tss_bp"] > 0


def test_ties_prefer_protein_coding_genes(promoter):
    # Two transcripts at the very same position, one coding and one not.
    tss = pd.DataFrame(
        [
            {
                "chromosome": "1",
                "tss_start": 5000,
                "tss_end": 5001,
                "gene_id": "NONCODING",
                "gene_name": "Aaa",  # sorts first alphabetically
                "transcript_id": "T_NC",
                "strand": "+",
                "gene_biotype": "lncRNA",
                "transcript_biotype": "lncRNA",
            },
            {
                "chromosome": "1",
                "tss_start": 5000,
                "tss_end": 5001,
                "gene_id": "CODING",
                "gene_name": "Zzz",
                "transcript_id": "T_PC",
                "strand": "+",
                "gene_biotype": "protein_coding",
                "transcript_biotype": "protein_coding",
            },
        ]
    )
    peaks = pd.DataFrame([integrated_peak("p1", 4900, 5100)])

    annotated = annotate_peaks(peaks, tss, promoter).iloc[0]

    assert annotated["nearest_gene_id"] == "CODING"


def test_a_chromosome_without_annotation_is_an_error(promoter, tss_table):
    peaks = pd.DataFrame([integrated_peak("p1", 100, 200, chromosome="99")])

    with pytest.raises(TableError, match="No TSS annotation for chromosomes"):
        annotate_peaks(peaks, tss_table, promoter)


def test_annotation_does_not_depend_on_tss_row_order(promoter, tss_table):
    peaks = pd.DataFrame([integrated_peak("p1", 20_000, 20_200)])

    forwards = annotate_peaks(peaks, tss_table, promoter)
    backwards = annotate_peaks(peaks, tss_table.iloc[::-1], Promoter(500, 1500))

    pd.testing.assert_frame_equal(forwards, backwards)
