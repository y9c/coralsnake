#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Tests for ``coralsnake.rnaseqc`` (the ``qc`` RNA-seq metrics).

Builds a tiny synthetic GTF + BAM in ``tmp_path`` and checks the exact QC
metrics (mapping statistics, exon/intronic/intergenic/ambiguous classification,
gene counts / TPM, genes detected).
"""

import pysam
import pytest

from coralsnake.rnaseqc import run_rnaseqc, _estimate_library_complexity

GENE1 = "G1"
GENE2 = "G2"

GTF = """chr1\tsrc\tgene\t101\t400\t.\t+\t.\tgene_id \"G1\"; gene_name \"GENE1\";
chr1\tsrc\texon\t101\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";
chr1\tsrc\texon\t301\t400\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";
chr1\tsrc\tgene\t501\t600\t.\t-\t.\tgene_id \"G2\"; gene_name \"GENE2\";
chr1\tsrc\texon\t501\t600\t.\t-\t.\tgene_id \"G2\"; transcript_id \"T2\"; gene_name \"GENE2\";
"""


@pytest.fixture
def qc_inputs(tmp_path):
    gtf = tmp_path / "anno.gtf"
    gtf.write_text(GTF)

    bam = tmp_path / "reads.bam"
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 10000}]}
    )

    def _mk(qname, start, cigar, flag=0):
        a = pysam.AlignedSegment(header)
        a.query_name = qname
        a.flag = flag
        a.reference_name = "chr1"
        a.reference_start = start
        a.cigarstring = cigar
        # query length = number of bases the CIGAR consumes from the query
        qlen = sum(length for op, length in a.cigartuples if op in (0, 1, 4, 7, 8))
        a.query_sequence = "A" * qlen
        a.query_qualities = pysam.qualitystring_to_array("I" * qlen)
        a.mapping_quality = 60
        a.set_tag("NM", 0)
        return a

    reads = [
        _mk("ex1", 100, "50M"),                 # exonic (G1 exon1)
        _mk("spliced", 100, "25M200N25M"),      # exonic (G1, 2 blocks)
        _mk("ambig", 100, "25M375N25M"),        # ambiguous (G1 exon + G2 exon)
        _mk("ex2", 115, "50M"),                 # exonic (G1 exon1)
        _mk("dup", 130, "30M", flag=0x400),     # exonic + duplicate
        _mk("intr", 220, "20M"),                # intronic (G1 body)
        _mk("inter", 5000, "20M"),              # intergenic
    ]
    reads.sort(key=lambda r: r.reference_start)
    with pysam.AlignmentFile(bam, "wb", header=header) as out:
        for r in reads:
            out.write(r)

    return str(gtf), str(bam)


def _read_metrics(path):
    d = {}
    for line in open(path):
        if "\t" in line:
            k, _, v = line.rstrip("\n").partition("\t")
            d[k] = v
    return d


def test_core_metrics(qc_inputs, tmp_path, capsys):
    gtf, bam = qc_inputs
    outdir = tmp_path / "out"
    m = run_rnaseqc(
        bam, gtf, str(outdir), sample="s", unpaired=True,
        mapping_quality=0, detection_threshold=3,
    )

    assert m["Mapping Rate"] == 1.0
    assert m["Unique Rate of Mapped"] == pytest.approx(6 / 7)
    assert m["Duplicate Rate of Mapped"] == pytest.approx(1 / 7)
    assert m["Exonic Rate"] == pytest.approx(4 / 7)
    assert m["Intronic Rate"] == pytest.approx(1 / 7)
    assert m["Intergenic Rate"] == pytest.approx(1 / 7)
    assert m["Ambiguous Alignment Rate"] == pytest.approx(1 / 7)
    assert m["Intragenic Rate"] == pytest.approx(5 / 7)
    assert m["rRNA Rate"] == 0.0
    assert m["Read Length"] == 50
    assert m["Genes Detected"] == 1
    assert m["Total Reads (Raw)"] == 7

    # output files
    metrics_file = outdir / "s.metrics.tsv"
    assert metrics_file.exists()
    md = _read_metrics(metrics_file)
    assert md["Mapping Rate"] == "1"

    # gene counts (high-quality, unambiguous reads; dup counts but not unique)
    gene_reads = {}
    for line in open(outdir / "s.gene_reads.tsv").read().splitlines()[1:]:
        n, name, c = line.split("\t")
        gene_reads[n] = int(c)
    assert gene_reads["G1"] == 4

    tpm = {}
    for line in open(outdir / "s.gene_tpm.tsv").read().splitlines()[1:]:
        n, name, v = line.split("\t")
        tpm[n] = float(v)
    assert tpm["G1"] == pytest.approx(1e6, rel=1e-3)  # only expressed gene -> 1e6
    assert tpm.get("G2", 0.0) == 0.0  # G2 has no counts -> not emitted


def test_metrics_written_and_rerunnable(qc_inputs, tmp_path):
    gtf, bam = qc_inputs
    outdir = tmp_path / "out2"
    run_rnaseqc(bam, gtf, str(outdir), unpaired=True)
    assert (outdir / "reads.metrics.tsv").exists()
    assert (outdir / "reads.gene_reads.tsv").exists()
    assert (outdir / "reads.gene_tpm.tsv").exists()
    assert (outdir / "reads.exon_reads.tsv").exists()


def test_library_complexity():
    assert _estimate_library_complexity(0, 0) == 0
    assert _estimate_library_complexity(10, 0) == 0
    # more duplication -> LOWER estimated library complexity
    assert _estimate_library_complexity(1000, 500) < _estimate_library_complexity(
        1000, 100
    )


def _write_bam(path, records, chrom_len=10000):
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": chrom_len}]}
    )
    segs = []
    for spec in records:
        a = pysam.AlignedSegment(header)
        a.query_name = spec["qname"]
        a.flag = spec.get("flag", 0)
        a.reference_name = "chr1"
        a.reference_start = spec["start"]
        a.cigarstring = spec["cigar"]
        qlen = sum(n for op, n in a.cigartuples if op in (0, 1, 4, 7, 8))
        a.query_sequence = "A" * qlen
        a.query_qualities = pysam.qualitystring_to_array("I" * qlen)
        a.mapping_quality = spec.get("mapq", 60)
        a.set_tag("NM", spec.get("nm", 0))
        if "mstart" in spec:
            a.next_reference_name = "chr1"
            a.next_reference_start = spec["mstart"]
            a.template_length = spec.get("tlen", 0)
        segs.append(a)
    segs.sort(key=lambda r: (r.reference_start, r.query_name))
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for r in segs:
            out.write(r)


def test_duplicate_index_or_preserves_strand_and_rrna(tmp_path):
    """A read overlapping both a + rRNA exon and a - non-rRNA exon must retain
    both plus=True, minus=True (ambiguous sense -> excluded from sense rate)
    and ribosomal=True (rRNA Rate == 1.0), regardless of overlap ordering."""
    gtf = tmp_path / "overlap_rrna.gtf"
    gtf.write_text(
        'chr1\tsrc\tgene\t101\t300\t.\t+\t.\tgene_id "GR"; gene_name "RRNA1"; gene_type "rRNA";\n'
        'chr1\tsrc\texon\t101\t300\t.\t+\t.\tgene_id "GR"; transcript_id "TR"; gene_type "rRNA";\n'
        'chr1\tsrc\tgene\t101\t300\t.\t-\t.\tgene_id "GN"; gene_name "NORM1"; gene_type "protein_coding";\n'
        'chr1\tsrc\texon\t101\t300\t.\t-\t.\tgene_id "GN"; transcript_id "TN"; gene_type "protein_coding";\n'
    )
    bam = tmp_path / "r.bam"
    _write_bam(bam, [{"qname": "r1", "start": 120, "cigar": "50M", "flag": 0}])
    m = run_rnaseqc(str(bam), str(gtf), str(tmp_path / "out"), unpaired=True, mapping_quality=0)
    assert m["rRNA Rate"] == pytest.approx(1.0)
    # Hits both + and - strands -> sense_ok = plus ^ minus is False -> NaN
    assert m["End 1 Sense Rate"] != m["End 1 Sense Rate"]


@pytest.mark.parametrize("mode", ["RF", "FR"])
def test_stranded_rf_and_fr_modes(tmp_path, mode):
    """--stranded RF|FR must not KeyError on strand-suffixed labels and must
    assign reads to the matching transcript strand."""
    gtf = tmp_path / "stranded.gtf"
    gtf.write_text(
        'chr1\tsrc\tgene\t101\t400\t.\t+\t.\tgene_id "GP"; gene_name "PLUS";\n'
        'chr1\tsrc\texon\t101\t400\t.\t+\t.\tgene_id "GP"; transcript_id "TP";\n'
        'chr1\tsrc\tgene\t101\t400\t.\t-\t.\tgene_id "GM"; gene_name "MINUS";\n'
        'chr1\tsrc\texon\t101\t400\t.\t-\t.\tgene_id "GM"; transcript_id "TM";\n'
    )
    bam = tmp_path / "pe.bam"
    # Pair aligned to + transcript in FR: R1 forward (99), R2 reverse (147).
    # In RF, that exact pair corresponds to the - transcript (GM).
    _write_bam(
        bam,
        [
            {"qname": "p1", "start": 120, "cigar": "50M", "flag": 99, "mstart": 250, "tlen": 180},
            {"qname": "p1", "start": 250, "cigar": "50M", "flag": 147, "mstart": 120, "tlen": -180},
        ],
    )
    out = tmp_path / f"out_{mode}"
    m = run_rnaseqc(str(bam), str(gtf), str(out), sample="s", stranded=mode, mapping_quality=0)
    assert m["Exonic Rate"] == pytest.approx(1.0)
    counts = dict(
        line.split("\t")[0::2]
        for line in (out / "s.gene_reads.tsv").read_text().splitlines()[1:]
    )
    expected_gene = "GP" if mode == "FR" else "GM"
    assert counts == {expected_gene: "2"}


def test_empty_bam_cigar_ops_multimapping_and_long_qname(tmp_path, monkeypatch):
    gtf = tmp_path / "minus.gtf"
    gtf.write_text(
        'chr1\tsrc\tgene\t101\t1100\t.\t-\t.\tgene_id "GM"; gene_name "MINUS";\n'
        'chr1\tsrc\texon\t101\t1100\t.\t-\t.\tgene_id "GM"; transcript_id "TM"; exon_id "EM1";\n'
    )
    # 1. Empty BAM
    empty_bam = tmp_path / "empty.bam"
    _write_bam(empty_bam, [])
    m_empty = run_rnaseqc(str(empty_bam), str(gtf), str(tmp_path / "o_empty"), unpaired=True)
    assert m_empty["Total Reads (Raw)"] == 0
    assert m_empty["Mapped Reads (Raw)"] == 0

    # 2. Complex CIGAR (S/I/D/=/X), secondary/supplementary skipped, long qname cross-batch
    monkeypatch.setattr("coralsnake.rnaseqc._BATCH", 1)
    long_qname = "q_" + "x" * 220
    bam = tmp_path / "complex.bam"
    _write_bam(
        bam,
        [
            # Exact exon boundary: 1-based [101, 1100] == 0-based [100, 1100)
            # 5S + 20= + 2I + 5D + 20X + 5S -> ref blocks [100, 120) and [125, 145)
            {"qname": long_qname, "start": 100, "cigar": "5S20=2I5D20X5S", "flag": 99, "mstart": 900, "tlen": 845},
            {"qname": long_qname, "start": 900, "cigar": "45M", "flag": 147, "mstart": 100, "tlen": -845},
            # Secondary and supplementary must be excluded from mapped/exonic counts
            {"qname": "sec", "start": 200, "cigar": "50M", "flag": 0x100},
            {"qname": "sup", "start": 200, "cigar": "50M", "flag": 0x800},
        ],
    )
    m = run_rnaseqc(
        str(bam), str(gtf), str(tmp_path / "o_complex"),
        sample="c", mapping_quality=0, detection_threshold=2,
    )
    assert m["Total Reads (Raw)"] == 4
    assert m["Mapped Reads (Raw)"] == 2
    assert m["Exonic Rate"] == pytest.approx(1.0)
    assert m["Average Fragment Length"] == pytest.approx(845.0)

