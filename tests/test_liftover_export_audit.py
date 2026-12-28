"""Regression tests for liftover, ref_export, gtf2tx, genemodel, and seqops audits."""

from __future__ import annotations

import pysam

from coralsnake import seqops
from coralsnake.gbam2tbam import _build_index, remap_read
from coralsnake.genemodel import GeneModel
from coralsnake.gtf import load_gtf
from coralsnake.gtf2tx import rank_transcript, read_gtf
from coralsnake.ref_export import export_gtf
from coralsnake.table_liftover import genome_to_transcript, transcript_to_genome
from coralsnake.tbam2gbam import remap_to_genome, reverse_md
from coralsnake.utils import Span, Transcript


def _mk_tx(gene_id, tx_id, chrom, strand, exons):
    t = Transcript()
    t.gene_id = gene_id
    t.transcript_id = tx_id
    t.chrom = chrom
    t.strand = strand
    for i, (s, e) in enumerate(exons, 1):
        t.add_exon(i, Span(s, e))
    return t


def test_table_liftover_strand_aware_and_oob_safe():
    t_plus = _mk_tx("GP", "TP", "chr1", "+", [(100, 150)])
    t_minus = _mk_tx("GM", "TM", "chr1", "-", [(100, 150)])
    annot = {"GP": {"TP": t_plus}, "GM": {"TM": t_minus}}

    # g2t must respect strand: + site hits GP, - site hits GM
    genes, gpos = genome_to_transcript(annot, ["chr1", "chr1"], [101, 101], ["+", "-"])
    assert genes.tolist() == ["GP", "GM"]
    assert gpos.tolist() == [1, 50]

    # t2g out-of-bounds position past transcript end must not raise IndexError
    chroms, pos = transcript_to_genome(annot, ["GP", "GP"], [1, 9999])
    assert chroms.tolist() == ["chr1", None]
    assert pos.tolist() == [101, 0]


def test_ref_export_gtf_semicolons_roundtrip_via_genemodel(tmp_path):
    gtf = tmp_path / "in.gtf"
    gtf.write_text(
        'chr1\tsim\texon\t101\t200\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; '
        'gene_name "TP53"; gene_biotype "protein_coding"; exon_number "1";\n'
        'chr1\tsim\tstart_codon\t111\t113\t.\t+\t0\tgene_id "G1"; transcript_id "T1";\n'
        'chr1\tsim\tstop_codon\t191\t193\t.\t+\t0\tgene_id "G1"; transcript_id "T1";\n'
    )
    df = load_gtf(str(gtf), use_cache=False)
    out = tmp_path / "exported.gtf"
    export_gtf(df, str(out))

    gm = GeneModel(str(out))
    assert "G1" in gm.genes
    gene = gm.genes["G1"]
    gene_row = [r for r in gene.rows if r.feature == "gene"][0]
    assert gene_row.attributes.get("gene_id") == "G1"
    assert gene_row.attributes.get("gene_name") == "TP53"
    assert gene_row.attributes.get("gene_biotype") == "protein_coding"


def test_gtf2tx_priority_preserved_and_long_transcript_ranking(tmp_path):
    gtf = tmp_path / "prio.gtf"
    gtf.write_text(
        'chr1\tsim\texon\t101\t200\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; '
        'tag "MANE_Select";\n'
        'chr1\tsim\tstart_codon\t111\t113\t.\t+\t0\tgene_id "G1"; transcript_id "T1";\n'
        'chr1\tsim\texon\t101\t200\t.\t+\t.\tgene_id "G2"; transcript_id "T2"; '
        'tag "cds_end_NF"; transcript_support_level "1";\n'
    )
    gd = read_gtf(str(gtf))
    # Priority from exon must not be overwritten by later tagless start_codon
    assert gd["G1"]["T1"].priority == (0, 0)
    # Non-canonical tag must fall through to transcript_support_level
    assert gd["G2"]["T2"].priority == (1, 1)

    # >=100kb transcript must rank better than short transcript
    t_long = _mk_tx("GL", "TL", "chr1", "+", [(0, 120_000)])
    t_short = _mk_tx("GS", "TS", "chr1", "+", [(0, 500)])
    assert rank_transcript("TL", t_long) < rank_transcript("TS", t_short)


def test_gbam2tbam_minus_del_softclip_and_tbam2gbam_adjacent_exons():
    # Minus-strand transcript with deletion + asymmetric soft clips (2S at 5' genomic, 4S at 3' genomic)
    t_minus = _mk_tx("GM", "TM", "chr1", "-", [(100, 150)])
    idx = _build_index({"GM": {"TM": t_minus}})
    gh = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 500}]}
    )
    th = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6"}, "SQ": [{"SN": "TM", "LN": 50}]}
    )
    a = pysam.AlignedSegment(gh)
    a.query_name = "r_del_sc"
    a.flag = 0
    a.reference_name = "chr1"
    a.reference_start = 110
    a.cigarstring = "2S5M2D5M4S"
    a.query_sequence = "CC" + "ACGTA" + "TGCAT" + "GGGG"
    a.query_qualities = pysam.qualitystring_to_array("I" * 16)
    a.mapping_quality = 60

    new = remap_read(a, idx["TM"], th)
    assert new is not None
    # On '-' strand, leading 2S and trailing 4S swap so they match reversed SEQ
    assert new.cigartuples[0] == (4, 4)
    assert new.cigartuples[-1] == (4, 2)
    assert sum(n for op, n in new.cigartuples if op in (0, 1, 4)) == len(new.query_sequence)

    # tbam2gbam adjacent exons (0-bp intron) must merge consecutive M ops instead of 10M10M
    t_adj = _mk_tx("GA", "TA", "chr1", "+", [(100, 110), (110, 120)])
    th_adj = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6"}, "SQ": [{"SN": "TA", "LN": 20}]}
    )
    tr = pysam.AlignedSegment(th_adj)
    tr.query_name = "r_adj"
    tr.flag = 0
    tr.reference_name = "TA"
    tr.reference_start = 0
    tr.cigarstring = "20M"
    tr.query_sequence = "A" * 20
    tr.query_qualities = pysam.qualitystring_to_array("I" * 20)
    tr.mapping_quality = 60
    gr = remap_to_genome(tr, gh, t_adj, None)
    assert gr.cigarstring == "20M"


def test_seqops_lowercase_md_and_long_fasta_header(tmp_path):
    assert reverse_md("3a2^cg1") == "1^cg2t3"
    assert seqops.batch_base_conversion(["AcGt"], "A", "g") == ["gcGt"]

    # Header longer than 64 KiB must not have its tail base-converted
    in_fa = tmp_path / "long_hdr.fa"
    out_fa = tmp_path / "out.fa"
    hdr = ">" + "C" * 70000 + "\n"
    in_fa.write_text(hdr + "CCGG\n")
    seqops.convert_fasta_file(str(in_fa), str(out_fa), "C", "T")
    lines = out_fa.read_text().splitlines()
    assert lines[0] == ">" + "C" * 70000
    assert lines[1] == "TTGG"
