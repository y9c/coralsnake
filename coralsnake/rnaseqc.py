#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
# RNA-seq quality control for coralsnake.
#
# This is deliberately a *slight* extension of coralsnake: rather than
# re-implementing annotation / interval machinery, it leans on what the package
# already ships:
#
#   * coralsnake.genemodel.GeneModel      -> parse the GTF into genes + exons
#   * ruranges.numpy.overlaps
#                                         -> vectorized per-read interval overlap
#   * pysam.AlignmentFile                 -> stream the BAM
#   * xopen                               -> gzip / stdin-stdout aware text output
#
# It computes the core QC metrics that need only a genome-aligned BAM + a GTF
# (no optional BED/FASTA): the mapping-quality statistics, the exonic / intronic
# / intergenic / ambiguous / intragenic read classification, the rRNA rate, gene
# read counts, TPM, genes detected, 3'/5' bias and fragment-size statistics (the
# latter two are derived from the GTF exons + reads, so no separate BED is
# needed).  Per-gene/per-exon base coverage + CV and GC content (which need a
# FASTA) and the legacy counting rules are left out.
#
# Metric definitions follow the standard RNA-seq QC metrics (see the output
# documentation; the classification rule is the same used by popular RNA-seq
# QC tools: a read is exonic when its exons fully cover every CIGAR block of a
# single gene, ambiguous when exons are hit but no single gene covers all
# blocks, intronic when it hits a gene body but no exon, intergenic otherwise).
#
# Coordinates are 0-based half-open internally (the coralsnake convention),
# converted to/from GTF 1-based form at the boundary in :func:`_build_features`.

from __future__ import annotations

import re
import sqlite3
import struct
import tempfile
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from itertools import islice
from pathlib import Path

import numpy as np
import pysam
from ruranges.numpy import overlaps

from .genemodel import GeneModel, detect_gff
from .utils import get_logger, open_text

_GTF_ATTR_RE = re.compile(
    r'\b(gene_id|gene_name|exon_id|transcript_type|gene_type|biotype)\s+"([^"]+)"'
)

LOGGER = get_logger(__name__)

# ---------------------------------------------------------------------------
# BAM flag bits
# ---------------------------------------------------------------------------
SECONDARY = 0x100
SUPPLEMENTARY = 0x800
QCFAIL = 0x200
DUPLICATE = 0x400
PAIRED = 0x1
FIRST_IN_PAIR = 0x40
REVERSE = 0x10
UNMAPPED = 0x4
MATE_UNMAPPED = 0x8
MATE_REVERSE = 0x20
PROPER_PAIR = 0x2
SECOND_IN_PAIR = 0x80

# Genes treated as "globin" for the non-globin duplicate rate.
BLACKLISTED_GLOBINS = frozenset(
    {
        "HBA1",
        "HBA2",
        "HBB",
        "HBD",
        "HBG1",
        "HBG2",
        "HBE1",
        "HBM",
        "HBQ1",
        "HBZ",
        "HBBP1",
        "HBZP1",
    }
)


def _is_ribosomal(*texts) -> bool:
    """Heuristic for an annotated rRNA gene.

    The standard rule matches ``transcript_type`` against the regex ``rRNA``.  Real GTFs
    vary (``gene_type``/``biotype``/``gene_name``), so we accept any of those
    attributes containing ``rrna`` / ``ribosomal`` (case-insensitive).
    """
    for t in texts:
        if not t:
            continue
        tl = str(t).lower()
        if "rrna" in tl or "ribosomal" in tl:
            return True
    return False


def _block_label(chrom: str, strand: str, stranded: bool) -> str:
    """Group label for ruranges: chromosome (plus strand when ``stranded``)."""
    if stranded:
        return chrom + ("+" if strand == "+" else "-")
    return chrom


# ---------------------------------------------------------------------------
# Feature (GTF) extraction
# ---------------------------------------------------------------------------


def _build_features(gtf: str, stranded: bool):
    """Build exon- and gene-body interval arrays from a GTF via ``GeneModel``.

    Returns ``(arrays, gene_info)`` where ``arrays`` holds parallel arrays for
    the exon and gene intervals and ``gene_info`` maps ``gene_id -> (name, length,
    strand, seqname, ribosomal)`` (length = summed exon length, used for TPM).

    Intervals are 0-based half-open; ``label`` is the ruranges group label.
    """

    e_start, e_end, e_label, e_strand, e_gene, e_xid, e_ribo = (
        [],
        [],
        [],
        [],
        [],
        [],
        [],
    )
    gene_span: dict[str, tuple[int, int]] = {}  # gene row, 0-based half-open
    gene_ribo: dict[str, bool] = {}
    gene_len: dict[str, int] = defaultdict(int)
    gene_name: dict[str, str] = {}
    exon_bbox: dict[str, list[int]] = defaultdict(lambda: [None, None])
    gene_strand: dict[str, str] = {}
    gene_seqname: dict[str, str] = {}

    if not detect_gff(gtf):
        # Fast streaming GTF path: skip non-gene/exon rows before regex parsing.
        find_attrs = _GTF_ATTR_RE.findall
        with open_text(gtf, "rt") as fh:
            for line in fh:
                if not line or line[0] == "#":
                    continue
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) < 9:
                    continue
                feat = parts[2]
                if feat != "exon" and feat != "gene":
                    continue
                attrs = dict(find_attrs(parts[8]))
                gid = attrs.get("gene_id")
                if gid is None:
                    continue
                r_name = attrs.get("gene_name", gid)
                gene_name.setdefault(gid, r_name)
                ribo = _is_ribosomal(
                    attrs.get("transcript_type"),
                    attrs.get("gene_type"),
                    attrs.get("biotype"),
                    attrs.get("gene_name"),
                )
                if ribo:
                    gene_ribo[gid] = True
                strand = parts[6]
                seqname = parts[0]
                gene_strand.setdefault(gid, strand)
                gene_seqname.setdefault(gid, seqname)
                s0 = int(parts[3]) - 1
                e0 = int(parts[4])
                if feat == "gene":
                    gene_span[gid] = (s0, e0)
                else:
                    b = exon_bbox[gid]
                    b[0] = s0 if b[0] is None else min(b[0], s0)
                    b[1] = e0 if b[1] is None else max(b[1], e0)
                    gene_len[gid] += e0 - s0
                    e_start.append(s0)
                    e_end.append(e0)
                    e_strand.append(strand)
                    e_label.append(_block_label(seqname, strand, stranded))
                    e_gene.append(gid)
                    e_xid.append(attrs.get("exon_id") or f"{gid}_{len(e_xid)}")
                    e_ribo.append(ribo)
    else:
        for row in GeneModel.stream_rows(gtf):
            gid = row.attributes.get("gene_id")
            if gid is None:
                continue
            r_name = row.attributes.get("gene_name", gid)
            gene_name.setdefault(gid, r_name)
            ribo = _is_ribosomal(
                row.attributes.get("transcript_type"),
                row.attributes.get("gene_type"),
                row.attributes.get("biotype"),
                row.attributes.get("gene_name"),
            )
            if ribo:
                gene_ribo[gid] = True
            gene_strand.setdefault(gid, row.strand)
            gene_seqname.setdefault(gid, row.seqname)

            if row.feature == "gene":
                gene_span[gid] = (row.start - 1, row.end)
            elif row.feature == "exon":
                s0, e0 = row.span_0
                b = exon_bbox[gid]
                b[0] = s0 if b[0] is None else min(b[0], s0)
                b[1] = e0 if b[1] is None else max(b[1], e0)
                gene_len[gid] += e0 - s0
                e_start.append(s0)
                e_end.append(e0)
                e_strand.append(row.strand)
                e_label.append(_block_label(row.seqname, row.strand, stranded))
                e_gene.append(gid)
                e_xid.append(row.attributes.get("exon_id") or f"{gid}_{len(e_xid)}")
                e_ribo.append(ribo)

    # gene-body intervals: gene row if present, else the exon bounding box
    g_start, g_end, g_label, g_strand, g_gene, g_name, g_ribo = (
        [],
        [],
        [],
        [],
        [],
        [],
        [],
    )
    gene_info = {}
    for gid, (s0, e0) in exon_bbox.items():
        if s0 is None:
            continue
        if gid in gene_span:
            s0, e0 = gene_span[gid]
        g_start.append(s0)
        g_end.append(e0)
        strand = gene_strand.get(gid, ".")
        seqname = gene_seqname.get(gid, "")
        g_strand.append(strand)
        g_label.append(_block_label(seqname, strand, stranded))
        g_gene.append(gid)
        g_name.append(gene_name.get(gid, gid))
        g_ribo.append(gene_ribo.get(gid, False))
        gene_info[gid] = (
            g_name[-1],
            int(gene_len.get(gid, 0)),
            strand,
            seqname,
            gene_ribo.get(gid, False),
        )

    def asarr(x, dtype):
        return np.asarray(x, dtype=dtype) if len(x) else np.empty(0, dtype=dtype)

    # Compute transcript offsets once in strand order.
    gene_idx_lists = defaultdict(list)
    for i, gid in enumerate(e_gene):
        gene_idx_lists[gid].append(i)
    exon_tx = np.zeros(len(e_gene), dtype=np.int64)  # 5'->3' transcript offset
    for gid, idxs in gene_idx_lists.items():
        idxs = sorted(idxs, key=lambda i: (e_start[i], e_end[i]))
        if gene_strand.get(gid) == "-":
            running = 0
            for i in reversed(idxs):
                exon_tx[i] = running
                running += e_end[i] - e_start[i]
        else:
            running = 0
            for i in idxs:
                exon_tx[i] = running
                running += e_end[i] - e_start[i]

    arrays = {
        "exon": {
            "start": asarr(e_start, np.int64),
            "end": asarr(e_end, np.int64),
            "label": asarr(e_label, object),
            "strand": asarr(e_strand, object),
            "gene": np.asarray(e_gene, dtype=object),
            "exon_id": np.asarray(e_xid, dtype=object),
            "ribosomal": asarr(e_ribo, bool),
            "tx_offset": exon_tx,
        },
        "gene": {
            "start": asarr(g_start, np.int64),
            "end": asarr(g_end, np.int64),
            "label": asarr(g_label, object),
            "strand": asarr(g_strand, object),
            "gene": np.asarray(g_gene, dtype=object),
            "ribosomal": asarr(g_ribo, bool),
        },
    }
    return arrays, gene_info


def _cigar_blocks(read: pysam.AlignedSegment):
    """Reference-aligned intervals (0-based half-open) from the CIGAR.

    M/=/X advance the reference and emit a block; N/D advance the reference;
    H/P/S/I consume no reference.
    """
    cig = read.cigartuples
    if not cig:
        return []
    pos = read.reference_start
    out = []
    for op, length in cig:
        if op in (0, 7, 8):  # MATCH, EQUAL, DIFF
            out.append((pos, pos + length))
            pos += length
        elif op in (3, 2):  # N, D
            pos += length
    return out


def _rate(num, den):
    if den in (0, None):
        return float("nan")
    return num / den


def _stats(values):
    """(mean, median, std, MAD, 25th, 75th) over a list of numbers.

    std is the population std (divides by n); MAD is scaled by 1.4826.
    """
    if not values:
        return (
            float("nan"),
            float("nan"),
            float("nan"),
            float("nan"),
            float("nan"),
            float("nan"),
        )
    a = np.asarray(values, dtype=float)
    avg = float(a.mean())
    med = float(np.median(a))
    std = float(a.std(ddof=0))
    mad = float(np.median(np.abs(a - med))) * 1.4826
    p25 = float(np.percentile(a, 25))
    p75 = float(np.percentile(a, 75))
    return avg, med, std, mad, p25, p75


_BATCH = 32768


def _fragment_candidates(
    n_reads,
    b_read,
    fc_blk,
    fc_ex,
    ex_f,
    rec_paired,
    rec_hq,
    rec_qname,
    rec_tlen,
    per_read_total,
    limit,
):
    """Fragment sizes (insert sizes) of high-quality read pairs whose two mates
    align fully within a single common exon.

    Some tools use a ``--bed`` of non-overlapping exons here; coralsnake uses the
    GTF exons serve the same purpose.  Return candidates for cross-batch pairing.
    """
    if not n_reads or not len(fc_blk) or limit <= 0:
        return []
    # Multiple transcript records can describe the same exon and block.
    reads = b_read[fc_blk]
    keep = rec_hq[reads] & rec_paired[reads]
    if not keep.any():
        return []
    blocks = fc_blk[keep]
    exon = ex_f["exon_id"][fc_ex[keep]]
    order = np.argsort(blocks, kind="stable")
    blocks, exon = blocks[order], exon[order]
    reads = b_read[blocks]
    first = np.r_[True, np.diff(blocks) != 0]
    covered = np.bincount(reads[first], minlength=n_reads) == per_read_total
    # Blocks are numbered in read order. Any exon change disqualifies that read.
    changes = (reads[1:] == reads[:-1]) & (exon[1:] != exon[:-1])
    covered[reads[1:][changes]] = False
    idx = np.flatnonzero(np.r_[True, np.diff(reads) != 0])
    idx = idx[covered[reads[idx]]]
    ids = reads[idx]
    if not len(ids):
        return []
    return zip(rec_qname[ids].tolist(), exon[idx].tolist(), rec_tlen[ids].tolist())


def _accumulate_windows(
    b_start,
    b_end,
    b_read,
    fc_ex,
    fc_blk,
    ex_f,
    rec_hq,
    do_exon,
    windows,
    lengths,
    codes,
    offset,
    window,
):
    """Accumulate coverage differences only inside the two bias windows."""
    if not len(fc_blk):
        return
    reads = b_read[fc_blk]
    keep = rec_hq[reads] & do_exon[reads]
    ex_idx = fc_ex[keep]
    fc_blk = fc_blk[keep]
    ids = codes[ex_idx]
    size = lengths[ids]
    pos = ex_f["tx_offset"][ex_idx] + np.where(
        ex_f["strand"][ex_idx] == "+",
        b_start[fc_blk] - ex_f["start"][ex_idx],
        ex_f["end"][ex_idx] - b_end[fc_blk],
    )
    blen = b_end[fc_blk] - b_start[fc_blk]

    for side, start in enumerate((offset, size - offset - window)):
        left = np.maximum(pos - start, 0)
        right = np.minimum(pos + blen - start, window)
        idx = np.flatnonzero((left < right) & (size >= window + offset))
        idx = idx[np.argsort(ids[idx])]
        genes, starts = np.unique(ids[idx], return_index=True)
        for gene, lo, hi in zip(genes, starts, [*starts[1:], len(idx)]):
            hits = idx[lo:hi]
            diff = windows[gene][side]
            np.add.at(diff, left[hits], 1)
            np.add.at(diff, right[hits], -1)


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------


def _bam_ranges(bam, threads):
    """Choose record boundaries from the linear BAI index, by compressed size."""
    path = Path(bam)
    if threads < 2 or path.suffix.lower() != ".bam" or not path.is_file():
        return []
    index = next(
        (p for p in (Path(str(bam) + ".bai"), path.with_suffix(".bai")) if p.is_file()), None
    )
    if index is None or index.stat().st_mtime_ns + 2_000_000_000 < path.stat().st_mtime_ns:
        return []
    offsets = set()
    with index.open("rb") as raw:
        if raw.read(4) != b"BAI\x01":
            return []

        def count():
            return struct.unpack("<I", raw.read(4))[0]

        for _ in range(count()):
            for _ in range(count()):
                raw.seek(4, 1)
                raw.seek(16 * count(), 1)
            for (v,) in struct.iter_unpack("<Q", raw.read(8 * count())):
                if v:
                    offsets.add(v)
    with pysam.AlignmentFile(bam, "rb") as inp:
        first = inp.tell()
    end = path.stat().st_size << 16
    if not offsets or min(offsets) < first or max(offsets) >= end:
        return []
    points = sorted(offsets)
    from bisect import bisect_left

    cuts = [first]
    for i in range(1, threads):
        j = bisect_left(points, first + (end - first) * i // threads)
        if j < len(points) and points[j] > cuts[-1]:
            cuts.append(points[j])
    return list(zip(cuts, cuts[1:] + [None])) if len(cuts) > 1 else []


def _bounded_reads(handle, stop):
    if stop is None:
        yield from handle
        return
    while handle.tell() < stop:
        yield next(handle)
    if handle.tell() != stop:
        raise ValueError("BAM index does not point to a record boundary")


def _partial(options):
    return run_rnaseqc(**options)


def _merge_fragments(paths, limit):
    # The two mates can fall in different ranges. Group only after combining
    # candidates, keeping the original BAM order for resolving ties.
    db = sqlite3.connect("")
    try:
        queries = []
        for i, path in enumerate(paths):
            db.execute(f"ATTACH DATABASE ? AS part{i}", (str(path),))
            queries.append(f"SELECT name,exon,size FROM part{i}.candidates")
        union = " UNION ALL ".join(queries)
        return [
            r[0]
            for r in db.execute(
                f"SELECT size FROM ({union}) GROUP BY name,exon HAVING count(*)=2 ORDER BY size LIMIT ?",
                (limit,),
            )
        ]
    finally:
        db.close()


def run_rnaseqc(
    bam: str,
    gtf: str,
    outdir: str,
    sample: str | None = None,
    unpaired: bool = False,
    mapping_quality: int = 255,
    base_mismatch: int = 6,
    detection_threshold: int = 5,
    stranded: str | None = None,
    write_counts: bool = True,
    bias_offset: int = 150,
    bias_window: int = 100,
    bias_gene_length: int = 600,
    fragment_samples: int = 1_000_000,
    threads: int = 1,
    _part=None,
):
    """Run the core RNA-seq QC metrics on a genome-aligned BAM + GTF.

    Parameters
    ----------
    bam : input (coordinate-sorted) SAM/BAM/CRAM.
    gtf : gene annotation (GTF/GFF); contig names must match the BAM.
    outdir : directory to write ``{sample}.metrics.tsv`` (and, when
        ``write_counts``, ``{sample}.gene_reads.tsv`` / ``.gene_tpm.tsv`` /
        ``.exon_reads.tsv``).
    sample : sample name; default: the BAM filename (without extension).
    unpaired : allow single-end libraries (do not require proper pairs).
    mapping_quality : minimum mapq for a read to be "high quality".
    base_mismatch : max NM mismatches for a read to be "high quality".
    detection_threshold : gene reads (unique) required for "gene detected".
    stranded : optional ``"RF"/"FR"/"rf"/"fr"``; restricts features to the
        read's strand (strand-specific libraries).
    write_counts : also emit the gene/exon count tables.
    bias_offset : 3' bias offset into the gene (bp) from each end.
    bias_window : 3' bias window size (bp) at each end.
    bias_gene_length : minimum exon-total gene length (bp) for 3' bias.
    threads : maximum BAM scan workers (up to eight, requires BAI).
    fragment_samples : max number of fragment-size samples to collect (from
        pairs aligning to the same exon).

    Returns
    -------
    dict of ``{metric_name: value}`` (also written to ``metrics.tsv``).
    """
    if threads < 1:
        raise ValueError("threads must be positive")
    ranges = _bam_ranges(bam, min(threads, 8)) if _part is None else []
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    if sample is None:
        sample = Path(bam).name
        for suf in (".bam", ".sam", ".cram"):
            if sample.lower().endswith(suf):
                sample = sample[: -len(suf)]
                break

    strand_mode = None
    if stranded:
        strand_mode = str(stranded).lower()
        if strand_mode not in ("rf", "fr"):
            raise ValueError("--stranded must be in {'RF','FR','rf','fr'}")
    use_strand = strand_mode is not None

    arrays, gene_info = _build_features(gtf, stranded=use_strand)
    ex_f, g_f = arrays["exon"], arrays["gene"]

    mode = "rb" if bam.lower().endswith((".bam", ".cram")) else "r"
    bam_handle = pysam.AlignmentFile(bam, mode)

    # BAM contigs must overlap the annotation.
    bam_refs = set(bam_handle.references)
    gtf_labels = set(ex_f["label"]) | set(g_f["label"])
    if use_strand:
        gtf_refs = {lab[:-1] for lab in gtf_labels}
    else:
        gtf_refs = set(gtf_labels)
    if not (bam_refs & gtf_refs):
        bam_handle.close()
        raise ValueError("BAM shares no contigs with the GTF annotation.")

    # ---- mapping-level counters -------------------------------------------
    c = {
        n: 0
        for n in (
            "total",
            "secondary",
            "supplementary",
            "qcfail",
            "low_mapq",
            "unique_pass",
            "unpaired_reads",
            "mapped",
            "mapped_dup",
            "mapped_unique",
            "end1_mapped",
            "end2_mapped",
            "end1_mism",
            "end2_mism",
            "end1_bases",
            "end2_bases",
            "mismatched_bases",
            "total_bases",
            "total_pairs",
            "dup_pairs",
            "unique_frags",
            "high_q",
            "low_q",
            "reads_used",
            "alignment_blocks",
        )
    }

    gene_count: dict[str, int] = defaultdict(int)
    unique_gene_count: dict[str, int] = defaultdict(int)
    exon_count: dict[str, float] = defaultdict(float)

    genes, codes = np.unique(ex_f["gene"], return_inverse=True)
    codes = codes.ravel()
    lengths = np.array([gene_info.get(g, (None, 0))[1] for g in genes], dtype=np.int64)
    windows = defaultdict(lambda: np.zeros((2, bias_window + 1), dtype=np.int64))
    totals_by_read = defaultdict(int)
    read_length = 0
    globin = np.array([gene_info.get(g, (g,))[0] in BLACKLISTED_GLOBINS for g in genes])
    groups = {label: i for i, label in enumerate(gtf_labels)}
    missing_group = len(groups)
    for features in (ex_f, g_f):
        features["group"] = np.array(
            [groups[x] for x in features["label"]], dtype=np.uint32
        )

    # Pre-map BAM reference_id (int) -> ruranges group id (int) to avoid
    # per-read reference_name string allocations and dict lookups.
    ref_names = bam_handle.references
    if use_strand:
        tid_group_plus = [
            groups.get(r + "+", missing_group) if r in gtf_refs else -1
            for r in ref_names
        ]
        tid_group_minus = [
            groups.get(r + "-", missing_group) if r in gtf_refs else -1
            for r in ref_names
        ]
        tid_group = None
    else:
        tid_group = [
            groups.get(r, missing_group) if r in gtf_refs else -1 for r in ref_names
        ]
        tid_group_plus = tid_group_minus = None
    is_rf = strand_mode == "rf"

    def consume_batch(records):
        nonlocal read_length
        # per-read records for the deferred annotation classification
        rec_aligned: list[int] = []  # aligned bases (M/=,X)
        rec_hq: list[bool] = []
        rec_dup: list[bool] = []
        rec_first: list[bool] = []
        rec_reverse: list[bool] = []
        rec_paired: list[bool] = []
        rec_qname: list[str] = []  # for fragment-size pairing
        rec_tlen: list[int] = []  # abs(insert size / TLEN)
        b_start: list[int] = []
        b_end: list[int] = []
        b_read: list[int] = []
        b_group: list[int] = []

        # Local counter bindings eliminate ~15 dict lookups per read.
        c_total = c_secondary = c_supplementary = c_qcfail = c_low_mapq = 0
        c_unique_pass = c_unpaired_reads = c_mapped = c_mapped_dup = c_mapped_unique = 0
        c_end1_mapped = c_end2_mapped = c_end1_mism = c_end2_mism = 0
        c_end1_bases = c_end2_bases = c_mismatched_bases = c_total_bases = 0
        c_total_pairs = c_dup_pairs = c_unique_frags = 0
        c_high_q = c_low_q = c_reads_used = c_alignment_blocks = 0
        local_read_len = read_length

        rec_aligned_app = rec_aligned.append
        rec_hq_app = rec_hq.append
        rec_dup_app = rec_dup.append
        rec_first_app = rec_first.append
        rec_reverse_app = rec_reverse.append
        rec_paired_app = rec_paired.append
        rec_qname_app = rec_qname.append
        rec_tlen_app = rec_tlen.append
        b_start_app = b_start.append
        b_end_app = b_end.append
        b_read_app = b_read.append
        b_group_app = b_group.append

        _SKIP = SECONDARY | QCFAIL | SUPPLEMENTARY
        _mq_min = mapping_quality
        _bm_max = base_mismatch
        _unpaired = unpaired
        _use_strand = use_strand
        _is_rf = is_rf
        _tid_group = tid_group
        _tid_p = tid_group_plus
        _tid_m = tid_group_minus
        _n_refs = len(ref_names)

        for read in islice(records, _BATCH):
            flag = read.flag
            c_total += 1

            if flag & SECONDARY:
                c_secondary += 1
            if flag & SUPPLEMENTARY:
                c_supplementary += 1
            elif flag & QCFAIL:
                c_qcfail += 1
            elif read.mapping_quality < _mq_min:
                c_low_mapq += 1

            if flag & _SKIP:
                continue  # not in "Unique Mapping, Vendor QC Passed Reads"

            c_unique_pass += 1
            is_paired = bool(flag & PAIRED)
            if not is_paired:
                c_unpaired_reads += 1
            if flag & UNMAPPED:
                continue

            c_mapped += 1
            is_dup = bool(flag & DUPLICATE)
            if is_dup:
                c_mapped_dup += 1
            else:
                c_mapped_unique += 1

            cig = read.cigartuples
            pos = read.reference_start
            # Fast path for single-op contiguous alignments (85-99% of reads).
            if cig and len(cig) == 1:
                op0, len0 = cig[0]
                if op0 == 0 or op0 == 7 or op0 == 8:
                    aligned = len0
                    n_blk = 1
                    single_end = pos + len0
                else:
                    aligned = 0
                    n_blk = 0
                    single_end = -1
            elif cig:
                aligned = 0
                n_blk = 0
                single_end = -1
                for op, length in cig:
                    if op == 0 or op == 7 or op == 8:
                        aligned += length
                        n_blk += 1
            else:
                aligned = 0
                n_blk = 0
                single_end = -1

            if aligned > local_read_len:
                local_read_len = aligned
            try:
                nm = read.get_tag("NM")
            except KeyError:
                nm = 0

            if is_paired and not (flag & MATE_UNMAPPED):
                if flag & FIRST_IN_PAIR:
                    c_total_pairs += 1
                    c_end1_mapped += 1
                    c_end1_mism += nm
                    c_end1_bases += aligned
                    if is_dup:
                        c_dup_pairs += 1
                    else:
                        c_unique_frags += 1
                else:
                    c_end2_mapped += 1
                    c_end2_mism += nm
                    c_end2_bases += aligned
            c_total_bases += aligned
            c_mismatched_bases += nm

            high_q = (
                nm <= _bm_max
                and (_unpaired or bool(flag & PROPER_PAIR))
                and read.mapping_quality >= _mq_min
            )
            if high_q:
                c_high_q += 1
            else:
                c_low_q += 1
            c_reads_used += 1
            c_alignment_blocks += n_blk

            if not n_blk:
                continue
            tid = read.reference_id
            if tid < 0 or tid >= _n_refs:
                continue
            if _use_strand:
                is_second = is_paired and not bool(flag & FIRST_IN_PAIR)
                is_rev = bool(flag & REVERSE)
                tx_minus = (not is_rev if _is_rf else is_rev) ^ is_second
                grp = _tid_m[tid] if tx_minus else _tid_p[tid]
            else:
                grp = _tid_group[tid]
            if grp < 0:
                continue

            ridx = len(rec_aligned)
            rec_aligned_app(aligned)
            rec_hq_app(high_q)
            rec_dup_app(is_dup)
            rec_first_app(bool(flag & FIRST_IN_PAIR) or _unpaired)
            rec_reverse_app(bool(flag & REVERSE))
            rec_paired_app(is_paired)
            rec_qname_app(read.query_name if high_q and is_paired else "")
            rec_tlen_app(abs(read.template_length) if is_paired else 0)

            if single_end >= 0:
                b_read_app(ridx)
                b_group_app(grp)
                b_start_app(pos)
                b_end_app(single_end)
            else:
                p = pos
                for op, length in cig:
                    if op == 0 or op == 7 or op == 8:
                        b_read_app(ridx)
                        b_group_app(grp)
                        b_start_app(p)
                        p += length
                        b_end_app(p)
                    elif op == 3 or op == 2:
                        p += length

        read_length = local_read_len
        c["total"] += c_total
        c["secondary"] += c_secondary
        c["supplementary"] += c_supplementary
        c["qcfail"] += c_qcfail
        c["low_mapq"] += c_low_mapq
        c["unique_pass"] += c_unique_pass
        c["unpaired_reads"] += c_unpaired_reads
        c["mapped"] += c_mapped
        c["mapped_dup"] += c_mapped_dup
        c["mapped_unique"] += c_mapped_unique
        c["end1_mapped"] += c_end1_mapped
        c["end2_mapped"] += c_end2_mapped
        c["end1_mism"] += c_end1_mism
        c["end2_mism"] += c_end2_mism
        c["end1_bases"] += c_end1_bases
        c["end2_bases"] += c_end2_bases
        c["mismatched_bases"] += c_mismatched_bases
        c["total_bases"] += c_total_bases
        c["total_pairs"] += c_total_pairs
        c["dup_pairs"] += c_dup_pairs
        c["unique_frags"] += c_unique_frags
        c["high_q"] += c_high_q
        c["low_q"] += c_low_q
        c["reads_used"] += c_reads_used
        c["alignment_blocks"] += c_alignment_blocks

        n_reads = len(rec_aligned)
        if len(b_start):
            b_start = np.asarray(b_start, dtype=np.int64)
            b_end = np.asarray(b_end, dtype=np.int64)
            b_read = np.asarray(b_read, dtype=np.int64)
            b_label = np.asarray(b_group, dtype=np.uint32)
            b_len = b_end - b_start

        rec_hq = np.asarray(rec_hq, dtype=bool)
        rec_dup = np.asarray(rec_dup, dtype=bool)
        rec_first = np.asarray(rec_first, dtype=bool)
        rec_reverse = np.asarray(rec_reverse, dtype=bool)
        rec_paired = np.asarray(rec_paired, dtype=bool)
        rec_aligned = np.asarray(rec_aligned, dtype=np.int64)
        rec_qname = np.asarray(rec_qname, dtype=object)
        rec_tlen = np.asarray(rec_tlen, dtype=np.int64)

        # ---- annotation classification (vectorized) ---------------------------
        exonic_any = np.zeros(n_reads, dtype=bool)  # any exon overlap
        intragenic = np.zeros(n_reads, dtype=bool)  # any gene-body overlap
        plus = np.zeros(n_reads, dtype=bool)
        minus = np.zeros(n_reads, dtype=bool)
        ribosomal = np.zeros(n_reads, dtype=bool)

        do_exon = np.zeros(n_reads, dtype=bool)
        non_globin = non_globin_dup = 0

        # fully-covered (exon, block) pairs, lifted to function scope so the 3'
        # bias and fragment-size metrics can reuse them after classification
        fc_ex = np.empty(0, dtype=np.int64)
        fc_blk = np.empty(0, dtype=np.int64)

        per_read_total = np.bincount(b_read, minlength=n_reads)

        if n_reads and len(b_start):

            def _overlap(feats):
                eg, bg = feats["group"], b_label
                if not len(eg):
                    return np.empty(0, np.int64), np.empty(0, np.int64)
                return overlaps(
                    starts=feats["start"],
                    ends=feats["end"],
                    starts2=b_start,
                    ends2=b_end,
                    groups=eg,
                    groups2=bg,
                )

            # exon overlaps
            if len(ex_f["start"]):
                ex_idx, blk = _overlap(ex_f)
                if len(ex_idx):
                    hit = b_read[blk]
                    exonic_any[hit] = True
                    # Avoid NumPy in-place `|=` on duplicate indices (last write wins).
                    plus[hit[ex_f["strand"][ex_idx] == "+"]] = True
                    minus[hit[ex_f["strand"][ex_idx] == "-"]] = True
                    ribosomal[hit[ex_f["ribosomal"][ex_idx]]] = True

                    # a block is fully exonic when an exon covers it entirely
                    fc = (ex_f["start"][ex_idx] <= b_start[blk]) & (
                        ex_f["end"][ex_idx] >= b_end[blk]
                    )
                    if fc.any():
                        fc_ex = ex_idx[fc]
                        fc_blk = blk[fc]
                        fc_read = b_read[fc_blk]
                        # Count distinct blocks per (read, gene) without materializing
                        # string joins over every transcript copy of a shared exon.

                        ng = len(genes)
                        keys = np.unique(fc_blk.astype(np.int64) * ng + codes[fc_ex])
                        block, gene = np.divmod(keys, ng)
                        pairs, counts = np.unique(
                            b_read[block] * ng + gene, return_counts=True
                        )
                        rid, gid = np.divmod(pairs, ng)
                        complete = counts == per_read_total[rid]
                        do_exon[rid[complete]] = True
                        keep = complete & rec_hq[rid]
                        rid, gid = rid[keep], gid[keep]
                        for selected, result in (
                            (gid, gene_count),
                            (gid[~rec_dup[rid]], unique_gene_count),
                        ):
                            totals = np.bincount(selected)
                            for i in np.flatnonzero(totals):
                                result[genes[i]] += int(totals[i])

                        nong = do_exon & rec_hq
                        nong[rid[globin[gid]]] = False
                        non_globin = int(nong.sum())
                        non_globin_dup = int((nong & rec_dup).sum())

                        keep = (do_exon & rec_hq)[fc_read]
                        weights = b_len[fc_blk[keep]] / rec_aligned[fc_read[keep]]
                        totals = np.bincount(
                            fc_ex[keep].astype(np.int64), weights=weights
                        )
                        for i in np.flatnonzero(totals):
                            exon_count[ex_f["exon_id"][i]] += totals[i]
                        del (
                            keys,
                            block,
                            gene,
                            pairs,
                            counts,
                            rid,
                            gid,
                            fc_read,
                            weights,
                            totals,
                        )
                    del ex_idx, blk, hit, fc

            # gene-body overlaps (intragenic) + rRNA
            if len(g_f["start"]):
                gi, blk2 = _overlap(g_f)
                if len(gi):
                    hit2 = b_read[blk2]
                    intragenic[hit2] = True
                    plus[hit2[g_f["strand"][gi] == "+"]] = True
                    minus[hit2[g_f["strand"][gi] == "-"]] = True
                    ribosomal[hit2[g_f["ribosomal"][gi]]] = True

        # ---- classification counts -------------------------------------------
        exonic_ct = int(do_exon.sum())
        intronic_ct = int((~exonic_any & intragenic).sum())
        intergenic_ct = int((~exonic_any & ~intragenic).sum())
        ambiguous_ct = int((exonic_any & ~do_exon).sum())
        intragenic_ct = exonic_ct + intronic_ct

        end1_sense = end1_antisense = end2_sense = end2_antisense = 0
        if n_reads:
            sense_ok = plus ^ minus
            sense = rec_reverse == minus
            end1_sense = int((sense_ok & rec_first & sense).sum())
            end1_antisense = int((sense_ok & rec_first & ~sense).sum())
            end2_sense = int((sense_ok & ~rec_first & sense).sum())
            end2_antisense = int((sense_ok & ~rec_first & ~sense).sum())

        # ---- fragment sizes & 3' bias (from GTF exons + reads) ----------------
        if need_frags:
            cands = _fragment_candidates(
                n_reads,
                b_read,
                fc_blk,
                fc_ex,
                ex_f,
                rec_paired,
                rec_hq,
                rec_qname,
                rec_tlen,
                per_read_total,
                fragment_samples,
            )
            if spill_db[0] is not None:
                spill_db[0].executemany("INSERT INTO candidates VALUES (?,?,?)", cands)
            else:
                for qname, exon_id, sz in cands:
                    key = (qname, exon_id)
                    state = pending_frags.get(key)
                    if state is None:
                        pending_frags[key] = sz
                    elif state >= 0:
                        # Seen exactly twice so far -> tentatively paired
                        matched_frags[key] = sz
                        pending_frags[key] = -1
                    else:
                        # Seen >=3 times -> disqualify (matches HAVING count(*)=2)
                        matched_frags.pop(key, None)
                if len(pending_frags) > 65536 or len(matched_frags) > 262144:
                    # Spill to temporary on-disk SQLite to keep RSS bounded
                    db_conn = sqlite3.connect("")
                    db_conn.execute("PRAGMA synchronous=OFF")
                    db_conn.execute("PRAGMA journal_mode=OFF")
                    db_conn.execute(
                        "CREATE TABLE candidates(name TEXT, exon TEXT, size INTEGER)"
                    )
                    rows_to_spill = []
                    for (qn, ex), st in pending_frags.items():
                        if st >= 0:
                            rows_to_spill.append((qn, ex, st))
                        else:
                            msz = matched_frags.get((qn, ex))
                            if msz is not None:
                                rows_to_spill.append((qn, ex, msz))
                                rows_to_spill.append((qn, ex, msz))
                            else:
                                # Already seen >=3 times -> write 3 sentinels so count(*)!=2
                                rows_to_spill.append((qn, ex, 0))
                                rows_to_spill.append((qn, ex, 0))
                                rows_to_spill.append((qn, ex, 0))
                    db_conn.executemany(
                        "INSERT INTO candidates VALUES (?,?,?)", rows_to_spill
                    )
                    pending_frags.clear()
                    matched_frags.clear()
                    spill_db[0] = db_conn
        totals_by_read["non_globin_dup"] += non_globin_dup
        totals_by_read["non_globin"] += non_globin
        totals_by_read["exonic_ct"] += exonic_ct
        totals_by_read["intronic_ct"] += intronic_ct
        totals_by_read["intergenic_ct"] += intergenic_ct
        totals_by_read["ambiguous_ct"] += ambiguous_ct
        totals_by_read["intragenic_ct"] += intragenic_ct
        totals_by_read["end1_sense"] += end1_sense
        totals_by_read["end2_sense"] += end2_sense
        totals_by_read["end1_antisense"] += end1_antisense
        totals_by_read["end2_antisense"] += end2_antisense
        totals_by_read["hq_exonic"] += int((do_exon & rec_hq).sum()) if n_reads else 0
        totals_by_read["hq_intronic"] += (
            int((~exonic_any & intragenic & rec_hq).sum()) if n_reads else 0
        )
        totals_by_read["hq_intergenic"] += (
            int((~exonic_any & ~intragenic & rec_hq).sum()) if n_reads else 0
        )
        totals_by_read["hq_intragenic"] += (
            int(((do_exon | (~exonic_any & intragenic)) & rec_hq).sum())
            if n_reads
            else 0
        )
        totals_by_read["hq_ambiguous"] += (
            int((exonic_any & ~do_exon & rec_hq).sum()) if n_reads else 0
        )
        totals_by_read["rrna"] += int(ribosomal.sum())

        _accumulate_windows(
            b_start,
            b_end,
            b_read,
            fc_ex,
            fc_blk,
            ex_f,
            rec_hq,
            do_exon,
            windows,
            lengths,
            codes,
            bias_offset,
            bias_window,
        )

    # Fast in-memory mate pairing for local pairs; spills transparently to
    # temporary on-disk SQLite only when pending/matched sets exceed bounds.
    need_frags = (not unpaired) and fragment_samples > 0
    pending_frags: dict[tuple[str, str], int] = {}
    matched_frags: dict[tuple[str, str], int] = {}
    spill_db: list[sqlite3.Connection | None] = [None]
    try:
        if ranges:
            bam_handle.close()
            with tempfile.TemporaryDirectory(prefix="coralsnake-qc-") as tmp:
                parts = [
                    (start, stop, str(Path(tmp) / f"{i}.db"))
                    for i, (start, stop) in enumerate(ranges)
                ]
                options = [
                    dict(
                        bam=bam,
                        gtf=gtf,
                        outdir=outdir,
                        unpaired=unpaired,
                        mapping_quality=mapping_quality,
                        base_mismatch=base_mismatch,
                        stranded=stranded,
                        bias_offset=bias_offset,
                        bias_window=bias_window,
                        fragment_samples=fragment_samples,
                        _part=part,
                    )
                    for part in parts
                ]
                with ProcessPoolExecutor(max_workers=len(parts)) as pool:
                    for length, partial in pool.map(_partial, options):
                        read_length = max(length, read_length)
                        for dest, values in zip(
                            (
                                c,
                                totals_by_read,
                                gene_count,
                                unique_gene_count,
                                exon_count,
                                windows,
                            ),
                            partial,
                            strict=True,
                        ):
                            for key, value in values.items():
                                dest[key] += value
                frag_sizes = (
                    _merge_fragments([p[2] for p in parts], fragment_samples)
                    if need_frags
                    else []
                )
        else:
            with bam_handle:
                records = bam_handle
                if _part is not None:
                    start, stop, db_path = _part
                    bam_handle.seek(start)
                    records = _bounded_reads(bam_handle, stop)
                    if need_frags:
                        db = spill_db[0] = sqlite3.connect(db_path)
                        db.execute("PRAGMA synchronous=OFF")
                        db.execute("PRAGMA journal_mode=OFF")
                        db.execute(
                            "CREATE TABLE candidates(name TEXT, exon TEXT, size INTEGER)"
                        )
                while True:
                    before = c["total"]
                    consume_batch(records)
                    if c["total"] - before < _BATCH:
                        break
            if _part is not None:
                if spill_db[0] is not None:
                    spill_db[0].commit()
                return read_length, (
                    c,
                    dict(totals_by_read),
                    dict(gene_count),
                    dict(unique_gene_count),
                    dict(exon_count),
                    dict(windows),
                )
            if not need_frags:
                frag_sizes = []
            elif spill_db[0] is not None:
                frag_sizes = [
                    row[0]
                    for row in spill_db[0].execute(
                        "SELECT size, MIN(rowid) FROM candidates GROUP BY name, exon "
                        "HAVING count(*)=2 ORDER BY size LIMIT ?",
                        (max(0, fragment_samples),),
                    )
                ]
            else:
                frag_sizes = sorted(matched_frags.values())[: max(0, fragment_samples)]
    finally:
        if spill_db[0] is not None:
            spill_db[0].close()
    biases = []
    for i, diff in windows.items():
        if (
            lengths[i] < bias_gene_length
            or unique_gene_count[genes[i]] < detection_threshold
        ):
            continue
        cov5, cov3 = np.median(diff[:, :-1].cumsum(axis=1), axis=1)
        if cov5 + cov3 > 0:
            biases.append(float(cov3 / (cov5 + cov3)))
    unique_pass = c["unique_pass"]
    mapped = c["mapped"]

    metrics = {}
    metrics["Sample"] = sample
    metrics["Mapping Rate"] = _rate(c["mapped"], unique_pass)
    metrics["Unique Rate of Mapped"] = _rate(c["mapped_unique"], mapped)
    metrics["Duplicate Rate of Mapped"] = _rate(c["mapped_dup"], mapped)
    metrics["Duplicate Rate of Mapped, excluding Globins"] = _rate(
        totals_by_read["non_globin_dup"], totals_by_read["non_globin"]
    )
    metrics["Base Mismatch"] = _rate(c["mismatched_bases"], c["total_bases"])
    metrics["End 1 Mapping Rate"] = 2.0 * _rate(c["end1_mapped"], unique_pass)
    metrics["End 2 Mapping Rate"] = 2.0 * _rate(c["end2_mapped"], unique_pass)
    metrics["End 1 Mismatch Rate"] = _rate(c["end1_mism"], c["end1_bases"])
    metrics["End 2 Mismatch Rate"] = _rate(c["end2_mism"], c["end2_bases"])
    metrics["Expression Profiling Efficiency"] = _rate(
        totals_by_read["exonic_ct"], unique_pass
    )
    metrics["High Quality Rate"] = _rate(c["high_q"], mapped)
    metrics["Exonic Rate"] = _rate(totals_by_read["exonic_ct"], mapped)
    metrics["Intronic Rate"] = _rate(totals_by_read["intronic_ct"], mapped)
    metrics["Intergenic Rate"] = _rate(totals_by_read["intergenic_ct"], mapped)
    metrics["Intragenic Rate"] = _rate(totals_by_read["intragenic_ct"], mapped)
    metrics["Ambiguous Alignment Rate"] = _rate(totals_by_read["ambiguous_ct"], mapped)
    metrics["High Quality Exonic Rate"] = _rate(
        totals_by_read["hq_exonic"], c["high_q"]
    )
    metrics["High Quality Intronic Rate"] = _rate(
        totals_by_read["hq_intronic"], c["high_q"]
    )
    metrics["High Quality Intergenic Rate"] = _rate(
        totals_by_read["hq_intergenic"], c["high_q"]
    )
    metrics["High Quality Intragenic Rate"] = _rate(
        totals_by_read["hq_intragenic"],
        c["high_q"],
    )
    metrics["High Quality Ambiguous Alignment Rate"] = _rate(
        totals_by_read["hq_ambiguous"], c["high_q"]
    )
    metrics["Discard Rate"] = _rate(c["mapped"] - c["reads_used"], mapped)
    metrics["rRNA Rate"] = _rate(totals_by_read["rrna"], mapped)
    metrics["End 1 Sense Rate"] = _rate(
        totals_by_read["end1_sense"],
        totals_by_read["end1_sense"] + totals_by_read["end1_antisense"],
    )
    metrics["End 2 Sense Rate"] = _rate(
        totals_by_read["end2_sense"],
        totals_by_read["end2_sense"] + totals_by_read["end2_antisense"],
    )
    metrics["Avg. Splits per Read"] = (
        _rate(c["alignment_blocks"], mapped) - 1.0 if mapped else float("nan")
    )

    metrics["Read Length"] = read_length
    detected = sum(
        1 for g, cnt in unique_gene_count.items() if cnt >= detection_threshold
    )
    metrics["Genes Detected"] = detected
    metrics["Estimated Library Complexity"] = _estimate_library_complexity(
        c["unique_frags"], c["dup_pairs"]
    )

    # 3' bias (from the GTF exons + reads, no BED needed)
    if biases:
        b_avg, b_med, b_std, b_mad, b25, b75 = _stats(biases)
        metrics["Genes used in 3' bias"] = len(biases)
        metrics["Mean 3' bias"] = b_avg
        metrics["Median 3' bias"] = b_med
        metrics["3' bias Std"] = b_std
        metrics["3' bias MAD"] = b_mad
        metrics["3' Bias, 25th Percentile"] = b25
        metrics["3' Bias, 75th Percentile"] = b75

    # fragment-size statistics (both mates align to the same GTF exon)
    if frag_sizes:
        f_avg, f_med, f_std, f_mad, _, _ = _stats(frag_sizes)
        metrics["Average Fragment Length"] = f_avg
        metrics["Fragment Length Median"] = f_med
        metrics["Fragment Length Std"] = f_std
        metrics["Fragment Length MAD"] = f_mad
        _write_fragments(outdir, sample, frag_sizes)

    metrics["Total Reads (Raw)"] = c["total"]
    metrics["Unique Mapping, Vendor QC Passed Reads (Raw)"] = unique_pass
    metrics["Mapped Reads (Raw)"] = mapped
    metrics["Mapped Unique Reads (Raw)"] = c["mapped_unique"]
    metrics["Mapped Duplicate Reads (Raw)"] = c["mapped_dup"]
    metrics["High Quality Reads (Raw)"] = c["high_q"]
    metrics["Exonic Reads (Raw)"] = totals_by_read["exonic_ct"]
    metrics["Intronic Reads (Raw)"] = totals_by_read["intronic_ct"]
    metrics["Intergenic Reads (Raw)"] = totals_by_read["intergenic_ct"]

    _write_metrics(outdir / f"{sample}.metrics.tsv", metrics)
    LOGGER.info("RNA-seq QC metrics written to %s", outdir)

    if write_counts:
        _write_counts(
            outdir, sample, gene_count, unique_gene_count, exon_count, gene_info
        )

    return metrics


# ---------------------------------------------------------------------------
# Library complexity (Landauer-Waterman)
# ---------------------------------------------------------------------------


def _estimate_library_complexity(unique: int, dup: int) -> int:
    """Estimate unique cDNA fragments (Lander-Waterman / Picard).

    Solves ``x * (1 - exp(-N/x)) = U`` (monotone in ``x``) by bisection, where
    ``N = unique + dup`` and ``U = unique``.
    """
    u, d = int(unique), int(dup)
    if u <= 0 or d <= 0:
        return 0
    n = u + d
    lo, hi = float(u), float(max(u, 1e6))
    # f(x) = x*(1-exp(-N/x)) is increasing in x and the root is always > u
    # (f(u) < u for any dup>0), so grow hi until it brackets the root. A fixed
    # hi bound under-reports for high-unique libraries (e.g. root > 1e6).
    while hi * (1.0 - np.exp(-n / hi)) <= u:
        hi *= 2.0
    for _ in range(200):
        mid = (lo + hi) / 2.0
        if mid * (1.0 - np.exp(-n / mid)) > u:
            hi = mid
        else:
            lo = mid
    return int(round((lo + hi) / 2.0))


# ---------------------------------------------------------------------------
# Output helpers
# ---------------------------------------------------------------------------


def _fmt_metric(v):
    """Render a metric value: nan/inf stay literal, integer-valued floats lose
    their decimal point, others use %.6g."""
    if isinstance(v, float):
        if v != v:  # nan
            return "nan"
        if v in (float("inf"), float("-inf")):
            return "inf" if v > 0 else "-inf"
        if v == int(v):
            return str(int(v))
        return f"{v:.6g}"
    return str(v)


def _write_metrics(path, metrics: dict):
    from .utils import open_text

    with open_text(str(path), "wt") as fh:
        for k, v in metrics.items():
            fh.write(f"{k}\t{_fmt_metric(v)}\n")


def _write_fragments(outdir, sample, sizes):
    """Write a fragment-size histogram: size\tcount."""
    from .utils import open_text

    with open_text(str(outdir / f"{sample}.fragmentSizes.txt"), "wt") as fh:
        fh.write("Fragment Size\tCount\n")
        for size, count in sorted(_counts(sizes).items()):
            fh.write(f"{size}\t{count}\n")


def _counts(values):
    out = {}
    for v in values:
        out[v] = out.get(v, 0) + 1
    return out


def _write_counts(outdir, sample, gene_count, unique_gene_count, exon_count, gene_info):
    from .utils import open_text

    with open_text(str(outdir / f"{sample}.gene_reads.tsv"), "wt") as fh:
        fh.write("Name\tDescription\tCounts\n")
        for g in sorted(gene_count):
            name = gene_info.get(g, (g,))[0]
            fh.write(f"{g}\t{name}\t{int(gene_count[g])}\n")

    # TPM = (1000 * count / length), then scaled so the sum is 1e6.
    tpms = {}
    for g, cnt in gene_count.items():
        length = gene_info.get(g, (0, 1))[1] or 1
        tpms[g] = 1000.0 * cnt / max(1, length)
    total = sum(tpms.values()) / 1e6
    with open_text(str(outdir / f"{sample}.gene_tpm.tsv"), "wt") as fh:
        fh.write("Name\tDescription\tTPM\n")
        for g in sorted(tpms):
            name = gene_info.get(g, (g,))[0]
            fh.write(f"{g}\t{name}\t{tpms[g] / total if total else 0:.6g}\n")

    with open_text(str(outdir / f"{sample}.exon_reads.tsv"), "wt") as fh:
        fh.write("Name\tDescription\tCounts\n")
        for e in sorted(exon_count):
            fh.write(f"{e}\t\t{exon_count[e]:.6g}\n")
