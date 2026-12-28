"""liftover --table: convert a sites table between transcript(gene) and genome
coordinates (strand-aware, exon-spliced), reusing the `prepare` annotation map
(gene -> Transcript) from :mod:`coralsnake.utils`.

  t2g  (gene, genePos 1-based)     -> (GenomeChrom, GenomePos 1-based)
  g2t  (GenomeChrom, Pos, Strand)  -> (Gene, GenePos 1-based)

Both directions use transcript-order exons (5'->3'): for a '+' gene that is the
genomic-sorted exons; for a '-' gene it is their reverse.  Vectorized per gene.
"""

from __future__ import annotations

import logging

import numpy as np

from .utils import load_annotation

logger = logging.getLogger(__name__)


def _tx_exons(t):
    """(exons_in_tx_order, strand_factor)."""
    order = list(t.exons_forwards)
    if t.strand == "-":
        order.reverse()
    return order


def transcript_to_genome(annotation, genes, tx_pos1):
    """(gene, 1-based tx pos) -> (genome chroms, 1-based genome pos)."""
    genes = np.asarray(genes)
    tx_pos1 = np.asarray(tx_pos1, dtype=np.int64)
    n = len(genes)
    chroms = np.full(n, None, dtype=object)
    gpos = np.zeros(n, dtype=np.int64)
    if n == 0:
        return chroms, gpos

    # Group row indices by gene in one O(N) pass instead of O(G * N).
    by_gene: dict[object, list[int]] = {}
    for row_idx, g in enumerate(genes.tolist()):
        if g is not None:
            by_gene.setdefault(g, []).append(row_idx)

    for gene, row_list in by_gene.items():
        tx = annotation.get(gene)
        if not tx:
            continue
        t = next(iter(tx.values()))
        exons = _tx_exons(t)
        if not exons:
            continue
        starts, ends = [], []
        s = 0
        for e in exons:
            starts.append(s)
            s += e.end - e.start
            ends.append(s)
        starts_arr = np.array(starts, dtype=np.int64)
        ends_arr = np.array(ends, dtype=np.int64)
        sel = np.asarray(row_list, dtype=np.int64)
        p0 = tx_pos1[sel] - 1
        i = np.searchsorted(ends_arr, p0, side="right")
        i_safe = np.clip(i, 0, len(starts_arr) - 1)
        ok = (
            (i >= 0)
            & (i < len(starts_arr))
            & (p0 >= starts_arr[i_safe])
            & (p0 < ends_arr[i_safe])
        )
        for k in np.flatnonzero(ok):
            ei = int(i[k])
            e = exons[ei]
            off = int(p0[k]) - int(starts_arr[ei])
            chroms[sel[k]] = t.chrom
            gpos[sel[k]] = (e.start + off + 1) if t.strand == "+" else (e.end - off)
    return chroms, gpos


def genome_to_transcript(annotation, chroms, genome_pos1, strands):
    """(chrom, 1-based genome pos, strand) -> (gene, 1-based tx pos).

    First exon (in annotation/tx order) on the matching (chrom, strand) that
    contains the position wins per site.
    """
    chroms = np.asarray(chroms)
    genome_pos1 = np.asarray(genome_pos1, dtype=np.int64)
    strands = np.asarray(strands)
    n = len(chroms)
    genes = np.full(n, None, dtype=object)
    gpos = np.zeros(n, dtype=np.int64)
    if n == 0:
        return genes, gpos

    # Precompute exon intervals with tx offsets indexed by (chrom, strand).
    # Keep insertion order index so ties resolve deterministically to first match.
    exon_entries: dict[tuple[str, str], list[tuple[int, int, int, int, str, str]]] = {}
    order = 0
    for gene, txmap in annotation.items():
        for t in txmap.values():
            exons = _tx_exons(t)
            tx_off = 0
            for exon in exons:
                exon_entries.setdefault((t.chrom, t.strand), []).append(
                    (exon.start, exon.end, tx_off, order, gene, t.strand)
                )
                tx_off += exon.end - exon.start
                order += 1

    # Partition query rows by (chrom, strand) in one O(N) pass.
    by_key: dict[tuple[object, object], list[int]] = {}
    for row_idx, (ch, st) in enumerate(zip(chroms.tolist(), strands.tolist())):
        if ch is not None and st is not None:
            by_key.setdefault((ch, st), []).append(row_idx)

    from ruranges.numpy import overlaps as ru_overlaps

    for key, row_list in by_key.items():
        cand = exon_entries.get(key)
        if not cand:
            continue
        sel = np.asarray(row_list, dtype=np.int64)
        p0 = genome_pos1[sel] - 1
        valid = p0 >= 0
        if not np.any(valid):
            continue
        sel_v = sel[valid]
        p0_v = p0[valid]

        e_starts = np.array([c[0] for c in cand], dtype=np.int64)
        e_ends = np.array([c[1] for c in cand], dtype=np.int64)
        idx_q, idx_e = ru_overlaps(
            starts=p0_v,
            ends=p0_v + 1,
            starts2=e_starts,
            ends2=e_ends,
            groups=np.zeros(len(p0_v), dtype=np.uint32),
            groups2=np.zeros(len(e_starts), dtype=np.uint32),
        )
        if not len(idx_q):
            continue
        # First exon in annotation/tx order wins per site.
        best_ord = np.full(len(p0_v), -1, dtype=np.int64)
        best_e = np.full(len(p0_v), -1, dtype=np.int64)
        for qi, ei in zip(idx_q.tolist(), idx_e.tolist()):
            ord_i = cand[ei][3]
            if best_ord[qi] == -1 or ord_i < best_ord[qi]:
                best_ord[qi] = ord_i
                best_e[qi] = ei
        for qi in np.flatnonzero(best_e >= 0):
            es, ee, tx_off, _, gene, strand = cand[int(best_e[qi])]
            pos0 = int(p0_v[qi])
            tp = tx_off + ((pos0 - es) if strand == "+" else (ee - 1 - pos0))
            genes[sel_v[qi]] = gene
            gpos[sel_v[qi]] = tp + 1
    return genes, gpos


def run_liftover_table(
    input_table,
    output_table,
    annotation_file,
    direction,
    gene_col="Chrom",
    pos_col="Pos",
    strand_col="Strand",
    separator="\t",
):
    """Read a table (with header), convert positions, write back."""
    from .utils import open_text

    with open_text(input_table, "r") as f:
        header_line = f.readline()
        if not header_line:
            raise ValueError("input table is empty")
        header = header_line.rstrip("\r\n").split(separator)
        rows = [
            ln.rstrip("\r\n").split(separator)
            for ln in f
            if ln.rstrip("\r\n") != ""
        ]
    idx = {c: i for i, c in enumerate(header)}
    if pos_col not in idx:
        raise ValueError("input table missing column %r" % pos_col)

    # A blank/non-numeric position (common in multi-feature tables) must not
    # abort the whole liftover; map such rows to an unmapped (-1) position.
    def _parse_pos(v):
        s = str(v).strip()
        if not s:
            return -1
        try:
            f = float(s)
        except (ValueError, TypeError):
            return -1
        if not np.isfinite(f):
            return -1
        return int(f)

    pos_arr = np.array([_parse_pos(r[idx[pos_col]]) for r in rows], dtype=np.int64)

    annot = load_annotation(annotation_file, with_header=True)
    out_cols = list(header)

    if direction == "t2g":
        if gene_col not in idx:
            raise ValueError("t2g input needs a %r (gene) column" % gene_col)
        genes = np.array([r[idx[gene_col]] for r in rows], dtype=object)
        chroms, gpos = transcript_to_genome(annot, genes, pos_arr)
        out_cols += ["GenomeChrom", "GenomePos"]
    elif direction == "g2t":
        if gene_col not in idx or strand_col not in idx:
            raise ValueError(
                "g2t input needs %r and %r columns" % (gene_col, strand_col)
            )
        chr_arr = np.array([r[idx[gene_col]] for r in rows], dtype=object)
        st_arr = np.array([r[idx[strand_col]] for r in rows], dtype=object)
        genes, gpos = genome_to_transcript(annot, chr_arr, pos_arr, st_arr)
        out_cols += ["Gene", "GenePos"]
    else:
        raise ValueError("direction must be t2g or g2t")

    with open(output_table, "w") as f:
        f.write(separator.join(out_cols) + "\n")
        for i, r in enumerate(rows):
            line = list(r)
            hit = (chroms[i] if direction == "t2g" else genes[i]) is not None
            if direction == "t2g":
                line += [chroms[i] if hit else "", str(gpos[i]) if hit else ""]
            else:
                line += [genes[i] if hit else "", str(gpos[i]) if hit else ""]
            f.write(separator.join(str(x) for x in line) + "\n")
    logger.info("liftover table %s -> %s (%d rows)", direction, output_table, len(rows))
