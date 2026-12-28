#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
# Copyright © 2024 Ye Chang yech1990@gmail.com
# Distributed under terms of the GNU license.
#
# Created: 2024-06-23 18:01


import bisect
import multiprocessing as mp
import os
import re
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache

import pysam
from rich.progress import track

from .utils import (
    Transcript,
    get_logger,
    load_annotation,
    load_faidx,
    reverse_complement,
)

try:
    from . import seqops as _seqops

    _SEQOPS_REVERSE_MD = getattr(_seqops, "reverse_md", None)
except ImportError:  # pragma: no cover - compiled extension absent
    _SEQOPS_REVERSE_MD = None

LOGGER = get_logger(__name__)

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_MD_TOKEN_RE = re.compile(r"([0-9]+)|([A-Za-z])|(\^[A-Za-z]+)")


@lru_cache(maxsize=10000)
def flip_flag(flag):
    if flag & 1:  # paired: toggle both read-reverse (16) and mate-reverse (32)
        return flag ^ 0x30
    else:  # unpaired: toggle only read-reverse (16)
        return flag ^ 16


@lru_cache(maxsize=10000)
def _reverse_md_python(md: str) -> str:
    # Parse MD into components: numbers, mismatches, deletions
    parts = []

    # Match numbers, mismatches (single base), or deletions (^ followed by bases)
    for m in _MD_TOKEN_RE.finditer(md):
        if m.group(1) is not None:  # Number
            parts.append(int(m.group(1)))
        elif m.group(2):  # Mismatch base
            parts.append(m.group(2).translate(COMP))
        elif m.group(3):  # Deletion
            # Complement the deletion bases and reverse them
            del_bases = m.group(3)[1:]
            parts.append("^" + del_bases.translate(COMP)[::-1])

    # Reverse the parts list
    parts.reverse()

    # Merge adjacent numbers, ensuring 0s are kept between non-numbers
    merged_parts = []
    current_num = 0
    for p in parts:
        if isinstance(p, int):
            current_num += p
        else:
            merged_parts.append(str(current_num))
            current_num = 0
            merged_parts.append(p)
    merged_parts.append(str(current_num))
    return "".join(merged_parts)


def reverse_md(md: str) -> str:
    """Reverse the direction of an MD:Z tag (fast C kernel, Python fallback).

    Called once per '-' strand read during liftover; the C kernel in
    ``coralsnake.seqops`` is ~an order of magnitude faster than the regex
    implementation, which is kept as a fallback for builds without the
    compiled extension.
    """
    if _SEQOPS_REVERSE_MD is not None:
        return _SEQOPS_REVERSE_MD(md)
    return _reverse_md_python(md)


def transcript_to_genome(
    transcript_pos: int, transcript: Transcript
) -> tuple[int, int]:
    """
    transcript_pos is 0-based
    """
    if transcript_pos >= transcript.length or transcript_pos < 0:
        raise ValueError("Transcript position is out of range")
    # bisect_right dose not include the right bound
    # in math notation, it is [a, b)
    exon_index = bisect.bisect_right(transcript.cum_exon_lens, transcript_pos)
    if exon_index == 0:
        return transcript.exons_forwards[0].start + transcript_pos, 0
    offset = transcript_pos - transcript.cum_exon_lens[exon_index - 1]
    return transcript.exons_forwards[exon_index].start + offset, exon_index


def remap_to_genome(
    align: pysam.AlignedSegment,
    header: pysam.AlignmentHeader,
    transcript: Transcript,
    next_transcript: Transcript | None,
) -> pysam.AlignedSegment:
    new_align = pysam.AlignedSegment(header=header)
    new_align.query_name = align.query_name
    new_align.flag = align.flag

    cigar = align.cigartuples
    if not cigar:
        raise ValueError("CIGAR string is required")

    if align.reference_start < 0 or align.reference_end > transcript.length:
        raise ValueError(
            f"{align.query_name}: alignment exceeds {align.reference_name}"
        )
    if any(op == 3 for op, _ in cigar):
        raise ValueError("Unexpected reference skip in transcript alignment")
    for key, value, kind in align.get_tags(with_value_type=True):
        if key not in {"SA", "XA", "MC", "TX", "GX", "GN"}:
            new_align.set_tag(key, value, value_type=None if kind == "B" else kind)
    strand = "-" if align.is_reverse else "+"
    new_align.set_tag(
        "TX",
        f"{transcript.transcript_id},{strand}{align.reference_start},{align.cigarstring}",
    )
    if transcript.gene_id:
        new_align.set_tag("GX", transcript.gene_id)
    if transcript.gene_name:
        new_align.set_tag("GN", transcript.gene_name)
    if transcript.strand == "-":
        new_align.flag = flip_flag(align.flag)
        new_align.query_sequence = (
            reverse_complement(align.query_sequence) if align.query_sequence else None
        )
        new_align.query_qualities = (
            align.query_qualities[::-1] if align.query_qualities else None
        )
        cigartuples = cigar[::-1]
        if new_align.has_tag("MD"):
            new_align.set_tag("MD", reverse_md(new_align.get_tag("MD")))
        transcript_pos = transcript.length - align.reference_end
    else:
        new_align.query_sequence = align.query_sequence
        new_align.query_qualities = align.query_qualities
        cigartuples = cigar
        transcript_pos = align.reference_start

    genome_pos, exon_index = transcript_to_genome(transcript_pos, transcript)
    new_align.reference_name = transcript.chrom
    if next_transcript is not None:
        new_align.next_reference_name = next_transcript.chrom
        new_align.mate_is_reverse = align.mate_is_reverse ^ (
            next_transcript.strand == "-"
        )
        # Without MC or a grouped mate, only the current span is available.
        try:
            if next_transcript.strand == "+":
                mate_pos, _ = transcript_to_genome(
                    align.next_reference_start, next_transcript
                )
            else:
                aln_len = align.reference_end - align.reference_start
                if align.has_tag("MC") and align.get_tag("MC") != "*":
                    mate = pysam.AlignedSegment()
                    mate.reference_start = 0
                    mate.cigarstring = align.get_tag("MC")
                    aln_len = mate.reference_length or aln_len
                mate_ref = next_transcript.length - (
                    align.next_reference_start + aln_len
                )
                mate_ref = min(max(mate_ref, 0), next_transcript.length - 1)
                mate_pos, _ = transcript_to_genome(mate_ref, next_transcript)
            new_align.next_reference_start = mate_pos
        except ValueError:
            pass  # mate position out of range: keep the chromosome only
    new_align.reference_start = genome_pos

    new_align.mapping_quality = align.mapping_quality
    if (
        len(cigartuples) == 1
        and cigartuples[0][0] in (0, 7, 8)
        and 0
        < cigartuples[0][1]
        <= transcript.exons_forwards[exon_index].end - genome_pos
    ):
        new_align.cigartuples = cigartuples
    else:
        new_align.cigartuples = _project_cigar(
            cigartuples, transcript, exon_index, genome_pos
        )
    if new_align.reference_end > header.get_reference_length(transcript.chrom):
        raise ValueError(f"{align.query_name}: projection exceeds {transcript.chrom}")
    return new_align


def _project_cigar(cigartuples, transcript, exon_index, genome_pos):
    new_cigar = []

    def _append_cigar(c_op: int, c_len: int):
        if c_len <= 0:
            return
        if new_cigar and new_cigar[-1][0] == c_op:
            new_cigar[-1] = (c_op, new_cigar[-1][1] + c_len)
        else:
            new_cigar.append((c_op, c_len))

    for op, length in cigartuples:
        if op in (0, 2, 7, 8):  # M, D, =, X consume the reference
            while length > 0:
                current_exon = transcript.exons_forwards[exon_index]
                exon_remaining = current_exon.end - genome_pos
                if length <= exon_remaining:
                    _append_cigar(op, length)
                    genome_pos += length
                    length = 0
                else:
                    if exon_remaining > 0:
                        _append_cigar(op, exon_remaining)
                        genome_pos += exon_remaining
                        length -= exon_remaining
                    if exon_index + 1 < len(transcript.exons_forwards):
                        next_exon = transcript.exons_forwards[exon_index + 1]
                        intron_length = next_exon.start - current_exon.end
                        if intron_length > 0:
                            _append_cigar(3, intron_length)
                            genome_pos = next_exon.start
                        else:
                            # overlapping/adjacent exons: no intron to emit; don't rewind genome_pos
                            genome_pos = max(genome_pos, next_exon.start)
                        exon_index += 1
                    else:
                        raise ValueError("CIGAR extends beyond the last exon")
        else:  # Insertion, clipping or padding
            _append_cigar(op, length)

    return new_cigar


def _set_mate(read, mate):
    if read.has_tag("MQ"):
        read.set_tag("MQ", None if mate is None else mate.mapping_quality)
    read.mate_is_unmapped = mate is None
    read.mate_is_reverse = mate is not None and mate.is_reverse
    read.next_reference_id = -1 if mate is None else mate.reference_id
    read.next_reference_start = -1 if mate is None else mate.reference_start
    read.template_length = 0
    if mate is None or read.reference_id != mate.reference_id:
        read.is_proper_pair = False
        return
    left = min(read.reference_start, mate.reference_start)
    right = max(read.reference_end, mate.reference_end)
    first = (read.reference_start, read.is_read2) < (
        mate.reference_start,
        mate.is_read2,
    )
    read.template_length = (right - left) * (1 if first else -1)


def project_group(records, annotation, header):
    """Project one query-name group, resolving mates by reciprocal coordinates."""
    pairs = []
    by_position = {}
    for read in records:
        if read.is_unmapped:
            continue
        tx = annotation.get(read.reference_name)
        if tx is None:
            raise ValueError(f"Missing annotation for {read.reference_name}")
        mapped = remap_to_genome(read, header, tx, None)
        if not read.is_paired:
            yield mapped
            continue
        # HI can identify a mapping layer rather than a distinct hit.
        here = (read.reference_id, read.reference_start)
        there = (read.next_reference_id, read.next_reference_start)
        key = (here, there, read.is_read1, read.is_secondary)
        if not read.mate_is_unmapped:
            by_position[key] = None if key in by_position else mapped
        pairs.append(
            (read, mapped, (there, here, not read.is_read1, read.is_secondary))
        )
    for read, mapped, mate_key in pairs:
        _set_mate(mapped, None if read.mate_is_unmapped else by_position.get(mate_key))
        yield mapped


def _unmapped(align, header):
    out = pysam.AlignedSegment(header)
    out.query_name = align.query_name
    out.flag = (align.flag & (1 | 64 | 128 | 256 | 512 | 1024 | 2048)) | 4
    if align.is_paired:
        out.mate_is_unmapped = True
    out.query_sequence = align.get_forward_sequence()
    out.query_qualities = align.get_forward_qualities()
    for key, value, kind in align.get_tags(with_value_type=True):
        if key in ("RG", "BC", "CB", "CR", "CY", "UB", "UR", "UY", "RX", "QX"):
            out.set_tag(key, value, value_type=kind)
    return out


def parse_alignment(
    align: pysam.AlignedSegment,
    annot: dict[str, Transcript],
    genome_header: pysam.AlignmentHeader,
) -> pysam.AlignedSegment:
    if (
        align.is_unmapped
        or align.reference_name is None
        or align.reference_name not in annot
    ):
        return _unmapped(align, genome_header)

    transcript = annot[align.reference_name]
    if align.next_reference_name in annot:
        next_transcript = annot[align.next_reference_name]
    else:
        next_transcript = None
    try:
        new_align = remap_to_genome(align, genome_header, transcript, next_transcript)
    except ValueError:
        # Malformed alignment (e.g. CIGAR extends past the reference end):
        # demote to unmapped instead of aborting the whole conversion.
        return _unmapped(align, genome_header)
    return new_align


# Worker global state for multiprocessing
_WORKER_ANNOT = None
_WORKER_GENOME_HEADER = None
_WORKER_TRANSCRIPT_HEADER = None


def transcript_lookup(raw_annot):
    """Resolve transcript IDs before single-isoform gene aliases."""
    flat = {}
    for isoforms in raw_annot.values():
        for name, tx in isoforms.items():
            if name in flat:
                raise ValueError(f"Ambiguous transcript {name}")
            flat[name] = tx
    for gene, isoforms in raw_annot.items():
        if len(isoforms) == 1:
            flat.setdefault(gene, next(iter(isoforms.values())))
    return flat


def _init_worker(annotation_file, genome_header_dict, transcript_header_dict):
    """Initialize worker with shared annotation and headers."""
    global _WORKER_ANNOT, _WORKER_GENOME_HEADER, _WORKER_TRANSCRIPT_HEADER
    _WORKER_ANNOT = transcript_lookup(load_annotation(annotation_file))
    _WORKER_GENOME_HEADER = pysam.AlignmentHeader.from_dict(genome_header_dict)
    _WORKER_TRANSCRIPT_HEADER = pysam.AlignmentHeader.from_dict(transcript_header_dict)


def _process_chunk(align_strings):
    """Process a chunk of alignments (serialized as strings)."""
    results = []
    for s in align_strings:
        # Deserialize from string using transcript header
        align = pysam.AlignedSegment.fromstring(s, _WORKER_TRANSCRIPT_HEADER)
        # Remap to genome
        new_align = parse_alignment(align, _WORKER_ANNOT, _WORKER_GENOME_HEADER)
        # Serialize result to string for return
        results.append(new_align.to_string())
    return results


def convert_bam(
    input_bam: str,
    output_bam: str,
    annotation_file: str,
    faidx_file: str,
    threads: int = 8,
    sort: bool = False,
):
    LOGGER.info("Loading fasta index...")
    faidx = load_faidx(faidx_file)

    with pysam.AlignmentFile(input_bam, "rb") as in_bam:
        transcript_header_dict = in_bam.header.to_dict()
        new_header = transcript_header_dict.copy()
        new_header["HD"] = transcript_header_dict.get("HD", {"VN": "1.4"}).copy()
        # mark as unsorted
        new_header["HD"]["SO"] = "unsorted"
        new_header["SQ"] = [
            {"SN": chrom, "LN": length} for chrom, length in faidx.items()
        ]
        new_header["HD"].pop("SS", None)
        for key in ("RG", "PG", "CO"):
            if key in transcript_header_dict:
                new_header[key] = transcript_header_dict[key]
        genome_header_dict = new_header
        genome_header = pysam.AlignmentHeader.from_dict(genome_header_dict)

        with pysam.AlignmentFile(
            output_bam,
            "wb" if output_bam.endswith(".bam") else "w",
            header=genome_header,
        ) as out_bam:
            if threads <= 1:
                LOGGER.info("Loading annotation for single-threaded processing...")
                annot = transcript_lookup(load_annotation(annotation_file))
                for align in track(in_bam, description="Processing..."):
                    new_align = parse_alignment(align, annot, genome_header)
                    out_bam.write(new_align)
            else:
                LOGGER.info(f"Using {threads} workers for parallel processing...")
                chunk_size = 5000
                # Keep a limited number of futures in flight to save memory
                max_queue = threads * 2
                futures = []
                chunk = []

                with ProcessPoolExecutor(
                    max_workers=threads,
                    mp_context=mp.get_context("spawn"),
                    initializer=_init_worker,
                    initargs=(
                        annotation_file,
                        genome_header_dict,
                        transcript_header_dict,
                    ),
                ) as executor:
                    for align in track(in_bam, description="Processing..."):
                        chunk.append(align.to_string())
                        if len(chunk) >= chunk_size:
                            futures.append(executor.submit(_process_chunk, chunk))
                            chunk = []

                            # Drain results if queue is full
                            if len(futures) >= max_queue:
                                for res_str in futures.pop(0).result():
                                    res_align = pysam.AlignedSegment.fromstring(
                                        res_str, genome_header
                                    )
                                    out_bam.write(res_align)

                    # Submit final chunk
                    if chunk:
                        futures.append(executor.submit(_process_chunk, chunk))

                    # Drain remaining futures in order to maintain read sequence
                    for fut in futures:
                        for res_str in fut.result():
                            res_align = pysam.AlignedSegment.fromstring(
                                res_str, genome_header
                            )
                            out_bam.write(res_align)

    if sort:
        # skip sorting if output is not BAM file
        if not output_bam.endswith(".bam"):
            LOGGER.info("Output is not BAM file, skip sorting and indexing")
            return
        LOGGER.info("Sorting output BAM file...")
        import shutil
        import tempfile

        # Sort to a temp file next to the target so it works whether output_bam
        # is absolute or relative (a naive ".{uuid}_{output_bam}" prefix breaks
        # whenever the output path contains a directory).
        out_dir = os.path.dirname(os.path.abspath(output_bam))
        fd, internal_sorted_bam = tempfile.mkstemp(
            dir=out_dir, prefix=".coralsnake_sort_", suffix=".bam"
        )
        os.close(fd)
        os.remove(internal_sorted_bam)  # let samtools create the temp output
        try:
            pysam.sort("-@", str(threads), "-o", internal_sorted_bam, output_bam)
            shutil.move(internal_sorted_bam, output_bam)
            pysam.index("-@", str(threads), output_bam)
        finally:
            if os.path.exists(internal_sorted_bam):
                os.remove(internal_sorted_bam)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(
        description="Remap transcriptome BAM to genome BAM"
    )
    parser.add_argument("-i", "--input", required=True, help="Input BAM file")
    parser.add_argument("-o", "--output", required=True, help="Output BAM file")
    parser.add_argument("-a", "--annotation", required=True, help="Annotation file")
    parser.add_argument("-f", "--faidx", required=True, help="Fasta index file")
    # sort bam file
    parser.add_argument(
        "--sort", action="store_true", help="Sort output BAM file by coordinates"
    )
    parser.add_argument(
        "-t", "--threads", type=int, default=8, help="Number of threads"
    )
    args = parser.parse_args()

    convert_bam(
        args.input, args.output, args.annotation, args.faidx, args.threads, args.sort
    )
