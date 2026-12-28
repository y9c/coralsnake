"""Regression tests for metagene, io, map_to_local, overlap, and logo edge cases."""

from __future__ import annotations

import numpy as np
import polars as pl
import pytest
from click.testing import CliRunner

from coralsnake.annotation import (
    calculate_gene_splits,
    map_to_transcripts,
    normalize_positions,
    prepare_exon_index,
)
from coralsnake.cli import cli
from coralsnake.gtf import load_gtf
from coralsnake.io import load_sites
from coralsnake.logo import Mlogo
from coralsnake.map_to_local import map_to_local
from coralsnake.overlap import annotate_with_features


def test_load_sites_4col_casts_int64_and_maps(tmp_path):
    bed = tmp_path / "sites.bed"
    bed.write_text("chr1\t150\t151\t+\nchr1\t250\t251\t+\n")
    df = load_sites(str(bed), with_header=False, meta_col_index=[0, 1, 2, 3])
    assert df["Start"].dtype == pl.Int64
    assert df["End"].dtype == pl.Int64
    gtf = tmp_path / "g.gtf"
    gtf.write_text(
        'chr1\tsim\texon\t101\t300\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n'
        'chr1\tsim\tstart_codon\t121\t123\t.\t+\t0\tgene_id "G1"; transcript_id "T1";\n'
        'chr1\tsim\tstop_codon\t271\t273\t.\t+\t0\tgene_id "G1"; transcript_id "T1";\n'
    )
    ref = load_gtf(str(gtf), use_cache=False)
    mapped = map_to_transcripts(df, ref)
    assert mapped["transcript_start"].to_list() == [50, 150]
    assert mapped["transcript_end"].to_list() == [51, 151]


def test_map_to_local_with_leading_null_rows():
    query = pl.DataFrame(
        {
            "Chromosome": ["chr1", "chr1", "chr1"],
            "Start": [None, 110, 140],
            "End": [None, 115, 145],
            "Strand": ["+", "+", "+"],
            "label": ["bad", "first_good", "second_good"],
        }
    )
    ref = pl.DataFrame(
        {
            "Chromosome": ["chr1"],
            "Start": [100],
            "End": [200],
            "Strand": ["+"],
            "transcript_id": ["T1"],
        }
    )
    res = map_to_local(query, ref, ref_id_col="transcript_id")
    assert res["label"].to_list() == ["first_good", "second_good"]
    assert res["Start"].to_list() == [10, 40]
    assert res["End"].to_list() == [15, 45]


def test_overlap_multi_weight_and_missing_strand():
    df_in = pl.DataFrame(
        {
            "Chromosome": ["chr1", "chr1", "chr1"],
            "Start": [10, 50, 90],
            "End": [11, 51, 91],
            "Weight_a": [1.0, 2.0, 3.0],
            "Weight_b": [4.0, 5.0, 6.0],
        }
    )
    df_feat = pl.DataFrame(
        {
            "Chromosome": ["chr1", "chr1", "chr1"],
            "Start": [0, 40, 80],
            "End": [40, 80, 120],
            "Strand": ["+", "+", "+"],
            "Transcript": ["T1", "T1", "T1"],
            "Type": ["5UTR", "CDS", "3UTR"],
            "len_of_feature": [40, 40, 40],
            "frac_of_feature": [0.0, 0.0, 0.0],
            "len_of_window": [40, 40, 40],
        }
    )
    ann, score = annotate_with_features(df_in, df_feat, bin_number=10, by_strand=False)
    assert ann.height == 3
    assert score.height == 10
    assert "count_a" in score.columns and "count_b" in score.columns
    assert score.columns.count("index") == 1


def test_prepare_exon_index_matches_direct_and_handles_noncoding_empty(tmp_path):
    gtf = tmp_path / "nc.gtf"
    gtf.write_text(
        'chr1\tsim\texon\t101\t300\t.\t+\t.\tgene_id "GNC"; transcript_id "TNC";\n'
    )
    ref = load_gtf(str(gtf), use_cache=False)
    idx = prepare_exon_index(ref)
    sites = pl.DataFrame(
        {"Chromosome": ["chr1"], "Start": [150], "End": [151], "Strand": ["+"]}
    )
    a = map_to_transcripts(sites, ref)
    b = map_to_transcripts(sites, ref, exon_index=idx)
    assert a.equals(b)
    # Non-coding transcript has no start/stop codon -> splits = (0,0,0), empty profile counts
    bins_df, stats, splits = normalize_positions(a, bin_number=10)
    assert splits == (0.0, 0.0, 0.0)
    assert bins_df["count"].sum() == 0.0

    # Empty sites table
    empty_sites = sites.head(0)
    e = map_to_transcripts(empty_sites, ref, exon_index=idx)
    assert e.height == 0


def test_calculate_gene_splits_median_non_negative():
    # Skewed transcripts where raw median(length) < median(stop) + 3
    df = pl.DataFrame(
        {
            "transcript_id": ["T1", "T2", "T3"],
            "start_codon_pos": [10, 10, 500],
            "stop_codon_pos": [100, 900, 950],
            "transcript_length": [120, 910, 1000],
        }
    )
    s0, s1, s2 = calculate_gene_splits(df, split_strategy="median")
    assert s0 >= 0.0 and s1 >= 0.0 and s2 >= 0.0
    assert pytest.approx(s0 + s1 + s2) == 1.0


def test_metagene_cli_smooth_and_log2_with_zeros(tmp_path):
    gtf = tmp_path / "g.gtf"
    gtf.write_text(
        'chr1\tsim\texon\t1\t1000\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n'
        'chr1\tsim\tstart_codon\t101\t103\t.\t+\t0\tgene_id "G1"; transcript_id "T1";\n'
        'chr1\tsim\tstop_codon\t801\t803\t.\t+\t0\tgene_id "G1"; transcript_id "T1";\n'
    )
    sites = tmp_path / "s.tsv"
    sites.write_text("chr1\t50\t+\t0\nchr1\t200\t+\t4\nchr1\t900\t+\t-2\n")
    out = tmp_path / "prof.tsv"
    runner = CliRunner()
    res = runner.invoke(
        cli,
        [
            "metagene",
            "-i",
            str(sites),
            "-g",
            str(gtf),
            "-m",
            "1,2,3",
            "-w",
            "4",
            "--bins",
            "10",
            "--smooth",
            "3",
            "--score-transform",
            "log2",
            "--export-profile",
            str(out),
        ],
    )
    assert res.exit_code == 0, res.output
    prof = pl.read_csv(out, separator="\t")
    # Edge bins must not be null when --smooth > 1, and log2(0) must not produce -inf
    for col in prof.columns:
        if col.startswith(("count_", "mean_")):
            vals = prof[col].to_numpy()
            assert np.all(np.isfinite(vals)), f"Non-finite values in {col}: {vals}"


def test_logo_edge_cases_and_mixed_cli(tmp_path):
    # Fractional weights, equal weights, missing bases, tie-break order
    m_frac = Mlogo(motifs=["ACG", "ATG"], weights=[0.25, 0.75], t2u=False, to2bit=False)
    # After min-shift: [0.0, 0.5]; column 1 has T=0.5, C=0.0
    assert m_frac.scores[1][0] == ("T", pytest.approx(0.5))
    assert m_frac.scores[1][1] == ("C", pytest.approx(0.0))

    m_eq = Mlogo(motifs=["AC", "GT"], weights=[5.0, 5.0], normed=True, to2bit=False)
    assert all(v == 0.0 for col in m_eq.scores for _, v in col)

    # CLI mixing -i (with weights) and -m must stay aligned
    mf = tmp_path / "m.tsv"
    mf.write_text("ACGT\t2.5\nAGGT\t1.5\n")
    mat = tmp_path / "mat.tsv"
    runner = CliRunner()
    res = runner.invoke(
        cli, ["logo", "-i", str(mf), "-m", "CCGT", "--matrix", str(mat)]
    )
    assert res.exit_code == 0, res.output
    assert mat.exists() and len(mat.read_text().splitlines()) == 5
