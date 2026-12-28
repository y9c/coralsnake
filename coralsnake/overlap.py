#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
# Copyright © 2023 Ye Chang yech1990@gmail.com
# Distributed under terms of the GNU license.
#
# Feature Overlap Module - Handles genomic overlap analysis with ruranges

import numpy as np
import polars as pl
from ruranges.numpy import overlaps

from .utils import interval_groups


def calculate_bin_statistics(
    data: np.ndarray,
    weights: np.ndarray,
    num_bins: int = 100,
    bin_range: tuple[float, float] = (0, 1),
    suffix: str = "",
) -> pl.DataFrame:
    """
    Calculate binned statistics for metagene analysis.

    Args:
        data: Array of normalized positions
        weights: Array of weights for each position
        num_bins: Number of bins for analysis
        bin_range: Range for binning (default 0-1)
        suffix: Suffix for column names

    Returns:
        Polars DataFrame with bin statistics
    """
    data = np.asarray(data)
    weights = np.asarray(weights, dtype=np.float64)

    # Generate the bin edges
    bins = np.linspace(bin_range[0], bin_range[1], num_bins + 1)

    # Calculate which bin each data point falls into (0-based; values outside
    # [bin_range[0], bin_range[1]] must be excluded, matching the original).
    # A value exactly at the right edge (bin_range[1]) is assigned one past the
    # last bin by np.digitize(right=False); clamp only that exact edge into the
    # last bin, while still excluding anything strictly above the range.
    bin_indices = np.digitize(data, bins, right=False) - 1
    at_right_edge = data == bins[-1]
    bin_indices = np.where(at_right_edge, num_bins - 1, bin_indices)
    in_range = (bin_indices >= 0) & (bin_indices < num_bins)
    kept = bin_indices[in_range]
    kept_weights = weights[in_range]

    # Vectorized sums and counts (np.bincount is far faster than a Python loop).
    bin_sums = np.bincount(kept, weights=kept_weights, minlength=num_bins)
    bin_counts = np.bincount(kept, minlength=num_bins)
    bin_sums = bin_sums[:num_bins].astype(np.float64)
    bin_counts = bin_counts[:num_bins].astype(np.float64)

    # Calculate the mean for each bin
    bin_means = np.divide(
        bin_sums,
        bin_counts,
        out=np.zeros_like(bin_sums),
        where=bin_counts != 0,
    )

    # Create column names
    col_names = {"count": "count", "sum": "sum", "mean": "mean"}
    if suffix:
        col_names = {k: v + suffix for k, v in col_names.items()}

    df = pl.DataFrame(
        {
            col_names["count"]: bin_counts,
            col_names["sum"]: bin_sums,
            col_names["mean"]: bin_means,
        }
    ).with_columns(pl.Series("index", (bins[1:] + bins[:-1]) / 2))

    return df


def annotate_with_features(
    df_input: pl.DataFrame,
    df_feature: pl.DataFrame,
    bin_number: int = 100,
    type_ratios: list[float] | None = None,
    annot_name: bool = False,
    keep_all: bool = False,
    by_strand: bool = False,
) -> tuple[pl.DataFrame, pl.DataFrame]:
    """
    Annotate input genomic intervals with feature information using ruranges.

    Args:
        df_input: Input genomic intervals (Polars DataFrame)
        df_feature: Feature annotations (Polars DataFrame)
        bin_number: Number of bins for analysis
        type_ratios: Custom ratios for feature types
        annot_name: Whether to include feature names
        keep_all: Whether to keep all columns
        by_strand: Whether to consider strand

    Returns:
        Tuple of (annotated polars dataframe, binned statistics polars dataframe)
    """
    # Prepare arrays for overlap detection
    input_starts = df_input["Start"].cast(pl.Int64).to_numpy()
    input_ends = df_input["End"].cast(pl.Int64).to_numpy()
    input_chroms = df_input["Chromosome"].to_numpy()

    feature_starts = df_feature["Start"].cast(pl.Int64).to_numpy()
    feature_ends = df_feature["End"].cast(pl.Int64).to_numpy()
    feature_chroms = df_feature["Chromosome"].to_numpy()

    # Create group IDs for chromosomes (and optionally strand)
    if by_strand:
        input_strands = df_input["Strand"].to_numpy()
        feature_strands = df_feature["Strand"].to_numpy()
        input_labels = np.char.add(input_chroms.astype(str), input_strands.astype(str))
        feature_labels = np.char.add(
            feature_chroms.astype(str), feature_strands.astype(str)
        )
        input_groups, feature_groups = interval_groups(input_labels, feature_labels)
    else:
        input_groups, feature_groups = interval_groups(input_chroms, feature_chroms)

    # Find overlaps
    idx_input, idx_feature = overlaps(
        starts=input_starts,
        ends=input_ends,
        starts2=feature_starts,
        ends2=feature_ends,
        groups=input_groups,
        groups2=feature_groups,
    )

    # Calculate overlap lengths
    overlap_starts = np.maximum(input_starts[idx_input], feature_starts[idx_feature])
    overlap_ends = np.minimum(input_ends[idx_input], feature_ends[idx_feature])
    overlap_lengths = overlap_ends - overlap_starts

    # Build overlapping pairs dataframe
    overlaps_df = pl.DataFrame(
        {
            "input_idx": idx_input,
            "feature_idx": idx_feature,
            "Overlap": overlap_lengths,
        }
    )

    # Join with original dataframes
    input_indexed = df_input.with_row_index("input_idx")
    feature_indexed = df_feature.with_row_index("feature_idx")

    df_joined = overlaps_df.join(input_indexed, on="input_idx").join(
        feature_indexed, on="feature_idx", suffix="_b"
    )

    # Get the best overlap for each input row (sort and take first per row).
    # Grouping by the row index (not the coordinate triple) keeps duplicate
    # input rows (same coordinates, different weights) as separate outputs.
    df = (
        df_joined.sort(["Overlap", "feature_idx"], descending=[True, False])
        .group_by("input_idx", maintain_order=True)
        .first()
    )

    strand_col = "Strand_b" if "Strand_b" in df.columns else "Strand"
    # Calculate position within feature
    df = df.with_columns(
        pl.when(pl.col(strand_col) == "+")
        .then(
            ((pl.col("Start") + pl.col("End")) // 2).clip(
                pl.col("Start_b"), pl.col("End_b")
            )
            - pl.col("Start_b")
        )
        .otherwise(
            pl.col("End_b")
            - ((pl.col("Start") + pl.col("End")) // 2).clip(
                pl.col("Start_b"), pl.col("End_b")
            )
        )
        .alias("_midpoint_offset")
    ).with_columns(
        (
            pl.col("_midpoint_offset") / pl.col("len_of_feature").clip(1, None)
            + pl.col("frac_of_feature")
        ).alias("d")
    )

    # Calculate feature type ratios
    if type_ratios is not None:
        type_ratios_array = np.array(type_ratios)
        if len(type_ratios_array) != 3:
            raise ValueError(
                f"type_ratios must have exactly 3 values (5UTR, CDS, 3UTR), "
                f"got {len(type_ratios_array)}"
            )
        type2ratio = dict(
            zip(["5UTR", "CDS", "3UTR"], type_ratios_array / np.sum(type_ratios_array))
        )
    else:
        # Calculate ratios from overlapping transcripts
        matching_features = df_feature.filter(
            pl.col("Transcript").is_in(df["Transcript"].unique().implode())
        )

        s = (
            matching_features.group_by(["Transcript", "Type"])
            .agg(pl.col("len_of_window").sum())
            .group_by("Type")
            .agg(pl.col("len_of_window").median())
        )

        total = s["len_of_window"].sum()
        type2ratio = dict(zip(s["Type"], s["len_of_window"] / total))

        # Check that all required feature types are present
        required_types = {"5UTR", "CDS", "3UTR"}
        if not required_types.issubset(type2ratio.keys()):
            missing_types = required_types - set(type2ratio.keys())
            raise ValueError(
                f"Given ranges do not overlap all 3 features: {missing_types}! "
                "Please use the type_ratios argument instead."
            )

    # Normalize distances based on feature types
    df = df.with_columns(
        pl.when(pl.col("Type") == "5UTR")
        .then(pl.col("d") * type2ratio["5UTR"])
        .when(pl.col("Type") == "CDS")
        .then(pl.col("d") * type2ratio["CDS"] + type2ratio["5UTR"])
        .otherwise(
            pl.col("d") * type2ratio["3UTR"] + type2ratio["5UTR"] + type2ratio["CDS"]
        )
        .alias("d_norm")
    )

    if annot_name:
        name_col = "Name_b" if "Name_b" in df.columns else "Name"
        df = df.with_columns(pl.col(name_col).alias("Name"))

    # Calculate bin statistics for each weight column
    weight_cols = [c for c in df.columns if c.startswith("Weight_")]
    df_list = []

    if len(weight_cols) > 0:
        for i, c in enumerate(weight_cols):
            part = calculate_bin_statistics(
                df["d_norm"].to_numpy(),
                weights=df[c].fill_null(0).to_numpy(),
                num_bins=bin_number,
                bin_range=(0, 1),
                suffix="_" + c.replace("Weight_", ""),
            )
            if i > 0:
                part = part.drop("index")
            df_list.append(part)
    else:
        df_list.append(
            calculate_bin_statistics(
                df["d_norm"].to_numpy(),
                weights=np.ones(len(df)),
                num_bins=bin_number,
                bin_range=(0, 1),
            )
        )

    # Concatenate horizontally (all parts have identical bin_number height)
    df_score = (
        df_list[0]
        if len(df_list) == 1
        else pl.DataFrame(
            {col: s for part in df_list for col, s in part.to_dict(as_series=True).items()}
        )
    )

    # Select output columns
    if not keep_all:
        out_cols = ["Chromosome", "Start", "End", "d_norm", "Strand"]
        if annot_name:
            out_cols.insert(3, "Name")
        df = df.select(out_cols)

    # Store metadata in dataframe attributes (Polars doesn't support attrs, but we can return it separately)
    # For backward compatibility, we could store it as metadata in the schema, but simpler to just document it

    return df, df_score
