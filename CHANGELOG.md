# Changelog

All notable changes to this project will be documented in this file.
The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.4.2]

- Parallelize RNA QC for indexed BAMs with `qc --threads`. Workers scan disjoint record ranges and reconcile mates across range boundaries before estimating fragment sizes. The default remains one worker.

## [0.4.1]

- Reuse decoded CIGAR operations during transcript projection and skip exon traversal for contiguous single-exon matches.

## [0.4.0]

### Changed
- Upgrade `polars` requirement to `>=2.0.0` (verified on Polars 2.2.0 with zero deprecation warnings).
- Slim core runtime dependencies: replace `scipy` UPGMA clustering in `genegroup` with a self-contained vectorized NumPy implementation (~5.5x faster, partition-identical), replace required `xopen` with self-contained `utils.open_text` (opportunistically uses `xopen` if installed), and move `pyfamsa` to the optional `[group]` extra.
- Redesign the Coralsnake logo as a sharp, detailed vector SVG (`docs/coralsnake_logo.svg`), polish `docs/coralsnake_overview.svg`, and upgrade `docs/` to a modern static editorial site with dark mode and client-side search.

### Performance
- **`coralsnake qc`**: pre-map BAM `reference_id` to integer group IDs, add single-op CIGAR fast path, stream GTF gene/exon rows directly, use in-batch memory mate pairing with transparent SQLite spillover, and skip SQLite entirely for `--unpaired` libraries (1.76x–2.45x faster and up to 92% lower peak RSS on real HPC datasets).
- **`coralsnake liftover -d g2t`**: replace $O(N \times T)$ linear transcript scan with per-chromosome sorted interval indexing (~4x faster on 400-gene benchmark, larger gains at genome scale) and remove global `lru_cache` in `tbam2gbam`.
- **`coralsnake liftover --table`**: replace quadratic loops with O(N) grouping and `ruranges` interval overlaps.
- **`coralsnake metagene`**: reuse pre-indexed exon reference (`prepare_exon_index`) across chunked unweighted profiles and drop dead `.cut()` computation.
- **`coralsnake logo`**: zero-copy `T -> U` lookup mapping, NumPy weight arrays, and prefix first-occurrence scan.
- **`coralsnake effect` / `download` / `genemodel`**: O(1) codon lookup instead of full-CDS translation per site, read `.fai` headers instead of scanning multi-GB FASTAs, and batch `GeneModel.remove_genes` + direct Feature-sorted streaming GTF output.

### Fixed
- **`rnaseqc.py`**: fix NumPy duplicate-index `|=` update loss on `plus`/`minus`/`ribosomal` (restoring exact sense/rRNA rates on overlapping opposite-strand genes) and fix `KeyError` + strand orientation under `--stranded RF|FR`.
- **`ref_export.py`**: emit missing semicolons between GTF attributes in `export_gtf` and key exons by `(gene_id, transcript_id)`.
- **`table_liftover.py`**: honor strand in `genome_to_transcript` and guard out-of-bounds transcript coordinates in `transcript_to_genome`.
- **`gbam2tbam.py` / `tbam2gbam.py`**: swap leading/trailing soft-clips on `-` strand deletions, treat CIGAR `P` as no-op, drop stale `MC` tags, and merge adjacent identical CIGAR ops across 0-bp introns.
- **`io.py` / `map_to_local.py` / `overlap.py` / `plotting.py` / `cli.py`**: cast 4-column BED `Start`/`End` to `Int64`, fix row shift with leading null coordinates in `map_to_local`, fix horizontal concat duplicate `index` in multi-weight `overlap`, fix multi-series legend in `plotting`, add `min_samples=1` to `--smooth`, guard non-positive `--score-transform` logs, and align `logo` weights when mixing `-i` and `-m`.
- **`gtf2tx.py` / `seqops.c` / `motif.py` / `coordinate.py` / `annot.py` / `genegroup.py`**: preserve highest transcript priority across rows, fix `>=100kb` transcript ranking, detect `.gff.gz`, add `malloc`/long-FASTA-header/lowercase-MD safety in `seqops.c`, handle empty/CRLF inputs across `motif`/`coordinate`/`annot`, and fix `vault_RNA_pseudogene` casing and `threads` forwarding in `genegroup`.

## [0.3.4]

- Update existing MQ tags from the projected mate and drop stale mate quality when the mate cannot be resolved.

## [0.3.3]

- Preserve transcript and gene provenance in TX, GX and GN during genome projection.
- Resolve unequal paired spans from grouped records and validate exon boundaries.
- Keep unnumbered GTF exons and reject ambiguous transcript IDs.

### Fixed
- Restore GTF parsing with Polars 1.33 and the supported 1.30 API.
- Fix MD tag reversal in the compiled liftover extension on Python 3.12.
- Avoid redundant header and chunk copies in transcript-to-genome liftover.
- Exercise the current refine output paths and tabix queries in tests.

### Added
- **`coralsnake qc`** — RNA-seq quality control from a genome-aligned BAM + a
  gene annotation, porting the *core* of rnaseqc 2 (getzlab): mapping / unique /
  duplicate rates, base mismatch, end 1/2 rates, the exonic / intronic /
  intergenic / ambiguous / intragenic read classification, high-quality rates,
  rRNA rate, sense rates, gene read counts, TPM and genes detected. It reuses
  coralsnake's `GeneModel` (GTF → genes/exons), `ruranges` vectorized interval
  overlap and `pysam`, so it needs only `-i <bam>` and `-g <gtf|reference>`. Writes
  `{sample}.metrics.tsv` (+ `gene_reads.tsv` / `gene_tpm.tsv` / `exon_reads.tsv`,
  and `fragmentSizes.txt` when paired reads are present). 3′ bias and
  fragment-size statistics are computed from the GTF exons + reads (no `--bed`
  needed); only per-gene/per-exon base coverage + CV, GC content (both need a
  FASTA) and the `--legacy` counting rules are left out.
- **`coralsnake reference`** — top-level command group for the built-in exon
  references: `reference list` (with download sizes), `reference download
  <ref|human|mouse|all>` (groups, streaming progress, atomic cache writes),
  and `reference export <ref> --table FILE --gtf FILE`, which converts a
  cached reference into the `prepare` annotation table (TSV) or a GTF.
  Exports round-trip the full reference schema, including re-derived codon
  positions (verified on both strands).
- **Linked genome FASTAs** — `reference genome <ref>` and
  `reference download <ref> --with-genome` fetch the genome sequence on
  demand from a verified upstream URL (`config.GENOME_URLS`; all 23 checked
  2026-09-02) instead of shipping it: genomes are far too large for the fixed
  `data` release (human ≈ 900 MB compressed / ~3 GB). The FASTA is streamed
  to `~/.cache/coralsnake/genomes/<ref>.fa`, decompressed, `.fa.fai`-indexed
  (pysam), and cross-checked against the reference's contig names (hard error
  on zero overlap, warning when contigs lack sequence). Note the BDGP6.32
  DNA is linked from Ensembl release-109 — the last release still on that
  assembly (release-110 moved D. melanogaster to BDGP6.46).
- **Reference names in the analysis tools** — `metagene -r` (existing),
  `liftover -a/--annotation-file`, `liftover -f/--faidx-file`,
  `annotate -g/--reference-gtf`, `annotate --annotation`,
  `annotate -f/--reference-transcript` and `motif -f/--fasta` now also accept
  a built-in reference name (e.g. `GRCh38`). The name resolves to the shared
  cached object: the parquet is auto-downloaded if missing, the table/GTF is
  derived and cached next to it (re-exported when the parquet is newer), and
  the genome FASTA is fetched via the link above. Explicit file paths keep
  working unchanged and take precedence over names.
- **v2 reference schema**: reference parquets now carry nullable
  `gene_name` / `gene_biotype` (extracted from the source GTF; null when the
  source lacks the attributes), in addition to the v1 core columns. The
  rebuilt set **replaces the `data` release in place** (single data
  release; the v1 assets were removed). `REFERENCE_SIZES_KB` in
  `coralsnake/config.py` tracks the current asset sizes.
- **`scripts/build_references.py --fetch`**: downloads missing source GTFs
  from the per-reference `source_url` recorded in `config.py` (all 23 URLs
  verified 2026-09-02 after the Ensembl release-116 upgrade: animals +
  *S. cerevisiae* on `ftp.ensembl.org`, plants + *S. pombe* on
  `ftp.ebi.ac.uk/ensemblgenomes` (Ensembl Genomes, frozen at r63), UCSC gene
  GTFs under `goldenPath/<asm>/bigZips/genes/` — the old `genes/` dirs and
  dated combined GTFs are gone).
- **`scripts/build_references.py`** — builds the built-in metagene reference
  parquets from source GTFs (driven by `coralsnake.config.BUILTIN_REFERENCES`,
  using `prepare_exon_ref` + ZSTD) and can publish them to a GitHub data
  release (`--publish`). See `scripts/README.md` for the fixed-release
  convention and source GTF locations.

### Deprecated
- `metagene --list`, `--download`, `--export-table`, `--export-gtf` are
  deprecated aliases for `coralsnake reference list/download/export` (still
  functional; they print a deprecation warning).
- The old UCSC source GTFs (dated combined files, e.g. `hg38.20221028.gtf.gz`)
  are no longer served by UCSC; the v2 UCSC references use the per-track
  `knownGene` (GENCODE) / curated `refGene` / `ncbiRefSeq` GTFs.

### Changed
- `load_reference` fails fast with an actionable message when the cached
  parquet is missing required schema columns (corrupt / incompatible file)
  instead of a cryptic `KeyError` deep in the analysis.
- `metagene --list` shows the approximate download size of each reference.

### Changed
- **Built-in reference data now hosted in this repo**: `coralsnake metagene
  --download` fetches from the `data` release of `y9c/coralsnake` instead of
  the no-longer-maintained `y9c/metagene` repo. File contents are byte-identical
  to the previous release (SHA-256 verified at migration).

### Added
- **`logo --matrix FILE`**: export the position × base score matrix as a TSV
  (rows = motif positions, columns = `A C G T U` + any other symbol present,
  values = per-base score from `Mlogo.scores`). Machine-readable interchange for
  downstream tools/report renderers; the figure is now optional, and matplotlib
  is no longer required when only the matrix is requested.
- **`metagene --export-profile FILE`**: write the metagene profile matrix TSV
  (`feature_type`, `feature_midpoint`, `count_*`) for downstream tools; the
  profile is computed whenever any of `-o`, `-s`, `-p` or `--export-profile` is
  requested (previously `-o` was mandatory).

### Performance
- **Faster `metagene` with much lower peak memory**: the best transcript per
  gene is resolved once from the (small) reference instead of sorting the whole
  expanded site × transcript frame to pick it, and a no-op framewise window
  pass in profile normalization was removed. Output is verified identical.

### Fixed
- `metagene` no longer crashes with `arithmetic on dtypes str and dyn int is
  not allowed` when the site coordinate column is inferred as text (e.g. a
  header row read as data, or a stray non-numeric entry): the coordinate is
  cast to `Int64` before deriving the start position.
- `metagene`/`liftover` no longer crash with `'starts2' must be integer-like,
  got float64` when a site coordinate failed to parse: such sites are excluded
  from the overlap search but still returned in the output as unmapped.

### Fixed (0.2.5 audit round)
- `metagene` no longer aborts when no site matches the reference (all-intergenic
  / empty overlap): those sites are returned as unmapped instead of raising.
- `metagene --region cds|5utr|3utr` no longer labels intergenic (unmapped) sites
  as CDS, and derives gene splits from the full gene population rather than the
  region-filtered subset.
- `metagene` weighted profiles no longer crash with `mul not supported for
  dtypes str and str` when a `-w` score column is read as text; score columns
  are now always cast to numeric.
- QC library complexity no longer under-reports (~5.7x) for high-unique
  libraries.
- Metagene binning no longer drops the right-edge bin (`1.0`).
- 3′ bias no longer reads a negative slice when `--bias-window > --bias-offset`.
- `liftover --table` no longer crashes on a blank/non-numeric position row
  (it is returned unmapped).
- `logo` no longer raises `KeyError` for non-IUPAC bases; `annot` uses int64
  coordinates; `reference export` emits 5′→3′ `exon_number` on minus strand.

### Performance
- **`metagene` overlap search now runs only against best-transcript exons**
  (the best transcript per gene is a reference-level property), eliminating the
  site × isoform blow-up. Peak memory at scale is down ~40% and the output is
  unchanged.

### Fixed (0.2.6)
- `load_sites` (metagene/liftover inputs) reads header files robustly: columns
  are read as strings so a non-meta column with heterogeneous values (e.g. a
  semicolon-joined gene position like `114;14`) can no longer abort the run
  with a `ComputeError`.
- `normalize_positions` no longer yields `NaN` (and thus an empty profile) on
  a zero-length 5′UTR/CDS/3′UTR (division-by-zero guarded), e.g. when a
  transcript ends exactly at its stop codon.

### Changed
- **Refined `metagene -p` plot**: a single-panel metagene with region shading,
  an area fill and a centred gene-feature schematic under the x-axis
  (whole gene = narrow bar, CDS = wider bar, `CDS` labelled in white), with the
  tick labels and axis label below it.

## [Unreleased] (cont.) — `refine` command (from PR #2, reworked)

New `coralsnake refine` command (genome FASTA + GTF cleaning before `prepare`),
contributed by Zonggui Chen and reworked onto the package infrastructure:

- **Attribute parsing reuses the hardened `gtf2tx.parse_gtf_annot`** (handles
  quoted `;` inside values and a missing trailing `;`) instead of a hand-rolled
  parser.- **Codon/UTR features are preserved** (the PR dropped start/stop_codon and UTR
  rows, which would have broken `metagene` gene splits and `annotate` CDS
  effects).
- **Indexing via pysam** (`faidx`, `tabix_compress`/`tabix_index`) — no external
  samtools/bgzip/tabix on PATH, no `shell=True`.
- Crashes fixed: exon-only genes, CDS without a containing exon, and the empty
  default `name` (which produced hidden dotfile outputs).
- `refine` validates that at least one of `--fasta-file`/`--gtf-file` is given.
- Verified end-to-end: refining the yeast R64 GTF keeps all 145/145 codons and
  feeds `prepare --with-codon` correctly.

### New: shared `GeneModel` object (`coralsnake.genemodel`)

One object models one annotated genome (GTF/GFF3-style attributes): every
feature row is parsed once, kept losslessly, and grouped under its gene and
transcript (1-based GTF coordinates + 0-based span helpers). It is the single
source of truth for how coralsnake reads and writes gene annotations:

- `gtf2tx.read_gtf` (`prepare`) now consumes `GeneModel.iter_rows()` — the
  attribute regexes, comment handling and malformed-line rules live in one
  place; per-row ranking / biotype / GFF-Parent decisions are unchanged
  (`genegroup` and `prepare` output are byte-identical).
- `refine` is rebuilt on the object (load → mutate → `write_gtf` with sort +
  bgzip/tabix). The metagene/annotate path keeps its fast cached Polars loader.

Compatibility guarantees for the built-in tools:

- **Biotype aliases**: refined GTFs emit both `gene_type`/`transcript_type`
  (GENCODE) and `gene_biotype`/`transcript_biotype` (Ensembl), so
  `prepare --with-biotype / --filter-biotype` work on GENCODE-style inputs.
- **Canonical transcripts are tagged** `Ensembl_canonical` (plus `is_canonical`),
  so `prepare`'s ranking picks the transcript `refine` selected.
- Verified numerically identical for metagene/annotate: `prepare_exon_ref` on the
  original R64 GTF vs the refined one agrees on all 218 exon rows (coordinates,
  exon numbers, transcript offsets, codon positions, levels).

## [Unreleased]

### ⚠ Behavior change: `annotate` / `effect` input positions are now 1-based
- The fused `annotate` (GTF mode) and legacy `effect` commands interpreted the
  input `Pos` as **0-based**, while `motif`, `annot`, metagene 3-column mode,
  and `annotate --annotation` (table mode) all use the package-wide **1-based**
  site convention. `annotate`/`effect` now convert 1-based input positions at
  the boundary, so all site inputs behave identically. (This also fixes every
  coordinate-dependent output of the GTF mode — region, codon, motif, distance
  to splice — being shifted one base downstream for real inputs.)

### Performance
- **`annotate` (GTF mode) ~95× faster**: the per-site overlap used a Python
  bisect + linear scan over every gene-body span on the chromosome; it now
  uses chunked (50k-site) `ruranges` batch overlap, with the classifier running
  only on true overlaps. Output schema/order/tie-break unchanged.
- **`motif` batches FASTA access**: sites are grouped per chromosome and read
  through a sorted sliding 4 Mb window instead of one faidx seek per site
  (large win on big genomes); output order preserved.

### Bug fixes (all regression-tested)
- **`liftover -d g2t`**: reads on `-` transcripts now have SEQ/QUAL
  reverse-complemented (SEQ is stored reference-forward per the SAM spec — the
  previous output mismatched the transcript reference base-by-base);
  cross-chromosome transcript assignment fixed (a read on chrX could be mapped
  onto a chr1 transcript whose coordinates overlapped); mate position is
  remapped for paired reads when possible; CIGAR `P` op handled; stale `SA`/`XC`
  tags dropped.
- **`liftover -d t2g`**: CIGAR `=`/`X` (and `P`) ops now consume the reference
  (intron N's were missing → coordinates corrupted); `transcript_pos == length`
  boundary raises the intended `ValueError` and malformed reads are demoted to
  unmapped instead of aborting the run; mate position remapped (exact for `+`,
  approximated within one read length for `-`); `SA`/`XA` tags dropped.
- **`prepare`**: `--with-codon` now works for standard (Ensembl/GENCODE) GTFs
  whose codon lines lack `exon_number`; exon spans in the output table are now
  always in 5'→3' order (previously they flipped with `--seq-file`, corrupting
  minus-strand `transcript_pos` in `annot`/table mode).
- **metagene/GTF engine**: exon local offsets are correct even when a GTF lists
  exons out of transcript order (was: wrong/negative `Start_exon` for `-`
  genes); GTFs without codon features or `exon_number` no longer crash;
  `--weight-names` now tracks the renamed weight columns (was: profile computed
  on the wrong column); default `-m 1,2,3,6` auto-falls back to `1,2,3` for
  3-column site files; friendly errors for out-of-range `-m`/`-w` and `--bins
  <= 0`; warning when no sites have CDS coordinates.
- **`annotate`**: the stop codon's 3 bases are CDS (were partially 3'UTR, with
  the codon itself dropped from the CDS slice); placeholder `.`/`N` ref/alt no
  longer fabricate variant effects; equal-length multi-base changes are
  `ComplexSubstitution` (not `InFrameIndel`); untranslatable codons (gaps) are
  no longer mislabeled `Silent`; table mode emits uniform 16-field rows, no
  longer leaks the first data row into the header, and skips malformed rows;
  `--columns` lacking chrom/pos errors up front; stale `.pickle` annotation
  caches are re-parsed (mtime check); `effect` handles empty input / malformed
  rows; the deprecated `annot`/`effect` commands now print a runtime warning.
- **`io.load_sites`**: inputs with a header column named exactly
  `Chromosome`/`Start`/`End`/`Strand` no longer crash; `map_to_local` empty
  results keep the full column schema; reference downloads are atomic
  (temp file + rename, no more corrupted caches).
- **`motif`**: a site beyond the contig end yields an all-`N` motif instead of
  crashing the run; unknown chromosome names raise a clear error.
- **`overlap`**: duplicate input rows (same coordinates, different weights) are
  no longer collapsed; `type_ratios` length is validated.
- **`logo`**: non-ASCII motifs raise a clear error; import order fixed (ruff
  E402).
- **`seqops.c`**: `batch_base_conversion` validates list items (non-str items
  raised `SystemError`).
- **Verified NOT bugs** (audited, locked in by tests): minus-strand
  sequence/CIGAR/MD handling in `t2g` (matches the SAM convention, confirmed by
  samtools mpileup), the g2t reference walk direction, the gap-gap mask in
  `genegroup` (pyfamsa yields int arrays), the weighted-logo IC formula
  (inherited from `motiflogo`).

## [0.0.222] - 2026-08-31

### Architecture: `map` removed — N-color mapping lives in `prismalign`
- **`coralsnake map` is removed.** The two-color (and N-color) nucleotide-
  conversion mapping engine has moved out of both coralsnake *and* bwamem into
  a new dedicated package, **`prismalign`** (2-color MK/KM, 3-nt BS/SLAM/A2G and
  custom N-channel schemes), which uses **pluggable alignment backends** —
  `bwamem` (BWA-MEM), a pure-Python reference backend, and `mappy` (minimap2).
  bwamem itself is kept **light** (a thin BWA-MEM binding; its earlier color
  addition was reverted).
- **identity**: coralsnake is now the exon-aware RNA pipeline — `prepare`,
  `liftover` (both directions; splicing/joining), `annotate`, `metagene`,
  `variant`. README / DESIGN / metadata updated.

### CLI: `gbam2tbam` fused into `liftover`
- **`coralsnake gbam2tbam` is removed** — the g2t direction is now
  `coralsnake liftover --direction g2t`. `gbam2tbam.py` stays as the internal
  g2t implementation; `liftover` is the single BAM-conversion command
  (`-d t2g` transcript→genome, `-d g2t` genome→transcript).
- **Docs cleaned up**: the deprecated `annot`/`effect` commands are no longer
  documented (`annotate` is the one annotation tool); CLI/API/architecture
  pages now match the current command set, and an ASCII overview diagram was
  added to README + docs index.

### Speed (C)
- **`seqops.c` gains `reverse_md`** — a C kernel reversing MD:Z tags on `-`
  strand reads during `tbam2gbam` (pure-Python regex fallback kept). Tested 1:1
  against the Python implementation across deletion/mismatch/merge cases.
- **removed dead `mk_conversion`/`km_conversion` helpers** from `utils.py`
  (they called a non-existent `seqops.base_conversion`; unused).

## [0.0.221] - 2026-08-28

### Speed
- **`annotate` variant-effect path now caches each transcript's spliced sequence
  per run** (previously every site re-fetched/re-assembled the FASTA sequence of
  its transcript). With many sites in one gene this is a large speedup
  (benchmark: 20,000 sites in a single gene + FASTA in ~0.16 s).

### Stability
- **`annotate` skips malformed input rows instead of aborting**: a row with a
  missing chromosome/position column or a non-integer position is now skipped
  and processing continues (previously it aborted the whole run with a
  `ValueError`).

## [0.0.220] - 2026-08-28

### Added / fixed
- **`gbam2tbam` now handles reference deletions (`D`)** (the last previously-
  skipped case): exonic `D` bases are mapped to transcript positions and emitted
  as `D` on the transcript. Added an exact `-`-strand orientation proof (a real
  reverse-on-genome read, flag 0x10, comes out forward on the transcript, 0x00,
  at the correct coords). Also added exact internal-soft-clip/insertion and
  intron-dipping tests.
- **Randomized property/fuzz tests** (`tests/test_properties.py`): seeded
  invariants over thousands of cases for `motif` (length/center/content vs an
  independent reference), `gbam2tbam.remap_read` (any produced read is
  structurally valid: query length == M+I+S, in-bounds) on both strands, and
  `_assemble_cigar` (length + reference-span invariants).
- **Verified the built-in-reference download URLs resolve** (they point at the
  `y9c/metagene` release assets, which serve the parquet files correctly - no
  change needed).

## [0.0.219] - 2026-08-27

### Fixed / improved
- **`gbam2tbam` read-completeness**: previously it silently dropped any read
  whose CIGAR had a soft-clip/insertion in the middle, or whose M blocks ran
  into an intron. It now walks the full CIGAR and converts these correctly:
  internal soft-clips become `S`, insertions become `I`, and M bases that fall
  in an intron are soft-clipped (so such reads are no longer lost). Works on
  both strands; every output is validated (query length == M+I+S, in-bounds).
  Reads containing a reference deletion (`D`) are still conservatively skipped
  (rare, and not yet remapped). 5 new regression tests.

## [0.0.218] - 2026-08-27

### Fixed (found by a full code re-read)
- **`metagene` options were silently ignored**: `--region`, `--normalize`,
  `--score-transform`, and `--weight-names` were accepted and documented but did
  nothing. They are now implemented: `--region` filters to the chosen gene
  region before profiling; `--normalize` scales each site's weight by its
  transcript length; `--score-transform log2|log10` transforms weight columns;
  `--weight-names` renames the weight columns (so the binned output uses those
  names). Defaults preserve previous behaviour.
- **`mapping` report**: the paired-end "Aligned discordantly 1 time" line was a
  hardcoded `0 (0.02%)` and unpaired/paired line-label semantics were off; the
  report no longer hardcodes a bogus percentage.
- **`mapping` output BAM compression threads** were hardcoded to `4` regardless
  of `--threads`; now uses the requested thread count.
- **`download` `--list` count** of downloaded references counted every `.parquet`
  in the cache dir; now counts only the built-in references present.

## [0.0.217] - 2026-08-27

### Performance
- **`gbam2tbam` is now parallel**: `--threads > 1` uses a `ProcessPoolExecutor`
  like `tbam2gbam` (previously the thread count only affected sorting, so the
  conversion itself ran single-threaded). Also fixed a bug where genome-aligned
  reads were deserialized inside workers against the *transcript* header
  (which broke reference resolution and silently dropped reads); workers now
  deserialize with the correct genome header.
- **`annotate` streams input** instead of `readlines()`-ing the whole file
  (much lower memory on large variant sets), and uses a sorted gene-body
  interval index per chromosome so each site is looked up with `bisect` rather
  than scanning every transcript on the chromosome.

## [0.0.216] - 2026-08-27

### Changed
- **`liftover` is now bidirectional**: `--direction t2g` (transcript -> genome,
  default) or `g2t` (genome -> transcript). `tbam2gbam` and `gbam2tbam` remain
  as clear single-direction convenience commands; the previous duplicate
  `liftover`/`tbam2gbam` help text is now distinct.
- **`annotate` true intronic detection**: a site lying inside a gene's
  transcribed span (between its first and last exon) but not in an exon is now
  classified **Intronic** (assigned to its gene) instead of **Intergenic**.
  Previously intronic detection only fired for positions that were exonic in one
  overlapping transcript yet intronic in another.
- **Comprehensive synthetic-data test suite** (`tests/synthetic_data.py` +
  `tests/test_synthetic_pipeline.py`, 14 integration tests): a small
  hand-computable genome/GTF validates prepare (`--with-txpos`/`--with-codon`),
  annotate (both strands, 5'UTR/CDS/3'UTR/Intronic/Intergenic/Noncoding,
  variant effect with exact codons), motif boundary cases, gbam2tbam, liftover
  direction selection, map_to_local, coordinate and logo - all against exact
  expected values.

## [0.0.215] - 2026-08-27

### Added
- **`gbam2tbam`** (`coralsnake/gbam2tbam.py`, new CLI command): inverse of
  `liftover`/`tbam2gbam` - remaps a genome-aligned BAM onto transcript
  references. Clips reads to exons, maps to 5'->3' transcript coordinates,
  joins spliced reads contiguously (adjacent exons), ref-skips skipped exonic
  gaps, and flips strand flags for `-` transcripts. Reads with internal
  insertions/deletions or M-blocks extending into introns are safely skipped
  rather than emitting an invalid alignment.
- **`tbam2gbam`** is now its own CLI command (alongside the `liftover` alias).
- **`annotate --annotation <table>`**: fast precomputed-table mode (subsumes
  `annot`). `annotate` is now the single annotation tool - GTF mode
  (region + gene/transcript/pos + variant effect) and table mode share one
  engine.
- **CLI help**: `annot`/`effect` moved to a `Deprecated (use annotate)` panel;
  `tbam2gbam`/`gbam2tbam` added to `Read Mapping`.

## [0.0.214] - 2026-08-27

### Added
- **`coralsnake annotate`** (`coralsnake/annotate.py`): the **single annotation
  tool** merging `annot` + `effect`. One fixed schema (`gene_id transcript_id
  transcript_pos region gene_pos transcript_strand mut_type transcript_motif
  coding_pos codon_ref aa_pos aa_ref distance2splice`) from one GTF-based
  engine: labels a bare site with gene/transcript/position + region (no FASTA
  needed) and - with a genome FASTA + ref/alt - the full variant effect; also
  distinguishes **intronic** from **intergenic**. (`--annotation` table mode
  was added in 0.0.215.)
- **Grouped, coloured CLI help**: `COMMAND_GROUPS` organises commands into
  named panels (`Read Mapping`, `Site & Variant Annotation`, `Genomic Analysis`,
  `Visualization`).

### Fixed
- **Bogus `Error: 0` panel on subcommand `--help`**: `click.exceptions.Exit`
  (subclass of `RuntimeError`, raised by `--help`/`--version`) was being caught
  by `CoralsnakeGroup.invoke` and rendered as a fake error. `Exit`/`Abort` now
  propagate untouched; only genuine `ValueError`/`RuntimeError` are converted.
  (`CoralsnakeGroup` also now subclasses `rich_click.RichGroup`, restoring the
  styled help.)
- **`motif` boundary off-by-one** (`motif.get_motif`): for sites near the end of
  a chromosome the motif was one base too short (right-overhang) and misplaced
  the site base (both-overhang). Rewritten with a single clamp-and-pad formula;
  verified against an independent property check across **864 cases** (all
  positions x lpad x rpad x strand) - the old code failed 604, the fix passes
  all. Interior / left-overhang behaviour is byte-identical to before.
- **`prepare --with-txpos` minus-strand span** (`Transcript.to_tsv`): emitted an
  inverted `start > end` span for `-`-strand multi-exon genes. `transcript_start`
  / `transcript_end` are now always the genomic bounding box
  `[min_exon_start+1, max_exon_end]` for both strands.
- **`Mlogo` NaN weights leaked NaN scores** (`logo.__init__`): the min-shift was
  recomputed from the original (NaN-containing) weights array, defeating the
  `nan_to_num`. The shift now uses the cleaned array.
- **`liftover --sort` crashed on absolute output paths**: the temporary sort
  file was derived from the output basename and broke when the path contained a
  directory. Now uses `tempfile.mkstemp` in the target directory (with cleanup).
- **`overlap.annotate_with_features`**: fixed undefined `input_strands` /
  `feature_strands` in the `by_strand` branch, and the `keep_all=False` column
  selection that always expected a `Name` column (now gated on `annot_name`).
- **Experimental tests** (`tests/experimental/*`) no longer crash at collection
  when the benchmark data is absent; they skip cleanly.
- Dropped unused imports (`annotate._to_rna`, `gtf.numpy`, `gtf.ensure_dir`).

## [0.0.213] - 2026-08-26

### Changed
- **Unified error handling**: library functions raise (`ValueError`/`RuntimeError`)
  instead of `sys.exit`; the CLI (via a custom `CoralsnakeGroup`) surfaces these
  as concise `click.ClickException` messages instead of tracebacks.
- **ruranges group-ID helper**: `utils.interval_groups()` now centralises the
  repeated string-label → `uint32` group mapping used by `annotation`,
  `map_to_local`, `overlap` and `gtf` (fully vectorized via
  `np.unique(return_inverse=True)`).
- **`effect` classifier**: `_refine_cds_effect` now detects **synonymous**
  (same-amino-acid) substitutions as `Silent`.
- **`download`**: replaced raw `print()`/`input()` + ANSI `Colors` with the
  rich `Console` (stderr) used elsewhere.
- Removed dead code (`print_analysis_summary` + its module-level logger
  side-effect, `gtf.py` demo `__main__`), de-duplicated the annotation-flattening
  block in `tbam2gbam` into `_flatten_annotation`, and fixed the `liftover` help
  text.
- Version → 0.0.213.

## [0.0.212] - 2026-08-26

### Added
- **`motif`, `coordinate`, `effect`** top-level commands: the standalone `variant`
  package fused into coralsnake, with the old buggy dependencies removed:
  - `motif` — strand-aware motif fetch (pyfaidx → **pysam.FastaFile**).
  - `coordinate` — chromosome-name mapping (urllib3 → **stdlib urllib**).
  - `effect` — variant effect classification as a pure-Python classifier built
    on coralsnake's GTF/CDS machinery (pyensembl+varcode removed).
- Flat modules `coralsnake/motif.py`, `coordinate.py`, `effect.py` (with
  `Site`/`Annot`, IUPAC/CODON_TABLE and effect ordering in `effect.py`).
- Tests: `test_variant` (10 tests) covering constants, motif, coordinate,
  effect.

### Changed
- Version → 0.0.212; the fused commands read/write gzip and `-` (stdin/stdout)
  via `xopen`; progress logs go to stderr so piped stdout stays clean.
- **Flattened the `metagene/` subpackage** into flat top-level modules
  (`gtf.py`, `io.py`, `annotation.py`, `map_to_local.py`, `overlap.py`,
  `plotting.py`, `download.py`, `config.py`); `metagene/utils.py` was merged
  into `utils.py`. `coralsnake.metagene.X` → `coralsnake.X`.
- Merged shared helpers: the three metagene CSV click converters → one
  `_parse_csv`; `logo._require_plotting` + `plotting._require_plotting` →
  `utils.require_plotting`; `gbam2tbam` annotation flattening de-duplicated.
- Removed dead code (`gtf.py` demo `__main__`, unused `print_analysis_summary`
  and its module-level logger side-effect); fixed the `liftover` help text.
- Docs: added `docs/variant.md`, updated architecture/DESIGN/README/CLI/API
  docs to reflect the fused top-level commands and the flattened layout.

## [0.0.211] - 2026-08-26

### Added
- **`coralsnake metagene`** subcommand: full migration of the standalone
  `metagene` package into coralsnake, exposing metagene profiling
  (load_sites / load_gtf / map_to_transcripts / normalize_positions /
  map_to_local / overlap stats) plus optional plotting.
- **`coralsnake logo`** subcommand: DNA/RNA sequence-logo plotting, migrated
  from the standalone `motiflogo` package.
- `coralsnake/metagene` subpackage with the complete migrated metagene API.
- Optional `plot` extra (`coralsnake[plot]`) for matplotlib-based
  visualizations; the base install stays light (lazy imports raise a helpful
  error if matplotlib is missing).
- Tests: `test_metagene`, `test_map_to_local`, `test_logo`,
  `test_metagene_perf` (20+ tests).

### Changed
- **Dependencies upgraded** (`uv.lock`): `bwamem 0.0.52 -> 0.0.56`,
  `ruranges 0.1.1 -> 0.2.7`; added `polars>=1.30.0` as a runtime dependency.
  Verified behavior is identical across the upgrade (full suite + byte-identical
  `annot`/mapping output).
- **Performance**: `map_to_transcripts` now uses a vectorized sort +
  `group_by().first()` instead of a `group_by().map_groups()` Python apply
  (~20× faster, identical output). `map_to_local` uses
  `ruranges.numpy.group_cumsum` for strand-aware cumulative offsets
  (~7× faster, identical output).
- `Mlogo` score-matrix builder rewritten with vectorized numpy (`bincount` +
  codepoint lookup); also fixes a `0·log2(0)` NaN edge case in the 2-bit path.
- Switched `ruranges.overlaps` calls to the modern `ruranges.numpy.overlaps`
  API.
- **Code cleanup**: removed all dead imports / unused variables across the
  package (`ruff` clean).

## [0.0.210] - 2026-08-26

### Fixed
- Liftover: avoid negative intron CIGAR when lifting over overlapping/adjacent
  exons; fallback for gene ID when exactly one transcript exists.
