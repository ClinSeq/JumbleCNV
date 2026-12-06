# JumbleCNV counts files: schema and compatibility contract

Schema version 1 (JumbleCNV 0.7). A counts file holds the per-bin read counts of one sample. Files written by every
released version stay readable and give identical results; `read_counts()` brings each historical shape to the current
one without changing a count, and `check_counts()` reports what it finds.

## The counts object (`.counts.RDS`)

A named list. Fields marked "always" exist in every released version; the rest are optional.

| field | since | content |
|---|---|---|
| `ranges` | always | `GRanges` of bins, one per count; target bins (200 bp, from the BED) and background bins (1 Mb, or the remaining gap when shorter) for a panel, or fixed-width bins for whole genome |
| `count` | always | midpoint count of the pairs per bin, for template lengths up to 1,000 (see "The kind of count") |
| `count_short` | always | the same for pairs with template length ≤ 150 |
| `count_medium` | 0.4 | the same for pairs with template length ≤ 300; when it is absent, `build_reference()` and `run_jumble()` stop if long fragments are excluded (`exclude_long_fragments`) |
| `count_all` | legacy | an alias for the all-pairs count in some files; carried through when present |
| `chromlength` | early | named numeric: chromosome lengths from the BAM header |
| `input_bam_file` | early | the BAM the counts came from (path or basename) |
| `target_bed_file` | early | the panel BED (path or basename); absent or `NULL` means whole genome |
| `bed` | 0.5 | `data.table` of the BED rows (`target`, `bed_name`, `chromosome`, `start`, `end`), with `start` and `end` as the BED file states them |
| `genome` | 0.5 | `"hg19"` or `"hg38"`, detected from the chromosome 1 length |
| `flag` | 0.5 | the `filteredFlag` value passed to the counter (2816); `fragment_midpoint` only |
| `date_count` | early | timestamp of counting; informational |
| `count_source` | 1 | the kind of count, `"fragment_midpoint_inward"` or `"fragment_midpoint"`; absent means `"fragment_midpoint"` |
| `counts_schema_version` | 1 | `"1"`; absent means a legacy file |

Chromosome names in `ranges` follow the BAM (`1` or `chr1`); `read_counts()` converts them to the reference's style.
`generate_counts()` writes the names in `chromlength` and `bed` without the `chr` prefix.

### Known artifacts of early files, repaired on reading

- Exact-duplicate bins: kept once.
- Phantom background bins (a 1 Mb background grid overlapping
  target regions): recognized by overlap with target bins and removed by their start offset modulo 1 Mb per chromosome.
- Bin order differing from the reference: bins are matched to the reference by exact range equality and reordered. A
  reference bin without a match is an error, never a silent gap.

## The kind of count: `count_source`

Two kinds exist. `fragment_midpoint_inward` is what `generate_counts()` writes unless asked otherwise.
`fragment_midpoint` is the kind of every file that names none, and is written with
`count_source = "fragment_midpoint"`. They differ in which BAM records stand for a fragment (rules 1 and 2) and share
rules 3 to 7. `count_fragment_midpoints()` implements both; `tests/testthat/test-counting-inward.R` and
`tests/testthat/test-counting.R` pin the rule tables and, for `fragment_midpoint` when bamsignals is installed, the
equality with `bamsignals::bamCount(paired.end = "midpoint", mapq = 20, filteredFlag = 2816)`. Any tool claiming to
produce a kind of count must satisfy its rules bin for bin.

`fragment_midpoint_inward`:

1. A BAM record is a candidate when it is paired (bit 1) and first in pair (64), the read and its mate are mapped
   (bits 4 and 8 not set), and it is neither secondary (256) nor supplementary (2048). The proper-pair bit (2) is
   not read. The mate record is never consulted; a first-in-pair record without its mate is counted, a mate record
   alone is not. Duplicate (1024) and QC-fail (512) pairs are counted like any other pair.
2. A candidate is dropped unless its mate is on the same chromosome (RNEXT), the read and its mate are on opposite
   strands (bits 16 and 32 differ) and they face each other: TLEN is positive for a forward-strand record and
   negative for a reverse-strand record. A record with TLEN 0 is dropped.

`fragment_midpoint`:

1. A BAM record is a candidate when its flag has the proper-pair bit (2) and the first-in-pair bit (64) set. The mate
   record is never consulted; a first-in-pair record without its mate is counted, a mate record alone is not. A
   record whose mate is unmapped (bit 8) has TLEN 0 by the SAM specification and is counted at its own position when
   it carries bits 2 and 64.
2. A candidate is dropped when all bits of 2816 (512 QC-fail, 256 secondary, 2048 supplementary) are set at once in
   its flag. Duplicate (1024) and QC-fail (512) pairs are therefore counted like any other pair, and so are secondary
   or supplementary records that carry bits 2 and 64; the mask excludes nothing that occurs in practice.

Both kinds:

3. A candidate is dropped when its mapping quality is below 20; 255 ("unavailable") passes. The mate's quality is
   irrelevant.
4. `|TLEN|` must lie within the window, bounds inclusive: `count` 0 to 1000, `count_short` 0 to 150, `count_medium` 0
   to 300. A pair with `|TLEN| > 1000` is in no count.
5. The fragment start is the record's leftmost aligned position when the record is on the forward strand (whatever
   the sign of TLEN), and `alignment end - |TLEN| + 1` when it is on the reverse strand, the alignment end being the
   last reference base covered by the CIGAR (deletions and skips count, soft clips do not).
6. The midpoint is `start + floor(|TLEN| / 2)`, moved one base to the left when the record is on the reverse strand
   and `|TLEN|` is even.
7. The pair is counted in every bin whose range contains the midpoint, whether or not the read overlaps the bin. Bins
   may overlap or be unordered; a bin on a sequence absent from the BAM header is an error.

A counter that excludes duplicates, or counts per-base coverage from a depth track, produces a different kind of count
and must carry another `count_source`. A reference is built from one kind only, `read_counts()` refuses counts
whose kind differs from the reference's, and `run_jumble()` counts a BAM file as its reference's kind.

## Bin definition

The bins of a panel follow from the BED and the chromosome lengths (`create_target_bins`, `create_background_bins`);
whole-genome bins from the chromosome lengths and a bin size (`create_wgs_bins`: bins from each chromosome's first base, the last ending at least one and less than two bin lengths before its end). These are frozen.
`bin_definition_digest()` gives a bin set's md5: of one line per bin, `chromosome<TAB>start<TAB>end` ended by a line feed, as UTF-8 bytes. It is recorded in the TSV format and usable in any manifest.

## The TSV format (`.counts.tsv`, `.counts.tsv.gz`)

Pipeline-neutral and readable by any tool; written by `write_counts_tsv()`, read by `read_counts()`.

```
#jumble_counts_tsv=1
#counts_schema_version=1
#count_source=fragment_midpoint
#genome=hg19
#flag=2816
#target_bed_file=panel.bed
#input_bam_file=sample.bam
#chromlength=1:249250621,2:243199373
#bin_definition_md5=<md5 of chromosome, start, end per bin>
#target=1<TAB>17345217<TAB>17345320<TAB>SDHB        (one line per BED row; optional)
chromosome<TAB>start<TAB>end<TAB>count<TAB>count_short<TAB>count_medium
1<TAB>17344875<TAB>17345074<TAB>81<TAB>27<TAB>80
```

Bin coordinates are 1-based closed, as in the `GRanges`; `#target` lines hold the `bed` rows, with start and end as
the BED file states them. `count_medium` and `count_all` columns are present when the object has them.

## Compatibility statement (0.7)

Every counts file written by any released JumbleCNV version is read by `read_counts()` and gives results identical to
the same file read by that version. No field is removed or renamed; `count_source` and `counts_schema_version`
take their defaults when absent. References remain cheap to rebuild from counts files and are not themselves a
compatibility promise beyond the annotation layer (`annotation_reference.R`).
