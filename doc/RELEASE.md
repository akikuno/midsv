<!-- TEMPLATE
# v0.0.0 (yyyy-mm-dd)
## 💥 Breaking
## 📝 Documentation
## 🚀 Performance
## 🌟 New Features
## 🐛 Bug Fixes
## 🔧 Maintenance
## ⛔️ Deprecated
+ commitMessage. Issue #XX [[Commit Detail](https://github.com/akikuno/DAJIN2/commit/xxxxx)]
-->

<!-- ############################################################# # -->

# v0.14.0 (2026-12-25)

## 💥 Breaking

- `midsv.io.write_vcf` now outputs VCFv4.3. `POS` and `REF` of insertions, deletions, and inversions are those of the preceding base (or the following base when the event starts at the first base), meta-information lines are written, consecutive insertions and deletions become a single record (`TYPE=DELINS`), `SVLEN` is written only for `<INS>` and `<DEL>`, and special characters in `INFO` are percent-encoded. `=N` at either end is no longer reported as a deletion because these bases were not sequenced. N in the read is not reported as a deletion when `QSCORE` is included.

## 🐛 Bug Fixes

- Split alignments are now merged using their positions on the read. Previously, they were merged using matching tags, which caused the following problems. Clips (`S` or `H`) in CIGAR are required to know the positions.
  - Bases that match by chance at a junction were removed although the alignments shared no read bases.
  - Read bases aligned to two positions by microhomology remained duplicated when a sequencing error was included.
  - A read with an inversion was discarded, or a base was lost, when the alignments overlapped on the reference.
  - Only a part of a read with a large insertion or duplication was retained, because the sequences of overlapping alignments were compared at wrong positions, and the rightmost alignment was regarded as the longest.
- Read bases are no longer used twice when an alignment lies within another alignment on the read. A read that consists of two molecules (concatemer) is described as a single molecule when the two alignments cover almost the same region of the reference. A tandem duplication within 30 bases of an end of the reference cannot be distinguished from a concatemer when the two alignments overlap by 90% or more.
- The read bases between split alignments are described as an insertion. Previously, inserted bases at the junction of a deletion were lost.
- Secondary alignments, and alignments to different references, are no longer merged into one record.
- N in the read now has its quality score instead of `-1` in `QSCORE`. Fix quality scores that were shifted after N in the read, or when an alignment has both hard and soft clips.
- Read names that contain commas are no longer changed.
- Accept `=` and `X` in CIGAR, secondary alignments without a cs tag, `@SQ` fields in any order, and alignments that end with an insertion. The inserted bases after the last aligned base are not included in MIDSV because they have no base to be anchored.

## 🚀 Performance

- Read SAM files line by line instead of loading the whole file into memory.


-------------------------------------------------------------

# Past Releases

<details>
<summary> v0.13.1 (2026-01-07) </summary>

## 🌟 New Features

- Add `midsv.formatter.revcomp` to generate the reverse complement of a MIDSV string, including insertions with anchors moved to the new position and proper handling of substitution tokens.
- Add `END` to the INFO field for deletion records in `midsv.io.write_vcf` when `TYPE=DEL` or `SVTYPE=DEL`, computed from `POS` and `SVLEN` for clearer interval representation.

</details>

<!-- <details>
<summary> v0.X.X (2024-MM-DD) </summary>

</details> -->

<details>
<summary> v0.13.0 (2025-12-06) </summary>

## 🌟 New Features

- Add `midsv.io.write_vcf` to export MIDSV outputs as VCF supporting insertion, deletion, substitution, large insertion, large deletion, and inversion.

## 📝 Documentation

- Document VCF export usage and supported variant types in README.

</details>


<details>
<summary> v0.12.1 (2025-12-05) </summary>

## 🐛 Bug Fixes

- Pass keep through transform to preserve requested fields such as FLAG

</details>

<details>
<summary> v0.12.0 (2025-12-05) </summary>

## 💥 Breaking

+ `main.transform` now requires `path_sam: Path | str`; the old API that accepted a SAM iterator is removed.

+ Output dictionaries from `main.transform` now expose `MIDSV` (formerly `CSSPLIT`), so callers must read `MIDSV`.

+ Reference Ns are always emitted as `=N`/`=n`.

## 🔧 Maintenance

+ Documentation refreshed to outline the breaking changes and differences from v0.11.x.

</details>


<details>
<summary> v0.11.1 (2024-12-20) </summary>

## 🔧 Maintenance

+ Replace setup.py to pyproject.toml. Issue #4 [[Commit Detail](https://github.com/akikuno/DAJIN2/commit/16b861ac3851f70e02e7c6565280caff7b1f63b7)]

+ Resolve the errors of testing. Issue #5 [[Commit Detail](https://github.com/akikuno/DAJIN2/commit/c85694ebeb093c2d2d9febb373d745420310edb7)]

</details>
