from __future__ import annotations

import re
from collections.abc import Iterator
from itertools import groupby

###########################################################
# Format headers and alignments
###########################################################


def extract_sqheaders(sam: list[list[str]] | Iterator[list[str]]) -> dict[str, int]:
    """Extract SN (Reference sequence name) and LN (Reference sequence length) from SQ header

    Args:
        sam (list[list[str]] | Iterator[list[str]]): a list of lists of SAM format

    Returns:
        dict[str, int]: a dictionary containing (multiple) SN and LN
    """
    header_snln = {}
    for record in sam:
        if record[0] != "@SQ":
            continue
        # The order of the fields is arbitrary in the SAM specification
        fields = {field[:2]: field[3:] for field in record[1:]}
        header_snln[fields["SN"]] = int(fields["LN"])
    return header_snln


###########################################################
# Remove undesired reads
###########################################################


def split_cigar(cigar: str) -> list[str]:
    cigar_iter = iter(re.split(r"([MIDNSHPX=])", cigar))
    cigar_splitted = [i + op for i, op in zip(cigar_iter, cigar_iter)]
    return cigar_splitted


def attach_original_read(alignments: list[dict[str, str | int]]) -> None:
    """
    Attach the sequence of the original read to the split alignments.

    The read bases between split alignments are necessary to describe an insertion or duplication.
    Hard-clipped alignments do not contain the whole read, but the primary alignment of the same read does.
    """
    grouped_alignments = {}
    for alignment in alignments:
        grouped_alignments.setdefault((alignment["QNAME"], alignment["FLAG"] & 0xC0), []).append(alignment)
    for group in grouped_alignments.values():
        if len(group) == 1:
            continue
        for alignment in group:
            if "H" in alignment["CIGAR"]:
                continue
            read, qual = alignment["SEQ"], alignment["QUAL"]
            if alignment["FLAG"] & 16:
                read, qual = _complement_sequence(read)[::-1], qual[::-1]
            for record in group:
                record["READ"], record["READ_QUAL"] = read, qual
            break


def remove_softclips(alignments: list[dict[str, str | int]]) -> list[dict[str, str | int]]:
    """Remove softclip information from SEQ and QUAL.

    Args:
        alignments (list[dict[str, str | int]]): disctionalized alignments

    Returns:
        list[dict[str, str | int]]: disctionalized SAM with trimmed softclips in QUAL
    """
    alignments_softclips_removed = []
    for alignment in alignments:
        cigar = alignment["CIGAR"]
        if "S" not in cigar:
            alignments_softclips_removed.append(alignment)
            continue
        cigar_split = [operation for operation in split_cigar(cigar) if operation[-1] != "H"]
        left, right = cigar_split[0], cigar_split[-1]
        if "S" in left:
            left = int(left[:-1])
            alignment["SEQ"] = alignment["SEQ"][left:]
            if alignment["QUAL"] != "*":
                alignment["QUAL"] = alignment["QUAL"][left:]
        if "S" in right:
            right = int(right[:-1])
            alignment["SEQ"] = alignment["SEQ"][:-right]
            if alignment["QUAL"] != "*":
                alignment["QUAL"] = alignment["QUAL"][:-right]
        alignments_softclips_removed.append(alignment)
    return alignments_softclips_removed


def _return_end_of_current_read(alignment: dict[str, str | int]) -> int:
    alignment_length = sum(int(cig[:-1]) for cig in split_cigar(alignment["CIGAR"]) if cig[-1] in "MDN=X")
    return alignment["POS"] + alignment_length - 1


def _count_aligned_bases(alignment: dict[str, str | int]) -> int:
    return sum(int(cig[:-1]) for cig in split_cigar(alignment["CIGAR"]) if cig[-1] in "M=X")


def _padding_n_to_sequence(alignment: dict[str, str | int]) -> dict[str, str | int]:
    """Discard insertion, and add deletion and spliced nucleotides to unify sequence length"""
    cigar = alignment["CIGAR"]
    cigar_operations = split_cigar(cigar)
    sequence = alignment["SEQ"]

    unified_sequence = []
    unified_sequence.append("N" * (alignment["POS"] - 1))
    start_position = 0

    def process_match(operation: str):
        nonlocal start_position
        length = int(operation[:-1])
        end_position = start_position + length
        unified_sequence.append(sequence[start_position:end_position])
        start_position = end_position

    def process_insertion(operation: str):
        nonlocal start_position
        length = int(operation[:-1])
        start_position += length

    def process_deletion_or_splice(operation: str):
        length = int(operation[:-1])
        unified_sequence.append("N" * length)

    for operation in cigar_operations:
        if operation[-1] in "M=X":
            process_match(operation)
        elif "I" in operation:
            process_insertion(operation)
        elif "D" in operation or "N" in operation:
            process_deletion_or_splice(operation)

    alignment["SEQ"] = "".join(unified_sequence)
    return alignment


def calculate_query_interval(alignment: dict[str, int | str]) -> tuple[int, int, int]:
    """
    Return the start and end (half-open) of the aligned bases on the original read, and the length of the read.

    The clips in CIGAR are used because SEQ may be clipped.
    """
    operations = [(int(cigar[:-1]), cigar[-1]) for cigar in split_cigar(alignment["CIGAR"])]
    if alignment["FLAG"] & 16:
        operations.reverse()
    start = 0
    for length, operation in operations:
        if operation not in "SH":
            break
        start += length
    end = start + sum(length for length, operation in operations if operation in "MI=X")
    read_length = sum(length for length, operation in operations if operation in "MI=XSH")
    return start, end, read_length


def is_query_comparable(alignments: list[dict[str, str | int]]) -> bool:
    """
    Check if the positions on the read can be compared between alignments.

    The positions are unknown when the clips are omitted, or when the alignments are from paired reads.
    An alignment of the whole read has no clips.
    """
    return (
        any("S" in alignment["CIGAR"] or "H" in alignment["CIGAR"] for alignment in alignments)
        and len({calculate_query_interval(alignment)[2] for alignment in alignments}) == 1
        and len({alignment["FLAG"] & 0xC0 for alignment in alignments}) == 1
    )


def _remove_alignments_within_another_on_read(
    alignments: list[dict[str, str | int]],
) -> list[dict[str, str | int]]:
    """Retain only the longer alignment when the same read bases are aligned to different positions."""
    if len(alignments) == 1 or not is_query_comparable(alignments):
        return alignments

    retained = []
    intervals = [calculate_query_interval(alignment)[:2] for alignment in alignments]
    for i, (start, end) in enumerate(intervals):
        is_within_another = any(
            other_start <= start and end <= other_end and (other_end - other_start > end - start or j < i)
            for j, (other_start, other_end) in enumerate(intervals)
            if i != j
        )
        if not is_within_another:
            retained.append(alignments[i])
    return retained


def _is_reread(
    prev_read: dict[str, str | int],
    curr_read: dict[str, str | int],
    min_overlap_ratio: float = 0.9,
    max_unshared_length: int = 30,
) -> bool:
    """
    Check if different parts of a read are aligned to almost the same region of the reference.

    Such a read consists of two molecules (concatemer), or the same molecule is sequenced twice. If it was regarded
    as a duplication, almost the whole molecule would be described as a large insertion.
    The copies of a duplication close to an end of the reference also overlap mostly, but the shorter alignment
    extends beyond the overlap up to the end of the reference. Therefore, the unshared length is also limited.
    """
    if not is_query_comparable([prev_read, curr_read]):
        return False
    start_overlap = max(prev_read["POS"], curr_read["POS"])
    end_overlap = min(_return_end_of_current_read(prev_read), _return_end_of_current_read(curr_read))
    shorter_length = min(_return_end_of_current_read(read) - read["POS"] + 1 for read in (prev_read, curr_read))
    overlap_length = end_overlap - start_overlap + 1
    return (
        overlap_length >= shorter_length * min_overlap_ratio and shorter_length - overlap_length <= max_unshared_length
    )


def _is_resequence(
    prev_read: dict[str, str | int], curr_read: dict[str, str | int], max_overlap_at_junction: int = 50
) -> bool:
    """
    Check if two alignments that overlap on the reference have different sequences.

    A short overlap is not regarded as a resequence because the aligner extends alignments beyond the junction of
    a structural variant when the bases on both sides are similar. It is trimmed when alignments are merged.
    """
    start_overlap = max(prev_read["POS"], curr_read["POS"])
    end_overlap = min(_return_end_of_current_read(prev_read), _return_end_of_current_read(curr_read))
    if end_overlap - start_overlap + 1 <= max_overlap_at_junction:
        return False

    # Alignments of different parts of the read are the copies of a duplication, which can have different mutations
    prev_start, prev_end, _ = calculate_query_interval(prev_read)
    curr_start, curr_end, _ = calculate_query_interval(curr_read)
    query_overlap = min(prev_end, curr_end) - max(prev_start, curr_start)
    if is_query_comparable([prev_read, curr_read]) and query_overlap <= max_overlap_at_junction:
        return False

    # The index of the padded sequences corresponds to the position on the reference
    overlap_prev = prev_read["SEQ"][start_overlap - 1 : end_overlap]
    overlap_curr = curr_read["SEQ"][start_overlap - 1 : end_overlap]
    return any(
        prev_base != curr_base
        for prev_base, curr_base in zip(overlap_prev, overlap_curr)
        if "N" not in (prev_base, curr_base)
    )


def remove_resequence(alignments: list[dict[str, str | int]]) -> list[dict[str, str | int]]:
    """Remove non-microhomologic overlapped reads within the same QNAME.
    The overlapped sequences can be (1) realignments by microhomology or (2) resequence by sequencing error.
    The 'realignments' is not sequencing errors, and it preserves the same sequence.
    In contrast, the 'resequence' is a sequencing error with the following characteristics:
    (1) The shorter reads that are completely included in the longer reads
    (2) Overlapped but not the same DNA sequence
    The alignments included in another alignment on the reference or on the read are discarded.
    When the overlapped sequences differ, only the longest alignment is retained.
    Example reads are in `tests/data/overlap/real_overlap.sam` and `tests/data/overlap/real_overlap2.sam`

    Args:
        alignments (list[dict[str, str | int]]): disctionalized alignments

    Returns:
        list[dict[str, str | int]]: disctionalized SAM with removed overlaped reads
    """
    alignments.sort(key=lambda x: (x["QNAME"], x["RNAME"]))
    grouped_alignments = groupby(alignments, key=lambda x: (x["QNAME"], x["RNAME"]))
    filtered_alignments = []

    for _, group in grouped_alignments:
        group = _remove_alignments_within_another_on_read(list(group))
        # The longer alignment comes first when the positions are the same
        group = sorted(
            (_padding_n_to_sequence(alignment) for alignment in group),
            key=lambda x: (x["POS"], -_count_aligned_bases(x)),
        )

        retained_alignments = [group[0]]
        for alignment in group[1:]:
            previous_alignment = retained_alignments[-1]
            if _return_end_of_current_read(alignment) <= _return_end_of_current_read(previous_alignment):
                continue  # Completely contained
            if _is_reread(previous_alignment, alignment):
                retained_alignments[-1] = max(previous_alignment, alignment, key=_count_aligned_bases)
                continue
            if _is_resequence(previous_alignment, alignment):
                retained_alignments = [max(group, key=_count_aligned_bases)]
                break
            retained_alignments.append(alignment)

        filtered_alignments.extend(retained_alignments)

    return filtered_alignments


###########################################################
# alignments_to_dict
###########################################################


def alignments_to_dict(sam: list[list[str]] | Iterator[list[str]]) -> list[dict[str, str | int]]:
    """Extract mapped alignments from SAM

    Args:
        sam (list[list[str]] | Iterator[list[str]]): a list of lists of SAM format including CS tag

    Returns:
        list[dict[str, str | int]]: a dictionary containing QNAME, RNAME, POS, QUAL, CSTAG and RLEN
    """
    aligns = []
    for alignment in sam:
        if alignment[0].startswith("@"):
            continue
        if alignment[2] == "*" or alignment[9] == "*":
            continue
        if int(alignment[1]) & (0x4 | 0x100):
            # An unmapped or secondary alignment is not a part of a split read
            continue

        idx_cstag = None
        for i, a in enumerate(alignment[11:], 11):
            if a.startswith("cs:Z:") and not re.search(r":[0-9]+", alignment[i]):
                idx_cstag = i
        if idx_cstag is None:
            continue

        alignments = dict(
            QNAME=alignment[0],
            FLAG=int(alignment[1]),
            RNAME=alignment[2],
            POS=int(alignment[3]),
            CIGAR=alignment[5],
            SEQ=alignment[9],
            QUAL=alignment[10],
            CSTAG=alignment[idx_cstag],
        )
        aligns.append(alignments)
    return aligns


def organize_alignments_to_dict(sam: list[list[str]] | Iterator[list[str]]) -> list[dict[str, str | int]]:
    """Extract mapped alignments from SAM

    Args:
        sam (list[list[str]] | Iterator[list[str]]): a list of lists of SAM format including CS tag

    Returns:
        list[dict[str, str | int]]: a dictionary containing QNAME, RNAME, POS, QUAL, CSTAG and RLEN
    """
    aligns = alignments_to_dict(sam)
    attach_original_read(aligns)
    aligns = remove_softclips(aligns)
    aligns = remove_resequence(aligns)

    return sorted(aligns, key=lambda x: (x["QNAME"], x["RNAME"], x["POS"]))


###########################################################
# MIDSV reverse complement
###########################################################


_COMPLEMENT = {
    "A": "T",
    "T": "A",
    "C": "G",
    "G": "C",
    "N": "N",
    "a": "t",
    "t": "a",
    "c": "g",
    "g": "c",
    "n": "n",
}


def _complement_sequence(seq: str) -> str:
    return "".join(_COMPLEMENT.get(base, base) for base in seq)


def _complement_token(token: str) -> str:
    if not token:
        return token
    op = token[0]
    if op in {"=", "-", "+"}:
        return op + _complement_sequence(token[1:])
    if op == "*":
        return op + _complement_sequence(token[1:])
    return _complement_sequence(token)


def _split_insertion_token(token: str) -> tuple[list[str], str]:
    parts = token.split("|")
    insertions = [part for part in parts if part.startswith("+")]
    anchor = next((part for part in reversed(parts) if not part.startswith("+")), "")
    return insertions, anchor


def revcomp(midsv: str) -> str:
    if not midsv:
        return ""
    tokens = midsv.split(",")
    num_tokens = len(tokens)
    anchors: list[str] = []
    boundaries: list[list[str]] = [[] for _ in range(num_tokens + 1)]

    for i, token in enumerate(tokens):
        if token.startswith("+") or "|" in token:
            insertions, anchor = _split_insertion_token(token)
            if insertions:
                boundaries[i].extend(insertions)
            anchors.append(anchor)
        else:
            anchors.append(token)

    rev_anchors = [_complement_token(anchor) for anchor in reversed(anchors)]
    rev_boundaries: list[list[str]] = [[] for _ in range(num_tokens + 1)]
    for i, insertions in enumerate(boundaries):
        if not insertions:
            continue
        rev_index = num_tokens - i
        rev_insertions = ["+" + _complement_sequence(part[1:]) for part in reversed(insertions)]
        rev_boundaries[rev_index].extend(rev_insertions)

    output_tokens: list[str] = []
    for i in range(num_tokens):
        parts: list[str] = []
        if rev_boundaries[i]:
            parts.extend(rev_boundaries[i])
        anchor = rev_anchors[i]
        if anchor:
            if parts:
                parts.append(anchor)
                output_tokens.append("|".join(parts))
            else:
                output_tokens.append(anchor)
        elif parts:
            output_tokens.append("|".join(parts))
        else:
            output_tokens.append(anchor)

    if rev_boundaries[num_tokens]:
        output_tokens.append("|".join(rev_boundaries[num_tokens]))

    return ",".join(output_tokens)
