from __future__ import annotations

import json
from collections.abc import Iterator
from itertools import groupby
from pathlib import Path

###########################################################
# Read sam
###########################################################


def _iterate_sam(path_sam: Path) -> Iterator[list[str]]:
    with open(path_sam) as f:
        for line in f:
            line = line.rstrip("\r\n")
            if line:
                yield line.split("\t")


def read_sam(path_sam: str | Path) -> Iterator[list[str]]:
    """Yield SAM records one by one, without loading the whole file into memory."""
    path_sam = Path(path_sam)
    if not path_sam.exists():
        raise FileNotFoundError(f"{path_sam} is not found")
    return _iterate_sam(path_sam)


def read_jsonl(path_input: str | Path) -> Iterator[dict[str, str]]:
    with open(path_input, "r") as f:
        for line in f:
            yield json.JSONDecoder(strict=False).decode(line)


def write_jsonl(dicts: list[dict[str, str]], path_output: str | Path):
    with open(path_output, "w") as f:
        for line in dicts:
            json.dump(line, f)
            f.write("\n")


###########################################################
# MIDSV to VCF
###########################################################


VCF_HEADER_LINES = (
    '##ALT=<ID=DEL,Description="Deletion relative to the reference">',
    '##ALT=<ID=INS,Description="Insertion of novel sequence relative to the reference">',
    '##ALT=<ID=INV,Description="Inversion of reference sequence">',
    '##FILTER=<ID=PASS,Description="All filters passed">',
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">',
    '##INFO=<ID=TYPE,Number=1,Type=String,Description="Type of variant (SUB, INS, DEL, or DELINS)">',
    '##INFO=<ID=SVLEN,Number=.,Type=Integer,Description="Difference in length between REF and ALT alleles">',
    '##INFO=<ID=SEQ,Number=1,Type=String,Description="Deleted, inserted, or inverted sequence">',
    '##INFO=<ID=QNAME,Number=1,Type=String,Description="Name of the read">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant described in this record">',
)


def _escape_info_value(value: str | int) -> str:
    """Percent-encode the characters that have a special meaning in the INFO field."""
    return "".join(f"%{ord(char):02X}" if char in "%;=, \t\r\n" else char for char in str(value))


def _format_info(info: dict[str, str | int]) -> str:
    priority = ["SVTYPE", "TYPE", "SVLEN", "SEQ", "QNAME", "END"]
    return ";".join(f"{key}={_escape_info_value(info[key])}" for key in priority if key in info) or "."


def _split_token(token: str) -> tuple[str, str]:
    """Split a MIDSV token into the inserted bases and the operation on the reference base."""
    *insertions, anchor = token.split("|")
    return "".join(insertion[1:] for insertion in insertions), anchor


def _is_inversion_token(token: str) -> bool:
    return any(char.islower() for char in token)


def _find_runs(flags: list[bool]) -> Iterator[tuple[int, int]]:
    """Yield the start and end (half-open) of each run of True."""
    start = 0
    for flag, group in groupby(flags):
        end = start + len(list(group))
        if flag:
            yield start, end
        start = end


def _build_event_record(
    reference: str, start: int, end: int, inserted: str, info: dict[str, str | int], symbol: str | None
) -> dict[str, object]:
    """
    Describe the replacement of reference[start:end] by the inserted bases.

    POS and REF contain the preceding base, or the following base when the event starts at the first base.
    A symbolic allele is available only when the preceding base exists.
    """
    if start == 0:
        following_base = reference[end : end + 1]
        alternate = inserted + following_base
        return {"POS": 1, "REF": reference[:end] + following_base, "ALT": alternate or "*", "INFO": info}
    preceding_base = reference[start - 1]
    if symbol:
        return {"POS": start, "REF": preceding_base, "ALT": symbol, "INFO": info | {"END": max(start, end)}}
    return {
        "POS": start,
        "REF": preceding_base + reference[start:end],
        "ALT": preceding_base + inserted,
        "INFO": info,
    }


def _alignment_to_vcf_records(alignment: dict[str, str | int], large_sv_threshold: int) -> list[dict[str, object]]:
    tokens = str(alignment["MIDSV"]).split(",")
    records: list[dict[str, object]] = []

    pairs = [_split_token(token.upper()) for token in tokens]
    reference = "".join(anchor[1] if len(anchor) > 1 and anchor[0] != "+" else "N" for _, anchor in pairs)

    for start, end in _find_runs([_is_inversion_token(token) for token in tokens]):
        sequence = reference[start:end]
        info = {"SVTYPE": "INV", "SEQ": sequence}
        inverted = sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        records.append(_build_event_record(reference, start, end, inverted, info, "<INV>"))

    # "=N" is also used for N in the read, which has a quality score unlike the bases without a counterpart in the read
    scores = [score.split("|")[-1] for score in str(alignment["QSCORE"]).split(",")] if "QSCORE" in alignment else None
    is_absent = [anchor == "=N" and (scores is None or scores[i] == "-1") for i, (_, anchor) in enumerate(pairs)]

    # The bases between split alignments are absent from the read, but those at the ends are simply not sequenced
    for start, end in _find_runs(is_absent):
        if start == 0 or end == len(tokens):
            continue
        info = {"SVTYPE": "DEL", "TYPE": "DEL", "SVLEN": start - end, "SEQ": reference[start:end]}
        records.append(_build_event_record(reference, start, end, "", info, "<DEL>"))

    num_unsequenced = next((i for i, (_, anchor) in enumerate(pairs) if anchor != "=N"), len(pairs))

    # Consecutive insertions and deletions are described as a single event
    first_event: dict[str, object] | None = None  # The event whose alleles include the following base
    index = 0
    while index < len(pairs):
        start, inserted = index, ""
        while index < len(pairs):
            inserted += pairs[index][0]
            if not pairs[index][1].startswith("-"):
                break
            index += 1
        deleted = reference[start:index]
        if deleted and inserted:
            info = {"TYPE": "DELINS", "SVLEN": len(inserted) - len(deleted)}
            records.append({"POS": start + 1, "REF": deleted, "ALT": inserted, "INFO": info})
        elif deleted:
            info = {"SVTYPE": "DEL", "TYPE": "DEL", "SVLEN": -len(deleted), "SEQ": deleted}
            records.append(_build_event_record(reference, start, index, "", info, "<DEL>"))
            first_event = records[-1] if start == 0 else first_event
        elif inserted:
            info = {"TYPE": "INS", "SVLEN": len(inserted), "SEQ": inserted}
            is_symbolic = len(inserted) > large_sv_threshold and start > 0
            if is_symbolic:
                info["SVTYPE"] = "INS"
            symbol = "<INS>" if is_symbolic else None
            # Bases inserted after "=N" are placed before it, because "=N" is described as a deletion
            position = start
            while num_unsequenced < position < len(pairs) and is_absent[position - 1]:
                position -= 1
            records.append(_build_event_record(reference, position, position, inserted, info, symbol))
            first_event = records[-1] if start == 0 else first_event
        index += 1

    # An event at the first base includes the following base in ALT, so its substitution is merged into the event
    end_of_first_event = next((i for i, (_, anchor) in enumerate(pairs) if not anchor.startswith("-")), len(pairs))
    for i, (_, anchor) in enumerate(pairs):
        if not anchor.startswith("*"):
            continue
        if i == end_of_first_event and first_event:
            first_event["ALT"] = first_event["ALT"][:-1] + anchor[2]
            first_event["INFO"] = {"TYPE": "DELINS", "SVLEN": len(first_event["ALT"]) - len(first_event["REF"])}
            continue
        records.append({"POS": i + 1, "REF": anchor[1], "ALT": anchor[2], "INFO": {"TYPE": "SUB"}})

    for record in records:
        if not record["ALT"].startswith("<"):
            # It is redundant, and htslib 1.22 reads REF beyond its end when SVLEN is given to explicit alleles
            record["INFO"].pop("SVLEN", None)
        record["CHROM"] = str(alignment["RNAME"])
        if alignment.get("QNAME"):
            record["INFO"]["QNAME"] = str(alignment["QNAME"])
    return records


def write_vcf(alignments: list[dict[str, str | int]], path_output: str | Path, large_sv_threshold: int = 50) -> None:
    """Export MIDSV alignments to VCF format (VCFv4.3).

    Args:
        alignments (list[dict[str, str | int]]): Output of midsv.transform including MIDSV.
        path_output (str | Path): Destination VCF path.
        large_sv_threshold (int, optional): Insertions longer than this use symbolic ALT. Defaults to 50.
    """
    records: list[dict[str, object]] = []
    contigs: dict[str, int] = {}
    for alignment in alignments:
        contigs.setdefault(str(alignment["RNAME"]), str(alignment["MIDSV"]).count(",") + 1)
        records.extend(_alignment_to_vcf_records(alignment, large_sv_threshold))

    contig_order = {name: i for i, name in enumerate(contigs)}
    records.sort(key=lambda r: (contig_order[r["CHROM"]], r["POS"]))

    with open(path_output, "w", encoding="utf-8", newline="\n") as f:
        f.write("##fileformat=VCFv4.3\n")
        for line in VCF_HEADER_LINES:
            f.write(f"{line}\n")
        for name, length in contigs.items():
            f.write(f"##contig=<ID={name},length={length}>\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for r in records:
            f.write(f"{r['CHROM']}\t{r['POS']}\t.\t{r['REF']}\t{r['ALT']}\t.\tPASS\t{_format_info(r['INFO'])}\n")
