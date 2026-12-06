"""Validate synchronization between two FASTQ mate files."""

from itertools import zip_longest

from .quality import fastq_records


def mate_key(header: str, expected: str) -> str:
    fields = header.split(maxsplit=1)
    identifier = fields[0]
    if identifier.endswith(("/1", "/2")):
        if identifier[-1] != expected:
            raise ValueError(f"expected mate /{expected} in header {header!r}")
        identifier = identifier[:-2]
    if len(fields) == 2 and fields[1].startswith(("1:", "2:")):
        if fields[1][0] != expected:
            raise ValueError(f"expected mate {expected} in header {header!r}")
    if not identifier:
        raise ValueError("mate identifier is empty")
    return identifier


def validate_pairs(forward: str, reverse: str) -> dict[str, int]:
    """Confirm record counts, mate markers and ordered identifiers agree."""
    pairs = forward_bases = reverse_bases = 0
    streams = (fastq_records(forward), fastq_records(reverse))
    for position, (first, second) in enumerate(zip_longest(*streams), start=1):
        if first is None or second is None:
            shorter = "R1" if first is None else "R2"
            raise ValueError(f"Pair {position}: {shorter} ended before its mate file")
        try:
            forward_key = mate_key(first[0], "1")
            reverse_key = mate_key(second[0], "2")
        except ValueError as error:
            raise ValueError(f"Pair {position}: {error}") from error
        if forward_key != reverse_key:
            raise ValueError(f"Pair {position}: identifiers differ ({forward_key!r}, {reverse_key!r})")
        pairs += 1
        forward_bases += len(first[1])
        reverse_bases += len(second[1])
    return {"pairs": pairs, "r1_bases": forward_bases, "r2_bases": reverse_bases}
