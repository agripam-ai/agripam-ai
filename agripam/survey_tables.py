"""Readers for the public-reference survey tables.

Two columns of those tables hold *lists* in a single cell. ``isolate`` can name
more than one submitted isolate when several were sent in under one related
public genome ("B59, B58"), and ``predicted_subtypes`` holds every subtype
found in one genome ("I-E, I-F, II-D, III-B"). Code that compares such a cell
with ``==`` finds nothing, and code that writes ``f"Type {cell}"`` prefixes
only the first entry.

Both mistakes were made, so the splitting lives here once: an isolate whose
screen came back negative must still be reported as screened, and a genome
carrying four subtypes must name all four.
"""
from __future__ import annotations

from collections import Counter
from collections.abc import Iterable

# Words a survey cell uses to say "nothing found". They are a measured
# negative, not a subtype, so they are never rendered as "Type ...".
PLACEHOLDERS = frozenset({"", "-", "na", "n/a", "none", "not detected", "not determined", "unknown"})


def split_cell(value) -> list[str]:
    """Split one comma-separated cell into its entries, order preserved."""
    entries: list[str] = []
    for part in str(value if value is not None else "").split(","):
        entry = part.strip()
        if entry and entry not in entries:
            entries.append(entry)
    return entries


def split_subtypes(value) -> list[str]:
    """Split a ``predicted_subtypes`` cell, dropping "nothing found" wording."""
    return [entry for entry in split_cell(value) if entry.lower() not in PLACEHOLDERS]


def mentions(value, wanted: str) -> bool:
    """True when ``wanted`` is one whole entry of ``value``.

    Substring matching is wrong here: "B5" must not match "B55", and "B58"
    must match the cell "B59, B58".
    """
    return str(wanted).strip() in split_cell(value)


def subtype_support(cells: Iterable) -> list[tuple[str, int]]:
    """Count how many cells name each subtype.

    One cell is one genome, so the count is a number of genomes. Ordered by
    descending support, then alphabetically, because a subtype seen in one
    genome of five is weaker evidence than one seen in all five and the table
    should not present them as equals.
    """
    counts: Counter[str] = Counter()
    for cell in cells:
        counts.update(split_subtypes(cell))
    return sorted(counts.items(), key=lambda item: (-item[1], item[0]))


def format_subtypes(cells: Iterable, total: int | None = None) -> str:
    """Render subtype cells as "Type I-F (5/5), Type I-E (4/5)".

    With ``total`` omitted the support counts are left off, for callers that
    state the genome count in an adjacent column.
    """
    support = subtype_support(cells)
    if not support:
        return ""
    if total:
        return ", ".join(f"Type {subtype} ({count}/{total})" for subtype, count in support)
    return ", ".join(f"Type {subtype}" for subtype, _ in support)
