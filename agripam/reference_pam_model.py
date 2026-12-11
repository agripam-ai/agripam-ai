"""The evidence behind the reference 64-triplet Type I-C PAM scores.

The scored table covers all 64 triplets in both mobile contexts, and the window
showed each one as a "Model probability" with a rank out of 64. Two things that
figure is not:

It is not a probability on the scale of the data. The model is fit with
``class_weight="balanced"`` on a set where 15 of 1515 contexts are positive, so
its output is reweighted as though positives and negatives were equally common.
TTC without a mobile element scored 81.3% where 1 of 19 observed contexts is
positive, and with one, 97.2% against 14 of 22.

It is not graded evidence across the 64. Every positive in the training set is
TTC. The other 63 triplets are observed -- AAT in 52 contexts, AAA in 45 -- and
positive in none of them, so their scores come from the position coefficients
fit to the one positive triplet. Rank 2 (TAC, 29.6%) rests on no positive
observation at all, and nothing distinguished it from rank 1.

So the counts are read from the training set and reported beside the score. A
triplet nobody has seen succeed is named as such rather than ranked silently.
"""
from __future__ import annotations

import csv
from pathlib import Path

SCORE_LABEL = "Prioritization score"


def read_training_contexts(path: Path | str) -> list[dict[str, str]]:
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def observed_support(rows) -> dict[tuple[str, int], dict[str, int]]:
    """Count observed contexts and positives for each (triplet, mobile) pair."""
    support: dict[tuple[str, int], dict[str, int]] = {}
    for row in rows:
        triplet = str(row.get("pam3") or "").strip().upper()
        if not triplet:
            continue
        try:
            key = (triplet, int(row["mobile_nearby"]))
            label = int(row["label"])
        except (KeyError, TypeError, ValueError):
            continue
        entry = support.setdefault(key, {"contexts": 0, "positives": 0})
        entry["contexts"] += 1
        entry["positives"] += label
    return support


def support_for(support: dict, pam: str, mobile_nearby: bool) -> dict[str, int]:
    return support.get((str(pam).strip().upper(), int(bool(mobile_nearby))),
                       {"contexts": 0, "positives": 0})


def describe_support(entry: dict[str, int]) -> str:
    """One sentence naming what was observed, with no figure implied from it."""
    contexts, positives = entry.get("contexts", 0), entry.get("positives", 0)
    if not contexts:
        return "This context does not appear in the training evidence at all."
    if not positives:
        return (f"No positive example: 0 of {contexts} observed context(s) succeeded. "
                "The score is extrapolated from position coefficients, not measured for this triplet.")
    return (f"{positives} of {contexts} observed context(s) positive "
            f"({100 * positives / contexts:.1f}% of what was seen).")


def is_extrapolated(entry: dict[str, int]) -> bool:
    """True when no observed context for this triplet was ever positive."""
    return entry.get("positives", 0) == 0


def annotate_ranking(rows, support: dict) -> list[dict]:
    """Add observed counts to the scored rows, for display beside the ranks."""
    annotated = []
    for row in rows:
        entry = support_for(support, row.get("pam3", ""), int(row.get("mobile_nearby", 0)))
        annotated.append({
            **row,
            "observed_contexts": entry["contexts"],
            "observed_positives": entry["positives"],
            "evidence": "extrapolated" if is_extrapolated(entry) else "observed positive",
        })
    return annotated
