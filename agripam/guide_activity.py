"""Sequence-based guide-activity model.

The rest of AgriPAM ranks candidate targets with deterministic rules:
uniqueness, gene relation, PAM compatibility, off-target adjustment. Those
rules say whether a site *can* be addressed; they say nothing about how active
a guide is likely to be at it. This module adds that one prediction, and
nothing else.

Deliberate limits, because the project's discipline is that a score is labelled
for what it is:

* It predicts *relative* activity from the 37-nucleotide context used by the
  published training data. It does not predict editing success, which depends
  on delivery, repair and selection in the actual isolate.
* It is trained on published libraries in model organisms. Applying it to an
  agricultural isolate is a transfer, and the transfer is measured (see
  ``scripts/train_guide_activity_model.py``) rather than assumed.
* It never fills in a missing measurement. A guide with no context of the
  expected length gets ``None``, not an imputed value.

The model is a ridge regression on positional nucleotide and dinucleotide
features. A linear model is used on purpose: its coefficients are readable
per position, which matters more here than the last point of accuracy, and it
is deterministic given the same data.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np

BASES = ("A", "C", "G", "T")
CONTEXT_LENGTH = 37
RANDOM_SEED = 42


def _one_hot_positions(context: str) -> list[float]:
    row: list[float] = []
    for character in context:
        for base in BASES:
            row.append(1.0 if character == base else 0.0)
    return row


def _dinucleotide_positions(context: str) -> list[float]:
    row: list[float] = []
    pairs = [first + second for first in BASES for second in BASES]
    for index in range(len(context) - 1):
        window = context[index:index + 2]
        for pair in pairs:
            row.append(1.0 if window == pair else 0.0)
    return row


def _longest_homopolymer(context: str) -> int:
    longest = run = 1
    for index in range(1, len(context)):
        run = run + 1 if context[index] == context[index - 1] else 1
        longest = max(longest, run)
    return longest


def feature_names() -> list[str]:
    names = ["pos%02d_%s" % (index + 1, base)
             for index in range(CONTEXT_LENGTH) for base in BASES]
    names += ["di%02d_%s%s" % (index + 1, first, second)
              for index in range(CONTEXT_LENGTH - 1)
              for first in BASES for second in BASES]
    names += ["gc_fraction", "longest_homopolymer"]
    return names


def is_valid_context(context: object) -> bool:
    """True when the value is a context this model can featurize.

    Anything else is reported as not predictable rather than scored on a
    guessed sequence.
    """
    if not isinstance(context, str):
        return False
    context = context.strip().upper()
    return len(context) == CONTEXT_LENGTH and all(ch in BASES for ch in context)


def featurize(contexts: Iterable[str]) -> np.ndarray:
    """Turn 37-nt contexts into the model's feature matrix.

    Raises ValueError on a context the model cannot represent, so a caller
    never silently scores a sequence of the wrong length or alphabet.
    """
    rows = []
    for raw in contexts:
        if not is_valid_context(raw):
            raise ValueError(
                "guide context must be %d characters of A, C, G or T; got %r"
                % (CONTEXT_LENGTH, raw)
            )
        context = raw.strip().upper()
        row = _one_hot_positions(context)
        row += _dinucleotide_positions(context)
        row.append(sum(context.count(base) for base in ("G", "C")) / float(CONTEXT_LENGTH))
        row.append(float(_longest_homopolymer(context)))
        rows.append(row)
    if not rows:
        return np.empty((0, len(feature_names())), dtype=float)
    return np.asarray(rows, dtype=float)


@dataclass
class GuideActivityModel:
    """A fitted model plus the facts a reader needs to judge its scores."""

    estimator: object
    training_dataset: str
    training_rows: int
    notes: str = ""

    def predict(self, contexts: Sequence[str]) -> list[float]:
        matrix = featurize(contexts)
        if matrix.shape[0] == 0:
            return []
        return [float(value) for value in self.estimator.predict(matrix)]

    def predict_or_none(self, contexts: Sequence[str]) -> list[float | None]:
        """Score what can be scored; report the rest as not predictable."""
        usable = [index for index, value in enumerate(contexts) if is_valid_context(value)]
        scores: list[float | None] = [None] * len(contexts)
        if usable:
            predicted = self.predict([contexts[index] for index in usable])
            for index, value in zip(usable, predicted):
                scores[index] = value
        return scores

    def coefficients(self) -> list[tuple[str, float]]:
        weights = getattr(self.estimator, "coef_", None)
        if weights is None:
            return []
        return list(zip(feature_names(), (float(w) for w in np.ravel(weights))))

    def save(self, path: str | Path) -> None:
        import joblib

        joblib.dump(
            {
                "estimator": self.estimator,
                "training_dataset": self.training_dataset,
                "training_rows": self.training_rows,
                "notes": self.notes,
                "context_length": CONTEXT_LENGTH,
            },
            Path(path),
        )

    @classmethod
    def load(cls, path: str | Path) -> "GuideActivityModel":
        import joblib

        payload = joblib.load(Path(path))
        if payload.get("context_length") != CONTEXT_LENGTH:
            raise ValueError(
                "stored model expects a context of %r, this version uses %d"
                % (payload.get("context_length"), CONTEXT_LENGTH)
            )
        return cls(
            estimator=payload["estimator"],
            training_dataset=payload.get("training_dataset", "unrecorded"),
            training_rows=int(payload.get("training_rows", 0)),
            notes=payload.get("notes", ""),
        )


def train(contexts: Sequence[str], activities: Sequence[float], *,
          alpha: float = 10.0, training_dataset: str = "unrecorded",
          notes: str = "") -> GuideActivityModel:
    """Fit the ridge regression. Deterministic for a given input."""
    from sklearn.linear_model import Ridge

    if len(contexts) != len(activities):
        raise ValueError("contexts and activities must have the same length")
    if not contexts:
        raise ValueError("no training rows")
    matrix = featurize(contexts)
    estimator = Ridge(alpha=alpha, random_state=RANDOM_SEED)
    estimator.fit(matrix, np.asarray(activities, dtype=float))
    return GuideActivityModel(
        estimator=estimator,
        training_dataset=training_dataset,
        training_rows=len(contexts),
        notes=notes,
    )


def gc_baseline_scores(contexts: Sequence[str]) -> list[float]:
    """The baseline any sequence model must beat to be worth shipping.

    GC fraction alone is a known weak predictor of guide activity. Reporting
    the model beside it keeps "the model works" from meaning "the model is
    better than nothing at all".
    """
    scores = []
    for raw in contexts:
        context = str(raw).strip().upper()
        scores.append(sum(context.count(base) for base in ("G", "C")) / float(max(len(context), 1)))
    return scores


def spearman(predicted: Sequence[float], observed: Sequence[float]) -> float:
    """Rank correlation, computed here so the library needs no SciPy."""
    if len(predicted) != len(observed):
        raise ValueError("predicted and observed must have the same length")
    if len(predicted) < 3:
        raise ValueError("need at least three pairs")

    def ranks(values: Sequence[float]) -> np.ndarray:
        array = np.asarray(values, dtype=float)
        order = array.argsort()
        result = np.empty(len(array), dtype=float)
        result[order] = np.arange(1, len(array) + 1, dtype=float)
        # average ranks within ties, so repeated scores do not bias the result
        _, inverse, counts = np.unique(array, return_inverse=True, return_counts=True)
        sums = np.zeros(len(counts), dtype=float)
        np.add.at(sums, inverse, result)
        return (sums / counts)[inverse]

    first, second = ranks(predicted), ranks(observed)
    first = first - first.mean()
    second = second - second.mean()
    denominator = float(np.sqrt((first ** 2).sum() * (second ** 2).sum()))
    if denominator == 0.0:
        return 0.0
    return float((first * second).sum() / denominator)


# --- Applying the model to scanned candidates -------------------------------
#
# The training contexts are laid out as 3 nt upstream + a 20-nt spacer + NGG +
# 11 nt downstream (GG sits at index 24 in every training row). Only a
# candidate with that exact geometry can be scored, so the helpers below return
# None rather than reshaping a site into something the model never saw.

UPSTREAM_FLANK = 3
SPACER_LENGTH = 20
PAM_LENGTH = 3
DOWNSTREAM_FLANK = 11

_COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}


def _reverse_complement(sequence: str) -> str:
    return "".join(_COMPLEMENT.get(base, "N") for base in reversed(sequence))


def is_scorable_route(pam_pattern: str, pam_side: str, protospacer_length: int) -> bool:
    """Only an NGG-3' 20-nt route matches the training geometry."""
    return (str(pam_pattern).upper() == "NGG"
            and str(pam_side) == "3prime"
            and int(protospacer_length) == SPACER_LENGTH)


def context_for_candidate(sequence_by_contig: dict, row: dict) -> str | None:
    """Cut the model's context out of the genome, or report None.

    None means "this candidate cannot be scored": a contig that is not held, a
    site too close to an edge for the flanks, or an ambiguous base. It never
    means "inactive".
    """
    contig = str(row.get("contig", ""))
    sequence = sequence_by_contig.get(contig)
    if not sequence:
        return None
    try:
        start = int(row.get("start"))
    except (TypeError, ValueError):
        return None
    strand = str(row.get("strand", "+"))
    length = SPACER_LENGTH + PAM_LENGTH

    # start/end are 1-based inclusive over the protospacer-plus-PAM span on the
    # given strand; convert to a 0-based slice on the forward sequence.
    if strand == "+":
        begin = start - 1 - UPSTREAM_FLANK
        finish = start - 1 + length + DOWNSTREAM_FLANK
        if begin < 0 or finish > len(sequence):
            return None
        context = sequence[begin:finish]
    else:
        begin = start - 1 - DOWNSTREAM_FLANK
        finish = start - 1 + length + UPSTREAM_FLANK
        if begin < 0 or finish > len(sequence):
            return None
        context = _reverse_complement(sequence[begin:finish])

    context = context.upper()
    if not is_valid_context(context):
        return None
    return context


def load_default_model(root) -> "GuideActivityModel | None":
    """Load the shipped model, or None when it has not been trained here.

    A missing model is a missing capability, reported as such by the caller,
    not a reason to fall back on a different score under the same name.
    """
    from pathlib import Path as _Path

    path = _Path(root) / "machine_learning" / "guide_activity_model.joblib"
    if not path.is_file():
        return None
    try:
        return GuideActivityModel.load(path)
    except Exception:
        return None
