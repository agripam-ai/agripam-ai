"""Train and benchmark the guide-activity model.

The point of this script is not to produce a model: it is to produce a model
together with the evidence needed to decide whether to believe it.

Training uses the published crisprHAL TevSpCas9 training split. Evaluation uses
the authors' own held-out testing split, so the model is not graded on data it
chose. Two further evaluations ask the question that matters for this project,
which is not "does it work in E. coli" but "does it survive leaving E. coli":

* Hawkins 2020 GFP cross-species: guides scored in one chassis, outcomes
  measured in Bacillus subtilis.
* Yu 2024 GSE196911: a different library, organism and readout (log2 fold
  change), scored blind.

Every comparison is reported against a GC-fraction baseline. A sequence model
that cannot beat GC content is not worth the dependency.

Usage:
    python scripts/train_guide_activity_model.py [--out machine_learning]
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from agripam import guide_activity  # noqa: E402

RAW = ROOT / "data/external_validation/raw"
PROCESSED = ROOT / "data/external_validation/processed"
TRAIN_CSV = RAW / "CRISPRHAL_TEV_RELEASED_HOLDOUT/TevSpCas9_training_data.csv"
TEST_CSV = RAW / "CRISPRHAL_TEV_RELEASED_HOLDOUT/TevSpCas9_testing_data.csv"


def read_pairs(path: Path) -> tuple[list[str], list[float]]:
    contexts: list[str] = []
    activities: list[float] = []
    with path.open() as handle:
        for row in csv.reader(handle):
            if len(row) < 2:
                continue
            context = row[0].strip().upper()
            if not guide_activity.is_valid_context(context):
                continue
            try:
                activities.append(float(row[1]))
            except ValueError:
                continue
            contexts.append(context)
    return contexts, activities


def read_tsv(path: Path) -> list[dict]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def evaluate(name: str, model, contexts: list[str], observed: list[float],
             note: str) -> dict:
    predicted = model.predict(contexts)
    baseline = guide_activity.gc_baseline_scores(contexts)
    return {
        "evaluation": name,
        "rows": len(contexts),
        "spearman_model": round(guide_activity.spearman(predicted, observed), 4),
        "spearman_gc_baseline": round(guide_activity.spearman(baseline, observed), 4),
        "note": note,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default=str(ROOT / "machine_learning"))
    parser.add_argument("--alpha", type=float, default=10.0)
    args = parser.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    train_contexts, train_activities = read_pairs(TRAIN_CSV)
    test_contexts, test_activities = read_pairs(TEST_CSV)
    print("training rows: %d | held-out rows: %d" % (len(train_contexts), len(test_contexts)))

    model = guide_activity.train(
        train_contexts, train_activities, alpha=args.alpha,
        training_dataset="crisprHAL TevSpCas9 training split (published)",
        notes=("Relative activity from 37-nt context. Not a prediction of editing "
               "success: delivery, repair and selection in the isolate are not modelled."),
    )

    results = [evaluate(
        "crisprHAL TevSpCas9 held-out split", model, test_contexts, test_activities,
        "The authors' own test split; same organism and library as training.",
    )]

    # Cross-library transfer: a different organism, library and readout.
    # The published 37-nt context is 3 nt upstream + the 20-nt spacer + NGG +
    # 11 nt downstream: GG sits at index 24 in every training row. Yu 2024
    # releases a 60-nt window around each guide, so the same context can be cut
    # from the sequence that was actually measured. This is a window on real
    # data, never padding, and a row whose window does not reach is dropped.
    yu_rows = read_tsv(PROCESSED / "YU2024_GSE196911_PURINE/guide_sequences_and_outcomes.tsv")
    yu_outcomes = {}
    for row in read_tsv(PROCESSED / "YU2024_GSE196911_PURINE/heldout_outcomes.tsv"):
        try:
            yu_outcomes[str(row.get("guide_id") or "").strip()] = float(row.get("outcome"))
        except (TypeError, ValueError):
            continue
    yu_contexts, yu_observed, yu_dropped = [], [], 0
    for row in yu_rows:
        spacer = (row.get("sequence") or "").strip().upper()
        window = (row.get("seq_60nt") or "").strip().upper()
        start = window.find(spacer) if spacer else -1
        if start < 3 or len(window) - (start + len(spacer)) < 14:
            yu_dropped += 1
            continue
        context = window[start - 3:start + len(spacer) + 14]
        if not guide_activity.is_valid_context(context) or context[24] != "G" or context[23] != "G":
            # Without an NGG where the training data puts one, this is not the
            # same kind of site and is not scored.
            yu_dropped += 1
            continue
        # Use the curated primary outcome, not the raw fold change: this is a
        # depletion screen, where a more negative log2FC means a more active
        # guide, and the prepared table declares the sign change
        # (outcome = -OD1.logFC, higher = stronger depletion/activity).
        value = yu_outcomes.get(str(row.get("guides") or "").strip())
        if value is None:
            yu_dropped += 1
            continue
        yu_contexts.append(context)
        yu_observed.append(value)
    if len(yu_contexts) >= 3:
        results.append(evaluate(
            "Yu 2024 GSE196911 purine library", model, yu_contexts, yu_observed,
            ("Different organism, library and readout (curated depletion outcome, "
             "higher = more active); "
             "contexts cut from the released 60-nt window, %d row(s) dropped for "
             "insufficient flank or no NGG." % yu_dropped),
        ))
    else:
        results.append({
            "evaluation": "Yu 2024 GSE196911 purine library",
            "rows": len(yu_contexts),
            "spearman_model": None,
            "spearman_gc_baseline": None,
            "note": "Not evaluable: no row yielded a %d-nt context." % guide_activity.CONTEXT_LENGTH,
        })

    # Hawkins 2020 releases 20-nt spacers with no flanking sequence, so the
    # 37-nt context cannot be built without the source genomes. Reported as not
    # evaluated: the cross-species question stays open rather than being
    # answered with a guessed context.
    hawkins = read_tsv(PROCESSED / "HAWKINS2020_GFP_TRANSFER/frozen_scores_and_heldout_outcomes.tsv")
    hk_lengths = sorted({len((row.get("guide_sequence") or "").strip()) for row in hawkins})
    results.append({
        "evaluation": "Hawkins 2020 GFP cross-species (B. subtilis)",
        "rows": 0,
        "spearman_model": None,
        "spearman_gc_baseline": None,
        "note": ("Not evaluated: the release gives spacer sequences of length %s with no "
                 "flanking bases, and this model needs a %d-nt context. Building one would "
                 "require the source genomes; the cross-species transfer is therefore "
                 "untested here rather than estimated."
                 % (hk_lengths, guide_activity.CONTEXT_LENGTH)),
    })

    model_path = out / "guide_activity_model.joblib"
    model.save(model_path)

    metrics_path = out / "guide_activity_benchmark.json"
    metrics_path.write_text(json.dumps({
        "model": "ridge regression on positional nucleotide and dinucleotide features",
        "alpha": args.alpha,
        "random_seed": guide_activity.RANDOM_SEED,
        "training_dataset": model.training_dataset,
        "training_rows": model.training_rows,
        "context_length": guide_activity.CONTEXT_LENGTH,
        "evaluations": results,
    }, indent=2) + "\n")

    with (out / "guide_activity_benchmark.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t",
                                fieldnames=["evaluation", "rows", "spearman_model",
                                            "spearman_gc_baseline", "note"])
        writer.writeheader()
        for row in results:
            writer.writerow(row)

    coefficients = sorted(model.coefficients(), key=lambda item: -abs(item[1]))[:200]
    with (out / "guide_activity_coefficients.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["feature", "coefficient"])
        for feature, weight in coefficients:
            writer.writerow([feature, round(weight, 6)])

    print("wrote %s" % model_path)
    for row in results:
        print("  %-48s rows=%-6s model=%-8s gc=%s"
              % (row["evaluation"], row["rows"], row["spearman_model"],
                 row["spearman_gc_baseline"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
