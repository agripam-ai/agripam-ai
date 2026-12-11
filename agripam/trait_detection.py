"""Which characteristics of a genome or a bank strain are worth editing, and on what evidence.

What this detector is
---------------------
It is a transparent, additive scoring function over evidence the rest of the
software has already produced. It has no learned parameters, no training set
and no fitted coefficients, and the manuscript should say so.

That is a deliberate choice, not a shortfall of effort. A trained classifier is
defensible in this project only when its training support can be counted and
shown for every prediction, the way ``reference_pam_model`` reads
``machine_learning/type_ic_context_model_dataset.tsv`` and reports "0 of 14
observed contexts positive" beside each score. For "is this characteristic a
valuable editing target" there is no such table: nobody has a labelled set of
loci that were edited and whose agronomic outcome was then measured. A model
fit on invented labels would produce a number with a rank out of everything,
and no row behind it -- the exact failure the reference PAM panel was rewritten
to remove. So the weights below are stated constants that a reviewer can read,
and each row carries the observations it was computed from.

What a row knows, and what it does not
--------------------------------------
Three kinds of evidence reach this module, and they are never merged into one
undifferentiated score:

* A **measurement**: a 0-5 function score a user recorded for a strain in their
  SynCom bank workbook. Somebody ran an assay.
* A **hypothesis**: an annotation-keyword hit. A gene product whose *name*
  matches an agricultural-function vocabulary. This is a prediction from a
  string, and is labelled as one on every row it appears on. It is never
  reported as a measured function.
* **Untested**: no hit and no assay. Reported as untested, with an undefined
  score. A characteristic nobody has looked for must not sort below one that
  was looked for and found absent, and neither may be written out as 0.0.

Undefined quantities are ``float("nan")``, following ``pam_discovery`` and
``validation``. A score is undefined when no component of it could be
computed, and a component is omitted -- not zeroed -- when its evidence is
missing, so a strain with a measured assay and no genome scan is scored on the
assay alone and the row says "1 of 4 components". Dividing by the full weight
total instead would read an absent genome scan as a locus with no PAM site,
which is the mistake the chassis ranking was carrying.

Editability is three-valued for the same reason. ``no`` is reserved for a locus
that was scanned against supported PAMs and had none; a genome where PAM
discovery never ran is ``unknown``, never ``no``. A defence barrier is reported
with the status of the screen that looked for it, because an uninstalled
DefenseFinder is not a genome without defence systems.
"""
from __future__ import annotations

import math
from collections import defaultdict

UNDEFINED = float("nan")

SCORE_LABEL = "Evidence-weighted priority score"

# Stated constants, not fitted. Each applies only when its component is
# defined, and the divisor is the sum of the weights that were defined.
WEIGHTS = {
    "measured_function": 0.45,   # a 0-5 bench score for this characteristic
    "annotation_support": 0.25,  # how many loci the keyword screen hit
    "target_site": 0.20,         # a supported PAM site inside this locus
    "barrier_free": 0.10,        # no defence system that would obstruct delivery
}
# Editability is split across two components on purpose. A locus with a PAM
# site in a genome whose defence screen never ran is partly known: the target
# exists, the barrier does not. Collapsing both into one component forced a
# single number for that state, and the only candidates were 0.5 -- a value
# nobody measured -- or dropping evidence that was actually in hand.
# Three hit loci saturate the annotation component: the screen counts gene
# names, so a tenth hit is not four times the evidence of a third.
ANNOTATION_SATURATION = 3

OBSERVED = "measurement"
HYPOTHESIS = "hypothesis"
UNTESTED = "untested"

# Statuses of a screen that mean "it did not run", so its silence is not a
# negative result. workflow.Stage uses these words.
INCONCLUSIVE_STATUSES = frozenset({
    "", "unavailable", "not_run", "failed", "timeout", "insufficient_evidence", "limited",
})


def is_undefined(value) -> bool:
    try:
        return math.isnan(float(value))
    except (TypeError, ValueError):
        return False


def _locus_key(row: dict) -> str:
    contig = str(row.get("contig", "") or "")
    start, end = row.get("start", ""), row.get("end", "")
    feature = str(row.get("feature_id", "") or "")
    span = f"{contig}:{start}-{end}" if contig and start != "" else contig or "unplaced"
    return f"{span} ({feature})" if feature else span


def _as_int(value, default=0) -> int:
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return default


def defence_barrier(defence_hits, defence_screen_status: str) -> tuple[str, bool]:
    """Describe the defence evidence, and say whether it is a measured absence.

    Returns (description, screened). ``screened`` is False when the screen did
    not run, in which case no row may claim the genome is free of barriers.
    """
    status = str(defence_screen_status or "").strip().lower()
    count = len(list(defence_hits or []))
    if count:
        return (f"{count} restriction-modification / defence hit(s) in the genome", True)
    if status in INCONCLUSIVE_STATUSES:
        return (f"defence screen did not run (status: {status or 'unknown'}); "
                "absence of a barrier has not been established", False)
    return ("no defence hit from a completed screen", True)


def _editability(locus_pam_sites, pam_discovery_ran: bool, barrier_text: str,
                 barrier_screened: bool, has_barrier: bool) -> tuple[str, str]:
    """(editable, basis). ``no`` only when a scan looked and found no PAM site."""
    if not pam_discovery_ran:
        return ("unknown", "no supported strain-specific PAM was available, so this locus was "
                           "never scanned; this is not evidence that it cannot be edited")
    if not locus_pam_sites:
        return ("no", "scanned against the supported PAM(s); no target site in this locus. "
                      "An introduced editor with a different PAM may still reach it")
    if has_barrier:
        return ("yes, with a delivery barrier", f"{locus_pam_sites} supported-PAM target site(s); {barrier_text}")
    if not barrier_screened:
        return ("yes, barrier unknown", f"{locus_pam_sites} supported-PAM target site(s); {barrier_text}")
    return ("yes", f"{locus_pam_sites} supported-PAM target site(s); {barrier_text}")


def _score(components: dict[str, float]) -> tuple[float, int]:
    """Weighted mean over the components that are defined, and how many that was.

    An undefined component is dropped from both the numerator and the divisor.
    Scoring it as zero would report a missing assay as a failed one.
    """
    defined = {name: value for name, value in components.items() if not is_undefined(value)}
    if not defined:
        return (UNDEFINED, 0)
    total = sum(WEIGHTS[name] for name in defined)
    return (sum(WEIGHTS[name] * value for name, value in defined.items()) / total, len(defined))


def detect_traits(
    functional_hits=None,
    pam_context=None,
    defence_hits=None,
    mobility_hits=None,
    defence_screen_status: str = "",
    annotation_available: bool = True,
    bank_scores=None,
    bank_functions=None,
    catalogue=None,
) -> list[dict]:
    """Rank candidate editing targets from the evidence already in hand.

    ``functional_hits`` are rows of ``agricultural_function_genes.tsv``,
    ``pam_context`` rows of ``pam_gene_context.tsv``, ``defence_hits`` rows of
    ``restriction_modification_systems.tsv`` and ``mobility_hits`` rows of
    ``mobile_elements.tsv`` -- all as the genome workflow writes them.
    ``bank_scores`` is ``{strain: {function: score or None}}`` from a user's
    SynCom workbook, where ``None`` means the cell was blank, which means not
    tested. ``catalogue`` names every characteristic that should appear even
    with nothing behind it; pass ``workflow.FUNCTIONAL_TERMS`` keys.
    """
    functional_hits = list(functional_hits or [])
    pam_context = list(pam_context or [])
    mobility_hits = list(mobility_hits or [])
    bank_scores = dict(bank_scores or {})
    bank_functions = dict(bank_functions or {})
    pam_discovery_ran = bool(pam_context)

    barrier_text, barrier_screened = defence_barrier(defence_hits, defence_screen_status)
    has_barrier = barrier_screened and bool(list(defence_hits or []))
    mobility_text = (f"{len(mobility_hits)} mobile-element hit(s) in the genome"
                     if mobility_hits else "no mobile-element hit recorded")

    # PAM target sites per locus, keyed by the CDS the workflow put them in.
    sites_by_feature: dict[str, int] = defaultdict(int)
    for row in pam_context:
        feature = str(row.get("feature_id", "") or "")
        if feature:
            sites_by_feature[feature] += 1

    # Measured bank scores per characteristic. A blank cell is dropped here,
    # not turned into a zero, so "tested and scored 0" and "never tested"
    # remain distinguishable downstream.
    measured: dict[str, list[tuple[str, int]]] = defaultdict(list)
    for strain, scores in bank_scores.items():
        for function, value in (scores or {}).items():
            if value is None or is_undefined(value):
                continue
            measured[str(function)].append((str(strain), _as_int(value)))

    rows: list[dict] = []
    hits_by_category: dict[str, list[dict]] = defaultdict(list)
    for hit in functional_hits:
        hits_by_category[str(hit.get("category", "") or "uncategorised")].append(hit)

    characteristics = list(catalogue or [])
    for name in list(hits_by_category) + list(measured) + list(bank_functions):
        if name not in characteristics:
            characteristics.append(name)

    for characteristic in characteristics:
        hits = hits_by_category.get(characteristic, [])
        assays = measured.get(characteristic, [])

        # One row per hit locus, so the evidence column names a real locus.
        for hit in hits:
            locus = _locus_key(hit)
            feature = str(hit.get("feature_id", "") or "")
            sites = sites_by_feature.get(feature, 0)
            editable, basis = _editability(sites, pam_discovery_ran, barrier_text,
                                           barrier_screened, has_barrier)
            strain_assays = [f"{strain} scored {value}/5" for strain, value in assays]
            function_component = (max(value for _, value in assays) / 5.0 if assays else UNDEFINED)
            score, used = _score({
                "measured_function": function_component,
                "annotation_support": min(1.0, len(hits) / ANNOTATION_SATURATION),
                "target_site": (1.0 if sites else 0.0) if pam_discovery_ran else UNDEFINED,
                "barrier_free": (0.0 if has_barrier else 1.0) if barrier_screened else UNDEFINED,
            })
            evidence = (f"annotation-keyword screen matched '{hit.get('matched_terms', '')}' in "
                        f"the product '{hit.get('product', '') or 'unnamed'}'")
            if strain_assays:
                evidence += "; measured bank score(s): " + ", ".join(strain_assays)
            rows.append({
                "characteristic": characteristic,
                "found_in": locus,
                "evidence": evidence,
                "evidence_kind": OBSERVED if assays else HYPOTHESIS,
                "evidence_basis": ("annotation-keyword screen plus a recorded bench assay" if assays
                                   else "annotation-keyword screen only: a prediction from a gene "
                                        "name, not a measured function"),
                "support_count": len(hits),
                "measured_assays": len(assays),
                "extrapolated": not assays,
                "editable": editable,
                "editability_basis": basis,
                "pam_target_sites": sites if pam_discovery_ran else UNDEFINED,
                "defence_evidence": barrier_text,
                "mobility_evidence": mobility_text,
                "priority_score": score,
                "score_components_used": f"{used} of {len(WEIGHTS)}",
            })

        # Characteristics measured in the bank but with no locus in this genome.
        # They are still candidates: the assay happened, the annotation did not
        # name the gene. Reported with the assay as the only evidence.
        if assays and not hits:
            for strain, value in assays:
                score, used = _score({
                    "measured_function": value / 5.0,
                    "annotation_support": (0.0 if annotation_available else UNDEFINED),
                    "target_site": UNDEFINED,
                    "barrier_free": (0.0 if has_barrier else 1.0) if barrier_screened else UNDEFINED,
                })
                rows.append({
                    "characteristic": characteristic,
                    "found_in": strain,
                    "evidence": f"measured bank function score {value}/5 recorded for {strain}",
                    "evidence_kind": OBSERVED,
                    "evidence_basis": "0-5 score entered in the user's SynCom bank workbook",
                    "support_count": 1,
                    "measured_assays": 1,
                    "extrapolated": False,
                    "editable": "unknown",
                    "editability_basis": ("no annotated locus in this genome carries this "
                                          "characteristic, so no locus could be scanned"),
                    "pam_target_sites": UNDEFINED,
                    "defence_evidence": barrier_text,
                    "mobility_evidence": mobility_text,
                    "priority_score": score,
                    "score_components_used": f"{used} of {len(WEIGHTS)}",
                })

        if hits or assays:
            continue

        # Nothing at all. Named, so the reader sees that it was looked for, and
        # left unscored, so it cannot be ranked against something measured. The
        # score comes from _score with no component at all rather than a
        # literal, so there is one place in this module that decides what an
        # unevidenced row scores.
        unscored, no_components = _score({})
        rows.append({
            "characteristic": characteristic,
            "found_in": "",
            "evidence": ("no annotation hit and no recorded assay" if annotation_available
                         else "no recorded assay; no product annotation was available to screen"),
            "evidence_kind": UNTESTED,
            "evidence_basis": ("the keyword screen ran and matched nothing, and no 0-5 bank score "
                               "was supplied" if annotation_available
                               else "no database-backed annotation and no 0-5 bank score"),
            "support_count": 0,
            "measured_assays": 0,
            "extrapolated": False,
            "editable": "unknown",
            "editability_basis": "no locus was identified, so none was scanned",
            "pam_target_sites": UNDEFINED,
            "defence_evidence": barrier_text,
            "mobility_evidence": mobility_text,
            "priority_score": unscored,
            "score_components_used": f"{no_components} of {len(WEIGHTS)}",
        })

    return rank(rows)


def rank(rows: list[dict]) -> list[dict]:
    """Order by score, with undefined scores last and a stable tie-break.

    NaN compares false against everything, so an unscored row left in an
    ordinary sort lands wherever the sort's internals put it -- which in
    ``pam_discovery`` meant a motif with no background could appear above one
    with a measured enrichment. Undefined sorts last here, explicitly.
    """
    def key(row: dict) -> tuple:
        score = row.get("priority_score", UNDEFINED)
        return (1 if is_undefined(score) else 0,
                -(0.0 if is_undefined(score) else float(score)),
                0 if row.get("evidence_kind") == OBSERVED else 1,
                str(row.get("characteristic", "")), str(row.get("found_in", "")))

    ordered = sorted(rows, key=key)
    for index, row in enumerate(ordered, 1):
        row["rank"] = index
    return ordered


def describe_row(row: dict) -> str:
    """One sentence naming what the row rests on, with no figure implied."""
    kind = row.get("evidence_kind")
    if kind == UNTESTED:
        return (f"{row['characteristic']}: untested. Nothing was found and nothing was measured, "
                "so no priority can be given.")
    if kind == HYPOTHESIS:
        return (f"{row['characteristic']}: hypothesis from {row['support_count']} annotation hit(s) "
                "and no assay. The gene name matched; the function has not been measured.")
    return (f"{row['characteristic']}: {row['measured_assays']} recorded assay(s) support this "
            f"characteristic, alongside {row['support_count']} annotation hit(s).")


def summarise(rows: list[dict]) -> dict:
    """Counts for a caption, each a count of rows rather than a derived rate."""
    return {
        "candidates": len(rows),
        "measurement_backed": sum(row.get("evidence_kind") == OBSERVED for row in rows),
        "hypotheses": sum(row.get("evidence_kind") == HYPOTHESIS for row in rows),
        "untested": sum(row.get("evidence_kind") == UNTESTED for row in rows),
        "unscored": sum(is_undefined(row.get("priority_score", UNDEFINED)) for row in rows),
        "editable_yes": sum(str(row.get("editable", "")).startswith("yes") for row in rows),
        "editable_unknown": sum(row.get("editable") == "unknown" for row in rows),
        "not_editable_at_supported_pams": sum(row.get("editable") == "no" for row in rows),
    }
