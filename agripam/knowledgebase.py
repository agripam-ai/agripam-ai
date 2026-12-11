"""State helpers for the session-scoped agricultural editing knowledgebase."""

from __future__ import annotations

import hashlib
import re

import pandas as pd


RECORD_KEY_COLUMNS = ("organism", "strain", "editing_route", "source_id")


def normalize_records(frame: pd.DataFrame, columns) -> pd.DataFrame:
    """Return records in the canonical schema with whitespace-normalized values."""
    required = list(columns)
    missing = [column for column in required if column not in frame.columns]
    if missing:
        raise ValueError("The imported table is missing required columns: " + ", ".join(missing))
    normalized = frame.loc[:, required].copy()
    for column in required:
        normalized[column] = normalized[column].fillna("").astype(str).str.strip()
    return normalized


def record_id(row: pd.Series) -> str:
    identity = "\x1f".join(str(row.get(column, "")).strip().casefold() for column in RECORD_KEY_COLUMNS)
    return hashlib.sha256(identity.encode("utf-8")).hexdigest()[:16]


def with_record_ids(frame: pd.DataFrame) -> pd.DataFrame:
    result = frame.copy()
    result.insert(0, "record_id", result.apply(record_id, axis=1))
    return result


def collisions(incoming: pd.DataFrame) -> list[dict]:
    """Rows of one import that share a record key, and are therefore not all kept.

    A record is identified by organism, strain, editing route and source, so two
    findings reported by one paper for the same strain and route collide. Only
    the last survives. That is defensible; doing it without saying so is not,
    which is what happened: the duplicates were dropped before any count was
    taken, so an import of two results reported "1 record added" and the first
    result disappeared.
    """
    if incoming.empty:
        return []
    keyed = incoming.copy()
    keyed["_record_id"] = keyed.apply(record_id, axis=1)
    reports = []
    for _, group in keyed.groupby("_record_id", sort=False):
        if len(group) < 2:
            continue
        first = group.iloc[0]
        reports.append({
            "organism": str(first.get("organism", "")),
            "strain": str(first.get("strain", "")),
            "editing_route": str(first.get("editing_route", "")),
            "source_id": str(first.get("source_id", "")),
            "rows": int(len(group)),
            "discarded": int(len(group) - 1),
        })
    return reports


def field_changes(before: pd.Series, after: pd.Series, columns) -> list[dict]:
    """Which fields an update replaced, and with what."""
    changes = []
    for column in columns:
        old_value = str(before.get(column, "")).strip()
        new_value = str(after.get(column, "")).strip()
        if old_value != new_value:
            changes.append({"field": column, "was": old_value, "now": new_value})
    return changes


def merge_records(current: pd.DataFrame, incoming: pd.DataFrame, columns) -> tuple[pd.DataFrame, dict]:
    """Add new evidence and update matching records without duplicating them.

    The report says what the merge did to the import, including what it could
    not keep: an evidence catalogue must not drop a published result quietly.
    """
    current = normalize_records(current, columns) if not current.empty else pd.DataFrame(columns=list(columns))
    incoming = normalize_records(incoming, columns)
    rows_received = len(incoming)
    key_collisions = collisions(incoming)
    incoming = incoming.drop_duplicates(subset=list(RECORD_KEY_COLUMNS), keep="last")
    current_tagged = with_record_ids(current).drop_duplicates("record_id", keep="last")
    incoming_tagged = with_record_ids(incoming).drop_duplicates("record_id", keep="last")
    current_ids = current_tagged.set_index("record_id", drop=False) if not current.empty else None
    incoming_ids = incoming_tagged.set_index("record_id", drop=False)
    old_ids = set() if current_ids is None else set(current_ids.index)
    new_ids = set(incoming_ids.index)
    added = len(new_ids - old_ids)
    updated = unchanged = 0
    changes = []
    if current_ids is not None:
        for key in new_ids & old_ids:
            before = current_ids.loc[key, list(columns)]
            after = incoming_ids.loc[key, list(columns)]
            if before.tolist() == after.tolist():
                unchanged += 1
            else:
                updated += 1
                changes.append({
                    "organism": str(after.get("organism", "")),
                    "strain": str(after.get("strain", "")),
                    "editing_route": str(after.get("editing_route", "")),
                    "source_id": str(after.get("source_id", "")),
                    "fields": field_changes(before, after, columns),
                })
    combined = pd.concat([current_tagged, incoming_tagged], ignore_index=True).drop_duplicates(
        subset=["record_id"], keep="last"
    )
    discarded = sum(report["discarded"] for report in key_collisions)
    return combined.loc[:, list(columns)].reset_index(drop=True), {
        "added": added, "updated": updated, "unchanged": unchanged,
        "rows_received": rows_received, "discarded": discarded,
        "collisions": key_collisions, "changes": changes,
    }


def delete_records(current: pd.DataFrame, record_ids) -> pd.DataFrame:
    ids = set(record_ids)
    if not ids or current.empty:
        return current.copy()
    tagged = with_record_ids(current)
    return tagged.loc[~tagged["record_id"].isin(ids), current.columns].reset_index(drop=True)


#: Phrases a curator writes when no targeting requirement is known.
PAM_NOT_REPORTED = (
    "unknown", "not inferred", "not reported", "none reported", "not assigned",
    "not determined", "not available", "not known", "pending", "n/a", "tbd", "none",
)
#: A PAM is written as a nucleotide motif in upper case: NGG, TTC, TTTV.
_PAM_MOTIF = re.compile(r"(?<![A-Za-z0-9])[ACGTURYNWSMKBDHV]{2,}(?![A-Za-z0-9])")


def pam_is_reported(value) -> bool:
    """Whether a PAM field states a requirement, or says none is known.

    The window filtered on exact equality with "", "unknown" or "not inferred",
    so an imported record reading "not reported", "PAM unknown" or "Unknown for
    this subtype" counted as reported evidence and was hidden from the filter
    that looks for unknowns -- in the window whose opening warning is that an
    unknown PAM is not an unediteable organism.

    A field is read as reporting nothing when it is empty, or when it contains
    one of the phrases above and no nucleotide motif. A field that states a
    motif alongside a caveat ("NGG; Type III-B not assigned") does report a
    requirement, so the motif decides.
    """
    text = str(value or "").strip()
    if not text:
        return False
    if _PAM_MOTIF.search(text):
        return True
    lowered = text.lower()
    return not any(re.search(rf"(?<![a-z0-9]){re.escape(phrase)}(?![a-z0-9])", lowered)
                   for phrase in PAM_NOT_REPORTED)
