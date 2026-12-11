"""The recorded checksums of the frozen validation bundles are recomputed.

The external-validation window states that predictions were frozen and
checksummed before outcomes were joined, and the bundles do record SHA-256
digests for the blinded input, the held-out outcomes, the frozen predictions
and the joined table. Nothing recomputed any of them. The green "frozen"
notice, and the headline correlations beneath it, would have looked identical
if a bundle file had been regenerated after the fact -- the freeze is the whole
claim of that window, and it rested on a digest no code read twice.

Digests of paths outside the repository (the released model and feature table
extracted under work/) are a record of what was used, not something
re-verifiable here, so they are reported as unchecked rather than failed.
"""

import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CRISPRHAL = ROOT / "data/external_validation/processed/CRISPRHAL_TEV_RELEASED_HOLDOUT"
GSE = ROOT / "data/external_validation/processed/YU2024_GSE196911_PURINE"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


class ValidationFreezeTests(unittest.TestCase):
    def test_the_crisprhal_bundle_still_matches_every_recorded_digest(self):
        artifacts = json.loads((CRISPRHAL / "validation_metrics.json").read_text())["artifacts"]
        named = {
            "blinded_input_sha256": "prediction_inputs_blinded.tsv",
            "heldout_outcome_sha256": "heldout_outcomes.tsv",
            "frozen_prediction_sha256": "frozen_predictions.tsv",
            "joined_sha256": "frozen_predictions_and_outcomes.tsv",
        }
        for key, filename in named.items():
            with self.subTest(file=filename):
                self.assertIn(key, artifacts)
                self.assertEqual(artifacts[key], sha256(CRISPRHAL / filename),
                                 f"{filename} no longer matches the digest frozen at "
                                 f"{artifacts.get('frozen_at_utc')}")
        self.assertIn("frozen_at_utc", artifacts)

    def test_the_gse196911_frozen_predictions_match_their_manifest(self):
        manifest = json.loads((GSE / "frozen_predictions.manifest.json").read_text())
        self.assertEqual(manifest["output_sha256"], sha256(GSE / "frozen_predictions.tsv"))
        # No outcome column may appear in the matrix the model was given.
        self.assertEqual(manifest["outcome_columns_in_model_matrix"], [])
        blinded = manifest["inputs"]["blinded_inputs"]
        self.assertEqual(blinded["sha256"], sha256(ROOT / blinded["path"]))

    def test_digests_of_files_the_repository_does_not_ship_are_recorded_not_claimed(self):
        manifest = json.loads((GSE / "frozen_predictions.manifest.json").read_text())
        unchecked = {name: entry for name, entry in manifest["inputs"].items()
                     if not (ROOT / entry["path"]).exists()}
        for name, entry in unchecked.items():
            with self.subTest(input=name):
                self.assertRegex(entry["sha256"], r"^[0-9a-f]{64}$")

    def test_the_joined_digest_is_named_for_what_it_hashes(self):
        bundle = GSE / "validation_bundle"
        metrics = json.loads((bundle / "validation_metrics.json").read_text())
        joined = sha256(bundle / "frozen_predictions_and_outcomes.tsv")
        self.assertEqual(metrics["joined_sha256"], joined)
        # The old key hashed the joined predictions-and-outcomes table while
        # calling it an input; it is kept as an alias and must agree.
        self.assertEqual(metrics.get("input_sha256", joined), joined)


if __name__ == "__main__":
    unittest.main()
