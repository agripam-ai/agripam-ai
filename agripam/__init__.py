"""AgriPAM analysis and reporting utilities."""

#: Kept in step with pyproject.toml; a test fails if the two disagree.
__version__ = "1.0.0"

from .core import reverse_complement, scan_ttc_targets, score_pam

__all__ = ["__version__", "reverse_complement", "scan_ttc_targets", "score_pam"]
