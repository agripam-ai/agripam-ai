"""Turn a bank function name into annotation keywords that can actually match.

The interface lets a user mark functions that an edit must not disrupt, and the
genome window sets aside candidates whose annotated product overlaps one. That
overlap used to be tested by splitting the function name into tokens of four or
more characters and asking whether each token appeared anywhere inside the
product text. Two failures followed from that, both silent:

* ``N_free_growth`` reduced to the single token ``free``, which appears inside
  ordinary products such as "free methionine-R-sulfoxide reductase" and
  "iron-free hydrogenase", so unrelated candidates were set aside.
* ``P_solubilization`` reduced to ``solubilization``, a word no genome
  annotation uses. The gene that performs the function, for example "alkaline
  phosphatase PhoD", was never protected -- while the interface still reported
  exclusions, because the automatic screens contribute to the same count.

A protected function is therefore resolved here, against a small curated
vocabulary of words that genome annotations really use, and matched on whole
words. When a function cannot be resolved to any such word it is reported as
unenforceable rather than quietly protecting nothing: an unenforceable
protection is a measurement the software does not have, and the rest of this
project reports those instead of resolving them.
"""
import re

# Words that carry no annotation meaning on their own. "free" is here because
# it is what broke: as a bare token it matches unrelated products.
GENERIC_TOKENS = frozenset({
    "activity", "agricultural", "benefit", "breadth", "capacity", "existing",
    "free", "function", "growth", "index", "level", "other", "plant",
    "preserve", "production", "range", "rate", "score", "solubilisation",
    "solubilization", "test", "trait", "value",
})

# Curated annotation vocabulary. Each entry maps a bank function to words that
# appear in real product annotations for it. Conservative on purpose: a
# function with no dependable annotation proxy is left out, so that it is
# reported as unenforceable rather than matched by something approximate.
FUNCTION_VOCABULARY = {
    "p_solubilization": ("phosphatase", "phosphate", "phod", "phoa", "pqq",
                         "gluconate", "phosphodiesterase"),
    "phosphate_solubilization": ("phosphatase", "phosphate", "phod", "phoa", "pqq",
                                 "gluconate", "phosphodiesterase"),
    "n_free_growth": ("nitrogenase", "nif", "nifh", "nifd", "nifk", "dinitrogenase"),
    "nitrogen_fixation": ("nitrogenase", "nif", "nifh", "nifd", "nifk", "dinitrogenase"),
    "nitrogen_transformation": ("nitrate", "nitrite", "nitrogenase", "urease", "nitroreductase"),
    "glucanase": ("glucanase", "glucanohydrolase"),
    "chitinase": ("chitinase", "chitin", "chitodextrinase"),
    "catalase": ("catalase", "katg", "kate", "katalase"),
    "siderophore_production": ("siderophore", "enterobactin", "bacillibactin",
                               "pyoverdine", "isochorismate"),
    "siderophore": ("siderophore", "enterobactin", "bacillibactin",
                    "pyoverdine", "isochorismate"),
    "protease": ("protease", "peptidase", "proteinase"),
    "cellulase": ("cellulase", "cellulose", "glucosidase"),
    "amylase": ("amylase", "amylolytic"),
    "lipase": ("lipase", "esterase"),
}


def _normalise(name: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", str(name).strip().lower()).strip("_")


def _own_tokens(name: str) -> set:
    """Words from the function's own name that are specific enough to match on."""
    return {token for token in re.findall(r"[a-z0-9]+", str(name).lower())
            if len(token) >= 4 and token not in GENERIC_TOKENS}


def keywords_for(name: str) -> set:
    """Annotation words for one protected function; empty when none can be given."""
    key = _normalise(name)
    words = set(FUNCTION_VOCABULARY.get(key, ()))
    if not words:
        for vocabulary_key, vocabulary in FUNCTION_VOCABULARY.items():
            if vocabulary_key in key or key in vocabulary_key:
                words.update(vocabulary)
                break
    words.update(_own_tokens(name))
    return words


def resolve(names) -> tuple[dict, list]:
    """Split protected functions into those that can be enforced and those that cannot.

    Returns ({function: keywords}, [functions with no annotation vocabulary]).
    """
    enforceable, unenforceable = {}, []
    for name in names:
        label = str(name).strip()
        if not label:
            continue
        words = keywords_for(label)
        if words:
            enforceable[label] = words
        else:
            unenforceable.append(label)
    return enforceable, unenforceable


def matches(product_text: str, keywords) -> bool:
    """True when an annotated product names one of the keywords as a whole word.

    Whole words, not substrings: "free" must not match "iron-free hydrogenase",
    and a keyword must not match inside an unrelated longer word.
    """
    text = str(product_text or "").lower()
    if not text:
        return False
    return any(re.search(r"(?<![a-z0-9])%s(?![a-z0-9])" % re.escape(word), text)
               for word in keywords)


def matched_functions(product_text: str, enforceable: dict) -> list:
    """Which protected functions this product overlaps, for reporting per function."""
    return sorted(name for name, keywords in enforceable.items()
                  if matches(product_text, keywords))
