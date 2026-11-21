"""Finding a name in a feature's text without finding it inside another word.

Annotation labels are matched against lists of short names — ``nat``, ``bla``,
``pri``, ``psi``, ``lac``, ``tag``, ``mcs``. A plain ``keyword in text`` test
finds every one of them inside unrelated words: *nat* in "terminator", *pri*
in "primer", *psi* in "trypsin", *lac* in "galactosidase", *tag* in "vintage".
Each of those produced a wrong finding somewhere in CloneOne.

A keyword is therefore matched at word edges, where a word is a run of letters
and digits. A space in a keyword matches any run of whitespace, so "multiple
cloning" and "npt ii" still match as phrases.

What this gives up: a keyword glued to other letters, such as ``bla`` inside
"blaTEM". A category that is missed is reported as missing and can be added by
hand; a category invented from three letters inside another word cannot be
seen at all.
"""

from __future__ import annotations

import re
from collections.abc import Iterable, Sequence
from functools import lru_cache


@lru_cache(maxsize=256)
def keyword_pattern(keywords: tuple[str, ...]) -> re.Pattern[str]:
    """One pattern matching any of these keywords as whole words."""

    alternatives = "|".join(
        r"\s+".join(re.escape(part) for part in keyword.casefold().split())
        for keyword in keywords
        if str(keyword).strip()
    )
    if not alternatives:
        return re.compile(r"(?!)")  # matches nothing
    return re.compile(rf"(?<!\w)(?:{alternatives})(?!\w)")


def matches_keyword(text: str, keywords: Iterable[str]) -> bool:
    """True when the text contains one of these keywords as a word."""

    return keyword_pattern(tuple(keywords)).search(str(text).casefold()) is not None


def found_keyword(text: str, keywords: Iterable[str]) -> str:
    """The first keyword found as a word, or an empty string."""

    found = keyword_pattern(tuple(keywords)).search(str(text).casefold())
    return found.group().strip() if found else ""


def matching_keywords(text: str, keywords: Sequence[str]) -> list[str]:
    """Every keyword that appears in the text as a word, in the order given."""

    lowered = str(text).casefold()
    return [
        keyword for keyword in keywords if keyword_pattern((keyword,)).search(lowered) is not None
    ]
