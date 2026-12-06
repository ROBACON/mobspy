"""Reversible SBML identifiers for ordered components of a species name."""

from __future__ import annotations

import re
from collections.abc import Sequence

from mobspy.constants import DOT_SEPARATOR

# Contains the reserved separator, so no valid bare meta-species has this prefix.
_ESCAPED_PREFIX = "MobsPy_dot_0_"


def encode_species(parts: Sequence[str], separator: str = DOT_SEPARATOR) -> str:
    """Keep the original spelling wherever splitting it recovers the components."""
    name = separator.join(parts)
    if separator != DOT_SEPARATOR:
        return name
    if not name.startswith(_ESCAPED_PREFIX) and name.split(separator) == list(parts):
        return name
    # In the escaped spelling every literal underscore becomes "_u". Consequently
    # "_s" can occur only at a component boundary, including next to an underscore.
    return _ESCAPED_PREFIX + "_s".join(part.replace("_", "_u") for part in parts)


def decode_species(name: str, separator: str = DOT_SEPARATOR) -> list[str]:
    if separator == DOT_SEPARATOR and name.startswith(_ESCAPED_PREFIX):
        payload = name[len(_ESCAPED_PREFIX) :]
        return [part.replace("_u", "_") for part in payload.split("_s")]
    return name.split(separator)


def display_species(name: str) -> str:
    return ".".join(decode_species(name))


def display_expression(text: str) -> str:
    """Render species identifiers inside a compiled expression or diagnostic."""
    if _ESCAPED_PREFIX not in text:
        return text.replace(DOT_SEPARATOR, ".")
    return re.sub(r"\w+", lambda match: display_species(match[0]), text)


def normalize_species_key(name: str) -> str:
    """Accept an SBML identifier or a user-facing dotted name."""
    return encode_species(name.split(".")) if "." in name else name
