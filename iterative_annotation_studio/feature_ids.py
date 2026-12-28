from __future__ import annotations

import math
import re
import unicodedata
from numbers import Integral, Real
from typing import Any, Dict, Iterable, Mapping, Tuple, TypeVar


class FeatureIdError(ValueError):
    """Raised when a value cannot cross the product Feature-ID boundary."""


class FeatureIdCollisionError(FeatureIdError):
    """Raised when distinct input identifiers collapse to one canonical ID."""


FEATURE_ID_POLICY = 'opaque_string_nfc_trimmed_v1'
_LEGACY_FEATURE_ID_RE = re.compile(r'^RMP0*([0-9]+)$', flags=re.IGNORECASE)
_CONTROL_CHARACTER_RE = re.compile(r'[\x00-\x1f\x7f]')
_NATURAL_TOKEN_RE = re.compile(r'(\d+)')
_INTERNAL_FEATURE_ID_PREFIX = '__molnet_internal__:'
DEFAULT_SPECTRUM_KEY = f'{_INTERNAL_FEATURE_ID_PREFIX}default_spectrum'
_NULL_TEXT = {'', 'nan', 'none', 'null', '<na>'}


def canonicalize_feature_id(
    value: Any,
    *,
    allow_legacy: bool = False,
    context: str = 'Feature ID',
) -> str:
    """Return a stable, opaque Feature ID string.

    Feature IDs are identifiers rather than numbers.  Text is preserved
    exactly apart from surrounding whitespace, so values such as ``M0032-p``,
    ``RMP1029``, ``Feature_12-A``, ``00123`` and Unicode labels remain
    distinct.  ``allow_legacy`` is retained only for API compatibility; legacy
    RMP spellings are no longer rewritten.
    """
    if isinstance(value, bool) or value is None:
        raise FeatureIdError(f'{context} must be a non-empty identifier.')

    if isinstance(value, Integral):
        return str(int(value))

    if isinstance(value, Real) and not isinstance(value, Integral):
        number = float(value)
        if not math.isfinite(number):
            raise FeatureIdError(f'{context} must be a finite, non-empty identifier.')
        if number.is_integer():
            return str(int(number))
        return format(number, '.15g')

    text = unicodedata.normalize('NFC', str(value).strip())
    if text.lower() in _NULL_TEXT:
        raise FeatureIdError(f'{context} must be a non-empty identifier.')
    if _CONTROL_CHARACTER_RE.search(text):
        raise FeatureIdError(f'{context} must not contain control characters: {value!r}.')
    if text.startswith(_INTERNAL_FEATURE_ID_PREFIX):
        raise FeatureIdError(
            f'{context} uses the reserved internal prefix {_INTERNAL_FEATURE_ID_PREFIX!r}.'
        )
    return text


def migrate_feature_id(value: Any, *, context: str = 'Feature ID') -> str:
    """Normalize an input Feature ID without changing its identity."""
    return canonicalize_feature_id(value, allow_legacy=True, context=context)


def require_feature_id(value: Any, *, context: str = 'Feature ID') -> str:
    """Validate an active/output Feature ID as a non-empty opaque string."""
    return canonicalize_feature_id(value, allow_legacy=False, context=context)


def optional_migrate_feature_id(value: Any, *, context: str = 'Feature ID') -> str:
    """Migrate an optional Feature ID, preserving an empty value as empty."""
    if value is None or str(value).strip().lower() in _NULL_TEXT:
        return ''
    return migrate_feature_id(value, context=context)


def optional_require_feature_id(value: Any, *, context: str = 'Feature ID') -> str:
    """Validate an optional active/output Feature ID."""
    if value is None or str(value).strip().lower() in _NULL_TEXT:
        return ''
    return require_feature_id(value, context=context)


def try_migrate_feature_id(value: Any) -> str:
    """Return a canonical input ID, or an empty string for a non-Feature value."""
    try:
        return migrate_feature_id(value)
    except FeatureIdError:
        return ''


def build_feature_id_remap(
    values: Iterable[Any],
    *,
    context: str = 'Feature IDs',
) -> Dict[str, str]:
    """Build an old-to-canonical map and reject identity collisions."""
    remap: Dict[str, str] = {}
    source_by_canonical: Dict[str, str] = {}
    for index, value in enumerate(values):
        raw = str(value).strip()
        canonical = migrate_feature_id(value, context=f'{context}[{index}]')
        previous = source_by_canonical.get(canonical)
        if previous is not None and previous != raw:
            raise FeatureIdCollisionError(
                f'{context} contain conflicting identifiers {previous!r} and {raw!r}; '
                f'both resolve to {canonical!r}.'
            )
        if raw in remap:
            raise FeatureIdCollisionError(f'{context} contain the duplicate identifier {raw!r}.')
        remap[raw] = canonical
        source_by_canonical[canonical] = raw
    return remap


T = TypeVar('T')


def migrate_feature_keyed_mapping(
    mapping: Mapping[Any, T] | None,
    *,
    context: str,
    passthrough_keys: Iterable[str] = (),
) -> Tuple[Dict[str, T], Tuple[Tuple[str, str, str], ...]]:
    """Migrate Feature-keyed data without silently overwriting collisions.

    Equal values are merged deterministically and reported in ``collisions``.
    Conflicting values raise ``FeatureIdCollisionError``.
    """
    passthrough = set(passthrough_keys)
    output: Dict[str, T] = {}
    source_by_key: Dict[str, str] = {}
    collisions = []
    for raw_key, value in (mapping or {}).items():
        source = str(raw_key).strip()
        canonical = source if source in passthrough else migrate_feature_id(
            raw_key,
            context=f'{context} key',
        )
        if canonical in output:
            previous_source = source_by_key[canonical]
            if output[canonical] != value:
                raise FeatureIdCollisionError(
                    f'{context} contains conflicting values for {previous_source!r} and '
                    f'{source!r}; both resolve to {canonical!r}.'
                )
            collisions.append((previous_source, source, canonical))
            # Prefer an already-canonical spelling when values are identical.
            if source == canonical and previous_source != canonical:
                output[canonical] = value
                source_by_key[canonical] = source
            continue
        output[canonical] = value
        source_by_key[canonical] = source
    return output, tuple(collisions)


def replace_legacy_feature_id_tokens(value: Any) -> Any:
    """Preserve user-visible text.

    Kept as a compatibility shim for older call sites that previously removed
    RMP prefixes.  RMP-prefixed values are now valid Feature IDs.
    """
    return value


def is_canonical_feature_id(value: Any) -> bool:
    try:
        return require_feature_id(value) == str(value).strip()
    except FeatureIdError:
        return False


def is_legacy_feature_id(value: Any) -> bool:
    """Return whether ``value`` uses the historical RMP spelling.

    This is diagnostic only; the spelling is a valid opaque ID and is never
    migrated or rewritten.
    """
    return bool(_LEGACY_FEATURE_ID_RE.fullmatch(str(value or '').strip()))


def feature_id_sort_key(value: Any) -> Tuple[Tuple[Any, ...], ...]:
    """Return a deterministic natural-sort key for opaque Feature IDs."""
    text = require_feature_id(value)
    return tuple(
        (0, int(token), len(token)) if token.isdigit() else (1, token.casefold(), token)
        for token in _NATURAL_TOKEN_RE.split(text)
    )
