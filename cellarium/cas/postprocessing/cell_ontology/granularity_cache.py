import typing as t

LEVEL_KEYS = ("l1", "l2", "l3", "l4")
UNKNOWN_LEVEL_VALUES = frozenset({"", "unknown", "none", "null"})
Levels = t.Tuple[t.Optional[str], t.Optional[str], t.Optional[str], t.Optional[str]]


def _normalize_level_value(*, value: t.Any) -> t.Optional[str]:
    """Return *value* as a level term, or ``None`` when the level is undefined."""
    if value is None:
        return None
    if isinstance(value, str) and value.strip().lower() in UNKNOWN_LEVEL_VALUES:
        return None
    return value


class CellGranularityCache:
    """
    A cache for curated cell ontology granularity levels, populated from a precomputed resource dict.

    Attributes:
        levels_by_name (dict): Mapping from term ID to normalized ``(l1, l2, l3, l4)`` tuple.
    """

    def __init__(self, resource: t.Dict[str, t.Any]) -> None:
        """
        Normalize every level value once, at construction.

        :param resource: Dict mapping term ID to ``{"l1": ..., "l2": ..., "l3": ..., "l4": ...}``.
        """
        self.levels_by_name: t.Dict[str, Levels] = {}
        for term, raw_levels in resource.items():
            raw_levels = raw_levels if isinstance(raw_levels, dict) else {}
            self.levels_by_name[term] = tuple(_normalize_level_value(value=raw_levels.get(key)) for key in LEVEL_KEYS)

    def get_levels(self, *, term: str) -> Levels:
        """
        Return normalized ``(l1, l2, l3, l4)`` levels for *term*.

        :param term: Cell Ontology term ID.
        :return: Level tuple; unknown terms give ``(None, None, None, None)``.
        """
        return self.levels_by_name.get(term, (None, None, None, None))
