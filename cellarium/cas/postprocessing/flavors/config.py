import typing as t
from dataclasses import dataclass
from enum import Enum

from cellarium.cas.postprocessing.cell_ontology.granularity_cache import GRANULARITY_LEVELS

DEFAULT_BEAM_WIDTH = 5
DEFAULT_DEPTH_TOP_K = 3
LEVEL_SLOTS = len(GRANULARITY_LEVELS)


class SelectionFlavor(str, Enum):
    """How the final cell type call is selected from the ontology scores."""

    DEPTH = "depth"
    # TEMPORARY: the pre-refactor implementation, kept only to verify ``depth`` against it; delete afterwards.
    DEPTH_LEGACY = "depth_legacy"
    DEPTH_LEVELS = "depth_levels"
    GREEDY = "greedy"
    BEAM_ENDPOINT = "beam_endpoint"
    BEAM_PATH_MEAN = "beam_path_mean"


_BEAM_FLAVORS = frozenset({SelectionFlavor.BEAM_ENDPOINT, SelectionFlavor.BEAM_PATH_MEAN})
_RANKED_FLAVORS = frozenset({SelectionFlavor.DEPTH, SelectionFlavor.DEPTH_LEGACY})
_DEPTH_RANKED_FLAVORS = _RANKED_FLAVORS | {SelectionFlavor.DEPTH_LEVELS}


@dataclass
class FlavorConfig:
    """
    Validated selection settings. Incompatible options are rejected, never silently ignored.

    :param flavor: Selection flavor (enum member or its string value).
    :param beam_width: Global active-frontier size of the beam flavors (positive integer). ``None`` resolves to
        :data:`DEFAULT_BEAM_WIDTH` for beam flavors; any other flavor rejects an explicit value.
    :param use_shortest_path: Rank by shortest (True) or longest (False) ontology path depth. Only the
        ``depth`` and ``depth_levels`` flavors rank by depth.
    :param fill_missing_levels: Cascade fill of empty level slots: an empty slot takes the nearest coarser
        non-empty slot. ``None`` resolves to ``True`` for flavors that write levels; the ``depth`` flavors reject
        an explicit value.

    :raises ValueError: On an unknown flavor or an option incompatible with the flavor.
    """

    flavor: SelectionFlavor = SelectionFlavor.DEPTH
    beam_width: t.Optional[int] = None
    use_shortest_path: bool = False
    fill_missing_levels: t.Optional[bool] = None

    def __post_init__(self) -> None:
        self.flavor = SelectionFlavor(self.flavor)
        if self.is_beam:
            if self.beam_width is None:
                self.beam_width = DEFAULT_BEAM_WIDTH
            if isinstance(self.beam_width, bool) or not isinstance(self.beam_width, int) or self.beam_width < 1:
                raise ValueError(f"beam_width must be a positive integer, got {self.beam_width!r}")
        elif self.beam_width is not None:
            raise ValueError(f"beam_width is only valid for beam flavors, got flavor '{self.flavor.value}'")

        if self.use_shortest_path and self.flavor not in _DEPTH_RANKED_FLAVORS:
            raise ValueError(f"use_shortest_path is not valid for flavor '{self.flavor.value}'")

        if self.writes_levels:
            if self.fill_missing_levels is None:
                self.fill_missing_levels = True
        elif self.fill_missing_levels is not None:
            raise ValueError("fill_missing_levels is only valid for flavors that write L1-L4 levels")

    @property
    def is_beam(self) -> bool:
        return self.flavor in _BEAM_FLAVORS

    @property
    def is_legacy(self) -> bool:
        return self.flavor is SelectionFlavor.DEPTH_LEGACY

    @property
    def writes_levels(self) -> bool:
        """Whether the flavor writes the curated L1-L4 levels into four ranked slots (everything but ``depth``)."""
        return self.flavor not in _RANKED_FLAVORS

    @property
    def reports_path_score(self) -> bool:
        return self.flavor is SelectionFlavor.BEAM_PATH_MEAN

    def resolve_top_k(self, top_k: t.Optional[int]) -> int:
        """
        Return the number of ranked slots: ``top_k`` (default 3) for ``depth``, always 4 for the level flavors.

        :raises ValueError: If a level flavor is asked for a count other than 4.
        """
        if not self.writes_levels:
            return DEFAULT_DEPTH_TOP_K if top_k is None else top_k
        if top_k not in (None, LEVEL_SLOTS):
            raise ValueError(
                f"flavor '{self.flavor.value}' writes {LEVEL_SLOTS} level slots; top_k must be {LEVEL_SLOTS}, got {top_k}"
            )
        return LEVEL_SLOTS

    def to_metadata(self) -> t.Dict[str, t.Any]:
        """Return the settings as a plain dict of str/int/bool, safe for ``adata.uns`` and JSON."""
        metadata: t.Dict[str, t.Any] = {"flavor": self.flavor.value}
        if self.is_beam:
            metadata["beam_width"] = self.beam_width
        if self.flavor in _DEPTH_RANKED_FLAVORS:
            metadata["use_shortest_path"] = self.use_shortest_path
        if self.writes_levels:
            metadata["fill_missing_levels"] = self.fill_missing_levels
        return metadata
