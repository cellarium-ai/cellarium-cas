import typing as t
from dataclasses import dataclass

import numpy as np

from cellarium.cas.postprocessing.cell_ontology.cell_ontology_cache import CellOntologyCache
from cellarium.cas.postprocessing.cell_ontology.granularity_cache import GRANULARITY_LEVELS, CellGranularityCache
from cellarium.cas.postprocessing.flavors.selection import SelectedCall


@dataclass(frozen=True)
class LevelCall:
    """One curated level: the CL ID and that term's own score from the input vector (both ``None`` if undefined)."""

    name: t.Optional[str]
    score: t.Optional[float]


def map_to_levels(
    selected: SelectedCall,
    scores_c: np.ndarray,
    cl: CellOntologyCache,
    granularity_cache: CellGranularityCache,
    fill_missing_levels: bool,
) -> t.List[LevelCall]:
    """
    Look up the selected endpoint's curated L1-L4 mapping as ranked slots. Never alters the selection.

    Slot 1 is the most granular level (L4) and slot 4 the coarsest (L1), like the ranks of the ``depth`` flavor.
    Each slot's score is read from ``scores_c`` for that slot's own term; the selection threshold is not
    reapplied. With ``fill_missing_levels`` an empty slot takes the nearest coarser non-empty slot (name and
    score of the donor); a slot stays empty only if every coarser slot is empty.

    :returns: ``len(GRANULARITY_LEVELS)`` :class:`LevelCall` values, slot 1 first.
    """
    names = granularity_cache.get_levels(selected.name)

    def level_call(name: t.Optional[str]) -> LevelCall:
        idx = cl.cl_names_to_idx_map.get(name)
        return LevelCall(name=name, score=None if idx is None else float(scores_c[idx]))

    slots = [level_call(names[level]) for level in reversed(GRANULARITY_LEVELS)]
    if fill_missing_levels:
        # finest to coarsest would copy a still-empty neighbour; coarsest first lets donors cascade down
        for i in range(len(slots) - 2, -1, -1):
            if slots[i].name is None:
                slots[i] = slots[i + 1]
    return slots
