"""
Selection flavors: choose one endpoint from CAS ontology scores, then map it to curated L1-L4 levels written as ranked slots.

Selection never depends on mapping. Every selector has the signature
``(scores_c, cl, min_acceptable_score, config) -> SelectedCall``.
"""

import typing as t

import numpy as np

from cellarium.cas.postprocessing.cell_ontology.cell_ontology_cache import CellOntologyCache
from cellarium.cas.postprocessing.flavors.beam import select_beam_endpoint, select_beam_path_mean
from cellarium.cas.postprocessing.flavors.config import (
    DEFAULT_BEAM_WIDTH,
    FlavorConfig,
    SelectionFlavor,
)
from cellarium.cas.postprocessing.flavors.depth import select_depth_top1, select_depth_top_k
from cellarium.cas.postprocessing.flavors.greedy import select_greedy
from cellarium.cas.postprocessing.flavors.mapping import LevelCall, map_to_levels
from cellarium.cas.postprocessing.flavors.output import RankedCallColumns, output_column_names
from cellarium.cas.postprocessing.flavors.selection import SelectedCall

Selector = t.Callable[[np.ndarray, CellOntologyCache, float, FlavorConfig], SelectedCall]

# Single-call selectors. The ranked ``depth`` flavor has its own top-k entry point, ``select_depth_top_k``.
SELECTORS: t.Dict[SelectionFlavor, Selector] = {
    SelectionFlavor.DEPTH_LEVELS: select_depth_top1,
    SelectionFlavor.GREEDY: select_greedy,
    SelectionFlavor.BEAM_ENDPOINT: select_beam_endpoint,
    SelectionFlavor.BEAM_PATH_MEAN: select_beam_path_mean,
}


def select_call(
    scores_c: np.ndarray, cl: CellOntologyCache, min_acceptable_score: float, config: FlavorConfig
) -> SelectedCall:
    """
    Select one endpoint with the configured flavor.

    :raises ValueError: For the ranked ``depth`` flavors, which use :func:`select_depth_top_k`.
    """
    if config.flavor not in SELECTORS:
        raise ValueError(f"flavor '{config.flavor.value}' has no single-call selector")
    return SELECTORS[config.flavor](scores_c, cl, min_acceptable_score, config)


__all__ = [
    "DEFAULT_BEAM_WIDTH",
    "FlavorConfig",
    "RankedCallColumns",
    "LevelCall",
    "SELECTORS",
    "SelectedCall",
    "SelectionFlavor",
    "map_to_levels",
    "output_column_names",
    "select_call",
    "select_depth_top_k",
]
