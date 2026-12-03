import typing as t

import numpy as np

from cellarium.cas.postprocessing.cell_ontology.cell_ontology_cache import CL_CELL_ROOT_NODE, CellOntologyCache
from cellarium.cas.postprocessing.flavors.config import FlavorConfig
from cellarium.cas.postprocessing.flavors.selection import SelectedCall


def select_depth_top_k(
    scores_c: np.ndarray, cl: CellOntologyCache, min_acceptable_score: float, config: FlavorConfig, top_k: int
) -> t.List[SelectedCall]:
    """
    Rank eligible terms by ontology depth, then evidence score, both descending.

    Eligible means ``score >= min_acceptable_score``. Depth is the longest (default) or shortest root path length.
    Ties keep resource order. Missing results are padded with the root and a score of 1.0, the baseline behavior
    that the other flavors deliberately avoid.

    :raises KeyError: If an eligible term has no precomputed path depth.
    """
    eligible = np.flatnonzero(scores_c >= min_acceptable_score)
    depths = cl.get_depth_array(config.use_shortest_path)[eligible]
    if (depths < 0).any():
        raise KeyError(cl.cl_names[eligible[np.argmax(depths < 0)]])
    # lexsort is stable and uses the last key as primary: depth descending, then score descending
    ranked = eligible[np.lexsort((-scores_c[eligible], -depths))][:top_k]
    calls = [SelectedCall(name=cl.cl_names[i], score=float(scores_c[i])) for i in ranked]
    return calls + [SelectedCall(name=CL_CELL_ROOT_NODE, score=1.0)] * (top_k - len(calls))


def select_depth_top1(
    scores_c: np.ndarray, cl: CellOntologyCache, min_acceptable_score: float, config: FlavorConfig
) -> SelectedCall:
    """The top-ranked baseline call; the selector of ``depth_levels``."""
    return select_depth_top_k(scores_c, cl, min_acceptable_score, config, top_k=1)[0]
