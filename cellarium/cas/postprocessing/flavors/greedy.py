import numpy as np

from cellarium.cas.postprocessing.cell_ontology.cell_ontology_cache import CellOntologyCache
from cellarium.cas.postprocessing.flavors.config import FlavorConfig
from cellarium.cas.postprocessing.flavors.selection import ScoredOntology, SelectedCall


def select_greedy(
    scores_c: np.ndarray, cl: CellOntologyCache, min_acceptable_score: float, config: FlavorConfig
) -> SelectedCall:
    """
    Walk from the root, always stepping to the highest-scoring eligible immediate child.

    Stops at the first node without an eligible child (it may be an internal term). Ties break on CL ID
    ascending. No backtracking and no depth criterion.
    """
    ontology = ScoredOntology(cl, scores_c, min_acceptable_score)
    node = ontology.root
    children = ontology.eligible_children(node)
    while children:
        node = min(children, key=lambda child: (-ontology.score(child), child))
        children = ontology.eligible_children(node)
    return SelectedCall(name=node, score=ontology.score(node))
