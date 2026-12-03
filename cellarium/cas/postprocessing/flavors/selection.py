import typing as t
from dataclasses import dataclass

import numpy as np

from cellarium.cas.postprocessing.cell_ontology.cell_ontology_cache import CL_CELL_ROOT_NODE, CellOntologyCache


@dataclass(frozen=True)
class SelectedCall:
    """
    The endpoint chosen by a flavor, before any L1-L4 mapping.

    :param name: CL ID of the endpoint. The ontology root means "no specific call".
    :param score: The endpoint's own evidence score from the input score vector.
    :param path_score: Mean evidence of the selected path (``beam_path_mean`` only); not a CAS score or confidence.
    """

    name: str
    score: float
    path_score: t.Optional[float] = None


class ScoredOntology:
    """
    A read-only view of the ontology adjacency paired with one score vector.

    Traversal flavors walk ``children_dict`` directly. A term missing from the response has score 0; nothing is
    interpolated and no intermediate node is skipped.
    """

    def __init__(
        self,
        cl: CellOntologyCache,
        scores_c: np.ndarray,
        min_acceptable_score: float,
        root: str = CL_CELL_ROOT_NODE,
    ) -> None:
        cl.validate_children_graph()
        self.root = root
        self._cl = cl
        self._scores_c = scores_c
        self._min_acceptable_score = min_acceptable_score

    def score(self, term: str) -> float:
        return float(self._scores_c[self._cl.cl_names_to_idx_map[term]])

    def eligible_children(self, term: str) -> t.List[str]:
        """Return immediate children with ``score >= min_acceptable_score``, ordered by CL ID ascending."""
        children = set(self._cl.children_dict.get(term, ()))
        return sorted(child for child in children if self.score(child) >= self._min_acceptable_score)

    def no_call(self) -> SelectedCall:
        """Return the explicit root "no specific call" outcome with the root's available evidence."""
        return SelectedCall(name=self.root, score=self.score(self.root))
