import typing as t
from dataclasses import dataclass

import numpy as np

from cellarium.cas.postprocessing.cell_ontology.cell_ontology_cache import CellOntologyCache
from cellarium.cas.postprocessing.flavors.config import FlavorConfig
from cellarium.cas.postprocessing.flavors.selection import ScoredOntology, SelectedCall


@dataclass(frozen=True)
class _Candidate:
    """A root-to-endpoint path. ``total`` sums the evidence of every non-root node on it."""

    path: t.Tuple[str, ...]
    total: float

    @property
    def endpoint(self) -> str:
        return self.path[-1]

    @property
    def mean(self) -> float:
        return self.total / (len(self.path) - 1)

    def extend(self, term: str, score: float) -> "_Candidate":
        return _Candidate(path=self.path + (term,), total=self.total + score)


# The scoring boundary: ranks a candidate; never controls traversal, thresholds, completion or mapping.
RankFn = t.Callable[[_Candidate, ScoredOntology], float]


def _rank_endpoint(candidate: _Candidate, ontology: ScoredOntology) -> float:
    return ontology.score(candidate.endpoint)


def _rank_path_mean(candidate: _Candidate, ontology: ScoredOntology) -> float:
    return candidate.mean


def _prune(generated: t.List[_Candidate], order: t.Callable[[_Candidate], t.Any], beam_width: int):
    """Keep the best path per endpoint, then the best ``beam_width`` candidates (one global frontier)."""
    # Candidates generated in one iteration share a path length, so the larger evidence sum dominates.
    best: t.Dict[str, _Candidate] = {}
    for candidate in generated:
        kept = best.get(candidate.endpoint)
        if kept is None or (-candidate.total, candidate.path) < (-kept.total, kept.path):
            best[candidate.endpoint] = candidate
    return sorted(best.values(), key=order)[:beam_width]


def _select_beam(ontology: ScoredOntology, beam_width: int, rank: RankFn, report_path_score: bool) -> SelectedCall:
    """
    Beam search over the threshold-reachable ontology.

    Completed candidates (no eligible child) leave the frontier and do not use beam slots; pruned candidates are
    never endpoints. Runs until the frontier is empty, then picks the best completed candidate by ``rank``.
    Ties: endpoint CL ID ascending, then lexicographic path.
    """
    if not ontology.eligible_children(ontology.root):
        return ontology.no_call()

    def order(candidate: _Candidate):
        return (-rank(candidate, ontology), candidate.endpoint, candidate.path)

    active = [_Candidate(path=(ontology.root,), total=0.0)]
    completed: t.List[_Candidate] = []
    while active:
        generated = []
        for candidate in active:
            children = ontology.eligible_children(candidate.endpoint)
            if not children:
                completed.append(candidate)
            generated.extend(candidate.extend(child, ontology.score(child)) for child in children)
        active = _prune(generated, order, beam_width)

    best = min(completed, key=order)
    return SelectedCall(
        name=best.endpoint,
        score=ontology.score(best.endpoint),
        path_score=best.mean if report_path_score else None,
    )


def select_beam_endpoint(
    scores_c: np.ndarray, cl: CellOntologyCache, min_acceptable_score: float, config: FlavorConfig
) -> SelectedCall:
    """Beam search ranked by the current endpoint's evidence score."""
    ontology = ScoredOntology(cl, scores_c, min_acceptable_score)
    return _select_beam(ontology, config.beam_width, _rank_endpoint, report_path_score=False)


def select_beam_path_mean(
    scores_c: np.ndarray, cl: CellOntologyCache, min_acceptable_score: float, config: FlavorConfig
) -> SelectedCall:
    """Beam search ranked by the mean evidence along the root-excluded path."""
    ontology = ScoredOntology(cl, scores_c, min_acceptable_score)
    return _select_beam(ontology, config.beam_width, _rank_path_mean, report_path_score=True)
