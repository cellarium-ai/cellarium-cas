"""
Selectable postprocessing flavors for picking granular cell type calls.

Every flavor returns exactly ``NUM_CALL_SLOTS`` tuples ``(score, level, cl_name)`` where slot 1 holds the
most granular call and levels 2-4 hold the next candidates (or curated ontology levels for mapped flavors).
"""

import typing as t

from cellarium.cas.postprocessing.cell_ontology.cell_ontology_cache import CL_CELL_ROOT_NODE, CellOntologyCache
from cellarium.cas.postprocessing.cell_ontology.granularity_cache import CellGranularityCache

if t.TYPE_CHECKING:
    from cellarium.cas.postprocessing.ontology_aware import AggregatedCellOntologyScores

NUM_CALL_SLOTS = 4
BEAM_WIDTH_DEFAULT = 5
DEFAULT_FLAVOR = "depth"

Flavor = t.Callable[..., t.List[tuple]]


def validate_flavor(*, flavor: str) -> None:
    """
    Raise when *flavor* is not a registered flavor name.

    :param flavor: Flavor name to validate.
    :raises ValueError: If the flavor is unknown.
    """
    if flavor not in FLAVORS:
        raise ValueError(f"Unknown flavor '{flavor}'. Expected one of: {', '.join(FLAVOR_NAMES)}")


def flavor_uses_levels(*, flavor: str) -> bool:
    """
    Return whether *flavor* maps the selected term onto the curated granularity levels.

    :param flavor: Flavor name to check.
    :raises ValueError: If the flavor is unknown.
    """
    validate_flavor(flavor=flavor)
    return flavor != "depth"


def _score_lookup(aggregated_scores: "AggregatedCellOntologyScores") -> t.Dict[str, float]:
    """Return a term-to-score map from the aggregated scores."""
    return dict(zip(aggregated_scores.cl_names, aggregated_scores.aggregated_scores_c))


def _score_for(*, score_by_name: t.Dict[str, float], term: str, root_note: str) -> float:
    """Return the score of *term*, with the ontology root always scoring 1.0."""
    if term == root_note:
        return 1.0
    return score_by_name.get(term, 0.0)


def _root_slots(*, root_note: str) -> t.List[tuple]:
    """Return the root fallback filling every slot."""
    return [(1.0, 0, root_note)] * NUM_CALL_SLOTS


def _eligible_children(
    *,
    name: str,
    cl: CellOntologyCache,
    score_by_name: t.Dict[str, float],
    min_acceptable_score: float,
) -> t.List[str]:
    """Return the scored children of *name* whose score reaches *min_acceptable_score*, in ontology order."""
    return [
        child
        for child in cl.children_dict.get(name, [])
        if score_by_name.get(child) is not None and score_by_name[child] >= min_acceptable_score
    ]


def _map_levels(
    *,
    cl_name: str,
    granularity_cache: t.Optional[CellGranularityCache],
    score_by_name: t.Dict[str, float],
    root_note: str,
) -> t.List[tuple]:
    """
    Map *cl_name* onto curated granularity levels ``l4..l1``.

    Slot with level number ``L`` takes the first defined term scanning ``lL`` down to ``l1``; when no level
    is defined the term itself fills the slot. Scores come from *score_by_name*, missing terms score ``0.0``.

    :param cl_name: Selected ontology term to map.
    :param granularity_cache: Curated granularity cache, or ``None`` when unmapped.
    :param score_by_name: Term-to-score map.
    :param root_note: Ontology root term, which fills all slots.
    """
    if cl_name == root_note:
        return _root_slots(root_note=root_note)

    l1, l2, l3, l4 = granularity_cache.get_levels(term=cl_name) if granularity_cache is not None else (None,) * 4
    levels = (l4, l3, l2, l1)  # output slot order

    calls = []
    for offset, slot_number in enumerate((4, 3, 2, 1)):
        term = next((level for level in levels[offset:] if level is not None), cl_name)
        calls.append((_score_for(score_by_name=score_by_name, term=term, root_note=root_note), slot_number, term))
    return calls


def flavor_depth(
    *,
    aggregated_scores: "AggregatedCellOntologyScores",
    cl: CellOntologyCache,
    min_acceptable_score: float,
    granularity_cache: t.Optional[CellGranularityCache],
    root_note: str,
    use_shortest_path: bool,
    beam_width: int,
) -> t.List[tuple]:
    """Rank eligible terms by ontology depth then score, filling slots 2-4 with the next candidates."""
    if use_shortest_path:
        depth_map = cl.get_shortest_path_lengths_from_target(root_note)
    else:
        depth_map = cl.get_longest_path_lengths_from_target(root_note)

    ranked = sorted(
        (
            (score, depth_map[cl_name], cl_name)
            for score, cl_name in zip(aggregated_scores.aggregated_scores_c, aggregated_scores.cl_names)
            if score >= min_acceptable_score
        ),
        key=lambda call: (call[1], call[0]),
        reverse=True,
    )[:NUM_CALL_SLOTS]
    ranked += _root_slots(root_note=root_note)[: NUM_CALL_SLOTS - len(ranked)]
    return ranked


def flavor_depth_levels(
    *,
    aggregated_scores: "AggregatedCellOntologyScores",
    cl: CellOntologyCache,
    min_acceptable_score: float,
    granularity_cache: t.Optional[CellGranularityCache],
    root_note: str,
    use_shortest_path: bool,
    beam_width: int,
) -> t.List[tuple]:
    """Take the deepest eligible term and reconstruct its curated ``l1..l4`` levels."""
    best = flavor_depth(
        aggregated_scores=aggregated_scores,
        cl=cl,
        min_acceptable_score=min_acceptable_score,
        granularity_cache=granularity_cache,
        root_note=root_note,
        use_shortest_path=use_shortest_path,
        beam_width=beam_width,
    )[0][2]
    return _map_levels(
        cl_name=best,
        granularity_cache=granularity_cache,
        score_by_name=_score_lookup(aggregated_scores),
        root_note=root_note,
    )


def flavor_greedy(
    *,
    aggregated_scores: "AggregatedCellOntologyScores",
    cl: CellOntologyCache,
    min_acceptable_score: float,
    granularity_cache: t.Optional[CellGranularityCache],
    root_note: str,
    use_shortest_path: bool,
    beam_width: int,
) -> t.List[tuple]:
    """Walk from the root to the highest-scoring eligible child until no eligible child remains."""
    score_by_name = _score_lookup(aggregated_scores)
    endpoint = root_note
    while True:
        children = _eligible_children(
            name=endpoint, cl=cl, score_by_name=score_by_name, min_acceptable_score=min_acceptable_score
        )
        if not children:
            break
        endpoint = sorted(children, key=lambda name: score_by_name[name], reverse=True)[0]
    return _map_levels(
        cl_name=endpoint,
        granularity_cache=granularity_cache,
        score_by_name=score_by_name,
        root_note=root_note,
    )


def _rank_path(*, path: tuple, score_by_name: t.Dict[str, float], root_note: str, mode: str) -> tuple:
    """Return the ranking key of *path* for the beam flavors."""
    if mode == "endpoint":
        return (_score_for(score_by_name=score_by_name, term=path[-1], root_note=root_note), len(path))
    path_mean = sum(_score_for(score_by_name=score_by_name, term=node, root_note=root_note) for node in path) / len(
        path
    )
    return (path_mean, len(path))


def _beam_best_path(
    *,
    cl: CellOntologyCache,
    score_by_name: t.Dict[str, float],
    min_acceptable_score: float,
    root_note: str,
    beam_width: int,
    mode: str,
) -> tuple:
    """Return the best completed root-to-term path found by beam search."""
    if beam_width < 1:
        raise ValueError("beam_width must be >= 1")

    def rank(path: tuple) -> tuple:
        return _rank_path(path=path, score_by_name=score_by_name, root_note=root_note, mode=mode)

    frontier: t.List[tuple] = [(root_note,)]
    completed: t.List[tuple] = []
    while frontier:
        expanded = []
        for path in frontier:
            children = _eligible_children(
                name=path[-1], cl=cl, score_by_name=score_by_name, min_acceptable_score=min_acceptable_score
            )
            if not children:
                completed.append(path)
            else:
                expanded.extend(path + (child,) for child in children)
        if not expanded:
            break
        frontier = sorted(expanded, key=rank, reverse=True)[:beam_width]

    if not completed:
        completed = frontier
    return max(completed, key=rank)


def flavor_beam_endpoint(
    *,
    aggregated_scores: "AggregatedCellOntologyScores",
    cl: CellOntologyCache,
    min_acceptable_score: float,
    granularity_cache: t.Optional[CellGranularityCache],
    root_note: str,
    use_shortest_path: bool,
    beam_width: int,
) -> t.List[tuple]:
    """Beam-search paths ranked by the score of the last term, then map the best endpoint."""
    score_by_name = _score_lookup(aggregated_scores)
    best = _beam_best_path(
        cl=cl,
        score_by_name=score_by_name,
        min_acceptable_score=min_acceptable_score,
        root_note=root_note,
        beam_width=beam_width,
        mode="endpoint",
    )
    return _map_levels(
        cl_name=best[-1], granularity_cache=granularity_cache, score_by_name=score_by_name, root_note=root_note
    )


def flavor_beam_path_mean(
    *,
    aggregated_scores: "AggregatedCellOntologyScores",
    cl: CellOntologyCache,
    min_acceptable_score: float,
    granularity_cache: t.Optional[CellGranularityCache],
    root_note: str,
    use_shortest_path: bool,
    beam_width: int,
) -> t.List[tuple]:
    """Beam-search paths ranked by the mean score along the path, then map the best endpoint."""
    score_by_name = _score_lookup(aggregated_scores)
    best = _beam_best_path(
        cl=cl,
        score_by_name=score_by_name,
        min_acceptable_score=min_acceptable_score,
        root_note=root_note,
        beam_width=beam_width,
        mode="path_mean",
    )
    return _map_levels(
        cl_name=best[-1], granularity_cache=granularity_cache, score_by_name=score_by_name, root_note=root_note
    )


FLAVORS: t.Dict[str, Flavor] = {
    "depth": flavor_depth,
    "depth_levels": flavor_depth_levels,
    "greedy": flavor_greedy,
    "beam_endpoint": flavor_beam_endpoint,
    "beam_path_mean": flavor_beam_path_mean,
}
FLAVOR_NAMES = tuple(FLAVORS)


def run_flavor(
    *,
    flavor: str,
    aggregated_scores: "AggregatedCellOntologyScores",
    cl: CellOntologyCache,
    min_acceptable_score: float,
    granularity_cache: t.Optional[CellGranularityCache] = None,
    root_note: str = CL_CELL_ROOT_NODE,
    use_shortest_path: bool = False,
    beam_width: int = BEAM_WIDTH_DEFAULT,
) -> t.List[tuple]:
    """
    Dispatch to the registered flavor and return exactly ``NUM_CALL_SLOTS`` tuples.

    :param flavor: Registered flavor name.
    :param aggregated_scores: Aggregated CAS ontology-aware scores to select calls from.
    :param cl: Cell ontology cache providing depth maps and child links.
    :param min_acceptable_score: Minimum score for a term to be eligible, inclusive.
    :param granularity_cache: Curated granularity cache; required by every flavor except ``depth``.
    :param root_note: Ontology root term.
    :param use_shortest_path: Rank ``depth`` and ``depth_levels`` by shortest (True) or longest (False) path depth.
    :param beam_width: Beam width for the ``beam_*`` flavors.
    :raises ValueError: If the flavor is unknown, or a mapped flavor lacks a granularity resource.
    """
    validate_flavor(flavor=flavor)
    if flavor != "depth" and granularity_cache is None:
        raise ValueError(f"Flavor '{flavor}' requires a curated granularity cache")
    return FLAVORS[flavor](
        aggregated_scores=aggregated_scores,
        cl=cl,
        min_acceptable_score=min_acceptable_score,
        granularity_cache=granularity_cache,
        root_note=root_note,
        use_shortest_path=use_shortest_path,
        beam_width=beam_width,
    )
