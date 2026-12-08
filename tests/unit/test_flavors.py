"""
Unit tests for the postprocessing flavors.

Synthetic ontology::

    CL:0000000 root
      CL:0000001
        CL:0000002
          CL:0000003
      CL:0000004
        CL:0000005
          CL:0000006
"""

import typing as t

import pytest

from cellarium.cas.postprocessing.cell_ontology.cell_ontology_cache import CellOntologyCache
from cellarium.cas.postprocessing.cell_ontology.granularity_cache import CellGranularityCache
from cellarium.cas.postprocessing.flavors import (
    flavor_depth,
    flavor_greedy,
    run_flavor,
)
from cellarium.cas.postprocessing.ontology_aware import (
    AggregatedCellOntologyScores,
    CellOntologyScoresAggregationDomain,
    CellOntologyScoresAggregationOp,
)

CL_NAMES = [
    "CL:0000000",
    "CL:0000001",
    "CL:0000002",
    "CL:0000003",
    "CL:0000004",
    "CL:0000005",
    "CL:0000006",
]
ROOT = "CL:0000000"

ONTOLOGY_RESOURCE = {
    "cl_names": CL_NAMES,
    "cell_ontology_term_id_to_cell_type": {name: f"label {name}" for name in CL_NAMES},
    "children_dictionary": {
        ROOT: ["CL:0000001", "CL:0000004"],
        "CL:0000001": ["CL:0000002"],
        "CL:0000002": ["CL:0000003"],
        "CL:0000003": [],
        "CL:0000004": ["CL:0000005"],
        "CL:0000005": ["CL:0000006"],
        "CL:0000006": [],
    },
    "shortest_path_lengths_from_cell_root": {
        ROOT: 0,
        "CL:0000001": 1,
        "CL:0000002": 2,
        "CL:0000003": 3,
        "CL:0000004": 1,
        "CL:0000005": 2,
        "CL:0000006": 3,
    },
    "longest_path_lengths_from_cell_root": {
        ROOT: 0,
        "CL:0000001": 1,
        "CL:0000002": 2,
        "CL:0000003": 3,
        "CL:0000004": 1,
        "CL:0000005": 2,
        "CL:0000006": 3,
    },
}

GRANULARITY_RESOURCE = {
    "CL:0000001": {"l1": "CL:0000001", "l2": None, "l3": None, "l4": None},
    "CL:0000002": {"l1": "CL:0000001", "l2": "CL:0000002", "l3": None, "l4": None},
    "CL:0000003": {"l1": "CL:0000001", "l2": "CL:0000002", "l3": "CL:0000003", "l4": "CL:0000003"},
    "CL:0000004": {"l1": "CL:0000004", "l2": None, "l3": None, "l4": None},
    "CL:0000005": {"l1": "CL:0000004", "l2": "CL:0000005", "l3": None, "l4": None},
    "CL:0000006": {"l1": "CL:0000004", "l2": "CL:0000005", "l3": "CL:0000006", "l4": "CL:0000006"},
}

BASE_SCORES = {
    ROOT: 0.0,
    "CL:0000001": 0.9,
    "CL:0000002": 0.8,
    "CL:0000003": 0.7,
    "CL:0000004": 0.4,
    "CL:0000005": 0.95,
    "CL:0000006": 0.9,
}


def _cl() -> CellOntologyCache:
    return CellOntologyCache(ONTOLOGY_RESOURCE)


def _granularity_cache() -> CellGranularityCache:
    return CellGranularityCache(GRANULARITY_RESOURCE)


def _scores(scores: t.Dict[str, float], cl_names: t.List[str] = CL_NAMES) -> AggregatedCellOntologyScores:
    return AggregatedCellOntologyScores(
        aggregation_op=CellOntologyScoresAggregationOp.MEAN,
        aggregation_domain=CellOntologyScoresAggregationDomain.ALL_CELLS,
        threshold=0.0,
        aggregated_scores_c=[scores.get(name, 0.0) for name in cl_names],
        fraction_over_threshold_c=[1.0] * len(cl_names),
        cl_labels=[f"label {name}" for name in cl_names],
        cl_names=cl_names,
    )


def _names(calls: t.List[tuple]) -> t.List[str]:
    return [call[2] for call in calls]


def _call_scores(calls: t.List[tuple]) -> t.List[float]:
    return [call[0] for call in calls]


def _run(**kwargs) -> t.List[tuple]:
    params = dict(flavor="depth", aggregated_scores=_scores(BASE_SCORES), cl=_cl(), min_acceptable_score=0.2)
    params.update(kwargs)
    return run_flavor(**params)


def test_depth_ranks_by_depth_then_score():
    calls = _run()
    assert _names(calls) == ["CL:0000006", "CL:0000003", "CL:0000005", "CL:0000002"]
    assert _call_scores(calls) == [0.9, 0.7, 0.95, 0.8]


def test_depth_pads_with_root():
    calls = _run(aggregated_scores=_scores({ROOT: 0.0, "CL:0000004": 0.4}))
    assert _names(calls) == ["CL:0000004", ROOT, ROOT, ROOT]
    assert _call_scores(calls) == [0.4, 1.0, 1.0, 1.0]


def test_depth_shortest_path_ranking():
    cl = _cl()
    cl._shortest_path_lengths = {
        ROOT: 0,
        "CL:0000001": 5,
        "CL:0000002": 6,
        "CL:0000003": 7,
        "CL:0000004": 1,
        "CL:0000005": 2,
        "CL:0000006": 3,
    }
    calls = flavor_depth(
        aggregated_scores=_scores(BASE_SCORES),
        cl=cl,
        min_acceptable_score=0.2,
        granularity_cache=None,
        root_note=ROOT,
        use_shortest_path=True,
        beam_width=5,
    )
    assert _names(calls) == ["CL:0000003", "CL:0000002", "CL:0000001", "CL:0000006"]


def test_depth_ties_keep_cl_names_order():
    scores = dict(BASE_SCORES, **{"CL:0000003": 0.7, "CL:0000006": 0.7})
    calls = _run(aggregated_scores=_scores(scores))
    names = _names(calls)
    assert names.index("CL:0000003") < names.index("CL:0000006")


def test_depth_levels_maps_curated_levels():
    calls = _run(flavor="depth_levels", granularity_cache=_granularity_cache())
    assert _names(calls) == ["CL:0000006", "CL:0000006", "CL:0000005", "CL:0000004"]
    assert _call_scores(calls) == [0.9, 0.9, 0.95, 0.4]


def test_greedy_follows_best_child():
    calls = _run(flavor="greedy", granularity_cache=_granularity_cache())
    assert _names(calls) == ["CL:0000003", "CL:0000003", "CL:0000002", "CL:0000001"]
    assert _call_scores(calls) == [0.7, 0.7, 0.8, 0.9]


def test_beam_endpoint_prefers_best_endpoint_score():
    calls = _run(flavor="beam_endpoint", granularity_cache=_granularity_cache())
    assert _names(calls)[0] == "CL:0000006"


def test_beam_flavors_rank_paths_differently():
    scores = {
        ROOT: 0.0,
        "CL:0000001": 0.8,
        "CL:0000002": 0.85,
        "CL:0000003": 0.8,
        "CL:0000004": 0.2,
        "CL:0000005": 0.2,
        "CL:0000006": 0.95,
    }
    endpoint = _run(flavor="beam_endpoint", aggregated_scores=_scores(scores), granularity_cache=_granularity_cache())
    path_mean = _run(flavor="beam_path_mean", aggregated_scores=_scores(scores), granularity_cache=_granularity_cache())
    assert _names(endpoint)[0] == "CL:0000006"
    assert _names(path_mean)[0] == "CL:0000003"


def test_min_acceptable_score_is_inclusive():
    scores = dict(BASE_SCORES, **{"CL:0000006": 0.2, "CL:0000003": 0.2, "CL:0000005": 0.2})
    calls = _run(aggregated_scores=_scores(scores), min_acceptable_score=0.2)
    assert "CL:0000006" in _names(calls)


def test_map_levels_repeats_selected_term_when_levels_missing():
    partial = _run(
        aggregated_scores=_scores({ROOT: 0.0, "CL:0000001": 0.9, "CL:0000002": 0.9}),
        flavor="greedy",
        granularity_cache=_granularity_cache(),
    )
    assert _names(partial) == ["CL:0000002", "CL:0000002", "CL:0000002", "CL:0000001"]

    leaf = _run(
        aggregated_scores=_scores({ROOT: 0.0, "CL:0000001": 0.9}),
        flavor="greedy",
        granularity_cache=_granularity_cache(),
    )
    assert _names(leaf) == ["CL:0000001"] * 4


def test_no_eligible_term_falls_back_to_root():
    calls = _run(aggregated_scores=_scores({}), min_acceptable_score=0.2)
    assert calls == [(1.0, 0, ROOT)] * 4


def test_unknown_flavor_raises():
    with pytest.raises(ValueError, match="Unknown flavor"):
        _run(flavor="nope")


def test_beam_width_must_be_positive():
    with pytest.raises(ValueError, match="beam_width must be >= 1"):
        _run(flavor="beam_endpoint", granularity_cache=_granularity_cache(), beam_width=0)


def test_mapped_flavor_requires_granularity_cache():
    with pytest.raises(ValueError, match="requires a curated granularity cache"):
        _run(flavor="greedy")


def test_greedy_returns_root_slots_when_no_eligible_child():
    calls = _run(flavor="greedy", granularity_cache=_granularity_cache(), aggregated_scores=_scores({}))
    assert calls == [(1.0, 0, ROOT)] * 4


def test_granularity_cache_normalizes_unknown_level_values():
    cache = CellGranularityCache(
        {
            "CL:0000001": {"l1": "", "l2": "UNKNOWN", "l3": " null ", "l4": "CL:0000002"},
            "CL:0000004": "not-a-dict",
        }
    )
    assert cache.get_levels(term="CL:0000001") == (None, None, None, "CL:0000002")
    assert cache.get_levels(term="CL:0000004") == (None, None, None, None)
    assert cache.get_levels(term="CL:9999999") == (None, None, None, None)
