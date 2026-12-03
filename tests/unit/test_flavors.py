import anndata
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from cellarium.cas.postprocessing.cell_ontology.cell_ontology_cache import CL_CELL_ROOT_NODE, CellOntologyCache
from cellarium.cas.postprocessing.cell_ontology.granularity_cache import CellGranularityCache
from cellarium.cas.postprocessing.flavored_calls import compute_flavored_calls_single
from cellarium.cas.postprocessing.flavors import FlavorConfig, map_to_levels, select_call
from cellarium.cas.postprocessing.ontology_aware import (
    CAS_CL_SCORES_ANNDATA_OBSM_KEY,
    CAS_METADATA_ANNDATA_UNS_KEY,
    AggregatedCellOntologyScores,
    CellOntologyScoresAggregationDomain,
    CellOntologyScoresAggregationOp,
    get_most_granular_top_k_calls,
)

#   root -> A, B;  A -> A1, A2;  A1 -> A1a;  B -> B1;  A2 -> D;  B1 -> D   (D has two parents)
EDGES = {
    "root": ["A", "B"],
    "A": ["A1", "A2"],
    "A1": ["A1a"],
    "B": ["B1"],
    "A2": ["D"],
    "B1": ["D"],
}
LABELS = ["root", "A", "B", "A1", "A2", "B1", "A1a", "D"]
ID = {label: CL_CELL_ROOT_NODE if label == "root" else f"CL:{i:07d}" for i, label in enumerate(LABELS)}
LABEL_OF = {v: k for k, v in ID.items()}
LONGEST = {"root": 0, "A": 1, "B": 1, "A1": 2, "A2": 2, "B1": 2, "A1a": 3, "D": 3}
SHORTEST = {**LONGEST, "D": 3}


def _resource(edges=EDGES):
    return {
        "cl_names": [ID[x] for x in LABELS],
        "cell_ontology_term_id_to_cell_type": {ID[x]: x for x in LABELS},
        "children_dictionary": {ID[p]: [ID[c] for c in cs] for p, cs in edges.items()},
        "shortest_path_lengths_from_cell_root": {ID[k]: v for k, v in SHORTEST.items()},
        "longest_path_lengths_from_cell_root": {ID[k]: v for k, v in LONGEST.items()},
    }


@pytest.fixture
def cl():
    return CellOntologyCache(_resource())


def scores(**by_label) -> np.ndarray:
    vector = np.zeros(len(LABELS))
    for label, value in by_label.items():
        vector[LABELS.index(label)] = value
    return vector


def pick(cl, flavor, vector, threshold=0.2, **kwargs):
    selected = select_call(vector, cl, threshold, FlavorConfig(flavor=flavor, **kwargs))
    return LABEL_OF[selected.name], selected


def test_greedy_cannot_cross_ineligible_intermediate(cl):
    # A1 is below threshold, so the better-supported A1a below it is unreachable.
    label, _ = pick(cl, "greedy", scores(A=0.9, B=0.5, A1=0.1, A2=0.8, A1a=0.99))
    assert label == "A2"


def test_threshold_is_inclusive(cl):
    assert pick(cl, "greedy", scores(A=0.2))[0] == "A"
    assert pick(cl, "greedy", scores(A=np.nextafter(0.2, 0)))[0] == "root"


def test_ties_break_on_cl_id_ascending(cl):
    assert pick(cl, "greedy", scores(A=0.5, B=0.5))[0] == "A"
    assert pick(cl, "beam_endpoint", scores(A=0.5, B=0.5))[0] == "A"


def test_nothing_eligible_returns_root_with_its_own_evidence(cl):
    label, selected = pick(cl, "beam_path_mean", scores(root=0.7, A=0.1))
    assert (label, selected.score, selected.path_score) == ("root", 0.7, None)


def test_beam_endpoint_and_path_mean_can_disagree(cl):
    vector = scores(A=0.3, A1=0.99, B=0.9, B1=0.5)
    assert pick(cl, "beam_endpoint", vector, beam_width=2)[0] == "A1"
    label, selected = pick(cl, "beam_path_mean", vector, beam_width=2)
    assert label == "B1"
    assert selected.score == 0.5  # endpoint evidence kept apart from the path mean
    assert selected.path_score == pytest.approx(0.7)


def test_pruned_candidates_never_become_endpoints(cl):
    # width 1 prunes A at the first step; neither A nor anything below it may be returned.
    assert pick(cl, "beam_endpoint", scores(A=0.3, A1=0.99, B=0.9, B1=0.5), beam_width=1)[0] == "B1"


def test_completed_candidate_survives_while_other_branches_continue(cl):
    # B completes at step 1 (score .9); the A branch keeps expanding to weaker endpoints.
    vector = scores(A=0.5, A1=0.6, A2=0.55, B=0.9)
    assert pick(cl, "beam_endpoint", vector, beam_width=2)[0] == "B"


def test_multiple_inheritance_keeps_best_path_to_shared_endpoint(cl):
    vector = scores(A=0.9, A2=0.9, B=0.2, B1=0.2, D=0.5)
    label, selected = pick(cl, "beam_path_mean", vector, beam_width=4)
    assert label == "D"
    assert selected.path_score == pytest.approx((0.9 + 0.9 + 0.5) / 3)


@pytest.mark.parametrize("flavor", ["beam_endpoint", "beam_path_mean"])
def test_width_one_reproduces_greedy(cl, flavor):
    rng = np.random.default_rng(0)
    for _ in range(200):
        vector = rng.choice([0.0, 0.1, 0.3, 0.5, 0.9], size=len(LABELS))
        assert pick(cl, flavor, vector, beam_width=1)[0] == pick(cl, "greedy", vector)[0]


def test_depth_levels_matches_baseline_top1_and_ignores_mapping(cl):
    vector = scores(A=0.9, A1=0.5, A1a=0.4, B=0.9)
    aggregated = AggregatedCellOntologyScores(
        CellOntologyScoresAggregationOp.MEAN,
        CellOntologyScoresAggregationDomain.ALL_CELLS,
        0.0,
        vector,
        np.ones(len(LABELS)),
        cl.cl_labels,
        cl.cl_names,
    )
    ((score, _, name),) = get_most_granular_top_k_calls(aggregated, cl, 0.2, top_k=1)
    _, selected = pick(cl, "depth_levels", vector)
    assert (selected.name, selected.score) == (name, score)

    # The winner (A1a) has no curated mapping: it stays the winner, with null levels.
    granularity = CellGranularityCache({ID["A"]: {"l1": ID["A"]}})
    levels = map_to_levels(selected, vector, cl, granularity, fill_missing_levels=True)
    assert LABEL_OF[selected.name] == "A1a"
    assert all(call.name is None and call.score is None for call in levels)


def test_levels_use_own_scores_and_l3_alone_fills_l4(cl):
    vector = scores(A=0.9, B=0.05, A1=0.6)
    granularity = CellGranularityCache({ID["A1"]: {"l1": ID["B"], "l2": ID["A"], "l3": ID["A1"]}})
    _, selected = pick(cl, "greedy", vector)
    filled = map_to_levels(selected, vector, cl, granularity, fill_missing_levels=True)
    assert [LABEL_OF[call.name] for call in filled] == ["A1", "A1", "A", "B"]  # slots 1..4 = L4..L1
    assert filled[3].score == 0.05  # below threshold, still reported from its own term
    strict = map_to_levels(selected, vector, cl, granularity, fill_missing_levels=False)
    assert strict[0].name is None
    # Cascade: every empty slot takes the nearest coarser non-empty one; stays null if none is.
    only_l1 = CellGranularityCache({ID["A1"]: {"l1": ID["A"]}})
    assert [c.name for c in map_to_levels(selected, vector, cl, only_l1, True)] == [ID["A"]] * 4
    assert [c.name for c in map_to_levels(selected, vector, cl, only_l1, False)] == [None, None, None, ID["A"]]
    l2_only = CellGranularityCache({ID["A1"]: {"l2": ID["A"]}})
    assert [c.name for c in map_to_levels(selected, vector, cl, l2_only, True)] == [ID["A"]] * 3 + [None]


def test_cycle_is_rejected():
    cyclic = CellOntologyCache(_resource({**EDGES, "D": ["A"]}))
    with pytest.raises(ValueError, match="cycle"):
        select_call(scores(A=0.5), cyclic, 0.2, FlavorConfig(flavor="greedy"))


@pytest.mark.parametrize(
    "kwargs",
    [
        {"flavor": "greedy", "beam_width": 3},
        {"flavor": "beam_endpoint", "beam_width": 0},
        {"flavor": "greedy", "use_shortest_path": True},
        {"flavor": "depth", "fill_missing_levels": True},
        {"flavor": "nope"},
    ],
)
def test_incompatible_options_are_rejected(kwargs):
    with pytest.raises(ValueError):
        FlavorConfig(**kwargs)


def test_top_k_is_four_for_level_flavors():
    assert FlavorConfig().resolve_top_k(None) == 3
    assert FlavorConfig(flavor="greedy").resolve_top_k(None) == 4
    assert FlavorConfig(flavor="greedy").resolve_top_k(4) == 4
    with pytest.raises(ValueError):
        FlavorConfig(flavor="greedy").resolve_top_k(3)


def test_fill_missing_levels_defaults_to_true_and_is_recorded():
    assert FlavorConfig(flavor="greedy").to_metadata()["fill_missing_levels"] is True
    assert FlavorConfig(flavor="greedy", fill_missing_levels=False).to_metadata()["fill_missing_levels"] is False


def test_single_cell_output_writes_levels_into_ranked_slots(cl):
    matrix = np.stack([scores(A=0.9, A2=0.8), scores(B=0.7)])
    adata = anndata.AnnData(X=np.zeros((2, 1)))
    adata.obsm[CAS_CL_SCORES_ANNDATA_OBSM_KEY] = sp.csr_matrix(matrix)
    adata.uns[CAS_METADATA_ANNDATA_UNS_KEY] = {"cl_names": cl.cl_names, "cl_labels": cl.cl_labels}
    granularity = CellGranularityCache({ID["A2"]: {"l1": ID["A"], "l2": ID["A2"]}})

    config = FlavorConfig(flavor="beam_path_mean", beam_width=2, fill_missing_levels=False)
    compute_flavored_calls_single(adata, cl, granularity, 0.2, config, obs_prefix="p")

    obs = adata.obs
    assert pd.isna(obs["p_label_1"]).all()  # L4 undefined for A2 by default
    assert obs["p_label_3"].iloc[0] == "A2" and obs["p_label_4"].iloc[0] == "A"  # L2, L1
    assert pd.isna(obs["p_label_4"].iloc[1])  # cell 1's endpoint has no curated mapping
    assert obs["p_path_score_1"].iloc[0] == pytest.approx(0.85)
    assert not any("_l1_" in column for column in obs.columns)
    assert adata.uns["cas_postprocessing"]["p"]["beam_width"] == 2
