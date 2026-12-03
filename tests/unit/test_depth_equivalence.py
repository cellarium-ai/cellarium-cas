"""The ``depth`` flavor must reproduce the pre-refactor implementation (``depth_legacy``) exactly."""

import anndata
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from cellarium.cas.postprocessing.call_dispatch import compute_calls_cluster, compute_calls_knn, compute_calls_single
from cellarium.cas.postprocessing.cell_ontology.cell_ontology_cache import CellOntologyCache
from cellarium.cas.postprocessing.flavors import FlavorConfig, select_depth_top_k
from cellarium.cas.postprocessing.ontology_aware import (
    CAS_CL_SCORES_ANNDATA_OBSM_KEY,
    CAS_METADATA_ANNDATA_UNS_KEY,
    AggregatedCellOntologyScores,
    CellOntologyScoresAggregationDomain,
    CellOntologyScoresAggregationOp,
    get_most_granular_top_k_calls,
)
from tests.unit.test_flavors import LABELS, _resource

# few distinct values so ties on depth and score, and scores exactly at the threshold, are common
SCORE_VALUES = [0.0, 0.05, 0.2, 0.2, 0.5, 0.9]
THRESHOLD = 0.2


@pytest.fixture
def cl():
    return CellOntologyCache(_resource())


@pytest.mark.parametrize("use_shortest_path", [False, True])
@pytest.mark.parametrize("top_k", [1, 3, 10])  # 10 > number of terms: exercises root padding
def test_selector_matches_legacy_on_random_scores(cl, top_k, use_shortest_path):
    rng = np.random.default_rng(1)
    config = FlavorConfig(flavor="depth", use_shortest_path=use_shortest_path)
    for _ in range(300):
        scores_c = rng.choice(SCORE_VALUES, size=len(LABELS))
        aggregated = AggregatedCellOntologyScores(
            CellOntologyScoresAggregationOp.MEAN,
            CellOntologyScoresAggregationDomain.ALL_CELLS,
            0.0,
            scores_c,
            np.ones(len(LABELS)),
            cl.cl_labels,
            cl.cl_names,
        )
        legacy = get_most_granular_top_k_calls(aggregated, cl, THRESHOLD, top_k, use_shortest_path=use_shortest_path)
        new = select_depth_top_k(scores_c, cl, THRESHOLD, config, top_k)
        assert [(c.score, c.name) for c in new] == [(score, name) for score, _, name in legacy]


@pytest.fixture
def adata(cl):
    rng = np.random.default_rng(2)
    n_obs = 14
    adata = anndata.AnnData(X=rng.normal(size=(n_obs, 3)))
    adata.obsm[CAS_CL_SCORES_ANNDATA_OBSM_KEY] = sp.csr_matrix(rng.choice(SCORE_VALUES, size=(n_obs, len(LABELS))))
    adata.uns[CAS_METADATA_ANNDATA_UNS_KEY] = {"cl_names": cl.cl_names, "cl_labels": cl.cl_labels}
    adata.obs["cluster"] = pd.Categorical(rng.choice(["a", "b", "c"], size=n_obs))
    distances = np.linalg.norm(adata.X[:, None] - adata.X[None], axis=-1)
    np.fill_diagonal(distances, np.inf)
    graph = np.zeros_like(distances)
    nearest = np.argsort(distances, axis=1)[:, :4]
    for i, row in enumerate(nearest):
        graph[i, row] = distances[i, row]
    adata.obsp["distances"] = sp.csr_matrix(graph)
    return adata


def _run(compute, adata, flavor, **kwargs):
    out = adata.copy()
    compute(out, flavor=flavor, **kwargs)
    return out.obs.drop(columns=["cluster"])


@pytest.mark.parametrize("use_shortest_path", [False, True])
def test_drivers_match_legacy_for_single_cluster_and_knn(cl, adata, use_shortest_path):
    def single(a, flavor):
        config = FlavorConfig(flavor=flavor, use_shortest_path=use_shortest_path)
        compute_calls_single(a, cl, None, THRESHOLD, config, top_k=3)

    def cluster(a, flavor):
        config = FlavorConfig(flavor=flavor, use_shortest_path=use_shortest_path)
        compute_calls_cluster(a, cl, None, THRESHOLD, config, cluster_label_obs_column="cluster", top_k=3)

    def knn(a, flavor):
        config = FlavorConfig(flavor=flavor, use_shortest_path=use_shortest_path)
        compute_calls_knn(a, cl, None, THRESHOLD, config, k_neighbors=3, top_k=3)

    for compute in (single, cluster, knn):
        pd.testing.assert_frame_equal(_run(compute, adata, "depth_legacy"), _run(compute, adata, "depth"))
