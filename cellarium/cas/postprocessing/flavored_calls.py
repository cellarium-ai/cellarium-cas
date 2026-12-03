"""
Flavor-aware calls per cell, cluster or kNN neighborhood.

Aggregation is independent of selection: each grouping yields ``(obs_indices, scores_c)`` and every flavor
consumes the same prepared score vector.
"""

import typing as t

import numpy as np
from anndata import AnnData

from cellarium.cas.postprocessing.cell_ontology.cell_ontology_cache import CellOntologyCache
from cellarium.cas.postprocessing.cell_ontology.granularity_cache import CellGranularityCache
from cellarium.cas.postprocessing.common import get_obs_indices_for_cluster
from cellarium.cas.postprocessing.flavors import (
    FlavorConfig,
    RankedCallColumns,
    map_to_levels,
    select_call,
    select_depth_top_k,
)
from cellarium.cas.postprocessing.ontology_aware import (
    CAS_CL_SCORES_ANNDATA_OBSM_KEY,
    CellOntologyScoresAggregationDomain,
    CellOntologyScoresAggregationOp,
    get_aggregated_cas_ontology_aware_scores,
    get_knn_neighbor_indices,
)

CAS_POSTPROCESSING_ANNDATA_UNS_KEY = "cas_postprocessing"

Group = t.Tuple[t.Sequence[int], np.ndarray]


def _single_groups(adata: AnnData) -> t.Iterator[Group]:
    scores_nc = adata.obsm[CAS_CL_SCORES_ANNDATA_OBSM_KEY].toarray()
    for i_cell in range(adata.n_obs):
        yield [i_cell], scores_nc[i_cell]


def _cluster_groups(adata: AnnData, cluster_label_obs_column: str, **aggregation: t.Any) -> t.Iterator[Group]:
    for cluster_label in adata.obs[cluster_label_obs_column].cat.categories:
        obs_indices = get_obs_indices_for_cluster(adata, cluster_label_obs_column, cluster_label)
        yield obs_indices, get_aggregated_cas_ontology_aware_scores(
            adata, obs_indices, **aggregation
        ).aggregated_scores_c


def _knn_groups(adata: AnnData, neighbor_indices: t.List[np.ndarray], **aggregation: t.Any) -> t.Iterator[Group]:
    for i_cell in range(adata.n_obs):
        # the cell itself plus its nearest query-cell neighbors; written back to the cell only
        obs_indices = np.concatenate(([i_cell], neighbor_indices[i_cell]))
        yield [i_cell], get_aggregated_cas_ontology_aware_scores(adata, obs_indices, **aggregation).aggregated_scores_c


def _annotate(
    adata: AnnData,
    groups: t.Iterable[Group],
    cl: CellOntologyCache,
    granularity_cache: t.Optional[CellGranularityCache],
    min_acceptable_score: float,
    config: FlavorConfig,
    top_k: t.Optional[int],
    obs_prefix: str,
    run_metadata: t.Dict[str, t.Any],
) -> None:
    """Select and write the call(s) per group, then record the run settings in ``adata.uns``."""
    if config.is_legacy:
        raise ValueError(f"flavor '{config.flavor.value}' runs through the pre-refactor functions only")
    top_k = config.resolve_top_k(top_k)
    columns = RankedCallColumns(obs_prefix, adata.n_obs, cl, top_k, with_path_score=config.reports_path_score)
    if config.writes_levels:
        if granularity_cache is None:
            raise ValueError(f"flavor '{config.flavor.value}' needs a granularity cache for L1-L4 mapping")

        def write_group(obs_indices: t.Sequence[int], scores_c: np.ndarray) -> None:
            selected = select_call(scores_c, cl, min_acceptable_score, config)
            slots = map_to_levels(selected, scores_c, cl, granularity_cache, config.fill_missing_levels)
            columns.assign(obs_indices, slots, path_score=selected.path_score)

    else:

        def write_group(obs_indices: t.Sequence[int], scores_c: np.ndarray) -> None:
            columns.assign(obs_indices, select_depth_top_k(scores_c, cl, min_acceptable_score, config, top_k))

    for obs_indices, scores_c in groups:
        write_group(obs_indices, scores_c)
    columns.write_to(adata)
    adata.uns.setdefault(CAS_POSTPROCESSING_ANNDATA_UNS_KEY, {})[obs_prefix] = {
        **config.to_metadata(),
        "min_acceptable_score": min_acceptable_score,
        "top_k": top_k,
        **run_metadata,
    }


def _aggregation_metadata(aggregation: t.Dict[str, t.Any]) -> t.Dict[str, t.Any]:
    return {
        "aggregation_op": aggregation["aggregation_op"].name,
        "aggregation_domain": aggregation["aggregation_domain"].name,
        "aggregation_score_threshold": aggregation["threshold"],
    }


def compute_flavored_calls_single(
    adata: AnnData,
    cl: CellOntologyCache,
    granularity_cache: t.Optional[CellGranularityCache],
    min_acceptable_score: float,
    config: FlavorConfig,
    top_k: t.Optional[int] = None,
    obs_prefix: str = "cas_cell_type",
) -> None:
    """
    Write the flavor's call(s) for every cell into ``adata.obs``.

    ``depth`` writes ``top_k`` calls ranked by depth. Every other flavor selects one endpoint and writes its curated
    levels as four ranked slots: slot 1 is L4 (most granular) ... slot 4 is L1.

    :param adata: AnnData with ``cas_cl_scores`` inserted.
    :param cl: The cell ontology cache.
    :param granularity_cache: The curated L1-L4 lookup; not needed by the ranked ``depth`` flavor.
    :param min_acceptable_score: Minimum evidence score (``>=``) for a term to be eligible.
    :param config: Validated flavor settings.
    :param top_k: Ranked calls for ``depth`` (default 3); the level flavors always write 4 slots.
    :param obs_prefix: Prefix of the ``.obs`` columns.
    """
    _annotate(
        adata,
        _single_groups(adata),
        cl,
        granularity_cache,
        min_acceptable_score,
        config,
        top_k,
        obs_prefix,
        {"mode": "single"},
    )


def compute_flavored_calls_cluster(
    adata: AnnData,
    cl: CellOntologyCache,
    granularity_cache: t.Optional[CellGranularityCache],
    min_acceptable_score: float,
    config: FlavorConfig,
    cluster_label_obs_column: str,
    aggregation_op: CellOntologyScoresAggregationOp = CellOntologyScoresAggregationOp.MEAN,
    aggregation_domain: CellOntologyScoresAggregationDomain = CellOntologyScoresAggregationDomain.ALL_CELLS,
    aggregation_score_threshold: float = 1e-4,
    top_k: t.Optional[int] = None,
    obs_prefix: str = "cas_cluster_type",
) -> None:
    """Like :func:`compute_flavored_calls_single`, with scores aggregated per cluster in ``cluster_label_obs_column``."""
    aggregation = dict(
        aggregation_op=aggregation_op, aggregation_domain=aggregation_domain, threshold=aggregation_score_threshold
    )
    groups = _cluster_groups(adata, cluster_label_obs_column, **aggregation)
    metadata = {
        "mode": "cluster",
        "cluster_label_obs_column": cluster_label_obs_column,
        **_aggregation_metadata(aggregation),
    }
    _annotate(adata, groups, cl, granularity_cache, min_acceptable_score, config, top_k, obs_prefix, metadata)


def compute_flavored_calls_knn(
    adata: AnnData,
    cl: CellOntologyCache,
    granularity_cache: t.Optional[CellGranularityCache],
    min_acceptable_score: float,
    config: FlavorConfig,
    k_neighbors: int = 5,
    representation_obsm_key: t.Optional[str] = None,
    compute_neighbors_if_missing: bool = True,
    aggregation_op: CellOntologyScoresAggregationOp = CellOntologyScoresAggregationOp.MEAN,
    aggregation_domain: CellOntologyScoresAggregationDomain = CellOntologyScoresAggregationDomain.ALL_CELLS,
    aggregation_score_threshold: float = 1e-4,
    top_k: t.Optional[int] = None,
    obs_prefix: str = "cas_knn_cell_type",
) -> None:
    """
    Like :func:`compute_flavored_calls_single`, with each cell's scores aggregated over itself plus its
    ``k_neighbors`` nearest query-cell neighbors (see :func:`get_knn_neighbor_indices`).
    """
    neighbor_indices = get_knn_neighbor_indices(
        adata=adata,
        k_neighbors=k_neighbors,
        representation_obsm_key=representation_obsm_key,
        compute_neighbors_if_missing=compute_neighbors_if_missing,
    )
    aggregation = dict(
        aggregation_op=aggregation_op, aggregation_domain=aggregation_domain, threshold=aggregation_score_threshold
    )
    groups = _knn_groups(adata, neighbor_indices, **aggregation)
    metadata = {"mode": "knn", "k_neighbors": k_neighbors, **_aggregation_metadata(aggregation)}
    _annotate(adata, groups, cl, granularity_cache, min_acceptable_score, config, top_k, obs_prefix, metadata)
