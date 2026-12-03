"""
Single entry points per grouping (cell, cluster, kNN) that route a :class:`FlavorConfig`.

Every flavor runs through :mod:`flavored_calls`, except the temporary ``depth_legacy`` flavor, which runs the
pre-refactor ``compute_most_granular_top_k_calls_*`` functions so ``depth`` can be verified against them. Once it
is verified, delete ``depth_legacy``, the old functions and this module, and call :mod:`flavored_calls` directly.
"""

import typing as t

from anndata import AnnData

from cellarium.cas.postprocessing import flavored_calls, ontology_aware
from cellarium.cas.postprocessing.cell_ontology.cell_ontology_cache import CellOntologyCache
from cellarium.cas.postprocessing.cell_ontology.granularity_cache import CellGranularityCache
from cellarium.cas.postprocessing.flavors import FlavorConfig

GranularityCache = t.Optional[CellGranularityCache]


def compute_calls_single(
    adata: AnnData,
    cl: CellOntologyCache,
    granularity_cache: GranularityCache,
    min_acceptable_score: float,
    config: FlavorConfig,
    top_k: t.Optional[int] = None,
    obs_prefix: str = "cas_cell_type",
) -> None:
    """Write calls per cell. ``top_k`` is resolved against the flavor (see :meth:`FlavorConfig.resolve_top_k`)."""
    if config.is_legacy:
        ontology_aware.compute_most_granular_top_k_calls_single(
            adata=adata,
            cl=cl,
            min_acceptable_score=min_acceptable_score,
            top_k=config.resolve_top_k(top_k),
            obs_prefix=obs_prefix,
            use_shortest_path=config.use_shortest_path,
        )
    else:
        flavored_calls.compute_flavored_calls_single(
            adata, cl, granularity_cache, min_acceptable_score, config, top_k=top_k, obs_prefix=obs_prefix
        )


def compute_calls_cluster(
    adata: AnnData,
    cl: CellOntologyCache,
    granularity_cache: GranularityCache,
    min_acceptable_score: float,
    config: FlavorConfig,
    cluster_label_obs_column: str,
    top_k: t.Optional[int] = None,
    obs_prefix: str = "cas_cluster_type",
) -> None:
    """Write calls per cluster of ``cluster_label_obs_column``."""
    if config.is_legacy:
        ontology_aware.compute_most_granular_top_k_calls_cluster(
            adata=adata,
            cl=cl,
            min_acceptable_score=min_acceptable_score,
            cluster_label_obs_column=cluster_label_obs_column,
            top_k=config.resolve_top_k(top_k),
            obs_prefix=obs_prefix,
            use_shortest_path=config.use_shortest_path,
        )
    else:
        flavored_calls.compute_flavored_calls_cluster(
            adata,
            cl,
            granularity_cache,
            min_acceptable_score,
            config,
            cluster_label_obs_column=cluster_label_obs_column,
            top_k=top_k,
            obs_prefix=obs_prefix,
        )


def compute_calls_knn(
    adata: AnnData,
    cl: CellOntologyCache,
    granularity_cache: GranularityCache,
    min_acceptable_score: float,
    config: FlavorConfig,
    k_neighbors: int = 5,
    representation_obsm_key: t.Optional[str] = None,
    compute_neighbors_if_missing: bool = True,
    top_k: t.Optional[int] = None,
    obs_prefix: str = "cas_knn_cell_type",
) -> None:
    """Write calls per kNN neighborhood (each cell plus its ``k_neighbors`` nearest query-cell neighbors)."""
    knn_kwargs = dict(
        k_neighbors=k_neighbors,
        representation_obsm_key=representation_obsm_key,
        compute_neighbors_if_missing=compute_neighbors_if_missing,
        obs_prefix=obs_prefix,
    )
    if config.is_legacy:
        ontology_aware.compute_most_granular_top_k_calls_knn(
            adata=adata,
            cl=cl,
            min_acceptable_score=min_acceptable_score,
            top_k=config.resolve_top_k(top_k),
            use_shortest_path=config.use_shortest_path,
            **knn_kwargs,
        )
    else:
        flavored_calls.compute_flavored_calls_knn(
            adata, cl, granularity_cache, min_acceptable_score, config, top_k=top_k, **knn_kwargs
        )
