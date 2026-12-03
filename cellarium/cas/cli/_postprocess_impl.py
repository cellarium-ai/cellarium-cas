import typing as t

import pandas as pd
from anndata import AnnData

from cellarium.cas.postprocessing import call_dispatch
from cellarium.cas.postprocessing.cell_ontology.cell_ontology_cache import CellOntologyCache
from cellarium.cas.postprocessing.cell_ontology.granularity_cache import CellGranularityCache
from cellarium.cas.postprocessing.flavors import FlavorConfig, output_column_names

SINGLE_PREFIX = "cas_cell_type"
CLUSTER_PREFIX = "cas_cluster_type"
KNN_PREFIX = "cas_knn_cell_type"


def run_label_inference(
    adata: AnnData,
    cl: CellOntologyCache,
    granularity_cache: t.Optional[CellGranularityCache],
    config: FlavorConfig,
    min_acceptable_score: float,
    top_k: t.Optional[int],
    infer_labels: bool,
    cluster_label_obs_column: t.Optional[str],
    knn_smoothing: t.Optional[int],
) -> t.Tuple[t.List[str], t.Optional[pd.DataFrame]]:
    """
    Run the requested single-cell / cluster / kNN postprocessing into ``adata.obs``.

    :returns: ``(obs prefixes written, DataFrame of the columns for inferred_labels.csv or None if nothing ran)``.
    """
    common = dict(adata=adata, cl=cl, granularity_cache=granularity_cache, min_acceptable_score=min_acceptable_score)
    common.update(config=config, top_k=top_k)
    prefixes: t.List[str] = []
    if infer_labels:
        call_dispatch.compute_calls_single(obs_prefix=SINGLE_PREFIX, **common)
        prefixes.append(SINGLE_PREFIX)
    if cluster_label_obs_column is not None:
        call_dispatch.compute_calls_cluster(
            cluster_label_obs_column=cluster_label_obs_column, obs_prefix=CLUSTER_PREFIX, **common
        )
        prefixes.append(CLUSTER_PREFIX)
    if knn_smoothing is not None:
        call_dispatch.compute_calls_knn(k_neighbors=knn_smoothing, obs_prefix=KNN_PREFIX, **common)
        prefixes.append(KNN_PREFIX)
    if not prefixes:
        return prefixes, None

    resolved_top_k = config.resolve_top_k(top_k)
    columns = [
        column
        for prefix in prefixes
        for column in output_column_names(prefix, config, resolved_top_k)
        if column in adata.obs.columns
    ]
    return prefixes, pd.DataFrame(adata.obs[columns], index=adata.obs.index)


def postprocessing_metadata(
    config: FlavorConfig,
    min_acceptable_score: float,
    prefixes: t.Sequence[str],
    cluster_label_obs_column: t.Optional[str],
    knn_smoothing: t.Optional[int],
) -> t.Optional[t.Dict[str, t.Any]]:
    """Return the postprocessing provenance recorded in ``metadata.json`` (``None`` if nothing ran)."""
    if not prefixes:
        return None
    return {
        **config.to_metadata(),
        "min_acceptable_score": min_acceptable_score,
        "prefixes": list(prefixes),
        "cluster_label_obs_column": cluster_label_obs_column,
        "knn_smoothing": knn_smoothing,
    }
