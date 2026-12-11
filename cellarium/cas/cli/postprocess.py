"""
CLI subcommand: cellarium-cas postprocess

Re-runs call selection offline on a saved ``annotate`` output directory (no CAS server, no re-annotation) and
writes a separate output directory, so results of different flavors/configurations never mix in one benchmark
workspace.
"""

import shutil
import typing as t
from pathlib import Path

import click

from cellarium.cas import version
from cellarium.cas.cli import _io
from cellarium.cas.cli._postprocess_impl import collect_label_frame
from cellarium.cas.postprocessing.cell_ontology.cell_ontology_cache import CellOntologyCache
from cellarium.cas.postprocessing.cell_ontology.granularity_cache import CellGranularityCache
from cellarium.cas.postprocessing.flavors import (
    DEFAULT_FLAVOR,
    FLAVOR_NAMES,
    flavor_uses_levels,
    validate_flavor,
)
from cellarium.cas.postprocessing.ontology_aware import (
    KNeighborsConfig,
    compute_most_granular_top_k_calls_cluster,
    compute_most_granular_top_k_calls_knn,
    compute_most_granular_top_k_calls_single,
    insert_cas_ontology_aware_response_into_adata,
)

_COPIED_FILES = (_io.ONTOLOGY_RESOURCE_FILENAME, _io.GRANULARITY_RESOURCE_FILENAME)
SINGLE_PREFIX = "cas_cell_type"
CLUSTER_PREFIX = "cas_cluster_type"
KNN_PREFIX = "cas_knn_cell_type"


def _load_adata(response, metadata: t.Dict[str, t.Any], input_path: t.Optional[str], needs_input: bool):
    """Return the original query AnnData when cluster/kNN inputs are needed, else a score-only stand-in."""
    import pandas as pd
    import scipy.sparse as sp
    from anndata import AnnData

    from cellarium.cas._io import read_h5_or_h5ad

    if needs_input:
        path = input_path or metadata.get("input_path")
        if not path:
            raise click.UsageError("cluster/kNN postprocessing needs the original input; pass --input-path.")
        return read_h5_or_h5ad(path)
    cell_ids = [cell.query_cell_id for cell in response.data]
    return AnnData(X=sp.csr_matrix((len(cell_ids), 0)), obs=pd.DataFrame(index=cell_ids))


def postprocess(
    annotate_dir: str,
    output_dir: str,
    flavor: str = DEFAULT_FLAVOR,
    use_shortest_path: bool = False,
    min_acceptable_score: float = 0.2,
    cluster_label_obs_column: t.Optional[str] = None,
    knn_smoothing: t.Optional[int] = None,
    input_path: t.Optional[str] = None,
    model_name: t.Optional[str] = None,
) -> t.Dict[str, t.Any]:
    """
    Apply a selection flavor to the saved scores of ``annotate_dir`` and write the result to ``output_dir``.

    The ontology resources (``ontology_resource.json`` and, for level flavors, ``granularity_resource.json``) are
    copied next to the new ``inferred_labels.csv`` and ``metadata.json`` so ``output_dir`` is a self-contained
    benchmark input. ``ontology_response.json`` is read from ``annotate_dir`` but not copied, because benchmark
    consumers do not read its contents. Cluster/kNN runs reload the original input to reuse its cluster assignments
    or neighbor graph.

    :param annotate_dir: A directory produced by ``cellarium-cas annotate``.
    :param output_dir: New directory for the results; must differ from ``annotate_dir``.
    :param flavor: Selection flavor; every flavor writes four ranked slots.
    :param use_shortest_path: Rank ``depth`` and ``depth_levels`` by shortest instead of longest path depth.
    :param min_acceptable_score: Minimum evidence score (``>=``) for a term to be eligible.
    :param cluster_label_obs_column: Also run cluster-level calls using this column of the original input.
    :param knn_smoothing: Also run kNN-neighborhood calls with this many neighbors.
    :param input_path: Original ``.h5ad``; defaults to ``input_path`` in the annotate ``metadata.json``.
    :param model_name: Written to ``model_name`` in the output ``metadata.json``; defaults to the source value.

    :returns: Dict with ``output_dir``, ``inferred_labels_path``, ``metadata_path``.
    :raises ValueError: When ``output_dir`` is ``annotate_dir`` or when required input files are missing.
    """
    validate_flavor(flavor=flavor)
    needs_levels = flavor_uses_levels(flavor=flavor)

    source, target = Path(annotate_dir).resolve(), Path(output_dir).resolve()
    if source == target:
        raise ValueError("output_dir must differ from annotate_dir; flavors must not overwrite each other.")

    required = [_io.ONTOLOGY_RESPONSE_FILENAME, _io.ONTOLOGY_RESOURCE_FILENAME, _io.METADATA_FILENAME]
    if needs_levels:
        required.append(_io.GRANULARITY_RESOURCE_FILENAME)
    _io.validate_annotate_output_dir(
        source,
        required_files=required,
        missing_hint="Re-run 'cellarium-cas annotate' with --save-ontology-resource to create them.",
    )

    metadata = _io.load_metadata(source)
    response = _io.load_ontology_response(source)
    cl = CellOntologyCache(_io.load_ontology_resource(source))
    granularity_cache = CellGranularityCache(_io.load_granularity_resource(source)) if needs_levels else None

    needs_input = cluster_label_obs_column is not None or knn_smoothing is not None
    adata = _load_adata(response, metadata, input_path, needs_input=needs_input)
    insert_cas_ontology_aware_response_into_adata(
        response, adata, cl=cl, ontology_resource_name=metadata.get("ontology_resource_name")
    )

    prefixes = [SINGLE_PREFIX]
    if cluster_label_obs_column is not None:
        prefixes.append(CLUSTER_PREFIX)
    if knn_smoothing is not None:
        prefixes.append(KNN_PREFIX)

    common = {
        "adata": adata,
        "cl": cl,
        "min_acceptable_score": min_acceptable_score,
        "flavor": flavor,
        "granularity_cache": granularity_cache,
        "use_shortest_path": use_shortest_path,
    }
    compute_most_granular_top_k_calls_single(obs_prefix=SINGLE_PREFIX, **common)
    if cluster_label_obs_column is not None:
        compute_most_granular_top_k_calls_cluster(
            cluster_label_obs_column=cluster_label_obs_column, obs_prefix=CLUSTER_PREFIX, **common
        )
    if knn_smoothing is not None:
        compute_most_granular_top_k_calls_knn(
            neighbors=KNeighborsConfig(k_neighbors=knn_smoothing), obs_prefix=KNN_PREFIX, **common
        )

    labels_df = collect_label_frame(adata=adata, prefixes=prefixes)

    target.mkdir(parents=True, exist_ok=True)
    for filename in _COPIED_FILES:
        if (source / filename).exists():
            shutil.copyfile(source / filename, target / filename)

    if model_name is not None:
        metadata["model_name"] = model_name
    metadata.update(
        cellarium_cas_version=version.get_version(),
        postprocessed_from=str(source),
        postprocessing={
            "flavor": flavor,
            "use_shortest_path": use_shortest_path,
            "min_acceptable_score": min_acceptable_score,
            "prefixes": prefixes,
            "cluster_label_obs_column": cluster_label_obs_column,
            "knn_smoothing": knn_smoothing,
        },
    )
    return {
        "output_dir": str(target),
        "inferred_labels_path": str(_io.save_inferred_labels(labels_df, target)),
        "metadata_path": str(_io.save_metadata(metadata, target)),
    }


@click.command("postprocess")
@click.option(
    "--annotate-dir",
    required=True,
    type=click.Path(exists=True, file_okay=False, resolve_path=True),
    help="Output directory of a previous 'cellarium-cas annotate' run.",
)
@click.option(
    "--output-dir",
    required=True,
    type=click.Path(file_okay=False, resolve_path=True),
    help="New directory for the results (one per flavor/configuration).",
)
@click.option(
    "--flavor",
    default=DEFAULT_FLAVOR,
    show_default=True,
    type=click.Choice(FLAVOR_NAMES, case_sensitive=False),
    help="Selection algorithm: depth, depth_levels, greedy, beam_endpoint, beam_path_mean.",
)
@click.option(
    "--shortest-path/--longest-path",
    "use_shortest_path",
    default=False,
    show_default=True,
    help="Rank by shortest or longest ontology path depth (depth/depth_levels only).",
)
@click.option("--min-acceptable-score", default=0.2, show_default=True, help="Minimum evidence score (>=).")
@click.option("--cluster-label", default=None, help="Also run cluster-level calls using this column of the input.")
@click.option(
    "--knn-smoothing", default=None, type=click.IntRange(min=0), help="Also run kNN-neighborhood calls (neighbors)."
)
@click.option(
    "--input-path",
    default=None,
    type=click.Path(exists=True, dir_okay=False, resolve_path=True),
    help="Original input for cluster/kNN runs. Defaults to the path in metadata.json.",
)
@click.option(
    "--model-name",
    default=None,
    help="Model name to write to the output metadata.json (default: keep the value from the annotate directory).",
)
def postprocess_command(**kwargs: t.Any) -> None:
    """Re-run call selection offline on saved annotate output, into a new directory."""
    result = postprocess(cluster_label_obs_column=kwargs.pop("cluster_label"), **kwargs)
    click.echo(f"Saved inferred labels → {result['inferred_labels_path']}")
    click.echo(f"Saved metadata        → {result['metadata_path']}")
