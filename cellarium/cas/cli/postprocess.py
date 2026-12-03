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
from cellarium.cas.cli._postprocess_impl import postprocessing_metadata, run_label_inference
from cellarium.cas.postprocessing.cell_ontology.cell_ontology_cache import CellOntologyCache
from cellarium.cas.postprocessing.cell_ontology.granularity_cache import CellGranularityCache
from cellarium.cas.postprocessing.flavors import FlavorConfig, SelectionFlavor
from cellarium.cas.postprocessing.ontology_aware import insert_cas_ontology_aware_response_into_adata

_COPIED_FILES = (_io.ONTOLOGY_RESPONSE_FILENAME, _io.ONTOLOGY_RESOURCE_FILENAME, _io.GRANULARITY_RESOURCE_FILENAME)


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
    flavor: str = SelectionFlavor.DEPTH.value,
    beam_width: t.Optional[int] = None,
    fill_missing_levels: t.Optional[bool] = None,
    use_shortest_path: bool = False,
    min_acceptable_score: float = 0.2,
    top_k: t.Optional[int] = None,
    cluster_label_obs_column: t.Optional[str] = None,
    knn_smoothing: t.Optional[int] = None,
    input_path: t.Optional[str] = None,
    model_name: t.Optional[str] = None,
) -> t.Dict[str, t.Any]:
    """
    Apply a selection flavor to the saved scores of ``annotate_dir`` and write the result to ``output_dir``.

    The input files (``ontology_response.json``, ``ontology_resource.json``, ``granularity_resource.json`` for the
    level flavors) are copied next to the new ``inferred_labels.csv`` and ``metadata.json`` so ``output_dir`` is a
    self-contained benchmark input. Cluster/kNN runs reload the original input to reuse its cluster assignments
    or neighbor graph.

    :param annotate_dir: A directory produced by ``cellarium-cas annotate``.
    :param output_dir: New directory for the results; must differ from ``annotate_dir``.
    :param flavor: Selection flavor (see :class:`SelectionFlavor`).
    :param beam_width: Beam flavors only; positive global frontier size (default 5).
    :param fill_missing_levels: Level flavors only; an empty slot takes the nearest coarser non-empty slot (default
        ``True``; ``False`` leaves empty slots null).
    :param use_shortest_path: ``depth``/``depth_levels`` only; rank by shortest instead of longest path depth.
    :param min_acceptable_score: Minimum evidence score (``>=``) for a term to be eligible.
    :param top_k: ``depth`` only; number of ranked calls (default 3).
    :param cluster_label_obs_column: Also run cluster-level calls using this column of the original input.
    :param knn_smoothing: Also run kNN-neighborhood calls with this many neighbors.
    :param input_path: Original ``.h5ad``; defaults to ``input_path`` in the annotate ``metadata.json``.
    :param model_name: Written to ``model_name`` in the output ``metadata.json``; defaults to the source value.

    :returns: Dict with ``output_dir``, ``inferred_labels_path``, ``metadata_path``.
    :raises ValueError: On incompatible flavor options or when ``output_dir`` is ``annotate_dir``.
    """
    config = FlavorConfig(
        flavor=flavor,
        beam_width=beam_width,
        use_shortest_path=use_shortest_path,
        fill_missing_levels=fill_missing_levels,
    )
    source, target = Path(annotate_dir).resolve(), Path(output_dir).resolve()
    if source == target:
        raise ValueError("output_dir must differ from annotate_dir; flavors must not overwrite each other.")
    required = [_io.ONTOLOGY_RESPONSE_FILENAME, _io.ONTOLOGY_RESOURCE_FILENAME, _io.METADATA_FILENAME]
    if config.writes_levels:
        required.append(_io.GRANULARITY_RESOURCE_FILENAME)
    _io.validate_annotate_output_dir(source, required_files=required, missing_hint="Re-run annotate to create them.")

    metadata = _io.load_metadata(source)
    response = _io.load_ontology_response(source)
    cl = CellOntologyCache(_io.load_ontology_resource(source))
    granularity_cache = CellGranularityCache(_io.load_granularity_resource(source)) if config.writes_levels else None

    adata = _load_adata(
        response,
        metadata,
        input_path,
        needs_input=cluster_label_obs_column is not None or knn_smoothing is not None,
    )
    insert_cas_ontology_aware_response_into_adata(
        response, adata, cl=cl, ontology_resource_name=metadata.get("ontology_resource_name")
    )
    prefixes, labels_df = run_label_inference(
        adata=adata,
        cl=cl,
        granularity_cache=granularity_cache,
        config=config,
        min_acceptable_score=min_acceptable_score,
        top_k=top_k,
        infer_labels=True,
        cluster_label_obs_column=cluster_label_obs_column,
        knn_smoothing=knn_smoothing,
    )

    target.mkdir(parents=True, exist_ok=True)
    for filename in _COPIED_FILES:
        if (source / filename).exists():
            shutil.copyfile(source / filename, target / filename)
    if model_name is not None:
        metadata["model_name"] = model_name
    metadata.update(
        cellarium_cas_version=version.get_version(),
        postprocessed_from=str(source),
        postprocessing=postprocessing_metadata(
            config, min_acceptable_score, prefixes, cluster_label_obs_column, knn_smoothing
        ),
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
    default=SelectionFlavor.DEPTH.value,
    show_default=True,
    type=click.Choice([f.value for f in SelectionFlavor]),
    help="Call selection flavor.",
)
@click.option("--beam-width", default=None, type=click.IntRange(min=1), help="Beam flavors only (default 5).")
@click.option(
    "--fill-missing-levels/--no-fill-missing-levels",
    default=None,
    help="Level flavors: an empty slot takes the nearest coarser non-empty slot (default: fill; --no-fill-missing-levels leaves empty slots null).",
)
@click.option(
    "--shortest-path/--longest-path",
    "use_shortest_path",
    default=False,
    show_default=True,
    help="Rank by shortest or longest ontology path depth (depth/depth_levels only).",
)
@click.option("--min-acceptable-score", default=0.2, show_default=True, help="Minimum evidence score (>=).")
@click.option(
    "--top-k",
    default=None,
    type=click.IntRange(min=1),
    help="Ranked calls (default 3). Only valid with --flavor depth.",
)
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
