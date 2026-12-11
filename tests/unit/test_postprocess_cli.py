from __future__ import annotations

import json

import pandas as pd
import pytest
from click.testing import CliRunner

from cellarium.cas import models
from cellarium.cas.cli import _io
from cellarium.cas.cli.main import cli
from tests.unit.test_flavors import BASE_SCORES, CL_NAMES, GRANULARITY_RESOURCE, ONTOLOGY_RESOURCE


def _vectors() -> dict[str, dict[str, float]]:
    return {
        "cell-0": BASE_SCORES,
        "cell-1": dict({name: 0.0 for name in CL_NAMES}, **{"CL:0000003": 0.99, "CL:0000006": 0.5}),
    }


def _write_annotate_dir(directory, *, include_granularity: bool = True, input_path: str | None = None):
    labels = {name: f"label {name}" for name in CL_NAMES}
    response = models.CellTypeOntologyAwareResults(
        model_name="m",
        data=[
            models.CellTypeOntologyAwareResults.OntologyAwareAnnotation(
                query_cell_id=cell_id,
                matches=[
                    models.CellTypeOntologyAwareResults.Match(
                        score=score, cell_type_ontology_term_id=name, cell_type=labels[name]
                    )
                    for name, score in vector.items()
                    if score > 0
                ],
                total_weight=1.0,
                total_neighbors=1,
                total_neighbors_unrecognized=0,
            )
            for cell_id, vector in _vectors().items()
        ],
    )
    _io.save_ontology_response(response, directory)
    _io.save_ontology_resource(ONTOLOGY_RESOURCE, directory)
    if include_granularity:
        _io.save_granularity_resource(GRANULARITY_RESOURCE, directory)
    metadata = {"model_name": "m", "test_sample": "s", "ontology_resource_name": "r"}
    if input_path is not None:
        metadata["input_path"] = input_path
    _io.save_metadata(metadata, directory)
    return directory


@pytest.fixture
def annotate_dir(tmp_path):
    return _write_annotate_dir(tmp_path / "annotate")


def run_postprocess(annotate_dir, out, *args):
    result = CliRunner().invoke(
        cli, ["postprocess", "--annotate-dir", str(annotate_dir), "--output-dir", str(out), *args]
    )
    assert result.exit_code == 0, result.output
    labels = pd.read_csv(out / _io.INFERRED_LABELS_FILENAME, index_col=0)
    metadata = json.loads((out / "metadata.json").read_text())
    return labels, metadata


def test_depth_flavor_reruns_offline(annotate_dir, tmp_path):
    labels, metadata = run_postprocess(annotate_dir, tmp_path / "depth", "--flavor", "depth")
    columns = {f"cas_cell_type_{field}_{slot}" for field in ("label", "name", "score") for slot in range(1, 5)}
    assert columns <= set(labels.columns)
    assert labels.loc["cell-0", "cas_cell_type_name_1"] == "CL:0000006"
    assert metadata["postprocessing"]["flavor"] == "depth"
    assert metadata["model_name"] == "m"
    assert not (tmp_path / "depth" / _io.ONTOLOGY_RESPONSE_FILENAME).exists()
    assert (tmp_path / "depth" / _io.GRANULARITY_RESOURCE_FILENAME).exists()


def test_mapped_flavor_maps_curated_levels(annotate_dir, tmp_path):
    labels, metadata = run_postprocess(annotate_dir, tmp_path / "levels", "--flavor", "depth_levels")
    assert labels.loc["cell-0", "cas_cell_type_name_1"] == "CL:0000006"
    assert labels.loc["cell-0", "cas_cell_type_name_4"] == "CL:0000004"
    assert metadata["postprocessing"]["flavor"] == "depth_levels"


def test_mapped_flavor_requires_granularity_resource(tmp_path):
    source = _write_annotate_dir(tmp_path / "annotate", include_granularity=False)
    result = CliRunner().invoke(
        cli,
        ["postprocess", "--annotate-dir", str(source), "--output-dir", str(tmp_path / "out"), "--flavor", "greedy"],
    )
    assert result.exit_code != 0
    assert "granularity_resource.json" in str(result.exception)


def test_depth_flavor_does_not_require_granularity_resource(tmp_path):
    source = _write_annotate_dir(tmp_path / "annotate", include_granularity=False)
    run_postprocess(source, tmp_path / "out", "--flavor", "depth")


def test_cluster_flavor_reloads_input_path(tmp_path):
    from anndata import AnnData

    input_path = tmp_path / "input.h5ad"
    adata = AnnData(X=pd.DataFrame([[0.0], [0.0]]), obs=pd.DataFrame(index=["cell-0", "cell-1"]))
    adata.obs["leiden"] = pd.Categorical(["a", "b"], categories=["a", "b"])
    adata.write_h5ad(input_path)

    source = _write_annotate_dir(tmp_path / "annotate", input_path=str(input_path))
    labels, metadata = run_postprocess(source, tmp_path / "out", "--cluster-label", "leiden")
    assert "cas_cluster_type_label_1" in labels.columns
    assert labels.loc["cell-0", "cas_cluster_type_name_1"] == "CL:0000006"
    assert metadata["postprocessing"]["cluster_label_obs_column"] == "leiden"


def test_rejects_output_dir_equal_to_input(annotate_dir):
    result = CliRunner().invoke(
        cli, ["postprocess", "--annotate-dir", str(annotate_dir), "--output-dir", str(annotate_dir)]
    )
    assert result.exit_code != 0


def test_model_name_overrides_metadata_only_when_set(annotate_dir, tmp_path):
    _, kept = run_postprocess(annotate_dir, tmp_path / "keep")
    _, renamed = run_postprocess(annotate_dir, tmp_path / "new", "--model-name", "other")
    assert kept["model_name"] == "m"
    assert renamed["model_name"] == "other"


class _FakeService:
    def get_cell_ontology_resource(self, name):
        return ONTOLOGY_RESOURCE

    def get_cell_granularity_resource(self, name):
        return GRANULARITY_RESOURCE


class _FakeClient:
    def __init__(self, api_token=None, api_url=None):
        self.cas_api_service = _FakeService()

    def annotate_matrix_cell_type_ontology_aware_strategy(self, matrix, chunk_size, **kwargs):
        labels = {name: f"label {name}" for name in CL_NAMES}
        return models.CellTypeOntologyAwareResults.model_validate(
            {
                "model_name": "m",
                "data": [
                    {
                        "query_cell_id": cell_id,
                        "matches": [
                            {
                                "score": score,
                                "cell_type_ontology_term_id": name,
                                "cell_type": labels[name],
                            }
                            for name, score in vector.items()
                            if score > 0
                        ],
                        "total_weight": 1.0,
                        "total_neighbors": 1,
                        "total_neighbors_unrecognized": 0,
                    }
                    for cell_id, vector in _vectors().items()
                ],
            }
        )

    def _resolve_ontology_resource_name(self, model_name):
        return "r"

    def insert_ontology_aware_response(self, response, adata):
        pass

    def compute_most_granular_top_k_calls_single(self, **kwargs):
        pass


def test_annotate_saves_inputs_for_offline_postprocess(tmp_path, monkeypatch):
    from anndata import AnnData

    from cellarium.cas.cli import annotate as annotate_module

    input_path = tmp_path / "input.h5ad"
    AnnData(X=pd.DataFrame([[0.0], [0.0]]), obs=pd.DataFrame(index=["cell-0", "cell-1"])).write_h5ad(input_path)

    monkeypatch.setattr(annotate_module, "CASClient", _FakeClient)
    result = CliRunner().invoke(
        cli,
        [
            "annotate",
            "--input-path",
            str(input_path),
            "--output-dir",
            str(tmp_path / "annotate"),
            "--cas-api-token",
            "test-token",
            "--infer-labels",
        ],
    )
    assert result.exit_code == 0, result.output
    output_dir = tmp_path / "annotate"
    assert (output_dir / _io.ONTOLOGY_RESOURCE_FILENAME).exists()
    assert (output_dir / _io.GRANULARITY_RESOURCE_FILENAME).exists()
    assert (output_dir / _io.METADATA_FILENAME).exists()

    # The saved directory is directly usable by the offline postprocess CLI.
    labels, _ = run_postprocess(output_dir, tmp_path / "postprocessed", "--flavor", "depth_levels")
    assert labels.shape[0] == 2


def test_default_flavor_is_beam_endpoint(annotate_dir, tmp_path):
    _, metadata = run_postprocess(annotate_dir, tmp_path / "default")
    assert metadata["postprocessing"]["flavor"] == "beam_endpoint"
