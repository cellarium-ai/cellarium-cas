import json

import pandas as pd
import pytest
from click.testing import CliRunner

from cellarium.cas import models
from cellarium.cas.cli import _io
from cellarium.cas.cli.main import cli
from tests.unit.test_flavors import ID, LABELS, _resource, scores


@pytest.fixture
def annotate_dir(tmp_path):
    """A saved annotate output: two cells' scores, the ontology and a curated mapping."""
    directory = tmp_path / "annotate"
    vectors = {"cell-0": scores(A=0.3, A1=0.99, B=0.9, B1=0.5), "cell-1": scores(A=0.9, A2=0.8)}
    response = models.CellTypeOntologyAwareResults(
        model_name="m",
        data=[
            models.CellTypeOntologyAwareResults.OntologyAwareAnnotation(
                query_cell_id=cell_id,
                matches=[
                    models.CellTypeOntologyAwareResults.Match(
                        score=score, cell_type_ontology_term_id=ID[label], cell_type=label
                    )
                    for label, score in zip(LABELS, vector)
                    if score > 0
                ],
                total_weight=1.0,
                total_neighbors=1,
                total_neighbors_unrecognized=0,
            )
            for cell_id, vector in vectors.items()
        ],
    )
    _io.save_ontology_response(response, directory)
    _io.save_ontology_resource(_resource(), directory)
    _io.save_granularity_resource({ID["B1"]: {"l1": ID["B"], "l2": ID["B1"]}}, directory)
    _io.save_metadata({"model_name": "m", "test_sample": "s", "ontology_resource_name": "r"}, directory)
    return directory


def run_postprocess(annotate_dir, out, *args):
    result = CliRunner().invoke(
        cli, ["postprocess", "--annotate-dir", str(annotate_dir), "--output-dir", str(out), *args]
    )
    assert result.exit_code == 0, result.output
    return pd.read_csv(out / _io.INFERRED_LABELS_FILENAME, index_col=0), json.loads((out / "metadata.json").read_text())


def test_flavors_write_separate_self_contained_directories(annotate_dir, tmp_path):
    endpoint, _ = run_postprocess(
        annotate_dir, tmp_path / "e", "--flavor", "beam_endpoint", "--beam-width", "2", "--no-fill-missing-levels"
    )
    path_mean, metadata = run_postprocess(
        annotate_dir, tmp_path / "p", "--flavor", "beam_path_mean", "--beam-width", "2"
    )

    # The endpoint A1 has no curated row: all slots null, written as empty CSV cells (read back as NaN).
    assert endpoint.loc["cell-0", [f"cas_cell_type_label_{k}" for k in range(1, 5)]].isna().all()
    assert (tmp_path / "e" / _io.INFERRED_LABELS_FILENAME).read_text().splitlines()[1].startswith("cell-0,,")
    assert path_mean.loc["cell-0", "cas_cell_type_label_3"] == "B1"  # L2 slot, from the endpoint's curated row
    assert path_mean.loc["cell-0", "cas_cell_type_label_4"] == "B"  # L1 slot
    assert metadata["postprocessing"]["fill_missing_levels"] is True
    assert metadata["postprocessing"]["beam_width"] == 2 and metadata["model_name"] == "m"
    assert (tmp_path / "p" / _io.ONTOLOGY_RESPONSE_FILENAME).exists()


def test_baseline_flavor_keeps_ranked_columns(annotate_dir, tmp_path):
    labels, _ = run_postprocess(annotate_dir, tmp_path / "d")
    assert {"cas_cell_type_name_1", "cas_cell_type_name_3"} <= set(labels.columns)
    assert not any("_l1_" in column for column in labels.columns)


def test_model_name_overrides_metadata_only_when_set(annotate_dir, tmp_path):
    _, kept = run_postprocess(annotate_dir, tmp_path / "keep")
    _, renamed = run_postprocess(annotate_dir, tmp_path / "new", "--model-name", "other")
    assert kept["model_name"] == "m" and renamed["model_name"] == "other"


def test_rejects_output_dir_equal_to_input_and_bad_options(annotate_dir, tmp_path):
    runner = CliRunner()
    same = runner.invoke(cli, ["postprocess", "--annotate-dir", str(annotate_dir), "--output-dir", str(annotate_dir)])
    assert same.exit_code != 0
    bad = runner.invoke(
        cli,
        [
            "postprocess",
            "--annotate-dir",
            str(annotate_dir),
            "--output-dir",
            str(tmp_path / "x"),
            "--flavor",
            "greedy",
            "--beam-width",
            "2",
        ],
    )
    assert bad.exit_code != 0


def test_depth_matches_legacy_through_the_cli(annotate_dir, tmp_path):
    new, _ = run_postprocess(annotate_dir, tmp_path / "new", "--flavor", "depth")
    legacy, _ = run_postprocess(annotate_dir, tmp_path / "legacy", "--flavor", "depth_legacy")
    pd.testing.assert_frame_equal(new, legacy)
