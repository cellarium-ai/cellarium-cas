:tocdepth: 3

Command-Line Interface
######################

``cellarium-cas`` ships a command-line interface for running annotation and benchmarking jobs
without writing Python. The API token is read from the ``CAS_API_TOKEN`` environment variable
by default, or passed explicitly via ``--cas-api-token``.

.. code-block:: bash

    export CAS_API_TOKEN="your_token_here"

----

annotate
--------

Annotate a local ``.h5ad`` file using the CAS ontology-aware strategy and write outputs
to a directory. The output directory will contain ``ontology_response.json``,
``ontology_resource.json``, and ``metadata.json`` by default. Pass ``--infer-labels``
to also write ``inferred_labels.csv`` with per-cell top-k cell type assignments.
Pass ``--cluster-label`` to additionally compute cluster-level label calls. Pass
``--knn-smoothing K`` to smooth CAS scores for each cell over its ``K`` nearest query-cell
neighbors while preserving single-cell resolution; this writes ``cas_knn_cell_type_*`` columns.
Top-k ranking uses longest ontology path depth by default; pass ``--shortest-path`` to rank
by shortest path depth instead (applies to ``--infer-labels``, ``--cluster-label`` and
``--knn-smoothing``).

Pass ``--flavor`` to change how the call is selected. ``depth`` (default) is the top-k baseline.
All other flavors select one call and write its curated L1-L4 levels into the four ranked slots, so the
benchmark scores them with its ranked-column logic: ``*_{name,label,score}_1`` is L4 (most granular), ``_2`` is L3,
``_3`` is L2 and ``_4`` is L1. ``--top-k`` must be omitted or 4 for these flavors:

- ``depth_levels``: the baseline top-1 call, then mapped to L1-L4.
- ``greedy``: from the ontology root, step to the highest-scoring child with ``score >= --min-acceptable-score``.
- ``beam_endpoint``: beam search (``--beam-width``, default 5) ranked by endpoint evidence.
- ``beam_path_mean``: beam search ranked by mean evidence along the path (also writes ``*_path_score_1``).

``depth_legacy`` is temporary: the pre-refactor implementation of ``depth``, kept only to compare the two
(for example with ``cellarium-cas postprocess``) before it is removed.

Mapping never changes the selected call. All flavors use the inclusive ``>=`` threshold. A traversal that
finds no eligible term below the root returns the root ("no specific call"). By default (``--fill-missing-levels``) an empty
slot takes the nearest coarser non-empty slot (name, label and score of that term). ``--no-fill-missing-levels``
leaves undefined levels null, written as empty cells in ``inferred_labels.csv``.

.. code-block:: bash

    cellarium-cas annotate \
        --input-path cells.h5ad \
        --output-dir ./cas_output \
        --cluster-label leiden \
        --knn-smoothing 30

.. click:: cellarium.cas.cli.annotate:annotate_command
   :prog: cellarium-cas annotate
   :nested: full

----

postprocess
-----------

Re-run call selection offline on a saved ``annotate`` directory (no server call) and write a separate
output directory per flavor/configuration. Benchmark aggregation groups by model name only, so give each
flavor/configuration its own ``--model-name`` or benchmark each directory in its own workspace; otherwise
runs sharing a model name would merge their confusion matrices. The level flavors need ``granularity_resource.json``, which ``annotate`` saves with
``--save-ontology-resource`` when a level flavor is used.
``--model-name`` writes a different ``model_name`` to the output ``metadata.json``; without it the source value
is kept.

.. code-block:: bash

    cellarium-cas postprocess \
        --annotate-dir ./cas_output \
        --output-dir ./cas_output_beam3 \
        --flavor beam_path_mean --beam-width 3

.. click:: cellarium.cas.cli.postprocess:postprocess_command
   :prog: cellarium-cas postprocess
   :nested: full

----

benchmark
---------

Evaluate annotation quality against a labelled reference dataset.  The benchmark
subcommands consume output directories produced by ``cellarium-cas annotate``.
All benchmark artifacts (confusion matrices, metric CSVs) are written to a single
``--output-dir`` that acts as the benchmarking workspace.  Annotate directories
are never modified.

The pipeline has four ordered steps plus a convenience command that runs all of them:

.. code-block:: bash

    # All-in-one
    cellarium-cas benchmark all \
        --annotate-dirs ./annotate_outputs \
        --output-dir    ./benchmark_results \
        --gt-label      cell_type_ontology_term_id \
        --inferred-label cas_cell_type_name_1

    # Or step by step
    cellarium-cas benchmark confusion-matrix ...
    cellarium-cas benchmark aggregate        ...
    cellarium-cas benchmark f-measure        ...
    cellarium-cas benchmark hierarchical     ...

See :doc:`benchmarking` for full documentation of the pipeline and output columns.

.. click:: cellarium.cas.cli.benchmark:benchmark_group
   :prog: cellarium-cas benchmark
   :nested: full
