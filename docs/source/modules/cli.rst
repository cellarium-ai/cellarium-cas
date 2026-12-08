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
``ontology_resource.json``, ``granularity_resource.json``, and ``metadata.json`` by default. Pass ``--infer-labels``
to also write ``inferred_labels.csv`` with per-cell top-k cell type assignments.
Pass ``--cluster-label`` to additionally compute cluster-level label calls. Pass
``--knn-smoothing K`` to smooth CAS scores for each cell over its ``K`` nearest query-cell
neighbors while preserving single-cell resolution; this writes ``cas_knn_cell_type_*`` columns.
Top-k ranking uses longest ontology path depth by default; pass ``--shortest-path`` to rank
by shortest path depth instead (applies to ``--infer-labels``, ``--cluster-label`` and
``--knn-smoothing``).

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
output directory per flavor/configuration, without re-running annotation. Benchmark aggregation groups
by model name only, so give each flavor/configuration its own ``--model-name`` or benchmark each
directory in its own workspace; otherwise runs sharing a model name would merge their confusion
matrices. Level flavors need ``granularity_resource.json``, which ``annotate`` saves with
``--save-ontology-resource``. ``--model-name`` writes a different ``model_name`` to the output
``metadata.json``; without it the source value is kept.

.. code-block:: bash

    cellarium-cas postprocess \
        --annotate-dir ./cas_output \
        --output-dir ./cas_output_levels \
        --flavor depth_levels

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
