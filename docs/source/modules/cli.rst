:tocdepth: 3

Command-Line Interface
######################

``cellarium-cas`` ships a command-line interface for running annotation jobs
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
``--save-ontology-resource``. The output directory contains ``inferred_labels.csv``, ``metadata.json``, and
``ontology_resource.json`` (plus ``granularity_resource.json`` for level flavors); ``ontology_response.json`` is
read from the annotate directory but is not copied. ``--model-name`` writes a different ``model_name`` to the output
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

Benchmarking moved to the separate
`cellarium-cas-benchmark <https://github.com/cellarium-ai/cellarium-cas-benchmark>`_ package
(installed from source, not published to PyPI), which consumes the output directories produced by
``cellarium-cas annotate``.
