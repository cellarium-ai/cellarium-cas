import typing as t

import pandas as pd
from anndata import AnnData

from cellarium.cas.postprocessing.flavors import NUM_CALL_SLOTS

_COLUMN_FIELDS = ("label", "name", "score")


def collect_label_frame(*, adata: AnnData, prefixes: t.Sequence[str]) -> pd.DataFrame:
    """
    Collect the ranked label columns written into ``adata.obs`` for *prefixes*.

    Columns follow ``{prefix}_{field}_{slot}`` with fields ``label``, ``name`` and ``score`` and slots
    ``1..NUM_CALL_SLOTS``; columns absent from ``adata.obs`` are skipped.

    :param adata: AnnData object holding the postprocessing columns in ``obs``.
    :param prefixes: Observation prefixes written by the postprocessing calls.
    :return: DataFrame of the collected columns, indexed like ``adata.obs``.
    """
    columns = [
        f"{prefix}_{field}_{slot}"
        for prefix in prefixes
        for field in _COLUMN_FIELDS
        for slot in range(1, NUM_CALL_SLOTS + 1)
        if f"{prefix}_{field}_{slot}" in adata.obs.columns
    ]
    return pd.DataFrame(adata.obs[columns], index=adata.obs.index)
