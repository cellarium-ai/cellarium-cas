import typing as t

from anndata import AnnData

from cellarium.cas.postprocessing.cell_ontology.cell_ontology_cache import CellOntologyCache
from cellarium.cas.postprocessing.flavors.config import FlavorConfig
from cellarium.cas.postprocessing.flavors.mapping import LevelCall
from cellarium.cas.postprocessing.flavors.selection import SelectedCall

_FIELDS = ("label", "name", "score")


def ranked_column_names(obs_prefix: str, top_k: int) -> t.List[str]:
    """Return the ranked columns: ``top_k`` positions of label, name and score."""
    return [f"{obs_prefix}_{field}_{k}" for field in _FIELDS for k in range(1, top_k + 1)]


def output_column_names(obs_prefix: str, config: FlavorConfig, top_k: int) -> t.List[str]:
    """Return every ``.obs`` column a flavor writes for ``obs_prefix``."""
    names = ranked_column_names(obs_prefix, top_k)
    return names + [f"{obs_prefix}_path_score_1"] if config.reports_path_score else names


class RankedCallColumns:
    """
    Per-cell ranked output accumulated as lists and written to ``adata.obs`` at once.

    Writes ``{prefix}_{label,name,score}_{k}`` for k = 1..top_k, with k = 1 the most granular. The level flavors
    fill these slots with L4..L1. ``{prefix}_path_score_1`` is an extra, non-ranked column for path-mean flavors.
    """

    def __init__(
        self, obs_prefix: str, n_obs: int, cl: CellOntologyCache, top_k: int, with_path_score: bool = False
    ) -> None:
        # rank-major (score, name, label per rank): the baseline's ``.obs`` column order
        names = [f"{obs_prefix}_{field}_{k}" for k in range(1, top_k + 1) for field in ("score", "name", "label")]
        if with_path_score:
            names.append(f"{obs_prefix}_path_score_1")
        self._columns: t.Dict[str, t.List] = {name: [None] * n_obs for name in names}
        self._cl = cl
        self._prefix = obs_prefix

    def assign(
        self,
        obs_indices: t.Sequence[int],
        calls: t.Sequence[t.Union[SelectedCall, LevelCall]],
        path_score: t.Optional[float] = None,
    ) -> None:
        """Write the ranked calls (rank 1 first) to every cell in ``obs_indices``."""
        p, label_of = self._prefix, self._cl.cl_names_to_labels_map.get
        values: t.Dict[str, t.Any] = {}
        for k, call in enumerate(calls, start=1):
            values.update(
                {f"{p}_name_{k}": call.name, f"{p}_label_{k}": label_of(call.name), f"{p}_score_{k}": call.score}
            )
        if f"{p}_path_score_1" in self._columns:
            values[f"{p}_path_score_1"] = path_score
        for column, value in values.items():
            for idx in obs_indices:
                self._columns[column][idx] = value

    def write_to(self, adata: AnnData) -> None:
        for column, values in self._columns.items():
            adata.obs[column] = values
