"""BCR-focused summaries: isotype usage, class switching, SHM and lineage trees."""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd

from ._objects import record

_ISOTYPE_PATTERNS: list[tuple[str, str]] = [
    ("IGHM", "IgM"),
    ("IGHD", "IgD"),
    ("IGHG1", "IgG1"),
    ("IGHG2", "IgG2"),
    ("IGHG3", "IgG3"),
    ("IGHG4", "IgG4"),
    ("IGHA1", "IgA1"),
    ("IGHA2", "IgA2"),
    ("IGHE", "IgE"),
    ("IGHG", "IgG"),
    ("IGHA", "IgA"),
    ("IGKC", "IgK"),
    ("IGLC", "IgL"),
]

CANONICAL_ISOTYPE_ORDER = [
    "IgM",
    "IgD",
    "IgG3",
    "IgG1",
    "IgG2",
    "IgG4",
    "IgA1",
    "IgA2",
    "IgE",
    "IgG",
    "IgA",
    "IgK",
    "IgL",
]


def classify_isotype(call: object) -> object:
    """Map a constant-region gene call (e.g. ``IGHG1*01``) to an isotype label."""

    if call is None or (isinstance(call, float) and np.isnan(call)) or pd.isna(call):
        return pd.NA
    text = re.split(r"[,;]", str(call).strip())[0].strip().upper()
    text = re.sub(r"\([^)]*\)", "", text).strip()
    text = text.split("*")[0]
    if not text:
        return pd.NA
    for prefix, label in _ISOTYPE_PATTERNS:
        if text.startswith(prefix):
            return label
    return pd.NA


def isotype_usage(
    abundance: pd.DataFrame,
    *,
    isotype_col: str = "c_call",
    sample_col: str = "sample_id",
    count_col: str = "count",
    weighted: bool = True,
    normalize: bool = True,
) -> pd.DataFrame:
    """Isotype (heavy-chain class) usage per sample from canonical BCR tables."""

    if isotype_col not in abundance.columns:
        raise KeyError(
            f"Column {isotype_col!r} is required for isotype usage; "
            "export the constant-region gene call (e.g. MiXCR -cHit, AIRR c_call)"
        )
    if sample_col not in abundance.columns:
        raise KeyError(f"Column {sample_col!r} is required")
    data = abundance.dropna(subset=[isotype_col]).copy()
    if data.empty:
        raise ValueError("No non-missing isotype calls were found")
    data["_isotype"] = data[isotype_col].map(classify_isotype)
    data = data.dropna(subset=["_isotype"])
    if data.empty:
        raise ValueError("No isotype calls could be classified into IGHM/D/G/A/E classes")
    data["_weight"] = (
        pd.to_numeric(data[count_col], errors="coerce").fillna(1.0) if weighted else 1.0
    )
    grouped = (
        data.groupby([sample_col, "_isotype"], observed=True)["_weight"].sum().rename("usage").reset_index()
    )
    if normalize:
        totals = grouped.groupby(sample_col, observed=True)["usage"].transform("sum")
        grouped["usage"] = np.divide(
            grouped["usage"], totals, out=np.zeros(len(grouped), dtype=float), where=totals.to_numpy() > 0
        )
    wide = grouped.pivot_table(
        index=sample_col, columns="_isotype", values="usage", aggfunc="sum", fill_value=0.0
    )
    order = [isotype for isotype in CANONICAL_ISOTYPE_ORDER if isotype in wide.columns]
    order += [column for column in wide.columns if column not in order]
    wide = wide[order]
    wide.columns.name = None
    wide.index = wide.index.astype(str)
    return wide


def class_switch(
    abundance: pd.DataFrame,
    *,
    group_col: str | None = None,
    isotype_col: str = "c_call",
    count_col: str = "count",
    weighted: bool = True,
) -> pd.DataFrame:
    """Identify multi-isotype clones and isotype-switch edges.

    Returns an edge table (``from_isotype, to_isotype, n_clones, total_weight``)
    where each switched clone contributes edges from its inferred root isotype
    (IgM/IgD when present, otherwise the dominant isotype). The per-clone table
    is stored in ``result.attrs["clones"]``.
    """

    if isotype_col not in abundance.columns:
        raise KeyError(f"Column {isotype_col!r} is required for class switching")
    group_col = group_col or ("clone_id" if "clone_id" in abundance.columns else "junction_aa")
    if group_col not in abundance.columns:
        raise KeyError(f"Column {group_col!r} is required to group chains into clones")
    data = abundance.dropna(subset=[group_col, isotype_col]).copy()
    data["_isotype"] = data[isotype_col].map(classify_isotype)
    data = data.dropna(subset=["_isotype"])
    if data.empty:
        raise ValueError("No isotype calls could be classified")
    data["_weight"] = (
        pd.to_numeric(data[count_col], errors="coerce").fillna(1.0) if weighted else 1.0
    )
    clone_weights = (
        data.groupby([group_col, "_isotype"], observed=True)["_weight"].sum().reset_index()
    )
    order_rank = {name: index for index, name in enumerate(CANONICAL_ISOTYPE_ORDER)}

    def root_isotype(isotypes: list[str], weights: dict[str, float]) -> str:
        for naive in ("IgM", "IgD"):
            if naive in isotypes:
                return naive
        return max(isotypes, key=lambda name: (weights[name], -order_rank.get(name, 99)))

    clone_rows: list[dict[str, object]] = []
    edge_rows: list[dict[str, object]] = []
    for clone, block in clone_weights.groupby(group_col, observed=True, sort=False):
        weights = dict(zip(block["_isotype"], block["_weight"]))
        isotypes = sorted(weights, key=lambda name: (order_rank.get(name, 99)))
        dominant = max(isotypes, key=lambda name: weights[name])
        root = root_isotype(isotypes, weights)
        switched = len(isotypes) > 1
        clone_rows.append(
            {
                "clone_id": str(clone),
                "isotypes": ";".join(isotypes),
                "n_isotypes": len(isotypes),
                "switched": switched,
                "root_isotype": root,
                "dominant_isotype": dominant,
                "total_weight": float(sum(weights.values())),
            }
        )
        if switched:
            for target in isotypes:
                if target == root:
                    continue
                edge_rows.append(
                    {
                        "clone_id": str(clone),
                        "from_isotype": root,
                        "to_isotype": target,
                        "weight": float(weights[target]),
                    }
                )
    clones = pd.DataFrame(
        clone_rows,
        columns=[
            "clone_id",
            "isotypes",
            "n_isotypes",
            "switched",
            "root_isotype",
            "dominant_isotype",
            "total_weight",
        ],
    )
    if edge_rows:
        edges = (
            pd.DataFrame(edge_rows)
            .groupby(["from_isotype", "to_isotype"], observed=True)
            .agg(n_clones=("clone_id", "nunique"), total_weight=("weight", "sum"))
            .reset_index()
        )
    else:
        edges = pd.DataFrame(columns=["from_isotype", "to_isotype", "n_clones", "total_weight"])
    edges.attrs["clones"] = clones
    return edges


def _is_gap(symbol: str) -> bool:
    return symbol in {".", "-", "N", "?", " "}


def _alignment_mutations(sequence: str, germline: str) -> tuple[int, int]:
    length = min(len(sequence), len(germline))
    mutations = 0
    aligned = 0
    for index in range(length):
        left = sequence[index]
        right = germline[index]
        if _is_gap(left) or _is_gap(right):
            continue
        aligned += 1
        if left != right:
            mutations += 1
    return mutations, aligned


def _germline_candidates() -> tuple[str, ...]:
    return (
        "germline_alignment_d_mask",
        "germline_alignment_airr",
        "germline_alignment",
        "germline_alignment_d",
    )


def shm_summary(
    data,
    *,
    sequence_key: str = "sequence_alignment",
    germline_key: str | None = None,
    clone_key: str = "clone_id",
    airr_mod: str = "airr",
    key_added: str = "shm_summary",
) -> pd.DataFrame:
    """Somatic hypermutation frequency from AIRR sequence/germline alignments.

    Accepts a canonical AIRR-like DataFrame or a native AIRR/MuData object.
    Columns: ``sequence_id, cell_id, clone_id, sample_id, isotype, shm_count,
    aligned_length, shm_frequency``. 10x junction-only inputs lack germline
    alignments and raise a descriptive error instead of guessing.
    """

    if isinstance(data, pd.DataFrame):
        table = data.copy()
        native = False
    else:
        from .get import chain_table

        table = chain_table(data, airr_mod=airr_mod)
        native = True
    if sequence_key not in table.columns:
        raise ValueError(
            f"SHM requires the AIRR alignment field {sequence_key!r}; "
            "import aligned AIRR data (sequence_alignment + germline_alignment_d_mask)"
        )
    if germline_key is None:
        germline_key = next((key for key in _germline_candidates() if key in table.columns), None)
        if germline_key is None:
            raise ValueError(
                "SHM requires a germline alignment field "
                f"(one of {list(_germline_candidates())}); import aligned AIRR data"
            )
    elif germline_key not in table.columns:
        raise ValueError(f"Germline alignment field {germline_key!r} is missing")
    rows: list[dict[str, object]] = []
    for index, row in table.iterrows():
        sequence = row[sequence_key]
        germline = row[germline_key]
        if pd.isna(sequence) or pd.isna(germline):
            continue
        sequence = str(sequence).upper()
        germline = str(germline).upper()
        if not sequence or not germline:
            continue
        mutations, aligned = _alignment_mutations(sequence, germline)
        if aligned == 0:
            continue
        c_call = row.get("c_call") if "c_call" in table.columns else None
        rows.append(
            {
                "sequence_id": row.get("sequence_id", index) if "sequence_id" in table.columns else index,
                "cell_id": row.get("cell_id") if "cell_id" in table.columns else pd.NA,
                "clone_id": row.get(clone_key) if clone_key in table.columns else pd.NA,
                "sample_id": row.get("sample_id") if "sample_id" in table.columns else pd.NA,
                "isotype": classify_isotype(c_call),
                "shm_count": int(mutations),
                "aligned_length": int(aligned),
                "shm_frequency": float(mutations / aligned),
            }
        )
    result = pd.DataFrame(
        rows,
        columns=[
            "sequence_id",
            "cell_id",
            "clone_id",
            "sample_id",
            "isotype",
            "shm_count",
            "aligned_length",
            "shm_frequency",
        ],
    )
    if native:
        record(
            data,
            key_added,
            result,
            params={
                "sequence_key": sequence_key,
                "germline_key": germline_key,
                "definition": "mismatches / aligned_non_gap_positions",
            },
        )
    return result


# ---------------------------------------------------------------------------
# Newick lineage tree parsing (for Immcantation / Change-O / Dandelion output)
# ---------------------------------------------------------------------------

def _parse_newick_node(text: str, position: int) -> tuple[dict, int]:
    children: list[dict] = []
    if position < len(text) and text[position] == "(":
        position += 1
        while True:
            child, position = _parse_newick_node(text, position)
            children.append(child)
            if position < len(text) and text[position] == ",":
                position += 1
                continue
            if position < len(text) and text[position] == ")":
                position += 1
            break
    start = position
    while position < len(text) and text[position] not in ",():;":
        position += 1
    name = text[start:position].strip() or None
    length = 0.0
    if position < len(text) and text[position] == ":":
        position += 1
        start = position
        while position < len(text) and text[position] not in ",():;":
            position += 1
        try:
            length = float(text[start:position])
        except ValueError:
            length = 0.0
    return {"name": name, "length": length, "children": children}, position


def parse_newick(newick: str) -> dict:
    """Parse a Newick string into nested dicts (name, length, children)."""

    if not isinstance(newick, str) or not newick.strip():
        raise ValueError("newick must be a non-empty string")
    text = newick.strip()
    node, _ = _parse_newick_node(text, 0)
    return node


def _tree_stats(node: dict) -> tuple[int, int, float]:
    children = node["children"]
    length = float(node.get("length") or 0.0)
    if not children:
        return 1, 1, length
    leaves = 0
    nodes = 1
    total = length
    for child in children:
        child_leaves, child_nodes, child_total = _tree_stats(child)
        leaves += child_leaves
        nodes += child_nodes
        total += child_total
    return leaves, nodes, total


def lineage_trees(
    trees,
    *,
    clone_col: str = "clone_id",
    newick_col: str = "newick",
    key_added: str = "lineage_trees",
) -> pd.DataFrame:
    """Import BCR lineage trees produced by Immcantation/Change-O or Dandelion.

    ``trees`` may be a DataFrame with ``newick`` (and optional clone id) column,
    a dict ``{clone_id: newick}``, a list of Newick strings, or a path to a
    ``.nwk``/``.newick`` file or directory. Returns a summary table; parsed
    trees live in ``result.attrs["trees"]``.
    """

    entries: list[tuple[str, str]] = []
    if isinstance(trees, pd.DataFrame):
        if newick_col not in trees.columns:
            raise KeyError(f"trees DataFrame must contain {newick_col!r}")
        for index, row in trees.iterrows():
            clone = str(row[clone_col]) if clone_col in trees.columns else f"tree_{index}"
            entries.append((clone, str(row[newick_col])))
    elif isinstance(trees, dict):
        entries = [(str(key), str(value)) for key, value in trees.items()]
    elif isinstance(trees, (str, Path)):
        path = Path(trees)
        files = sorted(path.glob("*.nw*")) if path.is_dir() else [path]
        if not files:
            raise FileNotFoundError(f"No Newick files found at {path}")
        for file in files:
            entries.append((file.stem, file.read_text().strip()))
    elif isinstance(trees, (list, tuple)):
        entries = [(f"tree_{index}", str(value)) for index, value in enumerate(trees)]
    else:
        raise TypeError("trees must be a DataFrame, dict, iterable of Newick strings or path")
    rows: list[dict[str, object]] = []
    parsed: dict[str, dict] = {}
    for clone, newick in entries:
        node = parse_newick(newick)
        leaves, nodes, total_length = _tree_stats(node)
        parsed[clone] = node
        rows.append(
            {
                "clone_id": clone,
                "n_leaves": leaves,
                "n_nodes": nodes,
                "total_branch_length": total_length,
                "newick": newick.strip(),
            }
        )
    result = pd.DataFrame(
        rows, columns=["clone_id", "n_leaves", "n_nodes", "total_branch_length", "newick"]
    )
    result.attrs["trees"] = parsed
    return result