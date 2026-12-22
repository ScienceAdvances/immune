"""Antigen-specificity database adapters (VDJdb, McPAS-TCR) for TCR/BCR queries."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from ._objects import record

SPECIFICITY_COLUMNS = [
    "query_id",
    "junction_aa",
    "v_call",
    "j_call",
    "antigen",
    "antigen_gene",
    "mhc",
    "species",
    "source",
]


def _read_delimited(source) -> pd.DataFrame:
    if isinstance(source, pd.DataFrame):
        return source.copy()
    path = Path(source)
    if not path.exists():
        raise FileNotFoundError(path)
    name = path.name.lower()
    if name.endswith((".csv", ".csv.gz")):
        return pd.read_csv(path, low_memory=False)
    return pd.read_csv(path, sep="\t", low_memory=False)


def _pick(frame: pd.DataFrame, aliases: list[str]) -> pd.Series:
    for alias in aliases:
        if alias in frame.columns:
            return frame[alias]
    return pd.Series(pd.NA, index=frame.index, dtype="object")


def _clean_str(values: pd.Series) -> pd.Series:
    text = values.astype("string").str.strip()
    return text.mask(text.eq("") | text.eq("None") | text.eq("nan"))


def read_vdjdb(source) -> pd.DataFrame:
    """Read a VDJdb export (TSV/CSV or DataFrame) into a common match schema."""

    raw = _read_delimited(source)
    result = pd.DataFrame(index=raw.index)
    result["junction_aa"] = _clean_str(
        _pick(raw, ["cdr3", "cdr3_aa", "junction_aa", "aa"]).astype("string").str.upper()
    )
    result["v_call"] = _clean_str(_pick(raw, ["v.segm", "v_call", "v_gene", "v"]).astype("string").str.upper())
    result["j_call"] = _clean_str(_pick(raw, ["j.segm", "j_call", "j_gene", "j"]).astype("string").str.upper())
    result["antigen"] = _clean_str(_pick(raw, ["antigen.epitope", "antigen", "epitope", "peptide"]))
    result["antigen_gene"] = _clean_str(_pick(raw, ["antigen.gene", "gene", "antigen_gene"]))
    mhc_a = _pick(raw, ["mhc.a", "mhc_a"])
    mhc_b = _pick(raw, ["mhc.b", "mhc_b"])
    mhc_general = _pick(raw, ["mhc", "mhc.class"])
    combined = mhc_a.astype("string").fillna("") + "-" + mhc_b.astype("string").fillna("")
    combined = combined.str.strip("-").replace("", pd.NA)
    result["mhc"] = combined.where(combined.notna(), mhc_general)
    result["species"] = _clean_str(_pick(raw, ["species", "antigen.species"]))
    result["source"] = "vdjdb"
    result = result.dropna(subset=["junction_aa"]).reset_index(drop=True)
    return result


def read_mcpas(source) -> pd.DataFrame:
    """Read an McPAS-TCR table (CSV/TSV or DataFrame) into the common match schema."""

    raw = _read_delimited(source)
    tables: list[pd.DataFrame] = []
    chain_specs = [
        ("CDR3.beta", ["V.beta", "V.beta.gene", "V_beta"], ["J.beta", "J.beta.gene", "J_beta"]),
        ("CDR3.alpha", ["V.alpha", "V.alpha.gene", "V_alpha"], ["J.alpha", "J.alpha.gene", "J_alpha"]),
        ("CDR3", ["V", "V.gene", "V_gene"], ["J", "J.gene", "J_gene"]),
    ]
    epitope = _clean_str(_pick(raw, ["Epitope.peptide", "Epitope", "Epitope.Peptide", "Antigen"]))
    antigen_gene = _clean_str(_pick(raw, ["Antigen", "Antigen.gene"]))
    species = _clean_str(_pick(raw, ["Species", "species"]))
    mhc = _clean_str(_pick(raw, ["MHC", "MHC.class", "MHC.type"]))
    for cdr3_col, v_cols, j_cols in chain_specs:
        if cdr3_col not in raw.columns:
            continue
        frame = pd.DataFrame(index=raw.index)
        frame["junction_aa"] = _clean_str(raw[cdr3_col].astype("string").str.upper())
        frame["v_call"] = _clean_str(_pick(raw, v_cols).astype("string").str.upper())
        frame["j_call"] = _clean_str(_pick(raw, j_cols).astype("string").str.upper())
        frame["antigen"] = epitope
        frame["antigen_gene"] = antigen_gene
        frame["mhc"] = mhc
        frame["species"] = species
        frame["source"] = "mcpas"
        tables.append(frame.dropna(subset=["junction_aa"]))
        if cdr3_col == "CDR3.beta" and "CDR3.alpha" not in raw.columns and "CDR3" not in raw.columns:
            break
    if not tables:
        raise ValueError(
            "No recognized McPAS CDR3 column (CDR3, CDR3.beta, CDR3.alpha) was found"
        )
    result = pd.concat(tables, ignore_index=True)
    return result.drop_duplicates().reset_index(drop=True)


def read_specificity_db(source) -> pd.DataFrame:
    """Auto-detect a VDJdb or McPAS-TCR file/DataFrame and normalize its schema."""

    frame = _read_delimited(source)
    columns = {str(column).lower() for column in frame.columns}
    if {"cdr3", "v.segm", "j.segm"} & columns or "antigen.epitope" in columns:
        return read_vdjdb(frame)
    if columns & {"cdr3.beta", "cdr3.alpha", "epitope.peptide", "epitope.peptide".lower()}:
        return read_mcpas(frame)
    if "junction_aa" in frame.columns:
        result = frame.copy()
        for column in SPECIFICITY_COLUMNS[1:-1]:
            if column not in result.columns:
                result[column] = pd.NA
        result["source"] = result.get("source", "reference")
        return result
    # Generic fallback: try VDJdb mapping and validate.
    candidate = read_vdjdb(frame)
    if candidate.empty:
        raise ValueError("Could not recognize the specificity database schema")
    return candidate


def _strip_allele(value: object) -> object:
    if value is None or pd.isna(value):
        return pd.NA
    return str(value).split("*")[0].strip().upper()


def _hamming_within(a: str, b: str, max_mismatch: int) -> bool:
    if len(a) != len(b):
        return False
    mismatches = sum(1 for left, right in zip(a, b) if left != right)
    return mismatches <= max_mismatch


def annotate_specificity(
    query,
    reference,
    *,
    sequence_col: str = "junction_aa",
    v_col: str = "v_call",
    j_col: str = "j_call",
    query_id_col: str | None = None,
    match_v: bool = False,
    max_mismatch: int = 0,
    airr_mod: str = "airr",
    key_added: str = "specificity_annotation",
):
    """Annotate TCR/BCR chains by exact (or near-exact) CDR3 matches to VDJdb/McPAS.

    ``reference`` may be a path or DataFrame (VDJdb, McPAS-TCR or the common
    schema). Returned rows keep every hypothesis, including ambiguous matches;
    database version and matching parameters are recorded on native objects.
    """

    if isinstance(query, pd.DataFrame):
        table = query.copy()
        native = False
    else:
        from .get import chain_table

        table = chain_table(query, airr_mod=airr_mod)
        native = True
    if sequence_col not in table.columns:
        raise KeyError(f"Query table is missing sequence column {sequence_col!r}")
    if v_col not in table.columns:
        table[v_col] = pd.NA
    if j_col not in table.columns:
        table[j_col] = pd.NA
    for column in (sequence_col, v_col, j_col):
        table[column] = table[column].astype("string").str.upper().str.strip()
    if query_id_col is not None and query_id_col in table.columns:
        table["_query_id"] = table[query_id_col].astype(str)
    elif "sequence_id" in table.columns:
        table["_query_id"] = table["sequence_id"].astype(str)
    elif "cell_id" in table.columns:
        table["_query_id"] = table["cell_id"].astype(str)
    else:
        table["_query_id"] = [f"q{index}" for index in range(len(table))]
    db = reference if isinstance(reference, pd.DataFrame) else _read_delimited(reference)
    if "junction_aa" not in db.columns:
        db = read_specificity_db(reference)
    db = db.dropna(subset=["junction_aa"]).copy()
    db["junction_aa"] = db["junction_aa"].astype("string").str.upper().str.strip()
    for column in ("v_call", "j_call", "antigen", "antigen_gene", "mhc", "species", "source"):
        if column not in db.columns:
            db[column] = pd.NA
    query_valid = table.dropna(subset=[sequence_col])
    if max_mismatch <= 0:
        merged = query_valid.merge(
            db[["junction_aa", "v_call", "j_call", "antigen", "antigen_gene", "mhc", "species", "source"]],
            on=sequence_col,
            how="inner",
            suffixes=("_query", "_ref"),
        )
        if match_v:
            query_v = merged["v_call_query"].map(_strip_allele)
            ref_v = merged["v_call_ref"].map(_strip_allele)
            merged = merged[query_v.eq(ref_v)]
        output = pd.DataFrame(
            {
                "query_id": merged["_query_id"],
                "junction_aa": merged[sequence_col],
                "v_call": merged["v_call_query"],
                "j_call": merged["j_call_query"],
                "antigen": merged["antigen"],
                "antigen_gene": merged["antigen_gene"],
                "mhc": merged["mhc"],
                "species": merged["species"],
                "source": merged["source"],
            }
        )
    else:
        db_unique = db.drop_duplicates(subset=["junction_aa"]).reset_index(drop=True)
        rows: list[dict[str, object]] = []
        ref_sequences = db_unique["junction_aa"].tolist()
        for _, row in query_valid.iterrows():
            sequence = row[sequence_col]
            query_v = _strip_allele(row[v_col]) if match_v else None
            for index, reference_sequence in enumerate(ref_sequences):
                if not _hamming_within(str(sequence), str(reference_sequence), int(max_mismatch)):
                    continue
                reference_row = db_unique.iloc[index]
                if match_v and query_v != _strip_allele(reference_row["v_call"]):
                    continue
                rows.append(
                    {
                        "query_id": row["_query_id"],
                        "junction_aa": sequence,
                        "v_call": row[v_col],
                        "j_call": row[j_col],
                        "antigen": reference_row["antigen"],
                        "antigen_gene": reference_row["antigen_gene"],
                        "mhc": reference_row["mhc"],
                        "species": reference_row["species"],
                        "source": reference_row["source"],
                    }
                )
        output = pd.DataFrame(rows, columns=SPECIFICITY_COLUMNS)
    output = pd.DataFrame(output, columns=SPECIFICITY_COLUMNS)
    output = output.drop_duplicates().reset_index(drop=True)
    if native:
        record(
            query,
            key_added,
            output,
            params={
                "sequence_col": sequence_col,
                "match_v": bool(match_v),
                "max_mismatch": int(max_mismatch),
                "n_reference_rows": int(len(db)),
                "sources": sorted(map(str, output["source"].dropna().unique())),
            },
        )
    return output


def specificity_summary(matches: pd.DataFrame, *, by: str = "antigen", top_n: int = 20) -> pd.DataFrame:
    """Count matched queries per antigen (or another reference annotation)."""

    if by not in matches.columns:
        raise KeyError(by)
    if matches.empty:
        return pd.DataFrame(columns=[by, "n_matches", "n_queries"])
    table = matches.dropna(subset=[by]).copy()
    grouped = (
        table.groupby(by, observed=True)
        .agg(n_matches=("query_id", "size"), n_queries=("query_id", "nunique"))
        .reset_index()
        .sort_values(["n_queries", "n_matches"], ascending=[False, False])
        .reset_index(drop=True)
    )
    return grouped.head(int(top_n)) if top_n else grouped