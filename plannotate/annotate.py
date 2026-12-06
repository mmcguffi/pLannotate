"""Collect, rank, and finalize annotations for a DNA sequence."""

import logging
import shlex
from collections.abc import Mapping
from functools import lru_cache, partial
from pathlib import Path
from typing import Any, cast

import pandas as pd
from Bio.Seq import Seq

from . import _concurrency, _nested, _package_data, _sqlite
from ._filter import filter_and_clean_hits
from ._schema import ADAPTER_COLUMNS, ANNOTATION_COLUMNS
from ._tools.methods import run as run_tool

logger = logging.getLogger(__name__)

# Sources retained in fast mode: the nucleotide snapgene search and the tiny
# fpbase diamond db are the two cheapest sources (cost 0.45 and 0.03), yet cover
# the bulk of common engineered features. Fast mode skips the costly swissprot
# and Rfam scans, which together account for nearly all annotation runtime.
FAST_SOURCES = frozenset({"snapgene", "fpbase"})

# Public accession formats for the corresponding packaged search indexes.
_BUILTIN_DB_XREFS = {
    ("swissprot", "diamond"): (
        "UniProtKB/Swiss-Prot",
        r"[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2}",
    ),
    ("Rfam", "infernal"): ("RFAM", r"RF[0-9]{5}"),
}


def _circular_search_query(query: str) -> str:
    """Double a circular query so features spanning the linear seam are recovered.

    The whole sequence is searched twice end-to-end, which is lossless regardless
    of where the arbitrary circular->linear seam falls. Trimming the second copy
    to a window was tried (both per-source and at a rotated-ori seam) but perturbs
    the genome-wide overlap/culling resolution non-locally -- it can drop or swap
    low-quality fragment calls far from the seam -- so the full second copy is kept.
    """
    return query + query


def _collect_source_hits(
    queries: dict[str, str],
    source_name: str,
    source_config: dict[str, Any],
    is_linear: bool,
    threads: int = 1,
    *,
    true_lens: dict[str, int],
    fast: bool = False,
) -> pd.DataFrame:
    """Collect and enrich hits from one configured annotation source.

    ``queries`` maps each query id to the sequence already prepared for searching
    (doubled for a circular, full-length search; see :func:`_build_search_queries`).
    Every query is searched in a single tool invocation and hits are kept apart by
    the ``qseqid`` column. In ``fast`` mode the query is searched once and
    seam-spanning features are reconstructed per query afterwards by
    :func:`_stitch_seam_hits`, halving the search at the cost of a little seam
    fidelity (see :data:`FAST_SOURCES`).
    """
    hits = run_tool(queries, source_config, threads=threads)
    if hits.empty:
        return pd.DataFrame()

    missing_columns = set(ADAPTER_COLUMNS) - set(hits.columns)
    if missing_columns:
        missing = ", ".join(sorted(missing_columns))
        raise ValueError(f"Source {source_name!r} did not return columns: {missing}")
    # Record each query's true sequence length rather than the doubled search length
    # so the circular wrap in _filter and the construct geometry use the real size.
    hits["qlen"] = hits["qseqid"].map(true_lens)
    if fast and not is_linear:
        # seam stitching is per-query: each group carries one qlen and one origin
        method = str(source_config["method"])
        hits = pd.concat(
            [
                _stitch_seam_hits(group, method)
                for _, group in hits.groupby("qseqid", sort=False)
            ],
            ignore_index=True,
        )
    return _enrich_hits(hits, source_name, source_config)


# Subject coordinates have been normalized to nucleotide-equivalent units by this
# point. Preserve BLAST's historical three-nucleotide slack while giving DIAMOND the
# equivalent of its historical three-residue slack.
_SEAM_SUBJECT_TOLERANCES = {"blast": 3, "blastn": 3, "diamond": 9}


def _stitch_seam_hits(hits: pd.DataFrame, method: str) -> pd.DataFrame:
    """Fuse terminal fragment pairs into origin-spanning hits (fast mode).

    Without the doubled query, a feature crossing the circular seam is reported as
    two partial alignments -- one ending at the last base, one starting at the
    first. When such a pair shares a subject, a strand, and contiguous subject
    coordinates, it is one feature split by the seam, so it is merged into a single
    hit whose query end is pushed past ``qlen``. The existing circular wrap in
    :mod:`._filter` then folds that back into an origin-spanning interval, exactly
    as the doubled-query path does.
    """
    try:
        subject_tolerance = _SEAM_SUBJECT_TOLERANCES[method.lower()]
    except KeyError:
        supported = ", ".join(sorted(_SEAM_SUBJECT_TOLERANCES))
        raise ValueError(
            f"Fast seam stitching does not support method {method!r}; "
            f"choose one of: {supported}"
        ) from None

    if hits.empty:
        return hits

    qlen = int(hits["qlen"].iloc[0])
    q_lo = hits[["qstart", "qend"]].min(axis=1)
    q_hi = hits[["qstart", "qend"]].max(axis=1)
    s_lo = hits[["sstart", "send"]].min(axis=1)
    s_hi = hits[["sstart", "send"]].max(axis=1)
    right_fragments = hits.index[q_hi == qlen].tolist()  # touch the last base
    left_fragments = hits.index[q_lo == 1].tolist()  # touch the first base
    if not right_fragments or not left_fragments:
        return hits

    merged_rows: list[dict[str, Any]] = []
    consumed: set[int] = set()
    for right in right_fragments:
        if right in consumed:
            continue
        best_left: int | None = None
        best_gap = subject_tolerance + 1
        best_overlap = 0
        for left in left_fragments:
            if left == right or left in consumed:
                continue
            if hits.at[right, "sseqid"] != hits.at[left, "sseqid"]:
                continue
            if hits.at[right, "sframe"] != hits.at[left, "sframe"]:
                continue
            # the subject must continue where the partner stops; check both
            # orderings so forward and reverse strands are handled alike. A negative
            # offset means the fragments overlap in the subject rather than abut,
            # which the tolerance still accepts -- an aligner can extend both
            # fragments a little past the seam -- but the overlap must not then be
            # counted twice in the merged length.
            offset = min(
                (
                    int(s_lo[left]) - (int(s_hi[right]) + 1),
                    int(s_lo[right]) - (int(s_hi[left]) + 1),
                ),
                key=abs,
            )
            if abs(offset) < best_gap:
                best_gap = abs(offset)
                best_left = left
                best_overlap = max(0, -offset)
        if best_left is None:
            continue
        consumed.add(right)
        consumed.add(best_left)
        # .loc[label] is typed Series | DataFrame; the labels are unique here, so
        # cast to Series to keep mypy happy across pandas-stub versions.
        right_row = cast("pd.Series", hits.loc[right])
        left_row = cast("pd.Series", hits.loc[best_left])
        merged_rows.append(_merge_seam_pair(right_row, left_row, qlen, best_overlap))

    if not merged_rows:
        return hits
    kept = hits.drop(index=list(consumed))
    return pd.concat([kept, pd.DataFrame(merged_rows)], ignore_index=True)


def _merge_seam_pair(
    right: pd.Series, left: pd.Series, qlen: int, overlap: int = 0
) -> dict[str, Any]:
    """Combine a query-3' fragment and a query-5' fragment into one wrapped hit.

    ``overlap`` is how far the two fragments cover the same subject positions. The
    merged hit spans their union, so those positions are aligned once however many
    fragments report them; summing the two lengths instead would push ``length`` past
    ``slen`` and inflate every downstream match fraction.
    """
    right_start = min(int(right["qstart"]), int(right["qend"]))
    left_end = max(int(left["qstart"]), int(left["qend"]))
    aligned = int(right["length"]) + int(left["length"])
    total_length = aligned - overlap
    # length-weighted identity so a short, weaker fragment cannot dominate
    pident = (
        right["pident"] * int(right["length"]) + left["pident"] * int(left["length"])
    ) / aligned

    merged = right.copy()
    # span runs from the 3'-end fragment through the seam (qlen) into the 5'-start
    # fragment; the >qlen end is wrapped later by _adjust_circular_coordinates
    merged["qstart"] = right_start
    merged["qend"] = qlen + left_end
    merged["length"] = total_length
    merged["pident"] = pident
    merged["evalue"] = min(float(right["evalue"]), float(left["evalue"]))
    # The fragments are adjacent in the subject, so their union is the matched span.
    # Take it from the extremes of both rows and re-orient: a reverse-strand hit is
    # reported descending (sstart > send), so pairing the two starts against the two
    # ends would collapse the span to the few bases either side of the join.
    bounds = (
        int(right["sstart"]),
        int(right["send"]),
        int(left["sstart"]),
        int(left["send"]),
    )
    # read the convention off the row itself: a translated (DIAMOND) hit always
    # ascends through its protein subject, whatever the query frame
    descending = int(right["sstart"]) > int(right["send"])
    merged["sstart"] = max(bounds) if descending else min(bounds)
    merged["send"] = min(bounds) if descending else max(bounds)
    # plus-strand query order across the seam is the 3'-end fragment then the 5'
    merged["qseq"] = str(right["qseq"]) + str(left["qseq"])
    # NOTE: a fused hit has no honest traceback. btop encodes a match run as a decimal
    # integer, so joining "60" and "40" reads as one 6040-base run rather than 100, and
    # the fragments may sit slightly apart in the subject -- a gap btop cannot
    # express without the subject bases. Report none, as Infernal does.
    merged["btop"] = ""
    return cast(dict[str, Any], merged.to_dict())


def strip_pdb_wrapper(sequence_ids: pd.Series) -> pd.Series:
    """Strip a PDB wrapper from a hit id (pdb|1ABC|A -> 1ABC).

    Single source of truth for this normalization; ``_database_builder`` reuses it
    so synthesized descriptions are keyed exactly as the enriched hits are.
    """
    identifiers = sequence_ids.astype(str)
    accessions = identifiers.str.extract(r"^pdb\|([^|]+)\|[^|]*$", expand=False)
    return accessions.fillna(identifiers)


def _pdb_metadata_alternates(sequence_ids: pd.Series) -> pd.Series:
    """Recover BLAST's ``accession_chain`` spelling for underscore-containing ids.

    makeblastdb interprets an id such as ``12Pk_tag`` as ``pdb|12Pk|tag``. The
    descriptions database correctly retains ``12Pk_tag``; this alternate is used
    only if the usual accession-only key has no metadata row, so real PDB entries
    that are keyed as ``1ABC`` keep their established behavior.
    """
    parts = sequence_ids.astype(str).str.extract(
        r"^pdb\|([^|]+)\|([^|]+)$", expand=True
    )
    return (parts[0] + "_" + parts[1]).where(parts.notna().all(axis=1), "")


def _enrich_hits(
    hits: pd.DataFrame,
    source_name: str,
    source_config: dict[str, Any],
) -> pd.DataFrame:
    """Attach descriptions, feature types, and priority to raw hits."""
    enriched = hits.copy()
    enriched["db"] = source_name
    raw_ids = enriched["sseqid"].astype(str)
    enriched["sseqid"] = strip_pdb_wrapper(raw_ids)
    alternates = _pdb_metadata_alternates(raw_ids)
    alternate_hits = enriched.loc[alternates.ne("")].copy()
    alternate_hits["sseqid"] = alternates.loc[alternates.ne("")]
    # Infernal has no descriptions database: its adapter-supplied metadata is the
    # only authoritative source and must reach _load_feature_details intact.
    detail_hits = pd.concat([enriched, alternate_hits], ignore_index=True)
    details = _load_feature_details(detail_hits, source_name, source_config)
    detail_ids = set(details["sseqid"].astype(str))
    use_alternate = ~enriched["sseqid"].isin(detail_ids) & alternates.isin(detail_ids)
    enriched.loc[use_alternate, "sseqid"] = alternates.loc[use_alternate]
    enriched = enriched.merge(
        details,
        on="sseqid",
        how="left",
        suffixes=("_original", ""),
    )
    duplicate_columns = [
        column for column in enriched if str(column).endswith("_original")
    ]
    enriched = enriched.drop(columns=duplicate_columns)
    if "type" in enriched.columns:
        enriched = enriched.loc[enriched["type"] != "primer_bind"]

    enriched["priority"] = source_config["priority"]
    if "priority_mod" in enriched.columns:
        # a left-merge miss (hit absent from the descriptions DB) leaves priority_mod
        # NaN; treat it as no penalty so it cannot poison the score downstream.
        priority_mod = enriched.pop("priority_mod").fillna(0)
        enriched["priority"] = (enriched["priority"] + priority_mod).astype(int)
    if xref := _db_xref_format(source_name, source_config):
        prefix, pattern = xref
        ids = enriched["sseqid"].astype(str).str.strip()
        enriched["db_xref"] = (prefix + ":" + ids).where(ids.str.fullmatch(pattern))
    return enriched


def _db_xref_format(
    source_name: str, source_config: dict[str, Any]
) -> tuple[str, str] | None:
    """Return a public accession format only for a packaged search index."""
    if source_config.get("location") != "Default":
        return None
    method = str(source_config.get("method"))
    xref = _BUILTIN_DB_XREFS.get((source_name, method))
    if xref is not None and method == "diamond":
        # DIAMOND accepts a second database argument after the configured path.
        parameters = shlex.split(str(source_config.get("parameters", "")))
        if any(arg == "--db" or arg.startswith(("-d", "--db=")) for arg in parameters):
            return None
    return xref


def _load_feature_details(
    hits: pd.DataFrame,
    source_name: str,
    source_config: dict[str, Any],
) -> pd.DataFrame:
    detail_config = source_config["details"]
    detail_location = detail_config["location"]
    if detail_location is None or detail_location == "None":
        # details are synthesized from the hits themselves. Only Infernal/Rfam hits
        # carry name/type/blurb inline; a hand-configured blast/diamond source with
        # details.location None has none of them, so synthesize the missing columns
        # (name defaults to the id) rather than KeyError. Collapse repeats to one row
        # per sseqid; otherwise the merge below fans out when an id occurs twice.
        present = [
            column
            for column in ("sseqid", "name", "type", "blurb")
            if column in hits.columns
        ]
        details = hits[present].drop_duplicates(subset="sseqid").copy()
        if "name" not in details.columns:
            details["name"] = details["sseqid"]
        if "type" not in details.columns:
            details["type"] = "misc_feature"
        if "blurb" not in details.columns:
            details["blurb"] = ""
        details = details[["sseqid", "name", "type", "blurb"]]
    else:
        sequence_ids = {
            identifier for identifier in hits["sseqid"].tolist() if identifier
        }
        details = _sqlite.load_descriptions_from_sqlite(
            source_name,
            sequence_ids,
            source_config,
        )

    if detail_config.get("priority_from_protein_existence", False):
        details["priority_mod"] = details["blurb"].map(_existence_level_priority)
    default_type = detail_config.get("default_type")
    if default_type and default_type != "None":
        details["type"] = default_type
    return details


def _existence_level_priority(description: object) -> int:
    """Translate a Swiss-Prot existence level into a priority penalty."""
    if not isinstance(description, str):
        return 0
    marker = "existence level"
    marker_position = description.find(marker)
    if marker_position == -1:
        return 0
    try:
        return int(description[marker_position + len(marker) + 1]) - 1
    except (ValueError, IndexError):
        return 0


def _build_search_queries(
    seqs: dict[str, str], is_linear: bool, fast: bool
) -> tuple[dict[str, str], dict[str, int]]:
    """Prepare the search query and record the true length for each sequence.

    A circular search doubles the query so a feature crossing the linear seam is
    recovered as one alignment; linear and ``fast`` searches use the sequence as-is.
    The true (undoubled) length is tracked separately so downstream geometry uses the
    real plasmid size.
    """
    queries: dict[str, str] = {}
    true_lens: dict[str, int] = {}
    for query_id, seq in seqs.items():
        if is_linear or fast:
            queries[query_id] = seq
        else:
            queries[query_id] = _circular_search_query(seq)
        true_lens[query_id] = len(seq)
    return queries, true_lens


def _collect_hits_batch(
    seqs: dict[str, str],
    is_linear: bool,
    yaml_file: Path,
    cores: int,
    fast: bool = False,
) -> pd.DataFrame:
    """Search every sequence at once and return all candidate hits, keyed by qseqid.

    Each configured source runs a single tool invocation over the multi-FASTA of all
    queries, so the tool's startup and database-load cost is paid once for the whole
    batch instead of once per sequence.
    """
    sources = _package_data.get_yaml(yaml_file)
    if fast:
        sources = {
            name: config for name, config in sources.items() if name in FAST_SOURCES
        }
    if not sources or not seqs:
        return pd.DataFrame()

    queries, true_lens = _build_search_queries(seqs, is_linear, fast)
    # the bound keyword args (true_lens, fast) are not expressible in the Search
    # Callable signature, so cast the partial to satisfy run_sources' type.
    source_search = cast(
        "_concurrency.Search[pd.DataFrame]",
        partial(_collect_source_hits, true_lens=true_lens, fast=fast),
    )
    results = _concurrency.run_sources(
        source_search,
        queries,
        is_linear,
        sources,
        cores,
    )
    results = [result for result in results if not result.empty]
    if not results:
        return pd.DataFrame()
    return pd.concat(results, ignore_index=True)


# Cores only affects search parallelism, never the resulting hits, so it is kept out
# of the cache key below. The value in effect for a cache miss is read from here.
_active_cores = 1


@lru_cache(maxsize=5)
def _collect_hits_cached(
    query_sequence: str,
    is_linear: bool,
    yaml_file_str: str,
    yaml_modified_ns: int,
    fast: bool,
) -> pd.DataFrame:
    """Cache an immutable snapshot of candidate hits for one identical sequence."""
    # yaml_modified_ns is part of the cache key so edits to the YAML invalidate it.
    del yaml_modified_ns
    return _collect_hits_batch(
        {"query": query_sequence},
        is_linear,
        Path(yaml_file_str),
        _active_cores,
        fast,
    )


def _collect_hits(
    query_sequence: str,
    is_linear: bool,
    yaml_file: Path,
    cores: int,
    fast: bool = False,
) -> pd.DataFrame:
    """Collect an independent copy of all candidate hits for one sequence."""
    global _active_cores
    yaml_file = yaml_file.resolve()
    _active_cores = cores
    cached = _collect_hits_cached(
        query_sequence,
        is_linear,
        str(yaml_file),
        yaml_file.stat().st_mtime_ns,
        fast,
    )
    return cached.copy(deep=True)


def _is_fragment(feature: pd.Series) -> bool:
    """Determine if a feature is a fragment based on type and match quality."""
    if "type" not in feature.index:
        return False
    if feature["type"] != "CDS":
        return bool(feature["percmatch"] < 95)
    is_complete_cds = feature["pi_permatch"] == 100 or (
        feature["length"] % 3 == 0 and feature["percmatch"] > 95
    )
    return not is_complete_cds


def _empty_annotations() -> pd.DataFrame:
    return pd.DataFrame(columns=ANNOTATION_COLUMNS)


def _orient_query_sequence(feature: pd.Series) -> str:
    query_sequence = str(feature["qseq"])
    if feature["sframe"] == -1:
        return str(Seq(query_sequence).reverse_complement())
    return query_sequence


def _finalize_annotations(
    hits: pd.DataFrame,
    is_linear: bool,
    *,
    apply_nested_policy: bool = True,
) -> pd.DataFrame:
    """Score, filter, and finalize one sequence's candidate hits.

    Operates on a single plasmid (one ``qlen``, one circular wrap), so a batch run
    calls it once per sequence on that sequence's slice of the shared search results.
    """
    if hits.empty:
        return _empty_annotations()

    hits = hits.copy()
    # Missing metadata must not become a NaN ``kind``: NaN != NaN, so overlap
    # resolution otherwise retains every overlapping HSP from that record.
    if "type" in hits.columns:
        hits["type"] = hits["type"].fillna("misc_feature")
    else:
        hits["type"] = "misc_feature"
    hits["kind"] = hits["type"]
    hits = filter_and_clean_hits(hits, is_linear)
    if hits.empty:
        return _empty_annotations()

    hits["fragment"] = hits.apply(_is_fragment, axis=1)
    hits["qend"] += 1
    if apply_nested_policy:
        hits = _nested.suppress_curated_fragment_artifacts(hits)
        hits = _nested.suppress_uninformative_composite_fragments(hits)
        hits = _nested.suppress_nested_fragments(hits)
    hits["qseq"] = hits.apply(_orient_query_sequence, axis=1)
    hits["name"] = hits["name"].fillna(hits["sseqid"])
    hits["blurb"] = hits["blurb"].fillna("")
    hits["db_xref"] = hits.get("db_xref", None)
    # Return the canonical schema only: this drops the internal qseqid batch-routing
    # id the adapters carry and pins column order, so the hit and no-hit paths match.
    return hits[ANNOTATION_COLUMNS]


def annotate(
    seq: str | Seq,
    yaml_file: Path | None = None,
    linear: bool = False,
    *,
    cores: int = 1,
    fast: bool = False,
    apply_nested_policy: bool = True,
) -> pd.DataFrame:
    """Annotate a DNA sequence and return results as a DataFrame.

    Circular sequences are fully doubled so origin-spanning features are never
    missed. ``fast`` restricts the search to the cheapest sources (see
    :data:`FAST_SOURCES`) for a quicker, lower-coverage annotation.
    ``apply_nested_policy=False`` preserves raw contained fragment calls.
    """
    yaml_file = (
        Path(yaml_file) if yaml_file is not None else _package_data.get_yaml_path()
    )
    sequence = Seq(seq)

    logger.info("Collecting candidate annotations")
    hits = _collect_hits(str(sequence), linear, yaml_file, cores, fast)
    annotations = _finalize_annotations(
        hits,
        linear,
        apply_nested_policy=apply_nested_policy,
    )
    logger.info("Annotation complete: %d features identified", len(annotations))
    return annotations


def annotate_batch(
    seqs: Mapping[str, str | Seq],
    yaml_file: Path | None = None,
    linear: bool = False,
    *,
    cores: int = 1,
    fast: bool = False,
    apply_nested_policy: bool = True,
) -> dict[str, pd.DataFrame]:
    """Annotate many sequences together, returning one DataFrame per input key.

    Every sequence is searched in a single invocation per source, so the dominant
    tool startup and database-load cost is paid once for the whole batch. The result
    is identical to annotating each sequence on its own: each tool computes per-query
    statistics independently, so pooling queries never changes an individual query's
    hits. Keys in the returned dict match ``seqs``; order is preserved.

    ``apply_nested_policy=False`` preserves raw contained fragment calls for curation
    audits.
    """
    yaml_file = (
        Path(yaml_file) if yaml_file is not None else _package_data.get_yaml_path()
    )
    # Map caller keys to collision- and whitespace-free internal ids: these become the
    # FASTA record ids the tools echo back as qseqid, so they must be tool-safe.
    items = list(seqs.items())
    internal = {f"q{index}": str(Seq(seq)) for index, (_, seq) in enumerate(items)}
    internal_ids = list(internal)

    logger.info("Collecting candidate annotations for %d sequences", len(items))
    hits = _collect_hits_batch(internal, linear, yaml_file.resolve(), cores, fast)

    results: dict[str, pd.DataFrame] = {}
    for (key, _), query_id in zip(items, internal_ids, strict=True):
        group = (
            hits
            if hits.empty
            else hits.loc[hits["qseqid"] == query_id].reset_index(drop=True)
        )
        results[key] = _finalize_annotations(
            group,
            linear,
            apply_nested_policy=apply_nested_policy,
        )
    logger.info("Batch annotation complete for %d sequences", len(items))
    return results
