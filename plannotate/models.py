"""Public domain models for annotated DNA constructs."""

import logging
import re
from copy import deepcopy
from dataclasses import KW_ONLY, dataclass, field, fields
from datetime import date
from io import StringIO
from pathlib import Path
from typing import TYPE_CHECKING, Any, cast

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
from rich import get_console

from . import __version__ as plannotate_version
from . import _curation, _package_data, validation
from ._schema import (
    ANNOTATION_COLUMNS,
    CSV_COLUMN_NAMES,
    CSV_COLUMNS,
)

if TYPE_CHECKING:
    from ._rotate import RotationResult

logger = logging.getLogger(__name__)

# Annotation columns whose Feature field name differs from the column name. Every
# other column in ANNOTATION_COLUMNS maps to an identically-named field.
_COLUMN_TO_FIELD = {
    "db": "database",
    "name": "feature_name",
    "blurb": "description",
    "type": "feature_type",
    "abs percmatch": "abs_percmatch",
}
# Fields with dataclass defaults; absent columns fall back to those defaults. This is
# what lets a CSV written by an older release still round-trip through Feature.
_OPTIONAL_FIELDS = {"qstart_dup", "qend_dup", "btop", "structure"}
# Biopython's placeholders for a SeqRecord created without a name or an id.
UNKNOWN_RECORD_NAME = "<unknown name>"
UNKNOWN_RECORD_ID = "<unknown id>"


def _field(column: str) -> str:
    """Return the Feature field name for an annotation column."""
    return _COLUMN_TO_FIELD.get(column, column)


def _locus_name(name: str | None) -> str:
    """Return a name usable on a GenBank LOCUS line.

    The LOCUS line is whitespace-delimited, so Biopython rejects any name
    containing spaces. Names often come from a file name (the web app uses the
    uploaded file's stem), which may legitimately contain spaces.

    NOTE: Biopython's own placeholder contains a space but is special-cased by the
    writer into a bare ``.`` locus, so it must be passed through untouched.
    """
    if name == UNKNOWN_RECORD_NAME:
        return name
    collapsed = "_".join((name or "").split())
    return collapsed or "construct"


def record_locus_name(record: SeqRecord, is_genbank: bool) -> str | None:
    """Return the name a parsed record gives its construct, or None if it has none.

    GenBank names itself from its LOCUS line (``record.name``); ``record.id`` there is
    the accession, a different field that reads wrong on a LOCUS line. FASTA has only
    ``record.id``, the first whitespace-delimited token of its header.

    Every caller that names a construct after a submitted record goes through this, so
    the CLI's single-record and batch paths and the web app cannot drift apart. None
    means the record supplied no name, leaving the fallback to the caller.
    """
    name = record.name if is_genbank else record.id
    if name in (UNKNOWN_RECORD_NAME, UNKNOWN_RECORD_ID):
        return None
    return name or None


# Databases whose hit ids are accessions of a public resource, mapped to the INSDC
# db_xref prefix and the shape of a valid accession. The pattern keeps a custom
# database that reuses one of these names, but not its ids, from claiming them.
_DB_XREFS = {
    "swissprot": (
        "UniProtKB/Swiss-Prot",
        re.compile(
            r"[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2}"
        ),
    ),
    "Rfam": ("RFAM", re.compile(r"RF[0-9]{5}")),
}


@dataclass
class Feature:
    """A single database annotation on a DNA construct."""

    sseqid: str
    feature_name: str
    description: str
    feature_type: str
    database: str
    qstart: int
    qend: int
    qlen: int
    sstart: int
    send: int
    sframe: int
    qseq: str
    length: int
    slen: int
    pident: float
    percmatch: float
    abs_percmatch: float
    pi_permatch: float
    evalue: float
    score: float
    priority: int
    kind: str | int
    fragment: bool
    wiggle: int
    wstart: int
    wend: int
    qstart_dup: int | None = None
    qend_dup: int | None = None
    btop: str = ""
    structure: str = ""

    def __post_init__(self) -> None:
        if self.qstart_dup is None:
            self.qstart_dup = self.qstart
        if self.qend_dup is None:
            self.qend_dup = self.qend
        # a fully identical btop is a bare match run ("300"), so a DataFrame column of
        # such hits can arrive numeric; a source without tracebacks can arrive NaN.
        # GenBank wraps a long qualifier at a fixed width and readers rejoin the lines
        # with a space, so a btop read back from a written record carries whitespace the
        # search tool never emitted; the traceback alphabet has none, so stripping it
        # recovers the original exactly.
        self.btop = "" if pd.isna(self.btop) else "".join(str(self.btop).split())
        # WUSS notation contains no whitespace either, so a wrapped /structure read back
        # from a GenBank file recovers the same way a wrapped /btop does
        self.structure = (
            "" if pd.isna(self.structure) else "".join(str(self.structure).split())
        )

    @property
    def is_forward_strand(self) -> bool:
        return self.sframe >= 0

    @property
    def is_reverse_strand(self) -> bool:
        return self.sframe < 0

    @property
    def feature_location(self) -> FeatureLocation:
        """Return a simple or origin-spanning Biopython location."""
        if self.qend > self.qstart:
            return FeatureLocation(self.qstart, self.qend, self.sframe)
        if self.qend == self.qstart:
            return FeatureLocation(self.qstart, self.qstart, self.sframe)

        first = FeatureLocation(self.qstart, self.qlen, self.sframe)
        second = FeatureLocation(0, self.qend, self.sframe)
        return first + second if self.is_forward_strand else second + first

    @property
    def selection_marker(self) -> "_curation.SelectionMarker | None":
        """Return how this feature is selected for, if it is a known marker gene."""
        return _curation.selection_marker(self.database, str(self.sseqid))

    @property
    def copy_number(self) -> "_curation.OriginCopyNumber | None":
        """Return the copy number this feature confers, if it is a known origin."""
        return _curation.origin_copy_number(self.database, str(self.sseqid))

    @property
    def db_xref(self) -> str | None:
        """Return the INSDC cross-reference of the database entry this hit matched."""
        if self.database not in _DB_XREFS:
            return None
        prefix, accession = _DB_XREFS[self.database]
        sseqid = str(self.sseqid).strip()
        if not accession.fullmatch(sseqid):
            return None
        return f"{prefix}:{sseqid}"

    @property
    def seqfeature(self) -> SeqFeature:
        """Return the GenBank representation of this annotation."""
        feature_type = self.feature_type.replace("origin of replication", "rep_origin")
        label = (
            f"{self.feature_name} (fragment)" if self.fragment else self.feature_name
        )
        # /note carries the free-text blurb that GenBank viewers (SnapGene, Benchling)
        # surface; /annotator records pLannotate as the provenance marker, kept separate
        # so the note stays purely the human-readable description.
        qualifiers: dict[str, Any] = {}
        if blurb := self.description.strip():
            qualifiers["note"] = blurb
        qualifiers.update(
            {
                "label": label,
                "annotator": "pLannotate",
                "database": self.database,
                "identity": round(self.pident, 1),
                "match_length": round(self.percmatch, 1),
                "fragment": self.fragment,
                "other": feature_type,
            }
        )
        if db_xref := self.db_xref:
            qualifiers["db_xref"] = db_xref
        # The subject range says which part of the database entry was matched. Search
        # adapters normalize it to nucleotide-equivalent coordinates, including for
        # translated DIAMOND hits, so partial-hit geometry is comparable by source.
        qualifiers["subject_start"] = self.sstart
        qualifiers["subject_end"] = self.send
        if self.btop:
            # NOTE: btop is the tool's traceback for the alignment as it was reported,
            # so it reads along the subject strand -- for a reverse-strand hit that is
            # the reverse complement of the qseq stored on this feature.
            qualifiers["btop"] = self.btop
        if self.structure:
            # NOTE: a covariance model matches on shape rather than sequence, so this
            # WUSS string, not /btop, is what an Rfam hit was actually scored on. It is
            # indexed by alignment column, NOT by model position: cmscan's consensus
            # structure includes the insertion columns, so it is generally longer than
            # subject_end - subject_start + 1 and must not be indexed by model position.
            qualifiers["structure"] = self.structure
        qualifiers.update(self._curated_qualifiers())
        return SeqFeature(
            self.feature_location,
            type=feature_type,
            qualifiers=qualifiers,
        )

    def _curated_qualifiers(self) -> dict[str, Any]:
        """Build the qualifiers contributed by the curated lookup tables.

        The two tables are disjoint -- a feature is a marker or an origin, never both
        -- so /domain, /host_range, and /reference are shared rather than prefixed:
        on a marker they describe where the marker selects, on an origin where it
        replicates. Every field is omitted when empty, so an entry only ever states
        what is actually curated for it.
        """
        qualifiers: dict[str, Any] = {}
        curated: _curation.SelectionMarker | _curation.OriginCopyNumber | None = None

        if marker := self.selection_marker:
            curated = marker
            qualifiers["selection_marker"] = marker.marker_class
            if marker.selection_agent:
                qualifiers["selection_agent"] = marker.selection_agent
        if origin := self.copy_number:
            curated = origin
            # copy_number is absent for origins with no published figure, leaving the
            # class as the only claim; the reference makes the figure checkable
            if origin.copy_number:
                qualifiers["copy_number"] = origin.copy_number
            if origin.copy_class:
                qualifiers["copy_number_class"] = origin.copy_class
            if origin.note:
                qualifiers["copy_number_note"] = origin.note

        if curated is not None:
            for field_name in ("domain", "host_range", "reference"):
                if value := getattr(curated, field_name):
                    qualifiers[field_name] = value
        return qualifiers

    def to_dict(self) -> dict[str, Any]:
        return {column: getattr(self, _field(column)) for column in ANNOTATION_COLUMNS}

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "Feature":
        values: dict[str, Any] = {}
        for column in ANNOTATION_COLUMNS:
            field = _field(column)
            values[field] = (
                data.get(column) if field in _OPTIONAL_FIELDS else data[column]
            )
        return cls(**values)

    def __str__(self) -> str:
        return f"{self.feature_name} ({self.feature_type}) at {self.qstart}-{self.qend}"

    def __repr__(self) -> str:
        return (
            f"Feature('{self.feature_name}', type='{self.feature_type}', "
            f"pos={self.qstart}-{self.qend}, db='{self.database}')"
        )


def df_to_features(dataframe: pd.DataFrame) -> list[Feature]:
    """Convert valid DataFrame rows into feature objects."""
    features = []
    for index, row in dataframe.iterrows():
        try:
            data = cast(dict[str, Any], row.to_dict())
            features.append(Feature.from_dict(data))
        except (KeyError, TypeError, ValueError) as exc:
            logger.warning("Skipping invalid feature row %s: %s", index, exc)
    return features


def features_to_df(features: list[Feature]) -> pd.DataFrame:
    """Convert feature objects into the canonical annotation DataFrame."""
    if not features:
        return pd.DataFrame(columns=ANNOTATION_COLUMNS)
    return pd.DataFrame(feature.to_dict() for feature in features)


@dataclass
class Construct:
    """A DNA sequence and its pLannotate features."""

    seq: str | Seq
    linear: bool = False
    _: KW_ONLY
    fast: bool = False
    db_options: str | Path = field(default_factory=_package_data.get_yaml_path)
    prior_annotations: SeqRecord | None = None
    name: str | None = None
    features: list[Feature] = field(default_factory=list)
    _skip_annotation: bool = False
    cores: int = 1
    rotate: bool = False
    rotation: "RotationResult | None" = None
    apply_nested_policy: bool = True

    def __post_init__(self) -> None:
        self.seq = Seq(self.seq)
        validation.validate_sequence(str(self.seq), max_length=None)
        if self.cores < 1:
            raise ValueError("cores must be at least 1")
        self.db_options = Path(self.db_options)
        self.name = self.name or self._prior_record_name() or "construct"

        if self.rotate and not self.linear:
            # Rotate the raw sequence before annotation so all downstream feature
            # coordinates come out correct without any coordinate transform.
            from ._rotate import rotate_to_origin

            self.rotation = rotate_to_origin(str(self.seq), self.db_options, self.cores)
            self.seq = Seq(self.rotation.rotated_seq)
            if self.prior_annotations is not None:
                logger.warning(
                    "Dropping prior_annotations: the sequence was rotated, so the "
                    "supplied feature coordinates no longer apply."
                )
                self.prior_annotations = None
        elif self.rotate and self.linear:
            logger.info("Rotation skipped: linear sequences are not rotated.")

        if (
            self.prior_annotations is not None
            and self.prior_annotations.seq != self.seq
        ):
            raise ValueError(
                "prior_annotations sequence does not match construct sequence"
            )
        if self._skip_annotation:
            return

        # Imported lazily so importing the domain models does not load search engines.
        from .annotate import annotate

        annotations = annotate(
            self.seq,
            yaml_file=self.db_options,
            linear=self.linear,
            cores=self.cores,
            fast=self.fast,
            apply_nested_policy=self.apply_nested_policy,
        )
        self.features = df_to_features(annotations)

    def _prior_record_name(self) -> str | None:
        if self.prior_annotations is None:
            return None
        name = self.prior_annotations.name
        return None if name == UNKNOWN_RECORD_NAME else name

    @classmethod
    def annotate_batch(
        cls,
        records: "list[tuple[str, str | Seq, SeqRecord | None]]",
        *,
        linear: bool = False,
        apply_nested_policy: bool = True,
        fast: bool = False,
        db_options: "str | Path | None" = None,
        cores: int = 1,
        rotate: bool = False,
    ) -> "list[Construct]":
        """Annotate many sequences in one batched search and return a Construct each.

        ``records`` is an ordered list of ``(name, sequence, prior_annotations)``.
        Every sequence is searched together (one tool invocation per source), so the
        dominant database-load cost is paid once for the whole batch rather than once
        per record. Each record's per-plasmid filtering and outputs are unchanged from
        annotating it alone.

        ``rotate`` is applied per record before the shared search (its origin search
        stays per-record); prior annotations on a rotated record are dropped, matching
        the single-construct path.
        """
        from . import annotate as annotate_module

        db_path = (
            Path(db_options)
            if db_options is not None
            else _package_data.get_yaml_path()
        )

        # (name, prepared_seq, prior_annotations, rotation) after optional rotation
        prepared: list[tuple[str, str, SeqRecord | None, RotationResult | None]] = []
        for name, seq, prior in records:
            seq_str = str(seq)
            rotation: RotationResult | None = None
            record_prior = prior
            if rotate and not linear:
                from ._rotate import rotate_to_origin

                rotation = rotate_to_origin(seq_str, db_path, cores)
                seq_str = rotation.rotated_seq
                if record_prior is not None:
                    logger.warning(
                        "Dropping prior_annotations for %r: the sequence was rotated.",
                        name,
                    )
                    record_prior = None
            prepared.append((name, seq_str, record_prior, rotation))

        # index keys keep the batch unique even when two records share a name
        annotations = annotate_module.annotate_batch(
            {str(index): item[1] for index, item in enumerate(prepared)},
            yaml_file=db_path,
            linear=linear,
            cores=cores,
            fast=fast,
            apply_nested_policy=apply_nested_policy,
        )

        constructs: list[Construct] = []
        for index, (name, seq_str, record_prior, rotation) in enumerate(prepared):
            construct = cls(
                seq=seq_str,
                linear=linear,
                apply_nested_policy=apply_nested_policy,
                fast=fast,
                db_options=db_path,
                prior_annotations=record_prior,
                name=name,
                _skip_annotation=True,
                cores=cores,
                rotate=False,
                rotation=rotation,
            )
            construct.features = df_to_features(annotations[str(index)])
            constructs.append(construct)
        return constructs

    def __len__(self) -> int:
        return len(self.seq)

    @property
    def annotations_df(self) -> pd.DataFrame:
        return features_to_df(self.features)

    def to_genbank(self, prior_annotations: SeqRecord | None = None) -> str:
        output = StringIO()
        SeqIO.write(self.to_seqrecord(prior_annotations), output, "genbank")
        return output.getvalue()

    def to_csv(self) -> pd.DataFrame:
        return self.annotations_df[CSV_COLUMNS].rename(columns=CSV_COLUMN_NAMES)

    def _create_plot(self, linear: bool | None = None) -> Any:
        try:
            from . import bokeh_plot
        except ImportError as exc:
            raise RuntimeError(
                "Plotting requires Bokeh; install pLannotate with the 'plot' extra."
            ) from exc
        return bokeh_plot.get_bokeh(
            self.annotations_df,
            linear=self.linear if linear is None else linear,
        )

    def plot(self, linear: bool | None = None) -> Any:
        """Create a Bokeh figure and display it when running in Jupyter."""
        figure = self._create_plot(linear)

        if get_console().is_jupyter:
            import bokeh.io
            from bokeh.resources import INLINE

            bokeh.io.output_notebook(INLINE)
            bokeh.io.show(figure)
        return figure

    def to_html(self, htmlfull: bool = False) -> str:
        try:
            from bokeh.embed import file_html
            from bokeh.resources import CDN, INLINE
        except ImportError as exc:
            raise RuntimeError(
                "HTML output requires Bokeh; install pLannotate with the 'plot' extra."
            ) from exc

        chart = self._create_plot()
        chart.sizing_mode = "fixed"
        return file_html(
            chart,
            resources=INLINE if htmlfull else CDN,
            title="pLannotate",
        )

    def to_seqrecord(self, prior_annotations: SeqRecord | None = None) -> SeqRecord:
        # an explicit base record overrides the construct's own prior annotations,
        # letting callers layer features onto a different header without mutating self.
        base_record = (
            prior_annotations
            if prior_annotations is not None
            else self.prior_annotations
        )
        record = (
            deepcopy(base_record)
            if base_record is not None
            else SeqRecord(
                seq=Seq(self.seq),
                id=_locus_name(self.name),
                name=_locus_name(self.name),
            )
        )
        # a caller-supplied base record carries its own name, which is equally
        # unusable on the LOCUS line if it contains whitespace
        record.name = _locus_name(record.name)
        record.seq = Seq(self.seq)
        annotation_note = f"Annotated with pLannotate v{plannotate_version}"
        existing_comment = record.annotations.get("comment")
        record.annotations.update(
            {
                "accession": record.annotations.get("accession", "."),
                "comment": (
                    f"{annotation_note}. {existing_comment}"
                    if existing_comment
                    else annotation_note
                ),
                "data_file_division": record.annotations.get(
                    "data_file_division", "SYN"
                ),
                "date": record.annotations.get(
                    "date", date.today().strftime("%d-%b-%Y").upper()
                ),
                "molecule_type": "DNA",
                "topology": "linear" if self.linear else "circular",
                "version": record.annotations.get("version", "."),
            }
        )
        record.features.extend(feature.seqfeature for feature in self.features)
        return record

    def get_fragments(self) -> list[Feature]:
        return [feature for feature in self.features if feature.fragment]

    def get_complete_features(self) -> list[Feature]:
        return [feature for feature in self.features if not feature.fragment]

    @property
    def annotation_count(self) -> int:
        return len(self.features)

    def summary(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "length": len(self),
            "topology": "linear" if self.linear else "circular",
            "annotation_count": self.annotation_count,
            "databases_used": sorted({f.database for f in self.features}),
            "feature_types": sorted({f.feature_type for f in self.features}),
            "fragment_count": len(self.get_fragments()),
            "complete_feature_count": len(self.get_complete_features()),
        }

    def __str__(self) -> str:
        summary = self.summary()
        return (
            f"Construct '{summary['name']}' ({summary['length']} bp, "
            f"{summary['topology']}, {summary['annotation_count']} annotations)"
        )

    def __repr__(self) -> str:
        attrs = "\n ".join(
            f"{item.name}: {getattr(self, item.name)!r}"
            for item in fields(self)
            if item.repr
        )
        return f"{type(self).__name__}(\n {attrs}\n)"
