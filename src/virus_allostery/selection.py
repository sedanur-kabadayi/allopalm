"""Hit selection as a pure function.

``select_hits(hits, criteria) -> SelectionResult``

No IO, no prompting, no state.  Everything that used to be a judgement call in
the interactive step is an explicit criterion, and every rejected hit carries
the specific criterion that rejected it.

Criteria are applied in a fixed order and a hit is attributed to the *first*
criterion it fails, so the rejection counts add up to the number of rejected
hits and a threshold that is wrong for a family shows up as one large bucket.
"""

from __future__ import annotations

from collections import Counter, OrderedDict, defaultdict
from dataclasses import dataclass, field
from typing import Callable, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

from .search_engine import Hit

#: The order criteria are applied in.  Also the order of the stdout summary.
CRITERION_ORDER: List[str] = [
    "max_evalue",
    "min_identity_pct",
    "min_query_coverage_pct",
    "length_range",
    "exclude_taxids",
    "require_annotation_any",
    "exclude_annotation_any",
    "not_best_for_query",
    "duplicate",
    "max_per_taxid",
]


@dataclass(frozen=True)
class SelectionCriteria:
    min_identity_pct: float = 0.0
    min_query_coverage_pct: float = 0.0
    max_evalue: Optional[float] = None
    length_range: Optional[Tuple[float, float]] = None
    require_annotation_any: Sequence[str] = ()
    exclude_annotation_any: Sequence[str] = ()
    exclude_taxids: Sequence[str] = ()
    dedupe_by: str = "taxid"
    identity_threshold: float = 0.98
    keep: str = "longest"
    max_per_taxid: int = 1
    min_selected: int = 1
    max_selected: Optional[int] = None
    warn_rejection_fraction: float = 0.5
    #: when annotations are too inconsistent to filter on, drop the keyword
    #: criteria and say so rather than returning nothing
    annotation_fallback: bool = True
    #: measure ``length_range`` on the aligned region rather than the whole
    #: record. Needed when the targets are polyproteins: a 932-aa polymerase
    #: inside a 7096-aa record fails a [800, 1100] bound on the record, and
    #: passes it on the region.
    extract_aligned_region: bool = False
    #: residues kept either side of the aligned span when extracting
    region_margin: int = 0

    @classmethod
    def from_config(cls, config, *, prefix: str = "hit_selection") -> "SelectionCriteria":
        get = config.get
        length_range = get(f"{prefix}.length_range", None)
        return cls(
            min_identity_pct=float(get(f"{prefix}.min_identity_pct", 0) or 0),
            min_query_coverage_pct=float(get(f"{prefix}.min_query_coverage_pct", 0) or 0),
            max_evalue=(float(get(f"{prefix}.max_evalue"))
                        if get(f"{prefix}.max_evalue", None) is not None else None),
            length_range=(tuple(length_range) if length_range else None),
            require_annotation_any=tuple(get(f"{prefix}.require_annotation_any", []) or []),
            exclude_annotation_any=tuple(get(f"{prefix}.exclude_annotation_any", []) or []),
            exclude_taxids=tuple(str(t) for t in (get(f"{prefix}.exclude_taxids", []) or [])),
            dedupe_by=str(get(f"{prefix}.dedupe.by", "taxid")),
            identity_threshold=float(get(f"{prefix}.dedupe.identity_threshold", 0.98)),
            keep=str(get(f"{prefix}.dedupe.keep", "longest")),
            max_per_taxid=int(get(f"{prefix}.max_per_taxid", 1) or 0),
            min_selected=int(get(f"{prefix}.min_selected", 1) or 0),
            max_selected=(int(get(f"{prefix}.max_selected"))
                          if get(f"{prefix}.max_selected", None) is not None else None),
            warn_rejection_fraction=float(get(f"{prefix}.warn_rejection_fraction", 0.5)),
            annotation_fallback=bool(get(f"{prefix}.annotation_fallback", True)),
            extract_aligned_region=bool(get(f"{prefix}.extract_aligned_region", False)),
            region_margin=int(get(f"{prefix}.region_margin", 0) or 0),
        )

    def as_parameters(self) -> Dict:
        return {
            "min_identity_pct": self.min_identity_pct,
            "min_query_coverage_pct": self.min_query_coverage_pct,
            "max_evalue": self.max_evalue,
            "length_range": list(self.length_range) if self.length_range else None,
            "require_annotation_any": list(self.require_annotation_any),
            "exclude_annotation_any": list(self.exclude_annotation_any),
            "exclude_taxids": list(self.exclude_taxids),
            "dedupe": {"by": self.dedupe_by, "identity_threshold": self.identity_threshold,
                       "keep": self.keep},
            "max_per_taxid": self.max_per_taxid,
            "extract_aligned_region": self.extract_aligned_region,
            "region_margin": self.region_margin,
        }


@dataclass
class Rejection:
    query: str
    target: str
    criterion: str
    detail: str
    organism: str = ""

    def to_row(self) -> Dict:
        return {
            "query": self.query,
            "target": self.target,
            "organism": self.organism,
            "criterion": self.criterion,
            "detail": self.detail,
        }


@dataclass
class SelectionResult:
    selected: List[Hit] = field(default_factory=list)
    rejections: List[Rejection] = field(default_factory=list)
    counts: Counter = field(default_factory=Counter)
    warnings: List[str] = field(default_factory=list)
    notes: List[str] = field(default_factory=list)
    n_input: int = 0

    @property
    def n_selected(self) -> int:
        return len(self.selected)

    def summary_lines(self) -> List[str]:
        lines = [
            f"hits in       : {self.n_input}",
            f"hits selected : {self.n_selected}",
            f"hits rejected : {len(self.rejections)}",
        ]
        if self.counts:
            lines.append("rejections by criterion:")
            for criterion in CRITERION_ORDER:
                if self.counts.get(criterion):
                    lines.append(f"  {criterion:<26} {self.counts[criterion]}")
            for criterion, count in sorted(self.counts.items()):
                if criterion not in CRITERION_ORDER:
                    lines.append(f"  {criterion:<26} {count}")
        for note in self.notes:
            lines.append(f"note: {note}")
        for warning in self.warnings:
            lines.append(f"WARNING: {warning}")
        return lines


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------


def _matches_any(text: str, keywords: Iterable[str]) -> Optional[str]:
    """Case-insensitive substring match; returns the keyword that matched."""
    lowered = (text or "").lower()
    for keyword in keywords:
        if str(keyword).lower() in lowered:
            return str(keyword)
    return None


def _group_key(hit: Hit, by: str) -> Optional[str]:
    if by == "taxid":
        return hit.taxid or (hit.organism or None)
    return None


def length_function(criteria: "SelectionCriteria") -> Callable[[Hit], int]:
    """How long a hit counts as being.

    The whole record by default. With ``extract_aligned_region`` it is the
    aligned region, so a polymerase inside a polyprotein is measured as a
    polymerase and "longest" prefers the longer *region*, not the longer record
    (pp1ab over pp1a would otherwise win for being a bigger polyprotein).
    """
    if criteria.extract_aligned_region:
        margin = criteria.region_margin
        return lambda hit: hit.region_length(margin)
    return lambda hit: hit.tlen


def _keep_sort_key(hit: Hit, keep: str, length_of: Optional[Callable[[Hit], int]] = None):
    """Sort key where the *smallest* wins, with a deterministic final tiebreak."""
    length = (length_of or (lambda h: h.tlen))(hit)
    if keep == "longest":
        return (-length, hit.evalue, -hit.bits, hit.target)
    if keep == "best_evalue":
        return (hit.evalue, -hit.bits, -length, hit.target)
    if keep == "first_refseq":
        return (0 if hit.is_refseq else 1, hit.evalue, -hit.bits, -length, hit.target)
    return (hit.evalue, -hit.bits, hit.target)


def _pick_typical_length(hits: Sequence[Hit],
                         length_of: Optional[Callable[[Hit], int]] = None) -> Hit:
    """The record whose length is closest to the median of its group.

    For records that were never aligned to anything -- a candidate pool read
    straight out of the database -- length is the only evidence of whether a
    record is the protein its annotation claims. ``longest`` is the wrong rule
    there, because a mis-annotated record of a *different, longer* protein wins
    outright. That is not hypothetical: the 2026-12 influenza run paired both
    *Isavirus salaris* cores with ``CAD55812.1``, a 722 aa record deposited as
    "RNA-directed RNA polymerase subunit P3" that is 98-100% identical to the
    whole ISAV PB2 cluster, while every genuine ISAV PA in the pool is 566-578
    aa. Longest-wins selected precisely the contaminant, and both complexes
    folded at ipTM 0.25 as PB1+PB2+PB2.

    A median is robust to that: one outlier among forty cannot move it, so the
    record chosen is a typical member of its own pool. It also keeps what made
    ``longest`` attractive, since truncated "partial" entries sit *below* the
    median and so do not win either.
    """
    get_len = length_of or (lambda h: h.tlen)
    lengths = sorted(get_len(h) for h in hits)
    n = len(lengths)
    median = (lengths[n // 2] if n % 2
              else (lengths[n // 2 - 1] + lengths[n // 2]) / 2.0)
    return sorted(hits, key=lambda h: (abs(get_len(h) - median),
                                       0 if h.is_refseq else 1,
                                       h.target))[0]


def pick_representative(hits: Sequence[Hit], keep: str,
                        length_of: Optional[Callable[[Hit], int]] = None) -> Hit:
    """The representative of a group of equivalent hits.

    RefSeq is preferred as a tiebreak even when ``keep`` is not
    ``first_refseq``: between two otherwise equal records the curated one is
    the better representative.
    """
    if keep == "typical_length":
        return _pick_typical_length(hits, length_of)
    ordered = sorted(hits, key=lambda h: _keep_sort_key(h, keep, length_of))
    best_key = _keep_sort_key(ordered[0], keep, length_of)
    tied = [h for h in ordered
            if _keep_sort_key(h, keep, length_of)[:-1] == best_key[:-1]]
    if len(tied) > 1:
        refseq = [h for h in tied if h.is_refseq]
        if refseq:
            return sorted(refseq, key=lambda h: h.target)[0]
    return ordered[0]


# --------------------------------------------------------------------------
# the selector
# --------------------------------------------------------------------------


def select_hits(
    hits: Sequence[Hit],
    criteria: SelectionCriteria,
    *,
    cluster_fn: Optional[Callable[[Sequence[Hit], float], Mapping[str, str]]] = None,
) -> SelectionResult:
    """Apply ``criteria`` to ``hits``.  Deterministic and side-effect free.

    ``cluster_fn`` is injected for ``dedupe.by == 'identity'``: it receives the
    surviving hits and the identity threshold and returns ``{target: cluster_id}``.
    Keeping it a parameter is what lets this function stay pure and testable
    while the real implementation shells out to ``mmseqs easy-cluster``.
    """
    result = SelectionResult(n_input=len(hits))
    length_of = length_function(criteria)

    def reject(hit: Hit, criterion: str, detail: str) -> None:
        result.rejections.append(
            Rejection(query=hit.query, target=hit.target, criterion=criterion,
                      detail=detail, organism=hit.organism or "")
        )
        result.counts[criterion] += 1

    require = list(criteria.require_annotation_any)
    exclude = list(criteria.exclude_annotation_any)

    # Annotation keywords are a trap across families.  If requiring them would
    # reject everything, fall back to the search statistics and say so.
    if require:
        would_survive = [
            h for h in hits
            if _matches_any(f"{h.annotation} {h.theader}", require) is not None
        ]
        if not would_survive:
            if criteria.annotation_fallback:
                result.notes.append(
                    f"require_annotation_any {require} matched none of the "
                    f"{len(hits)} hits; selecting on search statistics alone. "
                    "The annotation vocabulary for this family is probably "
                    "different (nsp12 / NS5 / 3D polymerase / PB1)."
                )
                require = []
            else:
                result.notes.append(
                    f"require_annotation_any {require} matched none of the "
                    f"{len(hits)} hits and annotation_fallback is off."
                )

    # -- per-hit criteria --------------------------------------------------
    survivors: List[Hit] = []
    for hit in hits:
        if criteria.max_evalue is not None and hit.evalue > criteria.max_evalue:
            reject(hit, "max_evalue", f"evalue {hit.evalue:g} > {criteria.max_evalue:g}")
            continue
        if hit.pident < criteria.min_identity_pct:
            reject(hit, "min_identity_pct",
                   f"identity {hit.pident:g}% < {criteria.min_identity_pct:g}%")
            continue
        coverage = hit.query_coverage_pct
        if coverage < criteria.min_query_coverage_pct:
            reject(hit, "min_query_coverage_pct",
                   f"query coverage {coverage:g}% < {criteria.min_query_coverage_pct:g}%")
            continue
        if criteria.length_range:
            lo, hi = criteria.length_range
            measured = length_of(hit)
            if not (lo <= measured <= hi):
                what = ("aligned region" if criteria.extract_aligned_region
                        else "target length")
                extra = (f" (of a {hit.tlen} aa record)"
                         if criteria.extract_aligned_region and hit.tlen != measured
                         else "")
                reject(hit, "length_range",
                       f"{what} {measured}{extra} outside [{lo:g}, {hi:g}]")
                continue
        if criteria.exclude_taxids and (hit.taxid or "") in set(criteria.exclude_taxids):
            reject(hit, "exclude_taxids", f"taxid {hit.taxid} is excluded")
            continue
        text = f"{hit.annotation} {hit.theader}"
        if require and _matches_any(text, require) is None:
            reject(hit, "require_annotation_any",
                   f"annotation matches none of {list(require)}")
            continue
        if exclude:
            matched = _matches_any(text, exclude)
            if matched is not None:
                reject(hit, "exclude_annotation_any",
                       f"annotation contains {matched!r}")
                continue
        survivors.append(hit)

    # -- one hit per query -------------------------------------------------
    by_query: "OrderedDict[str, List[Hit]]" = OrderedDict()
    for hit in survivors:
        by_query.setdefault(hit.query, []).append(hit)

    per_query: List[Hit] = []
    for query, group in by_query.items():
        best = pick_representative(group, criteria.keep, length_function(criteria))
        per_query.append(best)
        for hit in group:
            if hit is not best:
                reject(hit, "not_best_for_query",
                       f"{best.target} is the {criteria.keep} representative for {query}")

    # -- deduplicate equivalent organisms ----------------------------------
    deduped = _dedupe(per_query, criteria, result, cluster_fn, reject)

    # -- cap per taxid -----------------------------------------------------
    selected = _cap_per_taxid(deduped, criteria, reject)

    _warn_if_collapsed(result, criteria, len(per_query), len(deduped), len(selected))

    selected.sort(key=lambda h: (h.query, h.target))
    result.selected = selected

    _add_warnings(result, criteria)
    return result


def _dedupe(hits: List[Hit], criteria: SelectionCriteria, result: SelectionResult,
            cluster_fn, reject) -> List[Hit]:
    if criteria.dedupe_by == "identity":
        if cluster_fn is None:
            result.notes.append(
                "dedupe.by is 'identity' but no clusterer was supplied; "
                "no identity-based deduplication was performed"
            )
            return list(hits)
        assignment = cluster_fn(hits, criteria.identity_threshold)
        groups: Dict[str, List[Hit]] = defaultdict(list)
        ungrouped: List[Hit] = []
        for hit in hits:
            cluster = assignment.get(hit.target)
            if cluster is None:
                ungrouped.append(hit)
            else:
                groups[cluster].append(hit)
        kept = list(ungrouped)
        for cluster, group in groups.items():
            representative = pick_representative(group, criteria.keep, length_function(criteria))
            kept.append(representative)
            for hit in group:
                if hit is not representative:
                    reject(hit, "duplicate",
                           f"clustered with {representative.target} at "
                           f"{criteria.identity_threshold:g} identity")
        return kept

    # dedupe by taxid, falling back to the organism string where taxids are absent
    missing_taxid = sum(1 for h in hits if not h.taxid)
    if hits and missing_taxid == len(hits):
        result.notes.append(
            "no taxids in the search output; deduplicating on the organism "
            "string instead. Build the database with taxonomy, or set "
            "dedupe.by: identity, if that is not reliable for this family."
        )
    elif missing_taxid:
        result.notes.append(
            f"{missing_taxid} of {len(hits)} hits have no taxid; those fall back "
            "to the organism string"
        )

    groups: "OrderedDict[str, List[Hit]]" = OrderedDict()
    kept: List[Hit] = []
    for hit in hits:
        key = _group_key(hit, "taxid")
        if key is None:
            kept.append(hit)
        else:
            groups.setdefault(key, []).append(hit)

    for key, group in groups.items():
        if len(group) == 1:
            kept.append(group[0])
            continue
        representative = pick_representative(group, criteria.keep, length_function(criteria))
        kept.append(representative)
        for hit in group:
            if hit is not representative:
                reject(hit, "duplicate",
                       f"same taxid/organism ({key}) as {representative.target}, "
                       f"kept by '{criteria.keep}'")
    return kept


#: a collapse this severe is reported, because it decides how much of the
#: family reaches the rest of the pipeline
COLLAPSE_SHARE = 0.5


def _warn_if_collapsed(result, criteria: SelectionCriteria, n_queries: int,
                       n_deduped: int, n_selected: int) -> None:
    """Warn when grouping, not quality, is what shrank the set.

    Every other filter here rejects a hit on its merits and is already
    reported. Deduplication and the per-taxid cap instead discard hits that
    passed, because something else was judged equivalent -- so a family whose
    records share an organism string loses most of its diversity with no
    warning. Influenza lost 84 of 98 polymerases this way and reached step 007
    with six complexes.
    """
    if n_queries < 2:
        return
    dropped = n_queries - n_selected
    if dropped < COLLAPSE_SHARE * n_queries:
        return
    as_duplicate = n_queries - n_deduped
    over_cap = n_deduped - n_selected
    key = "organism" if any("no taxids" in n for n in result.notes) else criteria.dedupe_by
    # Name the filter that actually did it: raising max_per_taxid does nothing
    # when deduplication already collapsed the group, which is the usual case.
    if as_duplicate >= over_cap:
        remedy = (f"they were clustered as duplicates on '{key}'. Set "
                  f"hit_selection.dedupe.by to 'identity' to separate strains by "
                  f"sequence instead of by name")
    else:
        remedy = (f"they were cut by max_per_taxid={criteria.max_per_taxid}. Raise "
                  f"hit_selection.max_per_taxid to keep more per '{key}'")
    result.warnings.append(
        f"grouping kept {n_selected} of {n_queries} polymerases "
        f"({as_duplicate} as duplicates, {over_cap} over the per-taxid cap). "
        f"They passed every quality filter, so this is how much of the family "
        f"reaches the rest of the run: {remedy}."
    )


def _cap_per_taxid(hits: List[Hit], criteria: SelectionCriteria, reject) -> List[Hit]:
    if not criteria.max_per_taxid or criteria.max_per_taxid <= 0:
        return list(hits)
    groups: "OrderedDict[str, List[Hit]]" = OrderedDict()
    kept: List[Hit] = []
    for hit in hits:
        key = _group_key(hit, "taxid")
        if key is None:
            kept.append(hit)
        else:
            groups.setdefault(key, []).append(hit)
    for key, group in groups.items():
        ordered = sorted(group, key=lambda h: _keep_sort_key(h, criteria.keep, length_function(criteria)))
        kept.extend(ordered[: criteria.max_per_taxid])
        for hit in ordered[criteria.max_per_taxid:]:
            reject(hit, "max_per_taxid",
                   f"more than {criteria.max_per_taxid} hit(s) for taxid/organism {key}")
    return kept


def _add_warnings(result: SelectionResult, criteria: SelectionCriteria) -> None:
    if not result.n_input:
        return
    fraction = criteria.warn_rejection_fraction
    if fraction and fraction > 0:
        for criterion, count in result.counts.items():
            if criterion in {"not_best_for_query", "duplicate", "max_per_taxid"}:
                continue
            share = count / result.n_input
            if share > fraction:
                result.warnings.append(
                    f"{criterion} rejected {count} of {result.n_input} hits "
                    f"({share:.0%}). That usually means the threshold is wrong "
                    f"for this family rather than that the data is bad."
                )
