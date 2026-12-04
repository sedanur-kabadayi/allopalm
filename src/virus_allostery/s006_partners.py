"""s006 - Partner subunit retrieval, one search per configured partner.

Replaces ``006. Retrieving nsp7 and nsp8 sequences by alignment``, which was
coronavirus-shaped in three ways: it knew the partners were called nsp7 and
nsp8, it knew there were exactly two of them, and it assumed both were cleaved
from the polyprotein the polymerase came from.

Here the partners come from ``complex.partners`` and the pairing rule from
``complex.layout``:

``same_polyprotein``
    partners are cleaved from the same translated record as the polymerase
    (*Coronaviridae*).  Each partner's query sequences are searched against the
    selected source records; the aligned span of the *target* is the partner's
    region, and pairing back to the core is by accession.

``segmented``
    partners sit on different accessions from the catalytic subunit
    (*Orthomyxoviridae*: PA and PB2 are separate segments from PB1).  Each
    partner is searched against the same database as the core, and candidates
    are paired back by organism, strain and taxid -- the *core's own*, from
    s002, never that of the record s005 matched it to.  The two are different
    viruses whenever the match merely cleared ``min_identity_pct``, and
    pairing on the latter silently assembles chimeras.

    The candidates are not the search hits alone.  A partner is searched with
    one query, the chain named by ``query_chain`` of ``reference.structure``,
    so everything the search can offer resembles that one virus; a cofactor
    from a distant genus is absent from the hit list however many copies the
    database holds.  :func:`partner_pool` supplies the rest, and ``pair_by``
    may end in ``species`` to accept a cofactor from another isolate of the
    same species.  Both are recorded per row in ``pairing``.

The old code took the aligned region as ``aligned[0][0][0]`` to
``aligned[0][-1][-1]``, which spans from the first aligned block to the last
*including the gaps between them*.  For a short subunit against a long
polyprotein that silently returns extra polyprotein.  Here the span is the
target start/end of a single local alignment, and anything outside the
partner's configured ``length_range`` is rejected with a reason rather than
carried forward.

Skipped entirely when ``complex.partners`` is empty.
"""

from __future__ import annotations

import re
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

from .errors import PipelineError, ValidationError
from .search_engine import HIT_COLUMNS, Hit, SearchSpec, hits_from_tsv, run_search
from .selection import pick_representative
from .stepbase import StepPlan, StepResult, main_for
from .steps import step_by_number
from .util import (FastaRecord, ensure_dir, get_logger, read_fasta, read_table,
                   write_fasta, write_table)

SPEC = step_by_number(6)
log = get_logger(SPEC.module)

IN_SELECTED = "s005_hits_selected.tsv"
IN_SOURCES = "selected_sources.faa"
OUT_TABLE = "partner_sequences.tsv"
OUT_FASTA = "partners.faa"
OUT_LOG = "s006_partner_log.tsv"
LOG_FIELDS = ["partner", "core_id", "issue"]

#: s002's table, which records what each core actually is.
IN_MAPPING = "palmcore_rdrp_mapping.csv"

#: Above this identity the record s005 matched is the same virus as the core,
#: so its organism may stand in when the core's own is blank.  Below it the
#: record is merely a relative: a *Bourbon virus* polymerase matched an
#: influenza A PB1 at 30.1%, inherited the label ``Influenza A virus
#: (A/pheasant/Hong Kong/NT261/00(H6N1))``, and was then given that strain's
#: real PA and PB2 -- a heterotrimer that does not exist.
SAME_VIRUS_PIDENT = 95.0

TABLE_FIELDS = [
    "core_id", "partner", "copies", "source_accession", "organism",
    "start", "end", "length", "pident", "evalue", "bits", "pairing", "sequence",
]

STRAIN_RE = re.compile(r"[/(]\s*([A-Za-z0-9_.\- ]{2,})\s*[)/]?")


def _partner_spec(config, paths, partner: Dict) -> SearchSpec:
    """A partner may override the global search settings."""
    base = SearchSpec.from_config(config, paths)
    overrides = partner.get("search", {}) or {}
    return SearchSpec(
        engine=str(partner.get("retrieval", overrides.get("engine", base.engine))),
        database=base.database,
        sensitivity=float(overrides.get("sensitivity", base.sensitivity)),
        max_seqs=int(overrides.get("max_seqs", base.max_seqs)),
        evalue=float(overrides.get("evalue", base.evalue)),
        threads=overrides.get("threads", base.threads),
    )


def partner_query(config, paths, partner: Dict, work: Path) -> Path:
    """The FASTA a partner is searched with.

    ``query_fasta`` is a file you maintain. ``query_chain`` instead reads the
    sequence of that chain from ``reference.structure``, so a holoenzyme entry
    (influenza: PA and PB2 beside PB1) needs no extra file. It is one sequence,
    which is enough for a homology search; give ``query_fasta`` for a
    multi-sequence query.
    """
    if partner.get("query_fasta"):
        path = paths.resolve(partner["query_fasta"])
        if not path.exists():
            raise PipelineError(
                f"query FASTA for partner {partner['name']!r} not found: {path}")
        return path
    chain = str(partner["query_chain"])
    from .structure_pick import effective_structure
    structure, _ = effective_structure(config, paths)
    if not structure or structure.upper().startswith("TODO"):
        raise ValidationError(
            f"partner {partner['name']!r} takes its query from chain {chain} of "
            "reference.structure, which is not set")
    from .pdb_frame import fetch_entity
    entity = fetch_entity(structure, chain)
    log.info("partner %s: query is chain %s of %s (%s, %d aa)", partner["name"],
             chain, structure, entity.molecule_name or "unnamed", len(entity.sequence))
    return write_fasta(work / "query_from_structure.faa", [FastaRecord(
        id=f"{structure.lower()}_{chain}", seq=entity.sequence,
        description=entity.molecule_name or "")])


def plan(config, paths) -> StepPlan:
    step_dir = paths.step_dir(SPEC.number, create=False)
    partners = config.partners
    inputs: List[Path] = [
        paths.step_dir(5, create=False) / IN_SELECTED,
        paths.step_dir(5, create=False) / IN_SOURCES,
        paths.step_dir(2, create=False) / IN_MAPPING,
    ]
    for partner in partners:
        if partner.get("query_fasta"):
            inputs.append(paths.resolve(partner["query_fasta"]))
    return StepPlan(
        inputs=inputs,
        outputs=[step_dir / OUT_TABLE, step_dir / OUT_FASTA, step_dir / OUT_LOG],
        parameters={
            "layout": config.get("complex.layout"),
            "query_structure": (config.get("reference.structure")
                                if any(p.get("query_chain") for p in partners) else None),
            "partners": [{k: v for k, v in p.items() if k != "notes"} for p in partners],
        },
        tools=["mmseqs"],
    )


def normalise_organism(text: str) -> str:
    return re.sub(r"\s+", " ", (text or "").strip().lower())


def strain_token(organism: str) -> Optional[str]:
    """Best-effort strain token from an organism string.

    ``Influenza A virus (A/Puerto Rico/8/1934(H1N1))`` -> ``a/puerto rico/8/1934``
    Pairing never relies on this alone; it is one of the keys in ``pair_by``.
    """
    if not organism:
        return None
    inner = organism
    if "(" in organism and ")" in organism:
        inner = organism[organism.find("(") + 1: organism.rfind(")")]
    inner = re.sub(r"\(.*?\)", "", inner).strip()
    return normalise_organism(inner) or None


def species_token(organism: str) -> Optional[str]:
    """The organism with the strain parenthetical removed.

    ``Influenza A virus (A/duck/Hong Kong/3096/99(H6N2))`` -> ``influenza a virus``

    This is the loosest key ``pair_by`` offers and it must be asked for
    explicitly, because it pairs a core with a cofactor from a *different
    isolate of the same species*. For influenza that is sound -- influenza A PA
    records are 95.0-99.4% identical to one another and PB2 96.3-99.5% -- and it
    is the only way to pair a strain whose own PA was never deposited. It is
    still a substitution, so it is recorded in the ``pairing`` column.

    It never crosses a species: an organism with no parenthetical, such as
    ``Bourbon virus``, yields itself, and a genus name such as ``Thogotovirus``
    matches only records labelled with that bare genus, not its species.
    """
    if not organism:
        return None
    return normalise_organism(organism.split(" (")[0]) or None


def pairing_keys(organism: str, taxid: Optional[str], fields: Sequence[str]) -> List[str]:
    """Candidate keys for matching a partner hit to a core, most specific first."""
    keys: List[str] = []
    for field in fields:
        if field == "taxid" and taxid:
            keys.append(f"taxid:{taxid}")
        elif field == "organism" and organism:
            keys.append(f"organism:{normalise_organism(organism)}")
        elif field == "strain":
            token = strain_token(organism)
            if token:
                keys.append(f"strain:{token}")
        elif field == "species":
            token = species_token(organism)
            if token:
                keys.append(f"species:{token}")
    return keys


def core_organisms(paths) -> Dict[str, str]:
    """What each core virus is, taken from s002's mapping.

    An s005 row describes the record that *matched* the core, not the core
    itself, and the two are routinely different viruses -- the match only has
    to clear ``hit_selection.min_identity_pct``.  Pairing on the matched
    record's organism is how a thogotovirus polymerase came to be modelled
    with influenza A PA and PB2.
    """
    path = paths.step_dir(2, create=False) / IN_MAPPING
    if not path.exists():
        log.warning("%s is missing; falling back to the organism of whatever "
                    "record each core matched, which may be another virus", path)
        return {}
    found: Dict[str, str] = {}
    for row in read_table(path):
        accession = (row.get("matched_id") or "").strip()
        organism = (row.get("organism") or "").strip()
        if accession and organism:
            found.setdefault(accession, organism)
    return found


def resolve_core_organism(core_id: str, row: Dict, known: Dict[str, str]
                          ) -> Tuple[str, Optional[str], Optional[str]]:
    """``(organism, taxid, note)`` for one core.

    The taxid on an s005 row belongs to the matched record, so it is the
    core's own only when that record *is* the core.  ``note`` is set when the
    core was matched across species, which is worth saying out loud even
    though pairing no longer acts on it.
    """
    matched = (row.get("organism") or "").strip()
    try:
        pident = float(row.get("pident") or 0.0)
    except (TypeError, ValueError):
        pident = 0.0
    same_record = row.get("target") == core_id
    same_virus = same_record or pident >= SAME_VIRUS_PIDENT
    taxid = (row.get("taxid") or None) if same_record else None

    organism = known.get(core_id, "")
    if organism:
        note = None
        if matched and matched != organism and not same_virus:
            note = (f"is {organism} but matched {row.get('target')} "
                    f"({matched}) at {pident:.1f}% identity; partners are "
                    f"searched for the former, not the latter")
        return organism, taxid, note
    if same_virus and matched:
        return matched, taxid, None
    return "", None, (
        f"has no organism in s002, and the record it matched "
        f"({row.get('target')}, {pident:.1f}% identity) is too distant to "
        f"stand in for it; it cannot be paired")


def run(config, paths) -> StepResult:
    partners = config.partners
    if not partners:
        # The driver skips this step; running it standalone should say so rather
        # than write an empty table that s007 would misread.
        raise PipelineError(
            "complex.partners is empty: this family's polymerase is modelled as a "
            "monomer and step 006 does not apply."
        )

    step_dir = paths.step_dir(SPEC.number)
    selected_path = paths.step_dir(5, create=False) / IN_SELECTED
    sources_path = paths.step_dir(5, create=False) / IN_SOURCES
    for path in (selected_path, sources_path):
        if not path.exists():
            raise PipelineError(f"s006 needs s005 output: {path}")

    layout = config.get("complex.layout", "same_polyprotein")
    selected = read_table(selected_path)
    if not selected:
        raise ValidationError(f"{selected_path} is empty; s005 selected nothing")

    source_seqs = {r.id: r.seq for r in read_fasta(sources_path)}

    # core polymerase accession -> its selected source record
    core_of_source: Dict[str, str] = {}
    core_rows: Dict[str, Dict] = {}
    for row in selected:
        core_rows[row["query"]] = row
        core_of_source[row["target"]] = row["query"]

    known_organisms = core_organisms(paths)
    identities: Dict[str, Tuple[str, Optional[str]]] = {}
    relabelled: List[Dict] = []
    for core_id, row in core_rows.items():
        organism, taxid, note = resolve_core_organism(
            core_id, row, known_organisms)
        identities[core_id] = (organism, taxid)
        if note:
            relabelled.append({"partner": "*", "core_id": core_id, "issue": note})
            log.warning("core %s %s", core_id, note)

    rows: List[Dict] = []
    fasta_records: List[FastaRecord] = []
    counts: Dict[str, int] = {}
    unpaired_total = 0
    log_rows: List[Dict] = list(relabelled)

    for partner in partners:
        name = partner["name"]
        copies = int(partner.get("copies", 1))
        spec = _partner_spec(config, paths, partner)
        work = ensure_dir(step_dir / name)
        query_fasta = partner_query(config, paths, partner, work)

        if layout == "same_polyprotein":
            target = sources_path
        else:   # segmented / separate_genes: partners have their own accessions
            target = spec.database
            if target is None:
                raise PipelineError(
                    f"complex.layout is {layout!r} so partner {name!r} is searched "
                    "against search.database, which is not set"
                )

        hits_tsv = run_search(query_fasta, target, work / "hits.tsv",
                              spec=spec, workdir=work, columns=HIT_COLUMNS)
        hits = hits_from_tsv(hits_tsv)
        log.info("partner %s: %d hits", name, len(hits))

        if layout == "same_polyprotein":
            paired, unpaired = _pair_same_polyprotein(
                hits, core_of_source, source_seqs, partner, name
            )
        else:
            paired, unpaired = _pair_segmented(
                hits, core_rows, identities, partner, name,
                pool=partner_pool(spec.database, name))

        unpaired_total += len(unpaired)
        log_rows.extend({"partner": name, "core_id": "", "issue": reason}
                        for reason in unpaired)
        for reason in unpaired[:5]:
            log.warning("partner %s: %s", name, reason)
        if len(unpaired) > 5:
            log.warning("partner %s: %d further pairing problems", name,
                        len(unpaired) - 5)

        counts[f"{name}_cores_with_sequence"] = len(paired)
        for core_id, record in sorted(paired.items()):
            rows.append({
                "core_id": core_id,
                "partner": name,
                "copies": copies,
                "source_accession": record["source"],
                "organism": record["organism"],
                "start": record["start"],
                "end": record["end"],
                "length": len(record["sequence"]),
                "pident": record["pident"],
                "evalue": record["evalue"],
                "bits": record["bits"],
                "pairing": record.get("pairing", "hit"),
                "sequence": record["sequence"],
            })
            fasta_records.append(FastaRecord(
                id=f"{core_id}|{name}", description=record["source"],
                seq=record["sequence"],
            ))

    if not rows:
        raise ValidationError(
            "no partner sequences were recovered for any core. Check each "
            "partner's query_fasta and length_range, and that complex.layout "
            f"({layout}) is right for this family."
        )

    rows, duplicate_problems = _reject_duplicate_partners(rows)
    if duplicate_problems:
        rejected = {p["core_id"] for p in duplicate_problems}
        fasta_records = [f for f in fasta_records
                         if f.id.split("|")[0] not in rejected]
        for problem in duplicate_problems:
            log.warning("core %s: %s", problem["core_id"], problem["issue"])
        log_rows.extend(duplicate_problems)
        counts["cores_with_duplicate_partners"] = len(duplicate_problems)

    # a core is only usable downstream if every partner was found for it
    per_core: Dict[str, set] = defaultdict(set)
    for row in rows:
        per_core[row["core_id"]].add(row["partner"])
    wanted = {p["name"] for p in partners}
    complete = sorted(c for c, found in per_core.items() if found == wanted)
    incomplete = sorted(c for c, found in per_core.items() if found != wanted)
    missing_entirely = sorted(set(core_rows) - set(per_core))

    for core in incomplete:
        for name in sorted(wanted - per_core[core]):
            log_rows.append({"partner": name, "core_id": core,
                             "issue": "no partner sequence recovered; this core is "
                                      "left out of s007"})
    for core in missing_entirely:
        log_rows.append({"partner": "*", "core_id": core,
                         "issue": "no partner sequence recovered; this core is "
                                  "left out of s007"})
    log_path = write_table(step_dir / OUT_LOG, log_rows, fieldnames=LOG_FIELDS)

    if incomplete:
        log.warning("%d core(s) are missing at least one partner: %s",
                    len(incomplete), ", ".join(incomplete[:6]))
    if missing_entirely:
        log.warning("%d core(s) got no partner at all: %s",
                    len(missing_entirely), ", ".join(missing_entirely[:6]))
    if not complete:
        raise ValidationError(
            f"no core has a complete partner set {sorted(wanted)}; "
            "s007 would have nothing to assemble"
        )

    by_provenance: Dict[str, int] = defaultdict(int)
    for row in rows:
        by_provenance[str(row.get("pairing") or "hit")] += 1
    for how, n in sorted(by_provenance.items()):
        if how != "hit":
            counts["partners_from_" + how.replace("/", "_")] = n
            log.info("%d partner sequence(s) paired via %s", n, how)

    table_path = write_table(step_dir / OUT_TABLE, rows, fieldnames=TABLE_FIELDS)
    fasta_path = write_fasta(step_dir / OUT_FASTA, fasta_records)

    log.info("%d/%d cores have the complete partner set %s",
             len(complete), len(core_rows), sorted(wanted))

    return StepResult(
        inputs=[selected_path, sources_path],
        outputs=[table_path, fasta_path, log_path],
        parameters={"layout": layout,
                    "partners": [p["name"] for p in partners]},
        counts={
            "cores": len(core_rows),
            "cores_complete": len(complete),
            "cores_incomplete": len(incomplete) + len(missing_entirely),
            "partner_sequences": len(rows),
            "pairing_problems": unpaired_total,
            **counts,
        },
        message=f"{len(complete)}/{len(core_rows)} cores with complete partner set",
    )


def partner_pool(database, name: str) -> List[Hit]:
    """Every record the database build retrieved for this partner.

    ``build_database.py`` writes ``<database>.partner_<name>.faa`` beside the
    search index: the records an NCBI query for *this subunit* returned, so
    membership already establishes what they are.

    This is the candidate pool, and it has to be, because the search cannot
    stand in for it. A partner is searched with one query -- the chain named by
    ``query_chain``, which comes from ``reference.structure`` -- so every
    candidate has to resemble *that one virus*. Orthomyxovirus PA and PB2
    diverge far more than PB1 does: searched with influenza A H7N9 PA (7qtl
    chain A), the hit list had a median identity of 38% and held no *Isavirus
    salaris* record at all, though the database carries 37, no *Bourbon virus*
    though it carries 11, and no PB2 for *Varroa orthomyxovirus-1* though it
    carries 33. Eight of nine unpaired cores were failing on cofactors that
    were present the whole time.

    Hits are still preferred where they exist, since they carry an alignment;
    a record taken from the pool alone gets no identity or e-value and is
    marked ``database`` in the ``pairing`` column.
    """
    if not database:
        return []
    path = Path(str(database) + f".partner_{name}.faa")
    if not path.exists():
        log.warning("no per-partner database for %s at %s; pairing is limited "
                    "to what the search returned", name, path)
        return []
    pool: List[Hit] = []
    for record in read_fasta(path):
        header = f"{record.id} {record.description}".strip()
        pool.append(Hit(query="", target=record.id, pident=0.0, alnlen=0,
                        qstart=0, qend=0, tstart=1, tend=len(record.seq),
                        evalue=0.0, bits=0.0, qlen=0, tlen=len(record.seq),
                        theader=header, tseq=record.seq))
    log.info("partner %s: %d record(s) in the per-partner database", name, len(pool))
    return pool


def _length_ok(partner: Dict, length: int) -> bool:
    length_range = partner.get("length_range")
    if not length_range:
        return True
    lo, hi = length_range
    return lo <= length <= hi


def _annotation_ok(partner: Dict, hit: Hit) -> bool:
    """Whether a candidate's annotation lets it stand in for this partner.

    ``exclude_annotation_any`` is checked first and independently of
    ``require_annotation_any``, because a record can carry the right subunit
    name and still be unusable, and the exclusion is the stronger statement.
    The ``search:`` section has screened "partial", "hypothetical" and
    "putative" out of the polymerase hits from the beginning; partner specs had
    no such key, so a record NCBI itself labels a guess could be folded as a
    cofactor without anything objecting.
    """
    text = f"{hit.annotation} {hit.theader}".lower()
    banned = partner.get("exclude_annotation_any") or []
    if any(str(k).lower() in text for k in banned):
        return False
    keywords = partner.get("require_annotation_any") or []
    if not keywords:
        return True
    return any(str(k).lower() in text for k in keywords)


def _pair_same_polyprotein(hits: Sequence[Hit], core_of_source: Dict[str, str],
                           source_seqs: Dict[str, str], partner: Dict,
                           name: str):
    """Partner region = the aligned span of the target (the source record)."""
    by_core: Dict[str, List[Hit]] = defaultdict(list)
    problems: List[str] = []

    for hit in hits:
        core_id = core_of_source.get(hit.target)
        if core_id is None:
            continue
        by_core[core_id].append(hit)

    paired: Dict[str, Dict] = {}
    for core_id, group in by_core.items():
        ranked = sorted(group, key=lambda h: (-h.bits, h.evalue, h.target))
        chosen = None
        for hit in ranked:
            sequence = source_seqs.get(hit.target, "")
            if not sequence:
                continue
            start, end = min(hit.tstart, hit.tend), max(hit.tstart, hit.tend)
            region = sequence[start - 1: end]
            if not _length_ok(partner, len(region)):
                problems.append(
                    f"{core_id}: best {name} span {len(region)} aa is outside "
                    f"length_range {partner.get('length_range')}; trying next hit"
                )
                continue
            chosen = {
                "source": hit.target, "organism": hit.organism or "",
                "start": start, "end": end, "sequence": region,
                "pident": hit.pident, "evalue": hit.evalue, "bits": hit.bits,
            }
            break
        if chosen is None:
            problems.append(f"{core_id}: no acceptable {name} region found")
        else:
            paired[core_id] = chosen
    return paired, problems


def _index_candidates(records: Sequence[Hit], partner: Dict,
                      fields: Sequence[str]) -> Dict[str, List[Hit]]:
    """Group candidates under every pairing key their organism yields."""
    index: Dict[str, List[Hit]] = defaultdict(list)
    for hit in records:
        if not _annotation_ok(partner, hit):
            continue
        if not _length_ok(partner, hit.tlen):
            continue
        for key in pairing_keys(hit.organism or "", hit.taxid, fields):
            index[key].append(hit)
    return index


#: Above this ungapped identity, two partners of one core are the same protein.
#: Different subunits of one polymerase are not similar to each other: across
#: the nine sound influenza complexes of the 2026-12 run PA and PB2 agreed on
#: 4.9-7.4% of positions, which is background. 80 leaves that untouched while
#: catching the 98-100% case a mis-annotated pool record produces.
SAME_PROTEIN_PCT = 80.0


def _ungapped_identity_pct(a: str, b: str) -> float:
    """Percent identity over the overlap, without aligning.

    What this guards against are near-duplicates of one another, which match
    position for position from residue 1; a real alignment would cost more and
    change nothing. Two genuinely different subunits score at background, which
    is all the comparison has to distinguish.
    """
    n = min(len(a), len(b))
    if not n:
        return 0.0
    return 100.0 * sum(1 for i in range(n) if a[i] == b[i]) / n


def _reject_duplicate_partners(rows: List[Dict]) -> Tuple[List[Dict], List[Dict]]:
    """Drop cores whose partners turned out to be one protein under two names.

    Such a core cannot be assembled into the heterotrimer it claims to be, so it
    is refused here rather than folded. ColabFold does not reject the model: it
    returns one with ipTM around 0.25, and the pockets found in it then reach
    the consensus like any other. Leaving the core incomplete routes it through
    the same path as one whose partner was never found at all.

    This is a backstop, not the fix -- it catches the mis-annotation whatever
    produced it, including a database whose labels are simply wrong.
    """
    by_core: Dict[str, List[Dict]] = defaultdict(list)
    for row in rows:
        by_core[row["core_id"]].append(row)

    bad: Dict[str, str] = {}
    for core_id, group in sorted(by_core.items()):
        for i in range(len(group)):
            for j in range(i + 1, len(group)):
                one, two = group[i], group[j]
                pct = _ungapped_identity_pct(one["sequence"], two["sequence"])
                if pct >= SAME_PROTEIN_PCT:
                    bad[core_id] = (
                        f"partners {one['partner']} ({one['source_accession']}) "
                        f"and {two['partner']} ({two['source_accession']}) are "
                        f"{pct:.0f}% identical, so they are one protein under two "
                        "accessions rather than two subunits; one of the records "
                        "is mis-annotated. This core is left out of s007"
                    )
                    break
            if core_id in bad:
                break

    kept = [r for r in rows if r["core_id"] not in bad]
    problems = [{"partner": "*", "core_id": c, "issue": m}
                for c, m in sorted(bad.items())]
    return kept, problems


def _pair_segmented(hits: Sequence[Hit], core_rows: Dict[str, Dict],
                    identities: Dict[str, Tuple[str, Optional[str]]],
                    partner: Dict, name: str,
                    pool: Sequence[Hit] = ()):
    """Partners live on their own accessions; pair by organism/strain/taxid.

    Keyed on what the *core* is, from :func:`resolve_core_organism`, never on
    the record s005 matched it to.

    Candidates come from two places. The search hits are preferred, because an
    alignment to the query is evidence; ``pool`` -- every record the database
    build retrieved for this partner, see :func:`partner_pool` -- is consulted
    for a key the hits cannot fill. Searching alone was not enough: the query is
    one chain of one reference structure, so a cofactor from a genus the
    reference is distant from never appeared in the hit list even when the
    database held dozens of them.

    Key order decides specificity, and is only as loose as ``pair_by`` allows:
    the organism, then its strain token, then its taxid, and a bare species only
    if ``species`` is listed. Within one key a hit beats a pool record.
    """
    fields = partner.get("pair_by", ["organism", "strain", "taxid"])

    index = _index_candidates(hits, partner, fields)
    pool_index = _index_candidates(pool, partner, fields)

    paired: Dict[str, Dict] = {}
    problems: List[str] = []
    for core_id in core_rows:
        organism, taxid = identities.get(core_id, ("", None))
        keys = pairing_keys(organism, taxid, fields)
        candidates: List[Hit] = []
        matched_key = None
        source = ""
        for key in keys:
            if index.get(key):
                candidates, matched_key, source = index[key], key, "hit"
                break
            if pool_index.get(key):
                candidates, matched_key, source = pool_index[key], key, "database"
                break
        if not candidates:
            problems.append(
                f"{core_id}: no {name} hit or database record pairs with "
                f"{organism or 'unknown organism'} using {list(fields)}"
            )
            continue
        keep = partner.get("keep", "best_evalue")
        if source == "database":
            # Pool records carry no alignment, so an e-value ordering would be
            # arbitrary. It must not be "longest" either: that rule hands the
            # slot to any mis-annotated record of a longer protein that shares
            # the pool. Take the record of typical length for its own pool --
            # see selection._pick_typical_length for the case that forced this.
            keep = "typical_length"
        best = pick_representative(candidates, keep)
        provenance = source
        if matched_key and matched_key.startswith("species:"):
            provenance = f"{source}/species_fallback"
        paired[core_id] = {
            "source": best.target, "organism": best.organism or "",
            "start": 1, "end": best.tlen, "sequence": best.tseq,
            "pident": best.pident, "evalue": best.evalue, "bits": best.bits,
            "pairing": provenance,
        }
        if provenance != "hit":
            log.info("partner %s for core %s came from the %s (%s)",
                     name, core_id, provenance, best.target)
        log.debug("partner %s paired to %s via %s", name, core_id, matched_key)
    return paired, problems


main = main_for(SPEC, run)

if __name__ == "__main__":  # pragma: no cover
    main()
