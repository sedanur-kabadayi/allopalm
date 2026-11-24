"""Fetching protein sequences from NCBI.

Shared by ``scripts/build_database.py`` (the search database) and
``scripts/fetch_partner_queries.py`` (one query set per partner subunit).

NCBI asks automated clients to identify themselves.  The contact address is
always passed in explicitly by the caller -- nothing here reads it from the
environment or infers it, because it is the user's address and not this
pipeline's to volunteer.
"""

from __future__ import annotations

import re
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional

from .errors import PipelineError, ValidationError
from .util import ensure_dir, get_logger, read_fasta

log = get_logger("ncbi")

BATCH = 200
RETRIES = 3

#: records taken from each genus; a genus with fewer is taken whole
DEFAULT_PER_GENUS = 300
#: records per efetch block when sampling a long result list
SAMPLE_BLOCK = 50
MIN_PER_GENUS = 10


_EMAIL_RE = re.compile(r"^[^@\s]+@[^@\s]+\.[^@\s]+$")


def resolve_email(given: Optional[str] = None, *, attempts: int = 3) -> Optional[str]:
    """The contact address to hand NCBI: the one given, else ask.

    Order: ``--email`` / ``NCBI_EMAIL`` (already folded into ``given`` by the
    caller), then an interactive prompt when stdin is a terminal. Returns
    ``None`` when there is no address and nobody to ask (a cron job, CI), so
    the caller can refuse with the usual message instead of hanging.

    The answer is used for this run only. It is never written to the config,
    the manifest or any file: it is the user's address, and the config and
    results are meant to be shared.
    """
    if given:
        return given
    if not (sys.stdin and sys.stdin.isatty()):
        return None
    print("\nNCBI asks automated clients for a contact address, so they can "
          "reach you if a script misbehaves.\nIt is sent to NCBI only, and "
          "is not saved anywhere by this pipeline.", file=sys.stderr)
    for _ in range(attempts):
        try:
            answer = input("NCBI contact email: ").strip()
        except (EOFError, KeyboardInterrupt):
            print(file=sys.stderr)
            return None
        if _EMAIL_RE.match(answer):
            return answer
        print("  that does not look like an email address; try again.",
              file=sys.stderr)
    return None


#: names shorter than this are matched as a protein name only. In a record
#: title a two-letter word ("PA") turns up in unrelated places.
MIN_TITLE_NAME = 3


def name_clause(name: str, short_in_title: bool = False) -> str:
    """Match a protein name in the protein-name field or in the record title.

    ``[Protein Name]`` is an exact-phrase match, so ``PB1`` finds only records
    named exactly "PB1" -- 332 of about 204,000 influenza PB1 records, because
    nearly all are named "polymerase PB1". The title holds the name in whatever
    wording the submitter used. The two are OR-ed, so everything the
    protein-name match found is still found.

    A name under :data:`MIN_TITLE_NAME` characters ("PA") is a word that turns up
    in unrelated titles, so it is matched in the title only when the caller
    bounds the query some other way (``short_in_title``, set when a length range
    is given): without it, 1,785 of about 208,000 influenza PA records are found.
    """
    name = name.strip()
    if len(name) < MIN_TITLE_NAME and not short_in_title:
        return f'"{name}"[Protein Name]'
    return f'"{name}"[Protein Name] OR "{name}"[Title]'


def build_query(taxon: str, protein_names: List[str],
                length_range: Optional[List[int]] = None,
                extra: str = "") -> str:
    """An Entrez query for one protein within one taxon.

    Protein names are OR-ed, because the same subunit is spelled differently
    across databases (``PA`` and ``P3`` for the same influenza protein).
    """
    if not taxon:
        raise ValidationError("a taxon is required to build an NCBI query")
    if not protein_names:
        raise ValidationError(
            "at least one protein name is required; without it the query would "
            "return every protein in the taxon"
        )
    names = " OR ".join(name_clause(n, short_in_title=bool(length_range))
                        for n in protein_names)
    query = f'"{taxon}"[Organism] AND ({names})'
    if length_range:
        lo, hi = length_range
        query += f" AND {int(lo)}:{int(hi)}[Sequence Length]"
    if extra:
        query += f" AND ({extra})"
    return query


def check_record_budget(total: int, max_records: Optional[int], query: str) -> None:
    """Refuse a query that matches far more records than a database should hold.

    This is a guard rather than a truncation: taking "the first N" of millions
    of records would silently bias the set toward whatever NCBI sorts first.
    The case that motivated it: ``"ORF1ab polyprotein"`` within Coronaviridae
    matches over four million records, nearly all SARS-CoV-2 genomes, where
    RefSeq alone is 59.
    """
    if max_records and total > max_records:
        raise ValidationError(
            f"the query matches {total:,} records, over the limit of "
            f"{max_records:,}:\n  {query}\n"
            "  A database of near-identical genomes adds no diversity and costs "
            "a great deal. Restrict it -- for instance add "
            "AND srcdb_refseq[Properties] -- or raise --max-records if you "
            "really mean it."
        )


def count_records(path, rettype: str = "fasta") -> int:
    """How many records a fetched file holds, for either format."""
    path = Path(path)
    if rettype == "gp":
        # GenPept records each end with a line holding only "//"
        with open(path) as fh:
            return sum(1 for line in fh if line.strip() == "//")
    return len(read_fasta(path))


def fetch_protein_fasta(query: str, email: str, out_path, **kwargs) -> Dict[str, object]:
    """Fetch matching proteins as FASTA. See :func:`fetch_protein_records`."""
    return fetch_protein_records(query, email, out_path, rettype="fasta", **kwargs)


def fetch_protein_records(query: str, email: str, out_path, *,
                          rettype: str = "fasta",
                          api_key: Optional[str] = None,
                          max_sequences: Optional[int] = None,
                          max_records: Optional[int] = None,
                          taxon: Optional[str] = None,
                          per_genus: int = DEFAULT_PER_GENUS,
                          sleep: float = 0.4) -> Dict[str, object]:
    """Run an Entrez search and write the matching proteins as FASTA.

    A query over ``max_records`` is refused unless ``taxon`` is given, in which
    case it is sampled by genus (:func:`fetch_stratified`).

    Returns a small provenance dict: the query, how many NCBI reported, and
    how many were written.
    """
    from Bio import Entrez

    if not email:
        raise PipelineError(
            "NCBI requires a contact address. Pass --email, or set NCBI_EMAIL."
        )
    Entrez.email = email
    if api_key:
        Entrez.api_key = api_key

    out_path = Path(out_path)
    log.info("esearch: %s", query)
    with Entrez.esearch(db="protein", term=query, retmax=0, usehistory="y") as handle:
        search = Entrez.read(handle)
    total = int(search["Count"])
    if not total:
        raise ValidationError(
            f"the NCBI query returned no records:\n  {query}\n"
            "  The protein name is the usual culprit: it differs between "
            "families and between submitters."
        )

    if taxon and max_records and total > max_records:
        log.info("%s records match, over the limit of %s: sampling by genus",
                 f"{total:,}", f"{max_records:,}")
        return fetch_stratified(query, taxon, email, out_path, rettype=rettype,
                                per_genus=per_genus, max_records=max_records,
                                api_key=api_key, sleep=sleep)
    check_record_budget(total, max_records, query)
    wanted = min(total, max_sequences) if max_sequences else total
    if wanted < total:
        log.info("%d records match; taking the first %d", total, wanted)
    else:
        log.info("%d records to download", total)

    ensure_dir(out_path.parent)
    with open(out_path, "w") as out:
        for start in range(0, wanted, BATCH):
            count = min(BATCH, wanted - start)
            for attempt in range(RETRIES):
                try:
                    with Entrez.efetch(db="protein", rettype=rettype, retmode="text",
                                       retstart=start, retmax=count,
                                       webenv=search["WebEnv"],
                                       query_key=search["QueryKey"]) as handle:
                        out.write(handle.read())
                    break
                except Exception as exc:
                    if attempt == RETRIES - 1:
                        raise PipelineError(
                            f"efetch failed at record {start}: {exc}"
                        ) from exc
                    log.warning("efetch retry %d at record %d: %s",
                                attempt + 1, start, exc)
                    time.sleep(3 * (attempt + 1))
            log.info("  %d/%d", min(start + BATCH, wanted), wanted)
            time.sleep(sleep)

    written = count_records(out_path, rettype)
    if written != wanted:
        log.warning("asked NCBI for %d records but the file holds %d",
                    wanted, written)
    return {"query": query, "n_reported": total, "n_written": written,
            "path": str(out_path)}


def filter_by_length(path, length_range: Optional[List[int]]) -> Dict[str, int]:
    """Drop records outside ``length_range``, in place.

    NCBI's ``[Sequence Length]`` filter is applied by the server, but records
    whose length is not indexed slip through, so this is a second pass.
    """
    from .util import write_fasta

    path = Path(path)
    records = read_fasta(path)
    if not length_range:
        return {"before": len(records), "after": len(records), "dropped": 0}
    lo, hi = length_range
    kept = [r for r in records if lo <= len(r.seq) <= hi]
    if len(kept) != len(records):
        log.info("length filter %s: kept %d of %d", list(length_range),
                 len(kept), len(records))
    if not kept:
        raise ValidationError(
            f"every one of the {len(records)} fetched sequences falls outside "
            f"length_range {list(length_range)} "
            f"(observed {min(len(r.seq) for r in records)}-"
            f"{max(len(r.seq) for r in records)} aa). The range is a preset "
            "value and is not verified; widen it."
        )
    write_fasta(path, kept)
    return {"before": len(records), "after": len(kept),
            "dropped": len(records) - len(kept)}


def sample_protein_records(query: str, email: str, *, rettype: str = "gp",
                           per_slice: int = 100, slices: int = 3,
                           api_key: Optional[str] = None,
                           sleep: float = 0.4) -> "tuple[str, int]":
    """Records drawn from evenly spaced places in a result list, and the total.

    NCBI lists newest records first, so "the first 300" would be 300 recent
    submissions. Taking ``slices`` blocks spread across the list is a cheap way
    to see how a family's annotation varies over time without fetching it all.
    """
    from Bio import Entrez

    if not email:
        raise PipelineError("NCBI requires a contact address. Pass --email, or set NCBI_EMAIL.")
    Entrez.email = email
    if api_key:
        Entrez.api_key = api_key
    with Entrez.esearch(db="protein", term=query, retmax=0, usehistory="y") as handle:
        search = Entrez.read(handle)
    total = int(search["Count"])
    if not total:
        raise ValidationError(f"the NCBI query returned no records:\n  {query}")

    chunks = []
    for index in range(slices):
        start = (total * index) // slices
        with Entrez.efetch(db="protein", rettype=rettype, retmode="text",
                           retstart=start, retmax=per_slice,
                           webenv=search["WebEnv"],
                           query_key=search["QueryKey"]) as handle:
            chunks.append(handle.read())
        time.sleep(sleep)
    return "".join(chunks), total


# ---------------------------------------------------------------------------
# A query too large to fetch: sample it by genus
# ---------------------------------------------------------------------------



def sample_offsets(total: int, quota: int, block: int = SAMPLE_BLOCK) -> List["tuple[int, int]"]:
    """(start, count) blocks that take ``quota`` of ``total`` records, spread out.

    NCBI lists newest first, so "the first N" is N recent submissions, usually
    one outbreak. Blocks at evenly spaced offsets sample the whole list.
    Everything is taken when ``total <= quota``.
    """
    if total <= 0 or quota <= 0:
        return []
    if total <= quota:
        return [(start, min(block, total - start)) for start in range(0, total, block)]
    blocks = max(1, -(-quota // block))
    size = -(-quota // blocks)
    starts = [(total - size) * i // max(1, blocks - 1) if blocks > 1 else 0
              for i in range(blocks)]
    out, taken = [], 0
    for start in starts:
        count = min(size, quota - taken)
        if count <= 0:
            break
        out.append((start, count))
        taken += count
    return out


def stratum_query(base: str, genus: Optional[str], others: List[str]) -> str:
    """The base query restricted to one genus, or to everything outside ``others``."""
    if genus:
        return f'({base}) AND "{genus}"[Organism]'
    excluded = " OR ".join(f'"{g}"[Organism]' for g in others)
    return f"({base}) NOT ({excluded})"


def taxon_genera(taxon: str, email: str, api_key: Optional[str] = None) -> List[str]:
    """Genera under ``taxon``, from NCBI Taxonomy."""
    from Bio import Entrez

    Entrez.email = email
    if api_key:
        Entrez.api_key = api_key
    with Entrez.esearch(db="taxonomy", term=f'"{taxon}"[Subtree] AND genus[Rank]',
                        retmax=1000) as handle:
        ids = Entrez.read(handle)["IdList"]
    if not ids:
        return []
    names: List[str] = []
    for start in range(0, len(ids), 200):
        with Entrez.esummary(db="taxonomy", id=",".join(ids[start:start + 200])) as handle:
            names.extend(str(r["ScientificName"]) for r in Entrez.read(handle))
        time.sleep(0.4)
    return sorted(set(names))


def fetch_stratified(query: str, taxon: str, email: str, out_path, *,
                     rettype: str = "fasta", per_genus: int = DEFAULT_PER_GENUS,
                     max_records: Optional[int] = None,
                     api_key: Optional[str] = None,
                     sleep: float = 0.4) -> Dict[str, object]:
    """Fetch a query that is too big by sampling each genus of ``taxon``.

    One genus can hold nearly the whole family (influenza A is 88% of influenza
    PB1), so a plain cap would give a database of one genus. Each genus gets the
    same quota, a small genus is taken whole, and what is not in any listed
    genus (unclassified records) is a stratum of its own. The per-genus counts
    are returned so the provenance file shows what the sample was drawn from.
    """
    from Bio import Entrez

    Entrez.email = email
    if api_key:
        Entrez.api_key = api_key
    genera = taxon_genera(taxon, email, api_key)
    if not genera:
        raise ValidationError(
            f"the query matches more records than the limit and NCBI Taxonomy lists no "
            f"genus under {taxon!r} to sample from. Restrict the query instead.")

    strata = [(g, stratum_query(query, g, [])) for g in genera]
    strata.append(("(no listed genus)", stratum_query(query, None, genera)))
    quota = per_genus
    if max_records:
        quota = max(MIN_PER_GENUS, min(per_genus, max_records // len(strata)))
    log.info("sampling %s by genus: %d strata, up to %d records each", taxon,
             len(strata), quota)

    out_path = Path(out_path)
    ensure_dir(out_path.parent)
    report: List[Dict[str, object]] = []
    with open(out_path, "w") as out:
        for label, q in strata:
            with Entrez.esearch(db="protein", term=q, retmax=0, usehistory="y") as handle:
                search = Entrez.read(handle)
            total = int(search["Count"])
            taken = 0
            for start, count in sample_offsets(total, quota):
                for attempt in range(RETRIES):
                    try:
                        with Entrez.efetch(db="protein", rettype=rettype, retmode="text",
                                           retstart=start, retmax=count,
                                           webenv=search["WebEnv"],
                                           query_key=search["QueryKey"]) as handle:
                            out.write(handle.read())
                        break
                    except Exception as exc:
                        if attempt == RETRIES - 1:
                            raise PipelineError(
                                f"efetch failed in {label!r} at record {start}: {exc}") from exc
                        time.sleep(3 * (attempt + 1))
                taken += count
                time.sleep(sleep)
            log.info("  %-28s %9s matched, %5d taken", label, f"{total:,}", taken)
            report.append({"genus": label, "matched": total, "taken": taken})

    written = count_records(out_path, rettype)
    return {"query": query, "n_reported": sum(r["matched"] for r in report),
            "n_written": written, "path": str(out_path),
            "sampled_by": "genus", "per_genus": quota, "strata": report}
