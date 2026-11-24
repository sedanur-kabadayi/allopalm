"""Known RdRp architectures per viral family.

A preset is a *starting point for a config you review*, never something the
pipeline consults at run time.  Nothing in `src/` branches on a family name:
the config stays the single source of truth, so an unlisted family is still
just a config you write by hand.

What the presets carry, and how much to trust it, is documented at the top of
``data/families.yaml``.  In short: ``anchor_motif``, ``serratus_clade`` and
``n_sotus`` were measured from the Serratus 2021-07-01 alignments; everything
else comes from the literature and is unverified.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional

import yaml

from .errors import ConfigError, PipelineError
from .util import get_logger

log = get_logger("family_presets")

DATA_FILE = Path(__file__).resolve().parent / "data" / "families.yaml"

#: Above this many sOTUs, new_family.py warns that a run needs subsampling.
LARGE_FAMILY = 500

#: Keys that are measured rather than taken from the literature.
VERIFIED_KEYS = ("serratus_clade", "n_sotus", "anchor_motif")


@dataclass
class FamilyPreset:
    name: str
    serratus_clade: Optional[str] = None
    n_sotus: Optional[int] = None
    supported: bool = True
    baltimore: str = "unknown"
    rdrp_name: str = "RdRp"
    anchor_motif: str = "GDD"
    length_range: Optional[List[int]] = None
    layout: str = "monomeric"
    polyprotein_cleaved: bool = True
    require_annotation_any: List[str] = field(default_factory=list)
    partners: List[Dict] = field(default_factory=list)
    #: NCBI protein names of the records that CONTAIN the polymerase, when it is
    #: cleaved from a polyprotein that partners must be found in
    source_names: List[str] = field(default_factory=list)
    source_filter: str = ""
    source_records: Optional[Dict] = None
    #: what NCBI held when counted: records deposited as the mature protein vs
    #: records named as a polyprotein
    ncbi_mature: Optional[Dict] = None
    #: how to cut the polymerase out of annotated polyproteins, with the
    #: measurements that set its bounds
    extraction: Optional[Dict] = None
    provenance: str = ""
    warn: str = ""
    notes: str = ""
    #: true when the family was not listed and _default was used
    is_fallback: bool = False

    @property
    def is_large(self) -> bool:
        return bool(self.n_sotus and self.n_sotus > LARGE_FAMILY)

    @property
    def has_alignment(self) -> bool:
        """False when Serratus built no MSA for this clade."""
        return bool(self.serratus_clade)

    @property
    def renamed(self) -> bool:
        return bool(self.serratus_clade) and self.serratus_clade != self.name

    def msa_filename(self) -> str:
        if not self.serratus_clade:
            raise PipelineError(
                f"{self.name} has no Serratus alignment "
                f"({self.provenance or 'no clade recorded'})"
            )
        return f"{self.serratus_clade}.fasta"

    def warnings(self) -> List[str]:
        """Everything worth saying before someone runs this family."""
        out: List[str] = []
        if self.is_fallback:
            out.append(
                f"{self.name} is not in the preset table; the _default fallback "
                "was used. Nothing in it is verified for this family -- confirm "
                "the catalytic motif against its own alignment and the length "
                "range against NCBI."
            )
        if not self.supported:
            out.append(f"{self.name} is marked unsupported.")
        if self.warn:
            out.append(" ".join(self.warn.split()))
        if self.renamed:
            out.append(
                f"The 2021 Serratus tarball calls this {self.serratus_clade!r}, "
                f"not {self.name!r}; the alignment file is named for the former."
            )
        if self.is_large:
            out.append(
                f"{self.n_sotus:,} sOTUs. The coronavirus run was 81. Subsample "
                "before running, or this queues one structure prediction per sOTU."
            )
        if not self.has_alignment:
            out.append(
                f"No msa/{self.name}.fasta exists, so the id list cannot be read "
                "from Serratus. Supply taxon.palmdb_filter.sotu_ids_file by hand."
            )
        if not self.polyprotein_cleaved:
            out.append(self._polyprotein_note())
        return out

    def _polyprotein_note(self) -> str:
        m = self.ncbi_mature or {}
        x = self.extraction or {}
        if not m and not x:
            return (
                "This polymerase is usually part of a polyprotein. Step 002 "
                "matches palmcores to records deposited as the mature protein; "
                "check how many exist at your length_range before running."
            )
        parts: List[str] = []
        if m:
            parts.append(
                f"NCBI holds {m['count']:,} records deposited as the mature "
                f"protein at length_range {m['bounds']}, against "
                f"{m['polyprotein_named']:,} named as a polyprotein "
                f"(counted {m['counted']}).")
            if self.n_sotus and m["count"] < self.n_sotus:
                parts.append(
                    f"Those alone are at most {m['count']:,} distinct full-length "
                    f"sequences for {self.n_sotus:,} sOTUs.")
        if x:
            parts.append(self._extraction_note(x))
        else:
            parts.append(
                "The polyproteins are not used, because cutting the mature chain "
                "out of them needs boundaries this pipeline does not have.")
        return " ".join(parts)

    @staticmethod
    def _extraction_note(x: Dict) -> str:
        meas = x.get("measured") or {}
        note = (
            "taxon.polyprotein_extraction adds the polymerase cut out of "
            f"annotated polyproteins ({x.get('prefer', 'core')}: the CDD "
            "catalytic core domain, NOT the mature chain)")
        if meas:
            full = meas.get("full_length_records") or 0
            cover = meas.get("full_length_with_core") or 0
            note += (
                f". RefSeq alone yields {meas['refseq_kept']} of "
                f"{meas['refseq_records']} polymerases. On a GenBank sample of "
                f"{meas['genbank_sampled']} (of {meas['genbank_total']:,}), "
                f"{cover} of {full} near-full-length records "
                f"(>= {meas['full_length_aa']} aa) carry the annotation "
                f"({cover / full:.0%}) -- counted {meas['counted']}"
                if full else ".")
            if full and cover / full < 0.5:
                note += (". That is low: many records of this family carry no "
                         "domain annotation, so the annotated subset is not a "
                         "random sample of it")
        return note + "."


def load_table(path=None) -> Dict[str, Dict]:
    path = Path(path) if path else DATA_FILE
    if not path.exists():
        raise PipelineError(f"family preset table not found: {path}")
    try:
        data = yaml.safe_load(path.read_text()) or {}
    except yaml.YAMLError as exc:
        raise ConfigError(f"{path} is not valid YAML: {exc}") from exc
    if not isinstance(data, dict):
        raise ConfigError(f"{path} must contain a YAML mapping at the top level")
    return data


def list_families(path=None, *, include_unsupported: bool = True) -> List[str]:
    table = load_table(path)
    out = []
    for name, entry in table.items():
        if name.startswith("_") or not isinstance(entry, dict):
            continue
        if not include_unsupported and entry.get("supported", True) is False:
            continue
        out.append(name)
    return sorted(out)


def metadata(path=None) -> Dict:
    return dict(load_table(path).get("_meta", {}) or {})


def _resolve(table: Dict, family: str) -> "tuple[Dict, bool, str]":
    """Entry, whether it fell back, and the canonical name."""
    if family in table and not family.startswith("_"):
        return dict(table[family]), False, family
    lowered = {k.lower(): k for k in table if not k.startswith("_")}
    if family.lower() in lowered:
        key = lowered[family.lower()]
        return dict(table[key]), False, key
    return dict(table.get("_default", {}) or {}), True, family


#: Two spellings of the same name. UniProt and RefSeq say "directed", most
#: GenBank submitters say "dependent", and a query with only one drops the other:
#: 229 influenza, 76 of 598 Coronaviridae and 7 Caliciviridae records.
RDRP_NAMES = ("RNA-dependent RNA polymerase", "RNA-directed RNA polymerase")


def with_rdrp_synonyms(names: List[str]) -> List[str]:
    """``names`` plus the other spelling when either spelling is listed."""
    lowered = {n.lower() for n in names}
    if not lowered & {n.lower() for n in RDRP_NAMES}:
        return list(names)
    return list(names) + [n for n in RDRP_NAMES if n.lower() not in lowered]


def get_preset(family: str, path=None) -> FamilyPreset:
    """The preset for ``family``, falling back to ``_default`` when unlisted."""
    if not family or not family.strip():
        raise ConfigError("a family name is required")
    table = load_table(path)
    entry, fallback, canonical = _resolve(table, family.strip())

    known = set(FamilyPreset.__dataclass_fields__)  # type: ignore[attr-defined]
    unexpected = set(entry) - known - {"name", "is_fallback"}
    if unexpected:
        log.warning("ignoring unknown preset key(s) for %s: %s",
                    canonical, ", ".join(sorted(unexpected)))

    preset = FamilyPreset(
        name=canonical,
        is_fallback=fallback,
        **{k: v for k, v in entry.items() if k in known and k not in {"name", "is_fallback"}},
    )
    preset.require_annotation_any = with_rdrp_synonyms(preset.require_annotation_any)
    if fallback:
        log.warning("%s is not in the preset table; using _default", canonical)
    return preset
