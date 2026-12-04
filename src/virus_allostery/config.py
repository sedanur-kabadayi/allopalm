"""Configuration loading and validation.

Everything family-specific lives in the YAML file.  Nothing in this module
knows what a coronavirus is; the defaults below are structural (which keys
exist, what type they are) rather than biological.
"""

from __future__ import annotations

import copy
import re
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence

import yaml

from .errors import ConfigError
from .util import get_logger, stable_hash

log = get_logger("config")

_MISSING = object()

RUN_NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")

#: How the partners sit in the genome. Only the pairing differs:
#: same_polyprotein locates a partner INSIDE the record the core came from,
#: everything else pairs by organism/strain/taxid. monomeric means no partners.
VALID_LAYOUTS = {"monomeric", "same_polyprotein", "segmented", "separate_genes"}

#: field names ``complex.partners[].pair_by`` accepts, loosest last.
#: ``species`` drops the strain parenthetical, so it pairs a core with a
#: cofactor from another isolate of the same species; it is never implied.
VALID_PAIR_BY = {"organism", "strain", "taxid", "species"}
#: Layouts whose partners live on their own accessions.
PAIRED_BY_ORGANISM = {"segmented", "separate_genes"}
VALID_DETECTORS = {"fpocket", "p2rank"}
VALID_ALIGNERS = {"mafft", "famsa"}
VALID_ENGINES = {"mmseqs2", "blastp"}
VALID_DEDUPE_BY = {"taxid", "identity"}
VALID_DEDUPE_KEEP = {"longest", "best_evalue", "first_refseq"}
VALID_MODES = {"run", "submit", "import", "remote"}
VALID_DENOMINATORS = {"fixed", "covering"}

#: Structural defaults.  Anything biological must come from the config file.
DEFAULTS: Dict[str, Any] = {
    "results_root": "results",
    "taxon": {
        "length_range": [800, 1000],
    },
    "reference": {
        "chain": "A",
    },
    "complex": {
        "layout": "same_polyprotein",
        "partners": [],
        # where the catalytic chain sits in the ColabFold record
        "core_position": "last",
        # fallback chain letters, used only when chain_map.tsv is unavailable
        "core_chain_complex": "D",
        "core_chain_palmcore": "A",
    },
    "search": {
        "engine": "mmseqs2",
        "sensitivity": 7.5,
        "max_seqs": 1000,
        "evalue": 1e-10,
    },
    "hit_selection": {
        "min_identity_pct": 30,
        "min_query_coverage_pct": 70,
        "max_evalue": 1e-20,
        "require_annotation_any": [],
        "exclude_annotation_any": [],
        "exclude_taxids": [],
        "dedupe": {"by": "taxid", "identity_threshold": 0.98, "keep": "longest"},
        "max_per_taxid": 1,
        "min_selected": 1,
        "max_selected": None,
        "warn_rejection_fraction": 0.5,
        "annotation_fallback": True,
    },
    "pockets": {
        "detectors": ["fpocket", "p2rank"],
        "consensus_min_overlap": 0.30,
        "min_probability": 0.30,
        "p2rank_model": "alphafold",
    },
    "conservation": {
        "aligner": "mafft",
        "mafft_args": "--auto",
        "pairwise_aligner": "biopython",
        "matrix": "BLOSUM62",
        "gap_open": 10.0,
        "gap_extend": 0.5,
        # 'fixed'    -> denominator is the full structure count (original behaviour)
        # 'covering' -> denominator is the number of structures that yielded pockets
        "coverage_denominator": "fixed",
    },
    "ranking": {
        "min_rdrp_pct": 30,
        "min_palm_pct": 12,
        "min_avg_conservation": 80,
        "max_gap": 8,
        "weights": {"avg_rdrp": 1, "avg_palm": 2, "avg_cons": 1},
    },
    "frustration": {
        "min_identity_pct": 90,
        "min_highly_frustrated_pct": 50,
        "min_coverage_pct": 50,
        "flag_universal": True,
        "index_direction": "lower_is_more_frustrated",
        "class_labels": {0: "highly", 1: "neutral", 2: "minimally"},
    },
    "external": {
        "colabfold": {"mode": "submit"},
        "fpocket": {"mode": "run"},
        "p2rank": {"mode": "run"},
    },
}


def _deep_merge(base: Mapping, over: Mapping) -> Dict:
    out = dict(copy.deepcopy(dict(base)))
    for key, value in (over or {}).items():
        if isinstance(value, Mapping) and isinstance(out.get(key), Mapping):
            out[key] = _deep_merge(out[key], value)
        else:
            out[key] = copy.deepcopy(value)
    return out


class Config:
    """Dotted-path access over the merged configuration mapping."""

    def __init__(self, data: Mapping, source: Optional[Path] = None):
        self._data: Dict[str, Any] = dict(data)
        self.source = Path(source) if source else None

    # -- access ------------------------------------------------------------

    def get(self, dotted: str, default: Any = _MISSING) -> Any:
        node: Any = self._data
        for part in dotted.split("."):
            if isinstance(node, Mapping) and part in node:
                node = node[part]
            else:
                if default is _MISSING:
                    raise ConfigError(f"missing config key: {dotted}")
                return default
        return node

    def set(self, dotted: str, value: Any) -> None:
        """Set a value in memory (not in the file). Used to fill in derived fields."""
        node = self._data
        *parents, leaf = dotted.split(".")
        for part in parents:
            node = node.setdefault(part, {})
        node[leaf] = value

    def require(self, dotted: str) -> Any:
        value = self.get(dotted)
        if value is None or (isinstance(value, str) and not value.strip()):
            raise ConfigError(f"config key {dotted} must be set")
        return value

    def section(self, name: str) -> Dict[str, Any]:
        value = self.get(name, {})
        return dict(value) if isinstance(value, Mapping) else {}

    @property
    def raw(self) -> Dict[str, Any]:
        return copy.deepcopy(self._data)

    @property
    def run_name(self) -> str:
        return str(self.require("run_name"))

    @property
    def partners(self) -> List[Dict[str, Any]]:
        return list(self.get("complex.partners", []) or [])

    @property
    def has_partners(self) -> bool:
        return bool(self.partners)

    def fingerprint(self) -> str:
        return stable_hash(self._data)

    def tool_mode(self, tool: str) -> str:
        return str(self.get(f"external.{tool}.mode", "run"))

    def __repr__(self) -> str:  # pragma: no cover
        return f"Config(run_name={self._data.get('run_name')!r}, source={self.source})"


# --------------------------------------------------------------------------
# validation
# --------------------------------------------------------------------------


def _is_number(value) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def _check_range(errors: List[str], value, key: str) -> None:
    if value is None:
        return
    if not (isinstance(value, Sequence) and not isinstance(value, str) and len(value) == 2):
        errors.append(f"{key} must be a two-element list [min, max]")
        return
    lo, hi = value
    if not (_is_number(lo) and _is_number(hi)):
        errors.append(f"{key} bounds must be numbers, got {value!r}")
    elif lo > hi:
        errors.append(f"{key} is inverted: {lo} > {hi}")


def validate(config: Config) -> None:
    """Collect every problem, then raise once.  One error per round trip is
    a poor way to find out a config is wrong."""
    e: List[str] = []
    g = config.get

    run_name = g("run_name", None)
    if not run_name or not isinstance(run_name, str):
        e.append("run_name is required and must be a string")
    elif not RUN_NAME_RE.match(run_name):
        e.append(f"run_name {run_name!r} must match {RUN_NAME_RE.pattern} "
                 "(it becomes a directory name)")

    if not g("taxon.name", None):
        e.append("taxon.name is required")
    _check_range(e, g("taxon.length_range", None), "taxon.length_range")

    # -- reference / numbering frame --------------------------------------
    motif = g("reference.anchor_motif", None)
    if not motif or not isinstance(motif, str):
        e.append("reference.anchor_motif is required (e.g. SDD, GDD)")
    elif not re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]+", motif.upper()):
        e.append(f"reference.anchor_motif {motif!r} is not an amino-acid string")

    from .reference_resolve import is_auto
    # structure, anchor_resnum and sanity_check may be 'auto': they are then read
    # from the best-resolved PDB chain of the family (see structure_pick)
    anchor_resnum = g("reference.anchor_resnum", None)
    if not is_auto(anchor_resnum) and (
            not isinstance(anchor_resnum, int) or isinstance(anchor_resnum, bool)
            or anchor_resnum < 1):
        e.append("reference.anchor_resnum must be a positive integer "
                 "(residue number of the motif's first character), or 'auto'")

    # species_string and palmcore_id may be 'auto' (or absent): step 002 then
    # derives them. Deriving the polymerase needs the structure's sequence.
    species = g("reference.species_string", None)
    derives_polymerase = (is_auto(species) and not g("reference.rdrp_accession", None))
    if not is_auto(species) and not isinstance(species, str):
        e.append("reference.species_string must be a string, or 'auto'")
    structure = str(g("reference.structure", "") or "")
    if is_auto(structure):
        structure = "auto"
    if derives_polymerase and structure.upper().startswith("TODO"):
        e.append("reference.structure is required: with species_string 'auto' the "
                 "reference polymerase is the one most similar to that structure "
                 "(or set species_string / rdrp_accession)")
    min_identity = g("reference.min_structure_identity", None)
    if min_identity is not None and not (
            isinstance(min_identity, (int, float)) and not isinstance(min_identity, bool)
            and 0 < min_identity <= 1):
        e.append("reference.min_structure_identity must be a fraction in (0, 1]")

    sanity = g("reference.sanity_check", None)
    if is_auto(sanity):
        pass        # chosen in step 002 against the reference polymerase
    elif not isinstance(sanity, Mapping):
        e.append("reference.sanity_check must be a mapping {resnum: N, residue: X}")
    else:
        if not isinstance(sanity.get("resnum"), int):
            e.append("reference.sanity_check.resnum must be an integer")
        residue = sanity.get("residue")
        if not (isinstance(residue, str) and len(residue) == 1):
            e.append("reference.sanity_check.residue must be a single-letter amino acid")

    # -- polyprotein extraction (optional) ---------------------------------
    if g("taxon.polyprotein_extraction", None) is not None:
        block = g("taxon.polyprotein_extraction")
        if not isinstance(block, Mapping):
            e.append("taxon.polyprotein_extraction must be a mapping")
        else:
            from .reference_build import ExtractionSettings
            try:
                settings = ExtractionSettings.from_config(config)
                if settings is not None:
                    _check_range(e, settings.length_range,
                                 "taxon.polyprotein_extraction.length_range")
            except ConfigError as exc:
                e.append(str(exc))
            except (TypeError, ValueError) as exc:
                e.append(f"taxon.polyprotein_extraction is malformed: {exc}")

    # -- PalmDB taxonomy cross-check (optional) ---------------------------
    if g("taxon.palmdb_filter.taxonomy_tsv", None):
        from .palmdb_taxonomy import CHECK_MODES, RANKS, normalise_mode
        check_mode = normalise_mode(g("taxon.palmdb_filter.taxonomy_check", "warn"))
        if check_mode not in CHECK_MODES:
            e.append(f"taxon.palmdb_filter.taxonomy_check {check_mode!r} must be "
                     f"one of {sorted(CHECK_MODES)}")
        check_rank = g("taxon.palmdb_filter.taxonomy_rank", "family")
        if check_rank not in RANKS:
            e.append(f"taxon.palmdb_filter.taxonomy_rank {check_rank!r} must be "
                     f"one of {list(RANKS)}")

    # -- complex / partners ------------------------------------------------
    layout = g("complex.layout", "same_polyprotein")
    if layout not in VALID_LAYOUTS:
        e.append(f"complex.layout {layout!r} must be one of {sorted(VALID_LAYOUTS)}")

    partners = g("complex.partners", []) or []
    if layout == "monomeric" and partners:
        e.append(
            f"complex.layout is 'monomeric' but {len(partners)} partner(s) are "
            "configured. Either clear complex.partners or pick a layout that "
            "says where they live (same_polyprotein, segmented, separate_genes)."
        )
    if not isinstance(partners, list):
        e.append("complex.partners must be a list (use [] for a monomeric polymerase)")
    else:
        names = set()
        for i, partner in enumerate(partners):
            where = f"complex.partners[{i}]"
            if not isinstance(partner, Mapping):
                e.append(f"{where} must be a mapping")
                continue
            name = partner.get("name")
            if not name:
                e.append(f"{where}.name is required")
            elif name in names:
                e.append(f"{where}.name {name!r} is duplicated")
            else:
                names.add(name)
            copies = partner.get("copies", 1)
            if not isinstance(copies, int) or isinstance(copies, bool) or copies < 1:
                e.append(f"{where}.copies must be a positive integer")
            retrieval = partner.get("retrieval", "mmseqs2")
            if retrieval not in VALID_ENGINES:
                e.append(f"{where}.retrieval {retrieval!r} must be one of {sorted(VALID_ENGINES)}")
            if not partner.get("query_fasta") and not partner.get("query_chain"):
                e.append(f"{where} needs query_fasta (a FASTA you supply) or "
                         "query_chain (a chain of reference.structure): each "
                         "partner is searched with its own query sequence")
            if partner.get("query_fasta") and partner.get("query_chain"):
                e.append(f"{where}: give query_fasta or query_chain, not both")
            _check_range(e, partner.get("length_range"), f"{where}.length_range")
            for key in ("require_annotation_any", "exclude_annotation_any"):
                words = partner.get(key)
                if words is not None and (
                        not isinstance(words, list)
                        or any(not isinstance(w, str) for w in words)):
                    e.append(f"{where}.{key} must be a list of strings")
            if layout in PAIRED_BY_ORGANISM:
                pair_by = partner.get("pair_by", ["organism", "strain", "taxid"])
                if not isinstance(pair_by, list) or not pair_by:
                    e.append(f"{where}.pair_by must be a non-empty list for a segmented "
                             "genome (partners sit on different accessions)")
                else:
                    unknown = [f for f in pair_by if f not in VALID_PAIR_BY]
                    if unknown:
                        e.append(f"{where}.pair_by has unknown field(s) {unknown}; "
                                 f"valid: {sorted(VALID_PAIR_BY)}. An unknown name "
                                 "is silently ignored when pairing, so a typo "
                                 "would quietly lose partners.")

    # -- search ------------------------------------------------------------
    engine = g("search.engine", "mmseqs2")
    if engine not in VALID_ENGINES:
        e.append(f"search.engine {engine!r} must be one of {sorted(VALID_ENGINES)}")
    if engine == "mmseqs2" and partners and not g("search.database", None):
        e.append("search.database is required for the mmseqs2 engine when "
                 "complex.partners is set, because partner retrieval searches it "
                 "(build it with scripts/build_database.py). A family without "
                 "partners needs no database.")
    if g("search.ncbi_query", None) and not g("search.database", None):
        e.append("search.ncbi_query builds the search database, so it needs "
                 "search.database to say where it goes")

    # -- hit selection -----------------------------------------------------
    for key in ("min_identity_pct", "min_query_coverage_pct"):
        value = g(f"hit_selection.{key}", None)
        if value is not None and not (_is_number(value) and 0 <= value <= 100):
            e.append(f"hit_selection.{key} must be a percentage in 0..100")
    _check_range(e, g("hit_selection.length_range", None), "hit_selection.length_range")
    extract = g("hit_selection.extract_aligned_region", False)
    if not isinstance(extract, bool):
        e.append("hit_selection.extract_aligned_region must be true or false")
    margin = g("hit_selection.region_margin", 0)
    if not (isinstance(margin, int) and not isinstance(margin, bool) and margin >= 0):
        e.append("hit_selection.region_margin must be a non-negative integer")
    source_query = g("search.ncbi_query", None)
    if source_query is not None and not (isinstance(source_query, str) and source_query.strip()):
        e.append("search.ncbi_query must be a non-empty string when set")
    dedupe_by = g("hit_selection.dedupe.by", "taxid")
    if dedupe_by not in VALID_DEDUPE_BY:
        e.append(f"hit_selection.dedupe.by {dedupe_by!r} must be one of {sorted(VALID_DEDUPE_BY)}")
    dedupe_keep = g("hit_selection.dedupe.keep", "longest")
    if dedupe_keep not in VALID_DEDUPE_KEEP:
        e.append(f"hit_selection.dedupe.keep {dedupe_keep!r} must be one of "
                 f"{sorted(VALID_DEDUPE_KEEP)}")
    threshold = g("hit_selection.dedupe.identity_threshold", 0.98)
    if not (_is_number(threshold) and 0 < threshold <= 1):
        e.append("hit_selection.dedupe.identity_threshold must be a fraction in (0, 1]")

    # -- pockets -----------------------------------------------------------
    detectors = g("pockets.detectors", [])
    if not detectors:
        e.append("pockets.detectors must list at least one detector")
    else:
        unknown = set(detectors) - VALID_DETECTORS
        if unknown:
            e.append(f"pockets.detectors has unknown entries {sorted(unknown)}; "
                     f"known: {sorted(VALID_DETECTORS)}")
    overlap = g("pockets.consensus_min_overlap", 0.3)
    if not (_is_number(overlap) and 0 <= overlap <= 1):
        e.append("pockets.consensus_min_overlap must be a fraction in 0..1")
    probability = g("pockets.min_probability", 0.3)
    if not (_is_number(probability) and 0 <= probability <= 1):
        e.append("pockets.min_probability must be a fraction in 0..1")

    # -- conservation ------------------------------------------------------
    aligner = g("conservation.aligner", "mafft")
    if aligner not in VALID_ALIGNERS:
        e.append(f"conservation.aligner {aligner!r} must be one of {sorted(VALID_ALIGNERS)}")
    denominator = g("conservation.coverage_denominator", "fixed")
    if denominator not in VALID_DENOMINATORS:
        e.append(f"conservation.coverage_denominator {denominator!r} must be one of "
                 f"{sorted(VALID_DENOMINATORS)}")

    # -- ranking -----------------------------------------------------------
    import re as _re
    for key in ("min_rdrp_pct", "min_palm_pct", "min_avg_conservation"):
        value = g(f"ranking.{key}", None)
        if isinstance(value, str):
            match = _re.match(r"^p(\d{1,3}(?:\.\d+)?)$", value.strip(), _re.I)
            if not match:
                e.append(f"ranking.{key} {value!r} must be a number or a "
                         "percentile like 'p85'")
            elif not 0 <= float(match.group(1)) <= 100:
                e.append(f"ranking.{key} {value!r}: percentile must be p0..p100")
        elif value is not None and not _is_number(value):
            e.append(f"ranking.{key} must be a number or a percentile like 'p85'")

    weights = g("ranking.weights", {})
    if not isinstance(weights, Mapping) or not weights:
        e.append("ranking.weights must be a non-empty mapping")
    else:
        for key, value in weights.items():
            if not _is_number(value) or value < 0:
                e.append(f"ranking.weights.{key} must be a non-negative number")
        if sum(float(v) for v in weights.values() if _is_number(v)) <= 0:
            e.append("ranking.weights must not sum to zero")

    # -- frustration -------------------------------------------------------
    for key in ("min_identity_pct", "min_highly_frustrated_pct", "min_coverage_pct"):
        value = g(f"frustration.{key}", None)
        if value is not None and not (_is_number(value) and 0 <= value <= 100):
            e.append(f"frustration.{key} must be a percentage in 0..100")

    models = g("pockets.models", "rank_001")
    if models not in ("rank_001", "all"):
        e.append(f"pockets.models {models!r} must be 'rank_001' (the top-ranked "
                 "ColabFold model of each sequence) or 'all'")

    # -- external tool boundary -------------------------------------------
    for tool in ("colabfold", "fpocket", "p2rank", "frustraiseq"):
        mode = g(f"external.{tool}.mode", "run")
        if mode not in VALID_MODES:
            e.append(f"external.{tool}.mode {mode!r} must be one of {sorted(VALID_MODES)}")
        elif mode == "import" and not g(f"external.{tool}.results_dir", None):
            e.append(f"external.{tool}.results_dir is required when mode is 'import'")
        elif mode == "remote":
            if not g(f"external.{tool}.host", None):
                e.append(f"external.{tool}.host is required when mode is 'remote' "
                         "(an SSH host as named in ~/.ssh/config)")
            gpus = g(f"external.{tool}.gpus", None)
            if gpus is not None and (not isinstance(gpus, list) or not all(
                    isinstance(x, int) and not isinstance(x, bool) and x >= 0 for x in gpus)):
                e.append(f"external.{tool}.gpus must be a list of GPU indices, e.g. [2, 3]")
        split_msa = g(f"external.{tool}.split_msa", None)
        if split_msa is not None and not isinstance(split_msa, bool):
            e.append(f"external.{tool}.split_msa must be true or false "
                     f"(got {split_msa!r})")
        msa_args = g(f"external.{tool}.msa_args", None)
        if msa_args is not None and not isinstance(msa_args, list):
            e.append(f"external.{tool}.msa_args must be a list of flags, "
                     'e.g. ["--pair-mode", "unpaired_paired"]')
        workers = g(f"external.{tool}.workers", None)
        if workers is not None and (not isinstance(workers, int)
                                    or isinstance(workers, bool) or workers < 0):
            e.append(f"external.{tool}.workers must be a non-negative integer "
                     "(0 means one worker per listed GPU)")

    if e:
        bullet = "\n  - ".join(e)
        source = f" ({config.source})" if config.source else ""
        raise ConfigError(f"{len(e)} problem(s) in the configuration{source}:\n  - {bullet}")


def load_config(path, *, overrides: Optional[Mapping] = None, validate_config: bool = True) -> Config:
    path = Path(path)
    if not path.exists():
        raise ConfigError(f"config file not found: {path}")
    try:
        data = yaml.safe_load(path.read_text()) or {}
    except yaml.YAMLError as exc:
        raise ConfigError(f"{path} is not valid YAML: {exc}") from exc
    if not isinstance(data, Mapping):
        raise ConfigError(f"{path} must contain a YAML mapping at the top level")
    merged = _deep_merge(DEFAULTS, data)
    if overrides:
        merged = _deep_merge(merged, overrides)
    config = Config(merged, source=path)
    if validate_config:
        validate(config)
    return config
