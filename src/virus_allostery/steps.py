"""The step registry.

One place that knows the order, the module name and the output directory name
of every step.  The driver, the path helper and the manifest all read it, so a
new step is added here and nowhere else.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional

from .errors import PipelineError


@dataclass(frozen=True)
class StepSpec:
    number: int
    slug: str
    module: str
    title: str
    #: when set, the step is skipped if the predicate holds for the config
    skip_when: Optional[str] = None

    @property
    def dirname(self) -> str:
        return f"s{self.number:03d}_{self.slug}"

    @property
    def label(self) -> str:
        return f"s{self.number:03d}"


STEPS: List[StepSpec] = [
    StepSpec(1, "palmcore", "s001_palmcore",
             "Palmcore sequences from PalmDB, filtered to the target taxon"),
    StepSpec(2, "rdrp", "s002_rdrp",
             "Full-length polymerase sequences matched to each palmcore"),
    # Steps 3-5 exist only to find the record each polymerase came from, so
    # that step 6 can look for partners inside it. Nothing else reads their
    # output, so a family without partners skips them -- along with the database
    # build and the risk of an abort that serves no purpose.
    StepSpec(3, "query_fasta", "s003_query_fasta",
             "Per-accession query FASTA for the homology search",
             skip_when="no_partners"),
    StepSpec(4, "search", "s004_search",
             "Homology search against the pinned local database",
             skip_when="no_partners"),
    StepSpec(5, "select_hits", "s005_select_hits",
             "Deterministic hit selection with an auditable rejection log",
             skip_when="no_partners"),
    StepSpec(6, "partners", "s006_partners",
             "Partner subunit retrieval, one search per configured partner",
             skip_when="no_partners"),
    StepSpec(7, "complex_fasta", "s007_complex_fasta",
             "Build the ColabFold input FASTA"),
    StepSpec(8, "parse_pockets", "s008_parse_pockets",
             "Parse pocket residues from fpocket and P2Rank"),
    StepSpec(9, "align", "s009_align",
             "Align palmcore to its full-length polymerase, derive residue mapping"),
    StepSpec(10, "consensus", "s010_consensus",
             "Consensus pockets (fpocket n P2Rank)"),
    StepSpec(11, "conserved", "s011_conserved",
             "Conserved pocket residues"),
    StepSpec(12, "rank_pockets", "s012_rank_pockets",
             "Final filtering and ranking of pocket regions"),
    # FrustrAI-Seq is run outside this pipeline and there is nothing to download, so
    # the step runs when its CSV is present and is skipped, loudly, when it is not.
    StepSpec(13, "frustration", "s013_frustration",
             "Frustration x conservation, merged into the ranked pockets",
             skip_when="no_frustration_csv"),
]

STEPS_BY_NUMBER: Dict[int, StepSpec] = {s.number: s for s in STEPS}

FIRST_STEP = STEPS[0].number
LAST_STEP = STEPS[-1].number


def step_by_number(number: int) -> StepSpec:
    try:
        return STEPS_BY_NUMBER[number]
    except KeyError:
        known = ", ".join(str(s.number) for s in STEPS)
        raise PipelineError(f"no such step: {number} (known steps: {known})") from None


def should_skip(spec: StepSpec, config, paths=None) -> Optional[str]:
    """Return a human-readable reason to skip this step, or None.

    ``paths`` is needed only for the rules that look at files; without it those
    steps are assumed to run.
    """
    if spec.skip_when == "no_partners":
        partners = config.get("complex.partners", []) or []
        if not partners:
            if spec.number == 6:
                return "config declares no partners (monomeric polymerase)"
            return ("config declares no partners; this step only feeds "
                    "partner retrieval (step 006)")
    if spec.skip_when == "no_frustration_csv" and paths is not None:
        import shutil
        configured = config.get("frustration.csv", None)
        if config.get("frustration.required", False):
            return None                     # run it, and fail loudly if nothing is there
        if configured and paths.resolve(configured).exists():
            return None                     # a table is already on disk
        mode = config.tool_mode("frustraiseq")
        if mode != "run" or shutil.which("frustraiseq"):
            return None                     # step 013 can predict one itself
        return ("no frustration table" + (f" at {configured}" if configured else "")
                + " and frustraiseq is not installed, so none can be predicted: "
                  "the ranking from step 012 is final. Install FrustrAI-Seq, or "
                  "set external.frustraiseq.mode to 'remote' with a GPU host, "
                  "then re-run with --from 13.")
    return None
