"""Fetch everything a run needs, so the run itself needs no hand-prepared input.

``prepare`` looks at a config and lists what is missing -- reference data,
PalmDB palmcores, the NCBI polymerase set and search database, the reference
structure, tools -- then fetches it in order. Each item is skipped when already
there, so running it twice does nothing the second time.

Heavy fetches reuse the scripts (``fetch_serratus_trees``, ``fetch_palmdb``,
``build_database``) as subprocesses: they are the tested entry points and print
their own progress. Nothing here is downloaded without being listed first, with
its size, and ``dry_run`` lists and stops.

A few things cannot be fetched and are reported as such: a missing tool with an
install command, and the FrustrAI-Seq CSV, which is produced outside this pipeline.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tarfile
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, List, Optional

from .errors import PipelineError
from .util import ensure_dir, get_logger

log = get_logger("prepare")

P2RANK_API = "https://api.github.com/repos/rdk/p2rank/releases/latest"
MIN_JAVA = 17

DONE, MISSING, FAILED, MANUAL, SKIPPED = "ok", "missing", "failed", "manual", "skipped"


@dataclass
class Task:
    name: str
    what: str
    done: Callable[[], bool]
    run: Optional[Callable[[], None]] = None
    size: str = ""
    needs_email: bool = False
    #: shown when the item is missing and cannot be fetched here
    manual: str = ""
    #: a missing optional item is reported, not an error
    optional: bool = False


@dataclass
class PrepareReport:
    rows: List[dict] = field(default_factory=list)

    @property
    def blocked(self) -> List[dict]:
        return [r for r in self.rows if r["status"] in (MANUAL, FAILED) and not r["optional"]]

    def render(self) -> str:
        width = max((len(r["name"]) for r in self.rows), default=10)
        lines = []
        for r in self.rows:
            extra = f"  {r['note']}" if r["note"] else ""
            lines.append(f"  {r['status']:<8} {r['name']:<{width}}  {r['what']}{extra}")
        return "\n".join(lines)


# --------------------------------------------------------------------------
# tools
# --------------------------------------------------------------------------


def tools_bin(project_root: Path) -> Path:
    return Path(project_root) / "tools" / "bin"


def add_tools_to_path(project_root: Path) -> None:
    """Put ``<project>/tools/bin`` on PATH so tools installed by prepare are found."""
    directory = tools_bin(project_root)
    if directory.is_dir() and str(directory) not in os.environ.get("PATH", ""):
        os.environ["PATH"] = f"{directory}{os.pathsep}{os.environ.get('PATH', '')}"


def java_major() -> Optional[int]:
    java = shutil.which("java")
    if not java:
        return None
    result = subprocess.run([java, "-version"], capture_output=True, text=True)
    text = (result.stderr or result.stdout)
    import re
    match = re.search(r'version "(\d+)(?:\.(\d+))?', text)
    if not match:
        return None
    major = int(match.group(1))
    return int(match.group(2) or 0) if major == 1 else major


def _safe_extract(archive: tarfile.TarFile, destination: Path) -> None:
    """Extract, refusing any member that would land outside ``destination``."""
    root = Path(destination).resolve()
    for member in archive.getmembers():
        if not (root / member.name).resolve().is_relative_to(root):
            raise PipelineError(f"refusing to unpack {member.name!r}: it escapes {root}")
        if member.issym() or member.islnk():
            if not (root / Path(member.name).parent / member.linkname).resolve().is_relative_to(root):
                raise PipelineError(f"refusing to unpack link {member.name!r}")
    archive.extractall(root)


def install_p2rank(project_root: Path, opener=urllib.request.urlopen) -> Path:
    """Install the latest P2Rank release into ``tools/`` and link ``prank``.

    Source: the official ``rdk/p2rank`` GitHub release. Needs Java >= 17.
    """
    major = java_major()
    if major is None or major < MIN_JAVA:
        raise PipelineError(
            f"P2Rank needs Java {MIN_JAVA} or newer"
            + (f" (found Java {major})" if major else " (java not found)")
            + ". Install it, e.g. `conda install -c conda-forge openjdk=17`.")
    with opener(P2RANK_API, timeout=30) as response:
        release = json.load(response)
    asset = next((a for a in release.get("assets", [])
                  if a["name"].startswith("p2rank_") and a["name"].endswith(".tar.gz")), None)
    if asset is None:
        raise PipelineError(f"no p2rank tarball in release {release.get('tag_name')}")
    tools = ensure_dir(Path(project_root) / "tools")
    target = tools / asset["name"]
    log.info("downloading %s (%.0f MB) from %s", asset["name"], asset["size"] / 1e6,
             asset["browser_download_url"])
    with opener(asset["browser_download_url"], timeout=120) as response, open(target, "wb") as out:
        shutil.copyfileobj(response, out)
    with tarfile.open(target) as archive:
        top = archive.getnames()[0].split("/")[0]
        _safe_extract(archive, tools)
    target.unlink()
    binary = tools / top / "prank"
    if not binary.exists():
        raise PipelineError(f"{binary} not found after unpacking {asset['name']}")
    binary.chmod(binary.stat().st_mode | 0o111)
    link_prank(project_root, binary)
    add_tools_to_path(project_root)
    return binary


def link_prank(project_root: Path, binary: Path) -> Path:
    """Put ``prank`` on PATH as a wrapper, not a symlink.

    P2Rank's own launcher works out where it is installed with
    ``dirname "${BASH_SOURCE[0]}"`` and loads its jars from there. Through a
    symlink that resolves to the symlink's own directory, so it looks for
    ``tools/bin/bin/p2rank.jar`` and dies with ``ClassNotFoundException``. A
    wrapper that execs the real path leaves ``BASH_SOURCE`` pointing at the real
    script, which is what P2Rank needs.
    """
    wrapper = ensure_dir(tools_bin(project_root)) / "prank"
    if wrapper.is_symlink() or wrapper.exists():
        wrapper.unlink()
    wrapper.write_text("#!/bin/sh\n"
                       f'exec "{binary.resolve()}" "$@"\n')
    wrapper.chmod(0o755)
    return wrapper


def ssh_reachable(host: str) -> bool:
    try:
        result = subprocess.run(["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=15",
                                 host, "true"], capture_output=True, timeout=45)
    except (OSError, subprocess.TimeoutExpired):
        return False
    return result.returncode == 0


# --------------------------------------------------------------------------
# the task list
# --------------------------------------------------------------------------

INSTALL_HINT = {
    "mmseqs": "conda install -c conda-forge -c bioconda mmseqs2",
    "mafft": "conda install -c conda-forge -c bioconda mafft",
    "fpocket": "conda install -c conda-forge -c bioconda fpocket",
}


def make_email_getter(email) -> Callable[[], Optional[str]]:
    """A string, a callable (asked at most once, and only if needed), or nothing."""
    cache: dict = {}

    def get() -> Optional[str]:
        if "value" not in cache:
            cache["value"] = email() if callable(email) else email
        return cache["value"]
    return get


def build_tasks(config, paths, *, email=None,
                runner: Optional[Callable[[List[str]], None]] = None) -> List[Task]:
    root = paths.project_root
    scripts = Path(__file__).resolve().parent.parent.parent / "scripts"
    py = sys.executable

    def call(script: str, *args: str) -> None:
        cmd = [py, str(scripts / script), *args]
        if runner:
            runner(cmd)
            return
        log.info("$ %s", " ".join(cmd))
        result = subprocess.run(cmd, cwd=root)
        if result.returncode != 0:
            raise PipelineError(f"{script} failed (exit {result.returncode})")

    get_email = make_email_getter(email)

    def email_args() -> List[str]:
        address = get_email()
        return ["--email", address] if address else []

    cfg = str(config.source)
    tasks: List[Task] = []

    # -- reference data ----------------------------------------------------
    msa = config.get("taxon.palmdb_filter.serratus_msa", None)
    if msa:
        clade = Path(str(msa)).stem
        tasks.append(Task(
            "serratus_alignment", f"Serratus alignment for {clade}",
            done=lambda: paths.resolve(msa).exists(),
            run=lambda: call("fetch_serratus_trees.py"), size="27 MB"))
    labels = config.get("taxon.palmdb_filter.label_sotu_tsv", None)
    if labels:
        tasks.append(Task(
            "palmdb_labels", "PalmDB source-to-sOTU table",
            done=lambda: paths.resolve(labels).exists(),
            run=lambda: call("fetch_palmdb.py"), size="196 MB"))
    palmcores = config.get("taxon.palmdb_filter.palmcore_fasta", None)
    if palmcores:
        tasks.append(Task(
            "palmcores", "palmcores for the family (streamed from PalmDB)",
            done=lambda: paths.resolve(palmcores).exists(),
            run=lambda: call("fetch_palmdb.py", "--palmcores", "--config", cfg),
            size="4.9 GB streamed, kept: a few MB"))

    # -- the reference structure -------------------------------------------
    from .reference_resolve import is_auto
    if is_auto(config.get("reference.structure", None)):
        from .structure_pick import effective_structure, structure_file
        tasks.append(Task(
            "reference_structure", "best-resolved PDB chain of the family",
            done=lambda: structure_file(paths).exists(),
            run=lambda: effective_structure(config, paths)))

    # -- NCBI sequences and the search database ----------------------------
    reference_fasta = config.get("taxon.reference_fasta", None)
    database = config.get("search.database", None)
    if reference_fasta:
        def ncbi_done() -> bool:
            if not paths.resolve(reference_fasta).exists():
                return False
            return not database or Path(str(paths.resolve(database)) + ".dbtype").exists()
        tasks.append(Task(
            "ncbi_sequences",
            "polymerase set from NCBI" + (" and the search database" if database else ""),
            done=ncbi_done, run=lambda: call("build_database.py", "--config", cfg, *email_args()),
            needs_email=True, size="sampled by genus when large"))

    # -- partner query FASTAs ----------------------------------------------
    files = [p["query_fasta"] for p in config.partners if p.get("query_fasta")]
    if files:
        tasks.append(Task(
            "partner_queries", "query sequences for each partner subunit",
            done=lambda: all(paths.resolve(f).exists() for f in files),
            run=lambda: call("fetch_partner_queries.py", "--config", cfg, *email_args()),
            needs_email=True))

    # -- tools ---------------------------------------------------------------
    def tool(name: str, why: str, installer: Optional[Callable[[], None]] = None) -> None:
        tasks.append(Task(
            f"tool:{name}", why, done=lambda n=name: shutil.which(n) is not None,
            run=installer, manual=INSTALL_HINT.get(name, f"install {name} and put it on PATH")))

    if config.get("search.engine", "mmseqs2") == "mmseqs2":
        tool("mmseqs", "MMseqs2 (homology search)")
    tool("mafft", "MAFFT (alignment)")
    if config.tool_mode("fpocket") == "run":
        tool("fpocket", "fpocket (pocket detection)")
    if config.tool_mode("p2rank") == "run":
        tool("prank", "P2Rank (pocket detection), 276 MB from github.com/rdk/p2rank",
             installer=lambda: install_p2rank(root))
        tasks[-1].size = "276 MB"
        tasks[-1].manual = (f"install Java {MIN_JAVA}+ and run prepare again, or install "
                            "P2Rank from https://github.com/rdk/p2rank and put `prank` on PATH")
    if config.tool_mode("colabfold") == "run":
        tool("colabfold_batch", "ColabFold (local GPU)")
        tasks[-1].manual = ("install ColabFold, or set external.colabfold.mode to 'remote' "
                            "with a GPU host")
    if config.tool_mode("colabfold") == "remote":
        host = str(config.get("external.colabfold.host", ""))
        tasks.append(Task(
            f"ssh:{host}", "GPU host reachable over SSH without a password",
            done=lambda: ssh_reachable(host),
            manual=f"make `ssh {host}` work without a password prompt (a key, set up in ~/.ssh/config)"))

    # -- frustration: predicted by step 013 itself when the tool is there ---
    csv = config.get("frustration.csv", None)
    if csv and not paths.resolve(csv).exists():
        if config.tool_mode("frustraiseq") == "run":
            tool("frustraiseq", "FrustrAI-Seq (per-residue frustration, step 013)")
            tasks[-1].optional = True
            tasks[-1].manual = (
                "pip install from github.com/leuschjanphilipp/FrustrAI-Seq (it needs "
                "a GPU and downloads a 2.4 GB model), or set "
                "external.frustraiseq.mode to 'remote' with a GPU host. Without it "
                "step 013 is skipped and the step 012 ranking is the result")
        else:
            tasks.append(Task(
                "frustration_table", "per-residue frustration, predicted by step 013",
                done=lambda: False, optional=True,
                manual=f"will be predicted with FrustrAI-Seq "
                       f"(external.frustraiseq.mode: {config.tool_mode('frustraiseq')}) "
                       f"and written to {csv}"))
    return tasks


def prepare(config, paths, *, email=None, dry_run: bool = False,
            runner: Optional[Callable[[List[str]], None]] = None) -> PrepareReport:
    """Fetch what is missing, in order. Stops at the first required failure."""
    add_tools_to_path(paths.project_root)
    report = PrepareReport()
    get_email = make_email_getter(email)
    for task in build_tasks(config, paths, email=get_email, runner=runner):
        row = {"name": task.name, "what": task.what, "optional": task.optional, "note": ""}
        report.rows.append(row)
        if task.done():
            row["status"] = DONE
            continue
        if task.run is None:
            row.update(status=MANUAL, note=task.manual)
            continue
        if dry_run:
            row.update(status=MISSING, note=f"would fetch ({task.size})" if task.size else "would fetch")
            continue
        if task.needs_email and not get_email():
            row.update(status=MANUAL,
                       note="needs a contact email for NCBI: pass --email or run in a terminal")
            continue
        log.info("fetching %s%s", task.name, f" ({task.size})" if task.size else "")
        try:
            task.run()
        except PipelineError as exc:
            row.update(status=FAILED, note=str(exc).splitlines()[0])
            break
        row["status"] = DONE if task.done() else FAILED
        if row["status"] == FAILED:
            row["note"] = "finished but the result is still missing"
            break
    return report
