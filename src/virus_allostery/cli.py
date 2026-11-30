"""The driver: one command runs the whole pipeline.

Exit codes
----------
0   every requested step completed
1   a step failed
3   the run stopped cleanly waiting on work that happens elsewhere
    (ColabFold on the GPU box, fpocket/P2Rank results to import).
    Re-run with ``--resume`` once the results are in place.
"""

from __future__ import annotations

import argparse
import importlib
import logging
import os
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List, Optional, Sequence

from .config import load_config
from .errors import ConfigError, PipelineError, PipelineStop
from .manifest import Manifest, StepRecord, build_record, inputs_digest
from .stepbase import StepPlan, as_result, collect_tool_versions, paths_for
from .steps import FIRST_STEP, LAST_STEP, STEPS, StepSpec, should_skip, step_by_number
from .util import configure_logging, get_logger, stable_hash

log = get_logger("driver")

EXIT_OK = 0
EXIT_FAILED = 1
EXIT_STOPPED = 3


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="allopalm",
        description="Find conserved, druggable, allosterically-coupled pockets "
                    "on a viral RNA-dependent RNA polymerase family.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "examples:\n"
            "  python run_pipeline.py --config config/coronaviridae.yaml\n"
            "  python run_pipeline.py --config config/coronaviridae.yaml --resume\n"
            "  python run_pipeline.py --config config/coronaviridae.yaml --from 10 --to 13\n"
            "  python run_pipeline.py --config config/coronaviridae.yaml --dry-run\n"
        ),
    )
    parser.add_argument("--family", default=None,
                        help="a viral family, e.g. Caliciviridae. Writes config/<family>.yaml "
                             "if absent, fetches what the run needs, then runs: this and "
                             "(for the GPU step) --gpu-host are all that is needed")
    parser.add_argument("--config", type=Path,
                        help="pipeline config YAML (or give --family)")
    parser.add_argument("--prepare", action="store_true",
                        help="fetch missing data and tools before running (implied by --family)")
    parser.add_argument("--prepare-only", action="store_true",
                        help="fetch what is missing, report, and stop")
    parser.add_argument("--email", default=os.environ.get("NCBI_EMAIL"),
                        help="contact address for NCBI (or NCBI_EMAIL); asked for in a "
                             "terminal if a fetch needs it and none is given")
    parser.add_argument("--gpu-host", default=None, metavar="SSH_HOST",
                        help="run ColabFold on this SSH host (as in ~/.ssh/config) instead "
                             "of stopping for you to do it")
    parser.add_argument("--gpus", default=None, metavar="N,N,...",
                        help="GPU indices ColabFold may use, e.g. 2,3,4. One worker runs "
                             "on each, side by side (default: the least-loaded GPU)")
    parser.add_argument("--workers", type=int, default=None, metavar="N",
                        help="how many GPUs to fold on at once (default: as many as "
                             "--gpus lists)")
    parser.add_argument("--from", dest="from_step", type=int, default=FIRST_STEP,
                        metavar="N", help=f"first step to run (default {FIRST_STEP})")
    parser.add_argument("--to", dest="to_step", type=int, default=LAST_STEP,
                        metavar="N", help=f"last step to run (default {LAST_STEP})")
    parser.add_argument("--resume", action="store_true",
                        help="skip steps whose outputs exist and whose inputs "
                             "and parameters are unchanged")
    parser.add_argument("--dry-run", action="store_true",
                        help="print what would run and touch nothing")
    parser.add_argument("--force", type=int, action="append", default=[], metavar="N",
                        help="rerun step N even if cached (repeatable)")
    parser.add_argument("--run-name", default=None,
                        help="override run_name from the config")
    parser.add_argument("--project-root", default=None, type=Path,
                        help="root that relative config paths resolve against")
    parser.add_argument("--list-steps", action="store_true",
                        help="print the step registry and exit")
    parser.add_argument("-v", "--verbose", action="store_true")
    return parser


def _selected_steps(from_step: int, to_step: int) -> List[StepSpec]:
    if from_step > to_step:
        raise PipelineError(f"--from {from_step} is after --to {to_step}")
    step_by_number(from_step)
    step_by_number(to_step)
    return [s for s in STEPS if from_step <= s.number <= to_step]


def _print_steps() -> None:
    width = max(len(s.dirname) for s in STEPS)
    print("step  directory".ljust(width + 8) + "  description")
    for spec in STEPS:
        print(f"{spec.number:>4}  {spec.dirname.ljust(width)}  {spec.title}")


def _load_step_module(spec: StepSpec):
    try:
        return importlib.import_module(f"virus_allostery.{spec.module}")
    except ImportError as exc:
        raise PipelineError(
            f"cannot import step module virus_allostery.{spec.module}: {exc}"
        ) from exc


def _plan_for(module, spec: StepSpec, config, paths) -> StepPlan:
    plan_fn = getattr(module, "plan", None)
    if plan_fn is None:
        # A step without a plan cannot be cached; it always runs.
        return StepPlan(parameters={"_no_plan": True, "_at": time.time()})
    plan = plan_fn(config, paths)
    if not isinstance(plan, StepPlan):
        raise PipelineError(f"{spec.module}.plan returned {type(plan).__name__}, "
                            "expected StepPlan")
    return plan


def _overrides(args: argparse.Namespace) -> Optional[dict]:
    overrides: dict = {}
    if args.run_name:
        overrides["run_name"] = args.run_name
    colabfold: dict = {}
    if args.gpu_host:
        colabfold.update(mode="remote", host=args.gpu_host)
    elif args.gpus or args.workers:
        # Naming GPUs without a host means "fold here, on these". Without this
        # the config's own mode stands, and a scaffolded config says 'submit',
        # so the run stopped at step 007 instead of using the GPUs it was given.
        colabfold["mode"] = "run"
    if args.gpus:
        try:
            colabfold["gpus"] = [int(g) for g in str(args.gpus).split(",") if g.strip()]
        except ValueError:
            raise PipelineError(f"--gpus must be a comma-separated list of integers, "
                                f"got {args.gpus!r}") from None
    if args.workers is not None:
        if args.workers < 1:
            raise PipelineError(f"--workers must be at least 1, got {args.workers}")
        colabfold["workers"] = args.workers
    if colabfold:
        overrides["external"] = {"colabfold": colabfold}
    return overrides or None


def _config_for_family(args: argparse.Namespace) -> Path:
    """``config/<family>.yaml`` under the project root, written if it is not there."""
    from .family_presets import get_preset
    from .scaffold import main as scaffold

    preset = get_preset(args.family)
    root = Path(args.project_root) if args.project_root else Path.cwd()
    path = root / "config" / f"{preset.name.lower()}.yaml"
    if path.exists():
        print(f"using {path}")
        return path
    code = scaffold(["--family", args.family, "--out", str(path),
                     "--serratus-dir", str(root / "data" / "serratus")])
    if code != 0 or not path.exists():
        raise PipelineError(f"could not write a config for {args.family}")
    return path


def _prepare(config, paths, args) -> int:
    from .ncbi import resolve_email
    from .prepare import prepare

    report = prepare(config, paths, email=(args.email or (lambda: resolve_email())),
                     dry_run=args.dry_run)
    print("\nprepare:")
    print(report.render())
    print()
    if report.blocked:
        names = ", ".join(r["name"] for r in report.blocked)
        print(f"cannot continue: {names} (see above)", file=sys.stderr)
        return EXIT_FAILED
    return EXIT_OK


def run_pipeline(args: argparse.Namespace) -> int:
    config = load_config(args.config, overrides=_overrides(args))
    paths = paths_for(config, project_root=args.project_root)
    from .prepare import add_tools_to_path
    add_tools_to_path(paths.project_root)

    if not args.dry_run:
        paths.run_dir.mkdir(parents=True, exist_ok=True)
    configure_logging(
        logging.DEBUG if args.verbose else logging.INFO,
        None if args.dry_run else paths.log_path,
    )

    if args.prepare or args.prepare_only or args.family:
        code = _prepare(config, paths, args)
        if code != EXIT_OK or args.prepare_only:
            return code
        if not args.dry_run:
            config = load_config(args.config, overrides=_overrides(args))

    specs = _selected_steps(args.from_step, args.to_step)
    forced = set(args.force or [])
    unknown_force = forced - {s.number for s in STEPS}
    if unknown_force:
        raise PipelineError(f"--force refers to unknown step(s): {sorted(unknown_force)}")

    log.info("run_name      : %s", config.run_name)
    log.info("config        : %s", config.source)
    log.info("results       : %s", paths.run_dir)
    log.info("steps         : %s", ", ".join(s.label for s in specs))
    log.info("mode          : %s", "dry-run" if args.dry_run
             else ("resume" if args.resume else "full"))
    partners = config.partners
    log.info("architecture  : %s, %d partner(s)%s",
             config.get("complex.layout"), len(partners),
             (" [" + ", ".join(f"{p.get('name')} x{p.get('copies', 1)}"
                               for p in partners) + "]") if partners else " (monomeric)")

    manifest = Manifest.load(paths.manifest_path, config.run_name, config.fingerprint())

    for spec in specs:
        reason = should_skip(spec, config, paths)
        if reason:
            log.info("%s %-22s SKIP  %s", spec.label, spec.slug, reason)
            if not args.dry_run:
                manifest.record(StepRecord(
                    step=spec.number, name=spec.dirname, status="skipped",
                    started_at=_now(), finished_at=_now(), message=reason,
                ))
            continue

        module = _load_step_module(spec)
        plan = _plan_for(module, spec, config, paths)
        params_hash = plan.params_hash()
        inputs_hash = inputs_digest(plan.inputs, paths.project_root)

        is_forced = spec.number in forced
        if args.resume and not is_forced and manifest.is_fresh(
            spec.number, params_hash, inputs_hash, paths.project_root
        ):
            log.info("%s %-22s CACHED", spec.label, spec.slug)
            continue

        if args.dry_run:
            why = ("forced" if is_forced else
                   manifest.reason_not_fresh(spec.number, params_hash, inputs_hash)
                   if args.resume else "full run")
            log.info("%s %-22s WOULD RUN (%s)", spec.label, spec.slug, why)
            for path in plan.outputs:
                log.info("        -> %s", paths.rel(path))
            continue

        log.info("%s %-22s RUN   %s", spec.label, spec.slug, spec.title)
        started = _now()
        try:
            result = as_result(module.run(config, paths))
        except PipelineStop as stop:
            manifest.record(build_record(
                spec, status="stopped", started_at=started,
                inputs=plan.inputs, outputs=[p for p in plan.outputs if Path(p).exists()],
                parameters=plan.parameters, tool_versions=collect_tool_versions(plan),
                counts={}, project_root=paths.project_root, message=stop.message,
                params_hash=params_hash, inputs_hash=inputs_hash,
            ))
            print()
            print("=" * 72)
            print(stop.render())
            print("=" * 72)
            return EXIT_STOPPED
        except PipelineError as err:
            manifest.record(build_record(
                spec, status="failed", started_at=started,
                inputs=plan.inputs, outputs=[], parameters=plan.parameters,
                tool_versions=collect_tool_versions(plan), counts={},
                project_root=paths.project_root, message=str(err),
                params_hash=params_hash, inputs_hash=inputs_hash,
            ))
            log.error("%s failed: %s", spec.label, err)
            return EXIT_FAILED

        versions = dict(collect_tool_versions(plan))
        versions.update(result.tool_versions or {})
        parameters = dict(plan.parameters)
        parameters.update(result.parameters or {})
        manifest.record(build_record(
            spec, status="ok", started_at=started,
            inputs=result.inputs or plan.inputs,
            outputs=result.outputs or plan.outputs,
            parameters=parameters, tool_versions=versions,
            counts=result.counts, project_root=paths.project_root,
            message=result.message,
            params_hash=params_hash, inputs_hash=inputs_hash,
        ))
        for key, value in (result.counts or {}).items():
            log.info("        %s: %s", key, value)

    log.info("done. manifest: %s", paths.manifest_path)
    return EXIT_OK


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.list_steps:
        _print_steps()
        return EXIT_OK
    if args.config is None and not args.family:
        parser.error("give --family (or --config)")
    try:
        if args.config is None:
            args.config = _config_for_family(args)
        return run_pipeline(args)
    except ConfigError as err:
        print(f"\nconfiguration error:\n{err}\n", file=sys.stderr)
        return EXIT_FAILED
    except PipelineError as err:
        print(f"\nerror: {err}\n", file=sys.stderr)
        return EXIT_FAILED
    except KeyboardInterrupt:  # pragma: no cover
        print("\ninterrupted", file=sys.stderr)
        return EXIT_FAILED


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
