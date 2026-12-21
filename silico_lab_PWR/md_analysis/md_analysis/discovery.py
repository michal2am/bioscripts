"""Directory, trajectory, and GROMACS stage file discovery for sys1..sysN layouts."""

from __future__ import annotations

import logging
import re
from pathlib import Path

from .config import ReplicaInput, StageFileSet

logger = logging.getLogger(__name__)

PHASE_ORDER: dict[str, int] = {
    "minimization": 0,
    "equilibration": 1,
    "production": 2,
    "other": 3,
}

_MINIM_RE = re.compile(r"(?:^|[_\-.])(step6\.0|minimiz\w*|minim|em)(?:$|[_\-.0-9])", re.IGNORECASE)
_EQUIL_RE = re.compile(
    r"(?:^|[_\-.])(step6\.[1-9]\d*|equil\w*|eq\d*|nvt\d*|npt\d*)(?:$|[_\-.0-9])",
    re.IGNORECASE,
)
_PROD_RE = re.compile(r"(?:^|[_\-.])(step7\w*|prod\w*|md\d*)(?:$|[_\-.0-9])", re.IGNORECASE)


def natural_sort_key(text: str) -> list[int | str]:
    """Return a sort key that orders sys1, sys2, ..., sys9, sys10 naturally."""
    return [int(part) if part.isdigit() else part.lower() for part in re.split(r"(\d+)", text)]


def _is_ignored_file(path: Path) -> bool:
    """Ignore GROMACS backup files (#file.1#) and hidden dotfiles."""
    name = path.name
    return name.startswith(".") or (name.startswith("#") and name.endswith("#"))


def classify_gromacs_stage(stem: str) -> str:
    """Classify a GROMACS stage stem into minimization/equilibration/production/other."""
    if _MINIM_RE.search(stem):
        return "minimization"
    if _EQUIL_RE.search(stem):
        return "equilibration"
    if _PROD_RE.search(stem):
        return "production"
    return "other"


def discover_stage_files(replica_dir: Path, recursive: bool = False) -> tuple[StageFileSet, ...]:
    """Discover and pair GROMACS `.edr` and `.log` stage files inside `replica_dir`.

    Files are paired by relative path stem (e.g. `step6.1_equilibration.edr` +
    `step6.1_equilibration.log`, or `step7_production.part0001.edr` + `.log`) and ordered
    by phase (`minimization` -> `equilibration` -> `production` -> `other`) then naturally.
    """
    edr_iter = replica_dir.rglob("*.edr") if recursive else replica_dir.glob("*.edr")
    log_iter = replica_dir.rglob("*.log") if recursive else replica_dir.glob("*.log")

    paired: dict[str, dict[str, Path | None]] = {}
    for p in edr_iter:
        if not p.is_file() or _is_ignored_file(p):
            continue
        rel_stem = str(p.relative_to(replica_dir).with_suffix(""))
        paired.setdefault(rel_stem, {"edr": None, "log": None})["edr"] = p

    for p in log_iter:
        if not p.is_file() or _is_ignored_file(p):
            continue
        rel_stem = str(p.relative_to(replica_dir).with_suffix(""))
        paired.setdefault(rel_stem, {"edr": None, "log": None})["log"] = p

    stages: list[StageFileSet] = []
    for rel_stem, files in paired.items():
        stage_name = Path(rel_stem).name
        phase = classify_gromacs_stage(stage_name)
        stages.append(
            StageFileSet(
                stage=stage_name,
                phase=phase,
                edr=files["edr"],
                log=files["log"],
            )
        )

    stages.sort(key=lambda s: (PHASE_ORDER.get(s.phase, 99), natural_sort_key(s.stage)))
    return tuple(stages)


def _list_replica_dirs(directory: Path, sys_prefix: str = "sys") -> list[Path]:
    """Return naturally sorted subdirectories matching `<sys_prefix><digits>`."""
    if not directory.is_dir():
        return []
    pattern = re.compile(rf"^{re.escape(sys_prefix)}(\d+)$")
    dirs = [p for p in directory.iterdir() if p.is_dir() and pattern.match(p.name)]
    return sorted(dirs, key=lambda p: natural_sort_key(p.name))


def resolve_workspace_paths(
    root_dir: Path | None = None,
    output_dir: Path | None = None,
    sys_prefix: str = "sys",
    cwd: Path | None = None,
) -> tuple[Path, Path]:
    """Resolve `(root_dir, output_dir)` cleanly regardless of where the script is invoked.

    Supported layouts:
    1. Run from `<top>/analysis/` (default): `root_dir = <top>`, `output_dir = <top>/analysis`.
    2. Run from `<top>/` containing `sys1..sysN`: `root_dir = <top>`, `output_dir = <top>/analysis`.
    3. Explicit `--root` and/or `--outdir` CLI flags.
    """
    current = (cwd or Path.cwd()).resolve()

    if root_dir is not None and output_dir is not None:
        return root_dir.resolve(), output_dir.resolve()

    if root_dir is not None:
        resolved_root = root_dir.resolve()
        return resolved_root, (resolved_root / "analysis").resolve()

    if output_dir is not None:
        resolved_out = output_dir.resolve()
        if _list_replica_dirs(resolved_out.parent, sys_prefix):
            return resolved_out.parent, resolved_out
        if _list_replica_dirs(current, sys_prefix):
            return current, resolved_out
        if resolved_out.name == "analysis":
            return resolved_out.parent, resolved_out
        return current, resolved_out

    # Neither root_dir nor output_dir provided: auto-detect from cwd
    if _list_replica_dirs(current, sys_prefix):
        return current, (current / "analysis").resolve()

    if _list_replica_dirs(current.parent, sys_prefix):
        return current.parent, current

    if current.name == "analysis":
        return current.parent, current

    return current, (current / "analysis").resolve()


def _find_single_file(
    replica_dir: Path,
    pattern: str,
    file_kind: str,
    flag_name: str,
    recursive: bool = False,
    required: bool = True,
    replica_name: str | None = None,
) -> Path | None:
    """Locate a single file matching `pattern` in `replica_dir`.

    When the default wildcard (`*.<ext>`) matches multiple files (typical when CHARMM-GUI
    `step6.*`/`step7*` outputs coexist with preprocessed trajectories), this automatically
    selects a unique file matching the `<prefix>_center_<replica_name>.<ext>` naming scheme.
    """
    iterator = replica_dir.rglob(pattern) if recursive else replica_dir.glob(pattern)
    matches = sorted(
        (p for p in iterator if p.is_file() and not _is_ignored_file(p)),
        key=lambda p: natural_sort_key(str(p.relative_to(replica_dir))),
    )

    if len(matches) == 1:
        return matches[0]

    if len(matches) == 0:
        if required:
            raise FileNotFoundError(
                f"No {file_kind} file matching {pattern!r} found in {replica_dir}. "
                f"Use {flag_name} to specify a different filename pattern."
            )
        return None

    # Auto-prefer explicit centered naming schemes on default wildcard:
    # supports both `<prefix>_center_<sysN>.<ext>` and `<prefix>_<sysN>_center.<ext>`
    is_default_wildcard = pattern == f"*.{file_kind}"
    if is_default_wildcard and replica_name:
        rep_esc = re.escape(replica_name)
        center_re = re.compile(rf"(?:_center_{rep_esc}|_{rep_esc}_center)$", re.IGNORECASE)
        scheme_matches = [m for m in matches if center_re.search(m.stem)]
        if len(scheme_matches) == 1:
            logger.debug(
                "%s: auto-selected centered %s file %s among %d candidates.",
                replica_name,
                file_kind,
                scheme_matches[0].name,
                len(matches),
            )
            return scheme_matches[0]

    rel_list = ", ".join(str(m.relative_to(replica_dir)) for m in matches)
    raise ValueError(
        f"Multiple {file_kind} files matching {pattern!r} found in {replica_dir}: [{rel_list}]. "
        f"Disambiguate using {flag_name} (e.g. {flag_name} '*_center_{replica_name or 'sys1'}.{file_kind}')."
    )


def _find_concat_xtc(replica_dir: Path, replica_name: str, recursive: bool = False) -> Path | None:
    """Locate optional `<prefix>_concat_<sysN>.xtc` or `<prefix>_<sysN>_concat.xtc` file."""
    iterator = replica_dir.rglob("*.xtc") if recursive else replica_dir.glob("*.xtc")
    rep_esc = re.escape(replica_name)
    concat_re = re.compile(rf"(?:_concat_{rep_esc}|_{rep_esc}_concat)$", re.IGNORECASE)
    matches = sorted(
        (p for p in iterator if p.is_file() and not _is_ignored_file(p) and concat_re.search(p.stem)),
        key=lambda p: natural_sort_key(str(p.relative_to(replica_dir))),
    )
    return matches[0] if len(matches) == 1 else None


def discover_replicas(
    root_dir: Path,
    sys_prefix: str = "sys",
    selected_replicas: list[str] | None = None,
    tpr_pattern: str = "*.tpr",
    gro_pattern: str = "*.gro",
    xtc_pattern: str = "*.xtc",
    recursive: bool = False,
    require_trajectory: bool = True,
) -> list[ReplicaInput]:
    """Discover `sys1..sysN` replica folders and locate their trajectory, topology, and stage files.

    When `require_trajectory=False` (e.g., running `--metrics edr_audit` right after equilibration),
    missing or ambiguous `.xtc`/`.tpr`/`.gro` files do not block stage `.edr`/`.log` discovery.
    """
    root = root_dir.resolve()
    if not root.is_dir():
        raise FileNotFoundError(f"Root directory does not exist: {root}")

    if selected_replicas:
        replica_dirs: list[Path] = []
        for name in selected_replicas:
            candidate = root / name
            if not candidate.is_dir():
                raise FileNotFoundError(f"Requested replica directory not found: {candidate}")
            replica_dirs.append(candidate)
    else:
        replica_dirs = _list_replica_dirs(root, sys_prefix=sys_prefix)

    if not replica_dirs:
        raise FileNotFoundError(
            f"No replica directories matching '{sys_prefix}<N>' found in {root}. "
            f"Verify --root or --sys-prefix."
        )

    replicas: list[ReplicaInput] = []
    for rep_dir in replica_dirs:
        stages = discover_stage_files(rep_dir, recursive=recursive)
        concat_xtc = _find_concat_xtc(rep_dir, rep_dir.name, recursive=recursive)

        xtc: Path | None = None
        tpr: Path | None = None
        gro: Path | None = None

        if require_trajectory:
            xtc = _find_single_file(
                rep_dir,
                xtc_pattern,
                "xtc",
                "--xtc-pattern",
                recursive=recursive,
                required=True,
                replica_name=rep_dir.name,
            )
            tpr = _find_single_file(
                rep_dir,
                tpr_pattern,
                "tpr",
                "--tpr-pattern",
                recursive=recursive,
                required=False,
                replica_name=rep_dir.name,
            )
            gro = _find_single_file(
                rep_dir,
                gro_pattern,
                "gro",
                "--gro-pattern",
                recursive=recursive,
                required=False,
                replica_name=rep_dir.name,
            )
            if tpr is None and gro is None:
                raise FileNotFoundError(
                    f"Replica {rep_dir.name} ({rep_dir}) has neither a .tpr (pattern {tpr_pattern!r}) "
                    f"nor a .gro (pattern {gro_pattern!r}) topology file."
                )
        else:
            # Best-effort lookup without failing on missing/ambiguous trajectory files
            for kind, pat, flag, target in [
                ("xtc", xtc_pattern, "--xtc-pattern", "xtc"),
                ("tpr", tpr_pattern, "--tpr-pattern", "tpr"),
                ("gro", gro_pattern, "--gro-pattern", "gro"),
            ]:
                try:
                    found = _find_single_file(
                        rep_dir,
                        pat,
                        kind,
                        flag,
                        recursive=recursive,
                        required=False,
                        replica_name=rep_dir.name,
                    )
                except ValueError:
                    found = None
                if target == "xtc":
                    xtc = found
                elif target == "tpr":
                    tpr = found
                else:
                    gro = found

        replicas.append(
            ReplicaInput(
                name=rep_dir.name,
                directory=rep_dir,
                xtc=xtc,
                tpr=tpr,
                gro=gro,
                concat_xtc=concat_xtc,
                stages=stages,
            )
        )
        logger.info(
            "Discovered %-6s | tpr=%s | gro=%s | xtc=%s | stages=%d",
            rep_dir.name,
            tpr.name if tpr else "None",
            gro.name if gro else "None",
            xtc.name if xtc else "None",
            len(stages),
        )

    return replicas
