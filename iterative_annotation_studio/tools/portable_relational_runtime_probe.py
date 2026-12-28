from __future__ import annotations

import argparse
import json
import subprocess
from pathlib import Path

from ..relational_profile import (
    LOCKED_RELATIONAL_CONFIG,
    RELATIONAL_PROFILE_ID,
    apply_locked_relational_profile,
)
from ..services.relational_network import (
    _discover_rscript,
    _r_environment_for,
)


def validate_portable_relational_runtime(package_root: Path) -> dict[str, object]:
    root = package_root.resolve()
    expected_rscript = (root / "runtime" / "R" / "bin" / "Rscript.exe").resolve()
    rscript = Path(_discover_rscript(package_root=root)).resolve()
    if rscript != expected_rscript:
        raise RuntimeError(
            f"Packaged R discovery selected {rscript}; expected {expected_rscript}."
        )

    locked = apply_locked_relational_profile(
        {
            "ABUNDANCE_CORRELATION_MIN_ABS_R": 0.30,
            "ABUNDANCE_CANDIDATE_TOPK_PER_FEATURE": 10,
            "RELATIONAL_MODEL_PROJECT_DIR": r"C:\external\workflow",
            "ABUNDANCE_RSCRIPT_PATH": r"C:\external\Rscript.exe",
        }
    )
    for key, value in LOCKED_RELATIONAL_CONFIG.items():
        if locked.get(key) != value:
            raise RuntimeError(f"Locked profile value was not enforced: {key}")

    runner = (
        root
        / "iterative_annotation_studio"
        / "tools"
        / "relational_ntd32_allpairs_train_screen.R"
    )
    if not runner.is_file():
        raise RuntimeError(f"The packaged locked Relational runner is missing: {runner}")

    expression = (
        'pkgs <- c("data.table","jsonlite","ranger"); '
        "stopifnot(all(vapply(pkgs, requireNamespace, logical(1), quietly=TRUE))); "
        'cat("PORTABLE_RELATIONAL_R_OK\\n")'
    )
    process = subprocess.run(
        [str(rscript), "--vanilla", "-e", expression],
        cwd=root,
        env=_r_environment_for(rscript),
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
    )
    if process.returncode != 0 or "PORTABLE_RELATIONAL_R_OK" not in process.stdout:
        details = (process.stderr or process.stdout or "").strip()
        raise RuntimeError(f"The packaged R runtime probe failed: {details}")

    return {
        "ok": True,
        "relational_profile_id": RELATIONAL_PROFILE_ID,
        "rscript": rscript.relative_to(root).as_posix(),
        "runner": runner.relative_to(root).as_posix(),
        "paths_are_package_relative": True,
        "external_workflow_source_required": False,
        "user_rscript_path_required": False,
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Validate the packaged NTD32-WT2 Relational runtime."
    )
    parser.add_argument("--package-root", required=True)
    args = parser.parse_args()
    report = validate_portable_relational_runtime(Path(args.package_root))
    print(json.dumps(report, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
