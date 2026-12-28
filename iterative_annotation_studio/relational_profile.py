from __future__ import annotations

from typing import Any, Mapping


RELATIONAL_PROFILE_ID = "NTD32-WT2-final-abundance-v1"
RELATIONAL_PROFILE_LABEL = "NTD32-WT2 final abundance network"

# This profile reproduces the frozen NTD32-WT2 abundance-network selection
# rule.  The numerical OOF probability threshold is deliberately not fixed:
# it is re-estimated from the current training data with the same selection
# rule.  The observed threshold for the frozen NTD32-WT2 run was
# 0.4207797619047619.
LOCKED_RELATIONAL_CONFIG: dict[str, Any] = {
    "RELATIONAL_PROFILE_ID": RELATIONAL_PROFILE_ID,
    "RELATIONAL_PROFILE_LOCKED": True,
    "RELATIONAL_REACTION_TYPES": "PRPN-R,PRPN-C",
    "ABUNDANCE_CORRELATION_MIN_ABS_R": 0.0,
    "ABUNDANCE_CORRELATION_SHRINKAGE": False,
    "ABUNDANCE_CORRELATION_FDR": 1.0,
    "ABUNDANCE_CANDIDATE_TOPK_PER_FEATURE": 0,
    "ABUNDANCE_POST_MODEL_TOPK_PER_FEATURE": 200,
    "ABUNDANCE_RF_NEGATIVE_RATIO": 2,
    "ABUNDANCE_RF_TOP_FEATURES": 0,
    "ABUNDANCE_RF_TREES": 800,
    "ABUNDANCE_RF_FINAL_TREES": 1200,
    "ABUNDANCE_RF_CV_FOLDS": 5,
    "ABUNDANCE_RF_CV_REPEATS": 1,
    "ABUNDANCE_RF_CV_STRATEGY": "stratified_pair_oof",
    "ABUNDANCE_RF_THRESHOLD_RULE": (
        "maximum_oof_balanced_accuracy_then_mcc_then_f1"
    ),
    "ABUNDANCE_RF_RANDOM_SEED": 2025,
    # Kept as blank compatibility keys for old saved projects.  The workflow
    # implementation and R runner are packaged with the application and these
    # paths are never read from user configuration.
    "RELATIONAL_MODEL_PROJECT_DIR": "",
    "ABUNDANCE_RSCRIPT_PATH": "",
}


def apply_locked_relational_profile(
    config: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Return a configuration with the NTD32-WT2 profile enforced."""
    locked = dict(config or {})
    locked.update(LOCKED_RELATIONAL_CONFIG)
    return locked


def relational_profile_summary() -> tuple[str, ...]:
    """Short, publication-auditable profile summary for the desktop UI."""
    return (
        "PRPN-R/C labels; positive:negative training ratio 1:2",
        "all feature pairs scored; no hard correlation prefilter",
        "5-fold stratified OOF threshold selection; seed 2025",
        "800-tree CV models; 1,200-tree final probability RF",
        "threshold passing edges reduced by endpoint Top-200 union",
    )
