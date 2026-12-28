#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
一站式种子代谢物定性流水线（迭代优化版, 自停修复 + 冲突解析 + 性能优化）
功能：兼容 xlsx seed、相关性网络 / MetDNA3-style MS2 相似性网络、通路表、单个/目录 msp/mgf/hdf5 预测库
新增：支持直接读取 metdna3_mgf_to_similarity_pairs_streaming_mp.py 生成的相似性对表作为 NETWORK_PATH 输入
新增：迭代定性功能，自动将高分结果作为新种子进行多轮定性
新增：多步通路邻居搜索功能，支持可配置的搜索深度
优化：错误处理、性能、可维护性、内存管理；新增并行化、多进程加速、向量化计算
修复：自停逻辑（当本轮“新增/更新注释”为 0 时立即停止）、去重冲突（同一 CID 只保留 RT 更接近者）
修复：新增注释在后续轮次可真正作为新 seed 参与扩散（自动补写 inchikey14）
"""

import os
import re
import sys
import warnings
import logging
import csv
import time
import hashlib
import threading
import copy
import sqlite3
from typing import Tuple, Dict, List, Optional, Set, Iterable, Any
from pathlib import Path
from dataclasses import dataclass, field, asdict
from collections import defaultdict, OrderedDict
import json
from datetime import datetime
from joblib import Parallel, delayed

warnings.filterwarnings('ignore')

import numpy as np
import pandas as pd
import networkx as nx
from ..backend_contract import LATEST_DETAILED_RESULTS_FILENAME
from ..feature_ids import (
    FeatureIdCollisionError,
    FeatureIdError,
    feature_id_sort_key,
    migrate_feature_id,
    optional_require_feature_id,
    require_feature_id,
    try_migrate_feature_id,
)


def _latest_detailed_candidate_rows(frame: pd.DataFrame, signal_col: str = 'unknown_id') -> pd.DataFrame:
    """Return only each Feature's maximum usable iteration without reordering rows."""
    if frame.empty or 'iteration' not in frame.columns:
        return frame.copy()
    iteration = pd.to_numeric(frame['iteration'], errors='coerce')
    latest = iteration.groupby(frame[signal_col], sort=False, dropna=False).transform('max')
    return frame.loc[latest.isna() | iteration.eq(latest)].copy()


def _write_latest_detailed_results_sidecar(frame: pd.DataFrame, output_dir: Path) -> Path:
    path = Path(output_dir) / LATEST_DETAILED_RESULTS_FILENAME
    _latest_detailed_candidate_rows(frame).to_csv(path, index=False, float_format="%.6f")
    return path
# 防御性处理：GUI 通过 QProcess 重定向 stdout/stderr 时，tqdm 的环境变量/TTY 检测
# 在 Windows 上可能导致进度条格式化异常（如 ascii='1' 被当成字符集，触发 nsyms=0）。
_bad_ascii = os.environ.get('TQDM_ASCII')
if _bad_ascii == '1':
    os.environ.pop('TQDM_ASCII', None)
from tqdm import tqdm as _tqdm

def tqdm(*args, **kwargs):
    """在非 TTY / GUI 子进程中安全地使用 tqdm。"""
    kwargs.setdefault('dynamic_ncols', False)
    kwargs.setdefault('ncols', 80)
    # 当 stderr 不是交互终端时，直接禁用进度条，避免 QProcess/Windows 管道场景下的乱码和崩溃
    if not getattr(sys.stderr, 'isatty', lambda: False)():
        kwargs['disable'] = True
    else:
        kwargs.setdefault('ascii', True)
    return _tqdm(*args, **kwargs)
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem, DataStructs
from rdkit.Chem import rdFMCS
from rdkit.Chem import rdFingerprintGenerator
import cProfile  # 用于profiling

# 可选依赖：读取 HDF5 格式预测库
try:
    import h5py  # type: ignore
    HAS_H5PY = True
except Exception:
    h5py = None
    HAS_H5PY = False

try:
    from ms_entropy import FlashEntropySearch  # type: ignore
    HAS_FLASH_ENTROPY = True
except Exception:
    FlashEntropySearch = None
    HAS_FLASH_ENTROPY = False


# 关闭 RDKit 警告
RDLogger.DisableLog('rdApp.*')

# 设置输出编码
if hasattr(sys.stdout, 'reconfigure'):
    sys.stdout.reconfigure(encoding='utf-8')
if hasattr(sys.stderr, 'reconfigure'):
    sys.stderr.reconfigure(encoding='utf-8')

# ==================== 配置与常量 ====================
@dataclass
class Config:
    """配置类，集中管理所有参数"""
    # 文件路径
    MGF_PATH: str = r'./combined.filtered.pyteomics.mgf'
    SEED_PATH: str = r'work_seed_pubchem/seed_for_gork_pubchem.xlsx'
    PUBCHEM_MAP_PATH: str = r''
    PMD_DB_DIR: str = r''  # External PRPN/PMD release directory; when set, pathway/library IDs use PMD compound_id
    PMD_COMPOUND_ID_MAP_PATH: str = r''       # Optional explicit compound_identifier/inchikey mapping file
    PMD_AUTO_USE_RELEASE_REACTION_EDGE: bool = False  # True keeps the old behavior of replacing PATHWAY_PATH with PMD_DB/reaction_edge.tsv.
    NETWORK_PATH: str = r'./ms2samiliar_0309.tsv'
    PATHWAY_PATH: str = r'plant_reaction_pairs_out.tsv'
    MSP_PATH: str = r'./all_metabolites_predictions_retip.hdf5'
    FLASH_INDEX_PATH: str = r'./all_metabolites_predictions_retip_adducts.flashindex'                   # 由 HDF5 参考库构建得到的 *.flashindex
    FLASH_METADATA_HDF5_PATH: str = r''          # 为空时自动由 FLASH_INDEX_PATH 或 MSP_PATH 推断
    FLASH_GROUP_INDEX_PATH: str = r''            # HDF5 候选 group 索引；为空时自动在 HDF5 同目录生成/复用
    USE_FLASH_HDF5_LIBRARY: bool = True         # 默认关闭 Flash 参考库候选；默认仅基于 pathway neighbors 生成候选
    USE_LAZY_FLASH_LIBRARY_LOADING: bool = True  # 启用 Flash + HDF5 时，跳过启动期整库扫描，改为候选级懒加载
    FLASH_TOPN_CANDIDATES: int = 200             # 每个 unknown 从参考库保留的候选上限（仅在启用 Flash 候选时使用）
    FLASH_MIN_SIMILARITY: float = 0.2            # Flash 检索候选最小相似度
    FLASH_RESULT_CACHE_ENABLED: bool = True      # Cache Flash topN results by unknown_id + spectrum hash + search params across iterations
    FLASH_RESULT_CACHE_MAX_ENTRIES: int = 0      # 0 = unlimited for the current backend run; set >0 to cap cached unknown spectra
    FLASH_TARGETED_PATHWAY_LOOKUP_ENABLED: bool = True  # Treat pathway CIDs with exact HDF5 spectral entries as spectral-library supported, even if absent from Flash topN.
    HDF5_LAZY_CACHE_ENABLED: bool = True          # Cache candidate-level HDF5 entries across iterations to avoid repeated disk reads.
    HDF5_LAZY_LOAD_FLASH_TOPN_SPECTRA: bool = False  # False keeps Flash topN candidates on Flash entropy scores instead of loading their HDF5 spectra.
    HDF5_LAZY_PATHWAY_MS1_PREFILTER_ENABLED: bool = True  # Prefilter pathway CIDs by unknown precursor mass before targeted HDF5 lookup when exact mass is known.
    HDF5_LAZY_MAX_CANDIDATES_PER_LOAD: int = 0    # 0=unlimited; smoke/debug guard for expensive targeted HDF5 preload.
    HDF5_LAZY_MAX_SPECTRA_PER_CANDIDATE: int = 0  # 0=unlimited; smoke/debug guard for candidates with many CE spectra.
    PATHWAY_MS1_PREFILTER_BEFORE_SCORING_ENABLED: bool = True  # Prefilter unknown-level pathway candidates before expensive MS2/neighbor scoring.
    PATHWAY_MS1_PREFILTER_KEEP_MISSING_EXACT_MASS: bool = True  # Keep candidates without exact mass so library precursor fallback can still score them.
    PATHWAY_MS1_PREFILTER_MIN_SCORE: float = 0.0  # 0 keeps any candidate within MS1_PPM_CEILING; >0 applies a stricter Gaussian/linear score floor.
    PATHWAY_FIRST_CANDIDATE_GENERATION: bool = True  # Candidate IDs are generated by pathway first; Flash/HDF5 only scores pathway candidates instead of adding flash-only CIDs.
    PATHWAY_FIRST_ALLOW_MS1_FALLBACK_CANDIDATES: bool = False  # Optional escape hatch; default keeps iterative candidates pathway-derived.
    FLASH_MS2_TOLERANCE: float = 0.02            # Flash identity search 的 MS2 容差
    FLASH_REQUIRE_PATHWAY_OVERLAP: bool = False  # True=仅保留“库检索候选 ∩ 通路候选”；默认 False，但 Flash 候选默认关闭
    FLASH_ALLOW_LIBRARY_ONLY_FALLBACK: bool = True    # 仅在启用 Flash 且要求 overlap 时生效：交集为空时是否退回仅库检索候选
    FLASH_ONLY_USE_IDENTITY_SEARCH: bool = True       # 当前固定使用 identity search
    FLASH_ONLY_SCORE_PENALTY_FACTOR: float = 1.0   # Multiplicative rank penalty applied only to candidates without PRPN/pathway support.
    FLASH_ONLY_SCORE_CAP: float = 1.0              # Optional post-penalty ceiling; 1.0 disables the ceiling.

    # 预测库读取设置：多CE谱都会参与比对；该值仅用于选默认RT（冲突解析等场景）
    PRED_LIB_CE_TARGET: float = 30.0
    MULTI_CE_STRICT_MATCHING: bool = True
    MULTI_CE_CE_PRIOR_SIGMA: float = 20.0          # CE先验软约束，越大越接近等权；<=0 表示完全等权
    MULTI_CE_AGGREGATION_MODE: str = 'noisy_or'    # noisy_or / max；max 等价于取最佳 CE 条目
    MULTI_CE_COVERAGE_WEIGHT: float = 0.0          # 多CE覆盖度惩罚/奖励强度，0=不使用覆盖度
    MULTI_CE_MIN_ACTIVE_FRACTION: float = 0.0       # 要求至少多少比例的CE条目给出有效匹配；0=不硬限制
    MULTI_CE_MIN_ACTIVE_COUNT: int = 1             # 只要求至少一个有效CE条目；不再按CE数量硬过滤
    MULTI_CE_MIN_ENTRY_SCORE: float = 0.08          # 单条CE谱进入联合建模的最低MS2分数
    MULTI_CE_KEEP_TOPN_PER_CANDIDATE: int = 0      # 0=全部保留；>0 时仅保留每个candidate分数最高的前N个CE条目参与联合
    MULTI_CE_RT_AGGREGATION: str = 'score_weighted_mean'  # score_weighted_mean / median / default

    # 最终分数融合权重（用于几何融合，而非线性相加）
    MS1_WEIGHT: float = 0.20
    MS2_WEIGHT: float = 0.50
    RT_WEIGHT: float = 0.10
    NEIGHBOR_WEIGHT: float = 0.20
    FUSION_EPS: float = 1e-6
    FUSION_MODE: str = "linear"  # geometric / linear
    LOCAL_EVIDENCE_ENABLED: bool = True
    LOCAL_MS1_WEIGHT: float = 0.25
    LOCAL_MS2_WEIGHT: float = 0.60
    LOCAL_RT_WEIGHT: float = 0.15
    LOCAL_EVIDENCE_MIN_SCORE: float = 0.50

    # MS1 / RT 概率化参数
    MS1_PPM_CEILING: float = 30.0
    MS1_SCORE_MODE: str = "gaussian"  # gaussian / linear
    ADDUCT_PRIOR_IN_MS1: bool = False
    ADDUCT_PRIOR_MODE: str = "none"  # none / fixed / tie_break / calibrated
    ADDUCT_PRIOR_WEIGHT: float = 0.05
    MZ_SIGMA_PPM_FALLBACK: float = 5.0
    MS1_FALLBACK_ENABLED: bool = False
    MS1_FALLBACK_PPM_TOLERANCE: float = 30.0
    MS1_FALLBACK_TOPN_CANDIDATES: int = 300
    MS1_FALLBACK_MIN_ADDUCT_PRIOR: float = 0.15
    MS1_FALLBACK_LOAD_LIBRARY_ENTRIES: bool = False
    MS1_FALLBACK_ONLY_SCORE_CAP: float = 1.0
    RT_SIGMA_FALLBACK: float = 0.80
    RT_SIGMA_MIN: float = 0.40
    RT_SCORE_MODE: str = "gaussian"  # gaussian / linear
    RT_LINEAR_TOLERANCE: float = 2.0
    RT_UNCERTAINTY_CAP_ENABLED: bool = True
    RT_UNCERTAINTY_CAP_MODE: str = "dominant_top"  # dominant_top / no_direct / weak_ms2_no_direct
    RT_UNCERTAINTY_CAP_VALUE: float = 0.70
    RT_DOMINANT_ADVANTAGE: float = 0.30
    RT_DOMINANT_MS2_ADVANTAGE_MAX: float = 0.05
    RT_UNCERTAINTY_REQUIRE_NO_DIRECT: bool = True
    RT_UNCERTAINTY_WEAK_MS2_THRESHOLD: float = 0.50
    RT_CONDITIONAL_PENALTY_SOFT_DELTA: float = 0.80
    RT_CONDITIONAL_PENALTY_MEDIUM_DELTA: float = 1.20
    RT_CONDITIONAL_PENALTY_HARD_DELTA: float = 1.80
    RT_CONDITIONAL_PENALTY_SOFT_FACTOR: float = 0.92
    RT_CONDITIONAL_PENALTY_MEDIUM_FACTOR: float = 0.80
    RT_CONDITIONAL_PENALTY_HARD_FACTOR: float = 0.65
    RT_CONDITIONAL_PENALTY_MS2_ADVANTAGE_MAX: float = 0.05
    RERANKER_ENABLED: bool = False
    RERANKER_MODEL_PATH: str = ""
    RERANKER_APPLY_MODE: str = "rank_only"  # rank_only / blend_score / replace_score
    RERANKER_BLEND_WEIGHT: float = 0.50
    RERANKER_GROUP_BY: str = "compound_id"
    RERANKER_FAIL_OPEN: bool = True
    RERANKER_AUTO_ACCEPT_MIN_SCORE: float = 0.0  # Optional calibrated reranker probability floor for auto-accept.
    # Taxonomy occurrence is a bounded, rank-only prior.  It never changes the
    # calibrated final_score and it never filters or creates candidates.
    TAXONOMY_PRIOR_ENABLED: bool = False
    TAXONOMY_PRIOR_MODE: str = "none"  # none / plant / plant_plus_species
    TAXONOMY_PRIOR_DB_PATH: str = ""
    TAXONOMY_PRIOR_SELECTED_ACCEPTED_NAME: str = ""
    TAXONOMY_PRIOR_SELECTED_TAXON_ID: str = ""
    TAXONOMY_PRIOR_MAX_RANK_BOOST: float = 0.05
    TAXONOMY_PRIOR_HARD_FILTER: bool = False
    TAXONOMY_PRIOR_CREATES_CANDIDATES: bool = False
    # RT 后验校准 + 硬门控（基于本地 deployment anchors）
    RT_CALIBRATION_ENABLED: bool = True
    RT_CALIBRATION_SLOPE: float = 1.0
    RT_CALIBRATION_INTERCEPT: float = -0.06229629
    RT_GATE_ENABLED: bool = False  # 临时停用 RT gate；RT score 仍参与融合
    RT_GATE_SOFT: float = 0.60
    RT_GATE_HARD: float = 1.00
    RT_GATE_KILL: float = 1.50
    RT_SOFT_GATE_FACTOR: float = 0.60
    RT_BORDERLINE_GATE_FACTOR: float = 0.20
    RT_MISSING_GATE_FACTOR: float = 1.00
    RT_REJECT_ABOVE_KILL: bool = True
    CALIBRATION_MIN_SEEDS: int = 5
    USE_SEED_SCORE_CALIBRATION: bool = True
    PRECURSOR_ONLY_FALLBACK_ENABLED: bool = True
    NEUTRAL_LOSS_RESCUE_ENABLED: bool = True
    ADDUCTS: Tuple[Tuple[Any, ...], ...] = (
        ('[M]+', -0.00054858, 0.15, 1.0, None, 1.0),
        ('[M+H]+', 1.007276, 1.00, 1.0, None, 1.0),
        ('[M+NH4]+', 18.033823, 0.60, 1.0, '[M+H]+', 0.85),
        ('[M+Na]+', 22.989218, 0.40, 1.0, None, 1.0),
        ('[M+K]+', 38.963158, 0.20, 1.0, None, 1.0),
        ('[M-H2O+H]+', -17.003289, 0.50, 1.0, '[M+H]+', 0.80),
        ('[M-2H2O+H]+', -35.013854, 0.25, 1.0, None, 1.0),
        ('[2M+H]+', 1.007276, 0.30, 2.0, '[M+H]+', 0.65),
        ('[2M+NH4]+', 18.033823, 0.20, 2.0, '[M+NH4]+', 1.0),
        ('[2M+Na]+', 22.989218, 0.15, 2.0, '[M+Na]+', 1.0),
        ('[M+CH3CN+H]+', 42.033823, 0.18, 1.0, None, 1.0),
        ('[M+CH3OH+H]+', 33.033491, 0.15, 1.0, None, 1.0),
    )

    # MS2 评分参数
    MS2_SCORE_MODE: str = "msdial-like"  # msdial-like / weighted_dot_product / current / asfam_ms2_no_rt
    MS2_BASELINE_SCORE: float = 0.0
    MS2_MATCHED_PEAK_TARGET: int = 3
    MS2_ENTRY_MIN_MATCHED_PEAKS: int = 0
    MS2_ENTRY_MIN_EIF: float = 0.0
    MS2_WDP_MZ_POWER: float = 1.0
    MS2_WDP_INTENSITY_POWER: float = 0.5
    MS2_WDP_MATCHED_PEAK_PENALTY_N: int = 5
    MS2_WDP_MIN_RELATIVE_INTENSITY: float = 0.0
    MS2_WDP_TOP_N_PEAKS: int = 0
    MS2_WDP_TOLERANCE_PPM: float = 0.0
    MS2_RESULT_CACHE_ENABLED: bool = True
    MS2_RESULT_CACHE_MAX_ENTRIES: int = 0  # 0 = unlimited for the current backend process.

    # 邻居得分参数
    NEIGHBOR_TOP_K: int = 3
    NEIGHBOR_STRUCT_WEIGHT: float = 0.70   # 作为几何耦合中的 alpha
    NEIGHBOR_STRUCT_MODE: str = "combined"  # legacy / combined
    NEIGHBOR_STRUCT_FULL_WEIGHT: float = 0.50
    NEIGHBOR_STRUCT_MCS_WEIGHT: float = 0.50
    # Wall-clock FMCS timeouts can return a partial MCS and can cross the
    # completion boundary differently between otherwise identical runs. The
    # field remains for saved-config compatibility but is no longer used by
    # the deterministic MCS policy below.
    NEIGHBOR_MCS_TIMEOUT: int = 0
    NEIGHBOR_MCS_MAX_PROGRESS_STEPS: int = 20000
    NEIGHBOR_MCS_POLICY: str = "deterministic_progress_budget_v1"
    NEIGHBOR_MCS_MIN_ATOMS: int = 3
    NEIGHBOR_MCS_CACHE_ENABLED: bool = True
    RDKIT_RUNTIME_VERSION: str = ""
    NEIGHBOR_PATH_DECAY_LAMBDA: float = 0.6931471805599453  # ln(2)
    NEIGHBOR_CORR_THRESHOLD: float = 0.30
    NEIGHBOR_MATCHED_PEAK_TARGET: int = 2
    NEIGHBOR_LINK_FUSION_MODE: str = "geomean_power"  # geomean_power / geomean / product
    NEIGHBOR_LINK_GAMMA: float = 1.5
    NEIGHBOR_PATH_ONLY_GAMMA: float = 2.0
    NEIGHBOR_MIN_EDGE_EVIDENCE_FOR_FUSION: float = 0.0
    NEIGHBOR_MIN_BIO_COMPAT_FOR_FUSION: float = 0.0
    NEIGHBOR_EVIDENCE_FUSION_POLICY: str = "default"  # default / direct_primary
    NEIGHBOR_FRONTIER_SUPPLEMENT_CAP: float = 0.05
    NEIGHBOR_FRONTIER_NO_DIRECT_CAP: float = 0.0

    # 阈值参数
    MZ_TOLERANCE: float = 0.1   # 兼容旧代码；候选初筛改用 ppm ceiling
    RT_TOLERANCE: float = 2.0   # 兼容旧代码；RT评分改用高斯残差
    MS2_MZ_TOL: float = 0.03    # MS2 mz 匹配容差
    MIN_PEAKS: int = 2          # 最少峰数量

    # Morgan 指纹参数
    MORGAN_RADIUS: int = 2

    # 网络输入兼容设置
    SIMILARITY_NETWORK_MIN_DP: float = 0.50         # MS2 similarity edge baseline
    SIMILARITY_NETWORK_MIN_MATCHED_PEAKS: int = 2   # MS2 similarity edge minimum matched peaks
    CORRELATION_NETWORK_MIN_ABS_SCORE: float = 0.30  # 相关性边按绝对值过滤的最小阈值
    MAX_NETWORK_NEIGHBORS_PER_SIGNAL: int = 0       # 0=不截断；>0 时每个 signal 只保留分数最高的前K条边

    # 输出设置
    TOP_N_RESULTS: int = 50
    OUTPUT_DIR: str = "results_cover_0406"  # 可自定义输出目录

    # 未知集合构建设置
    USE_ALL_MGF_SIGNALS_AS_UNKNOWN_UNIVERSE: bool = True  # True=把 MGF 中除 seed 外的全部 spectra 都视为待注释 unknown
    BUILD_MGF_METADATA_INDEX: bool = True
    EVAL_UNKNOWN_IDS_PATH: str = ""
    EVAL_MODE: str = "full_pipeline"
    OUTPUT_MODE: str = "full_pipeline"
    PROCESS_ONLY_UNKNOWNS_WITH_SEED_NEIGHBORS: bool = True  # True=当前轮只处理在网络中至少连到1个seed/active support的unknown，显著加速
    PHASE4C_INDEPENDENT_FLASH_LOCAL_MODE: bool = False  # True=score eval unknowns with Flash/local library candidates only.
    PHASE4C_CANDIDATE_OUTPUT_ONLY: bool = False  # True=write candidate table without auto-accept, propagation, or conflict updates.
    ALLOW_PREANNOTATION_AS_ANCHOR: bool = False
    PREANNOTATION_ONLY_RESCUE: bool = False
    PREANNOTATION_GATE_CONFIG_PATH: str = ""
    PREANNOTATION_ANCHOR_TRACE_OUTPUT: str = ""
    ENABLE_FRONTIER_2HOP_PREFILTER: bool = True  # 允许“上一轮新 seed -> bridge -> unknown”的2-hop frontier unknown进入本轮
    FRONTIER_2HOP_PENALTY: float = 0.75         # 2-hop frontier 支持相对 direct support 的折扣
    FRONTIER_ONLY_LAST_ROUND_NEW_SEEDS: bool = True  # True=仅从上一轮新 seed 扩；False=可从当前全部 seeds 扩

    # 通路搜索设置
    PATHWAY_MAX_DISTANCE: int = 1  # 通路邻域最大距离（按无向最短路步数）
    PATHWAY_EXPANSION_MAX_INTERMEDIATE_DEGREE: int = 0  # 0=不限制；>0 时不通过高连接度中间节点继续扩展到下一跳
    PATHWAY_MAX_CANDIDATES_PER_SEED: int = 0  # 0=不限制；>0 时每个 seed 仅保留距离近、候选节点度数低的前 N 个 pathway 候选
    PATHWAY_MAX_CANDIDATES_PER_UNKNOWN: int = 0  # 0=不限制；>0 时每个 unknown 聚合 pathway 候选后最多保留前 N 个
    PATHWAY_CANDIDATE_MIN_MS2_SCORE: float = 0.0  # >0 时，pathway-only 候选必须达到该 MS2 分数才进入排序。
    PATHWAY_CANDIDATE_MS2_GATE_FLASH_EXEMPT: bool = True  # True=Flash 命中的候选不受 pathway-only MS2 门控影响。

    # 迭代设置
    MAX_ITERATIONS: int = 10
    MIN_SCORE_THRESHOLD: float = 0.05
    AUTO_ACCEPT_SCORE_THRESHOLD: float = 0.0  # No final_score floor for auto-accept; Top1 is still gated by evidence/MS2/NAM.
    AUTO_ACCEPT_SCORE_MARGIN: float = 0.08  # Top1 与 Top2 的最小分差；0 表示不启用 margin gate
    AUTO_ACCEPT_MARGIN_GROUP_BY: str = "compound_id"  # none / compound_id / inchikey14
    AUTO_ACCEPT_DYNAMIC_MARGIN_MODE: str = "source_evidence"  # none / source_evidence
    AUTO_ACCEPT_EVIDENCE_POLICY: str = "direct_or_prpn_supported"  # any / direct_only / direct_or_prpn_supported / no_frontier / no_2hop
    AUTO_ACCEPT_REQUIRE_UNPRUNED_TOP1: bool = True  # prevent conflict-pruned second choices from becoming new seeds
    AUTO_ACCEPT_BLOCK_HUB_ANY_PATH: bool = False
    AUTO_ACCEPT_BLOCK_FLASH_ONLY_ANY_PATH: bool = False
    AUTO_ACCEPT_BLOCK_FRONTIER_ONLY_ANY_PATH: bool = False
    AUTO_ACCEPT_STRONG_EVIDENCE_MARGIN: float = 0.02
    AUTO_ACCEPT_DEFAULT_MARGIN: float = 0.03
    AUTO_ACCEPT_GENERATED_CANDIDATE_MARGIN: float = 0.05
    AUTO_ACCEPT_STRONG_RT_ABS_DELTA: float = 1.0
    AUTO_ACCEPT_STRONG_MS2_SCORE: float = 0.20
    AUTO_ACCEPT_MIN_MS2_SCORE: float = 0.20
    NAM_ENABLED: bool = True
    NAM_APPLY_MODE: str = "aggressive_tie_break"
    NAM_AGGRESSIVE_TIE_BREAK: bool = True
    NAM_AGGRESSIVE_MIN_FINAL_SCORE: float = 0.0
    NAM_AGGRESSIVE_MIN_RT_SCORE: float = 0.0
    NAM_AGGRESSIVE_RESPECT_RT_REJECT: bool = True
    AUTO_ACCEPT_CLEAR_FINAL_MARGIN: float = 0.08
    AUTO_ACCEPT_NEAR_TIE_MIN_MARGIN: float = 0.0
    NAM_MARGIN_THRESHOLD: float = 0.15
    NAM_MIN_FINAL_SCORE: float = 0.0
    NAM_MIN_MS2_SCORE: float = 0.20
    NAM_MIN_MS1_SCORE: float = 1e-6
    NAM_MIN_RT_SCORE: float = 0.10
    NAM_REQUIRE_DIRECT_SUPPORT: bool = True
    NAM_REQUIRE_DIRECT_SUPPORT_FOR_TIEBREAK: bool = True
    NAM_REQUIRE_DIRECT_SUPPORT_FOR_CLEAR_MARGIN: bool = False
    NAM_ALLOW_PRPN_SUPPORTED_FOR_TIEBREAK: bool = True
    NAM_ALLOW_FRONTIER_ONLY: bool = False
    NAM_MIN_ROOT_SEED_COUNT: int = 2
    NAM_ALLOW_FLASH_ONLY: bool = False
    NAM_ALLOW_MS1_FALLBACK_ONLY: bool = False
    NAM_USE_ASSOCIATED_SEED_FALLBACK_FOR_GATE: bool = False
    NAM_LOOKAHEAD_ENABLED: bool = True
    NAM_LOOKAHEAD_MAX_DEPTH: int = 2
    NAM_LOOKAHEAD_EVALUATE_TOPN: int = 5
    NAM_LOOKAHEAD_DEPTH_DECAY: float = 0.5
    NAM_LOOKAHEAD_MIN_DOWNSTREAM_FINAL: float = 0.25
    NAM_LOOKAHEAD_MIN_DOWNSTREAM_MS2: float = 0.25
    NAM_LOOKAHEAD_MAX_UNKNOWN_CAP: int = 50
    NAM_HUB_PENALTY_ENABLED: bool = True
    NAM_HUB_DEGREE_PERCENTILE: float = 95.0
    NAM_HUB_HARD_BLOCK_PERCENTILE: float = 99.0
    NAM_HUB_PENALTY_WEIGHT: float = 0.25
    NAM_BLOCK_ISOMERIC_AMBIGUITY: bool = True
    NAM_ISOMER_FINAL_MARGIN_MAX: float = 0.03
    NAM_ISOMER_MS2_MARGIN_MAX: float = 0.05
    NAM_STRUCTURE_SIMILARITY_THRESHOLD: float = 0.85
    NAM_AMBIGUITY_MASS_DIFF_DA: float = 0.01
    MIN_NEW_EFFECTIVE_ANNOTATIONS: int = 1  # 触发继续迭代所需的最少“有效新增注释”数

    # 冲突解决设置
    RESOLVE_CONFLICTS: bool = True

    # 性能优化设置
    NUM_PROCESSES: int = 16  # 减少进程数以避免内存问题，默认4
    PARALLEL_BATCH_SIZE: int = 64  # 按 unknown 分块并行，降低 joblib 调度/序列化开销
    PARALLEL_BACKEND: str = "processes"  # processes / threading

    # 精确统计 / provenance 审计输出
    ENABLE_PROVENANCE_AUDIT: bool = True
    PROVENANCE_TOP_K_PER_CANDIDATE: int = 5
    WRITE_PROPAGATION_EDGES: bool = True
    WRITE_SUPPORT_RECORDS: bool = True
    WRITE_ITERATION_PROVENANCE_SUMMARY: bool = True

    def __post_init__(self):
        # ``config_to_dict`` exports uppercase instance fields to
        # backend_runtime_config.json, so this records the exact RDKit runtime
        # that defines the deterministic FMCS progress-step semantics.
        self.RDKIT_RUNTIME_VERSION = str(rdBase.rdkitVersion)

    # ---- backward-compatible aliases for old parameter names ----
    @property
    def PATHWAY_SEARCH_DEPTH(self):
        return self.PATHWAY_MAX_DISTANCE

    @PATHWAY_SEARCH_DEPTH.setter
    def PATHWAY_SEARCH_DEPTH(self, value):
        self.PATHWAY_MAX_DISTANCE = value

    @property
    def AUTO_ANNOTATION_THRESHOLD(self):
        return self.AUTO_ACCEPT_SCORE_THRESHOLD

    @AUTO_ANNOTATION_THRESHOLD.setter
    def AUTO_ANNOTATION_THRESHOLD(self, value):
        self.AUTO_ACCEPT_SCORE_THRESHOLD = value

    @property
    def MIN_NEW_ANNOTATIONS(self):
        return self.MIN_NEW_EFFECTIVE_ANNOTATIONS

    @MIN_NEW_ANNOTATIONS.setter
    def MIN_NEW_ANNOTATIONS(self, value):
        self.MIN_NEW_EFFECTIVE_ANNOTATIONS = value

    @property
    def FLASH_REQUIRE_PATHWAY_INTERSECTION(self):
        return self.FLASH_REQUIRE_PATHWAY_OVERLAP

    @FLASH_REQUIRE_PATHWAY_INTERSECTION.setter
    def FLASH_REQUIRE_PATHWAY_INTERSECTION(self, value):
        self.FLASH_REQUIRE_PATHWAY_OVERLAP = value

    @property
    def FLASH_ALLOW_NO_PATHWAY_CANDIDATES(self):
        return self.FLASH_ALLOW_LIBRARY_ONLY_FALLBACK

    @FLASH_ALLOW_NO_PATHWAY_CANDIDATES.setter
    def FLASH_ALLOW_NO_PATHWAY_CANDIDATES(self, value):
        self.FLASH_ALLOW_LIBRARY_ONLY_FALLBACK = value


@dataclass
class IterationResult:
    """单次迭代结果"""
    iteration: int
    total_seeds_before: int
    total_unknowns_before: int
    new_annotations: int
    total_candidates_scored: int
    best_scores: List[float] = field(default_factory=list)
    annotated_signals: Dict[str, str] = field(default_factory=dict)
    execution_time: float = 0.0
    provenance_summary: Dict[str, Any] = field(default_factory=dict)


# ==================== 日志配置 ====================
def setup_logging(log_level: str = "INFO") -> logging.Logger:
    log_fmt = "%(asctime)s [%(levelname)s] %(funcName)s:%(lineno)d - %(message)s"
    log_dir = Path("logs")
    log_dir.mkdir(exist_ok=True)
    handlers = [logging.StreamHandler(sys.stdout)]
    disable_file_log = str(os.environ.get("IAS_DISABLE_FILE_LOG", "")).strip().lower() in {"1", "true", "yes", "on"}
    if not disable_file_log:
        handlers.append(logging.FileHandler(log_dir / "pipeline_iterative.log", mode="w", encoding="utf-8"))
    logging.basicConfig(
        level=getattr(logging, log_level.upper()),
        format=log_fmt,
        handlers=handlers,
        force=True
    )
    return logging.getLogger(__name__)

logger = setup_logging()


TAXONOMY_PRIOR_MANIFEST_FILENAME = "taxonomy_prior_manifest.json"


@dataclass
class TaxonomyPriorData:
    requested_mode: str = "none"
    effective_mode: str = "none"
    database_path: str = ""
    loaded: bool = False
    plant_support: Dict[str, Tuple[int, int]] = field(default_factory=dict)
    target_support: Dict[str, Tuple[int, int]] = field(default_factory=dict)
    plant_max_support: int = 0
    target_max_support: int = 0
    selected_species_name: str = ""
    selected_taxon_id: str = ""
    selected_taxon_source: str = ""
    source_label: str = ""
    metadata: Dict[str, str] = field(default_factory=dict)
    warning: str = ""


_TAXONOMY_PRIOR_CACHE_LOCK = threading.Lock()
_TAXONOMY_PRIOR_CACHE: Dict[Tuple[Any, ...], TaxonomyPriorData] = {}


def _normalize_taxonomy_prior_mode(value: Any) -> str:
    mode = str(value or "none").strip().lower().replace("-", "_").replace(" ", "_")
    if mode in {"", "none", "off", "disabled", "false"}:
        return "none"
    if mode in {"plant", "plant_only", "plant_wide", "plantwide"}:
        return "plant"
    if mode in {
        "species", "selected_species", "plant_species", "plant_plus_species",
        "plant_and_species", "species_soft", "soft", "lineage_fallback",
    }:
        return "plant_plus_species"
    return "none"


def _normalize_taxonomy_prior_inchikey14(value: Any) -> str:
    text = str(value or "").strip().upper()
    if "-" in text:
        text = text.split("-", 1)[0]
    return text if re.fullmatch(r"[A-Z]{14}", text) else ""


def _taxonomy_prior_table_columns(connection: sqlite3.Connection, table: str) -> Set[str]:
    return {str(row[1]) for row in connection.execute(f'PRAGMA table_info("{table}")')}


def _load_taxonomy_prior_data(config: Config) -> TaxonomyPriorData:
    requested_mode = _normalize_taxonomy_prior_mode(getattr(config, "TAXONOMY_PRIOR_MODE", "none"))
    if not bool(getattr(config, "TAXONOMY_PRIOR_ENABLED", False)):
        requested_mode = "none"
    db_text = str(getattr(config, "TAXONOMY_PRIOR_DB_PATH", "") or "").strip()
    selected_name = str(getattr(config, "TAXONOMY_PRIOR_SELECTED_ACCEPTED_NAME", "") or "").strip()
    selected_taxon_id = str(getattr(config, "TAXONOMY_PRIOR_SELECTED_TAXON_ID", "") or "").strip()
    if requested_mode == "none":
        return TaxonomyPriorData(requested_mode="none", effective_mode="none", database_path=db_text)

    path = Path(db_text).expanduser() if db_text else Path()
    try:
        resolved = path.resolve()
        stat = resolved.stat()
        cache_key: Tuple[Any, ...] = (
            str(resolved), int(stat.st_mtime_ns), int(stat.st_size), requested_mode,
            selected_name.casefold(), selected_taxon_id,
        )
    except Exception as exc:
        return TaxonomyPriorData(
            requested_mode=requested_mode,
            effective_mode="none",
            database_path=db_text,
            warning=f"Taxonomy prior database is unavailable: {exc}",
        )

    with _TAXONOMY_PRIOR_CACHE_LOCK:
        cached = _TAXONOMY_PRIOR_CACHE.get(cache_key)
    if cached is not None:
        return cached

    data = TaxonomyPriorData(
        requested_mode=requested_mode,
        effective_mode="none",
        database_path=str(resolved),
    )
    try:
        uri = resolved.as_uri() + "?mode=ro"
        with sqlite3.connect(uri, uri=True, timeout=5.0) as connection:
            connection.row_factory = sqlite3.Row
            tables = {
                str(row[0])
                for row in connection.execute("SELECT name FROM sqlite_master WHERE type='table'")
            }
            if "plant_support" not in tables:
                raise ValueError("missing plant_support table")

            if "metadata" in tables:
                data.metadata = {
                    str(row[0]): str(row[1])
                    for row in connection.execute("SELECT key, value FROM metadata")
                }
            source_bits = [
                data.metadata.get("source_label", ""),
                data.metadata.get("dataset_name", ""),
                data.metadata.get("dataset_version", ""),
                data.metadata.get("taxonomy_backbone", ""),
            ]
            data.source_label = " / ".join(bit for bit in source_bits if bit) or resolved.name

            plant_columns = _taxonomy_prior_table_columns(connection, "plant_support")
            if not {"inchikey14", "support_count"}.issubset(plant_columns):
                raise ValueError("plant_support must contain inchikey14 and support_count")
            plant_source_expr = "source_count" if "source_count" in plant_columns else "0"
            for row in connection.execute(
                f"SELECT inchikey14, support_count, {plant_source_expr} AS source_count FROM plant_support"
            ):
                ik14 = _normalize_taxonomy_prior_inchikey14(row[0])
                if not ik14:
                    continue
                support_count = max(0, int(row[1] or 0))
                source_count = max(0, int(row[2] or 0))
                old = data.plant_support.get(ik14, (0, 0))
                data.plant_support[ik14] = (max(old[0], support_count), max(old[1], source_count))
            data.plant_max_support = max((value[0] for value in data.plant_support.values()), default=0)
            data.effective_mode = "plant"

            if requested_mode == "plant_plus_species":
                if "species" not in tables or "species_support" not in tables:
                    data.warning = "Selected-species prior is unavailable; using the plant-wide prior."
                else:
                    species_row: Optional[sqlite3.Row] = None
                    if selected_taxon_id:
                        species_row = connection.execute(
                            "SELECT species_id, species_name, taxon_id, taxon_source "
                            "FROM species WHERE taxon_id = ? LIMIT 1",
                            (selected_taxon_id,),
                        ).fetchone()
                    if species_row is None and selected_name:
                        species_row = connection.execute(
                            "SELECT species_id, species_name, taxon_id, taxon_source "
                            "FROM species WHERE species_name = ? COLLATE NOCASE LIMIT 1",
                            (selected_name,),
                        ).fetchone()
                    if species_row is None:
                        data.warning = "Selected species was not found; using the plant-wide prior."
                    else:
                        data.selected_species_name = str(species_row["species_name"] or "")
                        data.selected_taxon_id = str(species_row["taxon_id"] or "")
                        data.selected_taxon_source = str(species_row["taxon_source"] or "")
                        species_columns = _taxonomy_prior_table_columns(connection, "species_support")
                        if not {"species_id", "inchikey14", "support_count"}.issubset(species_columns):
                            raise ValueError("species_support has an incompatible schema")
                        species_source_expr = "source_count" if "source_count" in species_columns else "0"
                        for row in connection.execute(
                            f"SELECT inchikey14, support_count, {species_source_expr} AS source_count "
                            "FROM species_support WHERE species_id = ?",
                            (int(species_row["species_id"]),),
                        ):
                            ik14 = _normalize_taxonomy_prior_inchikey14(row[0])
                            if not ik14:
                                continue
                            support_count = max(0, int(row[1] or 0))
                            source_count = max(0, int(row[2] or 0))
                            old = data.target_support.get(ik14, (0, 0))
                            data.target_support[ik14] = (max(old[0], support_count), max(old[1], source_count))
                        data.target_max_support = max(
                            (value[0] for value in data.target_support.values()), default=0
                        )
                        data.effective_mode = "plant_plus_species"
            data.loaded = True
    except Exception as exc:
        data.loaded = False
        data.effective_mode = "none"
        data.plant_support.clear()
        data.target_support.clear()
        data.warning = f"Taxonomy prior could not be loaded; ranking is unchanged: {exc}"
        logger.warning(data.warning)

    with _TAXONOMY_PRIOR_CACHE_LOCK:
        _TAXONOMY_PRIOR_CACHE[cache_key] = data
    return data


def _taxonomy_prior_manifest_payload(config: Config) -> Dict[str, Any]:
    data = _load_taxonomy_prior_data(config)
    try:
        max_rank_boost = max(0.0, min(float(getattr(config, "TAXONOMY_PRIOR_MAX_RANK_BOOST", 0.05) or 0.0), 0.25))
    except Exception:
        max_rank_boost = 0.0
    return {
        "contract_version": 1,
        "written_at": datetime.now().isoformat(),
        "enabled": bool(getattr(config, "TAXONOMY_PRIOR_ENABLED", False)),
        "requested_mode": data.requested_mode,
        "effective_mode": data.effective_mode,
        "loaded": data.loaded,
        "database_path": data.database_path,
        "source_label": data.source_label,
        "selected_species": {
            "accepted_name": data.selected_species_name,
            "taxon_id": data.selected_taxon_id,
            "taxon_source": data.selected_taxon_source,
        },
        "plant_compounds": len(data.plant_support),
        "selected_species_compounds": len(data.target_support),
        "max_rank_boost": max_rank_boost,
        "hard_filter": False,
        "creates_candidates": False,
        "changes_final_score": False,
        "ranking_policy": "learned reranker first; otherwise final_score plus bounded occurrence boost",
        "warning": data.warning,
        "database_metadata": data.metadata,
    }


def write_taxonomy_prior_manifest(config: Config, output_dir: Any) -> Path:
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)
    path = output_path / TAXONOMY_PRIOR_MANIFEST_FILENAME
    path.write_text(
        json.dumps(_taxonomy_prior_manifest_payload(config), ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    return path


def _cv_record_runtime_stage(stage: str, status: str, elapsed_seconds: Optional[float] = None, **details: Any) -> None:
    """Append optional CV runtime-stage diagnostics when the CV driver enables them."""
    log_path = os.environ.get("IAS_CV_RUNTIME_STAGE_LOG_PATH", "").strip()
    if not log_path:
        return
    try:
        context: Dict[str, Any] = {}
        raw_context = os.environ.get("IAS_CV_RUNTIME_STAGE_CONTEXT_JSON", "").strip()
        if raw_context:
            parsed = json.loads(raw_context)
            if isinstance(parsed, dict):
                context.update(parsed)
        context.update(details)
        row = {
            "time": datetime.now().isoformat(),
            "stage": stage,
            "status": status,
            "elapsed_seconds": "" if elapsed_seconds is None else round(float(elapsed_seconds), 3),
            "detail_json": json.dumps(context, ensure_ascii=False, sort_keys=True),
        }
        path = Path(log_path)
        path.parent.mkdir(parents=True, exist_ok=True)
        write_header = not path.exists()
        with path.open("a", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=["time", "stage", "status", "elapsed_seconds", "detail_json"])
            if write_header:
                writer.writeheader()
            writer.writerow(row)
    except Exception:
        return


# ==================== 异常类定义 ====================
class PipelineError(Exception):
    pass

class FileValidationError(PipelineError):
    pass

class DataProcessingError(PipelineError):
    pass


def _migrate_feature_id_values(values: Iterable[Any], *, context: str) -> List[str]:
    """Migrate one input identity domain and reject mixed spellings."""
    migrated: List[str] = []
    source_by_canonical: Dict[str, str] = {}
    for index, value in enumerate(values):
        source = str(value).strip()
        canonical = migrate_feature_id(value, context=f"{context}[{index}]")
        previous = source_by_canonical.get(canonical)
        if previous is not None and previous != source:
            raise FeatureIdCollisionError(
                f"{context} contains conflicting identifiers {previous!r} and {source!r}; "
                f"both resolve to {canonical!r}."
            )
        source_by_canonical[canonical] = source
        migrated.append(canonical)
    return migrated


def _require_feature_id_list(value: Any, *, context: str) -> str:
    if value is None or str(value).strip().lower() in {'', 'nan', 'none', 'null', '<na>'}:
        return ''
    return ';'.join(
        require_feature_id(item.strip(), context=f"{context}[{index}]")
        for index, item in enumerate(str(value).split(';'))
        if item.strip()
    )


def _require_feature_ids_in_json(value: Any, *, context: str, list_values_are_ids: bool = False) -> Any:
    if value is None or str(value).strip().lower() in {'', 'nan', 'none', 'null', '<na>'}:
        return value
    if isinstance(value, str):
        try:
            payload = json.loads(value)
        except Exception:
            return value
    else:
        payload = value

    scalar_keys = {
        'feature_id', 'feature_id_a', 'feature_id_b', 'signal_id', 'signal_a', 'signal_b',
        'unknown_id', 'target_signal_id', 'source_seed_id', 'source_signal_id', 'bridge_id',
        'query_signal_id', 'source_root_id',
    }
    list_keys = {
        'root_seed_ids', 'source_root_ids', 'nam_fallback_seed_ids',
    }

    def validate(item: Any, item_context: str, *, values_are_ids: bool = False) -> Any:
        if isinstance(item, dict):
            output: Dict[str, Any] = {}
            for key, nested in item.items():
                nested_context = f"{item_context}.{key}"
                if key in scalar_keys:
                    output[key] = optional_require_feature_id(nested, context=nested_context)
                elif key in list_keys:
                    output[key] = _require_feature_id_list(nested, context=nested_context)
                else:
                    output[key] = validate(nested, nested_context)
            return output
        if isinstance(item, list):
            if values_are_ids:
                resolved = [
                    optional_require_feature_id(nested, context=f"{item_context}[{index}]")
                    for index, nested in enumerate(item)
                ]
                return [nested for nested in resolved if nested]
            return [validate(nested, f"{item_context}[{index}]") for index, nested in enumerate(item)]
        return item

    validated = validate(payload, context, values_are_ids=list_values_are_ids)
    if isinstance(value, str):
        return json.dumps(validated, ensure_ascii=False, separators=(',', ':'))
    return validated


def _require_backend_feature_id_frame(
    frame: pd.DataFrame,
    *,
    context: str,
    required_columns: Iterable[str] = (),
    optional_columns: Iterable[str] = (),
) -> pd.DataFrame:
    """Normalize Feature-ID columns as exact opaque strings at an output boundary."""
    fixed = frame.copy()
    required_set = set(required_columns)
    optional_set = set(optional_columns)
    optional_set.update({
        'feature_id', 'feature_id_a', 'feature_id_b', 'signal_id', 'signal_a', 'signal_b',
        'unknown_id', 'target_signal_id', 'source_seed_id', 'source_signal_id', 'bridge_id',
        'query_signal_id', 'source_root_id',
    } - required_set)
    for column in required_columns:
        if column not in fixed.columns:
            if fixed.empty:
                continue
            raise FeatureIdError(f"{context} is missing the required {column!r} column.")
        fixed[column] = [
            require_feature_id(value, context=f"{context} {column}[{index}]")
            for index, value in enumerate(fixed[column].tolist())
        ]
    for column in optional_set:
        if column not in fixed.columns:
            continue
        fixed[column] = [
            optional_require_feature_id(value, context=f"{context} {column}[{index}]")
            for index, value in enumerate(fixed[column].tolist())
        ]
    for column in ('root_seed_ids', 'source_root_ids', 'nam_fallback_seed_ids'):
        if column in fixed.columns:
            fixed[column] = [
                _require_feature_id_list(value, context=f"{context} {column}[{index}]")
                for index, value in enumerate(fixed[column].tolist())
            ]
    for column in ('support_seed_ids_all_json', 'support_bridges_all_json'):
        if column in fixed.columns:
            fixed[column] = [
                _require_feature_ids_in_json(
                    value,
                    context=f"{context} {column}[{index}]",
                    list_values_are_ids=True,
                )
                for index, value in enumerate(fixed[column].tolist())
            ]
    for column in ('winning_support_records_json', 'candidate_support_trace_json'):
        if column in fixed.columns:
            fixed[column] = [
                _require_feature_ids_in_json(value, context=f"{context} {column}[{index}]")
                for index, value in enumerate(fixed[column].tolist())
            ]
    return fixed


def _canonical_support_feature_ids(
    support_rows: Iterable[Dict[str, Any]],
    *,
    field_name: str,
    context: str,
) -> List[str]:
    canonical_ids: Set[str] = set()
    for index, support_row in enumerate(support_rows):
        canonical = optional_require_feature_id(
            support_row.get(field_name, ''),
            context=f'{context}[{index}]',
        )
        if canonical:
            canonical_ids.add(canonical)
    return sorted(canonical_ids)


# ==================== 数据类定义 ====================
@dataclass
class SpectrumData:
    compound_id: str
    precursor_mz: float
    rt: float
    smiles: str = ""
    adduct: str = ""
    ms2_mz: Optional[np.ndarray] = None
    ms2_intensity: Optional[np.ndarray] = None
    pubchem_cid: Optional[str] = None

    def __post_init__(self):
        if not self.compound_id:
            raise ValueError("compound_id cannot be empty")
        if self.precursor_mz <= 0:
            raise ValueError("precursor_mz must be positive")
        if self.ms2_mz is not None and self.ms2_intensity is not None:
            if len(self.ms2_mz) != len(self.ms2_intensity):
                raise ValueError("MS2 mz and intensity arrays must have same length")


@dataclass
class SupportRecord:
    unknown_id: str
    source_seed_id: str
    source_seed_iteration: int = 0
    source_seed_depth: int = 0
    source_root_ids: Tuple[str, ...] = field(default_factory=tuple)
    seed_inchikey14: str = ""
    seed_cluster: str = ""
    pathway_branch: str = ""
    support_mode: str = "direct"  # direct / frontier_2hop
    support_hop: int = 1
    bridge_id: Optional[str] = None
    bridge_edge_type: Optional[str] = None
    edge_type: Optional[str] = None
    edge_score_raw: Optional[float] = None
    edge_score_norm: Optional[float] = None
    matched_peaks: Optional[int] = None
    first_hop_score_norm: Optional[float] = None
    second_hop_score_norm: Optional[float] = None
    frontier_penalty: Optional[float] = None
    frontier_combined_support: Optional[float] = None
    pathway_anchor_seed_cid: Optional[str] = None
    pathway_distance: Optional[int] = None
    active_iteration: Optional[int] = None

    def to_dict(self) -> Dict[str, Any]:
        d = asdict(self)
        if isinstance(d.get('source_root_ids'), (list, tuple, set)):
            d['source_root_ids'] = ';'.join([str(x) for x in d['source_root_ids'] if str(x)])
        return d


@dataclass
class ScoringResult:
    unknown_id: str
    annotation_key: str
    final_score: float
    ms1_score: float = 0.0
    ms2_score: float = 0.0
    rt_score: float = 0.0
    neighbor_score: float = 0.0
    associated_seeds: Optional[List[Tuple[str, str]]] = None
    iteration: int = 0
    support_mode: str = ""
    support_hop: int = 0
    source_seed_id: str = ""
    source_seed_iteration: int = 0
    source_seed_depth: int = 0
    bridge_id: str = ""
    edge_type_used: str = ""
    winning_edge_score_norm: float = 0.0
    winning_support_count: int = 0
    winning_support_records_json: str = "[]"
    support_modes_all_json: str = "[]"
    support_seed_ids_all_json: str = "[]"
    support_bridges_all_json: str = "[]"
    root_seed_count: int = 0
    root_seed_ids: str = ""
    propagation_depth: int = 0
    candidate_support_trace_json: str = "[]"
    n_direct_supports: int = 0
    n_frontier_supports: int = 0
    n_unique_source_seeds: int = 0
    n_unique_bridges: int = 0
    neighbor_used_in_fusion: bool = False
    neighbor_evidence_mode: str = ""
    neighbor_fusion_policy: str = ""
    neighbor_score_raw: Optional[float] = None
    neighbor_score_direct: Optional[float] = None
    neighbor_score_frontier: Optional[float] = None
    neighbor_frontier_supplement: Optional[float] = None
    neighbor_struct_support_count: int = 0
    neighbor_path_only_support_count: int = 0
    query_precursor_mz: Optional[float] = None
    predicted_precursor_mz: Optional[float] = None
    query_rt: Optional[float] = None
    candidate_rt_raw: Optional[float] = None
    annotation_rt: Optional[float] = None
    candidate_rt_calibrated: Optional[float] = None
    delta_rt_raw: Optional[float] = None
    delta_rt: Optional[float] = None
    abs_delta_rt: Optional[float] = None
    rt_gate_status: str = ""
    rt_gate_factor: float = 1.0
    rt_confidence_cap: str = "high"
    ms1_ppm_diff: Optional[float] = None
    ms1_mass_accuracy_score: float = 0.0
    adduct_prior: Optional[float] = None
    adduct_prior_used_in_ms1: bool = False
    base_final_score: Optional[float] = None
    local_evidence_score: float = 0.0
    rerank_score: Optional[float] = None
    rerank_model_id: str = ""
    taxonomy_prior_plant_support_count: int = 0
    taxonomy_prior_target_support_count: int = 0
    taxonomy_prior_plant_reported: bool = False
    taxonomy_prior_target_reported: bool = False
    taxonomy_prior_log1p_plant_support: float = 0.0
    taxonomy_prior_log1p_target_support: float = 0.0
    taxonomy_prior_boost: float = 0.0
    taxonomy_prior_rank_score: Optional[float] = None
    taxonomy_prior_source: str = ""
    taxonomy_prior_target_name: str = ""
    candidate_source_type: str = ""
    candidate_graph_degree: int = 0
    candidate_degree_percentile: float = 0.0
    hub_penalty: float = 0.0
    hub_status: str = ""
    seed_support_raw: float = 0.0
    seed_support_score: float = 0.0
    downstream_reach_count: int = 0
    downstream_reach_weighted_count: float = 0.0
    downstream_reach_score: float = 0.0
    network_advantage_score: float = 0.0
    network_advantage_margin: float = 0.0
    final_score_margin: float = 0.0
    nam_gate_passed: bool = False
    auto_accept_path: str = ""
    auto_accept_reason: str = ""
    nam_fallback_seed_count: int = 0
    nam_fallback_seed_ids: str = ""
    nam_support_fallback_used: bool = False

    @property
    def pubchem_cid(self):
        return self.annotation_key

    @pubchem_cid.setter
    def pubchem_cid(self, value):
        self.annotation_key = value


ASSOCIATED_SEED_METADATA_KEYS = frozenset({
    'neighbor_mode',
    'neighbor_used_in_fusion',
    'best_adduct',
    'adduct_prior',
    'adduct_prior_used_in_ms1',
    'ms1_mass_accuracy_score',
    'ms1_ppm',
    'flash_entropy_similarity',
    'multi_ce_entries',
    'multi_ce_active',
    'best_ce',
    'requested_adduct',
    'selected_spectrum_adduct',
    'spectrum_match_mode',
    'adduct_fallback_penalty',
    'neutral_loss_rescue',
    'precursor_only_fallback',
    'neighbor_fusion_policy',
    'neighbor_score_raw',
    'neighbor_score_direct',
    'neighbor_score_frontier',
    'neighbor_frontier_supplement',
    'ms2_score_method',
    'ms2_peak_match_mode',
    'best_entry_match_mode',
})


def _split_associated_seed_entries(associated_seeds: Optional[List[Tuple[str, str]]]) -> Tuple[int, List[Tuple[str, str]]]:
    pathway_distance = 999
    clean_assoc: List[Tuple[str, str]] = []
    for seed_info in (associated_seeds or []):
        if len(seed_info) != 2:
            continue
        key = str(seed_info[0]).strip()
        if key == 'pathway_distance':
            try:
                pathway_distance = int(seed_info[1])
            except (ValueError, TypeError):
                pathway_distance = 999
            continue
        if key in ASSOCIATED_SEED_METADATA_KEYS or key.startswith('multi_ce_'):
            continue
        clean_assoc.append(seed_info)
    return pathway_distance, clean_assoc

    @property
    def candidate_rt(self):
        return self.annotation_rt

    @candidate_rt.setter
    def candidate_rt(self, value):
        self.annotation_rt = value


# ==================== 文件验证模块 ====================
class FileValidator:
    REQUIRED_FILES = {
        'MGF_PATH': {'type': 'file', 'columns': None},
        'SEED_PATH': {'type': 'file', 'columns': None, 'validator': 'seed'},
        'NETWORK_PATH': {'type': 'file', 'columns': None, 'validator': 'network'},
        'PATHWAY_PATH': {'type': 'file', 'columns': None},
        'MSP_PATH': {'type': 'any', 'columns': None},
    }

    @classmethod
    def validate_all_files(cls, config: Config) -> None:
        logger.info("Starting input file integrity checks...")
        for attr_name, requirements in cls.REQUIRED_FILES.items():
            file_path = getattr(config, attr_name)
            cls._validate_single_file(file_path, requirements)
        if getattr(config, 'USE_FLASH_HDF5_LIBRARY', False):
            flash_index_path = str(getattr(config, 'FLASH_INDEX_PATH', '') or '').strip()
            if not flash_index_path:
                raise FileValidationError("FLASH_INDEX_PATH is required when USE_FLASH_HDF5_LIBRARY=True")
            # FlashEntropySearch 的 *.flashindex 在部分版本/构建方式下可能是“目录”而不是单文件
            cls._validate_single_file(flash_index_path, {'type': 'any', 'columns': None})
            flash_h5_path = str(getattr(config, 'FLASH_METADATA_HDF5_PATH', '') or '').strip()
            if flash_h5_path:
                cls._validate_single_file(flash_h5_path, {'type': 'file', 'columns': None})
        logger.info("✅ All input files passed validation")

    @classmethod
    def _validate_single_file(cls, file_path: str, requirements: Dict) -> None:
        path = Path(file_path)
        if requirements['type'] == 'file' and not path.is_file():
            raise FileValidationError(f"Missing file: {file_path}")
        elif requirements['type'] == 'any' and not (path.is_file() or path.is_dir()):
            raise FileValidationError(f"Missing file or directory: {file_path}")

        validator = requirements.get('validator')
        if validator == 'network' and path.is_file():
            cls._validate_network_file(file_path)
        elif validator == 'seed' and path.is_file():
            cls._validate_seed_file(file_path)
        elif requirements['columns'] and path.is_file():
            cls._validate_columns(file_path, requirements['columns'])

    @classmethod
    def _read_header(cls, file_path: str) -> pd.DataFrame:
        suffix = Path(file_path).suffix.lower()
        if suffix in ['.xlsx', '.xls']:
            return pd.read_excel(file_path, nrows=0)
        return pd.read_csv(file_path, sep=None, engine='python', nrows=0)

    @classmethod
    def _validate_columns(cls, file_path: str, required_columns: Set[str]) -> None:
        try:
            df = cls._read_header(file_path)
            missing_cols = required_columns - set(df.columns)
            if missing_cols:
                raise FileValidationError(f"File {file_path} is missing required columns: {missing_cols}")
        except Exception as e:
            raise FileValidationError(f"Could not read file {file_path}: {str(e)}")

    @classmethod
    def _validate_network_file(cls, file_path: str) -> None:
        try:
            df = cls._read_header(file_path)
            cols = {str(c).strip().lower() for c in df.columns}
            accepted_pairs = [
                ('signal_a', 'signal_b'),
                ('spec_id_a', 'spec_id_b'),
                ('title_a', 'title_b'),
                ('source', 'target'),
                ('from', 'to'),
                ('a', 'b'),
            ]
            if not any(a in cols and b in cols for a, b in accepted_pairs):
                raise FileValidationError(
                    f"Could not identify edge-list columns in network file {file_path}. "
                    f"Supported formats include signal_a/signal_b and spec_id_a/spec_id_b (MetDNA3-style)."
                )
        except Exception as e:
            raise FileValidationError(f"Could not read network file {file_path}: {str(e)}")


    @classmethod
    def _validate_seed_file(cls, file_path: str) -> None:
        try:
            df = cls._read_header(file_path)
            cols = {str(c).strip().lower() for c in df.columns}
            id_candidates = {'compound_id', '上机id', 'query_title', 'title', 'spec_id'}
            anno_candidates = {
                'pmd_compound_id', 'pmd id', 'pmd_id', 'pmd compound id',
                'pubchem cid', 'inchikey14', 'inchikey', 'inchi key14',
                'annotation_primary_id', 'annotation_internal_id',
                'pms_id', 'pmsid', 'specname', 'spec_name',
                'lib_cas', 'cas', 'casrn', 'unnamed: 2', 'unnamed:2'
            }
            if not (cols & id_candidates):
                raise FileValidationError(
                    f"Seed file {file_path} is missing a signal ID column. At least one is required: "
                    f"compound_id / legacy instrument ID / query_title / spec_id"
                )
            if not (cols & anno_candidates):
                raise FileValidationError(
                    f"Seed file {file_path} is missing an annotation column. At least one is required: "
                    f"pmd_compound_id / annotation_primary_id / PMS_ID / PubChem CID / inchikey14 / lib_cas / CAS"
                )
        except Exception as e:
            raise FileValidationError(f"Could not read seed file {file_path}: {str(e)}")


# ==================== 数据读取模块 ====================
class DataLoader:
    PMD_COMPOUND_ID_COLUMN = 'pmd_compound_id'
    _PMD_ALIAS_CACHE: Dict[Tuple[str, str], Tuple[Dict[str, Tuple[str, str, int]], Set[str]]] = {}
    _PMD_META_CACHE: Dict[str, Dict[str, Dict[str, str]]] = {}
    _PMD_DISPLAY_ONLY_ALIAS_SOURCES = frozenset({
        'name', 'recommended_name', 'compound_name', 'common_name',
        'iupac_name', 'pubchem_title', 'title', 'display_name', 'label',
        'description', 'source_class', 'class',
    })

    @staticmethod
    def resolve_pmd_db_dir(pmd_db_dir: str = '', *path_hints: str) -> str:
        candidates: List[Path] = []
        for raw in [pmd_db_dir, *path_hints]:
            text = str(raw or '').strip()
            if not text:
                continue
            path = Path(text)
            if path.is_file():
                candidates.append(path.parent)
            else:
                candidates.append(path)
                if path.name:
                    candidates.append(path.parent)
        seen: Set[str] = set()
        for candidate in candidates:
            try:
                resolved = candidate.resolve()
            except Exception:
                resolved = candidate
            key = str(resolved)
            if key in seen:
                continue
            seen.add(key)
            if (resolved / 'manifest.json').is_file() and (resolved / 'compound_master.tsv').is_file():
                return str(resolved)
            if (resolved / 'compound_identifier.tsv').is_file() and (resolved / 'reaction_edge.tsv').is_file():
                return str(resolved)
        return ''

    @staticmethod
    def _normalize_pmd_compound_id_text(value: Any) -> str:
        text = DataLoader._clean_meta_text(value)
        if not text:
            return ''
        match = re.search(r'\b((?:PMD|PRPN)\d{6,})\b', text, flags=re.IGNORECASE)
        return match.group(1).upper() if match else ''

    @staticmethod
    def _pmd_alias_keys(value: Any) -> List[str]:
        text = DataLoader._clean_meta_text(value)
        if not text:
            return []
        keys: List[str] = []

        def add(key: str) -> None:
            if key and key not in keys:
                keys.append(key)

        pmd_id = DataLoader._normalize_pmd_compound_id_text(text)
        if pmd_id:
            add(f'pmd:{pmd_id}')
        ikey = DataLoader._normalize_inchikey_text(text)
        if ikey:
            add(f'inchikey:{ikey}')
        ik14 = DataLoader._normalize_inchikey14_text(text)
        if ik14:
            add(f'inchikey14:{ik14}')
        pubchem_cid = DataLoader._normalize_pubchem_cid_text(text)
        if pubchem_cid:
            add(f'pubchem:{pubchem_cid}')
        add(f'raw:{text}')
        add(f'text:{text.casefold()}')
        return keys

    @staticmethod
    def _pmd_alias_priority(source: str) -> int:
        source_l = str(source or '').strip().lower()
        if source_l in {'compound_id', 'pmd_compound_id'}:
            return 0
        if source_l in {'standard_inchikey', 'inchikey'}:
            return 5
        if source_l in {'canonical_smiles', 'isomeric_smiles', 'smiles'}:
            return 10
        if source_l in {'library_accession', 'pms_id', 'spec_name'}:
            return 20
        if source_l in {'pathway_accession', 'source_accession'}:
            return 30
        if source_l == 'inchikey14':
            return 80
        return 50

    @staticmethod
    def _is_display_only_pmd_alias_source(source: str) -> bool:
        source_l = re.sub(r'[\s\-]+', '_', str(source or '').strip().lower())
        if source_l in DataLoader._PMD_DISPLAY_ONLY_ALIAS_SOURCES:
            return True
        return source_l.endswith(('_name', '_title', '_label', '_description'))

    @staticmethod
    def _register_pmd_alias(lookup: Dict[str, Tuple[str, str, int]],
                            ambiguous_keys: Set[str],
                            alias: Any,
                            compound_id: Any,
                            source: str) -> None:
        # Human-readable names belong to display/fuzzy-search indexes.  They
        # are not chemical identity aliases: a catalog name can itself look
        # like another PRPN ID (for example PRPN000679261 is named
        # "PRPN000162067" in v26.06.05).
        if DataLoader._is_display_only_pmd_alias_source(source):
            return
        pmd_id = DataLoader._normalize_pmd_compound_id_text(compound_id)
        if not pmd_id:
            return
        priority = DataLoader._pmd_alias_priority(source)
        for key in DataLoader._pmd_alias_keys(alias):
            previous = lookup.get(key)
            if previous is not None and previous[0] != pmd_id:
                ambiguous_keys.add(key)
                if priority >= previous[2]:
                    continue
            lookup[key] = (pmd_id, str(source or ''), priority)

    @staticmethod
    def load_pmd_compound_alias_lookup(pmd_db_dir: str = '',
                                       pmd_map_path: str = '') -> Tuple[Dict[str, Tuple[str, str, int]], Set[str]]:
        release_dir = DataLoader.resolve_pmd_db_dir(pmd_db_dir, pmd_map_path)
        map_path = str(pmd_map_path or '').strip()
        cache_key = (release_dir, str(Path(map_path).resolve()) if map_path and Path(map_path).exists() else '')
        if cache_key in DataLoader._PMD_ALIAS_CACHE:
            return DataLoader._PMD_ALIAS_CACHE[cache_key]

        lookup: Dict[str, Tuple[str, str, int]] = {}
        ambiguous_keys: Set[str] = set()

        def read_identifier_file(path: Path) -> None:
            if not path.is_file():
                return
            with open(path, 'r', encoding='utf-8', errors='replace', newline='') as handle:
                reader = csv.DictReader(handle, delimiter='\t')
                for row in reader:
                    cid = row.get('compound_id', '')
                    id_type = row.get('id_type', '') or row.get('source', '') or 'identifier'
                    DataLoader._register_pmd_alias(lookup, ambiguous_keys, row.get('id_value', ''), cid, id_type)
                    DataLoader._register_pmd_alias(lookup, ambiguous_keys, cid, cid, 'compound_id')

        def read_inchikey_map(path: Path) -> None:
            if not path.is_file():
                return
            with open(path, 'r', encoding='utf-8', errors='replace', newline='') as handle:
                reader = csv.DictReader(handle, delimiter='\t')
                for row in reader:
                    cid = row.get('compound_id', '')
                    DataLoader._register_pmd_alias(lookup, ambiguous_keys, cid, cid, 'compound_id')
                    DataLoader._register_pmd_alias(lookup, ambiguous_keys, row.get('standard_inchikey', ''), cid, 'standard_inchikey')
                    DataLoader._register_pmd_alias(lookup, ambiguous_keys, row.get('inchikey14', ''), cid, 'inchikey14')

        def read_master_file(path: Path) -> None:
            if not path.is_file():
                return
            with open(path, 'r', encoding='utf-8', errors='replace', newline='') as handle:
                reader = csv.DictReader(handle, delimiter='\t')
                for row in reader:
                    cid = row.get('compound_id', '')
                    # recommended_name remains compound metadata for display
                    # and fuzzy search, never a PMD identity alias.
                    for col in ['compound_id', 'standard_inchikey', 'inchikey14', 'canonical_smiles', 'isomeric_smiles']:
                        DataLoader._register_pmd_alias(lookup, ambiguous_keys, row.get(col, ''), cid, col)

        if map_path and Path(map_path).is_file():
            explicit = Path(map_path)
            with open(explicit, 'r', encoding='utf-8', errors='replace', newline='') as handle:
                header = next(csv.reader(handle, delimiter='\t'), [])
            lower_header = {str(c).strip().lower() for c in header}
            if {'compound_id', 'id_type', 'id_value'} <= lower_header:
                read_identifier_file(explicit)
            else:
                read_inchikey_map(explicit)

        if release_dir:
            base = Path(release_dir)
            read_master_file(base / 'compound_master.tsv')
            read_identifier_file(base / 'compound_identifier.tsv')
            read_inchikey_map(base / 'inchikey14_to_compound_id_mapping.tsv')

        DataLoader._PMD_ALIAS_CACHE[cache_key] = (lookup, ambiguous_keys)
        logger.info(
            "Loaded PMD compound_id alias lookup: aliases=%d, ambiguous_aliases=%d, release=%s",
            len(lookup), len(ambiguous_keys), release_dir or 'N/A'
        )
        return lookup, ambiguous_keys

    @staticmethod
    def load_pmd_compound_metadata(pmd_db_dir: str = '',
                                   compound_ids: Optional[Iterable[str]] = None) -> Dict[str, Dict[str, str]]:
        release_dir = DataLoader.resolve_pmd_db_dir(pmd_db_dir)
        if not release_dir:
            return {}
        if release_dir not in DataLoader._PMD_META_CACHE:
            meta_by_id: Dict[str, Dict[str, str]] = {}
            master_path = Path(release_dir) / 'compound_master.tsv'
            if master_path.is_file():
                with open(master_path, 'r', encoding='utf-8', errors='replace', newline='') as handle:
                    reader = csv.DictReader(handle, delimiter='\t')
                    for row in reader:
                        cid = DataLoader._normalize_pmd_compound_id_text(row.get('compound_id', ''))
                        if not cid:
                            continue
                        meta_by_id[cid] = {
                            'pmd_compound_id': cid,
                            'internal_id': cid,
                            'compound_name': DataLoader._clean_meta_text(row.get('recommended_name', '')),
                            'formula': DataLoader._clean_meta_text(row.get('formula', '')),
                            'exact_mass': DataLoader._clean_meta_text(row.get('exact_mass', '')),
                            'canonical_smiles': DataLoader._clean_meta_text(row.get('canonical_smiles', '')),
                            'smiles': DataLoader._clean_meta_text(row.get('canonical_smiles', '') or row.get('isomeric_smiles', '')),
                            'inchikey': DataLoader._normalize_inchikey_text(row.get('standard_inchikey', '')),
                            'inchikey14': DataLoader._normalize_inchikey14_text(row.get('inchikey14', '')),
                        }
            DataLoader._PMD_META_CACHE[release_dir] = meta_by_id
            logger.info("Loaded PMD compound metadata: compounds=%d, release=%s", len(meta_by_id), release_dir)
        all_meta = DataLoader._PMD_META_CACHE.get(release_dir, {})
        if compound_ids is None:
            return dict(all_meta)
        wanted = {DataLoader._normalize_pmd_compound_id_text(x) for x in compound_ids}
        wanted.discard('')
        return {cid: dict(meta) for cid, meta in all_meta.items() if cid in wanted}

    @staticmethod
    def resolve_pmd_compound_id(value: Any,
                                pmd_db_dir: str = '',
                                pmd_map_path: str = '') -> Tuple[str, str, bool]:
        direct = DataLoader._normalize_pmd_compound_id_text(value)
        release_dir = DataLoader.resolve_pmd_db_dir(pmd_db_dir, pmd_map_path)
        if direct and not release_dir and not pmd_map_path:
            return direct, 'compound_id', False
        if not release_dir and not pmd_map_path:
            return '', '', False
        lookup, ambiguous_keys = DataLoader.load_pmd_compound_alias_lookup(release_dir, pmd_map_path)
        if direct:
            for key in DataLoader._pmd_alias_keys(direct):
                hit = lookup.get(key)
                if hit is not None:
                    return hit[0], hit[1], key in ambiguous_keys
            return '', '', False
        for key in DataLoader._pmd_alias_keys(value):
            hit = lookup.get(key)
            if hit is not None:
                return hit[0], hit[1], key in ambiguous_keys
        return '', '', False

    @staticmethod
    def _resolve_pmd_from_seed_row(row: pd.Series,
                                   lookup: Dict[str, Tuple[str, str, int]],
                                   ambiguous_keys: Set[str]) -> Tuple[str, str, bool]:
        direct_cols = [
            'pmd_compound_id', 'PMD_COMPOUND_ID', 'PMD_ID', 'pmd_id',
            'pmd compound id', 'compound_db_id', 'annotation_pmd_compound_id',
            'annotation_primary_id', 'annotation_internal_id', 'compound_id',
        ]
        for col in direct_cols:
            if col in row.index:
                direct = DataLoader._normalize_pmd_compound_id_text(row.get(col, ''))
                if direct:
                    for key in DataLoader._pmd_alias_keys(direct):
                        hit = lookup.get(key)
                        if hit is not None:
                            return hit[0], col or hit[1], key in ambiguous_keys

        probe_cols = [
            'PMS_ID', 'pms_id', 'PMSID', 'pmsid', 'SpecName', 'spec_name',
            'standard_inchikey', 'Standard_InChIKey', 'inchikey', 'InChIKey',
            'inchikey14', 'InChIKey14', 'PubChem CID', 'pubchem_cid',
            'canonical_smiles', 'isomeric_smiles', 'pubchem_smiles',
            'lib_cas', 'CAS', 'cas',
        ]
        for col in probe_cols:
            if col not in row.index:
                continue
            for key in DataLoader._pmd_alias_keys(row.get(col, '')):
                hit = lookup.get(key)
                if hit is not None:
                    return hit[0], col or hit[1], key in ambiguous_keys
        return '', '', False

    @staticmethod
    def _apply_pmd_mapping_to_seed_frame(df: pd.DataFrame,
                                         pmd_db_dir: str = '',
                                         pmd_map_path: str = '') -> pd.DataFrame:
        release_dir = DataLoader.resolve_pmd_db_dir(pmd_db_dir, pmd_map_path)
        if not release_dir and not pmd_map_path:
            if DataLoader.PMD_COMPOUND_ID_COLUMN not in df.columns:
                df[DataLoader.PMD_COMPOUND_ID_COLUMN] = np.nan
            return df

        direct_ids: List[str] = []
        if DataLoader.PMD_COMPOUND_ID_COLUMN in df.columns:
            direct_ids = [
                DataLoader._normalize_pmd_compound_id_text(value)
                for value in df[DataLoader.PMD_COMPOUND_ID_COLUMN].tolist()
            ]
        direct_complete = bool(df.shape[0]) and len(direct_ids) == len(df) and all(direct_ids)
        if direct_complete:
            # A prepared seed cache already contains release-resolved IDs.  Do
            # not rebuild the multi-million-entry alias dictionary merely to
            # resolve each ID back to itself.
            mapped_ids = list(direct_ids)
            sources = [DataLoader.PMD_COMPOUND_ID_COLUMN] * len(df)
            statuses = ['mapped'] * len(df)
            logger.info(
                "PMD seed fast path: using %d pre-resolved compound IDs without loading the alias index",
                len(mapped_ids),
            )
        else:
            lookup, ambiguous_keys = DataLoader.load_pmd_compound_alias_lookup(release_dir, pmd_map_path)
            mapped_ids = []
            sources = []
            statuses = []
            for _, row in df.iterrows():
                pmd_id, source, ambiguous = DataLoader._resolve_pmd_from_seed_row(row, lookup, ambiguous_keys)
                mapped_ids.append(pmd_id if pmd_id else np.nan)
                sources.append(source)
                statuses.append('mapped_ambiguous_alias' if pmd_id and ambiguous else ('mapped' if pmd_id else 'unmapped'))

        df = df.copy()
        df[DataLoader.PMD_COMPOUND_ID_COLUMN] = mapped_ids
        df['pmd_mapping_source'] = sources
        df['pmd_mapping_status'] = statuses

        meta_by_id = DataLoader.load_pmd_compound_metadata(release_dir, [x for x in mapped_ids if isinstance(x, str)])
        for pos, pmd_id in enumerate(mapped_ids):
            if not isinstance(pmd_id, str) or not pmd_id:
                continue
            idx = df.index[pos]
            meta = meta_by_id.get(pmd_id, {})
            if 'annotation_primary_id' not in df.columns:
                df['annotation_primary_id'] = pd.Series([None] * len(df), index=df.index, dtype=object)
            if pd.isna(df.at[idx, 'annotation_primary_id']) or not DataLoader._clean_meta_text(df.at[idx, 'annotation_primary_id']):
                df.at[idx, 'annotation_primary_id'] = pmd_id
            for col, value in [
                ('inchikey', meta.get('inchikey', '')),
                ('inchikey14', meta.get('inchikey14', '')),
                ('compound_name', meta.get('compound_name', '')),
                ('canonical_smiles', meta.get('canonical_smiles', '')),
                ('pubchem_formula', meta.get('formula', '')),
            ]:
                if not value:
                    continue
                if col not in df.columns:
                    df[col] = np.nan
                cur = df.at[idx, col]
                if pd.isna(cur) or not DataLoader._clean_meta_text(cur):
                    df.at[idx, col] = value

        n_mapped = int(pd.Series(mapped_ids).notna().sum())
        logger.info("PMD seed mapping completed: mapped=%d/%d using release=%s", n_mapped, len(df), release_dir or pmd_map_path)
        return df

    @staticmethod
    def seed_row_to_chemical_id(row: pd.Series, *, prefer_pmd: bool = False) -> str:
        pmd_id = DataLoader._normalize_pmd_compound_id_text(row.get(DataLoader.PMD_COMPOUND_ID_COLUMN, ''))
        if not pmd_id:
            pmd_id = DataLoader._normalize_pmd_compound_id_text(row.get('annotation_primary_id', ''))
        if pmd_id:
            return pmd_id
        if prefer_pmd:
            return ''
        return str(row.get('inchikey14')).strip().upper() if pd.notna(row.get('inchikey14')) else ''

    @staticmethod
    def load_mgf(file_path: str) -> Dict[str, SpectrumData]:
        logger.info(f"Loading MGF file: {file_path}")
        spectra: Dict[str, SpectrumData] = {}
        source_by_canonical: Dict[str, str] = {}
        for block in tqdm(DataLoader._iter_mgf_blocks(file_path), desc="Parsing MGF"):
            try:
                spectrum = DataLoader._parse_mgf_block(block)
                if spectrum:
                    source = str(getattr(spectrum, '_input_feature_id', spectrum.compound_id)).strip()
                    previous = source_by_canonical.get(spectrum.compound_id)
                    if previous is not None:
                        if previous != source:
                            raise FeatureIdCollisionError(
                                f"MGF Feature IDs contain conflicting identifiers {previous!r} and "
                                f"{source!r}; both resolve to {spectrum.compound_id!r}."
                            )
                        raise FeatureIdCollisionError(
                            f"MGF Feature IDs contain the duplicate identifier {source!r}."
                        )
                    source_by_canonical[spectrum.compound_id] = source
                    spectra[spectrum.compound_id] = spectrum
            except FeatureIdError:
                raise
            except Exception as e:
                logger.warning(f"Skipping invalid MGF block: {str(e)}")
        logger.info(f"Loaded {len(spectra)} spectra")
        return spectra
    @staticmethod
    def _parse_mgf_block(block: str) -> Optional[SpectrumData]:
        lines = block.strip().split('\n')
        metadata = {}
        peaks = []
        for line in lines:
            line = line.strip()
            if not line or line == 'BEGIN IONS' or line == 'END IONS':
                continue
            if '=' in line:
                key, value = line.split('=', 1)
                metadata[key.strip()] = value.strip()
            elif re.match(r'^\d', line):
                try:
                    parts = line.split()
                    if len(parts) >= 2:
                        mz = float(parts[0])
                        intensity = float(parts[1])
                        peaks.append([mz, intensity])
                except ValueError:
                    continue

        input_feature_id = metadata.get('TITLE') or metadata.get('NAME', '')
        if not input_feature_id:
            return None
        compound_id = migrate_feature_id(input_feature_id, context='MGF Feature ID')

        precursor_mz = DataLoader._extract_precursor_mz_from_mapping(metadata, default=0.0) or 0.0
        if precursor_mz <= 0:
            return None

        rt = DataLoader._extract_rt_from_mapping(metadata, default=0.0) or 0.0
        smiles = metadata.get('SMILES', '')
        adduct = DataLoader._extract_adduct_from_mapping(metadata, default='')

        if len(peaks) < Config.MIN_PEAKS:
            logger.debug(f"Skipping compound with too few peaks: {compound_id}")
            return None

        peaks_array = np.array(peaks)
        spectrum = SpectrumData(
            compound_id=compound_id,
            precursor_mz=precursor_mz,
            rt=rt,
            smiles=smiles,
            adduct=adduct,
            ms2_mz=peaks_array[:, 0],
            ms2_intensity=peaks_array[:, 1]
        )
        spectrum._input_feature_id = str(input_feature_id).strip()
        return spectrum

    @staticmethod
    def _read_table_auto(file_path: str, **kwargs) -> pd.DataFrame:
        read_kwargs = dict(kwargs)
        # Preserve identifiers such as ``001``, ``RMP0001`` and ``M0032-p``.
        # Numeric score columns are converted explicitly by their consumers.
        read_kwargs.setdefault('dtype', object)
        suffix = Path(file_path).suffix.lower()
        if suffix in ['.xlsx', '.xls']:
            return pd.read_excel(file_path, **read_kwargs)
        return pd.read_csv(file_path, sep=None, engine='python', **read_kwargs)

    @staticmethod
    def _extract_edge_columns(df: pd.DataFrame) -> Tuple[str, str, str]:
        lower_map = {str(c).strip().lstrip('\ufeff').lower(): c for c in df.columns}
        candidates = [
            ('signal_a', 'signal_b', 'correlation'),
            ('spec_id_a', 'spec_id_b', 'ms2_similarity'),
            ('title_a', 'title_b', 'ms2_similarity'),
            ('feature_id_a', 'feature_id_b', 'correlation'),
            ('source', 'target', 'generic'),
            ('from', 'to', 'generic'),
            ('a', 'b', 'generic'),
        ]
        for a, b, network_type in candidates:
            if a in lower_map and b in lower_map:
                return lower_map[a], lower_map[b], network_type
        raise DataProcessingError(
            f"Could not identify network edge columns. Available columns: {list(df.columns)}. "
            f"Provide at least signal_a/signal_b or spec_id_a/spec_id_b."
        )

    @staticmethod
    def _normalize_edge_score(series: pd.Series, absolute: bool = False) -> pd.Series:
        out = pd.to_numeric(series, errors='coerce').fillna(0.0)
        return out.abs() if absolute else out

    @staticmethod
    def _sort_and_deduplicate_edges(df: pd.DataFrame) -> pd.DataFrame:
        if df.empty:
            return df
        a = df['signal_a'].astype(str).to_numpy()
        b = df['signal_b'].astype(str).to_numpy()
        left = np.minimum(a, b)
        right = np.maximum(a, b)
        df = df.copy()
        df['signal_a'] = left
        df['signal_b'] = right
        df = df[df['signal_a'] != df['signal_b']]
        if 'edge_score' not in df.columns:
            df['edge_score'] = 1.0
        if 'n_matched_peaks' not in df.columns:
            df['n_matched_peaks'] = 0
        if 'network_type' not in df.columns:
            df['network_type'] = 'correlation'
        df['_type_priority'] = np.where(
            df['network_type'].astype(str).str.strip().str.lower().eq('ms2_similarity'),
            0,
            1,
        )
        df = df.sort_values(
            ['_type_priority', 'edge_score', 'n_matched_peaks', 'signal_a', 'signal_b'],
            ascending=[True, False, False, True, True]
        )
        # Evidence layers are independent contracts.  The same feature pair may
        # legitimately have both an MS2-similarity edge and a correlation edge;
        # collapsing those rows silently discards one source of evidence.
        df = df.drop_duplicates(subset=['signal_a', 'signal_b', 'network_type'], keep='first')
        if '_type_priority' in df.columns:
            df = df.drop(columns=['_type_priority'])
        return df.reset_index(drop=True)

    @staticmethod
    def _normalize_network_type(value: Any, default: str = 'correlation') -> str:
        text = str(value or '').strip().lower()
        if not text or text in {'nan', 'none', 'null', '<na>'}:
            return default
        if text in {'ms2_similarity', 'ms2', 'spectral', 'similarity', 'cosine'}:
            return 'ms2_similarity'
        if text in {'correlation', 'corr', 'generic', 'adjacent', 'relational'}:
            return 'correlation'
        return text



    @staticmethod
    def _build_compound_id_column(df: pd.DataFrame) -> pd.DataFrame:
        id_candidates = ['compound_id', '上机ID', 'query_title', 'title', 'spec_id']
        for col in id_candidates:
            if col in df.columns:
                if col != 'compound_id':
                    df = df.rename(columns={col: 'compound_id'})
                break
        if 'compound_id' not in df.columns:
            raise DataProcessingError(
                "Seed table is missing compound_id / legacy instrument ID / query_title / spec_id"
            )
        df = df.dropna(subset=['compound_id']).copy()
        df['compound_id'] = _migrate_feature_id_values(
            df['compound_id'].tolist(),
            context='Seed-table Feature IDs',
        )
        return df

    @staticmethod
    def _extract_seed_cas_column(df: pd.DataFrame) -> pd.DataFrame:
        cas_candidates = ['lib_cas', 'cas', 'CAS', 'CASRN', 'casrn', 'Unnamed: 2', 'Unnamed:2']
        if 'lib_cas' in df.columns:
            src = 'lib_cas'
        else:
            src = next((c for c in cas_candidates if c in df.columns), None)
        if src is None:
            if 'lib_cas' not in df.columns:
                df['lib_cas'] = np.nan
            return df
        if src != 'lib_cas':
            df['lib_cas'] = df[src]
        df['lib_cas'] = df['lib_cas'].astype(str).str.strip()
        df.loc[df['lib_cas'].isin(['', 'NAN', 'NA', 'NONE', 'NULL', '<NA>']), 'lib_cas'] = np.nan
        return df

    @staticmethod
    def _load_pubchem_map(pubchem_map_path: str) -> Optional[pd.DataFrame]:
        if pubchem_map_path is None or str(pubchem_map_path).strip() == '':
            return None
        if not Path(pubchem_map_path).is_file():
            raise FileValidationError(f"PubChem mapping file does not exist: {pubchem_map_path}")
        mdf = DataLoader._read_table_auto(pubchem_map_path)
        if mdf.empty:
            return None
        # 兼容多种列名
        ren = {}
        for old, new in [
            ('cas_query', 'lib_cas'),
            ('cas', 'lib_cas'),
            ('CAS', 'lib_cas'),
            ('PubChem CID', 'PubChem CID'),
            ('pubchem_cid', 'PubChem CID'),
            ('CID', 'PubChem CID'),
            ('InChIKey', 'inchikey'),
            ('pubchem_inchikey', 'inchikey'),
            ('pubchem_inchikey14', 'inchikey14'),
            ('InChIKey14', 'inchikey14'),
            ('canonical_smiles', 'canonical_smiles'),
            ('pubchem_canonical_smiles', 'canonical_smiles'),
            ('isomeric_smiles', 'isomeric_smiles'),
            ('pubchem_isomeric_smiles', 'isomeric_smiles'),
            ('pubchem_title', 'pubchem_title'),
            ('title', 'pubchem_title'),
            ('pubchem_iupac_name', 'pubchem_iupac_name'),
            ('iupac_name', 'pubchem_iupac_name'),
            ('molecular_formula', 'pubchem_formula'),
            ('pubchem_formula', 'pubchem_formula'),
        ]:
            if old in mdf.columns and new not in mdf.columns:
                ren[old] = new
        if ren:
            mdf = mdf.rename(columns=ren)
        if 'lib_cas' not in mdf.columns:
            raise DataProcessingError(
                "PubChem mapping file is missing a CAS column (lib_cas / cas_query / CAS)"
            )
        mdf['lib_cas'] = mdf['lib_cas'].astype(str).str.strip()
        mdf.loc[mdf['lib_cas'].isin(['', 'NAN', 'NA', 'NONE', 'NULL', '<NA>']), 'lib_cas'] = np.nan
        mdf = mdf.dropna(subset=['lib_cas']).copy()
        keep_cols = [c for c in [
            'lib_cas', 'PubChem CID', 'inchikey', 'inchikey14', 'canonical_smiles', 'isomeric_smiles',
            'pubchem_title', 'pubchem_iupac_name', 'pubchem_formula', 'PMS_ID', 'pms_id',
            'mapping_status', 'mapping_note'
        ] if c in mdf.columns]
        mdf = mdf[keep_cols].drop_duplicates(subset=['lib_cas'], keep='first')
        return mdf

    @staticmethod
    def load_seed_data(file_path: str,
                       pubchem_map_path: str = '',
                       pmd_db_dir: str = '',
                       pmd_map_path: str = '') -> Tuple[pd.DataFrame, pd.DataFrame]:
        logger.info(f"Loading seed data: {file_path}")
        try:
            df = DataLoader._read_table_auto(file_path)
            df = DataLoader._build_compound_id_column(df)
            df = DataLoader._extract_seed_cas_column(df)
            df = DataLoader._apply_pmd_mapping_to_seed_frame(df, pmd_db_dir, pmd_map_path)

            # 合并外部 PubChem 映射表（按 CAS）
            pubchem_map = DataLoader._load_pubchem_map(pubchem_map_path)
            if pubchem_map is not None and 'lib_cas' in df.columns:
                before_cols = set(df.columns)
                df = df.merge(pubchem_map, on='lib_cas', how='left', suffixes=('', '_map'))
                logger.info(
                    f"Merged PubChem mapping table by lib_cas: {pubchem_map_path} "
                    f"(added columns: {sorted(set(df.columns) - before_cols)})"
                )

            # 标准化/兼容列名
            ren = {}
            if 'InChIKey14' in df.columns and 'inchikey14' not in df.columns:
                ren['InChIKey14'] = 'inchikey14'
            if 'InChIKey' in df.columns and 'inchikey' not in df.columns:
                ren['InChIKey'] = 'inchikey'
            if ren:
                df = df.rename(columns=ren)
            # 标准化可选注释列，便于最终导出观察/检索
            primary_id_candidates = ['annotation_primary_id', 'annotation_internal_id', 'internal_id']
            primary_id_src = next((c for c in primary_id_candidates if c in df.columns), None)
            if primary_id_src is not None and 'annotation_primary_id' not in df.columns:
                df['annotation_primary_id'] = df[primary_id_src]
            if 'annotation_primary_id' not in df.columns:
                df['annotation_primary_id'] = np.nan
            df['annotation_primary_id'] = df['annotation_primary_id'].astype(str).str.strip()
            df.loc[df['annotation_primary_id'].isin(['', 'NAN', 'NA', 'NONE', 'NULL', '<NA>']), 'annotation_primary_id'] = np.nan

            pms_candidates = ['PMS_ID', 'pms_id', 'PMSID', 'pmsid', 'SpecName', 'spec_name']
            pms_src = next((c for c in pms_candidates if c in df.columns), None)
            if pms_src is not None and 'PMS_ID' not in df.columns:
                df['PMS_ID'] = df[pms_src]
            if 'PMS_ID' not in df.columns:
                df['PMS_ID'] = np.nan
            df['PMS_ID'] = df['PMS_ID'].astype(str).str.strip()
            df.loc[df['PMS_ID'].isin(['', 'NAN', 'NA', 'NONE', 'NULL', '<NA>']), 'PMS_ID'] = np.nan

            name_candidates = ['compound_name', 'Compound_Name', 'Name', 'name', 'pubchem_title', 'title']
            name_src = next((c for c in name_candidates if c in df.columns), None)
            if name_src is not None and 'compound_name' not in df.columns:
                df['compound_name'] = df[name_src]
            if 'compound_name' not in df.columns:
                df['compound_name'] = np.nan
            df['compound_name'] = df['compound_name'].astype(str).str.strip()
            df.loc[df['compound_name'].isin(['', 'NAN', 'NA', 'NONE', 'NULL', '<NA>']), 'compound_name'] = np.nan

            # 合并 _map 回填列
            for base_col in ['PubChem CID', 'inchikey', 'inchikey14', 'canonical_smiles', 'isomeric_smiles',
                             'pubchem_title', 'pubchem_iupac_name', 'pubchem_formula']:
                map_col = f"{base_col}_map"
                if map_col in df.columns:
                    if base_col not in df.columns:
                        df[base_col] = df[map_col]
                    else:
                        df[base_col] = df[base_col].where(df[base_col].notna(), df[map_col])
                    df = df.drop(columns=[map_col])

            # 标准化 PubChem CID
            if 'PubChem CID' in df.columns:
                df['PubChem CID'] = pd.to_numeric(df['PubChem CID'], errors='coerce')
                df['PubChem CID'] = df['PubChem CID'].astype('Int64').astype(str).replace('<NA>', np.nan)
            else:
                df['PubChem CID'] = np.nan

            # 标准化 InChIKey / InChIKey14
            if 'inchikey' in df.columns:
                df['inchikey'] = df['inchikey'].astype(str).str.strip().str.upper()
                df.loc[df['inchikey'].isin(['', 'NAN', 'NA', 'NONE', 'NULL', '<NA>']), 'inchikey'] = np.nan
            else:
                df['inchikey'] = np.nan

            if 'inchikey14' in df.columns:
                df['inchikey14'] = df['inchikey14'].astype(str).str.strip().str.upper()
                df.loc[df['inchikey14'].isin(['', 'NAN', 'NA', 'NONE', 'NULL', '<NA>']), 'inchikey14'] = np.nan
            elif 'inchikey' in df.columns:
                df['inchikey14'] = df['inchikey'].astype(str).str.strip().str.upper().str.split('-', n=1).str[0]
                df.loc[df['inchikey14'].isin(['', 'NAN', 'NA', 'NONE', 'NULL', '<NA>']), 'inchikey14'] = np.nan
            else:
                df['inchikey14'] = np.nan

            # PMD mode requires pmd_compound_id for reaction diffusion; legacy mode
            # still accepts annotation_primary_id / PMS_ID / PubChem / inchikey14.
            pmd_mode = bool(DataLoader.resolve_pmd_db_dir(pmd_db_dir, pmd_map_path))
            if pmd_mode:
                pmd_series = df[DataLoader.PMD_COMPOUND_ID_COLUMN].astype(str).str.strip()
                seed_mask = pmd_series.ne('') & ~pmd_series.str.upper().isin(['NAN', 'NA', 'NONE', 'NULL', '<NA>'])
            else:
                seed_mask = (
                    df['inchikey14'].notna()
                    | df['PubChem CID'].notna()
                    | df['annotation_primary_id'].notna()
                    | df['PMS_ID'].notna()
                )
            seeds = df[seed_mask].copy()
            unknowns = df[~seed_mask].copy()

            if pmd_mode:
                missing_pmd = int(df[DataLoader.PMD_COMPOUND_ID_COLUMN].isna().sum()) if DataLoader.PMD_COMPOUND_ID_COLUMN in df.columns else len(df)
                if missing_pmd > 0:
                    logger.warning(
                        "PMD mode: %d seed/input rows could not be mapped to PMD compound_id and will not diffuse through the PMD reaction graph.",
                        missing_pmd
                    )
            else:
                missing_ik = seeds['inchikey14'].isna().sum() if 'inchikey14' in seeds.columns else len(seeds)
                if missing_ik > 0:
                    logger.warning(
                        f"{missing_ik} seed records are missing inchikey14 and cannot yet participate in "
                        "pathway propagation (resolve the annotation_primary_id/PMS_ID identity and fill "
                        "InChIKey14)."
                    )

            logger.info(f"Loaded {len(seeds)} seed compounds and {len(unknowns)} unknown signals")
            return seeds, unknowns
        except FeatureIdError:
            raise
        except Exception as e:
            raise DataProcessingError(f"Failed to load seed data: {str(e)}")

    @staticmethod
    def load_network_data(file_path: str, config: Optional[Config] = None) -> pd.DataFrame:
            logger.info(f"Loading network data: {file_path}")
            try:
                cfg = config or Config()
                raw_df = DataLoader._read_table_auto(file_path)
                if raw_df.empty:
                    raise DataProcessingError(f"Network file is empty: {file_path}")

                raw_df = raw_df.copy()
                raw_df.columns = [str(c).strip().lstrip('\ufeff') for c in raw_df.columns]
                lower_map = {str(c).strip().lstrip('\ufeff').lower(): c for c in raw_df.columns}
                normalized_network = (
                    'signal_a' in lower_map
                    and 'signal_b' in lower_map
                    and any(x in lower_map for x in ['edge_score', 'dot_product', 'score', 'similarity', 'weight'])
                )

                if normalized_network:
                    col_a = lower_map['signal_a']
                    col_b = lower_map['signal_b']
                    default_network_type = 'correlation'
                else:
                    col_a, col_b, default_network_type = DataLoader._extract_edge_columns(raw_df)

                df = raw_df.rename(columns={col_a: 'signal_a', col_b: 'signal_b'}).copy()
                df = df.dropna(subset=['signal_a', 'signal_b'])
                for column in ('signal_a', 'signal_b'):
                    df[column] = [
                        migrate_feature_id(value, context=f'Network Feature ID {column}[{index}]')
                        for index, value in enumerate(df[column].tolist())
                    ]
                network_type_col = lower_map.get('network_type') or lower_map.get('edge_type')
                if network_type_col is not None:
                    df['network_type'] = raw_df[network_type_col].map(
                        lambda x: DataLoader._normalize_network_type(x, default=default_network_type)
                    )
                else:
                    df['network_type'] = default_network_type
                network_type = default_network_type

                edge_score_col = None
                matched_col = lower_map.get('n_matched_peaks') or lower_map.get('matched_peaks')

                for cand in [
                    'edge_score',
                    'edge_score_direct_adjacent',
                    'dot_product',
                    'pearson',
                    'correlation',
                    'corr',
                    'weight',
                    'similarity',
                    'score',
                    'r',
                ]:
                    if cand in lower_map:
                        edge_score_col = lower_map[cand]
                        break

                if edge_score_col is not None:
                    score_series = pd.to_numeric(raw_df[edge_score_col], errors='coerce').fillna(0.0)
                    if network_type == 'ms2_similarity':
                        df['edge_score'] = score_series.astype(float)
                    else:
                        # 对非 MS2 similarity 边（通常为相关性边）统一按绝对值处理，
                        # 与过滤日志“|score| >= threshold”以及后续传播逻辑保持一致。
                        df['edge_score'] = score_series.abs().astype(float)
                else:
                    df['edge_score'] = 1.0

                if matched_col is not None:
                    df['n_matched_peaks'] = pd.to_numeric(raw_df[matched_col], errors='coerce').fillna(0).astype(int)
                else:
                    df['n_matched_peaks'] = 0

                if edge_score_col is not None:
                    score_series = pd.to_numeric(raw_df[edge_score_col], errors='coerce').fillna(0.0).astype(float)
                    ms2_mask = df['network_type'].astype(str).str.strip().str.lower() == 'ms2_similarity'
                    df['edge_score'] = score_series.where(ms2_mask, score_series.abs())

                if df['network_type'].eq('ms2_similarity').any():
                    before = len(df)
                    ms2_mask = df['network_type'] == 'ms2_similarity'
                    keep_ms2 = ms2_mask & (
                        (df['edge_score'] >= cfg.SIMILARITY_NETWORK_MIN_DP) &
                        (df['n_matched_peaks'] >= cfg.SIMILARITY_NETWORK_MIN_MATCHED_PEAKS)
                    )
                    keep_other = ~ms2_mask
                    df = df[keep_ms2 | keep_other].copy()
                    logger.info(
                        f"MS2 similarity network filtering: {before} -> {len(df)} edges "
                        f"(dot_product >= {cfg.SIMILARITY_NETWORK_MIN_DP}, "
                        f"matched_peaks >= {cfg.SIMILARITY_NETWORK_MIN_MATCHED_PEAKS})"
                    )

                if cfg.CORRELATION_NETWORK_MIN_ABS_SCORE > 0:
                    # abundance_ml edge_score is an RF keep probability that
                    # has already passed its learned OOF threshold.  It is not
                    # a raw correlation coefficient and must not be filtered
                    # again by CORRELATION_NETWORK_MIN_ABS_SCORE.
                    learned_probability_mask = (
                        df['network_type'].astype(str).str.strip().str.lower()
                        == 'abundance_ml'
                    )
                    corr_mask = (
                        (df['network_type'] != 'ms2_similarity')
                        & ~learned_probability_mask
                    )
                    if corr_mask.any():
                        before = len(df)
                        keep_corr = corr_mask & (df['edge_score'] >= cfg.CORRELATION_NETWORK_MIN_ABS_SCORE)
                        keep_other = ~corr_mask
                        df = df[keep_corr | keep_other].copy()
                        logger.info(
                            f"Correlation network filtering: {before} -> {len(df)} edges "
                            f"(|score| >= {cfg.CORRELATION_NETWORK_MIN_ABS_SCORE})"
                        )

                df = DataLoader._sort_and_deduplicate_edges(df)

                if cfg.MAX_NETWORK_NEIGHBORS_PER_SIGNAL and cfg.MAX_NETWORK_NEIGHBORS_PER_SIGNAL > 0 and not df.empty:
                    k = int(cfg.MAX_NETWORK_NEIGHBORS_PER_SIGNAL)
                    left = df.sort_values('edge_score', ascending=False).groupby('signal_a', as_index=False).head(k)
                    right = df.sort_values('edge_score', ascending=False).groupby('signal_b', as_index=False).head(k)
                    df = pd.concat([left, right], ignore_index=True)
                    df = DataLoader._sort_and_deduplicate_edges(df)
                    logger.info(
                        f"After keeping at most the top {k} network edges per signal, {len(df)} edges remain"
                    )

                net_type_summary = df['network_type'].value_counts(dropna=False).to_dict()
                logger.info(f"Loaded {len(df)} network edges; type distribution: {net_type_summary}")
                return df[['signal_a', 'signal_b', 'edge_score', 'network_type', 'n_matched_peaks']].copy()
            except FeatureIdError:
                raise
            except Exception as e:
                raise DataProcessingError(f"Failed to load network data: {str(e)}")


    @staticmethod
    def load_pathway_data(file_path: str) -> Tuple[nx.DiGraph, Dict[str, str]]:
        """加载通路/反应对数据，构建用于邻域扩散的通路图（默认节点使用 InChIKey14）。

        兼容两类输入：
        1) **标准两列/带表头**：包含 Substrate_CID / Product_CID（可选 Substrate_SMILES / Product_SMILES）
        2) **多列且无表头（plant_reaction_pairs.tsv 这类）**：行内包含两个以上的代谢物 ID（如 Met12345），
           本函数会自动抓取 **前两个 Met\\d+** 作为 substrate/product 的锚点，
           再在其后若干列中提取 **InChIKey14** 作为节点 ID，并提取 SMILES。

        说明：
        - 自动识别分隔符：TSV(tab) 优先，其次 CSV(comma)
        - 对于多列无表头：若能解析到 InChIKey14，则图节点用 InChIKey14；否则回退到 MetID/数字 ID。
        - 不会因为某一行列数不一致而整体崩溃（坏行会跳过并计数）
        """
        logger.info(f"Loading pathway data: {file_path}")
        try:
            import csv
            from itertools import chain

            graph = nx.DiGraph()
            cid_to_smiles: Dict[str, str] = {}
            bad_rows = 0

            def _is_blank(x: str) -> bool:
                if x is None:
                    return True
                s = str(x).strip()
                return s == "" or s.lower() in {"na", "nan", "none", "null"}

            def _looks_like_smiles(s: str) -> bool:
                if _is_blank(s):
                    return False
                s = str(s).strip()
                if '>>' in s:
                    return False
                good_chars = set('CNOPSFIBrcnop[]()=#@+-/\\0123456789')
                hit = sum((c in good_chars) for c in s)
                return hit / max(len(s), 1) > 0.6 and any(c.isalpha() for c in s)

            met_re = re.compile(r'^(Met\\d+)$')
            pubchem_re = re.compile(r'^(\d{3,})$')
            ikey14_re = re.compile(r'^[A-Z]{14}$')
            ikey_full_re = re.compile(r'^[A-Z]{14}-[A-Z]{10}-[A-Z]$')

            def _extract_pair_from_row(row: list) -> Tuple[str, str, int, int]:
                met_pos = [(i, v.strip()) for i, v in enumerate(row) if v and met_re.match(v.strip())]
                if len(met_pos) >= 2:
                    return met_pos[0][1], met_pos[1][1], met_pos[0][0], met_pos[1][0]
                num_pos = [(i, v.strip()) for i, v in enumerate(row) if v and pubchem_re.match(v.strip())]
                if len(num_pos) >= 2:
                    return num_pos[0][1], num_pos[1][1], num_pos[0][0], num_pos[1][0]
                if len(row) >= 2:
                    return row[0].strip(), row[1].strip(), 0, 1
                return '', '', -1, -1

            def _extract_smiles_near(row: list, pos: int) -> str:
                for j in range(pos + 1, min(len(row), pos + 8)):
                    cand = (row[j] or '').strip()
                    if _looks_like_smiles(cand):
                        return cand
                return ''

            def _extract_ikey14_near(row: list, pos: int) -> str:
                for j in range(pos + 1, min(len(row), pos + 13)):
                    tok = (row[j] or '').strip().upper()
                    if _is_blank(tok):
                        continue
                    if ikey_full_re.match(tok):
                        return tok.split('-', 1)[0]
                    if ';' in tok:
                        first = tok.split(';', 1)[0].strip()
                        if ikey_full_re.match(first):
                            return first.split('-', 1)[0]
                    if ikey14_re.match(tok):
                        return tok
                return ''

            with open(file_path, 'r', encoding='utf-8', errors='replace', newline='') as f:
                first_line = f.readline()
                while first_line and (not first_line.strip() or first_line.lstrip().startswith('#')):
                    first_line = f.readline()

                if not first_line:
                    logger.warning('Pathway file is empty or contains only comments; returning an empty graph')
                    return graph, cid_to_smiles

                delim = '\t' if first_line.count('\t') >= first_line.count(',') else ','
                first_row = next(csv.reader([first_line], delimiter=delim))
                first_row = [x.strip() for x in first_row]

                colmap_exact: Dict[str, int] = {c: i for i, c in enumerate(first_row)}
                colmap_lower: Dict[str, int] = {c.lower(): i for i, c in enumerate(first_row)}
                endpoint_pairs = [
                    ('Substrate_CID', 'Product_CID'),
                    ('substrate_compound_id', 'product_compound_id'),
                    ('source_compound_id', 'target_compound_id'),
                    ('compound_id_a', 'compound_id_b'),
                ]
                selected_pair = next(
                    ((a, b) for a, b in endpoint_pairs if a in colmap_exact and b in colmap_exact),
                    None
                )
                if selected_pair is None:
                    selected_pair = next(
                        ((a, b) for a, b in endpoint_pairs if a.lower() in colmap_lower and b.lower() in colmap_lower),
                        None
                    )
                has_header = selected_pair is not None
                colmap: Dict[str, int] = colmap_exact if has_header else {}

                sub_idx = (colmap_exact.get(selected_pair[0]) if selected_pair and selected_pair[0] in colmap_exact else colmap_lower.get(selected_pair[0].lower())) if has_header else None
                prod_idx = (colmap_exact.get(selected_pair[1]) if selected_pair and selected_pair[1] in colmap_exact else colmap_lower.get(selected_pair[1].lower())) if has_header else None
                sub_smiles_idx = colmap.get('Substrate_SMILES', colmap_lower.get('substrate_smiles')) if has_header else None
                prod_smiles_idx = colmap.get('Product_SMILES', colmap_lower.get('product_smiles')) if has_header else None

                pending_first = [] if has_header else [first_row]
                reader = csv.reader(f, delimiter=delim)

                for row in chain(pending_first, reader):
                    if not row:
                        continue
                    if len(row) == 1 and (not row[0].strip() or row[0].lstrip().startswith('#')):
                        continue

                    try:
                        row = [x.strip() for x in row]

                        if has_header:
                            sub_cid = row[sub_idx] if sub_idx is not None and sub_idx < len(row) else ''
                            prod_cid = row[prod_idx] if prod_idx is not None and prod_idx < len(row) else ''
                            if _is_blank(sub_cid) or _is_blank(prod_cid):
                                continue

                            sub_key = DataLoader._normalize_pathway_node_id(sub_cid)
                            prod_key = DataLoader._normalize_pathway_node_id(prod_cid)
                            if _is_blank(sub_key) or _is_blank(prod_key) or sub_key == prod_key:
                                continue

                            graph.add_edge(sub_key, prod_key)

                            if sub_smiles_idx is not None and sub_smiles_idx < len(row):
                                ssm = row[sub_smiles_idx]
                                if not _is_blank(ssm):
                                    cid_to_smiles.setdefault(sub_key, ssm)
                            if prod_smiles_idx is not None and prod_smiles_idx < len(row):
                                psm = row[prod_smiles_idx]
                                if not _is_blank(psm):
                                    cid_to_smiles.setdefault(prod_key, psm)
                        else:
                            sub_raw, prod_raw, sub_pos, prod_pos = _extract_pair_from_row(row)
                            if _is_blank(sub_raw) or _is_blank(prod_raw):
                                continue

                            sub_smiles = _extract_smiles_near(row, sub_pos) if sub_pos >= 0 else ''
                            prod_smiles = _extract_smiles_near(row, prod_pos) if prod_pos >= 0 else ''

                            sub_key = _extract_ikey14_near(row, sub_pos) if sub_pos >= 0 else ''
                            prod_key = _extract_ikey14_near(row, prod_pos) if prod_pos >= 0 else ''

                            if _is_blank(sub_key):
                                sub_key = DataLoader._normalize_pathway_node_id(sub_raw)
                            if _is_blank(prod_key):
                                prod_key = DataLoader._normalize_pathway_node_id(prod_raw)

                            if _is_blank(sub_key) or _is_blank(prod_key) or sub_key == prod_key:
                                continue

                            graph.add_edge(sub_key, prod_key)

                            if sub_smiles and not _is_blank(sub_smiles):
                                cid_to_smiles.setdefault(sub_key, sub_smiles)
                            if prod_smiles and not _is_blank(prod_smiles):
                                cid_to_smiles.setdefault(prod_key, prod_smiles)

                    except Exception:
                        bad_rows += 1
                        continue

                if bad_rows > 0:
                    logger.warning(
                        f"Skipped {bad_rows} malformed or inconsistent rows while parsing the pathway "
                        f"file (delimiter='{delim}')"
                    )

            pmd_dir = DataLoader.resolve_pmd_db_dir('', file_path)
            if pmd_dir:
                missing_smiles = [
                    str(n) for n in graph.nodes()
                    if DataLoader._normalize_pmd_compound_id_text(n) and str(n) not in cid_to_smiles
                ]
                if missing_smiles:
                    for cid, meta in DataLoader.load_pmd_compound_metadata(pmd_dir, missing_smiles).items():
                        smiles = DataLoader._clean_meta_text(meta.get('canonical_smiles', '') or meta.get('smiles', ''))
                        if smiles:
                            cid_to_smiles.setdefault(cid, smiles)
            logger.info(
                f"Built pathway graph: {graph.number_of_nodes()} nodes, {graph.number_of_edges()} edges"
            )
            logger.info(f"Obtained SMILES for {len(cid_to_smiles)} compounds in the pathway graph")
            return graph, cid_to_smiles

        except Exception as e:
            raise DataProcessingError(f"Failed to load pathway data: {str(e)}")
    @staticmethod
    def _remap_prediction_entries_to_pmd(all_entries: Dict[str, List[Dict[str, Any]]],
                                         pmd_db_dir: str = '',
                                         pmd_map_path: str = '') -> Dict[str, List[Dict[str, Any]]]:
        release_dir = DataLoader.resolve_pmd_db_dir(pmd_db_dir, pmd_map_path)
        if not release_dir and not pmd_map_path:
            return all_entries
        remapped: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
        mapped = 0
        for raw_cid, entries in all_entries.items():
            pmd_id, _, _ = DataLoader.resolve_pmd_compound_id(raw_cid, release_dir, pmd_map_path)
            target_id = pmd_id or str(raw_cid)
            if pmd_id:
                mapped += 1
            remapped[target_id].extend(entries)
        logger.info("PMD library candidate remap completed: mapped_candidate_ids=%d/%d", mapped, len(all_entries))
        return remapped

    @staticmethod
    def load_library_predictions(lib_source: str,
                                 ce_target: float = 30.0,
                                 pmd_db_dir: str = '',
                                 pmd_map_path: str = '') -> Tuple[Dict[str, float], Dict[str, np.ndarray], Dict[str, List[Dict[str, Any]]]]:
        """统一读取预测库/谱库信息（用于检索候选的 RT + MS2 peaks）。

        支持输入为文件或目录（会递归搜索）：
          - MSP: *.msp
          - MGF: *.mgf
          - HDF5: *.hdf5/*.h5

        严格多CE模式下，不再为每个化合物只保留一张代表谱，而是保留该 candidate
        的全部 CE 条目。与此同时，仍派生一个 default RT / default peaks 供旧逻辑、
        冲突解析和诊断复用。
        返回：
            cid_to_rt: Dict[compound_id -> default RT(min)]
            cid_to_peaks: Dict[compound_id -> default peaks ndarray(N,2)]
            cid_to_library_entries: Dict[compound_id -> List[entry]]
        """
        logger.info(f"Loading prediction library (msp/mgf/hdf5 supported): {lib_source}")
        try:
            files = DataLoader._collect_prediction_files(lib_source)
            if not files:
                raise FileValidationError(
                    f"Prediction library path is invalid or contains no supported files: {lib_source}"
                )

            all_entries: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
            for file_path in tqdm(files, desc="Loading prediction library files"):
                ext = Path(file_path).suffix.lower()
                if ext == '.msp':
                    DataLoader._load_msp_file_predictions(file_path, all_entries)
                elif ext == '.mgf':
                    DataLoader._load_mgf_file_predictions(file_path, all_entries)
                elif ext in ('.hdf5', '.h5', '.hdf'):
                    DataLoader._load_hdf5_file_predictions(file_path, all_entries)
                else:
                    continue

            all_entries = DataLoader._remap_prediction_entries_to_pmd(all_entries, pmd_db_dir, pmd_map_path)
            cid_to_library_entries: Dict[str, List[Dict[str, Any]]] = {}
            cid_to_rt: Dict[str, float] = {}
            cid_to_peaks: Dict[str, np.ndarray] = {}
            n_entries = 0
            for cid, entries in all_entries.items():
                norm_entries = DataLoader._finalize_library_entries(entries)
                if not norm_entries:
                    continue
                cid_to_library_entries[cid] = norm_entries
                n_entries += len(norm_entries)
                default_entry = DataLoader._choose_default_library_entry(norm_entries, ce_target)
                if default_entry is not None:
                    if default_entry.get('rt') is not None:
                        cid_to_rt[cid] = float(default_entry.get('rt') or 0.0)
                    peaks = default_entry.get('peaks')
                    if isinstance(peaks, np.ndarray):
                        cid_to_peaks[cid] = peaks
            n_with_rt = int(sum(1 for v in cid_to_rt.values() if float(v) > 0))
            logger.info(
                f"Prediction library loaded: {len(cid_to_library_entries)} compounds, {n_entries} CE "
                f"spectra (files={len(files)}, defaults with RT={n_with_rt})"
            )
            return cid_to_rt, cid_to_peaks, cid_to_library_entries
        except Exception as e:
            raise DataProcessingError(f"Failed to load prediction library: {str(e)}")

    @staticmethod
    def load_msp_predictions(msp_source: str,
                             ce_target: float = 30.0,
                             pmd_db_dir: str = '',
                             pmd_map_path: str = '') -> Tuple[Dict[str, float], Dict[str, np.ndarray], Dict[str, List[Dict[str, Any]]]]:
        """兼容旧接口：原本只支持 MSP，现在也支持 MGF/HDF5。"""
        return DataLoader.load_library_predictions(msp_source, ce_target=ce_target, pmd_db_dir=pmd_db_dir, pmd_map_path=pmd_map_path)

    # ---------- 预测库读取：工具函数 ----------
    @staticmethod
    def _collect_prediction_files(lib_source: str) -> List[str]:
        """收集预测库文件（支持文件/目录，目录会递归）。"""
        p = Path(lib_source)
        if p.is_file():
            return [str(p)]
        if not p.is_dir():
            return []
        exts = {'.msp', '.mgf', '.hdf5', '.h5', '.hdf'}
        files: List[str] = []
        for root, _, filenames in os.walk(str(p)):
            for fn in filenames:
                if Path(fn).suffix.lower() in exts:
                    files.append(str(Path(root) / fn))
        files.sort()
        return files

    @staticmethod
    def _append_library_prediction(all_entries: Dict[str, List[Dict[str, Any]]],
                                   compound_id: str,
                                   rt: Optional[float],
                                   peaks: np.ndarray,
                                   ce: Optional[float],
                                   source: str,
                                   precursor_mz: Optional[float] = None,
                                   adduct: str = '') -> None:
        compound_id = str(compound_id).strip()
        if not compound_id or peaks is None:
            return
        arr = np.asarray(peaks, dtype=np.float32)
        if arr.ndim != 2 or arr.shape[0] == 0 or arr.shape[1] < 2:
            return
        arr = arr[:, :2]
        rt_val = None
        try:
            if rt is not None and np.isfinite(float(rt)):
                rt_val = float(rt)
        except Exception:
            rt_val = None
        ce_val = None
        try:
            if ce is not None and np.isfinite(float(ce)):
                ce_val = float(ce)
        except Exception:
            ce_val = None
        prec_val = None
        try:
            if precursor_mz is not None and np.isfinite(float(precursor_mz)):
                prec_val = float(precursor_mz)
        except Exception:
            prec_val = None
        adduct_val = DataLoader._normalize_adduct_text(adduct)
        all_entries[compound_id].append({
            'ce': ce_val,
            'rt': rt_val,
            'peaks': arr,
            'precursor_mz': prec_val,
            'adduct': adduct_val,
            'source': str(source),
        })

    @staticmethod
    def _library_entry_key(entry: Dict[str, Any]) -> Tuple[Any, Any, Any, Any, Any]:
        ce = entry.get('ce', None)
        rt = entry.get('rt', None)
        peaks = entry.get('peaks', None)
        precursor_mz = entry.get('precursor_mz', None)
        adduct = DataLoader._normalize_adduct_text(entry.get('adduct', ''))
        n_peaks = int(peaks.shape[0]) if isinstance(peaks, np.ndarray) else 0
        return (
            'NA' if ce is None else round(float(ce), 6),
            'NA' if rt is None else round(float(rt), 6),
            'NA' if precursor_mz is None else round(float(precursor_mz), 6),
            adduct or 'NA',
            n_peaks,
        )

    @staticmethod
    def _finalize_library_entries(entries: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
        if not entries:
            return []
        dedup: Dict[Tuple[Any, Any, Any, Any, Any], Dict[str, Any]] = {}
        for entry in entries:
            key = DataLoader._library_entry_key(entry)
            prev = dedup.get(key)
            cur_peaks = entry.get('peaks')
            cur_n = int(cur_peaks.shape[0]) if isinstance(cur_peaks, np.ndarray) else 0
            if prev is None:
                dedup[key] = entry
                continue
            prev_peaks = prev.get('peaks')
            prev_n = int(prev_peaks.shape[0]) if isinstance(prev_peaks, np.ndarray) else 0
            prev_has_rt = prev.get('rt') is not None
            cur_has_rt = entry.get('rt') is not None
            if cur_n > prev_n or (cur_n == prev_n and cur_has_rt and not prev_has_rt):
                dedup[key] = entry
        out = list(dedup.values())
        out.sort(key=lambda x: (
            float('inf') if x.get('ce') is None else float(x.get('ce')),
            float('inf') if x.get('rt') is None else float(x.get('rt')),
            -(int(x.get('peaks').shape[0]) if isinstance(x.get('peaks'), np.ndarray) else 0)
        ))
        return out

    @staticmethod
    def _choose_default_library_entry(entries: List[Dict[str, Any]], ce_target: float) -> Optional[Dict[str, Any]]:
        if not entries:
            return None
        best = None
        best_key = None
        for entry in entries:
            ce = entry.get('ce', None)
            rt = entry.get('rt', None)
            peaks = entry.get('peaks', None)
            n_peaks = int(peaks.shape[0]) if isinstance(peaks, np.ndarray) else 0
            ce_diff = float('inf') if ce is None else abs(float(ce) - float(ce_target))
            key = (ce_diff, -n_peaks, 0 if rt is not None and float(rt) > 0 else 1)
            if best_key is None or key < best_key:
                best = entry
                best_key = key
        return best

    @staticmethod
    def _scalarize_metadata_value(value: Any) -> Any:
        if value is None:
            return None
        try:
            if isinstance(value, bytes):
                return value.decode('utf-8', errors='replace').strip()
        except Exception:
            pass
        try:
            if isinstance(value, np.ndarray):
                if value.size == 0:
                    return None
                if value.ndim == 0:
                    return DataLoader._scalarize_metadata_value(value.item())
                return DataLoader._scalarize_metadata_value(value.reshape(-1)[0])
        except Exception:
            pass
        if isinstance(value, (list, tuple)):
            if len(value) == 0:
                return None
            return DataLoader._scalarize_metadata_value(value[0])
        return value

    @staticmethod
    def _parse_first_float(value: Any) -> Optional[float]:
        value = DataLoader._scalarize_metadata_value(value)
        if value is None:
            return None
        if isinstance(value, (int, float, np.integer, np.floating)):
            try:
                fv = float(value)
                return fv if np.isfinite(fv) else None
            except Exception:
                return None
        s = str(value).strip()
        if not s:
            return None
        s = s.strip('[](){}')
        if ',' in s:
            s = s.split(',', 1)[0].strip()
        m = re.search(r'[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?', s)
        if not m:
            return None
        try:
            fv = float(m.group(0))
            return fv if np.isfinite(fv) else None
        except Exception:
            return None

    @staticmethod
    def _to_rt_minutes(value: Any, key: str = '') -> Optional[float]:
        rt = DataLoader._parse_first_float(value)
        if rt is None:
            return None
        lk = str(key or '').strip().lower()
        if any(token in lk for token in ['millisecond', 'milliseconds', 'msec', 'msecs', 'rt_ms', 'rtinmilliseconds']):
            return rt / 60000.0
        if any(token in lk for token in ['second', 'seconds', 'rt_sec', 'rt_seconds', 'rtinseconds']):
            return rt / 60.0
        if lk in {'retentiontime', 'retention_time'}:
            return rt / 60.0 if rt > 200 else rt
        return rt

    @staticmethod
    def _extract_rt_from_mapping(meta: Dict[str, Any], default: Optional[float] = 0.0) -> Optional[float]:
        if not meta:
            return default
        preferred_keys = [
            'PREDICTED_RT', 'Predicted_RT', 'predicted_rt',
            'PREDICTEDRETENTIONTIME', 'predictedRetentionTime', 'predicted_retention_time',
            'RTINMINUTES', 'rtinminutes', 'RT_MINUTES', 'rt_minutes', 'RT_MIN', 'rt_min',
            'RETENTION_TIME_MIN', 'retention_time_min', 'retention_time_minutes', 'RETENTION_TIME_MINUTES',
            'RT', 'rt',
            'RETENTIONTIME', 'retentiontime', 'RETENTION_TIME', 'retention_time',
            'RTINSECONDS', 'rtinseconds', 'RT_SECONDS', 'rt_seconds', 'RT_SEC', 'rt_sec'
        ]
        for key in preferred_keys:
            if key in meta:
                rt = DataLoader._to_rt_minutes(meta.get(key), key)
                if rt is not None:
                    return rt
        for key, value in meta.items():
            lk = str(key).strip().lower()
            if 'retention' in lk or lk.startswith('rt'):
                rt = DataLoader._to_rt_minutes(value, key)
                if rt is not None:
                    return rt
        return default

    @staticmethod
    def _extract_precursor_mz_from_mapping(meta: Dict[str, Any], default: Optional[float] = None) -> Optional[float]:
        if not meta:
            return default
        for key in [
            'PEPMASS', 'pepmass', 'PRECURSOR_MZ', 'precursor_mz', 'precursorMz', 'PRECURSORMZ', 'precursormz',
            'PARENTMASS', 'parentmass', 'PRECURSOR', 'precursor'
        ]:
            if key in meta:
                mz = DataLoader._parse_first_float(meta.get(key))
                if mz is not None and mz > 0:
                    return mz
        return default

    @staticmethod
    def _normalize_adduct_text(value: Any) -> str:
        raw = DataLoader._clean_meta_text(value)
        if not raw:
            return ''
        normalized = (
            raw.upper()
            .replace(' ', '')
            .replace('−', '-')
            .replace('–', '-')
            .replace('—', '-')
        ).strip()
        if not normalized:
            return ''
        normalized = normalized.strip('[]')
        normalized = normalized.replace('ACN', 'CH3CN').replace('MEOH', 'CH3OH')
        normalized = normalized.replace('1M+', 'M+')
        mapping = {
            'M+': '[M]+',
            'M+H+': '[M+H]+',
            'M+NH4+': '[M+NH4]+',
            'M+NA+': '[M+Na]+',
            'M+K+': '[M+K]+',
            'M-H2O+H+': '[M-H2O+H]+',
            'M-2H2O+H+': '[M-2H2O+H]+',
            '2M+H+': '[2M+H]+',
            '2M+NH4+': '[2M+NH4]+',
            '2M+NA+': '[2M+Na]+',
            'M+CH3CN+H+': '[M+CH3CN+H]+',
            'M+CH3OH+H+': '[M+CH3OH+H]+',
        }
        if normalized in mapping:
            return mapping[normalized]
        token = re.sub(r'[^A-Z0-9+\\-]', '', normalized)
        return mapping.get(token, '')

    @staticmethod
    def _extract_adduct_from_mapping(meta: Dict[str, Any], default: str = '') -> str:
        if not meta:
            return default
        preferred_keys = [
            'ADDUCT', 'adduct', 'ADDUCT_TYPE', 'adduct_type',
            'PRECURSORTYPE', 'precursortype', 'PRECURSOR_TYPE', 'precursor_type',
            'ION', 'ion', 'IONTYPE', 'iontype', 'ION_TYPE', 'ion_type',
        ]
        for key in preferred_keys:
            if key in meta:
                adduct = DataLoader._normalize_adduct_text(meta.get(key))
                if adduct:
                    return adduct
        for key, value in meta.items():
            lk = str(key).strip().lower()
            if 'adduct' in lk or 'precursor' in lk or 'ion' in lk:
                adduct = DataLoader._normalize_adduct_text(value)
                if adduct:
                    return adduct
        for key in ['TITLE', 'title', 'NAME', 'name', 'SCANS', 'scans']:
            if key in meta:
                adduct = DataLoader._normalize_adduct_text(meta.get(key))
                if adduct:
                    return adduct
        return default

    @staticmethod
    def _resolve_hdf5_group_index_path(file_path: str, preferred_path: str = '') -> str:
        preferred = str(preferred_path or '').strip()
        if preferred:
            return preferred
        path = Path(file_path)
        return str(path.with_name(path.name + '.candidate_groups.tsv'))

    @staticmethod
    def _group_path_from_spec_path(spec_path: str) -> str:
        parts = [part for part in str(spec_path or '').strip('/').split('/') if part]
        if len(parts) >= 4 and parts[-1] == 'spec':
            return '/' + '/'.join(parts[:-2])
        return ''

    @staticmethod
    def _decode_meta_scalar(value: Any) -> str:
        scalar = DataLoader._scalarize_metadata_value(value)
        if scalar is None:
            return ''
        if isinstance(scalar, bytes):
            try:
                return scalar.decode('utf-8', errors='replace').strip()
            except Exception:
                return ''
        return str(scalar).strip()

    @staticmethod
    def _build_hdf5_group_record(spec_path: str, meta: Dict[str, Any]) -> Optional[Dict[str, str]]:
        group_path = DataLoader._group_path_from_spec_path(spec_path)
        if not group_path:
            return None
        raw_id = ''
        for key in ['pubchem_cid', 'CID', 'cid', 'spec_name', 'compound_id', 'name', 'TITLE']:
            if key in meta:
                raw_id = DataLoader._clean_meta_text(meta.get(key))
                if raw_id:
                    break
        if not raw_id:
            parts = str(spec_path).split('/')
            pred_part = next((p for p in parts if p.startswith('pred_')), None)
            raw_id = pred_part if pred_part is not None else (parts[0] if parts else '')

        ikey = ''
        for key in ['inchikey', 'InChIKey', 'ikey', 'IKey']:
            ikey = DataLoader._normalize_inchikey_text(meta.get(key, ''))
            if ikey:
                break
        ik14 = ''
        for key in ['inchikey14', 'InChIKey14', 'ikey14', 'IKey14']:
            ik14 = DataLoader._normalize_inchikey14_text(meta.get(key, ''))
            if ik14:
                break
        if not ik14 and ikey:
            ik14 = DataLoader._normalize_inchikey14_text(ikey)

        pmd_compound_id = DataLoader._normalize_pmd_compound_id_text(meta.get('pmd_compound_id', '') or meta.get('PMD_COMPOUND_ID', '') or meta.get('compound_id', '') or raw_id)

        pubchem_cid = ''
        for key in ['pubchem_cid', 'CID', 'cid']:
            pubchem_cid = DataLoader._normalize_pubchem_cid_text(meta.get(key, ''))
            if pubchem_cid:
                break

        candidate_id = pmd_compound_id or ik14 or pubchem_cid or DataLoader._normalize_lib_id(raw_id)
        if not candidate_id:
            return None

        pms_id = ''
        for key in ['PMS_ID', 'pms_id', 'spec_name', 'SpecName']:
            pms_id = DataLoader._clean_meta_text(meta.get(key, ''))
            if pms_id:
                break

        compound_name = ''
        for key in ['name', 'Name', 'TITLE', 'title', 'compound_name', 'pubchem_title']:
            compound_name = DataLoader._clean_meta_text(meta.get(key, ''))
            if compound_name:
                break

        smiles = ''
        for key in ['smiles', 'SMILES', 'Smiles', 'canonical_smiles', 'CanonicalSMILES']:
            smiles = DataLoader._clean_meta_text(meta.get(key, ''))
            if smiles:
                break

        rt = DataLoader._extract_rt_from_mapping(meta, default=None)
        precursor_mz = DataLoader._extract_precursor_mz_from_mapping(meta, default=None)
        adduct = DataLoader._extract_adduct_from_mapping(meta, default='')

        return {
            'candidate_id': DataLoader._clean_meta_text(candidate_id),
            'pmd_compound_id': DataLoader._normalize_pmd_compound_id_text(pmd_compound_id),
            'inchikey14': DataLoader._normalize_inchikey14_text(ik14),
            'pubchem_cid': DataLoader._normalize_pubchem_cid_text(pubchem_cid),
            'pms_id': DataLoader._clean_meta_text(pms_id),
            'compound_name': DataLoader._clean_meta_text(compound_name),
            'smiles': DataLoader._clean_meta_text(smiles),
            'rt': '' if rt is None else str(float(rt)),
            'precursor_mz': '' if precursor_mz is None else str(float(precursor_mz)),
            'adduct': DataLoader._normalize_adduct_text(adduct),
            'group_path': group_path,
            'spec_path': str(spec_path).strip(),
        }

    @staticmethod
    def build_hdf5_group_index(file_path: str, preferred_path: str = '') -> str:
        if not HAS_H5PY:
            raise DataProcessingError("h5py is required to build the HDF5 group index")
        index_path = DataLoader._resolve_hdf5_group_index_path(file_path, preferred_path=preferred_path)
        index_file = Path(index_path)
        index_file.parent.mkdir(parents=True, exist_ok=True)
        records_by_group: Dict[str, Dict[str, str]] = {}
        with h5py.File(file_path, 'r') as f:
            def visitor(name, obj):
                try:
                    import h5py as _h5
                    if not (isinstance(obj, _h5.Dataset) and name.endswith('/spec')):
                        return
                    group_path = DataLoader._group_path_from_spec_path(name)
                    if not group_path or group_path in records_by_group:
                        return
                    parent = obj.parent
                    meta = {str(k): DataLoader._decode_meta_scalar(v) for k, v in parent.attrs.items()}
                    record = DataLoader._build_hdf5_group_record(name, meta)
                    if record is not None:
                        records_by_group[group_path] = record
                except Exception:
                    return

            f.visititems(visitor)

        fieldnames = [
            'candidate_id', 'pmd_compound_id', 'inchikey14', 'pubchem_cid', 'pms_id', 'compound_name', 'smiles',
            'rt', 'precursor_mz', 'adduct', 'group_path', 'spec_path',
        ]
        with open(index_file, 'w', encoding='utf-8', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter='\t')
            writer.writeheader()
            for group_path in sorted(records_by_group.keys()):
                writer.writerow(records_by_group[group_path])
        logger.info("HDF5 group index generated: %s (groups=%d)", index_file, len(records_by_group))
        return str(index_file)

    @staticmethod
    def load_hdf5_group_index(file_path: str, preferred_path: str = '') -> List[Dict[str, str]]:
        index_path = DataLoader._resolve_hdf5_group_index_path(file_path, preferred_path=preferred_path)
        if not Path(index_path).is_file():
            index_path = DataLoader.build_hdf5_group_index(file_path, preferred_path=preferred_path)
        records: List[Dict[str, str]] = []
        with open(index_path, 'r', encoding='utf-8', newline='') as f:
            reader = csv.DictReader(f, delimiter='\t')
            for row in reader:
                records.append({str(k): DataLoader._clean_meta_text(v) for k, v in row.items()})
        return records

    @staticmethod
    def _normalize_pathway_node_id(raw_id: Any) -> str:
        pmd_id = DataLoader._normalize_pmd_compound_id_text(raw_id)
        if pmd_id:
            return pmd_id
        return DataLoader._normalize_lib_id(str(raw_id))

    @staticmethod
    def _normalize_lib_id(raw_id: str) -> str:
        """从 TITLE/NAME/attrs 等字段中抽取一个稳定的库主键。

        **优先返回 InChIKey14**（与 Seed_0820.xlsx 和通路文件可直接对齐）。
        兼容常见形式：
          - TITLE=xxx|ikey=DOCLMTQMWGMALI-UHFFFAOYSA-N|CE=15
          - ikey14=DOCLMTQMWGMALI
          - InChIKey: DOCLMTQMWGMALI-UHFFFAOYSA-N
          - CID=alpha_CPD-12224
          - pred_xxx
        """
        if raw_id is None:
            return ""
        s = str(raw_id).strip()
        if not s:
            return ""

        # --- 0) 先抓 InChIKey14 / InChIKey ---
        m = re.search(r"(?:^|[|;,_\s])(?:ikey14|inchikey14)[:=]([A-Za-z]{14})(?:$|[|;,_\s])", s, flags=re.IGNORECASE)
        if m:
            return m.group(1).upper()

        m = re.search(r"(?:^|[|;,_\s])(?:ikey|inchikey)[:=]([A-Za-z]{14}-[A-Za-z]{10}-[A-Za-z])", s, flags=re.IGNORECASE)
        if m:
            return m.group(1).split('-', 1)[0].upper()

        m = re.search(r"\b([A-Za-z]{14}-[A-Za-z]{10}-[A-Za-z])\b", s)
        if m:
            return m.group(1).split('-', 1)[0].upper()

        m = re.search(r"\b([A-Za-z]{14})\b", s)
        if m and m.group(1).isalpha():
            return m.group(1).upper()

        # --- 1) 若包含 CID=xxx，取 CID ---
        m = re.search(r"(?:^|[|;,_\s])CID=([A-Za-z0-9._-]+)", s, flags=re.IGNORECASE)
        if m:
            return m.group(1).strip()

        # --- 2) 常见 TITLE 形如: xxx|... ---
        if '|' in s:
            return s.split('|', 1)[0].strip()

        # --- 3) HDF5 常见 pred_xxx ---
        if s.startswith('pred_'):
            return s[len('pred_'):].strip()

        return s
    @staticmethod
    def _extract_ce_from_text(text: str) -> Optional[float]:
        if not text:
            return None
        # CE=30 或 collision 30.0
        m = re.search(r"\bCE\s*=\s*([0-9]+(?:\.[0-9]+)?)", text, flags=re.IGNORECASE)
        if m:
            try:
                return float(m.group(1))
            except Exception:
                return None
        m = re.search(r"collision\s*([0-9]+(?:\.[0-9]+)?)", text, flags=re.IGNORECASE)
        if m:
            try:
                return float(m.group(1))
            except Exception:
                return None
        return None

    @staticmethod
    def _parse_mgf_block_for_library(block: str) -> Optional[Tuple[str, float, Optional[float], Optional[float], str, np.ndarray]]:
        """解析单个 MGF block，返回 (compound_id, rt_min, ce, precursor_mz, adduct, peaks[N,2])。"""
        block = block.strip()
        if not block:
            return None
        lines = block.splitlines()
        meta: Dict[str, str] = {}
        peaks: List[List[float]] = []

        for line in lines:
            line = line.strip()
            if not line or line.upper() in ('BEGIN IONS', 'END IONS'):
                continue
            if '=' in line:
                k, v = line.split('=', 1)
                meta[k.strip().upper()] = v.strip()
                continue
            m = re.match(r"^\s*([0-9]+(?:\.[0-9]+)?)\s+([0-9.eE+-]+)", line)
            if m:
                try:
                    peaks.append([float(m.group(1)), float(m.group(2))])
                except Exception:
                    continue

        raw_id = (meta.get('CID') or meta.get('PUBCHEM_CID') or meta.get('PUBCHEM') or
                  meta.get('TITLE') or meta.get('NAME') or meta.get('SCANS') or "")
        compound_id = DataLoader._normalize_lib_id(raw_id)
        if not compound_id or not peaks:
            return None

        rt = DataLoader._extract_rt_from_mapping(meta, default=0.0) or 0.0
        precursor_mz = DataLoader._extract_precursor_mz_from_mapping(meta, default=None)
        adduct = DataLoader._extract_adduct_from_mapping(meta, default='')

        ce = None
        for k in ['CE', 'COLLISIONENERGY', 'COLLISION_ENERGY', 'COLLISION ENERGY']:
            if k in meta:
                ce = DataLoader._parse_first_float(meta[k])
                if ce is not None:
                    break
        if ce is None:
            ce = DataLoader._extract_ce_from_text(str(raw_id))

        arr = np.asarray(peaks, dtype=np.float32)
        if arr.ndim != 2 or arr.shape[1] < 2:
            return None
        arr = arr[:, :2]
        return compound_id, rt, ce, precursor_mz, adduct, arr

    @staticmethod
    def _iter_mgf_blocks(file_path: str):
        """流式遍历 MGF blocks，避免一次性读入超大文件。"""
        with open(file_path, 'r', encoding='utf-8', errors='replace') as f:
            buf: List[str] = []
            in_block = False
            for line in f:
                ls = line.strip()
                if ls.upper() == 'BEGIN IONS':
                    buf = [line]
                    in_block = True
                    continue
                if in_block:
                    buf.append(line)
                    if ls.upper() == 'END IONS':
                        yield ''.join(buf)
                        buf = []
                        in_block = False

    @staticmethod
    def _load_mgf_file_predictions(file_path: str, all_entries: Dict[str, List[Dict[str, Any]]]) -> None:
        logger.info(f"Parsing MGF prediction library: {file_path}")
        for block in tqdm(DataLoader._iter_mgf_blocks(file_path), desc=f"Parsing MGF: {Path(file_path).name}"):
            parsed = DataLoader._parse_mgf_block_for_library(block)
            if parsed is None:
                continue
            compound_id, rt, ce, precursor_mz, adduct, peaks = parsed
            DataLoader._append_library_prediction(
                all_entries,
                compound_id,
                rt,
                peaks,
                ce,
                source=file_path,
                precursor_mz=precursor_mz,
                adduct=adduct,
            )

    @staticmethod
    def _load_hdf5_file_predictions(file_path: str, all_entries: Dict[str, List[Dict[str, Any]]]) -> None:
        if not HAS_H5PY:
            raise DataProcessingError(
                "h5py is required to read .hdf5/.h5 prediction libraries. Install it with: pip install h5py"
            )
        logger.info(f"Parsing HDF5 prediction library: {file_path}")
        try:
            with h5py.File(file_path, 'r') as f:
                def visitor(name, obj):
                    # 只抓取 spec dataset
                    try:
                        import h5py as _h5
                        if isinstance(obj, _h5.Dataset) and name.endswith('/spec'):
                            peaks = obj[()]
                            if peaks is None:
                                return
                            peaks_arr = np.asarray(peaks, dtype=np.float32)
                            if peaks_arr.ndim != 2 or peaks_arr.shape[0] == 0:
                                return
                            if peaks_arr.shape[1] >= 2:
                                peaks_arr = peaks_arr[:, :2]
                            else:
                                return

                            parts = name.split('/')
                            pred_part = next((p for p in parts if p.startswith('pred_')), None)
                            raw_id = pred_part if pred_part is not None else parts[0]
                            # attrs 优先（若存在）
                            try:
                                parent = obj.parent
                                for key in ['pubchem_cid', 'CID', 'cid', 'spec_name', 'compound_id', 'name', 'TITLE']:
                                    if key in parent.attrs:
                                        raw_id = DataLoader._clean_meta_text(parent.attrs.get(key))
                                        if raw_id:
                                            break
                            except Exception:
                                pass

                            # 优先从 attrs 中读取 InChIKey/InChIKey14；否则回退到 TITLE/NAME
                            ik14 = ''
                            try:
                                parent = obj.parent
                                for key in ['inchikey14', 'InChIKey14', 'ikey14', 'IKey14']:
                                    if key in parent.attrs:
                                        ik14 = DataLoader._normalize_inchikey14_text(parent.attrs.get(key))
                                        if ik14:
                                            break
                                if not ik14:
                                    for key in ['inchikey', 'InChIKey', 'ikey', 'IKey']:
                                        if key in parent.attrs:
                                            ik14 = DataLoader._normalize_inchikey14_text(parent.attrs.get(key))
                                            if ik14:
                                                break
                            except Exception:
                                pass

                            pmd_compound_id = ''
                            try:
                                parent = obj.parent
                                for key in ['pmd_compound_id', 'PMD_COMPOUND_ID', 'compound_id']:
                                    if key in parent.attrs:
                                        pmd_compound_id = DataLoader._normalize_pmd_compound_id_text(parent.attrs.get(key))
                                        if pmd_compound_id:
                                            break
                            except Exception:
                                pass
                            if not pmd_compound_id:
                                pmd_compound_id = DataLoader._normalize_pmd_compound_id_text(raw_id)
                            compound_id = pmd_compound_id or (ik14 if ik14 else DataLoader._normalize_lib_id(str(raw_id)))
                            if not compound_id:
                                return

                            # CE: 从路径段/attrs解析
                            ce = None
                            for p in parts:
                                ce = DataLoader._extract_ce_from_text(p)
                                if ce is not None:
                                    break
                            if ce is None:
                                try:
                                    parent = obj.parent
                                    for key in ['CE', 'collision_energy', 'collisionEnergy', 'collision', 'ce']:
                                        if key in parent.attrs:
                                            ce = DataLoader._parse_first_float(parent.attrs.get(key))
                                            break
                                except Exception:
                                    pass

                            # RT: 从 attrs 或 sibling dataset 读取；缺失默认 0
                            rt = 0.0
                            rt_meta: Dict[str, Any] = {}
                            try:
                                parent = obj.parent
                                rt_meta = {str(k): v for k, v in parent.attrs.items()}
                                for k in parent.keys():
                                    try:
                                        rt_meta[str(k)] = parent[k][()]
                                    except Exception:
                                        continue
                                rt = DataLoader._extract_rt_from_mapping(rt_meta, default=0.0) or 0.0
                            except Exception:
                                pass

                            adduct = DataLoader._extract_adduct_from_mapping(rt_meta, default='')
                            if not adduct:
                                adduct = DataLoader._normalize_adduct_text(raw_id)

                            DataLoader._append_library_prediction(
                                all_entries,
                                compound_id,
                                rt,
                                peaks_arr,
                                ce,
                                source=file_path,
                                precursor_mz=DataLoader._extract_precursor_mz_from_mapping(rt_meta, default=None),
                                adduct=adduct,
                            )
                    except Exception:
                        return

                f.visititems(visitor)
        except Exception as e:
            logger.warning(f"Failed to parse HDF5 file: {file_path} ({e})")
    @staticmethod
    def _iter_msp_blocks(file_path: str) -> Iterable[str]:
        try:
            with open(file_path, 'r', encoding='utf-8') as f:
                content = f.read()
        except UnicodeDecodeError:
            with open(file_path, 'r', encoding='latin-1') as f:
                content = f.read()
        pattern = re.compile(r'(?=^Name:)', re.MULTILINE)
        for block in pattern.split(content):
            block = block.strip()
            if block:
                yield block

    @staticmethod
    def _load_msp_file_predictions(file_path: str, all_entries: Dict[str, List[Dict[str, Any]]]) -> None:
        logger.info(f"Parsing MSP prediction library: {file_path}")
        for block in tqdm(DataLoader._iter_msp_blocks(file_path), desc=f"Parsing MSP: {Path(file_path).name}"):
            parsed = DataLoader._parse_msp_block(block)
            if parsed is None:
                continue
            compound_id, rt, ce, precursor_mz, adduct, peaks = parsed
            DataLoader._append_library_prediction(
                all_entries,
                compound_id,
                rt,
                peaks,
                ce,
                source=file_path,
                precursor_mz=precursor_mz,
                adduct=adduct,
            )

    @staticmethod
    def _parse_msp_block(block: str) -> Optional[Tuple[str, float, Optional[float], Optional[float], str, np.ndarray]]:
        block = block.strip()
        if not block:
            return None
        lines = block.splitlines()
        meta: Dict[str, Any] = {}
        peaks = []
        for line in lines:
            line = line.strip()
            if not line:
                continue
            if ':' in line:
                key, value = line.split(':', 1)
                lk = key.strip().lower()
                value = value.strip()
                if lk in {'cid', 'pubchem_cid', 'pubchem cid'}:
                    meta['CID'] = value
                    continue
                if lk in {
                    'predicted_rt', 'predictedrt', 'predicted_retention_time', 'predictedretentiontime',
                    'rt', 'rt_min', 'rt_minutes', 'rtinminutes', 'rtinseconds',
                    'retentiontime', 'retention_time'
                }:
                    rt_val = DataLoader._to_rt_minutes(value, key)
                    if rt_val is not None:
                        meta['RT'] = rt_val
                    continue
                if lk in {'ce', 'collisionenergy', 'collision_energy', 'collision energy'}:
                    ce_val = DataLoader._parse_first_float(value)
                    if ce_val is not None:
                        meta['CE'] = ce_val
                    continue
                if lk in {'precursormz', 'precursor_mz', 'precursor mz', 'pepmass', 'parentmass'}:
                    prec_val = DataLoader._parse_first_float(value)
                    if prec_val is not None:
                        meta['PRECURSOR_MZ'] = prec_val
                    continue
                if lk in {'adduct', 'adduct_type', 'precursortype', 'precursor_type', 'ion', 'iontype', 'ion_type'}:
                    adduct_val = DataLoader._normalize_adduct_text(value)
                    if adduct_val:
                        meta['ADDUCT'] = adduct_val
                    continue
                if lk in {'name'} and 'CID' not in meta:
                    maybe_id = DataLoader._normalize_lib_id(value)
                    if maybe_id:
                        meta['CID'] = maybe_id
                    maybe_ce = DataLoader._extract_ce_from_text(value)
                    if maybe_ce is not None and 'CE' not in meta:
                        meta['CE'] = maybe_ce
                    maybe_adduct = DataLoader._normalize_adduct_text(value)
                    if maybe_adduct and 'ADDUCT' not in meta:
                        meta['ADDUCT'] = maybe_adduct
                    continue
            elif re.match(r"^\d+\.\d+\s+\d+", line):
                try:
                    parts = line.split()
                    if len(parts) >= 2:
                        mz = float(parts[0])
                        intensity = float(parts[1])
                        peaks.append([mz, intensity])
                except ValueError:
                    continue
        cid = DataLoader._normalize_lib_id(meta.get('CID', ''))
        rt = float(meta['RT']) if meta.get('RT', None) is not None else 0.0
        ce = meta.get('CE', None)
        precursor_mz = meta.get('PRECURSOR_MZ', None)
        adduct = DataLoader._normalize_adduct_text(meta.get('ADDUCT', ''))
        if cid and peaks:
            return cid, rt, ce, precursor_mz, adduct, np.asarray(peaks, dtype=np.float32)
        return None

    @staticmethod
    def _clean_meta_text(value: Any) -> str:
        value = DataLoader._scalarize_metadata_value(value)
        if value is None:
            return ''
        try:
            if pd.isna(value):
                return ''
        except Exception:
            pass
        s = str(value).strip()
        return '' if s.upper() in {'', 'NAN', 'NA', 'NONE', 'NULL', '<NA>'} else s

    @staticmethod
    def _normalize_pubchem_cid_text(value: Any) -> str:
        s = DataLoader._clean_meta_text(value)
        if not s:
            return ''
        m = re.search(r'(?:^|[|;,_\s])CID[:=]?\s*(\d+)(?:$|[|;,_\s])', s, flags=re.IGNORECASE)
        if m:
            return m.group(1)
        if not re.fullmatch(r'\d+(?:\.0+)?', s):
            return ''
        try:
            f = float(s)
            if np.isfinite(f) and float(f).is_integer():
                return str(int(f))
        except Exception:
            return ''
        return ''
    def _normalize_inchikey14_text(value: Any) -> str:
        s = DataLoader._clean_meta_text(value).upper()
        if not s:
            return ''
        if re.fullmatch(r'[A-Z]{14}-[A-Z]{10}-[A-Z]', s):
            return s.split('-', 1)[0]
        if re.fullmatch(r'[A-Z]{14}', s):
            return s
        return ''

    @staticmethod
    def _normalize_inchikey_text(value: Any) -> str:
        s = DataLoader._clean_meta_text(value).upper()
        if not s:
            return ''
        m = re.search(r'([A-Z]{14}-[A-Z]{10}-[A-Z])', s)
        if m:
            return m.group(1)
        return ''

    @staticmethod
    def _annotation_lookup_key(key: Any) -> str:
        raw_key = DataLoader._clean_meta_text(key)
        if not raw_key:
            return ''
        if re.fullmatch(r'[A-Za-z]{14}(?:-[A-Za-z]{10}-[A-Za-z])?', raw_key):
            return raw_key.upper()
        return raw_key

    @staticmethod
    def _best_annotation_label(meta: Optional[Dict[str, Any]]) -> str:
        meta = dict(meta or {})
        for key in ('compound_name', 'pms_id', 'internal_id', 'inchikey14', 'pubchem_cid'):
            if key == 'inchikey14':
                text = DataLoader._normalize_inchikey14_text(meta.get(key, ''))
            elif key == 'pubchem_cid':
                text = DataLoader._normalize_pubchem_cid_text(meta.get(key, ''))
            else:
                text = DataLoader._clean_meta_text(meta.get(key, ''))
            if text:
                return text
        return ''

    @staticmethod
    def _merge_annotation_meta(lookup: Dict[str, Dict[str, str]], key: Any, **meta: Any) -> None:
        candidate_key = DataLoader._annotation_lookup_key(key)
        if not candidate_key:
            return
        entry = lookup.setdefault(candidate_key, {
            'internal_id': candidate_key,
            'pmd_compound_id': DataLoader._normalize_pmd_compound_id_text(candidate_key),
            'inchikey': '',
            'inchikey14': '',
            'pubchem_cid': '',
            'pms_id': '',
            'compound_name': '',
            'smiles': '',
            'canonical_smiles': '',
        })
        current_internal = DataLoader._clean_meta_text(entry.get('internal_id', ''))

        internal_id = DataLoader._clean_meta_text(meta.get('internal_id'))
        if internal_id and (not current_internal or current_internal == candidate_key or current_internal == entry.get('inchikey14', '')):
            entry['internal_id'] = internal_id
        elif not current_internal:
            entry['internal_id'] = candidate_key

        ikey = DataLoader._normalize_inchikey_text(meta.get('inchikey'))
        ik14 = DataLoader._normalize_inchikey14_text(meta.get('inchikey14') or ikey)
        pmd_compound_id = DataLoader._normalize_pmd_compound_id_text(meta.get('pmd_compound_id') or meta.get('internal_id') or candidate_key)
        pubchem_cid = DataLoader._normalize_pubchem_cid_text(meta.get('pubchem_cid'))
        pms_id = DataLoader._clean_meta_text(meta.get('pms_id'))
        compound_name = DataLoader._clean_meta_text(meta.get('compound_name'))
        canonical_smiles = DataLoader._clean_meta_text(meta.get('canonical_smiles'))
        smiles = canonical_smiles or DataLoader._clean_meta_text(meta.get('smiles'))

        if not entry.get('pmd_compound_id') and pmd_compound_id:
            entry['pmd_compound_id'] = pmd_compound_id
        if not entry.get('inchikey') and ikey:
            entry['inchikey'] = ikey
        if not entry.get('inchikey14') and ik14:
            entry['inchikey14'] = ik14
        if not entry.get('pubchem_cid') and pubchem_cid:
            entry['pubchem_cid'] = pubchem_cid
        if not entry.get('pms_id') and pms_id:
            entry['pms_id'] = pms_id
        if not entry.get('compound_name') and compound_name:
            entry['compound_name'] = compound_name
        if not entry.get('smiles') and smiles:
            entry['smiles'] = smiles
        if not entry.get('canonical_smiles') and canonical_smiles:
            entry['canonical_smiles'] = canonical_smiles
        if not entry.get('compound_name'):
            entry['compound_name'] = DataLoader._best_annotation_label(entry)

    @staticmethod
    def _register_annotation_aliases(lookup: Dict[str, Dict[str, str]], aliases: Iterable[Any], **meta: Any) -> None:
        stable_alias_keys = {
            DataLoader._annotation_lookup_key(meta.get(field, ''))
            for field in (
                'internal_id', 'pmd_compound_id', 'inchikey', 'inchikey14',
                'pubchem_cid', 'pms_id',
            )
        }
        stable_alias_keys.discard('')
        display_alias_keys = {
            DataLoader._annotation_lookup_key(meta.get(field, ''))
            for field in (
                'compound_name', 'recommended_name', 'display_name', 'title',
                'label', 'description',
            )
        }
        display_alias_keys.discard('')
        normalized_aliases: List[str] = []
        seen: Set[str] = set()
        for alias in aliases:
            key = DataLoader._annotation_lookup_key(alias)
            if key in display_alias_keys and key not in stable_alias_keys:
                continue
            if key and key not in seen:
                seen.add(key)
                normalized_aliases.append(key)
        if not normalized_aliases:
            return

        merged = {
            'internal_id': DataLoader._clean_meta_text(meta.get('internal_id')),
            'pmd_compound_id': DataLoader._normalize_pmd_compound_id_text(meta.get('pmd_compound_id') or meta.get('internal_id')),
            'inchikey': DataLoader._normalize_inchikey_text(meta.get('inchikey')),
            'inchikey14': DataLoader._normalize_inchikey14_text(meta.get('inchikey14')),
            'pubchem_cid': DataLoader._normalize_pubchem_cid_text(meta.get('pubchem_cid')),
            'pms_id': DataLoader._clean_meta_text(meta.get('pms_id')),
            'compound_name': DataLoader._clean_meta_text(meta.get('compound_name')),
            'canonical_smiles': DataLoader._clean_meta_text(meta.get('canonical_smiles')),
            'smiles': DataLoader._clean_meta_text(meta.get('smiles')),
        }
        for alias in normalized_aliases:
            entry = lookup.get(alias, {})
            if not merged['inchikey']:
                merged['inchikey'] = DataLoader._normalize_inchikey_text(entry.get('inchikey', ''))
            if not merged['internal_id']:
                merged['internal_id'] = DataLoader._clean_meta_text(entry.get('internal_id', ''))
            if not merged['pmd_compound_id']:
                merged['pmd_compound_id'] = DataLoader._normalize_pmd_compound_id_text(entry.get('pmd_compound_id', '') or entry.get('internal_id', ''))
            if not merged['inchikey14']:
                merged['inchikey14'] = DataLoader._normalize_inchikey14_text(entry.get('inchikey14', ''))
            if not merged['pubchem_cid']:
                merged['pubchem_cid'] = DataLoader._normalize_pubchem_cid_text(entry.get('pubchem_cid', ''))
            if not merged['pms_id']:
                merged['pms_id'] = DataLoader._clean_meta_text(entry.get('pms_id', ''))
            if not merged['compound_name']:
                merged['compound_name'] = DataLoader._clean_meta_text(entry.get('compound_name', ''))
            if not merged['canonical_smiles']:
                merged['canonical_smiles'] = DataLoader._clean_meta_text(entry.get('canonical_smiles', ''))
            if not merged['smiles']:
                merged['smiles'] = DataLoader._clean_meta_text(entry.get('smiles', ''))

        if not merged['internal_id']:
            merged['internal_id'] = next(
                (
                    alias for alias in normalized_aliases
                    if alias not in {merged['inchikey14'], merged['pubchem_cid']}
                ),
                normalized_aliases[0],
            )
        if not merged['compound_name']:
            merged['compound_name'] = DataLoader._best_annotation_label(merged)

        for alias in normalized_aliases:
            DataLoader._merge_annotation_meta(lookup, alias, **merged)

    @staticmethod
    def resolve_annotation_meta(annotation_lookup: Optional[Dict[str, Dict[str, str]]], candidate_id: Any) -> Dict[str, str]:
        raw_key = DataLoader._clean_meta_text(candidate_id)
        default_pmd = DataLoader._normalize_pmd_compound_id_text(raw_key)
        default_ikey = DataLoader._normalize_inchikey_text(raw_key)
        default_ik14 = DataLoader._normalize_inchikey14_text(raw_key)
        default_pubchem = DataLoader._normalize_pubchem_cid_text(raw_key) if not default_ik14 and not default_pmd else ''
        default = {
            'internal_id': raw_key,
            'pmd_compound_id': default_pmd,
            'inchikey': default_ikey,
            'inchikey14': default_ik14,
            'pubchem_cid': default_pubchem,
            'pms_id': '',
            'compound_name': '',
            'smiles': '',
            'canonical_smiles': '',
        }
        pmd_entry: Optional[Dict[str, str]] = None
        if default_pmd:
            for release_meta in DataLoader._PMD_META_CACHE.values():
                meta = release_meta.get(default_pmd)
                if meta:
                    pmd_entry = {
                        'internal_id': default_pmd,
                        'pmd_compound_id': default_pmd,
                        'inchikey': DataLoader._normalize_inchikey_text(meta.get('inchikey', '')),
                        'inchikey14': DataLoader._normalize_inchikey14_text(meta.get('inchikey14', '')),
                        'pubchem_cid': '',
                        'pms_id': '',
                        'compound_name': DataLoader._clean_meta_text(meta.get('compound_name', '')),
                        'smiles': DataLoader._clean_meta_text(meta.get('smiles', '')),
                        'canonical_smiles': DataLoader._clean_meta_text(meta.get('canonical_smiles', '')),
                    }
                    break
        if not annotation_lookup or not raw_key:
            if pmd_entry:
                default.update({k: v for k, v in pmd_entry.items() if DataLoader._clean_meta_text(v)})
            default['compound_name'] = DataLoader._best_annotation_label(default)
            return default
        entry = (
            annotation_lookup.get(DataLoader._annotation_lookup_key(raw_key))
            or annotation_lookup.get(raw_key)
            or annotation_lookup.get(raw_key.upper())
        )
        if not entry and default_pmd:
            entry = annotation_lookup.get(default_pmd) or pmd_entry
        if not entry and default_ik14:
            entry = annotation_lookup.get(default_ik14)
        if not entry and default_pubchem:
            entry = annotation_lookup.get(default_pubchem)
        if not entry and default_ikey:
            entry = annotation_lookup.get(default_ikey)
        if not entry:
            lib_key = DataLoader._normalize_lib_id(raw_key)
            if lib_key and lib_key != raw_key:
                entry = annotation_lookup.get(lib_key) or annotation_lookup.get(lib_key.upper())
        if not entry:
            default['compound_name'] = DataLoader._best_annotation_label(default)
            return default
        merged = dict(default)
        merged.update({k: v for k, v in entry.items() if DataLoader._clean_meta_text(v)})
        if not merged.get('inchikey'):
            merged['inchikey'] = default_ikey
        if not merged.get('pmd_compound_id'):
            merged['pmd_compound_id'] = default_pmd
        if not merged.get('inchikey14'):
            merged['inchikey14'] = default_ik14
        if not merged.get('pubchem_cid'):
            merged['pubchem_cid'] = default_pubchem
        if not merged.get('canonical_smiles'):
            merged['canonical_smiles'] = DataLoader._clean_meta_text(merged.get('smiles', ''))
        if not merged.get('compound_name'):
            merged['compound_name'] = DataLoader._best_annotation_label(merged)
        return merged

    @staticmethod
    def _load_msp_file_metadata(file_path: str, lookup: Dict[str, Dict[str, str]]) -> None:
        pattern = re.compile(r"(?=^Name:)", re.MULTILINE)
        try:
            try:
                with open(file_path, 'r', encoding='utf-8') as f:
                    content = f.read()
            except UnicodeDecodeError:
                with open(file_path, 'r', encoding='latin-1') as f:
                    content = f.read()
        except Exception as e:
            logger.warning(f"Failed to parse MSP metadata: {file_path} ({e})")
            return

        for block in pattern.split(content):
            block = block.strip()
            if not block:
                continue
            meta: Dict[str, str] = {}
            for line in block.splitlines():
                line = line.strip()
                if not line or ':' not in line:
                    continue
                key, value = line.split(':', 1)
                meta[key.strip().upper()] = value.strip()
            raw_internal_id = DataLoader._normalize_lib_id(
                meta.get('SPEC_NAME') or meta.get('NAME') or meta.get('TITLE')
                or meta.get('CID') or meta.get('PUBCHEM_CID') or meta.get('PUBCHEM') or ''
            )
            if not raw_internal_id:
                continue
            ikey = (meta.get('INCHIKEY') or meta.get('INCHIKEY14') or '')
            ik14 = (meta.get('INCHIKEY14') or meta.get('INCHIKEY') or '')
            pubchem_cid = (meta.get('CID') or meta.get('PUBCHEM_CID') or meta.get('PUBCHEM') or '')
            pms_id = (meta.get('PMS_ID') or meta.get('SPEC_NAME') or raw_internal_id)
            compound_name = (meta.get('NAME') or meta.get('TITLE') or raw_internal_id)
            DataLoader._register_annotation_aliases(
                lookup,
                [raw_internal_id, ikey, ik14, pubchem_cid, pms_id],
                internal_id=raw_internal_id,
                inchikey=ikey,
                inchikey14=ik14,
                pubchem_cid=pubchem_cid,
                pms_id=pms_id,
                compound_name=compound_name,
                canonical_smiles=DataLoader._clean_meta_text(meta.get('SMILES') or meta.get('CANONICAL_SMILES') or ''),
            )

    @staticmethod
    def _load_mgf_file_metadata(file_path: str, lookup: Dict[str, Dict[str, str]]) -> None:
        try:
            for block in DataLoader._iter_mgf_blocks(file_path):
                lines = block.strip().splitlines()
                meta: Dict[str, str] = {}
                for line in lines:
                    line = line.strip()
                    if not line or line.upper() in ('BEGIN IONS', 'END IONS'):
                        continue
                    if '=' in line:
                        key, value = line.split('=', 1)
                        meta[key.strip().upper()] = value.strip()
                raw_id = meta.get('CID') or meta.get('PUBCHEM_CID') or meta.get('PUBCHEM') or meta.get('TITLE') or meta.get('NAME') or meta.get('SCANS') or ''
                raw_internal_id = DataLoader._normalize_lib_id(raw_id)
                if not raw_internal_id:
                    continue
                title_text = DataLoader._clean_meta_text(meta.get('NAME') or meta.get('TITLE'))
                if title_text and '|' in title_text:
                    title_text = title_text.split('|', 1)[0].strip()
                ikey = (meta.get('INCHIKEY') or meta.get('INCHIKEY14') or '')
                ik14 = (meta.get('INCHIKEY14') or meta.get('INCHIKEY') or '')
                pubchem_cid = (meta.get('CID') or meta.get('PUBCHEM_CID') or meta.get('PUBCHEM') or '')
                pms_id = (meta.get('PMS_ID') or meta.get('SPEC_NAME') or raw_internal_id)
                DataLoader._register_annotation_aliases(
                    lookup,
                    [raw_internal_id, ikey, ik14, pubchem_cid, pms_id],
                    internal_id=raw_internal_id,
                    inchikey=ikey,
                    inchikey14=ik14,
                    pubchem_cid=pubchem_cid,
                    pms_id=pms_id,
                    compound_name=(title_text or raw_internal_id),
                    canonical_smiles=DataLoader._clean_meta_text(meta.get('SMILES') or meta.get('CANONICAL_SMILES') or ''),
                )
        except Exception as e:
            logger.warning(f"Failed to parse MGF metadata: {file_path} ({e})")

    @staticmethod
    def _load_hdf5_file_metadata(file_path: str, lookup: Dict[str, Dict[str, str]]) -> None:
        if not HAS_H5PY:
            return
        try:
            for record in DataLoader.load_hdf5_group_index(file_path):
                candidate_key = DataLoader._clean_meta_text(record.get('candidate_id', ''))
                pmd_compound_id = DataLoader._normalize_pmd_compound_id_text(record.get('pmd_compound_id', '') or candidate_key)
                ik14 = DataLoader._normalize_inchikey14_text(record.get('inchikey14', ''))
                pubchem_cid = DataLoader._normalize_pubchem_cid_text(record.get('pubchem_cid', ''))
                pms_id = DataLoader._clean_meta_text(record.get('pms_id', ''))
                compound_name = DataLoader._clean_meta_text(record.get('compound_name', ''))
                smiles = DataLoader._clean_meta_text(record.get('smiles', ''))
                resolved_internal_id = (
                    pmd_compound_id
                    or DataLoader._normalize_lib_id(candidate_key)
                    or DataLoader._normalize_lib_id(pms_id)
                    or candidate_key
                )
                if not resolved_internal_id and not pmd_compound_id and not ik14 and not pubchem_cid:
                    continue
                resolved_name = compound_name or pms_id or resolved_internal_id or ik14 or pubchem_cid
                DataLoader._register_annotation_aliases(
                    lookup,
                    [resolved_internal_id, pmd_compound_id, ik14, pubchem_cid, pms_id, candidate_key],
                    internal_id=resolved_internal_id,
                    pmd_compound_id=pmd_compound_id,
                    inchikey14=ik14,
                    pubchem_cid=pubchem_cid,
                    pms_id=pms_id,
                    compound_name=resolved_name,
                    canonical_smiles=smiles,
                    smiles=smiles,
                )
            return
            with h5py.File(file_path, 'r') as f:
                def visitor(name, obj):
                    try:
                        import h5py as _h5
                        if not (isinstance(obj, _h5.Dataset) and name.endswith('/spec')):
                            return
                        parent = obj.parent
                        raw_id = ''
                        for key in ['pubchem_cid', 'CID', 'cid', 'spec_name', 'compound_id', 'name', 'TITLE']:
                            if key in parent.attrs:
                                raw_id = DataLoader._clean_meta_text(parent.attrs.get(key))
                                if raw_id:
                                    break
                        if not raw_id:
                            parts = name.split('/')
                            pred_part = next((p for p in parts if p.startswith('pred_')), None)
                            raw_id = pred_part if pred_part is not None else (parts[0] if parts else '')

                        ikey = ''
                        ik14 = ''
                        for key in ['inchikey14', 'InChIKey14', 'ikey14', 'IKey14']:
                            if key in parent.attrs:
                                ik14 = DataLoader._normalize_inchikey14_text(parent.attrs.get(key))
                                if ik14:
                                    break
                        for key in ['inchikey', 'InChIKey', 'ikey', 'IKey']:
                            if key in parent.attrs:
                                ikey = DataLoader._normalize_inchikey_text(parent.attrs.get(key))
                                if ikey:
                                    break
                        if not ik14:
                            for key in ['inchikey', 'InChIKey', 'ikey', 'IKey']:
                                if key in parent.attrs:
                                    ik14 = DataLoader._normalize_inchikey14_text(parent.attrs.get(key))
                                    if ik14:
                                        break
                        raw_internal_id = DataLoader._normalize_lib_id(raw_id)
                        candidate_key = ik14 if ik14 else raw_internal_id
                        if not candidate_key:
                            return

                        pubchem_cid = ''
                        for key in ['pubchem_cid', 'CID', 'cid']:
                            if key in parent.attrs:
                                pubchem_cid = DataLoader._normalize_pubchem_cid_text(parent.attrs.get(key))
                                if pubchem_cid:
                                    break
                        pms_id = ''
                        for key in ['PMS_ID', 'pms_id', 'spec_name', 'SpecName']:
                            if key in parent.attrs:
                                pms_id = DataLoader._clean_meta_text(parent.attrs.get(key))
                                if pms_id:
                                    break
                        compound_name = ''
                        for key in ['name', 'Name', 'TITLE', 'title', 'compound_name', 'pubchem_title']:
                            if key in parent.attrs:
                                compound_name = DataLoader._clean_meta_text(parent.attrs.get(key))
                                if compound_name:
                                    break

                        resolved_internal_id = raw_internal_id or pms_id or candidate_key
                        resolved_name = compound_name or pms_id or resolved_internal_id
                        DataLoader._register_annotation_aliases(
                            lookup,
                            [resolved_internal_id, ikey, ik14, pubchem_cid, pms_id, candidate_key],
                            internal_id=resolved_internal_id,
                            inchikey=(ikey or ''),
                            inchikey14=(ik14 or ''),
                            pubchem_cid=pubchem_cid,
                            pms_id=pms_id,
                            compound_name=resolved_name,
                            canonical_smiles=DataLoader._clean_meta_text(parent.attrs.get('canonical_smiles', '')),
                            smiles=DataLoader._clean_meta_text(parent.attrs.get('smiles', '')),
                        )
                    except Exception:
                        return
                f.visititems(visitor)
        except Exception as e:
            logger.warning(f"Failed to parse HDF5 metadata: {file_path} ({e})")

    @staticmethod
    def build_annotation_lookup(seed_path: str,
                                pubchem_map_path: str = '',
                                lib_source: str = '',
                                pmd_db_dir: str = '',
                                pmd_map_path: str = '') -> Dict[str, Dict[str, str]]:
        lookup: Dict[str, Dict[str, str]] = {}

        try:
            seeds_df, unknowns_df = DataLoader.load_seed_data(seed_path, pubchem_map_path, pmd_db_dir, pmd_map_path)
            all_rows = pd.concat([seeds_df, unknowns_df], ignore_index=True, sort=False)
            if not all_rows.empty:
                primary_col = next((c for c in ['annotation_primary_id', 'annotation_internal_id', 'internal_id'] if c in all_rows.columns), None)
                pms_col = next((c for c in ['PMS_ID', 'pms_id', 'PMSID', 'pmsid', 'SpecName', 'spec_name'] if c in all_rows.columns), None)
                name_col = next((c for c in ['compound_name', 'Compound_Name', 'Name', 'name', 'pubchem_title', 'title'] if c in all_rows.columns), None)
                for _, row in all_rows.iterrows():
                    primary_id = DataLoader._clean_meta_text(row.get(primary_col, '')) if primary_col is not None else ''
                    pmd_compound_id = DataLoader._normalize_pmd_compound_id_text(row.get(DataLoader.PMD_COMPOUND_ID_COLUMN, '') or primary_id)
                    ikey = DataLoader._normalize_inchikey_text(row.get('inchikey', ''))
                    ik14 = DataLoader._normalize_inchikey14_text(row.get('inchikey14', ''))
                    pubchem_cid = DataLoader._normalize_pubchem_cid_text(row.get('PubChem CID', ''))
                    pms_id = DataLoader._clean_meta_text(row.get(pms_col, '')) if pms_col is not None else ''
                    compound_name = DataLoader._clean_meta_text(row.get(name_col, '')) if name_col is not None else ''
                    canonical_smiles = DataLoader._clean_meta_text(row.get('canonical_smiles', '') or row.get('pubchem_smiles', '') or row.get('isomeric_smiles', ''))
                    internal_id = pmd_compound_id or primary_id or ikey or ik14 or pubchem_cid or pms_id
                    DataLoader._register_annotation_aliases(
                        lookup,
                        [primary_id, pmd_compound_id, ikey, ik14, pubchem_cid, pms_id],
                        internal_id=internal_id,
                        pmd_compound_id=pmd_compound_id,
                        inchikey=ikey,
                        inchikey14=ik14,
                        pubchem_cid=pubchem_cid,
                        pms_id=pms_id,
                        compound_name=compound_name,
                        canonical_smiles=canonical_smiles,
                    )
        except Exception as e:
            logger.warning(f"Failed to build the annotation index from the seed table (non-fatal): {e}")

        if lib_source:
            try:
                files = DataLoader._collect_prediction_files(lib_source)
                for file_path in files:
                    ext = Path(file_path).suffix.lower()
                    if ext == '.msp':
                        DataLoader._load_msp_file_metadata(file_path, lookup)
                    elif ext == '.mgf':
                        DataLoader._load_mgf_file_metadata(file_path, lookup)
                    elif ext in ('.hdf5', '.h5', '.hdf'):
                        # PRPN HDF5 libraries can contain millions of spectra.
                        # Walking the complete tree merely to build display
                        # aliases defeats lazy Flash loading and was the main
                        # source of long startup times and memory spikes in the
                        # XP-UT workflow.  Seed and PMD compound metadata below
                        # provide the required aliases; candidate-specific HDF5
                        # metadata remains loaded lazily by the Flash searcher.
                        logger.info(
                            "Skipping full HDF5 annotation-metadata scan; lazy candidate metadata remains enabled: %s",
                            file_path,
                        )
            except Exception as e:
                logger.warning(
                    f"Failed to build the annotation index from the prediction library (non-fatal): {e}"
                )

        pmd_dir = DataLoader.resolve_pmd_db_dir(pmd_db_dir, pmd_map_path)
        if pmd_dir:
            try:
                pmd_metadata = DataLoader.load_pmd_compound_metadata(pmd_dir)
                logger.info(
                    "PMD annotation metadata ready for lazy direct-ID lookup: compounds=%d",
                    len(pmd_metadata),
                )
            except Exception as e:
                logger.warning("PMD annotation lookup enrichment failed: %s", e)

        return lookup


class FlashHDF5ReferenceSearcher:
    """基于 FlashEntropySearch + HDF5 元数据的参考库搜索器。"""

    _GROUP_INDEX_CACHE: Dict[
        Tuple[str, str],
        Tuple[List[Dict[str, str]], Dict[str, List[Dict[str, str]]], Dict[str, Dict[str, str]]]
    ] = {}

    def __init__(self, config: Config):
        self.config = config
        self.enabled = False
        self.searcher = None
        self.hdf5_path: Optional[str] = None
        self._hdf5_node_meta_cache: Dict[str, Dict[str, Any]] = {}
        self._lazy_library_entry_cache: Dict[str, Tuple[Optional[float], Optional[np.ndarray], List[Dict[str, Any]], Dict[str, Any]]] = {}
        self.last_lazy_load_stats: Dict[str, Any] = {}
        self._flash_result_cache: "OrderedDict[Tuple[Any, ...], Tuple[Dict[str, Dict[str, Any]], Dict[str, Dict[str, Any]]]]" = OrderedDict()
        self._pmd_id_resolution_cache: Dict[Tuple[str, str, str], str] = {}
        self.last_flash_search_stats: Dict[str, Any] = {}
        self._group_index_records: Optional[List[Dict[str, str]]] = None
        self._group_records_by_alias: Optional[Dict[str, List[Dict[str, str]]]] = None
        self._group_records_by_path: Optional[Dict[str, Dict[str, str]]] = None
        self._init_searcher()

    def _init_searcher(self) -> None:
        if not getattr(self.config, 'USE_FLASH_HDF5_LIBRARY', False):
            return
        flash_index_path = str(getattr(self.config, 'FLASH_INDEX_PATH', '') or '').strip()
        if not flash_index_path:
            logger.info("Flash HDF5 reference-library mode is disabled: FLASH_INDEX_PATH was not provided")
            return
        if not HAS_FLASH_ENTROPY:
            logger.warning("ms_entropy is not installed; Flash HDF5 reference-library mode is unavailable")
            return
        if not os.path.exists(flash_index_path):
            logger.warning(
                f"FLASH_INDEX_PATH does not exist; skipping Flash reference-library mode: {flash_index_path}"
            )
            return
        try:
            self.searcher = FlashEntropySearch()
            self.searcher.read(flash_index_path)
            self.hdf5_path = self._resolve_hdf5_path()
            self.enabled = True
            logger.info(
                "Flash HDF5 reference-library mode enabled: index=%s, metadata_hdf5=%s",
                flash_index_path,
                self.hdf5_path or 'N/A'
            )
        except Exception as e:
            logger.warning(
                f"Failed to initialize FlashEntropySearch; falling back to conventional candidate mode: {e}"
            )
            self.searcher = None
            self.enabled = False

    def _resolve_hdf5_path(self) -> Optional[str]:
        explicit_h5 = str(getattr(self.config, 'FLASH_METADATA_HDF5_PATH', '') or '').strip()
        if explicit_h5 and os.path.exists(explicit_h5):
            return explicit_h5
        flash_index_path = str(getattr(self.config, 'FLASH_INDEX_PATH', '') or '').strip()
        if flash_index_path:
            candidate = re.sub(r'\.flashindex$', '.hdf5', flash_index_path, flags=re.IGNORECASE)
            if candidate != flash_index_path and os.path.exists(candidate):
                return candidate
            flash_path = Path(flash_index_path)
            for base in [flash_path.parent, flash_path.parent.parent]:
                linked_h5 = base / 'spectra_links.hdf5'
                if linked_h5.is_file():
                    return str(linked_h5)
        msp_path = str(getattr(self.config, 'MSP_PATH', '') or '').strip()
        if msp_path and os.path.isfile(msp_path) and Path(msp_path).suffix.lower() in {'.hdf5', '.h5', '.hdf'}:
            return msp_path
        return None

    def _resolve_group_index_path(self) -> str:
        preferred = str(getattr(self.config, 'FLASH_GROUP_INDEX_PATH', '') or '').strip()
        if not self.hdf5_path:
            return DataLoader._resolve_hdf5_group_index_path('', preferred_path=preferred) if preferred else ''
        return DataLoader._resolve_hdf5_group_index_path(self.hdf5_path, preferred_path=preferred)

    def supports_lazy_library_loading(self) -> bool:
        return bool(
            getattr(self.config, 'USE_LAZY_FLASH_LIBRARY_LOADING', True)
            and self.enabled
            and self.hdf5_path
            and Path(self.hdf5_path).suffix.lower() in {'.hdf5', '.h5', '.hdf'}
        )

    def _ensure_group_index_loaded(self) -> None:
        if (
            self._group_index_records is not None
            and self._group_records_by_alias is not None
            and self._group_records_by_path is not None
        ):
            return
        if not self.hdf5_path:
            self._group_index_records = []
            self._group_records_by_alias = {}
            self._group_records_by_path = {}
            return
        group_index_path = self._resolve_group_index_path()
        cache_key = (str(Path(self.hdf5_path).resolve()), str(Path(group_index_path).resolve()))
        cached = FlashHDF5ReferenceSearcher._GROUP_INDEX_CACHE.get(cache_key)
        if cached is not None:
            self._group_index_records, self._group_records_by_alias, self._group_records_by_path = cached
            return
        records = DataLoader.load_hdf5_group_index(self.hdf5_path, preferred_path=group_index_path)
        by_alias: Dict[str, List[Dict[str, str]]] = defaultdict(list)
        by_path: Dict[str, Dict[str, str]] = {}
        seen_pairs: Set[Tuple[str, str]] = set()
        for record in records:
            group_path = DataLoader._clean_meta_text(record.get('group_path', ''))
            spec_path = DataLoader._clean_meta_text(record.get('spec_path', ''))
            collision_path = spec_path[:-len('/spec')] if spec_path.endswith('/spec') else ''
            for path_value in [group_path, spec_path, collision_path]:
                if path_value and path_value not in by_path:
                    by_path[path_value] = record
            aliases = [
                DataLoader._clean_meta_text(record.get('candidate_id', '')),
                DataLoader._normalize_pmd_compound_id_text(record.get('pmd_compound_id', '')),
                DataLoader._normalize_inchikey14_text(record.get('inchikey14', '')),
                DataLoader._normalize_pubchem_cid_text(record.get('pubchem_cid', '')),
                DataLoader._clean_meta_text(record.get('pms_id', '')),
            ]
            for alias in aliases:
                if not alias:
                    continue
                pair = (alias, DataLoader._clean_meta_text(record.get('group_path', '')))
                if pair in seen_pairs:
                    continue
                seen_pairs.add(pair)
                by_alias[alias].append(record)
        self._group_index_records = records
        self._group_records_by_alias = dict(by_alias)
        self._group_records_by_path = by_path
        FlashHDF5ReferenceSearcher._GROUP_INDEX_CACHE[cache_key] = (
            self._group_index_records,
            self._group_records_by_alias,
            self._group_records_by_path,
        )

    def _candidate_lookup_keys(self,
                               candidate_id: Any,
                               annotation_lookup: Optional[Dict[str, Dict[str, str]]] = None,
                               extra_meta: Optional[Dict[str, Any]] = None) -> List[str]:
        aliases: List[str] = []
        seen: Set[str] = set()

        def add(value: Any) -> None:
            for normalized in (
                DataLoader._clean_meta_text(value),
                DataLoader._normalize_pmd_compound_id_text(value),
                DataLoader._normalize_inchikey_text(value),
                DataLoader._normalize_inchikey14_text(value),
                DataLoader._normalize_pubchem_cid_text(value),
            ):
                text = DataLoader._clean_meta_text(normalized)
                if text and text not in seen:
                    seen.add(text)
                    aliases.append(text)

        add(candidate_id)
        meta = dict(extra_meta or {})
        for key in ['candidate_id', 'pmd_compound_id', 'inchikey', 'inchikey14', 'pubchem_cid', 'pms_id']:
            add(meta.get(key, ''))
        if annotation_lookup is not None:
            resolved = DataLoader.resolve_annotation_meta(annotation_lookup, candidate_id)
            for key in ['internal_id', 'pmd_compound_id', 'inchikey', 'inchikey14', 'pubchem_cid', 'pms_id']:
                add(resolved.get(key, ''))
        return aliases

    def _load_group_entries(self, h5: Any, group_record: Dict[str, str]) -> Tuple[List[Dict[str, Any]], Dict[str, Any]]:
        group_path = DataLoader._clean_meta_text(group_record.get('group_path', ''))
        if not group_path or group_path not in h5:
            return [], {}
        group = h5[group_path]
        entries: List[Dict[str, Any]] = []
        max_spectra = max(0, int(getattr(self.config, 'HDF5_LAZY_MAX_SPECTRA_PER_CANDIDATE', 0) or 0))
        meta_out: Dict[str, Any] = {
            'candidate_id': DataLoader._clean_meta_text(group_record.get('candidate_id', '')),
            'pmd_compound_id': DataLoader._normalize_pmd_compound_id_text(group_record.get('pmd_compound_id', '') or group_record.get('candidate_id', '')),
            'inchikey': DataLoader._normalize_inchikey_text(group_record.get('candidate_id', '')),
            'inchikey14': DataLoader._normalize_inchikey14_text(group_record.get('inchikey14', '')),
            'pubchem_cid': DataLoader._normalize_pubchem_cid_text(group_record.get('pubchem_cid', '')),
            'pms_id': DataLoader._clean_meta_text(group_record.get('pms_id', '')),
            'compound_name': DataLoader._clean_meta_text(group_record.get('compound_name', '')),
            'smiles': DataLoader._clean_meta_text(group_record.get('smiles', '')),
            'rt': DataLoader._parse_first_float(group_record.get('rt', '')),
            'precursor_mz': DataLoader._parse_first_float(group_record.get('precursor_mz', '')),
            'adduct': DataLoader._normalize_adduct_text(group_record.get('adduct', '')),
        }

        for child_name in sorted(group.keys()):
            child = group[child_name]
            spec_ds = child['spec'] if hasattr(child, 'keys') and 'spec' in child.keys() else None
            if spec_ds is None:
                continue
            try:
                peaks_arr = np.asarray(spec_ds[()], dtype=np.float32)
            except Exception:
                continue
            if peaks_arr.ndim != 2 or peaks_arr.shape[0] == 0 or peaks_arr.shape[1] < 2:
                continue
            peaks_arr = peaks_arr[:, :2]
            child_meta: Dict[str, Any] = {str(k): self._decode_any(v) for k, v in child.attrs.items()}
            ce = DataLoader._extract_ce_from_text(child_name)
            if ce is None:
                ce = DataLoader._parse_first_float(child_meta.get('CE'))
            rt = DataLoader._extract_rt_from_mapping(child_meta, default=meta_out.get('rt'))
            precursor_mz = DataLoader._extract_precursor_mz_from_mapping(child_meta, default=meta_out.get('precursor_mz'))
            adduct = DataLoader._extract_adduct_from_mapping(child_meta, default=meta_out.get('adduct', ''))
            entries.append({
                'ce': ce,
                'rt': rt,
                'peaks': peaks_arr,
                'precursor_mz': precursor_mz,
                'adduct': adduct,
                'source': self.hdf5_path or '',
            })
            if meta_out.get('rt', None) is None and rt is not None:
                meta_out['rt'] = rt
            if meta_out.get('precursor_mz', None) is None and precursor_mz is not None:
                meta_out['precursor_mz'] = precursor_mz
            if not meta_out.get('adduct') and adduct:
                meta_out['adduct'] = adduct
            if max_spectra > 0 and len(entries) >= max_spectra:
                break
        return entries, meta_out

    def load_library_entries_for_candidates(self,
                                            candidate_ids: Iterable[str],
                                            annotation_lookup: Optional[Dict[str, Dict[str, str]]] = None,
                                            metadata_hint: Optional[Dict[str, Dict[str, Any]]] = None,
                                            ce_target: float = 30.0) -> Tuple[Dict[str, float], Dict[str, np.ndarray], Dict[str, List[Dict[str, Any]]], Dict[str, Dict[str, Any]]]:
        cid_to_rt: Dict[str, float] = {}
        cid_to_peaks: Dict[str, np.ndarray] = {}
        cid_to_library_entries: Dict[str, List[Dict[str, Any]]] = {}
        metadata_cache: Dict[str, Dict[str, Any]] = {}
        requested_ids = sorted({str(cid).strip() for cid in candidate_ids if str(cid).strip()})
        requested_candidate_count_before_cap = len(requested_ids)
        max_candidates = max(0, int(getattr(self.config, 'HDF5_LAZY_MAX_CANDIDATES_PER_LOAD', 0) or 0))
        if max_candidates > 0 and len(requested_ids) > max_candidates:
            requested_ids = requested_ids[:max_candidates]
        self.last_lazy_load_stats = {
            'requested_candidate_count': len(requested_ids),
            'requested_candidate_count_before_cap': int(requested_candidate_count_before_cap),
            'candidate_load_cap': int(max_candidates),
            'candidate_load_cap_dropped_count': int(max(0, requested_candidate_count_before_cap - len(requested_ids))),
            'spectra_per_candidate_cap': int(getattr(self.config, 'HDF5_LAZY_MAX_SPECTRA_PER_CANDIDATE', 0) or 0),
            'cache_hit_candidate_count': 0,
            'hdf5_lookup_candidate_count': 0,
            'hdf5_loaded_candidate_count': 0,
            'hdf5_entry_count': 0,
            'returned_entry_candidate_count': 0,
            'returned_entry_count': 0,
            'no_record_candidate_count': 0,
            'cache_size': len(getattr(self, '_lazy_library_entry_cache', {}) or {}),
        }
        if not self.supports_lazy_library_loading():
            return cid_to_rt, cid_to_peaks, cid_to_library_entries, metadata_cache

        self._ensure_group_index_loaded()
        alias_map = dict(self._group_records_by_alias or {})
        metadata_hint = dict(metadata_hint or {})
        cache_enabled = bool(getattr(self.config, 'HDF5_LAZY_CACHE_ENABLED', True))
        ids_to_lookup: List[str] = []
        for candidate_id in requested_ids:
            hint_hdf5_id = DataLoader._clean_meta_text(metadata_hint.get(candidate_id, {}).get('hdf5_id', ''))
            cached = self._lazy_library_entry_cache.get(candidate_id) if cache_enabled else None
            retry_direct_hint = bool(
                cached is not None
                and hint_hdf5_id
                and not cached[2]
                and not cached[3]
            )
            if cached is not None and not retry_direct_hint:
                rt_value, peaks_value, entries_value, meta_value = cached
                if rt_value is not None:
                    cid_to_rt[candidate_id] = float(rt_value)
                if isinstance(peaks_value, np.ndarray):
                    cid_to_peaks[candidate_id] = peaks_value
                if entries_value:
                    cid_to_library_entries[candidate_id] = entries_value
                if meta_value:
                    metadata_cache[candidate_id] = dict(meta_value)
                self.last_lazy_load_stats['cache_hit_candidate_count'] += 1
            else:
                ids_to_lookup.append(candidate_id)

        candidate_to_records: Dict[str, List[Dict[str, str]]] = {}
        for candidate_id in ids_to_lookup:
            records: List[Dict[str, str]] = []
            seen_group_paths: Set[str] = set()
            for alias in self._candidate_lookup_keys(candidate_id, annotation_lookup=annotation_lookup, extra_meta=metadata_hint.get(candidate_id, {})):
                for record in alias_map.get(alias, []):
                    group_path = DataLoader._clean_meta_text(record.get('group_path', ''))
                    if group_path and group_path not in seen_group_paths:
                        seen_group_paths.add(group_path)
                        records.append(record)
            hint_hdf5_id = DataLoader._clean_meta_text(metadata_hint.get(candidate_id, {}).get('hdf5_id', ''))
            hint_group_path = DataLoader._group_path_from_spec_path(hint_hdf5_id)
            if hint_group_path and hint_group_path not in seen_group_paths:
                records.append({
                    'candidate_id': candidate_id,
                    'group_path': hint_group_path,
                    'spec_path': hint_hdf5_id,
                    'pmd_compound_id': DataLoader._normalize_pmd_compound_id_text(metadata_hint.get(candidate_id, {}).get('pmd_compound_id', '') or candidate_id),
                    'inchikey14': DataLoader._normalize_inchikey14_text(metadata_hint.get(candidate_id, {}).get('inchikey14', '')),
                    'pubchem_cid': DataLoader._normalize_pubchem_cid_text(metadata_hint.get(candidate_id, {}).get('pubchem_cid', '')),
                    'pms_id': DataLoader._clean_meta_text(metadata_hint.get(candidate_id, {}).get('pms_id', '')),
                    'compound_name': DataLoader._clean_meta_text(metadata_hint.get(candidate_id, {}).get('compound_name', '')),
                    'smiles': DataLoader._clean_meta_text(metadata_hint.get(candidate_id, {}).get('smiles', '')),
                    'rt': DataLoader._clean_meta_text(metadata_hint.get(candidate_id, {}).get('rt', '')),
                    'precursor_mz': DataLoader._clean_meta_text(metadata_hint.get(candidate_id, {}).get('precursor_mz', '')),
                    'adduct': DataLoader._clean_meta_text(metadata_hint.get(candidate_id, {}).get('adduct', '')),
                })
            if records:
                candidate_to_records[candidate_id] = records
            elif cache_enabled:
                self._lazy_library_entry_cache[candidate_id] = (None, None, [], {})

        self.last_lazy_load_stats['hdf5_lookup_candidate_count'] = len(candidate_to_records)
        self.last_lazy_load_stats['no_record_candidate_count'] = max(0, len(ids_to_lookup) - len(candidate_to_records))
        if not candidate_to_records or not self.hdf5_path:
            self.last_lazy_load_stats['returned_entry_candidate_count'] = len(cid_to_library_entries)
            self.last_lazy_load_stats['returned_entry_count'] = sum(len(v) for v in cid_to_library_entries.values())
            self.last_lazy_load_stats['cache_size'] = len(self._lazy_library_entry_cache)
            return cid_to_rt, cid_to_peaks, cid_to_library_entries, metadata_cache

        new_hdf5_loaded_candidate_count = 0
        new_hdf5_entry_count = 0
        with h5py.File(self.hdf5_path, 'r') as h5:
            for candidate_id, group_records in candidate_to_records.items():
                all_entries: List[Dict[str, Any]] = []
                merged_meta: Dict[str, Any] = {}
                for group_record in group_records:
                    entries, meta = self._load_group_entries(h5, group_record)
                    all_entries.extend(entries)
                    for key, value in meta.items():
                        if value not in (None, '', []):
                            merged_meta.setdefault(key, value)
                norm_entries = DataLoader._finalize_library_entries(all_entries)
                if norm_entries:
                    cid_to_library_entries[candidate_id] = norm_entries
                    new_hdf5_loaded_candidate_count += 1
                    new_hdf5_entry_count += len(norm_entries)
                    default_entry = DataLoader._choose_default_library_entry(norm_entries, ce_target)
                    if default_entry is not None:
                        if default_entry.get('rt') is not None:
                            cid_to_rt[candidate_id] = float(default_entry.get('rt') or 0.0)
                        peaks = default_entry.get('peaks')
                        if isinstance(peaks, np.ndarray):
                            cid_to_peaks[candidate_id] = peaks
                        if merged_meta.get('precursor_mz', None) in (None, '') and default_entry.get('precursor_mz', None) is not None:
                            merged_meta['precursor_mz'] = default_entry.get('precursor_mz')
                        if merged_meta.get('rt', None) in (None, '') and default_entry.get('rt', None) is not None:
                            merged_meta['rt'] = default_entry.get('rt')
                        if merged_meta.get('adduct', None) in (None, '') and default_entry.get('adduct', None):
                            merged_meta['adduct'] = default_entry.get('adduct')
                if merged_meta:
                    metadata_cache[candidate_id] = merged_meta
                if cache_enabled:
                    self._lazy_library_entry_cache[candidate_id] = (
                        cid_to_rt.get(candidate_id),
                        cid_to_peaks.get(candidate_id),
                        cid_to_library_entries.get(candidate_id, []),
                        metadata_cache.get(candidate_id, {}),
                    )
        self.last_lazy_load_stats['hdf5_loaded_candidate_count'] = int(new_hdf5_loaded_candidate_count)
        self.last_lazy_load_stats['hdf5_entry_count'] = int(new_hdf5_entry_count)
        self.last_lazy_load_stats['returned_entry_candidate_count'] = len(cid_to_library_entries)
        self.last_lazy_load_stats['returned_entry_count'] = sum(len(v) for v in cid_to_library_entries.values())
        self.last_lazy_load_stats['cache_size'] = len(self._lazy_library_entry_cache)
        return cid_to_rt, cid_to_peaks, cid_to_library_entries, metadata_cache

    @staticmethod
    def _decode_any(value: Any) -> str:
        if value is None:
            return ''
        try:
            if isinstance(value, bytes):
                return value.decode('utf-8', errors='replace').strip()
        except Exception:
            pass
        try:
            if isinstance(value, np.ndarray):
                if value.ndim == 0:
                    return FlashHDF5ReferenceSearcher._decode_any(value.item())
                if value.size == 1:
                    return FlashHDF5ReferenceSearcher._decode_any(value.reshape(-1)[0])
        except Exception:
            pass
        return str(value).strip()

    def _group_index_record_for_node(self, node_path: str) -> Dict[str, str]:
        try:
            self._ensure_group_index_loaded()
        except Exception:
            return {}
        by_path = self._group_records_by_path or {}
        node_path = DataLoader._clean_meta_text(node_path)
        if not node_path:
            return {}
        candidates = [node_path]
        if not node_path.endswith('/spec'):
            candidates.append(f'{node_path}/spec')
        if node_path.endswith('/spec'):
            candidates.append(node_path[:-len('/spec')])
        group_path = DataLoader._group_path_from_spec_path(node_path)
        if group_path:
            candidates.append(group_path)
        for candidate in candidates:
            record = by_path.get(candidate)
            if record:
                return dict(record)
        return {}

    def _merge_group_index_record_into_attrs(self, attrs: Dict[str, Any], record: Dict[str, str]) -> Dict[str, Any]:
        if not record:
            return attrs
        merged = dict(attrs)

        def set_if_empty(key: str, value: Any) -> None:
            if DataLoader._clean_meta_text(merged.get(key, '')):
                return
            text = DataLoader._clean_meta_text(value)
            if text:
                merged[key] = text

        set_if_empty('candidate_id', record.get('candidate_id', ''))
        set_if_empty('compound_id', record.get('pmd_compound_id', '') or record.get('candidate_id', ''))
        set_if_empty('pmd_compound_id', record.get('pmd_compound_id', ''))
        set_if_empty('inchikey14', record.get('inchikey14', ''))
        set_if_empty('pms_id', record.get('pms_id', ''))
        set_if_empty('spec_name', record.get('pms_id', ''))
        set_if_empty('compound_name', record.get('compound_name', ''))
        set_if_empty('smiles', record.get('smiles', ''))
        set_if_empty('rt', record.get('rt', ''))
        set_if_empty('precursor_mz', record.get('precursor_mz', ''))
        set_if_empty('adduct', record.get('adduct', ''))
        set_if_empty('pubchem_cid', record.get('pubchem_cid', ''))
        return merged

    def _get_node_meta(self, h5: Any, node_path: str) -> Dict[str, Any]:
        node_path = str(node_path or '').strip()
        if not node_path:
            return {}
        if node_path in self._hdf5_node_meta_cache:
            return dict(self._hdf5_node_meta_cache[node_path])

        candidates = [node_path]
        if node_path not in h5 and not node_path.endswith('/spec'):
            candidates.append(f"{node_path}/spec")
        meta: Dict[str, Any] = {}
        for candidate in candidates:
            if candidate not in h5:
                continue
            node = h5[candidate]
            if hasattr(node, 'keys') and 'spec' in node.keys():
                attrs_obj = getattr(node, 'attrs', {})
            else:
                parent = node.parent if hasattr(node, 'parent') else None
                attrs_obj = parent.attrs if parent is not None else getattr(node, 'attrs', {})
            try:
                attrs = {str(k): self._decode_any(v) for k, v in attrs_obj.items()}
            except Exception:
                attrs = {}
            attrs = self._merge_group_index_record_into_attrs(attrs, self._group_index_record_for_node(candidate))

            raw_id = ''
            for key in ['inchikey14', 'InChIKey14', 'ikey14', 'IKey14',
                        'inchikey', 'InChIKey', 'ikey', 'IKey',
                        'pubchem_cid', 'CID', 'cid', 'spec_name', 'compound_id',
                        'name', 'Name', 'TITLE', 'title']:
                raw_val = attrs.get(key, '')
                if raw_val:
                    raw_id = raw_val
                    break
            if not raw_id:
                parts = str(candidate).split('/')
                pred_part = next((p for p in parts if p.startswith('pred_')), None)
                raw_id = pred_part if pred_part is not None else (parts[0] if parts else '')

            candidate_id = ''
            pmd_compound_id = ''
            for key in ['pmd_compound_id', 'PMD_COMPOUND_ID', 'compound_id']:
                pmd_compound_id = DataLoader._normalize_pmd_compound_id_text(attrs.get(key, ''))
                if pmd_compound_id:
                    break
            ikey = ''
            ik14 = ''
            for key in ['inchikey14', 'InChIKey14', 'ikey14', 'IKey14']:
                ik14 = DataLoader._normalize_inchikey14_text(attrs.get(key, ''))
                if ik14:
                    break
            if not ik14:
                for key in ['inchikey', 'InChIKey', 'ikey', 'IKey']:
                    ikey = DataLoader._normalize_inchikey_text(attrs.get(key, ''))
                    ik14 = DataLoader._normalize_inchikey14_text(ikey or attrs.get(key, ''))
                    if ik14:
                        break
            if not ikey:
                m = re.search(r'(?:^|/)ikey\s+([^/]+)', str(node_path), flags=re.IGNORECASE)
                if m:
                    ikey = DataLoader._normalize_inchikey_text(m.group(1))
                    if not ik14:
                        ik14 = DataLoader._normalize_inchikey14_text(ikey)
            if pmd_compound_id:
                candidate_id = pmd_compound_id
            elif ikey:
                candidate_id = ikey
            elif ik14:
                candidate_id = ik14
            else:
                raw_pubchem = ''
                for key in ['pubchem_cid', 'CID', 'cid']:
                    raw_pubchem = DataLoader._normalize_pubchem_cid_text(attrs.get(key, ''))
                    if raw_pubchem:
                        break
                candidate_id = raw_pubchem or DataLoader._normalize_lib_id(raw_id)

            precursor_mz = DataLoader._extract_precursor_mz_from_mapping(attrs, default=None)
            rt = DataLoader._extract_rt_from_mapping(attrs, default=None)
            adduct = DataLoader._extract_adduct_from_mapping(attrs, default='')
            if not adduct:
                adduct = DataLoader._normalize_adduct_text(raw_id)
            pms_id = ''
            for key in ['PMS_ID', 'pms_id', 'spec_name', 'SpecName']:
                pms_id = DataLoader._clean_meta_text(attrs.get(key, ''))
                if pms_id:
                    break

            compound_name = ''
            for key in ['name', 'Name', 'TITLE', 'title', 'compound_name', 'pubchem_title']:
                compound_name = DataLoader._clean_meta_text(attrs.get(key, ''))
                if compound_name:
                    break

            smiles = ''
            for key in ['smiles', 'SMILES', 'Smiles', 'canonical_smiles', 'CanonicalSMILES']:
                smiles = DataLoader._clean_meta_text(attrs.get(key, ''))
                if smiles:
                    break

            pubchem_cid = ''
            for key in ['pubchem_cid', 'CID', 'cid']:
                pubchem_cid = DataLoader._normalize_pubchem_cid_text(attrs.get(key, ''))
                if pubchem_cid:
                    break

            meta = {
                'candidate_id': candidate_id,
                'pmd_compound_id': pmd_compound_id,
                'inchikey': ikey,
                'inchikey14': ik14,
                'pubchem_cid': pubchem_cid,
                'pms_id': pms_id,
                'compound_name': compound_name,
                'smiles': smiles,
                'rt': rt,
                'precursor_mz': precursor_mz,
                'adduct': adduct,
                'hdf5_id': node_path,
            }
            self._hdf5_node_meta_cache[node_path] = dict(meta)
            return meta

        self._hdf5_node_meta_cache[node_path] = {}
        return {}

    @staticmethod
    def _extract_candidate_id(match: Dict[str, Any], meta: Optional[Dict[str, Any]] = None) -> str:
        meta = dict(meta or {})
        for key in ['pmd_compound_id', 'inchikey', 'candidate_id', 'inchikey14', 'pubchem_cid']:
            value = meta.get(key, '')
            if key == 'pmd_compound_id':
                pmd_id = DataLoader._normalize_pmd_compound_id_text(value)
                if pmd_id:
                    return pmd_id
            if key == 'inchikey':
                ikey = DataLoader._normalize_inchikey_text(value)
                if ikey:
                    return ikey
            if key == 'candidate_id' and DataLoader._clean_meta_text(value):
                pmd_id = DataLoader._normalize_pmd_compound_id_text(value)
                ikey = DataLoader._normalize_inchikey_text(value)
                return pmd_id or ikey or DataLoader._clean_meta_text(value)
            if key == 'inchikey14':
                ik14 = DataLoader._normalize_inchikey14_text(value)
                if ik14:
                    return ik14
            if key == 'pubchem_cid':
                cid = DataLoader._normalize_pubchem_cid_text(value)
                if cid:
                    return cid

        for key in ('pmd_compound_id', 'compound_id'):
            pmd_id = DataLoader._normalize_pmd_compound_id_text(match.get(key, ''))
            if pmd_id:
                return pmd_id
        for key in ('inchikey14', 'ikey14', 'lib_inchikey14'):
            ik14 = DataLoader._normalize_inchikey14_text(match.get(key, ''))
            if ik14:
                return ik14
        for key in ('inchikey', 'ikey', 'lib_inchikey'):
            ikey = DataLoader._normalize_inchikey_text(match.get(key, ''))
            if ikey:
                return ikey
            ik14 = DataLoader._normalize_inchikey14_text(match.get(key, ''))
            if ik14:
                return ik14
        for key in ('pubchem_cid', 'CID', 'cid'):
            cid = DataLoader._normalize_pubchem_cid_text(match.get(key, ''))
            if cid:
                return cid
        return DataLoader._normalize_lib_id(match.get('id', '') or match.get('name', '') or '')

    def _flash_result_cache_enabled(self) -> bool:
        return bool(getattr(self.config, 'FLASH_RESULT_CACHE_ENABLED', True))

    def _flash_result_cache_max_entries(self) -> int:
        try:
            return max(0, int(getattr(self.config, 'FLASH_RESULT_CACHE_MAX_ENTRIES', 0) or 0))
        except Exception:
            return 0

    @staticmethod
    def _copy_flash_candidate_map(candidate_map: Dict[str, Dict[str, Any]]) -> Dict[str, Dict[str, Any]]:
        return {str(cid): dict(record or {}) for cid, record in (candidate_map or {}).items()}

    @staticmethod
    def _spectrum_hash_for_flash_cache(spec: SpectrumData) -> str:
        digest = hashlib.blake2b(digest_size=16)
        try:
            digest.update(f"{float(spec.precursor_mz):.8f}".encode('ascii', errors='ignore'))
        except Exception:
            digest.update(str(getattr(spec, 'precursor_mz', '')).encode('utf-8', errors='ignore'))
        for arr in (getattr(spec, 'ms2_mz', None), getattr(spec, 'ms2_intensity', None)):
            if arr is None:
                digest.update(b'none')
                continue
            try:
                arr_np = np.ascontiguousarray(arr, dtype=np.float32)
                digest.update(str(arr_np.shape).encode('ascii', errors='ignore'))
                digest.update(arr_np.tobytes())
            except Exception:
                digest.update(str(arr).encode('utf-8', errors='ignore'))
        return digest.hexdigest()

    def _flash_search_params_key(self) -> Tuple[Any, ...]:
        flash_index_path = str(getattr(self.config, 'FLASH_INDEX_PATH', '') or '').strip()
        try:
            flash_index_path = str(Path(flash_index_path).resolve()) if flash_index_path else ''
        except Exception:
            pass
        hdf5_path = str(self.hdf5_path or '').strip()
        try:
            hdf5_path = str(Path(hdf5_path).resolve()) if hdf5_path else ''
        except Exception:
            pass
        pmd_db_dir = str(getattr(self.config, 'PMD_DB_DIR', '') or '').strip()
        pmd_map_path = str(getattr(self.config, 'PMD_COMPOUND_ID_MAP_PATH', '') or '').strip()
        return (
            flash_index_path,
            hdf5_path,
            int(getattr(self.config, 'FLASH_TOPN_CANDIDATES', 200) or 0),
            float(getattr(self.config, 'FLASH_MIN_SIMILARITY', 0.0) or 0.0),
            float(getattr(self.config, 'MZ_TOLERANCE', 0.0) or 0.0),
            float(getattr(self.config, 'FLASH_MS2_TOLERANCE', getattr(self.config, 'MS2_MZ_TOL', 0.0)) or 0.0),
            bool(getattr(self.config, 'FLASH_ONLY_USE_IDENTITY_SEARCH', True)),
            pmd_db_dir,
            pmd_map_path,
        )

    def _flash_result_cache_key(self, unknown_id: str, spec: SpectrumData, params_key: Tuple[Any, ...]) -> Tuple[Any, ...]:
        return (str(unknown_id), self._spectrum_hash_for_flash_cache(spec), params_key)

    def _get_flash_result_cache(
        self,
        cache_key: Tuple[Any, ...],
    ) -> Optional[Tuple[Dict[str, Dict[str, Any]], Dict[str, Dict[str, Any]]]]:
        if not self._flash_result_cache_enabled():
            return None
        cached = self._flash_result_cache.get(cache_key)
        if cached is None:
            return None
        try:
            self._flash_result_cache.move_to_end(cache_key)
        except Exception:
            pass
        candidate_map, meta_map = cached
        return self._copy_flash_candidate_map(candidate_map), self._copy_flash_candidate_map(meta_map)

    def _store_flash_result_cache(
        self,
        cache_key: Tuple[Any, ...],
        candidate_map: Dict[str, Dict[str, Any]],
        meta_map: Dict[str, Dict[str, Any]],
    ) -> int:
        if not self._flash_result_cache_enabled():
            return 0
        self._flash_result_cache[cache_key] = (
            self._copy_flash_candidate_map(candidate_map),
            self._copy_flash_candidate_map(meta_map),
        )
        try:
            self._flash_result_cache.move_to_end(cache_key)
        except Exception:
            pass
        evicted = 0
        max_entries = self._flash_result_cache_max_entries()
        while max_entries > 0 and len(self._flash_result_cache) > max_entries:
            try:
                self._flash_result_cache.popitem(last=False)
                evicted += 1
            except Exception:
                break
        return evicted

    def _resolve_pmd_compound_id_cached(self, candidate_id: str) -> str:
        release_dir = str(getattr(self.config, 'PMD_DB_DIR', '') or '')
        map_path = str(getattr(self.config, 'PMD_COMPOUND_ID_MAP_PATH', '') or '')
        key = (str(candidate_id or ''), release_dir, map_path)
        cached = self._pmd_id_resolution_cache.get(key)
        if cached is not None:
            return cached
        pmd_id, _, _ = DataLoader.resolve_pmd_compound_id(candidate_id, release_dir, map_path)
        resolved = pmd_id or ''
        self._pmd_id_resolution_cache[key] = resolved
        return resolved

    def search_candidates_for_unknowns(
        self,
        unknown_ids: List[str],
        spectra: Dict[str, SpectrumData]
    ) -> Tuple[Dict[str, Dict[str, Dict[str, Any]]], Dict[str, Dict[str, Any]]]:
        results_by_unknown: Dict[str, Dict[str, Dict[str, Any]]] = {}
        metadata_cache: Dict[str, Dict[str, Any]] = {}
        cache_enabled = self._flash_result_cache_enabled()
        params_key = self._flash_search_params_key()
        stats: Dict[str, Any] = {
            'flash_result_cache_enabled': bool(cache_enabled),
            'flash_result_cache_max_entries': int(self._flash_result_cache_max_entries()),
            'flash_result_cache_entry_count_before': int(len(self._flash_result_cache)),
            'flash_result_cache_entry_count_after': int(len(self._flash_result_cache)),
            'flash_result_cache_hit_count': 0,
            'flash_result_cache_miss_count': 0,
            'flash_result_cache_store_count': 0,
            'flash_result_cache_eviction_count': 0,
            'flash_result_cache_reused_candidate_count': 0,
            'flash_total_unknown_count': int(len(unknown_ids or [])),
            'flash_valid_spectrum_count': 0,
            'flash_searched_unknown_count': 0,
            'flash_skipped_missing_spectrum_count': 0,
            'flash_skipped_empty_spectrum_count': 0,
            'flash_skipped_bad_spectrum_count': 0,
            'flash_skipped_cleaned_empty_count': 0,
            'flash_raw_hit_count': 0,
            'flash_dedup_hit_count': 0,
            'flash_metadata_cache_size': 0,
        }
        self.last_flash_search_stats = dict(stats)
        if not self.enabled or self.searcher is None:
            return results_by_unknown, metadata_cache
        topn = int(getattr(self.config, 'FLASH_TOPN_CANDIDATES', 200) or 0)
        if topn <= 0:
            stats['flash_topn_candidates'] = int(topn)
            stats['flash_search_skipped_reason'] = 'FLASH_TOPN_CANDIDATES<=0'
            self.last_flash_search_stats = dict(stats)
            return results_by_unknown, metadata_cache

        h5 = None
        if self.hdf5_path and HAS_H5PY and os.path.exists(self.hdf5_path):
            try:
                h5 = h5py.File(self.hdf5_path, 'r')
            except Exception as e:
                logger.warning(
                    f"Failed to open Flash metadata HDF5; continuing with index search results only: {e}"
                )
                h5 = None

        try:
            for unknown_id in tqdm(unknown_ids, desc="Searching Flash reference library"):
                spec = spectra.get(unknown_id)
                if spec is None or spec.ms2_mz is None or spec.ms2_intensity is None:
                    stats['flash_skipped_missing_spectrum_count'] += 1
                    continue
                if len(spec.ms2_mz) == 0 or len(spec.ms2_intensity) == 0:
                    stats['flash_skipped_empty_spectrum_count'] += 1
                    continue
                stats['flash_valid_spectrum_count'] += 1

                cache_key: Optional[Tuple[Any, ...]] = None
                if cache_enabled:
                    try:
                        cache_key = self._flash_result_cache_key(str(unknown_id), spec, params_key)
                        cached = self._get_flash_result_cache(cache_key)
                    except Exception:
                        cached = None
                        cache_key = None
                    if cached is not None:
                        cached_hits, cached_meta = cached
                        stats['flash_result_cache_hit_count'] += 1
                        stats['flash_result_cache_reused_candidate_count'] += len(cached_hits)
                        if cached_hits:
                            results_by_unknown[str(unknown_id)] = cached_hits
                        for cid, meta in cached_meta.items():
                            meta_entry = metadata_cache.setdefault(str(cid), {})
                            for key, value in dict(meta or {}).items():
                                if value not in (None, '', []):
                                    meta_entry[key] = value
                        continue
                    stats['flash_result_cache_miss_count'] += 1
                try:
                    peaks = np.column_stack((spec.ms2_mz.astype(np.float32), spec.ms2_intensity.astype(np.float32)))
                except Exception:
                    stats['flash_skipped_bad_spectrum_count'] += 1
                    continue
                try:
                    peaks_clean = self.searcher.clean_spectrum_for_search(
                        precursor_mz=float(spec.precursor_mz),
                        peaks=peaks,
                    )
                except Exception:
                    peaks_clean = None
                if peaks_clean is None or len(peaks_clean) == 0:
                    stats['flash_skipped_cleaned_empty_count'] += 1
                    if cache_key is not None:
                        stats['flash_result_cache_eviction_count'] += self._store_flash_result_cache(cache_key, {}, {})
                        stats['flash_result_cache_store_count'] += 1
                    continue

                method = 'identity' if getattr(self.config, 'FLASH_ONLY_USE_IDENTITY_SEARCH', True) else 'identity'
                try:
                    sim_dict = self.searcher.search(
                        precursor_mz=float(spec.precursor_mz),
                        peaks=peaks_clean,
                        ms1_tolerance_in_da=float(self.config.MZ_TOLERANCE),
                        ms2_tolerance_in_da=float(getattr(self.config, 'FLASH_MS2_TOLERANCE', self.config.MS2_MZ_TOL)),
                        method=method,
                    )
                    raw_hits = self.searcher.get_topn_matches(
                        sim_dict['identity_search'],
                        topn=topn,
                        min_similarity=float(getattr(self.config, 'FLASH_MIN_SIMILARITY', 0.0)),
                    )
                except Exception:
                    raw_hits = []
                stats['flash_searched_unknown_count'] += 1
                stats['flash_raw_hit_count'] += len(raw_hits)

                dedup_hits: Dict[str, Dict[str, Any]] = {}
                candidate_meta_records: Dict[str, Dict[str, Any]] = {}
                for hit in raw_hits:
                    hit = dict(hit)
                    node_meta = {}
                    hdf5_id = str(hit.get('id', '') or '').strip()
                    if h5 is not None and hdf5_id:
                        node_meta = self._get_node_meta(h5, hdf5_id)

                    candidate_id = self._extract_candidate_id(hit, node_meta)
                    if not candidate_id:
                        continue
                    pmd_id = self._resolve_pmd_compound_id_cached(candidate_id)
                    if pmd_id:
                        node_meta = dict(node_meta)
                        node_meta.setdefault('pmd_compound_id', pmd_id)
                        candidate_id = pmd_id

                    lib_rt = node_meta.get('rt', None)
                    if lib_rt is None:
                        lib_rt = DataLoader._extract_rt_from_mapping(hit, default=None)

                    lib_precursor_mz = node_meta.get('precursor_mz', None)
                    if lib_precursor_mz is None:
                        lib_precursor_mz = DataLoader._extract_precursor_mz_from_mapping(hit, default=None)
                    lib_adduct = DataLoader._normalize_adduct_text(node_meta.get('adduct', ''))
                    if not lib_adduct:
                        lib_adduct = DataLoader._extract_adduct_from_mapping(hit, default='')
                    hit_record = {
                        'candidate_id': candidate_id,
                        'entropy_similarity': float(hit.get('entropy_similarity', 0.0) or 0.0),
                        'lib_rt': lib_rt,
                        'lib_precursor_mz': lib_precursor_mz,
                        'adduct': lib_adduct,
                        'hdf5_id': hdf5_id,
                        'pmd_compound_id': node_meta.get('pmd_compound_id', ''),
                        'inchikey': node_meta.get('inchikey', ''),
                        'inchikey14': node_meta.get('inchikey14', ''),
                        'pubchem_cid': node_meta.get('pubchem_cid', ''),
                        'pms_id': node_meta.get('pms_id', ''),
                        'compound_name': node_meta.get('compound_name', ''),
                        'smiles': node_meta.get('smiles', ''),
                    }
                    prev = dedup_hits.get(candidate_id)
                    if prev is None or hit_record['entropy_similarity'] > float(prev.get('entropy_similarity', 0.0) or 0.0):
                        dedup_hits[candidate_id] = hit_record
                    meta_entry = metadata_cache.setdefault(candidate_id, {})
                    for key, value in {
                        'candidate_id': candidate_id,
                        'rt': lib_rt,
                        'precursor_mz': lib_precursor_mz,
                        'adduct': lib_adduct,
                        'pmd_compound_id': node_meta.get('pmd_compound_id', ''),
                        'inchikey': node_meta.get('inchikey', ''),
                        'inchikey14': node_meta.get('inchikey14', ''),
                        'pubchem_cid': node_meta.get('pubchem_cid', ''),
                        'pms_id': node_meta.get('pms_id', ''),
                        'compound_name': node_meta.get('compound_name', ''),
                        'smiles': node_meta.get('smiles', ''),
                        'hdf5_id': hdf5_id,
                    }.items():
                        if value not in (None, '', []):
                            meta_entry[key] = value
                    candidate_meta_records[candidate_id] = dict(meta_entry)

                stats['flash_dedup_hit_count'] += len(dedup_hits)
                sorted_hits: Dict[str, Dict[str, Any]] = {}
                if dedup_hits:
                    sorted_hits = dict(
                        sorted(dedup_hits.items(), key=lambda kv: float(kv[1].get('entropy_similarity', 0.0)), reverse=True)
                    )
                    results_by_unknown[str(unknown_id)] = sorted_hits
                if cache_key is not None:
                    stats['flash_result_cache_eviction_count'] += self._store_flash_result_cache(
                        cache_key,
                        sorted_hits,
                        candidate_meta_records,
                    )
                    stats['flash_result_cache_store_count'] += 1
        finally:
            if h5 is not None:
                try:
                    h5.close()
                except Exception:
                    pass

        total_hits = sum(len(v) for v in results_by_unknown.values())
        stats['flash_result_cache_entry_count_after'] = int(len(self._flash_result_cache))
        stats['flash_metadata_cache_size'] = int(len(metadata_cache))
        self.last_flash_search_stats = dict(stats)
        logger.info(
            "Flash reference-library search complete: %d unknowns matched, total candidates=%d",
            len(results_by_unknown), total_hits
        )
        logger.info(
            "Flash result cache stats: enabled=%s hit=%d miss=%d searched=%d reused_candidates=%d stored=%d evicted=%d entries=%d",
            bool(stats.get('flash_result_cache_enabled', False)),
            int(stats.get('flash_result_cache_hit_count', 0) or 0),
            int(stats.get('flash_result_cache_miss_count', 0) or 0),
            int(stats.get('flash_searched_unknown_count', 0) or 0),
            int(stats.get('flash_result_cache_reused_candidate_count', 0) or 0),
            int(stats.get('flash_result_cache_store_count', 0) or 0),
            int(stats.get('flash_result_cache_eviction_count', 0) or 0),
            int(stats.get('flash_result_cache_entry_count_after', 0) or 0),
        )
        return results_by_unknown, metadata_cache


# ==================== 相似度计算模块 ====================
class _DeterministicMCSProgress(rdFMCS.MCSProgress):
    """Bound FMCS by deterministic search progress instead of wall time.

    RDKit 2026.03.1 invokes the callback deterministically during the FMCS
    search, while ``MCSProgressData.seedProcessed`` remains zero in this build.
    Counting callback invocations therefore provides the usable deterministic
    work unit. Returning ``False`` marks the result as canceled; callers must
    discard that partial result.
    """

    def __init__(self, max_progress_steps: int):
        super().__init__()
        self.max_progress_steps = max(int(max_progress_steps), 1)
        self.progress_steps = 0

    def __call__(self, _progress, _parameters) -> bool:
        self.progress_steps += 1
        return self.progress_steps < self.max_progress_steps


class SimilarityCalculator:
    def __init__(self, morgan_radius: int = 2):
        self.mfpgen = rdFingerprintGenerator.GetMorganGenerator(radius=morgan_radius)
        self._fp_cache = {}
        self._mcs_cache = {}

    def get_morgan_fingerprint(self, smiles: str):
        if smiles in self._fp_cache:
            return self._fp_cache[smiles]
        mol = Chem.MolFromSmiles(smiles)
        fp = self.mfpgen.GetSparseCountFingerprint(mol) if mol else None
        self._fp_cache[smiles] = fp
        return fp

    def calculate_structural_similarity(self, smiles1: str, smiles2: str) -> float:
        fp1 = self.get_morgan_fingerprint(smiles1)
        fp2 = self.get_morgan_fingerprint(smiles2)
        if fp1 is None or fp2 is None:
            return 0.0
        return float(DataStructs.DiceSimilarity(fp1, fp2))

    def calculate_structural_similarity_optional(self, smiles1: str, smiles2: str) -> Optional[float]:
        if not str(smiles1 or '').strip() or not str(smiles2 or '').strip():
            return None
        fp1 = self.get_morgan_fingerprint(smiles1)
        fp2 = self.get_morgan_fingerprint(smiles2)
        if fp1 is None or fp2 is None:
            return None
        return float(DataStructs.DiceSimilarity(fp1, fp2))

    def calculate_mcs_substructure_ratio_optional(self,
                                                  smiles1: str,
                                                  smiles2: str,
                                                  timeout: int = 0,
                                                  min_atoms: int = 3,
                                                  cache_enabled: bool = True,
                                                  max_progress_steps: int = 20000) -> Optional[float]:
        smi1 = str(smiles1 or '').strip()
        smi2 = str(smiles2 or '').strip()
        if not smi1 or not smi2:
            return None

        try:
            min_atoms_value = max(int(min_atoms or 0), 0)
        except Exception:
            min_atoms_value = 0
        try:
            progress_budget = max(int(max_progress_steps or 0), 0)
        except Exception:
            progress_budget = 0

        # ``timeout`` is intentionally ignored. It remains in the signature so
        # old project files and callers continue to load, but wall-clock
        # termination is not a reproducible scientific work budget.
        _ = timeout

        # FMCS search progress depends on both molecule order and atom order.
        # Build one canonical isomeric-SMILES pair, then use that exact ordering
        # for both the cache key and freshly parsed FMCS molecules.  Sorting
        # only the cache key would permit a forward/reverse caller race to
        # publish different boundary-budget outcomes into the shared cache.
        try:
            input_mol1 = Chem.MolFromSmiles(smi1)
            input_mol2 = Chem.MolFromSmiles(smi2)
            if input_mol1 is None or input_mol2 is None:
                return None
            canonical_pair = tuple(sorted((
                Chem.MolToSmiles(input_mol1, canonical=True, isomericSmiles=True),
                Chem.MolToSmiles(input_mol2, canonical=True, isomericSmiles=True),
            )))
        except Exception:
            return None

        key = (*canonical_pair, min_atoms_value, progress_budget)
        if cache_enabled and key in self._mcs_cache:
            return self._mcs_cache[key]

        if progress_budget <= 0:
            if cache_enabled:
                self._mcs_cache[key] = None
            return None

        mol1 = Chem.MolFromSmiles(canonical_pair[0])
        mol2 = Chem.MolFromSmiles(canonical_pair[1])
        if mol1 is None or mol2 is None:
            if cache_enabled:
                self._mcs_cache[key] = None
            return None

        denom = min(int(mol1.GetNumHeavyAtoms()), int(mol2.GetNumHeavyAtoms()))
        if denom <= 0:
            if cache_enabled:
                self._mcs_cache[key] = None
            return None

        try:
            parameters = rdFMCS.MCSParameters()
            parameters.Timeout = 0
            parameters.AtomCompareParameters.MatchValences = False
            parameters.AtomCompareParameters.RingMatchesRingOnly = True
            parameters.BondCompareParameters.RingMatchesRingOnly = True
            parameters.AtomCompareParameters.CompleteRingsOnly = True
            parameters.BondCompareParameters.CompleteRingsOnly = True
            progress = _DeterministicMCSProgress(progress_budget)
            parameters.ProgressCallback = progress
            mcs = rdFMCS.FindMCS([mol1, mol2], parameters)
        except Exception:
            if cache_enabled:
                self._mcs_cache[key] = None
            return None

        # A canceled MCSResult contains the best partial match found so far.
        # It is not a completed scientific result and must never affect ranks.
        if mcs is None or bool(getattr(mcs, 'canceled', False)):
            score = None
        elif int(getattr(mcs, 'numAtoms', 0) or 0) < min_atoms_value:
            score = 0.0
        else:
            score = float(np.clip(float(mcs.numAtoms) / float(denom), 0.0, 1.0))

        if cache_enabled:
            self._mcs_cache[key] = score
        return score

    def calculate_structural_similarities_bulk(self, query_smiles: str, target_smiles: List[str]) -> List[float]:
        if not target_smiles:
            return []
        query_fp = self.get_morgan_fingerprint(query_smiles)
        if query_fp is None:
            return [0.0] * len(target_smiles)
        valid_idx: List[int] = []
        valid_fps = []
        sims = [0.0] * len(target_smiles)
        for idx, smi in enumerate(target_smiles):
            fp = self.get_morgan_fingerprint(smi)
            if fp is None:
                continue
            valid_idx.append(idx)
            valid_fps.append(fp)
        if not valid_fps:
            return sims
        try:
            bulk = DataStructs.BulkDiceSimilarity(query_fp, valid_fps)
        except Exception:
            bulk = [DataStructs.DiceSimilarity(query_fp, fp) for fp in valid_fps]
        for idx, sim in zip(valid_idx, bulk):
            sims[idx] = float(sim)
        return sims

    @staticmethod
    def _prepare_spectrum(mz: np.ndarray, intensity: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        if mz is None or intensity is None:
            return np.array([], dtype=float), np.array([], dtype=float)
        mz = np.asarray(mz, dtype=float).reshape(-1)
        intensity = np.asarray(intensity, dtype=float).reshape(-1)
        if mz.size == 0 or intensity.size == 0:
            return np.array([], dtype=float), np.array([], dtype=float)
        valid = np.isfinite(mz) & np.isfinite(intensity) & (intensity > 0)
        mz = mz[valid]
        intensity = intensity[valid]
        if mz.size == 0:
            return np.array([], dtype=float), np.array([], dtype=float)
        order = np.argsort(mz)
        return mz[order], intensity[order]

    @staticmethod
    def prepare_spectrum_payload(mz: np.ndarray, intensity: np.ndarray) -> Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]]:
        mz, intensity = SimilarityCalculator._prepare_spectrum(mz, intensity)
        if mz.size == 0 or intensity.size == 0:
            return None
        int_sqrt = np.sqrt(intensity)
        norm = np.linalg.norm(int_sqrt)
        if norm <= 0:
            return None
        int_cos = int_sqrt / norm
        return mz, intensity, int_cos

    @staticmethod
    def prepare_neutral_loss_payload(precursor_mz: Optional[float],
                                     mz: np.ndarray,
                                     intensity: np.ndarray) -> Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]]:
        try:
            precursor = float(precursor_mz) if precursor_mz is not None else None
        except Exception:
            precursor = None
        if precursor is None or not np.isfinite(precursor) or precursor <= 0:
            return None
        mz_arr, intensity_arr = SimilarityCalculator._prepare_spectrum(mz, intensity)
        if mz_arr.size == 0 or intensity_arr.size == 0:
            return None
        losses = precursor - mz_arr
        valid = np.isfinite(losses) & (losses > 0.0) & (losses < precursor)
        if not np.any(valid):
            return None
        return SimilarityCalculator.prepare_spectrum_payload(losses[valid], intensity_arr[valid])

    @staticmethod
    def _greedy_peak_matches(mz1: np.ndarray,
                             int1_cos: np.ndarray,
                             int1_raw: np.ndarray,
                             mz2: np.ndarray,
                             int2_cos: np.ndarray,
                             int2_raw: np.ndarray,
                             tol: float) -> Tuple[float, int, float]:
        if mz1.size == 0 or mz2.size == 0:
            return 0.0, 0, 0.0

        diff = np.abs(mz1[:, np.newaxis] - mz2[np.newaxis, :])
        match_mask = diff <= float(tol)
        if not np.any(match_mask):
            return 0.0, 0, 0.0

        rows, cols = np.where(match_mask)
        weights = int1_cos[rows] * int2_cos[cols]
        if weights.size == 0:
            return 0.0, 0, 0.0

        order = np.argsort(weights)[::-1]
        used_rows = np.zeros(mz1.shape[0], dtype=bool)
        used_cols = np.zeros(mz2.shape[0], dtype=bool)
        score = 0.0
        matched_rows = []
        matched_cols = []
        for idx in order:
            r = rows[idx]
            c = cols[idx]
            if used_rows[r] or used_cols[c]:
                continue
            used_rows[r] = True
            used_cols[c] = True
            score += float(weights[idx])
            matched_rows.append(r)
            matched_cols.append(c)

        if not matched_rows:
            return 0.0, 0, 0.0

        explained_obs = float(np.sum(int1_raw[np.array(matched_rows, dtype=int)]) / (np.sum(int1_raw) + 1e-12))
        explained_ref = float(np.sum(int2_raw[np.array(matched_cols, dtype=int)]) / (np.sum(int2_raw) + 1e-12))
        eif = 0.5 * (explained_obs + explained_ref)
        return float(np.clip(score, 0.0, 1.0)), len(matched_rows), float(np.clip(eif, 0.0, 1.0))

    @staticmethod
    def normalize_ms2_score_mode(mode: Any) -> str:
        text = str(mode or 'msdial-like').strip().lower().replace('-', '_')
        if text in {
            'msdial_like',
            'msdial',
            'ms_dial',
            'msdial_ms2_only',
            'ms_dial_ms2_only',
            'msdial_like_ms2',
        }:
            return 'msdial-like'
        if text in {
            'weighted_dot_product',
            'weighted_dot',
            'weighted_dot_product_ms2',
            'wdp',
            'wdp_ms2',
        }:
            return 'weighted_dot_product'
        if text in {
            'asfam_ms2_no_rt',
            'asfam_no_rt',
            'asfam',
            'wdp_sdp_rdp',
            'wdp_sdp_rdp_no_rt',
            'three_scores',
            'three_score',
            'metra',
            'metra_no_rt',
            'library_annotation_matcher',
            'library_annotation_matcher_no_rt',
            'composite_no_rt',
        }:
            return 'asfam_ms2_no_rt'
        return 'current'

    @staticmethod
    def _weighted_preprocess_peaks(spec: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]],
                                   min_relative_intensity: float = 0.0,
                                   top_n_peaks: Optional[int] = None) -> Tuple[np.ndarray, np.ndarray]:
        if spec is None:
            return np.array([], dtype=float), np.array([], dtype=float)
        mz, intensity, _ = spec
        mz = np.asarray(mz, dtype=float).reshape(-1)
        intensity = np.asarray(intensity, dtype=float).reshape(-1)
        if mz.size == 0 or intensity.size == 0:
            return np.array([], dtype=float), np.array([], dtype=float)
        valid = np.isfinite(mz) & np.isfinite(intensity) & (mz > 0) & (intensity > 0)
        if not np.any(valid):
            return np.array([], dtype=float), np.array([], dtype=float)
        mz = mz[valid]
        intensity = intensity[valid]
        if min_relative_intensity and min_relative_intensity > 0:
            max_intensity = float(np.max(intensity)) if intensity.size else 0.0
            if max_intensity <= 0:
                return np.array([], dtype=float), np.array([], dtype=float)
            keep = intensity >= max_intensity * float(min_relative_intensity)
            mz = mz[keep]
            intensity = intensity[keep]
        if mz.size == 0:
            return np.array([], dtype=float), np.array([], dtype=float)
        if top_n_peaks is not None and int(top_n_peaks) > 0 and mz.size > int(top_n_peaks):
            keep_idx = np.argsort(-intensity, kind='stable')[:int(top_n_peaks)]
            mz = mz[keep_idx]
            intensity = intensity[keep_idx]
        order = np.argsort(mz, kind='stable')
        return mz[order], intensity[order]

    @staticmethod
    def _weighted_values(mz: np.ndarray,
                         intensity: np.ndarray,
                         mz_power: float,
                         intensity_power: float) -> np.ndarray:
        mz = np.asarray(mz, dtype=float)
        intensity = np.asarray(intensity, dtype=float)
        weights = np.zeros_like(mz, dtype=float)
        valid = np.isfinite(mz) & np.isfinite(intensity) & (mz > 0) & (intensity > 0)
        if np.any(valid):
            weights[valid] = np.power(mz[valid], float(mz_power)) * np.power(
                intensity[valid], float(intensity_power)
            )
        return weights

    @staticmethod
    def _weighted_peak_pair_indices(mz1: np.ndarray,
                                    weight1: np.ndarray,
                                    mz2: np.ndarray,
                                    weight2: np.ndarray,
                                    tol_da: float,
                                    tol_ppm: float = 0.0) -> Tuple[np.ndarray, np.ndarray]:
        if mz1.size == 0 or mz2.size == 0:
            return np.array([], dtype=int), np.array([], dtype=int)
        diff = np.abs(mz1[:, np.newaxis] - mz2[np.newaxis, :])
        tol = max(float(tol_da or 0.0), 0.0)
        if tol_ppm is not None and float(tol_ppm) > 0:
            ref_mz = (mz1[:, np.newaxis] + mz2[np.newaxis, :]) / 2.0
            mask = diff <= np.maximum(tol, ref_mz * float(tol_ppm) * 1e-6)
        else:
            mask = diff <= tol
        rows, cols = np.where(mask)
        if rows.size == 0:
            return np.array([], dtype=int), np.array([], dtype=int)
        products = weight1[rows] * weight2[cols]
        deltas = diff[rows, cols]
        order = np.lexsort((deltas, -products))
        used_rows = np.zeros(mz1.shape[0], dtype=bool)
        used_cols = np.zeros(mz2.shape[0], dtype=bool)
        matched_rows: List[int] = []
        matched_cols: List[int] = []
        for idx in order:
            r = int(rows[idx])
            c = int(cols[idx])
            if used_rows[r] or used_cols[c]:
                continue
            used_rows[r] = True
            used_cols[c] = True
            matched_rows.append(r)
            matched_cols.append(c)
        return np.asarray(matched_rows, dtype=int), np.asarray(matched_cols, dtype=int)

    @staticmethod
    def calculate_ms2_weighted_dot_product_details_prepared(
            spec1: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]],
            spec2: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]],
            tol: float = 0.03,
            mz_power: float = 1.0,
            intensity_power: float = 0.5,
            penalty_n: int = 5,
            min_relative_intensity: float = 0.0,
            top_n_peaks: Optional[int] = None,
            tolerance_ppm: float = 0.0) -> Dict[str, Any]:
        mz1, int1 = SimilarityCalculator._weighted_preprocess_peaks(
            spec1, min_relative_intensity=min_relative_intensity, top_n_peaks=top_n_peaks
        )
        mz2, int2 = SimilarityCalculator._weighted_preprocess_peaks(
            spec2, min_relative_intensity=min_relative_intensity, top_n_peaks=top_n_peaks
        )

        def empty() -> Dict[str, Any]:
            return {
                'score': 0.0,
                'n_match': 0,
                'eif': 0.0,
                'base_score': 0.0,
                'wdp': 0.0,
                'sdp': None,
                'rdp': None,
                'matched_pct': 0.0,
                'match_mode': 'none',
                'weighted_raw_score': 0.0,
                'weighted_penalized_score': 0.0,
                'matched_peak_count': 0,
                'query_peak_count': int(mz1.size),
                'library_peak_count': int(mz2.size),
                'matched_query_intensity_ratio': 0.0,
                'matched_library_intensity_ratio': 0.0,
                'mz_power': float(mz_power),
                'intensity_power': float(intensity_power),
                'weighted_penalty_n': int(penalty_n or 0),
            }

        if mz1.size == 0 or mz2.size == 0:
            return empty()
        weight1 = SimilarityCalculator._weighted_values(mz1, int1, mz_power, intensity_power)
        weight2 = SimilarityCalculator._weighted_values(mz2, int2, mz_power, intensity_power)
        norm1 = float(np.sum(weight1 * weight1))
        norm2 = float(np.sum(weight2 * weight2))
        if norm1 <= 0 or norm2 <= 0:
            return empty()
        matched_rows, matched_cols = SimilarityCalculator._weighted_peak_pair_indices(
            mz1, weight1, mz2, weight2, tol_da=tol, tol_ppm=tolerance_ppm
        )
        n_match = int(matched_rows.size)
        numerator = 0.0
        matched_query_intensity = 0.0
        matched_library_intensity = 0.0
        if n_match > 0:
            numerator = float(np.sum(weight1[matched_rows] * weight2[matched_cols]))
            matched_query_intensity = float(np.sum(int1[matched_rows]))
            matched_library_intensity = float(np.sum(int2[matched_cols]))
        raw_score = float(np.clip(numerator / (np.sqrt(norm1 * norm2) + 1e-12), 0.0, 1.0))
        if penalty_n is not None and int(penalty_n) > 0:
            peak_penalty = min(1.0, n_match / float(int(penalty_n)))
        else:
            peak_penalty = 1.0
        penalized_score = float(np.clip(raw_score * peak_penalty, 0.0, 1.0))
        total_query_intensity = float(np.sum(int1))
        total_library_intensity = float(np.sum(int2))
        matched_query_ratio = float(matched_query_intensity / total_query_intensity) if total_query_intensity > 0 else 0.0
        matched_library_ratio = float(matched_library_intensity / total_library_intensity) if total_library_intensity > 0 else 0.0
        eif = float(np.clip(0.5 * (matched_query_ratio + matched_library_ratio), 0.0, 1.0))
        matched_pct = float(np.clip(n_match / float(max(int(mz2.size), 1)), 0.0, 1.0))
        return {
            'score': penalized_score,
            'n_match': n_match,
            'eif': eif,
            'base_score': raw_score,
            'wdp': raw_score,
            'sdp': None,
            'rdp': None,
            'matched_pct': matched_pct,
            'match_mode': 'direct' if n_match > 0 else 'none',
            'weighted_raw_score': raw_score,
            'weighted_penalized_score': penalized_score,
            'matched_peak_count': n_match,
            'query_peak_count': int(mz1.size),
            'library_peak_count': int(mz2.size),
            'matched_query_intensity_ratio': float(np.clip(matched_query_ratio, 0.0, 1.0)),
            'matched_library_intensity_ratio': float(np.clip(matched_library_ratio, 0.0, 1.0)),
            'mz_power': float(mz_power),
            'intensity_power': float(intensity_power),
            'weighted_penalty_n': int(penalty_n or 0),
        }

    @staticmethod
    def _peak_count_penalty(n_peaks: int) -> float:
        if n_peaks <= 1:
            return 0.75
        if n_peaks == 2:
            return 0.88
        if n_peaks == 3:
            return 0.94
        if n_peaks <= 5:
            return 0.97
        return 1.0

    @staticmethod
    def _greedy_peak_pair_indices(mz1: np.ndarray,
                                  int1: np.ndarray,
                                  mz2: np.ndarray,
                                  int2: np.ndarray,
                                  tol: float,
                                  shift: float = 0.0) -> Tuple[np.ndarray, np.ndarray]:
        if mz1.size == 0 or mz2.size == 0:
            return np.array([], dtype=int), np.array([], dtype=int)

        diff = np.abs(mz1[:, np.newaxis] - mz2[np.newaxis, :] - float(shift))
        rows, cols = np.where(diff <= float(tol))
        if rows.size == 0:
            return np.array([], dtype=int), np.array([], dtype=int)

        products = int1[rows] * int2[cols]
        order = np.argsort(-products, kind='stable')
        used_rows = np.zeros(mz1.shape[0], dtype=bool)
        used_cols = np.zeros(mz2.shape[0], dtype=bool)
        matched_rows: List[int] = []
        matched_cols: List[int] = []
        for idx in order:
            r = int(rows[idx])
            c = int(cols[idx])
            if used_rows[r] or used_cols[c]:
                continue
            used_rows[r] = True
            used_cols[c] = True
            matched_rows.append(r)
            matched_cols.append(c)

        return np.asarray(matched_rows, dtype=int), np.asarray(matched_cols, dtype=int)

    @staticmethod
    def _compute_wdp_sdp_rdp(mz1: np.ndarray,
                             int1: np.ndarray,
                             mz2: np.ndarray,
                             int2: np.ndarray,
                             matched_rows: np.ndarray,
                             matched_cols: np.ndarray) -> Tuple[float, float, float]:
        max1 = float(np.max(int1)) if int1.size else 0.0
        max2 = float(np.max(int2)) if int2.size else 0.0
        if max1 <= 1e-12 or max2 <= 1e-12:
            return 0.0, 0.0, 0.0

        penalty = SimilarityCalculator._peak_count_penalty(int(mz2.size))
        matched_q_keys: Set[float] = set()
        matched_r_keys: Set[float] = set()

        cov_w = 0.0
        cov_s = 0.0
        sq_w = 0.0
        sr_w = 0.0
        sq_r = 0.0
        sr_r = 0.0

        for r, c in zip(matched_rows, matched_cols):
            mz_q = float(mz1[int(r)])
            mz_r = float(mz2[int(c)])
            nq = float(int1[int(r)]) / max1
            nr = float(int2[int(c)]) / max2
            mz_avg = (mz_q + mz_r) / 2.0
            sqrt_nqnr = float(np.sqrt(max(nq * nr, 0.0)))

            cov_w += sqrt_nqnr * mz_avg
            cov_s += sqrt_nqnr
            sq_w += nq * mz_avg
            sr_w += nr * mz_avg
            sq_r += nq * mz_avg
            sr_r += nr * mz_avg
            matched_q_keys.add(round(mz_q, 4))
            matched_r_keys.add(round(mz_r, 4))

        sq_w_unmatched = 0.0
        sr_w_unmatched = 0.0
        sr_r_unmatched = 0.0
        sq_s = 0.0
        sr_s = 0.0

        for mz, intensity in zip(mz1, int1):
            ni = float(intensity) / max1
            sq_s += ni
            if round(float(mz), 4) not in matched_q_keys:
                sq_w_unmatched += ni * float(mz)

        for mz, intensity in zip(mz2, int2):
            ni = float(intensity) / max2
            sr_s += ni
            if round(float(mz), 4) not in matched_r_keys:
                sr_w_unmatched += ni * float(mz)
                sr_r_unmatched += ni * float(mz)

        total_sq_w = sq_w + sq_w_unmatched
        total_sr_w = sr_w + sr_w_unmatched
        wdp = 0.0
        if total_sq_w > 1e-12 and total_sr_w > 1e-12:
            wdp = min((cov_w ** 2) / (total_sq_w * total_sr_w) * penalty, 1.0)

        sdp = 0.0
        if sq_s > 1e-12 and sr_s > 1e-12:
            sdp = min((cov_s ** 2) / (sq_s * sr_s) * penalty, 1.0)

        total_sr_rdp = sr_r + sr_r_unmatched
        rdp = 0.0
        if sq_r > 1e-12 and total_sr_rdp > 1e-12:
            rdp = min((cov_w ** 2) / (sq_r * total_sr_rdp) * penalty, 1.0)

        return float(np.clip(wdp, 0.0, 1.0)), float(np.clip(sdp, 0.0, 1.0)), float(np.clip(rdp, 0.0, 1.0))

    @staticmethod
    def _msdial_peak_count_penalty(n_sig_ref_peaks: int) -> float:
        if n_sig_ref_peaks == 1:
            return 0.75
        if n_sig_ref_peaks == 2:
            return 0.88
        if n_sig_ref_peaks == 3:
            return 0.94
        if n_sig_ref_peaks == 4:
            return 0.97
        return 1.0

    @staticmethod
    def _compute_msdial_component_scores(mz1: np.ndarray,
                                         int1: np.ndarray,
                                         mz2: np.ndarray,
                                         int2: np.ndarray,
                                         matched_rows: np.ndarray,
                                         matched_cols: np.ndarray) -> Tuple[float, float, float, float, int]:
        max1 = float(np.max(int1)) if int1.size else 0.0
        max2 = float(np.max(int2)) if int2.size else 0.0
        if max1 <= 1e-12 or max2 <= 1e-12:
            return 0.0, 0.0, 0.0, 0.0, 0

        rel = 0.01
        n_sig_ref_for_penalty = int(np.sum(int2 > 0.1 * max2))
        penalty = SimilarityCalculator._msdial_peak_count_penalty(n_sig_ref_for_penalty)
        row_to_col = {int(row): int(col) for row, col in zip(matched_rows, matched_cols)}
        col_to_row = {int(col): int(row) for row, col in zip(matched_rows, matched_cols)}

        cov_w = 0.0
        scalar_q_w = 0.0
        scalar_r_w = 0.0
        for i, (mz_q, int_q) in enumerate(zip(mz1, int1)):
            nq = float(int_q) / max1
            if nq < rel:
                continue
            j = row_to_col.get(i)
            if j is None:
                scalar_q_w += nq * float(mz_q)
            else:
                mz_r = float(mz2[j])
                nr = float(int2[j]) / max2
                mz_avg = (float(mz_q) + mz_r) * 0.5
                cov_w += float(np.sqrt(max(nq * nr, 0.0))) * mz_avg
                scalar_q_w += nq * mz_avg
                scalar_r_w += nr * mz_avg
        wdp_sq = (
            (cov_w * cov_w) / (scalar_q_w * scalar_r_w) * penalty
            if scalar_q_w > 1e-12 and scalar_r_w > 1e-12
            else 0.0
        )

        cov_r = 0.0
        scalar_q_r = 0.0
        scalar_r_r = 0.0
        for j, (mz_r, int_r) in enumerate(zip(mz2, int2)):
            nr = float(int_r) / max2
            if nr < rel:
                continue
            i = col_to_row.get(j)
            if i is None:
                scalar_r_r += nr * float(mz_r)
            else:
                mz_q = float(mz1[i])
                nq = float(int1[i]) / max1
                mz_avg = (mz_q + float(mz_r)) * 0.5
                cov_r += float(np.sqrt(max(nq * nr, 0.0))) * mz_avg
                scalar_q_r += nq * mz_avg
                scalar_r_r += nr * mz_avg
        rdp_sq = (
            (cov_r * cov_r) / (scalar_q_r * scalar_r_r) * penalty
            if scalar_q_r > 1e-12 and scalar_r_r > 1e-12
            else 0.0
        )

        cov_s = 0.0
        for row, col in zip(matched_rows, matched_cols):
            nq = float(int1[int(row)]) / max1
            nr = float(int2[int(col)]) / max2
            cov_s += float(np.sqrt(max(nq * nr, 0.0)))
        scalar_q_s = float(np.sum(int1 / max1))
        scalar_r_s = float(np.sum(int2 / max2))
        sdp_sq = (
            (cov_s * cov_s) / (scalar_q_s * scalar_r_s)
            if scalar_q_s > 1e-12 and scalar_r_s > 1e-12
            else 0.0
        )

        n_ref_sig = int(np.sum(int2 >= rel * max2))
        n_match_sig = int(np.sum(int2[matched_cols] >= rel * max2)) if matched_cols.size else 0
        matched_pct = n_match_sig / float(n_ref_sig) if n_ref_sig > 0 else 0.0
        return (
            float(np.sqrt(np.clip(wdp_sq, 0.0, 1.0))),
            float(np.sqrt(np.clip(sdp_sq, 0.0, 1.0))),
            float(np.sqrt(np.clip(rdp_sq, 0.0, 1.0))),
            float(np.clip(matched_pct, 0.0, 1.0)),
            int(n_match_sig),
        )

    @staticmethod
    def calculate_ms2_msdial_like_details_prepared(
            spec1: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]],
            spec2: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]],
            tol: float = 0.03,
            precursor_query_mz: Optional[float] = None,
            precursor_ref_mz: Optional[float] = None) -> Dict[str, Any]:
        empty = {
            'score': 0.0,
            'n_match': 0,
            'eif': 0.0,
            'base_score': 0.0,
            'wdp': 0.0,
            'sdp': 0.0,
            'rdp': 0.0,
            'matched_pct': 0.0,
            'match_mode': 'none',
        }
        if spec1 is None or spec2 is None:
            return dict(empty)
        mz1, int1, _ = spec1
        mz2, int2, _ = spec2
        if mz1.size == 0 or mz2.size == 0:
            return dict(empty)

        direct_rows, direct_cols = SimilarityCalculator._greedy_peak_pair_indices(
            mz1, int1, mz2, int2, tol, shift=0.0
        )
        matched_rows = direct_rows
        matched_cols = direct_cols
        match_mode = 'direct'

        try:
            pq = float(precursor_query_mz) if precursor_query_mz is not None else None
            pr = float(precursor_ref_mz) if precursor_ref_mz is not None else None
        except Exception:
            pq = None
            pr = None
        if pq is not None and pr is not None and np.isfinite(pq) and np.isfinite(pr) and pq > 0 and pr > 0:
            shifted_rows, shifted_cols = SimilarityCalculator._greedy_peak_pair_indices(
                mz1, int1, mz2, int2, tol, shift=(pr - pq)
            )
            if shifted_rows.size > direct_rows.size:
                matched_rows = shifted_rows
                matched_cols = shifted_cols
                match_mode = 'shifted'

        wdp, sdp, rdp, matched_pct, n_match = SimilarityCalculator._compute_msdial_component_scores(
            mz1, int1, mz2, int2, matched_rows, matched_cols
        )
        score = float(np.clip((wdp * 3.0 + sdp * 3.0 + rdp * 2.0 + matched_pct) / 9.0, 0.0, 1.0))
        eif = 0.0
        if matched_rows.size > 0:
            explained_obs = float(np.sum(int1[matched_rows]) / (np.sum(int1) + 1e-12))
            explained_ref = float(np.sum(int2[matched_cols]) / (np.sum(int2) + 1e-12))
            eif = float(np.clip(0.5 * (explained_obs + explained_ref), 0.0, 1.0))
        return {
            'score': score,
            'n_match': int(n_match),
            'eif': eif,
            'base_score': score,
            'wdp': wdp,
            'sdp': sdp,
            'rdp': rdp,
            'matched_pct': matched_pct,
            'match_mode': match_mode if int(n_match) > 0 else 'none',
        }

    @staticmethod
    def calculate_ms2_asfam_no_rt_details_prepared(
            spec1: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]],
            spec2: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]],
            tol: float = 0.01,
            precursor_query_mz: Optional[float] = None,
            precursor_ref_mz: Optional[float] = None) -> Dict[str, Any]:
        if spec1 is None or spec2 is None:
            return {
                'score': 0.0,
                'n_match': 0,
                'eif': 0.0,
                'base_score': 0.0,
                'wdp': 0.0,
                'sdp': 0.0,
                'rdp': 0.0,
                'matched_pct': 0.0,
                'match_mode': 'none',
            }
        mz1, int1, _ = spec1
        mz2, int2, _ = spec2
        if mz1.size == 0 or mz2.size == 0:
            return {
                'score': 0.0,
                'n_match': 0,
                'eif': 0.0,
                'base_score': 0.0,
                'wdp': 0.0,
                'sdp': 0.0,
                'rdp': 0.0,
                'matched_pct': 0.0,
                'match_mode': 'none',
            }

        direct_rows, direct_cols = SimilarityCalculator._greedy_peak_pair_indices(
            mz1, int1, mz2, int2, tol, shift=0.0
        )
        matched_rows = direct_rows
        matched_cols = direct_cols
        match_mode = 'direct'

        try:
            pq = float(precursor_query_mz) if precursor_query_mz is not None else None
            pr = float(precursor_ref_mz) if precursor_ref_mz is not None else None
        except Exception:
            pq = None
            pr = None
        if pq is not None and pr is not None and np.isfinite(pq) and np.isfinite(pr) and pq > 0 and pr > 0:
            shifted_rows, shifted_cols = SimilarityCalculator._greedy_peak_pair_indices(
                mz1, int1, mz2, int2, tol, shift=(pr - pq)
            )
            if shifted_rows.size > direct_rows.size:
                matched_rows = shifted_rows
                matched_cols = shifted_cols
                match_mode = 'shifted'

        n_match = int(matched_rows.size)
        if n_match <= 0:
            return {
                'score': 0.0,
                'n_match': 0,
                'eif': 0.0,
                'base_score': 0.0,
                'wdp': 0.0,
                'sdp': 0.0,
                'rdp': 0.0,
                'matched_pct': 0.0,
                'match_mode': match_mode,
            }

        wdp, sdp, rdp = SimilarityCalculator._compute_wdp_sdp_rdp(
            mz1, int1, mz2, int2, matched_rows, matched_cols
        )
        max_ref = float(np.max(int2)) if int2.size else 0.0
        n_ref_sig = int(np.sum(int2 >= max_ref * 0.01)) if max_ref > 0 else 1
        matched_pct = float(np.clip(n_match / float(max(n_ref_sig, 1)), 0.0, 1.0))
        score = float(np.clip((wdp * 3.0 + sdp * 3.0 + rdp * 2.0 + matched_pct) / 9.0, 0.0, 1.0))
        explained_obs = float(np.sum(int1[matched_rows]) / (np.sum(int1) + 1e-12))
        explained_ref = float(np.sum(int2[matched_cols]) / (np.sum(int2) + 1e-12))
        eif = float(np.clip(0.5 * (explained_obs + explained_ref), 0.0, 1.0))
        return {
            'score': score,
            'n_match': n_match,
            'eif': eif,
            'base_score': score,
            'wdp': wdp,
            'sdp': sdp,
            'rdp': rdp,
            'matched_pct': matched_pct,
            'match_mode': match_mode,
        }

    @staticmethod
    def calculate_ms2_similarity_details(mz1: np.ndarray,
                                         int1: np.ndarray,
                                         mz2: np.ndarray,
                                         int2: np.ndarray,
                                         tol: float = 0.01,
                                         baseline: float = 0.70,
                                         matched_peak_target: int = 6) -> Tuple[float, int, float, float]:
        mz1, int1 = SimilarityCalculator._prepare_spectrum(mz1, int1)
        mz2, int2 = SimilarityCalculator._prepare_spectrum(mz2, int2)
        if mz1.size == 0 or mz2.size == 0:
            return 0.0, 0, 0.0, 0.0

        int1_sqrt = np.sqrt(int1)
        int2_sqrt = np.sqrt(int2)
        norm1 = np.linalg.norm(int1_sqrt)
        norm2 = np.linalg.norm(int2_sqrt)
        if norm1 <= 0 or norm2 <= 0:
            return 0.0, 0, 0.0, 0.0

        int1_cos = int1_sqrt / norm1
        int2_cos = int2_sqrt / norm2
        base_score, n_match, eif = SimilarityCalculator._greedy_peak_matches(
            mz1, int1_cos, int1, mz2, int2_cos, int2, tol
        )
        if n_match <= 0:
            return 0.0, 0, 0.0, 0.0

        baseline = float(np.clip(baseline, 0.0, 0.99))
        core = max(0.0, (base_score - baseline) / (1.0 - baseline + 1e-12))
        target = max(int(matched_peak_target), 1)
        peak_factor = np.sqrt(min(n_match, target) / float(target))
        composite = float(np.clip(core * peak_factor * np.sqrt(max(eif, 0.0)), 0.0, 1.0))
        return composite, int(n_match), float(eif), float(base_score)

    @staticmethod
    def calculate_ms2_similarity_details_prepared(spec1: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]],
                                                  spec2: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]],
                                                  tol: float = 0.01,
                                                  baseline: float = 0.70,
                                                  matched_peak_target: int = 6) -> Tuple[float, int, float, float]:
        if spec1 is None or spec2 is None:
            return 0.0, 0, 0.0, 0.0
        mz1, int1, int1_cos = spec1
        mz2, int2, int2_cos = spec2
        if mz1.size == 0 or mz2.size == 0:
            return 0.0, 0, 0.0, 0.0
        base_score, n_match, eif = SimilarityCalculator._greedy_peak_matches(
            mz1, int1_cos, int1, mz2, int2_cos, int2, tol
        )
        if n_match <= 0:
            return 0.0, 0, 0.0, 0.0
        baseline = float(np.clip(baseline, 0.0, 0.99))
        core = max(0.0, (base_score - baseline) / (1.0 - baseline + 1e-12))
        target = max(int(matched_peak_target), 1)
        peak_factor = np.sqrt(min(n_match, target) / float(target))
        composite = float(np.clip(core * peak_factor * np.sqrt(max(eif, 0.0)), 0.0, 1.0))
        return composite, int(n_match), float(eif), float(base_score)

    @staticmethod
    def calculate_ms2_similarity(mz1: np.ndarray,
                                 int1: np.ndarray,
                                 mz2: np.ndarray,
                                 int2: np.ndarray,
                                 tol: float = 0.01,
                                 baseline: float = 0.70,
                                 matched_peak_target: int = 6) -> float:
        score, _, _, _ = SimilarityCalculator.calculate_ms2_similarity_details(
            mz1, int1, mz2, int2, tol=tol, baseline=baseline, matched_peak_target=matched_peak_target
        )
        return score

    @staticmethod
    def calculate_mz_similarity(mz1: float, mz2: float, sigma_ppm: float) -> float:
        if mz1 <= 0 or mz2 <= 0 or sigma_ppm <= 0:
            return 0.0
        ppm = abs(mz1 - mz2) / mz2 * 1e6
        return float(np.exp(-0.5 * (ppm / sigma_ppm) ** 2))

    @staticmethod
    def calculate_mz_linear_similarity(mz1: float, mz2: float, ppm_ceiling: float) -> float:
        if mz1 <= 0 or mz2 <= 0 or ppm_ceiling <= 0:
            return 0.0
        ppm = abs(mz1 - mz2) / mz2 * 1e6
        return float(np.clip(1.0 - (ppm / float(ppm_ceiling)), 0.0, 1.0))

    @staticmethod
    def calculate_rt_similarity(rt1: float, rt2: float, sigma_rt: float) -> Optional[float]:
        if rt1 <= 0 or rt2 <= 0 or sigma_rt <= 0:
            return None
        z = abs(rt1 - rt2) / sigma_rt
        return float(np.exp(-0.5 * z * z))

    @staticmethod
    def calculate_rt_linear_similarity(rt1: float, rt2: float, tolerance: float) -> Optional[float]:
        if rt1 <= 0 or rt2 <= 0 or tolerance <= 0:
            return None
        return float(np.clip(1.0 - (abs(rt1 - rt2) / float(tolerance)), 0.0, 1.0))


# ==================== 候选筛选与评分模块 ====================
class MetaboliteIdentifier:
    _ms2_result_cache: "OrderedDict[Tuple[Any, ...], Dict[str, Any]]" = OrderedDict()
    _ms2_result_cache_lock = threading.RLock()
    _ms2_result_cache_stats: Dict[str, int] = defaultdict(int)
    _ms2_config_fingerprint_cache: Dict[int, Tuple[Tuple[Any, ...], Tuple[Any, ...]]] = {}
    _RERANKER_CACHE_PATH: str = ""
    _RERANKER_CACHE_ARTIFACT: Optional[Dict[str, Any]] = None

    @classmethod
    def reset_ms2_result_cache(cls) -> None:
        with cls._ms2_result_cache_lock:
            cls._ms2_result_cache.clear()
            cls._ms2_result_cache_stats = defaultdict(int)
            cls._ms2_config_fingerprint_cache.clear()

    @staticmethod
    def _ms2_result_cache_enabled(config: Config) -> bool:
        return bool(getattr(config, 'MS2_RESULT_CACHE_ENABLED', True))

    @staticmethod
    def _ms2_result_cache_max_entries(config: Config) -> int:
        try:
            return max(0, int(getattr(config, 'MS2_RESULT_CACHE_MAX_ENTRIES', 0) or 0))
        except Exception:
            return 0

    @staticmethod
    def _round_cache_float(value: Any, ndigits: int = 8) -> Any:
        try:
            val = float(value)
        except Exception:
            return None
        if not np.isfinite(val):
            return None
        return round(val, ndigits)

    @staticmethod
    def _prepared_spectrum_hash(spec: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]]) -> str:
        if spec is None:
            return 'none'
        hasher = hashlib.blake2b(digest_size=16)
        for arr in spec:
            if arr is None:
                hasher.update(b'none')
                continue
            np_arr = np.asarray(arr, dtype=np.float32).reshape(-1)
            hasher.update(str(np_arr.shape).encode('ascii', errors='ignore'))
            hasher.update(np_arr.tobytes())
        return hasher.hexdigest()

    @classmethod
    def _ms2_library_fingerprint(cls, config: Config) -> Tuple[Any, ...]:
        parts: List[Any] = []
        for attr in ('MSP_PATH', 'FLASH_METADATA_HDF5_PATH', 'FLASH_GROUP_INDEX_PATH', 'FLASH_INDEX_PATH'):
            raw = str(getattr(config, attr, '') or '').strip()
            if not raw:
                parts.append((attr, ''))
                continue
            try:
                path = Path(raw)
                if path.exists():
                    stat = path.stat()
                    parts.append((attr, str(path.resolve()), int(stat.st_size), int(stat.st_mtime_ns)))
                else:
                    parts.append((attr, raw, 'missing'))
            except Exception:
                parts.append((attr, raw, 'unstatable'))
        return tuple(parts)

    @classmethod
    def _ms2_config_fingerprint(cls, config: Config) -> Tuple[Any, ...]:
        config_values = (
            SimilarityCalculator.normalize_ms2_score_mode(getattr(config, 'MS2_SCORE_MODE', 'msdial-like')),
            cls._round_cache_float(getattr(config, 'MS2_MZ_TOL', 0.0)),
            cls._round_cache_float(getattr(config, 'MS2_BASELINE_SCORE', 0.0)),
            int(getattr(config, 'MS2_MATCHED_PEAK_TARGET', 0) or 0),
            int(getattr(config, 'MS2_ENTRY_MIN_MATCHED_PEAKS', 0) or 0),
            cls._round_cache_float(getattr(config, 'MS2_ENTRY_MIN_EIF', 0.0)),
            cls._round_cache_float(getattr(config, 'MS2_WDP_MZ_POWER', 1.0)),
            cls._round_cache_float(getattr(config, 'MS2_WDP_INTENSITY_POWER', 0.5)),
            int(getattr(config, 'MS2_WDP_MATCHED_PEAK_PENALTY_N', 5) or 0),
            cls._round_cache_float(getattr(config, 'MS2_WDP_MIN_RELATIVE_INTENSITY', 0.0)),
            int(getattr(config, 'MS2_WDP_TOP_N_PEAKS', 0) or 0),
            cls._round_cache_float(getattr(config, 'MS2_WDP_TOLERANCE_PPM', 0.0)),
            cls._round_cache_float(getattr(config, 'PRED_LIB_CE_TARGET', 30.0)),
            cls._round_cache_float(getattr(config, 'MULTI_CE_CE_PRIOR_SIGMA', 20.0)),
            str(getattr(config, 'MULTI_CE_AGGREGATION_MODE', 'noisy_or') or 'noisy_or'),
            cls._round_cache_float(getattr(config, 'MULTI_CE_COVERAGE_WEIGHT', 0.0)),
            cls._round_cache_float(getattr(config, 'MULTI_CE_MIN_ACTIVE_FRACTION', 0.0)),
            int(getattr(config, 'MULTI_CE_MIN_ACTIVE_COUNT', 1) or 1),
            cls._round_cache_float(getattr(config, 'MULTI_CE_MIN_ENTRY_SCORE', 0.0)),
            int(getattr(config, 'MULTI_CE_KEEP_TOPN_PER_CANDIDATE', 0) or 0),
            str(getattr(config, 'MULTI_CE_RT_AGGREGATION', 'score_weighted_mean') or 'score_weighted_mean'),
            bool(getattr(config, 'PRECURSOR_ONLY_FALLBACK_ENABLED', False)),
            bool(getattr(config, 'NEUTRAL_LOSS_RESCUE_ENABLED', False)),
            str(getattr(config, 'MSP_PATH', '') or '').strip(),
            str(getattr(config, 'FLASH_METADATA_HDF5_PATH', '') or '').strip(),
            str(getattr(config, 'FLASH_GROUP_INDEX_PATH', '') or '').strip(),
            str(getattr(config, 'FLASH_INDEX_PATH', '') or '').strip(),
        )
        cache_key = id(config)
        with cls._ms2_result_cache_lock:
            cached = cls._ms2_config_fingerprint_cache.get(cache_key)
        if cached is not None and cached[0] == config_values:
            return cached[1]
        fingerprint = config_values + (cls._ms2_library_fingerprint(config),)
        with cls._ms2_result_cache_lock:
            cls._ms2_config_fingerprint_cache[cache_key] = (config_values, fingerprint)
        return fingerprint

    @classmethod
    def _multi_ce_entries_fingerprint(cls, entries: List[Dict[str, Any]]) -> Tuple[Any, ...]:
        parts: List[Any] = []
        for entry in entries or []:
            parts.append((
                DataLoader._normalize_adduct_text(entry.get('adduct', '')),
                cls._round_cache_float(entry.get('ce', None)),
                cls._round_cache_float(entry.get('rt', None)),
                cls._round_cache_float(entry.get('precursor_mz', None)),
                int(entry.get('n_peaks', 0) or 0),
                str(entry.get('source', '') or ''),
                cls._prepared_spectrum_hash(entry.get('prepared_spec')),
                cls._prepared_spectrum_hash(entry.get('prepared_neutral_loss_spec')),
            ))
        return tuple(parts)

    @classmethod
    def _ms2_cache_get(cls, key: Tuple[Any, ...], cache_kind: str, config: Config) -> Optional[Dict[str, Any]]:
        if not cls._ms2_result_cache_enabled(config):
            return None
        with cls._ms2_result_cache_lock:
            cls._ms2_result_cache_stats['lookup'] += 1
            cls._ms2_result_cache_stats[f'{cache_kind}_lookup'] += 1
            cached = cls._ms2_result_cache.get(key)
            if cached is None:
                cls._ms2_result_cache_stats['miss'] += 1
                cls._ms2_result_cache_stats[f'{cache_kind}_miss'] += 1
                return None
            cls._ms2_result_cache.move_to_end(key)
            cls._ms2_result_cache_stats['hit'] += 1
            cls._ms2_result_cache_stats[f'{cache_kind}_hit'] += 1
            return copy.deepcopy(cached)

    @classmethod
    def _ms2_cache_store(cls, key: Tuple[Any, ...], value: Dict[str, Any], cache_kind: str, config: Config) -> None:
        if not cls._ms2_result_cache_enabled(config):
            return
        with cls._ms2_result_cache_lock:
            cls._ms2_result_cache[key] = copy.deepcopy(value)
            cls._ms2_result_cache.move_to_end(key)
            cls._ms2_result_cache_stats['store'] += 1
            cls._ms2_result_cache_stats[f'{cache_kind}_store'] += 1
            max_entries = cls._ms2_result_cache_max_entries(config)
            while max_entries > 0 and len(cls._ms2_result_cache) > max_entries:
                cls._ms2_result_cache.popitem(last=False)
                cls._ms2_result_cache_stats['eviction'] += 1
                cls._ms2_result_cache_stats[f'{cache_kind}_eviction'] += 1

    @classmethod
    def get_ms2_result_cache_stats(cls) -> Dict[str, Any]:
        with cls._ms2_result_cache_lock:
            stats = dict(cls._ms2_result_cache_stats)
            stats['enabled'] = True
            stats['entries'] = len(cls._ms2_result_cache)
            lookups = int(stats.get('lookup', 0) or 0)
            hits = int(stats.get('hit', 0) or 0)
            stats['hit_rate'] = float(hits / lookups) if lookups else 0.0
            return stats

    def __init__(self, config: Config):
        self.config = config
        self.flash_reference_searcher = FlashHDF5ReferenceSearcher(config)
        self._ms1_fallback_index_key: str = ""
        self._ms1_fallback_mz: Optional[np.ndarray] = None
        self._ms1_fallback_cids: List[str] = []
        self._ms1_fallback_adducts: List[str] = []
        self._ms1_fallback_priors: Optional[np.ndarray] = None

    @staticmethod
    def _clip01(x: float) -> float:
        return float(np.clip(x, 0.0, 1.0))

    @staticmethod
    def _safe_prob(x: Optional[float], eps: float = 1e-6) -> Optional[float]:
        if x is None:
            return None
        if not np.isfinite(x):
            return None
        return float(np.clip(x, eps, 1.0))

    @staticmethod
    def _coerce_positive_finite_float(value: Any) -> Optional[float]:
        try:
            fv = float(value)
        except Exception:
            return None
        if not np.isfinite(fv) or fv <= 0:
            return None
        return float(fv)

    @staticmethod
    def _path_similarity(distance: int, decay_lambda: float = 0.6931471805599453) -> float:
        if distance is None or distance <= 1:
            return 1.0
        return float(np.exp(-float(decay_lambda) * max(int(distance) - 1, 0)))

    @staticmethod
    def _normalize_adduct_config_entry(entry: Tuple[Any, ...]) -> Optional[Dict[str, Any]]:
        if not entry or len(entry) < 3:
            return None
        name = DataLoader._normalize_adduct_text(entry[0])
        if not name:
            return None
        try:
            mass_shift = float(entry[1])
            prior = float(entry[2])
        except Exception:
            return None
        multiplier = 1.0
        fallback_to = ''
        fallback_penalty = 1.0
        if len(entry) >= 4:
            try:
                multiplier = float(entry[3])
            except Exception:
                multiplier = 1.0
        if len(entry) >= 5:
            fallback_to = DataLoader._normalize_adduct_text(entry[4])
        if len(entry) >= 6:
            try:
                fallback_penalty = float(entry[5])
            except Exception:
                fallback_penalty = 1.0
        return {
            'name': name,
            'mass_shift': mass_shift,
            'prior': prior,
            'multiplier': multiplier,
            'fallback_to': fallback_to,
            'fallback_penalty': float(np.clip(fallback_penalty, 0.0, 1.0)),
        }

    @staticmethod
    def _get_adduct_specs(adducts: Tuple[Tuple[Any, ...], ...]) -> List[Dict[str, Any]]:
        specs: List[Dict[str, Any]] = []
        for entry in adducts:
            spec = MetaboliteIdentifier._normalize_adduct_config_entry(entry)
            if spec is not None:
                specs.append(spec)
        return specs

    @staticmethod
    def _adduct_prior_mode(config: Config) -> str:
        return str(getattr(config, 'ADDUCT_PRIOR_MODE', 'none') or 'none').strip().lower()

    @staticmethod
    def _adduct_prior_used_in_ms1(config: Config) -> bool:
        mode = MetaboliteIdentifier._adduct_prior_mode(config)
        return bool(getattr(config, 'ADDUCT_PRIOR_IN_MS1', False)) and mode not in {'', 'none', 'tie_break'}

    @staticmethod
    def _adduct_prior_score_factor(prior: float, config: Config) -> float:
        if not MetaboliteIdentifier._adduct_prior_used_in_ms1(config):
            return 1.0
        try:
            prior_value = float(prior)
        except Exception:
            prior_value = 1.0
        if not np.isfinite(prior_value) or prior_value <= 0:
            return 0.0
        mode = MetaboliteIdentifier._adduct_prior_mode(config)
        if mode == 'calibrated':
            try:
                weight = float(getattr(config, 'ADDUCT_PRIOR_WEIGHT', 0.05) or 0.05)
            except Exception:
                weight = 0.05
            return float(np.clip(prior_value ** max(weight, 0.0), 0.0, 1.0))
        return float(np.clip(prior_value, 0.0, 1.0))

    @staticmethod
    def _ms1_mass_accuracy_score_from_ppm(ppm: Optional[float],
                                          sigma_ppm: float,
                                          ppm_ceiling: float,
                                          score_mode: str = 'gaussian') -> float:
        try:
            ppm_value = abs(float(ppm))
        except Exception:
            return 0.0
        if not np.isfinite(ppm_value):
            return 0.0
        try:
            ppm_ceiling_value = float(ppm_ceiling)
        except Exception:
            ppm_ceiling_value = float('inf')
        if np.isfinite(ppm_ceiling_value) and ppm_ceiling_value > 0 and ppm_value > ppm_ceiling_value:
            return 0.0
        if str(score_mode).strip().lower() == 'linear':
            if not np.isfinite(ppm_ceiling_value) or ppm_ceiling_value <= 0:
                return 0.0
            return float(np.clip(1.0 - (ppm_value / ppm_ceiling_value), 0.0, 1.0))
        try:
            sigma_ppm_value = float(sigma_ppm)
        except Exception:
            sigma_ppm_value = 1e-6
        if not np.isfinite(sigma_ppm_value) or sigma_ppm_value <= 0:
            sigma_ppm_value = 1e-6
        return float(np.clip(np.exp(-0.5 * (ppm_value / sigma_ppm_value) ** 2), 0.0, 1.0))

    def _ensure_ms1_fallback_index(self) -> None:
        if not bool(getattr(self.config, 'MS1_FALLBACK_ENABLED', False)):
            return
        pmd_dir = DataLoader.resolve_pmd_db_dir(
            getattr(self.config, 'PMD_DB_DIR', ''),
            getattr(self.config, 'PMD_COMPOUND_ID_MAP_PATH', ''),
        )
        use_ion_form_table = bool(getattr(self.config, 'MS1_FALLBACK_USE_ION_FORM_TABLE', False))
        adduct_specs = [
            spec for spec in self._get_adduct_specs(self.config.ADDUCTS)
            if float(spec.get('prior', 0.0) or 0.0) >= float(getattr(self.config, 'MS1_FALLBACK_MIN_ADDUCT_PRIOR', 0.0) or 0.0)
        ]
        adduct_prior_by_name = {str(x.get('name', '') or ''): float(x.get('prior', 1.0) or 1.0) for x in adduct_specs}
        index_key = '|'.join([
            str(Path(pmd_dir).resolve()) if pmd_dir else '',
            f"ion_form={int(use_ion_form_table)}",
            ';'.join(f"{x.get('name')}:{x.get('mass_shift')}:{x.get('multiplier')}:{x.get('prior')}" for x in adduct_specs),
        ])
        if self._ms1_fallback_index_key == index_key and self._ms1_fallback_mz is not None:
            return
        if not pmd_dir or not adduct_specs:
            self._ms1_fallback_index_key = index_key
            self._ms1_fallback_mz = np.asarray([], dtype=np.float64)
            self._ms1_fallback_cids = []
            self._ms1_fallback_adducts = []
            self._ms1_fallback_priors = np.asarray([], dtype=np.float32)
            return

        mz_values: List[float] = []
        cids: List[str] = []
        adducts: List[str] = []
        priors: List[float] = []
        index_source = 'compound_master_exact_mass'
        ion_form_path = Path(pmd_dir) / 'ion_form.tsv'
        if use_ion_form_table and ion_form_path.is_file():
            index_source = 'ion_form'
            allowed_adducts = set(adduct_prior_by_name)
            with open(ion_form_path, 'r', encoding='utf-8', errors='replace', newline='') as handle:
                reader = csv.DictReader(handle, delimiter='\t')
                for row in reader:
                    if str(row.get('enabled', '1')).strip().lower() in {'0', 'false', 'no'}:
                        continue
                    cid = DataLoader._normalize_pmd_compound_id_text(row.get('compound_id', ''))
                    if not cid:
                        continue
                    adduct = str(row.get('adduct', '') or '').strip()
                    if allowed_adducts and adduct not in allowed_adducts:
                        continue
                    polarity = str(row.get('polarity', '') or '').strip().upper()
                    if polarity and polarity not in {'POS', 'POSITIVE', '+'}:
                        continue
                    pred_mz = DataLoader._parse_first_float(row.get('ion_mz', ''))
                    if pred_mz is None or not np.isfinite(float(pred_mz)) or float(pred_mz) <= 0:
                        continue
                    mz_values.append(float(pred_mz))
                    cids.append(cid)
                    adducts.append(adduct)
                    priors.append(float(adduct_prior_by_name.get(adduct, 1.0) or 1.0))
        if not mz_values:
            index_source = 'compound_master_exact_mass'
            for cid, meta in DataLoader.load_pmd_compound_metadata(pmd_dir).items():
                exact_mass = DataLoader._parse_first_float(meta.get('exact_mass', ''))
                if exact_mass is None:
                    continue
                for spec in adduct_specs:
                    pred_mz = MetaboliteIdentifier._predict_adduct_precursor_mz(exact_mass, spec)
                    if pred_mz is None:
                        continue
                    mz_values.append(float(pred_mz))
                    cids.append(cid)
                    adducts.append(str(spec.get('name', '')))
                    priors.append(float(spec.get('prior', 1.0) or 1.0))
        if not mz_values:
            order = np.asarray([], dtype=np.int64)
            mz_arr = np.asarray([], dtype=np.float64)
        else:
            mz_arr_unsorted = np.asarray(mz_values, dtype=np.float64)
            order = np.argsort(mz_arr_unsorted, kind='mergesort')
            mz_arr = mz_arr_unsorted[order]
        self._ms1_fallback_index_key = index_key
        self._ms1_fallback_mz = mz_arr
        self._ms1_fallback_cids = [cids[int(i)] for i in order]
        self._ms1_fallback_adducts = [adducts[int(i)] for i in order]
        self._ms1_fallback_priors = np.asarray([priors[int(i)] for i in order], dtype=np.float32)
        logger.info(
            "MS1 fallback mass index built: entries=%d, compounds=%d, adducts=%d, source=%s, release=%s",
            len(self._ms1_fallback_cids),
            len(set(self._ms1_fallback_cids)),
            len(adduct_specs),
            index_source,
            pmd_dir,
        )

    def _search_ms1_fallback_candidates_for_unknowns(
        self,
        unknown_ids: Iterable[str],
        spectra: Dict[str, SpectrumData],
    ) -> Dict[str, Dict[str, Dict[str, Any]]]:
        if not bool(getattr(self.config, 'MS1_FALLBACK_ENABLED', False)):
            return {}
        self._ensure_ms1_fallback_index()
        mz_arr = self._ms1_fallback_mz
        priors = self._ms1_fallback_priors
        if mz_arr is None or priors is None or mz_arr.size == 0:
            return {}
        ppm_tol = float(getattr(self.config, 'MS1_FALLBACK_PPM_TOLERANCE', self.config.MS1_PPM_CEILING) or self.config.MS1_PPM_CEILING)
        topn = max(1, int(getattr(self.config, 'MS1_FALLBACK_TOPN_CANDIDATES', 300) or 300))
        out: Dict[str, Dict[str, Dict[str, Any]]] = {}
        for uid in unknown_ids:
            spec = spectra.get(str(uid))
            if spec is None:
                continue
            obs_mz = MetaboliteIdentifier._coerce_positive_finite_float(getattr(spec, 'precursor_mz', None))
            if obs_mz is None:
                continue
            tol_da = float(obs_mz) * ppm_tol / 1e6
            lo = int(np.searchsorted(mz_arr, obs_mz - tol_da, side='left'))
            hi = int(np.searchsorted(mz_arr, obs_mz + tol_da, side='right'))
            if hi <= lo:
                continue
            best_by_cid: Dict[str, Dict[str, Any]] = {}
            for idx in range(lo, hi):
                pred_mz = float(mz_arr[idx])
                ppm = abs(float(obs_mz) - pred_mz) / pred_mz * 1e6 if pred_mz > 0 else float('inf')
                if not np.isfinite(ppm) or ppm > ppm_tol:
                    continue
                cid = self._ms1_fallback_cids[idx]
                prior = float(priors[idx])
                score_key = (ppm, -prior)
                prev = best_by_cid.get(cid)
                if prev is None or score_key < prev.get('_score_key', (float('inf'), 0.0)):
                    best_by_cid[cid] = {
                        'candidate_id': cid,
                        'ms1_fallback_ppm': ppm,
                        'ms1_fallback_predicted_mz': pred_mz,
                        'ms1_fallback_adduct': self._ms1_fallback_adducts[idx],
                        'ms1_fallback_prior': prior,
                        '_score_key': score_key,
                    }
            if best_by_cid:
                ranked = sorted(best_by_cid.values(), key=lambda x: (x.get('ms1_fallback_ppm', float('inf')), -float(x.get('ms1_fallback_prior', 0.0) or 0.0)))[:topn]
                for record in ranked:
                    record.pop('_score_key', None)
                out[str(uid)] = {str(x['candidate_id']): x for x in ranked}
        total_hits = sum(len(v) for v in out.values())
        logger.info(
            "MS1 fallback candidates: unknowns_with_hits=%d, total_candidates=%d, ppm=%.2f, topn=%d",
            len(out),
            total_hits,
            ppm_tol,
            topn,
        )
        return out

    @staticmethod
    def _predict_adduct_precursor_mz(exact_mass: float, adduct_spec: Dict[str, Any]) -> Optional[float]:
        exact = MetaboliteIdentifier._coerce_positive_finite_float(exact_mass)
        if exact is None:
            return None
        try:
            multiplier = float(adduct_spec.get('multiplier', 1.0) or 1.0)
            mass_shift = float(adduct_spec.get('mass_shift', 0.0) or 0.0)
        except Exception:
            return None
        return MetaboliteIdentifier._coerce_positive_finite_float(multiplier * exact + mass_shift)

    @staticmethod
    def _infer_adduct_from_precursor_mz(exact_mass: Optional[float],
                                        precursor_mz: Optional[float],
                                        adducts: Tuple[Tuple[Any, ...], ...],
                                        ppm_ceiling: float = 30.0) -> str:
        exact = MetaboliteIdentifier._coerce_positive_finite_float(exact_mass)
        observed = MetaboliteIdentifier._coerce_positive_finite_float(precursor_mz)
        if exact is None or observed is None:
            return ''
        best_name = ''
        best_ppm = None
        for adduct_spec in MetaboliteIdentifier._get_adduct_specs(adducts):
            pred_mz = MetaboliteIdentifier._predict_adduct_precursor_mz(exact, adduct_spec)
            if pred_mz is None:
                continue
            ppm = abs(observed - pred_mz) / pred_mz * 1e6
            if ppm > float(ppm_ceiling):
                continue
            if best_ppm is None or ppm < best_ppm:
                best_ppm = ppm
                best_name = str(adduct_spec.get('name', '') or '')
        return best_name

    @staticmethod
    def _build_adduct_fallback_chain(target_adduct: str,
                                     adducts: Tuple[Tuple[Any, ...], ...]) -> List[Tuple[str, float]]:
        requested = DataLoader._normalize_adduct_text(target_adduct)
        if not requested:
            return []
        spec_map = {spec['name']: spec for spec in MetaboliteIdentifier._get_adduct_specs(adducts)}
        chain: List[Tuple[str, float]] = []
        cumulative_penalty = 1.0
        current = requested
        seen: Set[str] = set()
        while current and current not in seen:
            seen.add(current)
            chain.append((current, float(np.clip(cumulative_penalty, 0.0, 1.0))))
            spec = spec_map.get(current, {})
            next_adduct = DataLoader._normalize_adduct_text(spec.get('fallback_to', ''))
            if not next_adduct:
                break
            cumulative_penalty *= float(np.clip(spec.get('fallback_penalty', 1.0), 0.0, 1.0))
            current = next_adduct
        return chain

    @staticmethod
    def _select_library_entries_for_adduct(multi_ce_entries: List[Dict[str, Any]],
                                           target_adduct: str,
                                           config: Config) -> Dict[str, Any]:
        if not multi_ce_entries:
            return {
                'entries': [],
                'requested_adduct': DataLoader._normalize_adduct_text(target_adduct),
                'selected_adduct': '',
                'mode': 'missing_library_spectrum',
                'fallback_penalty': 1.0,
                'fallback_chain': [],
            }

        requested = DataLoader._normalize_adduct_text(target_adduct)
        if not requested:
            return {
                'entries': multi_ce_entries,
                'requested_adduct': '',
                'selected_adduct': '',
                'mode': 'adduct_agnostic',
                'fallback_penalty': 1.0,
                'fallback_chain': [],
            }

        chain = MetaboliteIdentifier._build_adduct_fallback_chain(requested, config.ADDUCTS)
        for idx, (candidate_adduct, penalty) in enumerate(chain):
            matched = [
                entry for entry in multi_ce_entries
                if DataLoader._normalize_adduct_text(entry.get('adduct', '')) == candidate_adduct
            ]
            if matched:
                return {
                    'entries': matched,
                    'requested_adduct': requested,
                    'selected_adduct': candidate_adduct,
                    'mode': 'same_adduct' if idx == 0 else 'fallback_adduct',
                    'fallback_penalty': penalty,
                    'fallback_chain': chain,
                }

        unlabeled = [
            entry for entry in multi_ce_entries
            if not DataLoader._normalize_adduct_text(entry.get('adduct', ''))
        ]
        if unlabeled:
            return {
                'entries': unlabeled,
                'requested_adduct': requested,
                'selected_adduct': '',
                'mode': 'unlabeled_spectrum_fallback',
                'fallback_penalty': 1.0,
                'fallback_chain': chain,
            }

        return {
            'entries': [],
            'requested_adduct': requested,
            'selected_adduct': '',
            'mode': 'missing_adduct_library_spectrum',
            'fallback_penalty': chain[-1][1] if chain else 1.0,
            'fallback_chain': chain,
        }

    @staticmethod
    def _score_prepared_spectrum_match(unknown_prepared: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]],
                                       unknown_neutral_loss_prepared: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]],
                                       prepared_spec: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]],
                                       prepared_neutral_loss_spec: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]],
                                       config: Config,
                                       unknown_precursor_mz: Optional[float] = None,
                                       ref_precursor_mz: Optional[float] = None,
                                       cache_unknown_id: str = '',
                                       cache_candidate_id: str = '',
                                       cache_context: str = '') -> Dict[str, Any]:
        score_method = SimilarityCalculator.normalize_ms2_score_mode(getattr(config, 'MS2_SCORE_MODE', 'msdial-like'))
        cache_key: Optional[Tuple[Any, ...]] = None
        if MetaboliteIdentifier._ms2_result_cache_enabled(config):
            cache_key = (
                'single_spec',
                str(cache_unknown_id or ''),
                str(cache_candidate_id or ''),
                str(cache_context or ''),
                MetaboliteIdentifier._prepared_spectrum_hash(unknown_prepared),
                MetaboliteIdentifier._prepared_spectrum_hash(unknown_neutral_loss_prepared),
                MetaboliteIdentifier._prepared_spectrum_hash(prepared_spec),
                MetaboliteIdentifier._prepared_spectrum_hash(prepared_neutral_loss_spec),
                MetaboliteIdentifier._round_cache_float(unknown_precursor_mz),
                MetaboliteIdentifier._round_cache_float(ref_precursor_mz),
                MetaboliteIdentifier._ms2_config_fingerprint(config),
            )
            cached = MetaboliteIdentifier._ms2_cache_get(cache_key, 'single_spec', config)
            if cached is not None:
                return cached

        def score_once(spec_a: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]],
                       spec_b: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]],
                       precursor_a: Optional[float] = None,
                       precursor_b: Optional[float] = None) -> Dict[str, Any]:
            if score_method == 'msdial-like':
                return SimilarityCalculator.calculate_ms2_msdial_like_details_prepared(
                    spec_a,
                    spec_b,
                    tol=config.MS2_MZ_TOL,
                    precursor_query_mz=precursor_a,
                    precursor_ref_mz=precursor_b,
                )
            if score_method == 'asfam_ms2_no_rt':
                return SimilarityCalculator.calculate_ms2_asfam_no_rt_details_prepared(
                    spec_a,
                    spec_b,
                    tol=config.MS2_MZ_TOL,
                    precursor_query_mz=precursor_a,
                    precursor_ref_mz=precursor_b,
                )
            if score_method == 'weighted_dot_product':
                top_n = int(getattr(config, 'MS2_WDP_TOP_N_PEAKS', 0) or 0)
                return SimilarityCalculator.calculate_ms2_weighted_dot_product_details_prepared(
                    spec_a,
                    spec_b,
                    tol=config.MS2_MZ_TOL,
                    mz_power=float(getattr(config, 'MS2_WDP_MZ_POWER', 1.0) or 1.0),
                    intensity_power=float(getattr(config, 'MS2_WDP_INTENSITY_POWER', 0.5) or 0.5),
                    penalty_n=int(getattr(config, 'MS2_WDP_MATCHED_PEAK_PENALTY_N', 5) or 0),
                    min_relative_intensity=float(getattr(config, 'MS2_WDP_MIN_RELATIVE_INTENSITY', 0.0) or 0.0),
                    top_n_peaks=top_n if top_n > 0 else None,
                    tolerance_ppm=float(getattr(config, 'MS2_WDP_TOLERANCE_PPM', 0.0) or 0.0),
                )
            score, n_match, eif, base = SimilarityCalculator.calculate_ms2_similarity_details_prepared(
                spec_a,
                spec_b,
                tol=config.MS2_MZ_TOL,
                baseline=config.MS2_BASELINE_SCORE,
                matched_peak_target=config.MS2_MATCHED_PEAK_TARGET
            )
            return {
                'score': float(score),
                'n_match': int(n_match),
                'eif': float(eif),
                'base_score': float(base),
                'wdp': None,
                'sdp': None,
                'rdp': None,
                'matched_pct': None,
                'match_mode': 'direct' if int(n_match) > 0 else 'none',
            }

        direct_detail = score_once(
            unknown_prepared,
            prepared_spec,
            precursor_a=unknown_precursor_mz,
            precursor_b=ref_precursor_mz,
        )
        direct_score = float(direct_detail.get('score', 0.0) or 0.0)
        direct_n_match = int(direct_detail.get('n_match', 0) or 0)
        direct_eif = float(direct_detail.get('eif', 0.0) or 0.0)
        direct_base = float(direct_detail.get('base_score', 0.0) or 0.0)
        direct_score = float(np.clip(direct_score, 0.0, 1.0))
        match_mode = str(direct_detail.get('match_mode', 'direct') or 'direct')
        selected_score = direct_score
        selected_n_match = int(direct_n_match)
        selected_eif = float(direct_eif)
        selected_base = float(direct_base)
        selected_detail = dict(direct_detail)
        neutral_loss_score = 0.0
        neutral_loss_detail: Dict[str, Any] = {}
        if (
            getattr(config, 'NEUTRAL_LOSS_RESCUE_ENABLED', False)
            and direct_score < float(getattr(config, 'MULTI_CE_MIN_ENTRY_SCORE', 0.0) or 0.0)
        ):
            neutral_loss_detail = score_once(
                unknown_neutral_loss_prepared,
                prepared_neutral_loss_spec,
            )
            neutral_loss_score = float(neutral_loss_detail.get('score', 0.0) or 0.0)
            neutral_loss_n_match = int(neutral_loss_detail.get('n_match', 0) or 0)
            neutral_loss_eif = float(neutral_loss_detail.get('eif', 0.0) or 0.0)
            neutral_loss_base = float(neutral_loss_detail.get('base_score', 0.0) or 0.0)
            neutral_loss_score = float(np.clip(neutral_loss_score, 0.0, 1.0))
            if neutral_loss_score > selected_score:
                selected_score = neutral_loss_score
                match_mode = 'neutral_loss_rescue'
                selected_n_match = int(neutral_loss_n_match)
                selected_eif = float(neutral_loss_eif)
                selected_base = float(neutral_loss_base)
                selected_detail = dict(neutral_loss_detail)

        min_matches = max(int(getattr(config, 'MS2_ENTRY_MIN_MATCHED_PEAKS', 0) or 0), 0)
        min_eif = max(float(getattr(config, 'MS2_ENTRY_MIN_EIF', 0.0) or 0.0), 0.0)
        quality_gate_pass = True
        if selected_score > 0 and min_matches > 0 and selected_n_match < min_matches:
            quality_gate_pass = False
        if selected_score > 0 and min_eif > 0 and selected_eif < min_eif:
            quality_gate_pass = False
        gated_score = selected_score if quality_gate_pass else 0.0
        result = {
            'score': gated_score,
            'score_before_quality_gate': selected_score,
            'quality_gate_pass': bool(quality_gate_pass),
            'direct_score': direct_score,
            'neutral_loss_score': neutral_loss_score,
            'match_mode': match_mode,
            'n_match': int(selected_n_match),
            'eif': float(selected_eif),
            'base_score': float(selected_base),
            'score_method': score_method,
            'wdp': selected_detail.get('wdp', None),
            'sdp': selected_detail.get('sdp', None),
            'rdp': selected_detail.get('rdp', None),
            'matched_pct': selected_detail.get('matched_pct', None),
            'weighted_raw_score': selected_detail.get('weighted_raw_score', None),
            'weighted_penalized_score': selected_detail.get('weighted_penalized_score', None),
            'matched_peak_count': selected_detail.get('matched_peak_count', selected_n_match),
            'query_peak_count': selected_detail.get('query_peak_count', None),
            'library_peak_count': selected_detail.get('library_peak_count', None),
            'matched_query_intensity_ratio': selected_detail.get('matched_query_intensity_ratio', None),
            'matched_library_intensity_ratio': selected_detail.get('matched_library_intensity_ratio', None),
            'direct_n_match': int(direct_n_match),
            'direct_eif': float(direct_eif),
            'direct_base_score': float(direct_base),
            'direct_match_mode': str(direct_detail.get('match_mode', '') or ''),
            'direct_wdp': direct_detail.get('wdp', None),
            'direct_sdp': direct_detail.get('sdp', None),
            'direct_rdp': direct_detail.get('rdp', None),
            'direct_matched_pct': direct_detail.get('matched_pct', None),
            'direct_weighted_raw_score': direct_detail.get('weighted_raw_score', None),
            'direct_weighted_penalized_score': direct_detail.get('weighted_penalized_score', None),
            'direct_matched_query_intensity_ratio': direct_detail.get('matched_query_intensity_ratio', None),
            'direct_matched_library_intensity_ratio': direct_detail.get('matched_library_intensity_ratio', None),
            'neutral_loss_n_match': int(neutral_loss_detail.get('n_match', 0) or 0),
            'neutral_loss_eif': float(neutral_loss_detail.get('eif', 0.0) or 0.0),
            'neutral_loss_base_score': float(neutral_loss_detail.get('base_score', 0.0) or 0.0),
            'neutral_loss_weighted_raw_score': neutral_loss_detail.get('weighted_raw_score', None),
            'neutral_loss_weighted_penalized_score': neutral_loss_detail.get('weighted_penalized_score', None),
        }
        if cache_key is not None:
            MetaboliteIdentifier._ms2_cache_store(cache_key, result, 'single_spec', config)
        return result

    @staticmethod
    def _robust_sigma(values: List[float], default: float, min_value: float) -> float:
        arr = np.asarray([float(v) for v in values if np.isfinite(v)], dtype=float)
        if arr.size < 3:
            return float(max(default, min_value))
        med = float(np.median(arr))
        mad = float(np.median(np.abs(arr - med)))
        sigma = 1.4826 * mad
        if not np.isfinite(sigma) or sigma <= 0:
            return float(max(default, min_value))
        return float(max(sigma, min_value))

    @staticmethod
    def _normalize_network_edge(edge_score: float,
                                edge_type: str,
                                n_matched_peaks: int = 0,
                                dp_threshold: float = 0.70,
                                corr_threshold: float = 0.30,
                                matched_peak_target: int = 6) -> float:
        et = str(edge_type).strip().lower()
        if et == 'ms2_similarity':
            dp = float(np.clip(edge_score, 0.0, 1.0))
            dp_thr = float(np.clip(dp_threshold, 0.0, 0.99))
            if dp <= dp_thr:
                return 0.0
            dp_norm = (dp - dp_thr) / (1.0 - dp_thr + 1e-12)
            target = max(int(matched_peak_target), 1)
            peak_factor = np.sqrt(min(max(int(n_matched_peaks), 0), target) / float(target))
            return float(np.clip(dp_norm * peak_factor, 0.0, 1.0))

        if et in {'frontier_2hop', 'frontier2hop', 'two_hop_frontier'}:
            return float(np.clip(edge_score, 0.0, 1.0))

        score = float(edge_score)
        corr_thr = float(np.clip(corr_threshold, 0.0, 0.99))
        if score <= corr_thr:
            return 0.0
        score_norm = (score - corr_thr) / (1.0 - corr_thr + 1e-12)
        return float(np.clip(score_norm, 0.0, 1.0))

    @staticmethod
    def _fuse_component_scores(ms1_prob: Optional[float],
                               ms2_prob: Optional[float],
                               rt_prob: Optional[float],
                               neighbor_prob: Optional[float],
                               config: Config) -> float:
        components = {
            'ms1': MetaboliteIdentifier._safe_prob(ms1_prob, config.FUSION_EPS),
            'ms2': MetaboliteIdentifier._safe_prob(ms2_prob, config.FUSION_EPS),
            'rt': MetaboliteIdentifier._safe_prob(rt_prob, config.FUSION_EPS),
            'neighbor': MetaboliteIdentifier._safe_prob(neighbor_prob, config.FUSION_EPS),
        }
        base_weights = {
            'ms1': float(config.MS1_WEIGHT),
            'ms2': float(config.MS2_WEIGHT),
            'rt': float(config.RT_WEIGHT),
            'neighbor': float(config.NEIGHBOR_WEIGHT),
        }
        active = {k: v for k, v in components.items() if v is not None}
        if not active:
            return 0.0
        weight_sum = sum(base_weights[k] for k in active)
        if weight_sum <= 0:
            return 0.0
        mode = str(getattr(config, 'FUSION_MODE', 'geometric') or 'geometric').strip().lower()
        if mode in {'linear', 'weighted_sum', 'sum'}:
            score = 0.0
            for key, value in active.items():
                w = base_weights[key] / weight_sum
                score += w * float(np.clip(value, 0.0, 1.0))
            return float(np.clip(score, 0.0, 1.0))
        score = 0.0
        for key, value in active.items():
            w = base_weights[key] / weight_sum
            score += w * np.log(float(value))
        return float(np.clip(np.exp(score), 0.0, 1.0))

    @staticmethod
    def _score_with_rt_cap(result: 'ScoringResult', config: Config) -> float:
        capped_rt = min(
            float(np.clip(getattr(result, 'rt_score', 0.0) or 0.0, 0.0, 1.0)),
            float(np.clip(getattr(config, 'RT_UNCERTAINTY_CAP_VALUE', 0.70) or 0.70, 0.0, 1.0)),
        )
        base_score = MetaboliteIdentifier._fuse_component_scores(
            ms1_prob=getattr(result, 'ms1_score', 0.0),
            ms2_prob=getattr(result, 'ms2_score', 0.0),
            rt_prob=capped_rt,
            neighbor_prob=getattr(result, 'neighbor_score', 0.0),
            config=config,
        )
        return MetaboliteIdentifier._clip01(base_score * float(getattr(result, 'rt_gate_factor', 1.0) or 1.0))

    @staticmethod
    def _apply_rt_uncertainty_cap(scoring_results: List['ScoringResult'],
                                  config: Config) -> List['ScoringResult']:
        if not bool(getattr(config, 'RT_UNCERTAINTY_CAP_ENABLED', False)):
            return scoring_results
        if not scoring_results:
            return scoring_results

        mode = str(getattr(config, 'RT_UNCERTAINTY_CAP_MODE', 'dominant_top') or 'dominant_top').strip().lower()
        require_no_direct = bool(getattr(config, 'RT_UNCERTAINTY_REQUIRE_NO_DIRECT', True))
        weak_ms2_threshold = float(getattr(config, 'RT_UNCERTAINTY_WEAK_MS2_THRESHOLD', 0.50) or 0.50)

        def has_no_direct(result: 'ScoringResult') -> bool:
            return int(getattr(result, 'n_direct_supports', 0) or 0) <= 0

        def apply_cap(result: 'ScoringResult', reason: str) -> None:
            old_score = float(getattr(result, 'final_score', 0.0) or 0.0)
            new_score = MetaboliteIdentifier._score_with_rt_cap(result, config)
            if new_score >= old_score:
                return
            result.final_score = new_score
            assoc = list(result.associated_seeds or [])
            assoc.append(('rt_uncertainty_cap', reason))
            assoc.append(('rt_uncertainty_old_score', f'{old_score:.4f}'))
            assoc.append(('rt_uncertainty_new_score', f'{new_score:.4f}'))
            result.associated_seeds = assoc

        if mode == 'no_direct':
            for result in scoring_results:
                if (not require_no_direct) or has_no_direct(result):
                    apply_cap(result, 'no_direct')
            return scoring_results

        if mode == 'weak_ms2_no_direct':
            for result in scoring_results:
                if require_no_direct and not has_no_direct(result):
                    continue
                if float(getattr(result, 'ms2_score', 0.0) or 0.0) < weak_ms2_threshold:
                    apply_cap(result, 'weak_ms2_no_direct')
            return scoring_results

        if mode in {'conditional_delta', 'delta_penalty', 'conditional_rt_penalty'}:
            soft_delta = float(getattr(config, 'RT_CONDITIONAL_PENALTY_SOFT_DELTA', 0.80) or 0.80)
            medium_delta = float(getattr(config, 'RT_CONDITIONAL_PENALTY_MEDIUM_DELTA', 1.20) or 1.20)
            hard_delta = float(getattr(config, 'RT_CONDITIONAL_PENALTY_HARD_DELTA', 1.80) or 1.80)
            soft_factor = float(np.clip(getattr(config, 'RT_CONDITIONAL_PENALTY_SOFT_FACTOR', 0.92) or 0.92, 0.0, 1.0))
            medium_factor = float(np.clip(getattr(config, 'RT_CONDITIONAL_PENALTY_MEDIUM_FACTOR', 0.80) or 0.80, 0.0, 1.0))
            hard_factor = float(np.clip(getattr(config, 'RT_CONDITIONAL_PENALTY_HARD_FACTOR', 0.65) or 0.65, 0.0, 1.0))
            ms2_advantage_max = float(getattr(config, 'RT_CONDITIONAL_PENALTY_MS2_ADVANTAGE_MAX', 0.05) or 0.05)

            ms2_values = [float(getattr(x, 'ms2_score', 0.0) or 0.0) for x in scoring_results]
            for idx, result in enumerate(scoring_results):
                if require_no_direct and not has_no_direct(result):
                    continue
                abs_delta = getattr(result, 'abs_delta_rt', None)
                try:
                    abs_delta_f = float(abs_delta)
                except Exception:
                    continue
                if not np.isfinite(abs_delta_f) or abs_delta_f < soft_delta:
                    continue

                other_ms2 = [v for pos, v in enumerate(ms2_values) if pos != idx]
                best_other_ms2 = max(other_ms2) if other_ms2 else 0.0
                ms2_advantage = float(getattr(result, 'ms2_score', 0.0) or 0.0) - best_other_ms2
                if ms2_advantage > ms2_advantage_max:
                    continue

                if abs_delta_f >= hard_delta:
                    factor = hard_factor
                    reason = 'conditional_delta_hard'
                elif abs_delta_f >= medium_delta:
                    factor = medium_factor
                    reason = 'conditional_delta_medium'
                else:
                    factor = soft_factor
                    reason = 'conditional_delta_soft'

                old_score = float(getattr(result, 'final_score', 0.0) or 0.0)
                new_score = MetaboliteIdentifier._clip01(old_score * factor)
                if new_score >= old_score:
                    continue
                result.final_score = new_score
                assoc = list(result.associated_seeds or [])
                assoc.append(('rt_uncertainty_cap', reason))
                assoc.append(('rt_uncertainty_old_score', f'{old_score:.4f}'))
                assoc.append(('rt_uncertainty_new_score', f'{new_score:.4f}'))
                assoc.append(('rt_uncertainty_abs_delta', f'{abs_delta_f:.4f}'))
                assoc.append(('rt_uncertainty_ms2_advantage', f'{ms2_advantage:.4f}'))
                assoc.append(('rt_uncertainty_factor', f'{factor:.4f}'))
                result.associated_seeds = assoc
            return scoring_results

        scoring_results.sort(key=lambda x: x.final_score, reverse=True)
        if len(scoring_results) < 2:
            return scoring_results
        top1 = scoring_results[0]
        top2 = scoring_results[1]
        if require_no_direct and not has_no_direct(top1):
            return scoring_results
        rt_advantage = float(getattr(top1, 'rt_score', 0.0) or 0.0) - float(getattr(top2, 'rt_score', 0.0) or 0.0)
        ms2_advantage = float(getattr(top1, 'ms2_score', 0.0) or 0.0) - float(getattr(top2, 'ms2_score', 0.0) or 0.0)
        if (
            rt_advantage > float(getattr(config, 'RT_DOMINANT_ADVANTAGE', 0.30) or 0.30)
            and ms2_advantage < float(getattr(config, 'RT_DOMINANT_MS2_ADVANTAGE_MAX', 0.05) or 0.05)
        ):
            apply_cap(top1, 'dominant_top')
        return scoring_results

    @staticmethod
    def _result_family_key(result: 'ScoringResult',
                           candidate_meta_lookup: Optional[Dict[str, Dict[str, Any]]] = None,
                           group_by: str = "compound_id") -> str:
        annotation_key = str(getattr(result, 'annotation_key', '') or '').strip()
        mode = str(group_by or 'none').strip().lower()
        if mode in {'', 'none', 'candidate', 'annotation_key'}:
            return annotation_key
        meta = (candidate_meta_lookup or {}).get(annotation_key, {}) or {}
        if mode in {'compound_id', 'pmd_compound_id', 'pmd', 'internal_id'}:
            pmd_id = DataLoader._normalize_pmd_compound_id_text(
                meta.get('pmd_compound_id', '') or meta.get('internal_id', '') or annotation_key
            )
            if pmd_id:
                return f'pmd:{pmd_id}'
            internal_id = DataLoader._clean_meta_text(meta.get('internal_id', ''))
            if internal_id:
                return f'internal:{internal_id}'
        if mode == 'inchikey14':
            ik14 = DataLoader._normalize_inchikey14_text(
                meta.get('inchikey14', '') or meta.get('inchikey', '') or annotation_key
            )
            if ik14:
                return f'inchikey14:{ik14}'
        internal_id = DataLoader._clean_meta_text(meta.get('internal_id', ''))
        if internal_id:
            return f'internal:{internal_id}'
        pubchem_cid = DataLoader._normalize_pubchem_cid_text(meta.get('pubchem_cid', ''))
        if pubchem_cid:
            return f'pubchem:{pubchem_cid}'
        return f'candidate:{annotation_key}'

    @staticmethod
    def _taxonomy_support_component(support_count: int, maximum_support: int) -> float:
        support = max(0, int(support_count or 0))
        maximum = max(0, int(maximum_support or 0))
        if support <= 0 or maximum <= 0:
            return 0.0
        return float(np.clip(np.log1p(support) / np.log1p(maximum), 0.0, 1.0))

    @classmethod
    def _apply_taxonomy_occurrence_prior(
        cls,
        scoring_results: List['ScoringResult'],
        config: Config,
        candidate_meta_lookup: Optional[Dict[str, Dict[str, Any]]] = None,
    ) -> List['ScoringResult']:
        """Attach occurrence features without changing scores or candidate membership."""
        if not scoring_results:
            return scoring_results
        data = _load_taxonomy_prior_data(config)
        if not data.loaded or data.effective_mode == "none":
            return scoring_results
        try:
            max_rank_boost = float(getattr(config, "TAXONOMY_PRIOR_MAX_RANK_BOOST", 0.05) or 0.0)
        except Exception:
            max_rank_boost = 0.0
        # This cap is part of the backend contract, not a user-adjustable hard filter.
        max_rank_boost = float(np.clip(max_rank_boost, 0.0, 0.25))

        for result in scoring_results:
            annotation_key = str(getattr(result, "annotation_key", "") or "").strip()
            meta = (candidate_meta_lookup or {}).get(annotation_key, {}) or {}
            ik14 = DataLoader._normalize_inchikey14_text(
                meta.get("inchikey14", "") or meta.get("inchikey", "") or annotation_key
            )
            plant_support, plant_source_count = data.plant_support.get(ik14, (0, 0)) if ik14 else (0, 0)
            target_support, target_source_count = data.target_support.get(ik14, (0, 0)) if ik14 else (0, 0)
            plant_component = cls._taxonomy_support_component(plant_support, data.plant_max_support)
            target_component = cls._taxonomy_support_component(target_support, data.target_max_support)

            if data.effective_mode == "plant_plus_species":
                prior_component = 0.35 * plant_component + 0.65 * target_component
            else:
                prior_component = plant_component
            boost = max_rank_boost * float(np.clip(prior_component, 0.0, 1.0))

            result.taxonomy_prior_plant_support_count = int(plant_support)
            result.taxonomy_prior_target_support_count = int(target_support)
            result.taxonomy_prior_plant_reported = bool(plant_support > 0)
            result.taxonomy_prior_target_reported = bool(target_support > 0)
            result.taxonomy_prior_log1p_plant_support = float(np.log1p(max(0, plant_support)))
            result.taxonomy_prior_log1p_target_support = float(np.log1p(max(0, target_support)))
            result.taxonomy_prior_boost = float(boost)
            result.taxonomy_prior_rank_score = float(getattr(result, "final_score", 0.0) or 0.0) + float(boost)
            result.taxonomy_prior_target_name = data.selected_species_name
            evidence_scope: List[str] = []
            if plant_support > 0:
                evidence_scope.append(f"plant:{plant_source_count}")
            if target_support > 0:
                evidence_scope.append(f"species:{target_source_count}")
            if not evidence_scope:
                evidence_scope.append("unreported")
            result.taxonomy_prior_source = f"{data.source_label}|{'|'.join(evidence_scope)}"
        return scoring_results

    @staticmethod
    def _sort_with_taxonomy_occurrence_prior(
        scoring_results: List['ScoringResult'],
        *,
        reranker_rank_only_active: bool = False,
    ) -> List['ScoringResult']:
        taxonomy_active = any(
            getattr(result, "taxonomy_prior_rank_score", None) is not None
            for result in scoring_results
        )
        if not taxonomy_active:
            return scoring_results
        for result in scoring_results:
            if getattr(result, "taxonomy_prior_rank_score", None) is not None:
                result.taxonomy_prior_rank_score = (
                    float(getattr(result, "final_score", 0.0) or 0.0)
                    + float(getattr(result, "taxonomy_prior_boost", 0.0) or 0.0)
                )
        if reranker_rank_only_active:
            # A learned, calibrated rank-only model remains the primary ordering.
            scoring_results.sort(key=lambda result: (
                float(getattr(result, "rerank_score", -1.0) if getattr(result, "rerank_score", None) is not None else -1.0),
                float(getattr(result, "taxonomy_prior_rank_score", getattr(result, "final_score", 0.0)) or 0.0),
                float(getattr(result, "final_score", 0.0) or 0.0),
            ), reverse=True)
        else:
            scoring_results.sort(key=lambda result: (
                float(getattr(result, "taxonomy_prior_rank_score", getattr(result, "final_score", 0.0)) or 0.0),
                float(getattr(result, "final_score", 0.0) or 0.0),
            ), reverse=True)
        return scoring_results

    @classmethod
    def _load_reranker_artifact(cls, config: Config) -> Optional[Dict[str, Any]]:
        if not bool(getattr(config, 'RERANKER_ENABLED', False)):
            return None
        model_path = str(getattr(config, 'RERANKER_MODEL_PATH', '') or '').strip()
        if not model_path:
            return None
        resolved_path = str(Path(model_path).expanduser().resolve())
        if cls._RERANKER_CACHE_PATH == resolved_path and cls._RERANKER_CACHE_ARTIFACT is not None:
            return cls._RERANKER_CACHE_ARTIFACT
        try:
            import joblib  # type: ignore
            artifact = joblib.load(resolved_path)
            if not isinstance(artifact, dict) or not artifact.get('models'):
                raise ValueError('invalid reranker artifact: missing models')
            cls._RERANKER_CACHE_PATH = resolved_path
            cls._RERANKER_CACHE_ARTIFACT = artifact
            logger.info("Loaded candidate reranker: %s", resolved_path)
            return artifact
        except Exception as exc:
            cls._RERANKER_CACHE_PATH = ""
            cls._RERANKER_CACHE_ARTIFACT = None
            msg = f"Candidate reranker disabled; failed to load {resolved_path}: {exc}"
            if bool(getattr(config, 'RERANKER_FAIL_OPEN', True)):
                logger.warning(msg)
                return None
            raise RuntimeError(msg) from exc

    @classmethod
    def _reranker_feature_frame(cls,
                                scoring_results: List['ScoringResult'],
                                feature_columns: List[str],
                                candidate_meta_lookup: Optional[Dict[str, Dict[str, Any]]] = None,
                                group_by: str = "compound_id") -> pd.DataFrame:
        family_counts: Dict[str, int] = defaultdict(int)
        family_keys: List[str] = []
        for result in scoring_results:
            key = cls._result_family_key(result, candidate_meta_lookup, group_by)
            family_keys.append(key)
            family_counts[key] += 1

        rows: List[Dict[str, Any]] = []
        for idx, result in enumerate(scoring_results, start=1):
            abs_delta_rt = getattr(result, 'abs_delta_rt', None)
            try:
                abs_delta_val = float(abs_delta_rt) if abs_delta_rt is not None and np.isfinite(float(abs_delta_rt)) else 0.0
            except Exception:
                abs_delta_val = 0.0
            row = {
                'final_score': float(getattr(result, 'final_score', 0.0) or 0.0),
                'ms1_score': float(getattr(result, 'ms1_score', 0.0) or 0.0),
                'ms2_score': float(getattr(result, 'ms2_score', 0.0) or 0.0),
                'rt_score': float(getattr(result, 'rt_score', 0.0) or 0.0),
                'neighbor_score': float(getattr(result, 'neighbor_score', 0.0) or 0.0),
                'abs_delta_rt': abs_delta_val,
                'log_abs_delta_rt': float(np.log1p(max(abs_delta_val, 0.0))),
                'n_direct_supports': int(getattr(result, 'n_direct_supports', 0) or 0),
                'n_frontier_supports': int(getattr(result, 'n_frontier_supports', 0) or 0),
                'n_unique_source_seeds': int(getattr(result, 'n_unique_source_seeds', 0) or 0),
                'n_unique_bridges': int(getattr(result, 'n_unique_bridges', 0) or 0),
                'neighbor_struct_support_count': int(getattr(result, 'neighbor_struct_support_count', 0) or 0),
                'neighbor_path_only_support_count': int(getattr(result, 'neighbor_path_only_support_count', 0) or 0),
                'rank': idx,
                'inv_rank': 1.0 / max(idx, 1),
                'family_size': int(family_counts.get(family_keys[idx - 1], 1)),
                'plant_reported': 1.0 if bool(getattr(result, 'taxonomy_prior_plant_reported', False)) else 0.0,
                'log1p_plant_support': float(getattr(result, 'taxonomy_prior_log1p_plant_support', 0.0) or 0.0),
                'target_reported': 1.0 if bool(getattr(result, 'taxonomy_prior_target_reported', False)) else 0.0,
                'selected_species_reported': 1.0 if bool(getattr(result, 'taxonomy_prior_target_reported', False)) else 0.0,
                'species_reported': 1.0 if bool(getattr(result, 'taxonomy_prior_target_reported', False)) else 0.0,
                'rice_reported': 1.0 if bool(getattr(result, 'taxonomy_prior_target_reported', False)) else 0.0,
                'log1p_target_support': float(getattr(result, 'taxonomy_prior_log1p_target_support', 0.0) or 0.0),
                'log1p_selected_species_support': float(getattr(result, 'taxonomy_prior_log1p_target_support', 0.0) or 0.0),
                'log1p_species_support': float(getattr(result, 'taxonomy_prior_log1p_target_support', 0.0) or 0.0),
                'log1p_rice_support': float(getattr(result, 'taxonomy_prior_log1p_target_support', 0.0) or 0.0),
            }
            ms1_ppm = getattr(result, 'ms1_ppm_diff', None)
            try:
                ms1_abs_ppm = abs(float(ms1_ppm)) if ms1_ppm is not None and np.isfinite(float(ms1_ppm)) else 0.0
            except Exception:
                ms1_abs_ppm = 0.0
            support_mode = str(getattr(result, 'support_mode', '') or '').strip().lower()
            ms2 = float(row['ms2_score'])
            rt = float(row['rt_score'])
            neighbor = float(row['neighbor_score'])
            log_abs_delta = float(row['log_abs_delta_rt'])
            row.update({
                'ms1_abs_ppm_diff': ms1_abs_ppm,
                'log_ms1_abs_ppm_diff': float(np.log1p(max(ms1_abs_ppm, 0.0))),
                'neighbor_used_in_fusion_flag': 1.0 if bool(getattr(result, 'neighbor_used_in_fusion', False)) else 0.0,
                'has_direct_support': 1.0 if int(getattr(result, 'n_direct_supports', 0) or 0) > 0 else 0.0,
                'has_frontier_support': 1.0 if int(getattr(result, 'n_frontier_supports', 0) or 0) > 0 else 0.0,
                'support_mode_direct': 1.0 if support_mode == 'direct' else 0.0,
                'support_mode_frontier': 1.0 if support_mode == 'frontier_2hop' else 0.0,
                'support_mode_hybrid': 1.0 if support_mode == 'hybrid' else 0.0,
                'ms2_x_rt': ms2 * rt,
                'ms2_x_log_abs_delta_rt': ms2 * log_abs_delta,
                'ms2_x_neighbor': ms2 * neighbor,
            })
            rows.append({col: row.get(col, 0.0) for col in feature_columns})
        return pd.DataFrame(rows, columns=feature_columns).replace([np.inf, -np.inf], 0.0).fillna(0.0)

    @classmethod
    def _apply_candidate_reranker(cls,
                                  scoring_results: List['ScoringResult'],
                                  config: Config,
                                  candidate_meta_lookup: Optional[Dict[str, Dict[str, Any]]] = None) -> List['ScoringResult']:
        artifact = cls._load_reranker_artifact(config)
        if artifact is None or not scoring_results:
            return scoring_results
        try:
            feature_columns = list(artifact.get('feature_columns') or [])
            if not feature_columns:
                raise ValueError('reranker artifact missing feature_columns')
            features = cls._reranker_feature_frame(
                scoring_results,
                feature_columns,
                candidate_meta_lookup=candidate_meta_lookup,
                group_by=str(getattr(config, 'RERANKER_GROUP_BY', 'compound_id') or 'compound_id'),
            )
            probs: List[np.ndarray] = []
            for model in artifact.get('models') or []:
                probs.append(np.asarray(model.predict_proba(features)[:, 1], dtype=float))
            if not probs:
                raise ValueError('reranker artifact contains no usable models')
            rerank_scores = np.mean(np.vstack(probs), axis=0)
            calibrator = artifact.get('calibrator')
            if calibrator is not None:
                if hasattr(calibrator, 'transform'):
                    rerank_scores = np.asarray(calibrator.transform(rerank_scores), dtype=float)
                elif hasattr(calibrator, 'predict_proba'):
                    rerank_scores = np.asarray(calibrator.predict_proba(rerank_scores.reshape(-1, 1))[:, 1], dtype=float)
            rerank_scores = np.clip(rerank_scores, 0.0, 1.0)

            model_id = str(artifact.get('model_id', '') or Path(str(getattr(config, 'RERANKER_MODEL_PATH', ''))).stem)
            apply_mode = str(getattr(config, 'RERANKER_APPLY_MODE', 'rank_only') or 'rank_only').strip().lower()
            blend_weight = float(np.clip(float(getattr(config, 'RERANKER_BLEND_WEIGHT', 0.50) or 0.50), 0.0, 1.0))
            for result, score in zip(scoring_results, rerank_scores):
                if result.base_final_score is None:
                    result.base_final_score = float(getattr(result, 'final_score', 0.0) or 0.0)
                result.rerank_score = float(score)
                result.rerank_model_id = model_id
                assoc = list(result.associated_seeds or [])
                assoc.append(('rerank_score', f'{float(score):.4f}'))
                assoc.append(('rerank_model_id', model_id))
                result.associated_seeds = assoc
                if apply_mode == 'replace_score':
                    result.final_score = float(score)
                elif apply_mode == 'blend_score':
                    result.final_score = float(np.clip((1.0 - blend_weight) * result.final_score + blend_weight * float(score), 0.0, 1.0))

            if apply_mode == 'rank_only':
                scoring_results.sort(key=lambda x: (
                    float(getattr(x, 'rerank_score', -1.0) if getattr(x, 'rerank_score', None) is not None else -1.0),
                    float(getattr(x, 'final_score', 0.0) or 0.0),
                ), reverse=True)
            else:
                scoring_results.sort(key=lambda x: float(getattr(x, 'final_score', 0.0) or 0.0), reverse=True)
        except Exception as exc:
            msg = f"Candidate reranker skipped: {exc}"
            if bool(getattr(config, 'RERANKER_FAIL_OPEN', True)):
                logger.warning(msg)
                return scoring_results
            raise RuntimeError(msg) from exc
        return scoring_results

    @staticmethod
    def _noisy_or(scores: Iterable[float]) -> float:
        scores_arr = [float(np.clip(s, 0.0, 1.0)) for s in scores if s is not None and np.isfinite(float(s))]
        if not scores_arr:
            return 0.0
        return float(np.clip(1.0 - np.prod([1.0 - s for s in scores_arr]), 0.0, 1.0))

    @staticmethod
    def _neighbor_zero_summary(reason: str = 'disabled') -> Dict[str, Any]:
        return {
            'neighbor_score': 0.0,
            'neighbor_prob_for_fusion': None,
            'neighbor_used_in_fusion': False,
            'neighbor_evidence_mode': str(reason or 'disabled'),
            'top_support_records': [],
            'candidate_support_trace': [],
            'struct_support_count': 0,
            'path_only_support_count': 0,
            'neighbor_group_count': 0,
            'neighbor_redundant_support_count': 0,
        }

    @staticmethod
    def _neighbor_trace_group_key(trace: Dict[str, Any]) -> Tuple[str, str, str, str]:
        def clean(value: Any) -> str:
            return DataLoader._clean_meta_text(value)

        roots_text = clean(trace.get('source_root_ids', ''))
        roots = sorted({part.strip() for part in re.split(r'[;|,]', roots_text) if part.strip()})
        root_key = (
            (roots[0] if roots else '')
            or clean(trace.get('source_root_id', ''))
            or clean(trace.get('source_seed_id', ''))
            or clean(trace.get('seed_cid', ''))
            or 'unknown_root'
        )
        seed_ik14 = (
            DataLoader._normalize_inchikey14_text(trace.get('seed_inchikey14', ''))
            or DataLoader._normalize_inchikey14_text(trace.get('source_seed_id', ''))
            or clean(trace.get('seed_cid', ''))
            or clean(trace.get('source_seed_id', ''))
            or 'unknown_seed'
        )
        seed_cluster = clean(trace.get('seed_cluster', '')) or seed_ik14 or root_key
        pathway_branch = (
            clean(trace.get('pathway_branch', ''))
            or clean(trace.get('pathway_anchor_seed_cid', ''))
            or clean(trace.get('bridge_id', ''))
            or clean(trace.get('edge_type', ''))
            or clean(trace.get('support_mode', ''))
            or 'unknown_branch'
        )
        return root_key, seed_ik14, seed_cluster, pathway_branch

    @staticmethod
    def _deduplicate_neighbor_traces(
        traces: Iterable[Dict[str, Any]],
        config: Config,
        score_key: str = 'q_j',
    ) -> Tuple[List[Tuple[float, Dict[str, Any]]], int, int]:
        top_k = max(int(getattr(config, 'NEIGHBOR_TOP_K', 3) or 3), 1)
        grouped: Dict[Tuple[str, str, str, str], Tuple[float, Dict[str, Any]]] = {}
        scored_count = 0
        for trace in traces:
            try:
                q_value = MetaboliteIdentifier._clip01(float(trace.get(score_key, 0.0) or 0.0))
            except Exception:
                q_value = 0.0
            if q_value <= 0:
                continue
            scored_count += 1
            group_key = MetaboliteIdentifier._neighbor_trace_group_key(trace)
            trace['neighbor_group_key'] = '|'.join(group_key)
            previous = grouped.get(group_key)
            if previous is None or q_value > previous[0]:
                grouped[group_key] = (q_value, trace)
        top_pairs = sorted(grouped.values(), key=lambda item: item[0], reverse=True)[:top_k]
        return top_pairs, len(grouped), max(0, scored_count - len(grouped))

    @staticmethod
    def _apply_neighbor_evidence_fusion_policy(summary: Dict[str, Any], config: Config) -> Dict[str, Any]:
        policy = str(getattr(config, 'NEIGHBOR_EVIDENCE_FUSION_POLICY', 'default') or 'default').strip().lower()
        if policy in {'', 'default', 'raw', 'any'}:
            return summary
        if policy not in {'direct_primary', 'direct_required_frontier_supplement', 'direct_frontier_cap'}:
            return summary

        traces = list(summary.get('candidate_support_trace') or [])
        top_k = max(int(getattr(config, 'NEIGHBOR_TOP_K', 3) or 3), 1)
        direct_top, direct_group_count, direct_redundant_count = MetaboliteIdentifier._deduplicate_neighbor_traces(
            [trace for trace in traces if str(trace.get('support_mode', '') or '').strip().lower() == 'direct'],
            config,
        )
        frontier_top, frontier_group_count, frontier_redundant_count = MetaboliteIdentifier._deduplicate_neighbor_traces(
            [trace for trace in traces if str(trace.get('support_mode', '') or '').strip().lower() == 'frontier_2hop'],
            config,
        )
        direct_score = MetaboliteIdentifier._noisy_or([score for score, _ in direct_top])
        frontier_score = MetaboliteIdentifier._noisy_or([score for score, _ in frontier_top])
        raw_neighbor_score = MetaboliteIdentifier._clip01(float(summary.get('neighbor_score', 0.0) or 0.0))
        raw_neighbor_prob = summary.get('neighbor_prob_for_fusion')
        try:
            raw_neighbor_prob = MetaboliteIdentifier._clip01(float(raw_neighbor_prob)) if raw_neighbor_prob is not None else None
        except Exception:
            raw_neighbor_prob = None

        adjusted = dict(summary)
        adjusted['neighbor_score_raw'] = raw_neighbor_score
        adjusted['neighbor_prob_for_fusion_raw'] = raw_neighbor_prob
        adjusted['neighbor_score_direct'] = MetaboliteIdentifier._clip01(direct_score)
        adjusted['neighbor_score_frontier'] = MetaboliteIdentifier._clip01(frontier_score)
        adjusted['neighbor_fusion_policy'] = policy
        adjusted['neighbor_group_count'] = int(direct_group_count + frontier_group_count)
        adjusted['neighbor_redundant_support_count'] = int(direct_redundant_count + frontier_redundant_count)

        frontier_cap = MetaboliteIdentifier._clip01(float(getattr(config, 'NEIGHBOR_FRONTIER_SUPPLEMENT_CAP', 0.05) or 0.0))
        no_direct_cap = MetaboliteIdentifier._clip01(float(getattr(config, 'NEIGHBOR_FRONTIER_NO_DIRECT_CAP', 0.0) or 0.0))

        if direct_score > 0:
            frontier_supplement = min(frontier_score, frontier_cap)
            limited_score = MetaboliteIdentifier._noisy_or([direct_score, frontier_supplement])
            top_records = [trace for _, trace in direct_top]
            remaining = max(top_k - len(top_records), 0)
            if frontier_supplement > 0 and remaining > 0:
                top_records.extend([trace for _, trace in frontier_top[:remaining]])
            adjusted['neighbor_score'] = MetaboliteIdentifier._clip01(limited_score)
            adjusted['neighbor_prob_for_fusion'] = MetaboliteIdentifier._clip01(limited_score)
            adjusted['neighbor_used_in_fusion'] = True
            adjusted['neighbor_evidence_mode'] = 'direct_primary'
            adjusted['top_support_records'] = top_records
            adjusted['neighbor_frontier_supplement'] = MetaboliteIdentifier._clip01(frontier_supplement)
            return adjusted

        if frontier_score > 0 and no_direct_cap > 0:
            limited_score = min(frontier_score, no_direct_cap)
            adjusted['neighbor_score'] = MetaboliteIdentifier._clip01(limited_score)
            adjusted['neighbor_prob_for_fusion'] = MetaboliteIdentifier._clip01(limited_score)
            adjusted['neighbor_used_in_fusion'] = True
            adjusted['neighbor_evidence_mode'] = 'frontier_capped_no_direct'
            adjusted['top_support_records'] = [trace for _, trace in frontier_top]
            adjusted['neighbor_frontier_supplement'] = MetaboliteIdentifier._clip01(limited_score)
            return adjusted

        adjusted['neighbor_score'] = 0.0
        adjusted['neighbor_prob_for_fusion'] = None
        adjusted['neighbor_used_in_fusion'] = False
        adjusted['neighbor_evidence_mode'] = 'no_direct_suppressed'
        adjusted['neighbor_frontier_supplement'] = 0.0
        return adjusted

    @staticmethod
    def _combined_structural_compatibility(similarity_calc: 'SimilarityCalculator',
                                           candidate_smiles: str,
                                           seed_smiles: str,
                                           config: Config) -> Dict[str, Any]:
        full_sim = similarity_calc.calculate_structural_similarity_optional(
            candidate_smiles,
            seed_smiles,
        )
        mcs_ratio = similarity_calc.calculate_mcs_substructure_ratio_optional(
            candidate_smiles,
            seed_smiles,
            timeout=int(getattr(config, 'NEIGHBOR_MCS_TIMEOUT', 0) or 0),
            min_atoms=int(getattr(config, 'NEIGHBOR_MCS_MIN_ATOMS', 3) or 3),
            cache_enabled=bool(getattr(config, 'NEIGHBOR_MCS_CACHE_ENABLED', True)),
            max_progress_steps=int(getattr(config, 'NEIGHBOR_MCS_MAX_PROGRESS_STEPS', 20000) or 0),
        )

        components: List[float] = []
        weights: List[float] = []
        try:
            w_full = max(0.0, float(getattr(config, 'NEIGHBOR_STRUCT_FULL_WEIGHT', 0.50) or 0.0))
        except Exception:
            w_full = 0.50
        try:
            w_mcs = max(0.0, float(getattr(config, 'NEIGHBOR_STRUCT_MCS_WEIGHT', 0.50) or 0.0))
        except Exception:
            w_mcs = 0.50

        if full_sim is not None:
            components.append(MetaboliteIdentifier._clip01(float(full_sim)))
            weights.append(w_full)
        if mcs_ratio is not None:
            components.append(MetaboliteIdentifier._clip01(float(mcs_ratio)))
            weights.append(w_mcs)

        if not components or sum(weights) <= 0:
            combined = None
        else:
            combined = sum(v * w for v, w in zip(components, weights)) / sum(weights)
            combined = MetaboliteIdentifier._clip01(float(combined))

        return {
            'combined_struct': combined,
            'full_struct_sim': None if full_sim is None else MetaboliteIdentifier._clip01(float(full_sim)),
            'mcs_substructure_ratio': None if mcs_ratio is None else MetaboliteIdentifier._clip01(float(mcs_ratio)),
        }

    @staticmethod
    def _combine_neighbor_link_evidence(edge_evidence: float,
                                        compat_score: float,
                                        seed_confidence: float,
                                        config: Config,
                                        *,
                                        gamma_attr: str = 'NEIGHBOR_LINK_GAMMA') -> float:
        edge = MetaboliteIdentifier._clip01(float(edge_evidence or 0.0))
        compat = MetaboliteIdentifier._clip01(float(compat_score or 0.0))
        seed_conf = MetaboliteIdentifier._clip01(float(seed_confidence or 0.0))

        if edge <= 0 or compat <= 0 or seed_conf <= 0:
            return 0.0

        try:
            min_edge = max(0.0, float(getattr(config, 'NEIGHBOR_MIN_EDGE_EVIDENCE_FOR_FUSION', 0.0) or 0.0))
        except Exception:
            min_edge = 0.0
        try:
            min_compat = max(0.0, float(getattr(config, 'NEIGHBOR_MIN_BIO_COMPAT_FOR_FUSION', 0.0) or 0.0))
        except Exception:
            min_compat = 0.0
        if edge < min_edge or compat < min_compat:
            return 0.0

        mode = str(getattr(config, 'NEIGHBOR_LINK_FUSION_MODE', 'geomean_power') or 'geomean_power').strip().lower()
        if mode == 'product':
            link_score = edge * compat
        elif mode == 'geomean':
            link_score = np.sqrt(edge * compat)
        else:
            try:
                gamma = float(getattr(config, gamma_attr, 1.5) or 1.5)
            except Exception:
                gamma = 1.5
            gamma = max(gamma, 0.1)
            link_score = float(np.sqrt(edge * compat)) ** gamma

        return MetaboliteIdentifier._clip01(float(link_score) * seed_conf)

    @staticmethod
    def _aggregate_neighbor_supports(seed_infos: List[Tuple[SupportRecord, str, str, float, float]],
                                     similarity_calc: 'SimilarityCalculator',
                                     candidate_smiles: str,
                                     seed_distance_map: Dict[str, int],
                                     config: Config) -> Dict[str, Any]:
        candidate_support_trace: List[Dict[str, Any]] = []
        struct_support_pairs: List[Tuple[float, Dict[str, Any]]] = []
        path_only_pairs: List[Tuple[float, Dict[str, Any]]] = []

        if not seed_distance_map:
            return MetaboliteIdentifier._neighbor_zero_summary('no_pathway_candidate')

        alpha = float(np.clip(config.NEIGHBOR_STRUCT_WEIGHT, 0.0, 1.0))
        struct_mode = str(getattr(config, 'NEIGHBOR_STRUCT_MODE', 'combined') or 'combined').strip().lower()
        link_mode = str(getattr(config, 'NEIGHBOR_LINK_FUSION_MODE', 'geomean_power') or 'geomean_power').strip().lower()
        for support, seed_cid, seed_smiles, edge_evidence, seed_conf in seed_infos:
            if seed_cid not in seed_distance_map:
                continue
            seed_distance = seed_distance_map.get(seed_cid, config.PATHWAY_MAX_DISTANCE + 1)
            path_sim = MetaboliteIdentifier._clip01(
                MetaboliteIdentifier._path_similarity(seed_distance, config.NEIGHBOR_PATH_DECAY_LAMBDA)
            )
            if struct_mode == 'legacy':
                struct_sim_opt = similarity_calc.calculate_structural_similarity_optional(candidate_smiles, seed_smiles)
                struct_detail = {
                    'combined_struct': None if struct_sim_opt is None else MetaboliteIdentifier._clip01(float(struct_sim_opt)),
                    'full_struct_sim': None if struct_sim_opt is None else MetaboliteIdentifier._clip01(float(struct_sim_opt)),
                    'mcs_substructure_ratio': None,
                }
            else:
                struct_detail = MetaboliteIdentifier._combined_structural_compatibility(
                    similarity_calc=similarity_calc,
                    candidate_smiles=candidate_smiles,
                    seed_smiles=seed_smiles,
                    config=config,
                )
            struct_sim = struct_detail.get('combined_struct')
            struct_available = struct_sim is not None

            if struct_available:
                p_bio = float(
                    (max(struct_sim, config.FUSION_EPS) ** alpha) *
                    (max(path_sim, config.FUSION_EPS) ** (1.0 - alpha))
                )
                q_effective = MetaboliteIdentifier._combine_neighbor_link_evidence(
                    edge_evidence=edge_evidence,
                    compat_score=p_bio,
                    seed_confidence=seed_conf,
                    config=config,
                    gamma_attr='NEIGHBOR_LINK_GAMMA',
                )
            else:
                p_bio = None
                q_effective = 0.0

            q_path_only = MetaboliteIdentifier._combine_neighbor_link_evidence(
                edge_evidence=edge_evidence,
                compat_score=path_sim,
                seed_confidence=seed_conf,
                config=config,
                gamma_attr='NEIGHBOR_PATH_ONLY_GAMMA',
            )

            trace = support.to_dict()
            trace.update(struct_detail)
            trace.update({
                'candidate_cid': '',
                'seed_cid': seed_cid,
                'seed_inchikey14': support.seed_inchikey14,
                'seed_cluster': support.seed_cluster,
                'pathway_branch': support.pathway_branch or support.pathway_anchor_seed_cid or seed_cid,
                'struct_sim': struct_sim,
                'struct_sim_available': bool(struct_available),
                'path_sim': path_sim,
                'bio_compat': p_bio,
                'edge_evidence_norm': edge_evidence,
                'seed_confidence': seed_conf,
                'q_j': MetaboliteIdentifier._clip01(q_effective) if q_effective > 0 else 0.0,
                'q_path_only': MetaboliteIdentifier._clip01(q_path_only) if q_path_only > 0 else 0.0,
                'neighbor_support_mode': 'struct_path' if struct_available else 'path_only',
                'neighbor_struct_mode': struct_mode,
                'neighbor_link_fusion_mode': link_mode,
                'neighbor_link_gamma': float(getattr(config, 'NEIGHBOR_LINK_GAMMA', 1.5) or 1.5),
                'neighbor_path_only_gamma': float(getattr(config, 'NEIGHBOR_PATH_ONLY_GAMMA', 2.0) or 2.0),
            })
            if trace.get('source_root_ids', '') == '':
                trace['source_root_ids'] = ';'.join(sorted(set(support.source_root_ids)))
            candidate_support_trace.append(trace)

            if q_effective > 0:
                struct_support_pairs.append((MetaboliteIdentifier._clip01(q_effective), trace))
            if q_path_only > 0:
                path_only_pairs.append((MetaboliteIdentifier._clip01(q_path_only), trace))

        if struct_support_pairs:
            top_pairs, neighbor_group_count, redundant_count = MetaboliteIdentifier._deduplicate_neighbor_traces(
                [trace for _, trace in struct_support_pairs],
                config,
            )
            neighbor_score = MetaboliteIdentifier._noisy_or([score for score, _ in top_pairs])
            top_records = [trace for _, trace in top_pairs]
            return MetaboliteIdentifier._apply_neighbor_evidence_fusion_policy({
                'neighbor_score': MetaboliteIdentifier._clip01(neighbor_score),
                'neighbor_prob_for_fusion': MetaboliteIdentifier._clip01(neighbor_score),
                'neighbor_used_in_fusion': True,
                'neighbor_evidence_mode': 'struct_path',
                'top_support_records': top_records,
                'candidate_support_trace': candidate_support_trace,
                'struct_support_count': len(struct_support_pairs),
                'path_only_support_count': len(path_only_pairs),
                'neighbor_group_count': int(neighbor_group_count),
                'neighbor_redundant_support_count': int(redundant_count),
            }, config)

        top_pairs, neighbor_group_count, redundant_count = MetaboliteIdentifier._deduplicate_neighbor_traces(
            [trace for _, trace in path_only_pairs],
            config,
            score_key='q_path_only',
        )
        path_only_score = MetaboliteIdentifier._noisy_or([score for score, _ in top_pairs])
        top_records = [trace for _, trace in top_pairs]
        return MetaboliteIdentifier._apply_neighbor_evidence_fusion_policy({
            'neighbor_score': MetaboliteIdentifier._clip01(path_only_score),
            'neighbor_prob_for_fusion': None,
            'neighbor_used_in_fusion': False,
            'neighbor_evidence_mode': 'path_only' if top_pairs else 'disabled',
            'top_support_records': top_records,
            'candidate_support_trace': candidate_support_trace,
            'struct_support_count': 0,
            'path_only_support_count': len(path_only_pairs),
            'neighbor_group_count': int(neighbor_group_count),
            'neighbor_redundant_support_count': int(redundant_count),
        }, config)

    @staticmethod
    def _best_adduct_match(exact_mass: float,
                           observed_mz: float,
                           sigma_ppm: float,
                           ppm_ceiling: float,
                           adducts: Tuple[Tuple[Any, ...], ...],
                           score_mode: str = 'gaussian',
                           config: Optional[Config] = None) -> Tuple[float, Optional[float], Optional[str], Optional[float]]:
        exact = MetaboliteIdentifier._coerce_positive_finite_float(exact_mass)
        observed = MetaboliteIdentifier._coerce_positive_finite_float(observed_mz)
        if exact is None or observed is None:
            return 0.0, None, None, None
        best_prob = 0.0
        best_tie_value = -1.0
        best_pred_mz = None
        best_adduct = None
        best_ppm = None
        adduct_prior_mode = MetaboliteIdentifier._adduct_prior_mode(config) if config is not None else 'none'
        try:
            sigma_ppm_value = float(sigma_ppm)
        except Exception:
            sigma_ppm_value = 1e-6
        if not np.isfinite(sigma_ppm_value) or sigma_ppm_value <= 0:
            sigma_ppm_value = 1e-6
        try:
            ppm_ceiling_value = float(ppm_ceiling)
        except Exception:
            ppm_ceiling_value = float('inf')
        if not np.isfinite(ppm_ceiling_value) or ppm_ceiling_value <= 0:
            ppm_ceiling_value = float('inf')
        for adduct_spec in MetaboliteIdentifier._get_adduct_specs(adducts):
            pred_mz = MetaboliteIdentifier._predict_adduct_precursor_mz(exact, adduct_spec)
            if pred_mz is None:
                continue
            try:
                prior = float(adduct_spec.get('prior', 1.0) or 1.0)
            except Exception:
                prior = 1.0
            if not np.isfinite(prior) or prior <= 0:
                continue
            ppm = abs(observed - pred_mz) / pred_mz * 1e6
            if not np.isfinite(ppm) or ppm > ppm_ceiling_value:
                continue
            base_prob = MetaboliteIdentifier._ms1_mass_accuracy_score_from_ppm(
                ppm,
                sigma_ppm=sigma_ppm_value,
                ppm_ceiling=ppm_ceiling_value,
                score_mode=score_mode,
            )
            prior_factor = MetaboliteIdentifier._adduct_prior_score_factor(prior, config) if config is not None else 1.0
            prob = float(base_prob) * float(prior_factor)
            if not np.isfinite(prob):
                continue
            tie_value = float(prior) if adduct_prior_mode == 'tie_break' else 0.0
            if prob > best_prob or (prob == best_prob and tie_value > best_tie_value):
                best_prob = prob
                best_tie_value = tie_value
                best_pred_mz = pred_mz
                best_adduct = str(adduct_spec.get('name', ''))
                best_ppm = ppm
        return float(np.clip(best_prob, 0.0, 1.0)), best_pred_mz, best_adduct, best_ppm

    @staticmethod
    def _best_library_precursor_match(lib_precursor_mz: Optional[float],
                                      observed_mz: float,
                                      sigma_ppm: float,
                                      ppm_ceiling: float,
                                      score_mode: str = 'gaussian') -> Tuple[float, Optional[float], Optional[str], Optional[float]]:
        observed = MetaboliteIdentifier._coerce_positive_finite_float(observed_mz)
        pred_mz = MetaboliteIdentifier._coerce_positive_finite_float(lib_precursor_mz)
        if observed is None or pred_mz is None:
            return 0.0, None, None, None
        try:
            sigma_ppm_value = float(sigma_ppm)
        except Exception:
            sigma_ppm_value = 1e-6
        if not np.isfinite(sigma_ppm_value) or sigma_ppm_value <= 0:
            sigma_ppm_value = 1e-6
        try:
            ppm_ceiling_value = float(ppm_ceiling)
        except Exception:
            ppm_ceiling_value = float('inf')
        if not np.isfinite(ppm_ceiling_value) or ppm_ceiling_value <= 0:
            ppm_ceiling_value = float('inf')
        ppm = abs(observed - pred_mz) / pred_mz * 1e6
        if not np.isfinite(ppm) or ppm > ppm_ceiling_value:
            return 0.0, None, None, None
        if str(score_mode).strip().lower() == 'linear':
            prob = max(0.0, 1.0 - (ppm / ppm_ceiling_value))
        else:
            prob = np.exp(-0.5 * (ppm / sigma_ppm_value) ** 2)
        if not np.isfinite(prob):
            return 0.0, None, None, None
        return float(np.clip(prob, 0.0, 1.0)), pred_mz, 'library_precursor_mz', float(ppm)

    @staticmethod
    def _apply_rt_calibration(predicted_rt: Optional[float], config: Config) -> Optional[float]:
        if predicted_rt is None:
            return None
        try:
            rt = float(predicted_rt)
        except Exception:
            return None
        if not np.isfinite(rt) or rt <= 0:
            return None

        if not getattr(config, 'RT_CALIBRATION_ENABLED', True):
            return rt

        slope = float(getattr(config, 'RT_CALIBRATION_SLOPE', 1.0))
        intercept = float(getattr(config, 'RT_CALIBRATION_INTERCEPT', 0.0))
        rt_cal = intercept + slope * rt

        if not np.isfinite(rt_cal) or rt_cal <= 0:
            return None
        return float(rt_cal)

    @staticmethod
    def _evaluate_rt_gate(query_rt: Optional[float],
                          predicted_rt_raw: Optional[float],
                          sigma_rt: float,
                          config: Config) -> Dict[str, Any]:
        try:
            qrt = float(query_rt) if query_rt is not None else None
        except Exception:
            qrt = None

        try:
            prt_raw = float(predicted_rt_raw) if predicted_rt_raw is not None else None
        except Exception:
            prt_raw = None

        prt_cal = MetaboliteIdentifier._apply_rt_calibration(prt_raw, config)

        delta_rt_raw = None
        if qrt is not None and prt_raw is not None and qrt > 0 and prt_raw > 0:
            delta_rt_raw = float(qrt - prt_raw)

        if qrt is None or qrt <= 0 or prt_cal is None:
            return {
                'rt_prob': None,
                'rt_score': 0.0,
                'candidate_rt_raw': prt_raw,
                'candidate_rt_calibrated': prt_cal,
                'delta_rt_raw': delta_rt_raw,
                'delta_rt': None,
                'abs_delta_rt': None,
                'rt_gate_status': 'rt_missing',
                'rt_gate_factor': float(getattr(config, 'RT_MISSING_GATE_FACTOR', 1.0)),
                'rt_confidence_cap': 'medium',
            }

        delta_rt = float(qrt - prt_cal)
        abs_delta_rt = abs(delta_rt)

        rt_score_mode = str(getattr(config, 'RT_SCORE_MODE', 'gaussian') or 'gaussian').strip().lower()
        if rt_score_mode == 'linear':
            rt_prob = SimilarityCalculator.calculate_rt_linear_similarity(
                qrt, prt_cal, float(getattr(config, 'RT_LINEAR_TOLERANCE', getattr(config, 'RT_TOLERANCE', 2.0)))
            )
        else:
            rt_prob = SimilarityCalculator.calculate_rt_similarity(
                qrt, prt_cal, sigma_rt
            )
        rt_score = 0.0 if rt_prob is None else float(np.clip(rt_prob, 0.0, 1.0))

        if not getattr(config, 'RT_GATE_ENABLED', True):
            return {
                'rt_prob': rt_prob,
                'rt_score': rt_score,
                'candidate_rt_raw': prt_raw,
                'candidate_rt_calibrated': prt_cal,
                'delta_rt_raw': delta_rt_raw,
                'delta_rt': delta_rt,
                'abs_delta_rt': abs_delta_rt,
                'rt_gate_status': 'gate_disabled',
                'rt_gate_factor': 1.0,
                'rt_confidence_cap': 'high',
            }

        soft_gate = float(getattr(config, 'RT_GATE_SOFT', 0.50))
        hard_gate = float(getattr(config, 'RT_GATE_HARD', 0.80))
        kill_gate = float(getattr(config, 'RT_GATE_KILL', 1.20))

        if abs_delta_rt <= soft_gate:
            status = 'pass'
            factor = 1.0
            cap = 'high'
        elif abs_delta_rt <= hard_gate:
            status = 'soft_penalty'
            factor = float(getattr(config, 'RT_SOFT_GATE_FACTOR', 0.60))
            cap = 'medium'
        elif abs_delta_rt <= kill_gate:
            status = 'borderline'
            factor = float(getattr(config, 'RT_BORDERLINE_GATE_FACTOR', 0.20))
            cap = 'low'
        else:
            status = 'reject_hard'
            factor = 0.0 if getattr(config, 'RT_REJECT_ABOVE_KILL', True) else float(getattr(config, 'RT_BORDERLINE_GATE_FACTOR', 0.20))
            cap = 'reject'

        return {
            'rt_prob': rt_prob,
            'rt_score': rt_score,
            'candidate_rt_raw': prt_raw,
            'candidate_rt_calibrated': prt_cal,
            'delta_rt_raw': delta_rt_raw,
            'delta_rt': delta_rt,
            'abs_delta_rt': abs_delta_rt,
            'rt_gate_status': status,
            'rt_gate_factor': float(np.clip(factor, 0.0, 1.0)),
            'rt_confidence_cap': cap,
        }

    @staticmethod
    def _estimate_score_calibration(seeds: pd.DataFrame,
                                    spectra: Dict[str, SpectrumData],
                                    cid_to_smiles: Dict[str, str],
                                    cid_to_rt: Dict[str, float],
                                    config: Config) -> Dict[str, float]:
        ppm_errors: List[float] = []
        rt_residuals: List[float] = []

        def _seed_lookup_keys(row: pd.Series) -> List[str]:
            keys: List[str] = []
            seen: Set[str] = set()

            def add(value: Any) -> None:
                raw = DataLoader._clean_meta_text(value)
                if not raw:
                    return
                candidates = [
                    DataLoader._normalize_pmd_compound_id_text(raw),
                    DataLoader._normalize_inchikey_text(raw),
                    DataLoader._normalize_inchikey14_text(raw),
                    DataLoader._normalize_pubchem_cid_text(raw),
                    DataLoader._normalize_lib_id(raw),
                    raw,
                ]
                for candidate in candidates:
                    cleaned = DataLoader._clean_meta_text(candidate)
                    if cleaned and cleaned not in seen:
                        keys.append(cleaned)
                        seen.add(cleaned)

            for col in [
                DataLoader.PMD_COMPOUND_ID_COLUMN,
                'annotation_pmd_compound_id',
                'annotation_primary_id',
                'internal_id',
                'PMS_ID',
                'pms_id',
                'PubChem CID',
                'pubchem_cid',
                'inchikey',
                'inchikey14',
            ]:
                if col in seeds.columns:
                    add(row.get(col, ''))
            add(DataLoader.seed_row_to_chemical_id(row, prefer_pmd=True))
            add(DataLoader.seed_row_to_chemical_id(row, prefer_pmd=False))
            return keys

        for _, row in seeds.iterrows():
            signal_id = str(row.get('compound_id', '')).strip()
            if not signal_id or signal_id not in spectra:
                continue
            lookup_keys = _seed_lookup_keys(row)
            smiles_key = next((key for key in lookup_keys if key in cid_to_smiles and cid_to_smiles.get(key)), '')
            rt_key = next((key for key in lookup_keys if key in cid_to_rt and cid_to_rt.get(key) is not None), '')
            if smiles_key:
                smiles = cid_to_smiles.get(smiles_key)
                mol = Chem.MolFromSmiles(smiles) if smiles else None
                exact_mass = None
                if mol is not None:
                    try:
                        exact_mass = float(AllChem.CalcExactMolWt(mol))
                    except Exception:
                        pass
                    if exact_mass is not None:
                        obs_mz = float(spectra[signal_id].precursor_mz)
                        ppm_candidates = []
                        for adduct_spec in MetaboliteIdentifier._get_adduct_specs(config.ADDUCTS):
                            pred_mz = MetaboliteIdentifier._predict_adduct_precursor_mz(exact_mass, adduct_spec)
                            if pred_mz is not None:
                                ppm_candidates.append(abs(obs_mz - pred_mz) / pred_mz * 1e6)
                        if ppm_candidates:
                            ppm_errors.append(float(min(ppm_candidates)))
            pred_rt = cid_to_rt.get(rt_key) if rt_key else None
            obs_rt = float(spectra[signal_id].rt)
            pred_rt_cal = MetaboliteIdentifier._apply_rt_calibration(pred_rt, config)
            if pred_rt_cal is not None and obs_rt > 0 and float(pred_rt_cal) > 0:
                rt_residuals.append(obs_rt - float(pred_rt_cal))

        sigma_ppm = MetaboliteIdentifier._robust_sigma(
            ppm_errors,
            default=float(config.MZ_SIGMA_PPM_FALLBACK),
            min_value=1.0
        )
        sigma_rt = MetaboliteIdentifier._robust_sigma(
            rt_residuals,
            default=float(config.RT_SIGMA_FALLBACK),
            min_value=float(config.RT_SIGMA_MIN)
        )
        return {
            'sigma_ppm': sigma_ppm,
            'sigma_rt': sigma_rt,
            'n_seed_ppm': len(ppm_errors),
            'n_seed_rt': len(rt_residuals),
        }

    @staticmethod
    def _build_seed_confidence_map(seeds: pd.DataFrame) -> Dict[str, float]:
        conf_map: Dict[str, float] = {}
        if 'compound_id' not in seeds.columns:
            return conf_map
        score_col = None
        for cand in ['seed_confidence', 'final_score', 'score']:
            if cand in seeds.columns:
                score_col = cand
                break
        for _, row in seeds.iterrows():
            signal_id = str(row.get('compound_id', '')).strip()
            if not signal_id:
                continue
            if score_col is None or pd.isna(row.get(score_col)):
                conf_map[signal_id] = 1.0
            else:
                conf_map[signal_id] = float(np.clip(float(row.get(score_col)), 0.0, 1.0))
        return conf_map

    @staticmethod
    def _chunk_list(items: List[str], chunk_size: int) -> List[List[str]]:
        chunk_size = max(int(chunk_size), 1)
        return [items[i:i + chunk_size] for i in range(0, len(items), chunk_size)]

    @staticmethod
    def _build_signal_neighbors(network_df: pd.DataFrame) -> Dict[str, List[Tuple[str, float, str, int]]]:
        signal_neighbors: Dict[str, List[Tuple[str, float, str, int]]] = defaultdict(list)
        required_cols = {'signal_a', 'signal_b', 'edge_score', 'network_type', 'n_matched_peaks'}
        if not required_cols.issubset(set(network_df.columns)):
            return signal_neighbors
        for a, b, score, edge_type, nmatch in network_df[['signal_a', 'signal_b', 'edge_score', 'network_type', 'n_matched_peaks']].itertuples(index=False):
            sa = str(a)
            sb = str(b)
            et = str(edge_type)
            s = float(score) if pd.notna(score) else 0.0
            nm = int(nmatch) if pd.notna(nmatch) else 0
            signal_neighbors[sa].append((sb, s, et, nm))
            signal_neighbors[sb].append((sa, s, et, nm))
        return signal_neighbors

    @staticmethod
    def _build_frontier_twohop_supports(signal_neighbors: Dict[str, List[Tuple[str, float, str, int]]],
                                        frontier_seed_ids: Iterable[str],
                                        current_seed_ids: Set[str],
                                        unknown_set: Set[str],
                                        config: Config,
                                        seed_iteration_map: Optional[Dict[str, int]] = None,
                                        seed_depth_map: Optional[Dict[str, int]] = None,
                                        seed_root_ids_map: Optional[Dict[str, Set[str]]] = None,
                                        seed_id_to_cid: Optional[Dict[str, str]] = None,
                                        seed_id_to_inchikey14: Optional[Dict[str, str]] = None,
                                        seed_id_to_cluster: Optional[Dict[str, str]] = None,
                                        iteration: int = 0) -> Dict[str, List[SupportRecord]]:
        frontier_twohop_supports: Dict[str, List[SupportRecord]] = defaultdict(list)
        # ``_process_unknown_chunk`` immediately collapses active supports to
        # the highest-scoring record per source_seed_id.  Traverse with only a
        # lightweight best-path tuple per (unknown, seed), then materialize the
        # retained SupportRecords once after the graph walk.  Dense frontiers
        # therefore avoid repeated dataclass/root allocation and GC pressure.
        # Tuple fields: combined, bridge_id, bridge_edge_type, matched_peaks,
        # first_hop_score_norm, second_hop_score_norm.
        best_paths_by_unknown_seed: Dict[
            str, Dict[str, Tuple[float, str, str, int, float, float]]
        ] = defaultdict(dict)
        frontier_seed_ids = [str(x) for x in frontier_seed_ids if str(x)]
        if not frontier_seed_ids:
            return frontier_twohop_supports

        seed_iteration_map = dict(seed_iteration_map or {})
        seed_depth_map = dict(seed_depth_map or {})
        seed_root_ids_map = {str(k): set(v) for k, v in (seed_root_ids_map or {}).items()}
        seed_id_to_cid = dict(seed_id_to_cid or {})
        seed_id_to_inchikey14 = dict(seed_id_to_inchikey14 or {})
        seed_id_to_cluster = dict(seed_id_to_cluster or {})

        frontier_penalty = float(np.clip(getattr(config, 'FRONTIER_2HOP_PENALTY', 0.75), 0.0, 1.0))
        corr_threshold = max(config.CORRELATION_NETWORK_MIN_ABS_SCORE, config.NEIGHBOR_CORR_THRESHOLD)

        for frontier_seed in frontier_seed_ids:
            if frontier_seed not in signal_neighbors:
                continue
            bridge_best: Dict[str, float] = {}
            for bridge_id, s1, et1, n1 in signal_neighbors.get(frontier_seed, []):
                bridge_id = str(bridge_id)
                if bridge_id in current_seed_ids:
                    continue
                e1 = MetaboliteIdentifier._normalize_network_edge(
                    edge_score=s1,
                    edge_type=et1,
                    n_matched_peaks=n1,
                    dp_threshold=config.SIMILARITY_NETWORK_MIN_DP,
                    corr_threshold=corr_threshold,
                    matched_peak_target=config.NEIGHBOR_MATCHED_PEAK_TARGET
                )
                if e1 <= 0:
                    continue
                prev_score = bridge_best.get(bridge_id, 0.0)
                if e1 > prev_score:
                    bridge_best[bridge_id] = e1

            for bridge_id, e1 in bridge_best.items():
                for unknown_id, s2, et2, n2 in signal_neighbors.get(bridge_id, []):
                    unknown_id = str(unknown_id)
                    if unknown_id not in unknown_set:
                        continue
                    if unknown_id in current_seed_ids:
                        continue
                    if unknown_id == frontier_seed:
                        continue
                    e2 = MetaboliteIdentifier._normalize_network_edge(
                        edge_score=s2,
                        edge_type=et2,
                        n_matched_peaks=n2,
                        dp_threshold=config.SIMILARITY_NETWORK_MIN_DP,
                        corr_threshold=corr_threshold,
                        matched_peak_target=config.NEIGHBOR_MATCHED_PEAK_TARGET
                    )
                    if e2 <= 0:
                        continue
                    combined = float(np.sqrt(e1 * e2) * frontier_penalty)
                    if combined <= 0:
                        continue
                    paths_for_unknown = best_paths_by_unknown_seed[unknown_id]
                    previous_path = paths_for_unknown.get(frontier_seed)
                    # Match the downstream strict-`>` reducer exactly: equal
                    # scores retain the first encountered bridge and dict slot.
                    if previous_path is not None and not combined > previous_path[0]:
                        continue
                    paths_for_unknown[frontier_seed] = (
                        combined,
                        str(bridge_id),
                        str(et2),
                        int(n2),
                        float(e1),
                        float(e2),
                    )

        root_ids_by_seed: Dict[str, Tuple[str, ...]] = {}
        # Pop one unknown at a time so lightweight tuples are released while
        # their final SupportRecords are being materialized.
        for unknown_id in list(best_paths_by_unknown_seed):
            paths_for_unknown = best_paths_by_unknown_seed.pop(unknown_id)
            for frontier_seed, path in paths_for_unknown.items():
                combined, bridge_id, bridge_edge_type, n2, e1, e2 = path
                roots = root_ids_by_seed.get(frontier_seed)
                if roots is None:
                    roots = tuple(sorted(seed_root_ids_map.get(frontier_seed, {frontier_seed})))
                    root_ids_by_seed[frontier_seed] = roots
                frontier_twohop_supports[unknown_id].append(
                    SupportRecord(
                        unknown_id=unknown_id,
                        source_seed_id=frontier_seed,
                        source_seed_iteration=int(seed_iteration_map.get(frontier_seed, 0)),
                        source_seed_depth=int(seed_depth_map.get(frontier_seed, 0)),
                        source_root_ids=roots,
                        seed_inchikey14=seed_id_to_inchikey14.get(frontier_seed, ''),
                        seed_cluster=seed_id_to_cluster.get(frontier_seed, '') or ';'.join(roots) or frontier_seed,
                        pathway_branch=str(seed_id_to_cid.get(frontier_seed, '')) if frontier_seed in seed_id_to_cid else str(frontier_seed),
                        support_mode='frontier_2hop',
                        support_hop=2,
                        bridge_id=bridge_id,
                        bridge_edge_type=bridge_edge_type,
                        edge_type='frontier_2hop',
                        edge_score_raw=combined,
                        edge_score_norm=combined,
                        matched_peaks=int(max(int(n2), 1)),
                        first_hop_score_norm=e1,
                        second_hop_score_norm=e2,
                        frontier_penalty=float(frontier_penalty),
                        frontier_combined_support=combined,
                        pathway_anchor_seed_cid=str(seed_id_to_cid.get(frontier_seed, '')) if frontier_seed in seed_id_to_cid else None,
                        active_iteration=iteration,
                    )
                )

        return frontier_twohop_supports

    @staticmethod
    def _precompute_seed_path_cache(pathway_graph: nx.DiGraph,
                                    seed_cids: Iterable[str],
                                    depth: int,
                                    max_intermediate_degree: int = 0,
                                    max_candidates_per_seed: int = 0) -> Dict[str, Dict[str, int]]:
        depth = max(int(depth), 0)
        max_intermediate_degree = max(int(max_intermediate_degree or 0), 0)
        max_candidates_per_seed = max(int(max_candidates_per_seed or 0), 0)
        seed_path_cache: Dict[str, Dict[str, int]] = {}
        if depth <= 0:
            return seed_path_cache
        try:
            undirected_graph = pathway_graph.to_undirected(as_view=True)
        except TypeError:
            undirected_graph = pathway_graph.to_undirected()
        except Exception:
            undirected_graph = pathway_graph
        for seed_cid in tqdm(
            sorted(set(str(x) for x in seed_cids if x)),
            desc="Precomputing seed pathway neighborhoods",
        ):
            if not undirected_graph.has_node(seed_cid):
                continue
            if max_intermediate_degree > 0:
                try:
                    lengths = {seed_cid: 0}
                    queue = [seed_cid]
                    while queue:
                        node = queue.pop(0)
                        dist = int(lengths[node])
                        if dist >= depth:
                            continue
                        if dist > 0 and int(undirected_graph.degree(node)) > max_intermediate_degree:
                            continue
                        for neighbor in undirected_graph.neighbors(node):
                            neighbor = str(neighbor)
                            if neighbor not in lengths:
                                lengths[neighbor] = dist + 1
                                if dist + 1 < depth:
                                    queue.append(neighbor)
                except Exception as e:
                    logger.warning(f"Failed to precompute the pathway neighborhood for seed {seed_cid}: {e}")
                    continue
            else:
                try:
                    lengths = nx.single_source_shortest_path_length(undirected_graph, seed_cid, cutoff=depth)
                except Exception as e:
                    logger.warning(f"Failed to precompute the pathway neighborhood for seed {seed_cid}: {e}")
                    continue
            candidate_items = [
                (str(candidate_cid), int(dist))
                for candidate_cid, dist in lengths.items()
                if int(dist) > 0 and str(candidate_cid) != str(seed_cid)
            ]
            if max_candidates_per_seed > 0 and len(candidate_items) > max_candidates_per_seed:
                def _candidate_sort_key(item: Tuple[str, int]) -> Tuple[int, int, str]:
                    candidate_cid, dist = item
                    try:
                        candidate_degree = int(undirected_graph.degree(candidate_cid))
                    except Exception:
                        candidate_degree = 0
                    return int(dist), candidate_degree, str(candidate_cid)

                candidate_items = sorted(candidate_items, key=_candidate_sort_key)[:max_candidates_per_seed]
            seed_path_cache[seed_cid] = {candidate_cid: dist for candidate_cid, dist in candidate_items}
        return seed_path_cache

    @staticmethod
    def _build_candidate_pathway_aliases(candidate_id: Any,
                                         meta: Optional[Dict[str, Any]] = None,
                                         annotation_lookup: Optional[Dict[str, Dict[str, str]]] = None) -> List[str]:
        meta = dict(meta or {})
        raw_candidate = DataLoader._clean_meta_text(candidate_id)
        aliases: List[str] = []
        seen: Set[str] = set()

        def _add(value: Any) -> None:
            raw = DataLoader._clean_meta_text(value)
            if not raw:
                return
            candidates = [
                DataLoader._normalize_pmd_compound_id_text(raw),
                DataLoader._normalize_inchikey14_text(raw),
                DataLoader._normalize_pubchem_cid_text(raw),
                raw,
            ]
            for candidate in candidates:
                cleaned = DataLoader._clean_meta_text(candidate)
                if cleaned and cleaned not in seen:
                    aliases.append(cleaned)
                    seen.add(cleaned)

        _add(meta.get('pmd_compound_id', ''))
        _add(meta.get('inchikey14', ''))
        _add(meta.get('pubchem_cid', ''))

        if annotation_lookup and raw_candidate:
            resolved = DataLoader.resolve_annotation_meta(annotation_lookup, raw_candidate)
            _add(resolved.get('pmd_compound_id', ''))
            _add(resolved.get('inchikey14', ''))
            _add(resolved.get('pubchem_cid', ''))
            _add(resolved.get('internal_id', ''))

        _add(raw_candidate)
        _add(meta.get('candidate_id', ''))
        _add(meta.get('pms_id', ''))
        return aliases

    @staticmethod
    def _collect_candidate_seed_distances(candidate_id: str,
                                          candidate_entry: Optional[Dict[str, Any]],
                                          pathway_neighbors_with_distances: Dict[str, Dict[str, int]]) -> Tuple[Dict[str, int], List[str]]:
        merged: Dict[str, int] = {}
        matched_aliases: List[str] = []
        aliases = []
        if candidate_entry:
            aliases = [str(x) for x in candidate_entry.get('pathway_aliases', []) if str(x).strip()]
        if not aliases:
            aliases = [str(candidate_id)]

        for alias in aliases:
            alias_map = pathway_neighbors_with_distances.get(alias)
            if not alias_map:
                continue
            matched_aliases.append(alias)
            for seed_cid, distance in alias_map.items():
                distance = int(distance)
                prev = merged.get(seed_cid)
                if prev is None or prev > distance:
                    merged[seed_cid] = distance
        return merged, matched_aliases

    @staticmethod
    def _resolve_candidate_exact_mass_for_preload_filter(cid: str,
                                                         cid_to_smiles: Dict[str, str],
                                                         annotation_lookup: Optional[Dict[str, Dict[str, Any]]] = None) -> Optional[float]:
        meta = DataLoader.resolve_annotation_meta(annotation_lookup, cid) if annotation_lookup else {}
        exact_mass = DataLoader._parse_first_float(meta.get('exact_mass', ''))
        if exact_mass is not None:
            return float(exact_mass)
        smiles = cid_to_smiles.get(cid) or DataLoader._clean_meta_text(
            meta.get('smiles', '') or meta.get('canonical_smiles', '')
        )
        if not smiles:
            return None
        try:
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                return None
            return float(AllChem.CalcExactMolWt(mol))
        except Exception:
            return None

    @staticmethod
    def _filter_pathway_hdf5_preload_candidates_by_ms1(unknown_to_pathway_candidate_cids: Dict[str, Set[str]],
                                                       spectra: Dict[str, SpectrumData],
                                                       cid_to_smiles: Dict[str, str],
                                                       annotation_lookup: Optional[Dict[str, Dict[str, Any]]],
                                                       config: Config) -> Tuple[Set[str], Dict[str, Any]]:
        candidate_to_mzs: Dict[str, Set[float]] = defaultdict(set)
        pair_count = 0
        missing_unknown_spectrum_count = 0
        for uid, candidate_cids in unknown_to_pathway_candidate_cids.items():
            spec = spectra.get(str(uid))
            if spec is None:
                missing_unknown_spectrum_count += 1
                continue
            try:
                observed_mz = float(spec.precursor_mz)
            except Exception:
                continue
            if not np.isfinite(observed_mz) or observed_mz <= 0:
                continue
            for candidate_cid in candidate_cids or []:
                cid = str(candidate_cid).strip()
                if not cid:
                    continue
                candidate_to_mzs[cid].add(observed_mz)
                pair_count += 1

        kept: Set[str] = set()
        exact_mass_known_count = 0
        exact_mass_missing_count = 0
        ms1_rejected_count = 0
        sigma_ppm = float(getattr(config, 'MZ_SIGMA_PPM_FALLBACK', 5.0) or 5.0)
        ppm_ceiling = float(getattr(config, 'MS1_PPM_CEILING', 30.0) or 30.0)
        score_mode = str(getattr(config, 'MS1_SCORE_MODE', 'gaussian') or 'gaussian')
        for cid, observed_mzs in candidate_to_mzs.items():
            exact_mass = MetaboliteIdentifier._resolve_candidate_exact_mass_for_preload_filter(
                cid,
                cid_to_smiles,
                annotation_lookup,
            )
            if exact_mass is None:
                exact_mass_missing_count += 1
                kept.add(cid)
                continue
            exact_mass_known_count += 1
            passes_ms1 = False
            for observed_mz in observed_mzs:
                ms1_score, predicted_mz, _best_adduct, _best_ppm = MetaboliteIdentifier._best_adduct_match(
                    exact_mass=float(exact_mass),
                    observed_mz=float(observed_mz),
                    sigma_ppm=sigma_ppm,
                    ppm_ceiling=ppm_ceiling,
                    adducts=config.ADDUCTS,
                    score_mode=score_mode,
                    config=config,
                )
                if predicted_mz is not None and float(ms1_score or 0.0) > 0.0:
                    passes_ms1 = True
                    break
            if passes_ms1:
                kept.add(cid)
            else:
                ms1_rejected_count += 1

        stats = {
            'pathway_pair_count': int(pair_count),
            'pathway_candidate_count': int(len(candidate_to_mzs)),
            'pathway_hdf5_ms1_prefilter_kept_count': int(len(kept)),
            'pathway_hdf5_ms1_prefilter_rejected_count': int(ms1_rejected_count),
            'pathway_hdf5_ms1_prefilter_exact_mass_known_count': int(exact_mass_known_count),
            'pathway_hdf5_ms1_prefilter_exact_mass_missing_count': int(exact_mass_missing_count),
            'pathway_hdf5_ms1_prefilter_missing_unknown_spectrum_count': int(missing_unknown_spectrum_count),
        }
        return kept, stats

    @staticmethod
    def _prepare_pathway_ms1_candidate_index(candidate_cids: Iterable[str],
                                             cid_to_smiles: Dict[str, str],
                                             annotation_lookup: Optional[Dict[str, Dict[str, Any]]],
                                             config: Config,
                                             sigma_ppm: Optional[float] = None) -> Dict[str, Any]:
        """Build the exact mass/adduct index shared by legacy and streaming filters."""
        normalized_candidates: Set[str] = {
            str(cid).strip()
            for cid in candidate_cids
            if str(cid).strip()
        }
        candidate_ids = list(normalized_candidates)
        candidate_to_index = {cid: index for index, cid in enumerate(candidate_ids)}
        missing_exact_mass_mask = np.zeros(len(candidate_ids), dtype=np.bool_)
        index_entry_counts = np.zeros(len(candidate_ids), dtype=np.int16)

        adduct_specs = [
            spec for spec in MetaboliteIdentifier._get_adduct_specs(config.ADDUCTS)
            if float(spec.get('prior', 0.0) or 0.0) > 0.0
        ]
        mz_values: List[float] = []
        mz_candidate_indices: List[int] = []
        prior_factors: List[float] = []
        for candidate_index, cid in enumerate(candidate_ids):
            exact_mass = MetaboliteIdentifier._resolve_candidate_exact_mass_for_preload_filter(
                cid,
                cid_to_smiles,
                annotation_lookup,
            )
            if exact_mass is None:
                missing_exact_mass_mask[candidate_index] = True
                continue
            for adduct_spec in adduct_specs:
                pred_mz = MetaboliteIdentifier._predict_adduct_precursor_mz(float(exact_mass), adduct_spec)
                if pred_mz is None:
                    continue
                try:
                    prior = float(adduct_spec.get('prior', 1.0) or 1.0)
                except Exception:
                    prior = 1.0
                if not np.isfinite(prior) or prior <= 0:
                    continue
                mz_values.append(float(pred_mz))
                mz_candidate_indices.append(candidate_index)
                prior_factors.append(MetaboliteIdentifier._adduct_prior_score_factor(prior, config))
                index_entry_counts[candidate_index] += 1

        if mz_values:
            mz_unsorted = np.asarray(mz_values, dtype=np.float64)
            order = np.argsort(mz_unsorted, kind='mergesort')
            mz_arr = mz_unsorted[order]
            prior_factor_arr = np.asarray(prior_factors, dtype=np.float32)[order]
            candidate_index_arr = np.asarray(mz_candidate_indices, dtype=np.int32)[order]
        else:
            mz_arr = np.asarray([], dtype=np.float64)
            prior_factor_arr = np.asarray([], dtype=np.float32)
            candidate_index_arr = np.asarray([], dtype=np.int32)

        return {
            'candidate_ids': candidate_ids,
            'candidate_to_index': candidate_to_index,
            'normalized_candidates': normalized_candidates,
            'missing_exact_mass_mask': missing_exact_mass_mask,
            'index_entry_counts': index_entry_counts,
            'mz_arr': mz_arr,
            'prior_factor_arr': prior_factor_arr,
            'candidate_index_arr': candidate_index_arr,
            'adduct_count': len(adduct_specs),
            'keep_missing_exact_mass': bool(
                getattr(config, 'PATHWAY_MS1_PREFILTER_KEEP_MISSING_EXACT_MASS', True)
            ),
            'sigma_ppm': float(
                sigma_ppm
                if sigma_ppm is not None
                else getattr(config, 'MZ_SIGMA_PPM_FALLBACK', 5.0)
            ),
            'ppm_ceiling': float(getattr(config, 'MS1_PPM_CEILING', 30.0) or 30.0),
            'score_mode': str(getattr(config, 'MS1_SCORE_MODE', 'gaussian') or 'gaussian'),
            'min_score': max(
                0.0,
                float(getattr(config, 'PATHWAY_MS1_PREFILTER_MIN_SCORE', 0.0) or 0.0),
            ),
            'adduct_prior_in_ms1': MetaboliteIdentifier._adduct_prior_used_in_ms1(config),
        }

    @staticmethod
    def _pathway_ms1_hit_candidate_indices(spec: Optional[SpectrumData],
                                           candidate_index: Dict[str, Any]) -> Tuple[Optional[Set[int]], str]:
        """Return exact known-mass hits, or ``None`` when legacy semantics keep all."""
        if spec is None:
            return None, 'missing_spectrum'
        try:
            observed_mz = float(spec.precursor_mz)
        except Exception:
            observed_mz = float('nan')
        if not np.isfinite(observed_mz) or observed_mz <= 0:
            return None, 'invalid_mz'

        mz_arr = candidate_index['mz_arr']
        hit_indices: Set[int] = set()
        if mz_arr.size > 0:
            ppm_ceiling = float(candidate_index['ppm_ceiling'])
            tol_da = float(observed_mz) * ppm_ceiling / 1e6
            lo = int(np.searchsorted(mz_arr, float(observed_mz) - tol_da, side='left'))
            hi = int(np.searchsorted(mz_arr, float(observed_mz) + tol_da, side='right'))
            if hi > lo:
                window_mz = mz_arr[lo:hi]
                ppm = np.abs(float(observed_mz) - window_mz) / window_mz * 1e6
                valid = np.isfinite(ppm) & (ppm <= ppm_ceiling)
                min_score = float(candidate_index['min_score'])
                if min_score > 0.0:
                    if str(candidate_index['score_mode']).strip().lower() == 'linear':
                        base_prob = np.maximum(0.0, 1.0 - (ppm / ppm_ceiling))
                    else:
                        sigma = float(candidate_index['sigma_ppm'])
                        sigma = sigma if np.isfinite(sigma) and sigma > 0 else 1e-6
                        base_prob = np.exp(-0.5 * (ppm / sigma) ** 2)
                    probs = (
                        base_prob * candidate_index['prior_factor_arr'][lo:hi].astype(np.float64)
                        if bool(candidate_index['adduct_prior_in_ms1'])
                        else base_prob
                    )
                    valid &= np.isfinite(probs) & (probs > min_score)
                if np.any(valid):
                    hit_indices = {
                        int(candidate_index['candidate_index_arr'][lo + int(offset)])
                        for offset in np.nonzero(valid)[0]
                    }
        return hit_indices, 'filtered'

    @staticmethod
    def _filter_unknown_pathway_candidates_by_ms1(unknown_to_pathway_candidate_cids: Dict[str, Set[str]],
                                                 spectra: Dict[str, SpectrumData],
                                                 cid_to_smiles: Dict[str, str],
                                                 annotation_lookup: Optional[Dict[str, Dict[str, Any]]],
                                                 config: Config,
                                                 sigma_ppm: Optional[float] = None) -> Tuple[Dict[str, Set[str]], Dict[str, Any]]:
        filtered: Dict[str, Set[str]] = {}
        candidate_sets_by_unknown: Dict[str, Set[str]] = {}
        input_pair_count = 0
        input_unique_candidates: Set[str] = set()
        missing_unknown_spectrum_count = 0
        invalid_unknown_mz_count = 0

        for uid, candidate_cids in unknown_to_pathway_candidate_cids.items():
            uid_str = str(uid)
            if isinstance(candidate_cids, set):
                original_candidates = candidate_cids
            else:
                original_candidates = set(candidate_cids or [])
            candidate_sets_by_unknown[uid_str] = original_candidates
            input_pair_count += len(original_candidates)
            input_unique_candidates.update(original_candidates)

        candidate_index = MetaboliteIdentifier._prepare_pathway_ms1_candidate_index(
            input_unique_candidates,
            cid_to_smiles,
            annotation_lookup,
            config,
            sigma_ppm=sigma_ppm,
        )
        normalized_unique_candidates: Set[str] = candidate_index['normalized_candidates']
        candidate_to_index: Dict[str, int] = candidate_index['candidate_to_index']
        missing_exact_mass_mask: np.ndarray = candidate_index['missing_exact_mass_mask']
        keep_missing_exact_mass = bool(candidate_index['keep_missing_exact_mass'])

        kept_pair_count = 0
        for uid, candidate_cids in unknown_to_pathway_candidate_cids.items():
            uid_str = str(uid)
            original_candidates = candidate_sets_by_unknown.get(uid_str, set())
            if not original_candidates:
                filtered[uid_str] = set()
                continue

            hit_candidate_indices, filter_status = MetaboliteIdentifier._pathway_ms1_hit_candidate_indices(
                spectra.get(uid_str),
                candidate_index,
            )
            if filter_status == 'missing_spectrum':
                missing_unknown_spectrum_count += 1
                filtered[uid_str] = set(original_candidates)
                kept_pair_count += len(original_candidates)
                continue
            if filter_status == 'invalid_mz':
                invalid_unknown_mz_count += 1
                filtered[uid_str] = set(original_candidates)
                kept_pair_count += len(original_candidates)
                continue

            kept_for_unknown: Set[str] = set()
            hit_candidate_indices = hit_candidate_indices or set()
            for candidate_cid in original_candidates:
                candidate_position = candidate_to_index.get(str(candidate_cid))
                if candidate_position is None:
                    continue
                if (
                    candidate_position in hit_candidate_indices
                    or (
                        keep_missing_exact_mass
                        and bool(missing_exact_mass_mask[candidate_position])
                    )
                ):
                    kept_for_unknown.add(candidate_cid)
            kept_pair_count += len(kept_for_unknown)

            filtered[uid_str] = kept_for_unknown

        kept_unique_candidates = {
            str(cid)
            for cids in filtered.values()
            for cid in (cids or set())
            if str(cid).strip()
        }
        exact_mass_missing_pair_count = sum(
            1
            for cids in candidate_sets_by_unknown.values()
            for cid in cids
            if (
                candidate_to_index.get(str(cid)) is not None
                and bool(missing_exact_mass_mask[candidate_to_index[str(cid)]])
            )
        )
        exact_mass_known_pair_count = max(0, int(input_pair_count) - int(exact_mass_missing_pair_count))
        rejected_pair_count = max(0, int(input_pair_count) - int(kept_pair_count))
        exact_mass_missing_candidate_count = int(np.count_nonzero(missing_exact_mass_mask))
        exact_mass_known_candidate_count = max(
            0,
            len(normalized_unique_candidates) - exact_mass_missing_candidate_count,
        )
        stats = {
            'pathway_ms1_scoring_prefilter_enabled': True,
            'pathway_ms1_scoring_prefilter_index_mode': 'mass_adduct_searchsorted',
            'pathway_ms1_scoring_prefilter_unknown_count': int(len(unknown_to_pathway_candidate_cids)),
            'pathway_ms1_scoring_prefilter_output_unknown_count': int(sum(1 for cids in filtered.values() if cids)),
            'pathway_ms1_scoring_prefilter_input_pair_count': int(input_pair_count),
            'pathway_ms1_scoring_prefilter_kept_pair_count': int(kept_pair_count),
            'pathway_ms1_scoring_prefilter_rejected_pair_count': int(rejected_pair_count),
            'pathway_ms1_scoring_prefilter_input_unique_candidate_count': int(len(normalized_unique_candidates)),
            'pathway_ms1_scoring_prefilter_kept_unique_candidate_count': int(len(kept_unique_candidates)),
            'pathway_ms1_scoring_prefilter_rejected_unique_candidate_count': int(len(normalized_unique_candidates - kept_unique_candidates)),
            'pathway_ms1_scoring_prefilter_exact_mass_known_pair_count': int(exact_mass_known_pair_count),
            'pathway_ms1_scoring_prefilter_exact_mass_missing_pair_count': int(exact_mass_missing_pair_count),
            'pathway_ms1_scoring_prefilter_exact_mass_known_candidate_count': int(exact_mass_known_candidate_count),
            'pathway_ms1_scoring_prefilter_exact_mass_missing_candidate_count': int(exact_mass_missing_candidate_count),
            'pathway_ms1_scoring_prefilter_index_entry_count': int(len(candidate_index['mz_arr'])),
            'pathway_ms1_scoring_prefilter_index_adduct_count': int(candidate_index['adduct_count']),
            'pathway_ms1_scoring_prefilter_missing_unknown_spectrum_count': int(missing_unknown_spectrum_count),
            'pathway_ms1_scoring_prefilter_invalid_unknown_mz_count': int(invalid_unknown_mz_count),
            'pathway_ms1_scoring_prefilter_keep_missing_exact_mass': bool(keep_missing_exact_mass),
            'pathway_ms1_scoring_prefilter_min_score': float(candidate_index['min_score']),
            'pathway_ms1_scoring_prefilter_sigma_ppm': float(candidate_index['sigma_ppm']),
            'pathway_ms1_scoring_prefilter_ppm_ceiling': float(candidate_index['ppm_ceiling']),
        }
        return filtered, stats

    @staticmethod
    def _stream_filter_unknown_pathway_candidates_by_ms1(
        process_unknown_ids: Iterable[str],
        unknown_to_active_supports: Dict[str, List[SupportRecord]],
        seed_id_to_cid: Dict[str, str],
        seed_path_cache: Dict[str, Dict[str, int]],
        candidate_universe: Iterable[str],
        spectra: Dict[str, SpectrumData],
        cid_to_smiles: Dict[str, str],
        annotation_lookup: Optional[Dict[str, Dict[str, Any]]],
        config: Config,
        sigma_ppm: Optional[float] = None,
        pathway_unknown_candidate_cap: int = 0,
    ) -> Tuple[Dict[str, Set[str]], Dict[str, Any]]:
        """Union pathway neighborhoods through an MS1 index without full per-unknown sets."""
        candidate_index = MetaboliteIdentifier._prepare_pathway_ms1_candidate_index(
            candidate_universe,
            cid_to_smiles,
            annotation_lookup,
            config,
            sigma_ppm=sigma_ppm,
        )
        candidate_to_index: Dict[str, int] = candidate_index['candidate_to_index']
        candidate_count = len(candidate_index['candidate_ids'])
        missing_exact_mass_mask: np.ndarray = candidate_index['missing_exact_mass_mask']
        keep_missing_exact_mass = bool(candidate_index['keep_missing_exact_mass'])
        candidate_cap = max(0, int(pathway_unknown_candidate_cap or 0))

        # Generation markers replace one Python set of up to ~59k strings per
        # unknown.  Their memory is O(unique CIDs), independent of pair count.
        seen_generation = np.zeros(candidate_count, dtype=np.uint32)
        eligible_generation = np.zeros(candidate_count, dtype=np.uint32)
        input_seen = np.zeros(candidate_count, dtype=np.bool_)
        kept_seen = np.zeros(candidate_count, dtype=np.bool_)
        seed_path_candidate_indices: Dict[str, np.ndarray] = {}
        seed_path_index_bytes = 0
        for seed_cid, distance_map in seed_path_cache.items():
            positions = np.fromiter(
                (
                    candidate_to_index.get(str(candidate_cid), -1)
                    for candidate_cid in distance_map.keys()
                ),
                dtype=np.int32,
                count=len(distance_map),
            )
            if positions.size and np.any(positions < 0):
                missing_candidate = next(
                    str(candidate_cid)
                    for candidate_cid in distance_map.keys()
                    if candidate_to_index.get(str(candidate_cid)) is None
                )
                raise PipelineError(
                    f"Streaming pathway MS1 index is missing candidate CID: {missing_candidate}"
                )
            seed_path_candidate_indices[str(seed_cid)] = positions
            seed_path_index_bytes += int(positions.nbytes)
        generation = 0

        filtered: Dict[str, Set[str]] = {}
        input_pair_count = 0
        kept_pair_count = 0
        exact_mass_missing_pair_count = 0
        missing_unknown_spectrum_count = 0
        invalid_unknown_mz_count = 0
        truncated_unknown_count = 0
        max_kept_per_unknown = 0

        for uid in process_unknown_ids:
            uid_str = str(uid)
            generation += 1
            if generation >= int(np.iinfo(np.uint32).max):
                seen_generation.fill(0)
                eligible_generation.fill(0)
                generation = 1

            hit_candidate_indices, filter_status = MetaboliteIdentifier._pathway_ms1_hit_candidate_indices(
                spectra.get(uid_str),
                candidate_index,
            )
            hit_candidate_indices = hit_candidate_indices or set()
            if hit_candidate_indices:
                hit_positions = np.fromiter(
                    hit_candidate_indices,
                    dtype=np.int32,
                    count=len(hit_candidate_indices),
                )
                eligible_generation[hit_positions] = generation
            keep_all = filter_status != 'filtered'
            kept_for_unknown: Set[str] = set()
            original_count = 0
            missing_mass_count = 0
            reached_cap = False

            for support in unknown_to_active_supports.get(uid_str, []):
                seed_cid = seed_id_to_cid.get(str(support.source_seed_id))
                if not seed_cid or seed_cid not in seed_path_candidate_indices:
                    continue
                seed_positions = seed_path_candidate_indices[seed_cid]
                if seed_positions.size == 0:
                    continue
                new_positions = seed_positions[seen_generation[seed_positions] != generation]
                if new_positions.size == 0:
                    continue
                if candidate_cap > 0:
                    remaining = candidate_cap - original_count
                    if remaining <= 0:
                        reached_cap = True
                        break
                    if new_positions.size >= remaining:
                        new_positions = new_positions[:remaining]
                        reached_cap = True

                seen_generation[new_positions] = generation
                input_seen[new_positions] = True
                original_count += int(new_positions.size)
                missing_mass_count += int(
                    np.count_nonzero(missing_exact_mass_mask[new_positions])
                )
                if keep_all:
                    kept_positions = new_positions
                else:
                    keep_mask = eligible_generation[new_positions] == generation
                    if keep_missing_exact_mass:
                        keep_mask = keep_mask | missing_exact_mass_mask[new_positions]
                    kept_positions = new_positions[keep_mask]
                if kept_positions.size:
                    kept_seen[kept_positions] = True
                    kept_for_unknown.update(
                        candidate_index['candidate_ids'][int(position)]
                        for position in kept_positions
                    )
                if reached_cap:
                    truncated_unknown_count += 1
                    break

            if original_count <= 0:
                continue
            if filter_status == 'missing_spectrum':
                missing_unknown_spectrum_count += 1
            elif filter_status == 'invalid_mz':
                invalid_unknown_mz_count += 1
            filtered[uid_str] = kept_for_unknown
            input_pair_count += original_count
            kept_pair_count += len(kept_for_unknown)
            exact_mass_missing_pair_count += missing_mass_count
            max_kept_per_unknown = max(max_kept_per_unknown, len(kept_for_unknown))

        input_unique_candidate_count = int(np.count_nonzero(input_seen))
        kept_unique_candidate_count = int(np.count_nonzero(kept_seen))
        exact_mass_missing_candidate_count = int(
            np.count_nonzero(input_seen & missing_exact_mass_mask)
        )
        exact_mass_known_candidate_count = max(
            0,
            input_unique_candidate_count - exact_mass_missing_candidate_count,
        )
        index_entry_counts: np.ndarray = candidate_index['index_entry_counts']
        actual_index_entry_count = int(index_entry_counts[input_seen].sum()) if candidate_count else 0
        marker_bytes = int(
            seen_generation.nbytes
            + eligible_generation.nbytes
            + input_seen.nbytes
            + kept_seen.nbytes
        )
        rejected_pair_count = max(0, input_pair_count - kept_pair_count)
        stats = {
            'pathway_ms1_scoring_prefilter_enabled': True,
            'pathway_ms1_scoring_prefilter_index_mode': 'mass_adduct_searchsorted_streaming_union',
            'pathway_ms1_scoring_prefilter_unknown_count': int(len(filtered)),
            'pathway_ms1_scoring_prefilter_output_unknown_count': int(sum(1 for cids in filtered.values() if cids)),
            'pathway_ms1_scoring_prefilter_input_pair_count': int(input_pair_count),
            'pathway_ms1_scoring_prefilter_kept_pair_count': int(kept_pair_count),
            'pathway_ms1_scoring_prefilter_rejected_pair_count': int(rejected_pair_count),
            'pathway_ms1_scoring_prefilter_input_unique_candidate_count': int(input_unique_candidate_count),
            'pathway_ms1_scoring_prefilter_kept_unique_candidate_count': int(kept_unique_candidate_count),
            'pathway_ms1_scoring_prefilter_rejected_unique_candidate_count': int(
                max(0, input_unique_candidate_count - kept_unique_candidate_count)
            ),
            'pathway_ms1_scoring_prefilter_exact_mass_known_pair_count': int(
                max(0, input_pair_count - exact_mass_missing_pair_count)
            ),
            'pathway_ms1_scoring_prefilter_exact_mass_missing_pair_count': int(exact_mass_missing_pair_count),
            'pathway_ms1_scoring_prefilter_exact_mass_known_candidate_count': int(exact_mass_known_candidate_count),
            'pathway_ms1_scoring_prefilter_exact_mass_missing_candidate_count': int(exact_mass_missing_candidate_count),
            'pathway_ms1_scoring_prefilter_index_entry_count': int(actual_index_entry_count),
            'pathway_ms1_scoring_prefilter_index_adduct_count': int(candidate_index['adduct_count']),
            'pathway_ms1_scoring_prefilter_missing_unknown_spectrum_count': int(missing_unknown_spectrum_count),
            'pathway_ms1_scoring_prefilter_invalid_unknown_mz_count': int(invalid_unknown_mz_count),
            'pathway_ms1_scoring_prefilter_keep_missing_exact_mass': bool(keep_missing_exact_mass),
            'pathway_ms1_scoring_prefilter_min_score': float(candidate_index['min_score']),
            'pathway_ms1_scoring_prefilter_sigma_ppm': float(candidate_index['sigma_ppm']),
            'pathway_ms1_scoring_prefilter_ppm_ceiling': float(candidate_index['ppm_ceiling']),
            'pathway_ms1_scoring_prefilter_candidate_index_universe_count': int(candidate_count),
            'pathway_ms1_scoring_prefilter_streaming_marker_bytes': int(marker_bytes),
            'pathway_ms1_scoring_prefilter_seed_path_index_bytes': int(seed_path_index_bytes),
            'pathway_ms1_scoring_prefilter_streaming_max_materialized_candidates_per_unknown': int(
                max_kept_per_unknown
            ),
            'pathway_unknown_candidate_cap': int(candidate_cap),
            'pathway_unknown_candidate_truncated_count': int(truncated_unknown_count),
        }
        return filtered, stats

    @staticmethod
    def _prepare_candidate_cache(candidate_cids: Iterable[str],
                                 cid_to_smiles: Dict[str, str],
                                 cid_to_rt: Dict[str, float],
                                 cid_to_peaks: Dict[str, np.ndarray],
                                 cid_to_library_entries: Dict[str, List[Dict[str, Any]]],
                                 config: Config,
                                 flash_metadata_cache: Optional[Dict[str, Dict[str, Any]]] = None,
                                 annotation_lookup: Optional[Dict[str, Dict[str, str]]] = None) -> Dict[str, Dict[str, Any]]:
        candidate_cache: Dict[str, Dict[str, Any]] = {}
        flash_metadata_cache = dict(flash_metadata_cache or {})
        candidate_list = sorted(set(str(cid) for cid in candidate_cids if cid))
        pmd_candidate_meta = DataLoader.load_pmd_compound_metadata(
            getattr(config, 'PMD_DB_DIR', ''),
            [cid for cid in candidate_list if DataLoader._normalize_pmd_compound_id_text(cid)],
        )
        for cid in tqdm(candidate_list, desc="Precompiling candidate cache"):
            meta = dict(pmd_candidate_meta.get(DataLoader._normalize_pmd_compound_id_text(cid), {}))
            resolved_meta = DataLoader.resolve_annotation_meta(annotation_lookup, cid)
            for key, value in resolved_meta.items():
                if value not in (None, '', []) and meta.get(key) in (None, '', []):
                    meta[key] = value
            for key, value in flash_metadata_cache.get(cid, {}).items():
                if value not in (None, '', []):
                    meta[key] = value
            smiles = cid_to_smiles.get(cid) or DataLoader._clean_meta_text(meta.get('smiles', '') or meta.get('canonical_smiles', ''))
            exact_mass = DataLoader._parse_first_float(meta.get('exact_mass', ''))
            if smiles:
                mol = Chem.MolFromSmiles(smiles)
                if mol is not None:
                    try:
                        exact_mass = float(AllChem.CalcExactMolWt(mol))
                    except Exception:
                        exact_mass = None

            raw_entries = cid_to_library_entries.get(cid, [])
            multi_ce_entries = []
            for entry in raw_entries:
                peaks = entry.get('peaks')
                prepared_spec = None
                prepared_nl_spec = None
                if isinstance(peaks, np.ndarray):
                    prepared_spec = SimilarityCalculator.prepare_spectrum_payload(peaks[:, 0], peaks[:, 1])
                    prepared_nl_spec = SimilarityCalculator.prepare_neutral_loss_payload(
                        entry.get('precursor_mz', None),
                        peaks[:, 0],
                        peaks[:, 1],
                    )
                if prepared_spec is None:
                    continue
                entry_adduct = DataLoader._normalize_adduct_text(entry.get('adduct', ''))
                if not entry_adduct:
                    entry_adduct = MetaboliteIdentifier._infer_adduct_from_precursor_mz(
                        exact_mass,
                        entry.get('precursor_mz', None),
                        config.ADDUCTS if isinstance(config, Config) else Config().ADDUCTS,
                        ppm_ceiling=max(float(getattr(config, 'MS1_PPM_CEILING', 30.0) or 30.0), 100.0),
                    )
                multi_ce_entries.append({
                    'ce': entry.get('ce', None),
                    'rt': entry.get('rt', None),
                    'precursor_mz': entry.get('precursor_mz', None),
                    'adduct': entry_adduct,
                    'prepared_spec': prepared_spec,
                    'prepared_neutral_loss_spec': prepared_nl_spec,
                    'n_peaks': int(peaks.shape[0]) if isinstance(peaks, np.ndarray) else 0,
                    'source': entry.get('source', ''),
                })

            default_peaks = cid_to_peaks.get(cid)
            prepared_spec = None
            prepared_nl_spec = None
            if default_peaks is not None:
                prepared_spec = SimilarityCalculator.prepare_spectrum_payload(default_peaks[:, 0], default_peaks[:, 1])

            predicted_rt = cid_to_rt.get(cid, None)
            if predicted_rt is None and meta.get('rt', None) is not None:
                predicted_rt = DataLoader._to_rt_minutes(meta.get('rt'), 'rt')
            if predicted_rt is None:
                rt_candidates = [float(x.get('rt')) for x in multi_ce_entries if x.get('rt', None) is not None]
                if rt_candidates:
                    predicted_rt = float(np.median(rt_candidates))

            lib_precursor_mz = meta.get('precursor_mz', None)
            if lib_precursor_mz is not None:
                lib_precursor_mz = DataLoader._parse_first_float(lib_precursor_mz)
            if lib_precursor_mz is None:
                prec_candidates = [DataLoader._parse_first_float(x.get('precursor_mz')) for x in multi_ce_entries if x.get('precursor_mz', None) is not None]
                prec_candidates = [x for x in prec_candidates if x is not None]
                if prec_candidates:
                    lib_precursor_mz = float(np.median(prec_candidates))
            if prepared_spec is not None and lib_precursor_mz is not None:
                prepared_nl_spec = SimilarityCalculator.prepare_neutral_loss_payload(
                    lib_precursor_mz,
                    default_peaks[:, 0],
                    default_peaks[:, 1],
                )

            default_adduct = DataLoader._normalize_adduct_text(meta.get('adduct', ''))
            if not default_adduct:
                default_adduct = next(
                    (DataLoader._normalize_adduct_text(x.get('adduct', '')) for x in raw_entries if DataLoader._normalize_adduct_text(x.get('adduct', ''))),
                    ''
                )
            if not default_adduct:
                default_adduct = MetaboliteIdentifier._infer_adduct_from_precursor_mz(
                    exact_mass,
                    lib_precursor_mz,
                    config.ADDUCTS if isinstance(config, Config) else Config().ADDUCTS,
                    ppm_ceiling=max(float(getattr(config, 'MS1_PPM_CEILING', 30.0) or 30.0), 100.0),
                )

            if not multi_ce_entries and prepared_spec is None and exact_mass is None and lib_precursor_mz is None:
                continue

            candidate_cache[cid] = {
                'inchikey': DataLoader._normalize_inchikey_text(meta.get('inchikey', '')),
                'inchikey14': DataLoader._normalize_inchikey14_text(
                    meta.get('inchikey14', '') or meta.get('inchikey', '') or cid
                ),
                'internal_id': DataLoader._clean_meta_text(
                    meta.get('internal_id', '') or meta.get('pmd_compound_id', '') or cid
                ),
                'pmd_compound_id': DataLoader._normalize_pmd_compound_id_text(
                    meta.get('pmd_compound_id', '') or meta.get('internal_id', '') or cid
                ),
                'smiles': smiles,
                'exact_mass': exact_mass,
                'predicted_rt': predicted_rt,
                'prepared_spec': prepared_spec,
                'prepared_neutral_loss_spec': prepared_nl_spec,
                'prepared_multi_ce_specs': multi_ce_entries,
                'n_multi_ce_specs': len(multi_ce_entries),
                'lib_precursor_mz': lib_precursor_mz,
                'default_adduct': default_adduct,
                'source': 'flash' if prepared_spec is None and not multi_ce_entries else 'legacy',
                'pathway_aliases': MetaboliteIdentifier._build_candidate_pathway_aliases(
                    cid,
                    meta=meta,
                    annotation_lookup=annotation_lookup,
                ),
            }
        return candidate_cache

    @staticmethod
    def _multi_ce_entry_prior(ce: Optional[float], config: Config) -> float:
        sigma = float(getattr(config, 'MULTI_CE_CE_PRIOR_SIGMA', 15.0) or 0.0)
        if ce is None or sigma <= 0:
            return 1.0
        target = float(getattr(config, 'PRED_LIB_CE_TARGET', 30.0))
        delta = abs(float(ce) - target)
        return float(np.exp(-0.5 * (delta / sigma) ** 2))

    @staticmethod
    def _aggregate_multi_ce_match(unknown_prepared: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]],
                                  unknown_neutral_loss_prepared: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]],
                                  multi_ce_entries: List[Dict[str, Any]],
                                  config: Config,
                                  target_adduct: str = '',
                                  unknown_precursor_mz: Optional[float] = None,
                                  cache_unknown_id: str = '',
                                  cache_candidate_id: str = '') -> Dict[str, Any]:
        requested_adduct = DataLoader._normalize_adduct_text(target_adduct)
        if unknown_prepared is None or not multi_ce_entries:
            return {
                'ms2_score': 0.0,
                'ms2_prob_for_fusion': None,
                'best_entry_score': 0.0,
                'best_ce': None,
                'best_entry_match_mode': '',
                'active_count': 0,
                'total_count': len(multi_ce_entries),
                'active_fraction': 0.0,
                'rt_consensus': None,
                'precursor_mz_consensus': None,
                'ce_trace': [],
                'score_method': SimilarityCalculator.normalize_ms2_score_mode(getattr(config, 'MS2_SCORE_MODE', 'msdial-like')),
                'requested_adduct': requested_adduct,
                'selected_adduct': '',
                'match_mode': 'missing_library_spectrum',
                'fallback_penalty': 1.0,
                'used_neutral_loss_rescue': False,
            }
        cache_key: Optional[Tuple[Any, ...]] = None
        if MetaboliteIdentifier._ms2_result_cache_enabled(config):
            cache_key = (
                'multi_ce',
                str(cache_unknown_id or ''),
                str(cache_candidate_id or ''),
                requested_adduct,
                MetaboliteIdentifier._prepared_spectrum_hash(unknown_prepared),
                MetaboliteIdentifier._prepared_spectrum_hash(unknown_neutral_loss_prepared),
                MetaboliteIdentifier._round_cache_float(unknown_precursor_mz),
                MetaboliteIdentifier._multi_ce_entries_fingerprint(multi_ce_entries),
                MetaboliteIdentifier._ms2_config_fingerprint(config),
            )
            cached = MetaboliteIdentifier._ms2_cache_get(cache_key, 'multi_ce', config)
            if cached is not None:
                return cached

        selection = MetaboliteIdentifier._select_library_entries_for_adduct(
            multi_ce_entries,
            requested_adduct,
            config,
        )
        selected_entries = selection.get('entries', []) or []
        ce_trace: List[Dict[str, Any]] = []
        active_scores: List[float] = []
        active_rt: List[Tuple[float, float]] = []
        active_prec: List[Tuple[float, float]] = []
        best_entry_score = 0.0
        best_ce = None
        best_entry_match_mode = ''
        used_neutral_loss_rescue = False

        for entry in selected_entries:
            score_detail = MetaboliteIdentifier._score_prepared_spectrum_match(
                unknown_prepared,
                unknown_neutral_loss_prepared,
                entry.get('prepared_spec'),
                entry.get('prepared_neutral_loss_spec'),
                config,
                unknown_precursor_mz=unknown_precursor_mz,
                ref_precursor_mz=entry.get('precursor_mz', None),
                cache_unknown_id=cache_unknown_id,
                cache_candidate_id=cache_candidate_id,
                cache_context=f"multi_ce:{DataLoader._normalize_adduct_text(entry.get('adduct', ''))}:{MetaboliteIdentifier._round_cache_float(entry.get('ce', None))}",
            )
            raw_ms2_score = float(score_detail.get('score', 0.0) or 0.0)
            direct_score = float(score_detail.get('direct_score', 0.0) or 0.0)
            neutral_loss_score = float(score_detail.get('neutral_loss_score', 0.0) or 0.0)
            match_mode = str(score_detail.get('match_mode', 'direct') or 'direct')
            if match_mode == 'neutral_loss_rescue':
                used_neutral_loss_rescue = True
            ce_prior = MetaboliteIdentifier._multi_ce_entry_prior(entry.get('ce', None), config)
            fallback_penalty = float(np.clip(selection.get('fallback_penalty', 1.0) or 1.0, 0.0, 1.0))
            entry_score = float(np.clip(raw_ms2_score * ce_prior * fallback_penalty, 0.0, 1.0))
            ce_trace.append({
                'ce': entry.get('ce', None),
                'adduct': DataLoader._normalize_adduct_text(entry.get('adduct', '')),
                'ms2_score_raw': raw_ms2_score,
                'direct_ms2_score': direct_score,
                'neutral_loss_score': neutral_loss_score,
                'entry_match_mode': match_mode,
                'quality_gate_pass': bool(score_detail.get('quality_gate_pass', True)),
                'score_before_quality_gate': float(score_detail.get('score_before_quality_gate', raw_ms2_score) or 0.0),
                'ce_prior': ce_prior,
                'adduct_penalty': fallback_penalty,
                'entry_score': entry_score,
                'n_match': int(score_detail.get('n_match', 0) or 0),
                'eif': float(score_detail.get('eif', 0.0) or 0.0),
                'base_score': float(score_detail.get('base_score', 0.0) or 0.0),
                'score_method': str(score_detail.get('score_method', '') or ''),
                'wdp': score_detail.get('wdp', None),
                'sdp': score_detail.get('sdp', None),
                'rdp': score_detail.get('rdp', None),
                'matched_pct': score_detail.get('matched_pct', None),
                'weighted_raw_score': score_detail.get('weighted_raw_score', None),
                'weighted_penalized_score': score_detail.get('weighted_penalized_score', None),
                'matched_query_intensity_ratio': score_detail.get('matched_query_intensity_ratio', None),
                'matched_library_intensity_ratio': score_detail.get('matched_library_intensity_ratio', None),
                'query_peak_count': score_detail.get('query_peak_count', None),
                'library_peak_count': score_detail.get('library_peak_count', None),
                'direct_match_mode': str(score_detail.get('direct_match_mode', '') or ''),
                'rt': entry.get('rt', None),
                'precursor_mz': entry.get('precursor_mz', None),
                'n_peaks': int(entry.get('n_peaks', 0) or 0),
            })
            if entry_score > best_entry_score:
                best_entry_score = entry_score
                best_ce = entry.get('ce', None)
                best_entry_match_mode = match_mode
            if entry_score >= float(getattr(config, 'MULTI_CE_MIN_ENTRY_SCORE', 0.0) or 0.0):
                active_scores.append(entry_score)
                if entry.get('rt', None) is not None:
                    active_rt.append((float(entry['rt']), max(entry_score, config.FUSION_EPS)))
                if entry.get('precursor_mz', None) is not None:
                    active_prec.append((float(entry['precursor_mz']), max(entry_score, config.FUSION_EPS)))

        total_count = len(ce_trace)
        keep_topn = int(getattr(config, 'MULTI_CE_KEEP_TOPN_PER_CANDIDATE', 0) or 0)
        if keep_topn > 0 and len(active_scores) > keep_topn:
            active_scores = sorted(active_scores, reverse=True)[:keep_topn]
        active_count = len(active_scores)
        active_fraction = float(active_count / total_count) if total_count > 0 else 0.0
        required_active_count = max(1, int(getattr(config, 'MULTI_CE_MIN_ACTIVE_COUNT', 1) or 1))
        required_active_count = min(required_active_count, max(total_count, 1))

        if active_count < required_active_count:
            joint_score = 0.0
        elif active_fraction < float(getattr(config, 'MULTI_CE_MIN_ACTIVE_FRACTION', 0.0) or 0.0):
            joint_score = 0.0
        else:
            aggregation_mode = str(getattr(config, 'MULTI_CE_AGGREGATION_MODE', 'noisy_or') or 'noisy_or').strip().lower()
            if aggregation_mode in {'max', 'best', 'best_ce', 'top1'}:
                joint_score = float(max(float(np.clip(s, 0.0, 1.0)) for s in active_scores)) if active_scores else 0.0
            else:
                joint_score = float(1.0 - np.prod([1.0 - float(np.clip(s, 0.0, 1.0)) for s in active_scores])) if active_scores else 0.0
            cov_w = float(np.clip(getattr(config, 'MULTI_CE_COVERAGE_WEIGHT', 0.0) or 0.0, 0.0, 1.0))
            if aggregation_mode not in {'max', 'best', 'best_ce', 'top1'} and cov_w > 0 and total_count > 0:
                coverage_term = max(active_fraction, config.FUSION_EPS) ** cov_w
                joint_score = float(np.clip(joint_score * coverage_term, 0.0, 1.0))

        rt_consensus = None
        rt_mode = str(getattr(config, 'MULTI_CE_RT_AGGREGATION', 'score_weighted_mean') or 'score_weighted_mean').strip().lower()
        if active_rt:
            if rt_mode == 'median':
                rt_consensus = float(np.median([x[0] for x in active_rt]))
            else:
                vals = np.asarray([x[0] for x in active_rt], dtype=float)
                wts = np.asarray([x[1] for x in active_rt], dtype=float)
                rt_consensus = float(np.average(vals, weights=wts)) if np.sum(wts) > 0 else float(np.mean(vals))
        elif selected_entries:
            rt_candidates = [float(x.get('rt')) for x in selected_entries if x.get('rt', None) is not None]
            if rt_candidates:
                rt_consensus = float(np.median(rt_candidates))

        precursor_consensus = None
        if active_prec:
            vals = np.asarray([x[0] for x in active_prec], dtype=float)
            wts = np.asarray([x[1] for x in active_prec], dtype=float)
            precursor_consensus = float(np.average(vals, weights=wts)) if np.sum(wts) > 0 else float(np.mean(vals))
        elif selected_entries:
            prec_candidates = [float(x.get('precursor_mz')) for x in selected_entries if x.get('precursor_mz', None) is not None]
            if prec_candidates:
                precursor_consensus = float(np.median(prec_candidates))

        ce_trace.sort(key=lambda x: float(x.get('entry_score', 0.0) or 0.0), reverse=True)
        ms2_prob_for_fusion: Optional[float] = float(np.clip(joint_score, 0.0, 1.0))
        overall_match_mode = str(selection.get('mode', 'adduct_agnostic') or 'adduct_agnostic')
        if (
            ms2_prob_for_fusion <= 0
            and getattr(config, 'PRECURSOR_ONLY_FALLBACK_ENABLED', False)
            and requested_adduct
        ):
            ms2_prob_for_fusion = None
            overall_match_mode = 'precursor_only_fallback'

        result = {
            'ms2_score': float(np.clip(joint_score, 0.0, 1.0)),
            'ms2_prob_for_fusion': ms2_prob_for_fusion,
            'best_entry_score': float(np.clip(best_entry_score, 0.0, 1.0)),
            'best_ce': best_ce,
            'best_entry_match_mode': best_entry_match_mode,
            'active_count': active_count,
            'total_count': total_count,
            'active_fraction': active_fraction,
            'aggregation_mode': str(getattr(config, 'MULTI_CE_AGGREGATION_MODE', 'noisy_or') or 'noisy_or'),
            'rt_consensus': rt_consensus,
            'precursor_mz_consensus': precursor_consensus,
            'ce_trace': ce_trace,
            'score_method': SimilarityCalculator.normalize_ms2_score_mode(getattr(config, 'MS2_SCORE_MODE', 'msdial-like')),
            'requested_adduct': requested_adduct,
            'selected_adduct': str(selection.get('selected_adduct', '') or ''),
            'match_mode': overall_match_mode,
            'fallback_penalty': float(np.clip(selection.get('fallback_penalty', 1.0) or 1.0, 0.0, 1.0)),
            'used_neutral_loss_rescue': bool(used_neutral_loss_rescue),
        }
        if cache_key is not None:
            MetaboliteIdentifier._ms2_cache_store(cache_key, result, 'multi_ce', config)
        return result

    @staticmethod
    def _compute_local_evidence_score(ms1_score: float,
                                      ms2_score: float,
                                      rt_score: float,
                                      config: Config) -> float:
        local_score = (
            float(getattr(config, 'LOCAL_MS1_WEIGHT', 0.25) or 0.25) * MetaboliteIdentifier._clip01(ms1_score)
            + float(getattr(config, 'LOCAL_MS2_WEIGHT', 0.60) or 0.60) * MetaboliteIdentifier._clip01(ms2_score)
            + float(getattr(config, 'LOCAL_RT_WEIGHT', 0.15) or 0.15) * MetaboliteIdentifier._clip01(rt_score)
        )
        return MetaboliteIdentifier._clip01(local_score)

    @staticmethod
    def _local_evidence_score_from_result(result: ScoringResult, config: Config) -> float:
        existing = float(getattr(result, 'local_evidence_score', 0.0) or 0.0)
        if existing > 0:
            return MetaboliteIdentifier._clip01(existing)
        return MetaboliteIdentifier._compute_local_evidence_score(
            float(getattr(result, 'ms1_score', 0.0) or 0.0),
            float(getattr(result, 'ms2_score', 0.0) or 0.0),
            float(getattr(result, 'rt_score', 0.0) or 0.0),
            config,
        )

    @staticmethod
    def _local_minmax(values: List[float]) -> np.ndarray:
        arr = np.asarray(values, dtype=float)
        if arr.size == 0:
            return arr
        arr = np.where(np.isfinite(arr), arr, 0.0)
        vmin = float(np.nanmin(arr))
        vmax = float(np.nanmax(arr))
        if abs(vmax - vmin) < 1e-12:
            return np.zeros_like(arr)
        return (arr - vmin) / (vmax - vmin)

    @staticmethod
    def _compute_seed_support_score(res: ScoringResult, candidate_degree: int) -> Tuple[float, float]:
        n_direct = max(0, int(getattr(res, 'n_direct_supports', 0) or 0))
        n_frontier = max(0, int(getattr(res, 'n_frontier_supports', 0) or 0))
        n_unique_seed = max(0, int(getattr(res, 'n_unique_source_seeds', 0) or 0))
        root_count = max(0, int(getattr(res, 'root_seed_count', 0) or 0))
        winning_count = max(0, int(getattr(res, 'winning_support_count', 0) or 0))
        edge_score = max(0.0, float(getattr(res, 'winning_edge_score_norm', 0.0) or 0.0))
        raw = (
            2.0 * np.log1p(n_direct)
            + 0.8 * np.log1p(n_frontier)
            + 1.2 * np.log1p(n_unique_seed)
            + 1.8 * np.log1p(root_count)
            + 0.5 * np.log1p(winning_count)
            + 0.5 * edge_score
        )
        degree_penalty = 1.0 + 0.35 * np.log1p(max(0, int(candidate_degree or 0)))
        return float(raw), float(raw / degree_penalty)

    @staticmethod
    def _nam_associated_seed_ids(
        res: ScoringResult,
        valid_feature_ids: Optional[Set[str]] = None,
    ) -> Set[str]:
        seed_ids: Set[str] = set()
        valid_ids = {
            canonical
            for value in (valid_feature_ids or set())
            for canonical in [try_migrate_feature_id(value)]
            if canonical
        }
        for key, value in (getattr(res, 'associated_seeds', []) or []):
            k = str(key or '').strip()
            v = str(value or '').strip()
            if not k or not v or v.lower() == 'nan':
                continue
            k_lower = k.lower()
            if (
                k in ASSOCIATED_SEED_METADATA_KEYS
                or k_lower == 'pathway_distance'
                or k_lower.startswith('ms1_fallback')
                or k_lower.startswith('flash_')
            ):
                continue
            canonical = try_migrate_feature_id(k)
            if canonical and canonical in valid_ids:
                seed_ids.add(canonical)
        return seed_ids

    @staticmethod
    def _apply_nam_support_fallback(
        res: ScoringResult,
        config: Config,
        valid_feature_ids: Optional[Set[str]] = None,
    ) -> None:
        fallback_seed_ids = MetaboliteIdentifier._nam_associated_seed_ids(res, valid_feature_ids)
        res.nam_fallback_seed_count = len(fallback_seed_ids)
        res.nam_fallback_seed_ids = ';'.join(sorted(fallback_seed_ids))
        res.nam_support_fallback_used = bool(fallback_seed_ids)
        if (
            not fallback_seed_ids
            or not bool(getattr(config, 'NAM_USE_ASSOCIATED_SEED_FALLBACK_FOR_GATE', False))
        ):
            return
        if int(getattr(res, 'n_direct_supports', 0) or 0) <= 0:
            res.n_direct_supports = len(fallback_seed_ids)
        if int(getattr(res, 'n_unique_source_seeds', 0) or 0) <= 0:
            res.n_unique_source_seeds = len(fallback_seed_ids)
        if int(getattr(res, 'root_seed_count', 0) or 0) <= 0:
            res.root_seed_count = len(fallback_seed_ids)
        if not str(getattr(res, 'root_seed_ids', '') or '').strip():
            res.root_seed_ids = ';'.join(sorted(fallback_seed_ids))
        if not str(getattr(res, 'support_mode', '') or '').strip():
            res.support_mode = 'direct'

    @staticmethod
    def _has_prpn_supported_support(result: ScoringResult) -> bool:
        support_mode = str(getattr(result, 'support_mode', '') or '').strip().lower()
        if (
            bool(getattr(result, 'seed_consistent_prpn_supported_support', False))
            or support_mode in {
                'seed_consistent_prpn_supported',
                'seed_consistent_prpn_pathway',
                'seed_consistent_prpn_d_pathway',
            }
        ):
            return True

        def _mode_is_supported(value: Any) -> bool:
            mode = str(value or '').strip().lower()
            return 'prpn' in mode and ('supported' in mode or 'pathway' in mode)

        for raw in (
            getattr(result, 'support_modes_all_json', '') or '',
            getattr(result, 'candidate_support_trace_json', '') or '',
        ):
            if not raw:
                continue
            try:
                parsed = json.loads(raw) if isinstance(raw, str) else raw
            except Exception:
                continue
            if isinstance(parsed, list):
                for item in parsed:
                    if isinstance(item, dict):
                        if any(
                            _mode_is_supported(item.get(key))
                            for key in ('support_mode', 'mode', 'edge_type', 'support_type')
                        ):
                            return True
                    elif _mode_is_supported(item):
                        return True
            elif isinstance(parsed, dict):
                if any(_mode_is_supported(v) for v in parsed.values()):
                    return True
        return False

    @staticmethod
    def _infer_candidate_source_type(result: ScoringResult) -> str:
        source_type = str(getattr(result, 'candidate_source_type', '') or '').strip().lower()
        if source_type:
            return source_type
        assoc = dict(getattr(result, 'associated_seeds', []) or [])
        has_pathway = str(assoc.get('pathway_distance', '') or '').strip() not in {'', '999', 'N/A'}
        has_flash = 'flash_entropy_similarity' in assoc or 'targeted_pathway_spectral_lookup' in assoc
        has_ms1_fallback = 'ms1_fallback_candidate' in assoc
        if has_pathway and has_flash:
            return 'pathway_plus_flash'
        if has_pathway:
            return 'pathway_only'
        if has_flash and has_ms1_fallback:
            return 'mixed'
        if has_flash:
            return 'flash_only'
        if has_ms1_fallback:
            return 'ms1_fallback_only'
        return 'mixed'

    @staticmethod
    def _compute_hub_penalty(candidate_degree: int, degree_p95: float, degree_p99: float, config: Config) -> Tuple[float, str]:
        if not bool(getattr(config, 'NAM_HUB_PENALTY_ENABLED', True)):
            return 0.0, "normal"
        degree = max(0, int(candidate_degree or 0))
        p95 = max(0.0, float(degree_p95 or 0.0))
        p99 = max(p95, float(degree_p99 or p95))
        if p99 > 0 and degree >= p99:
            return 999.0, "hub_blocked"
        if p95 <= 0 or degree <= p95:
            return 0.0, "normal"
        degree_ratio = np.log1p(degree) / max(np.log1p(p95), 1e-12)
        penalty = float(getattr(config, 'NAM_HUB_PENALTY_WEIGHT', 0.25) or 0.25) * max(0.0, float(degree_ratio) - 1.0)
        return float(penalty), "high_degree_penalized"

    @staticmethod
    def _build_nam_candidate_to_hits(results: Dict[str, List[ScoringResult]], config: Config) -> Dict[str, List[ScoringResult]]:
        candidate_to_hits: Dict[str, List[ScoringResult]] = defaultdict(list)
        min_final = float(getattr(config, 'NAM_LOOKAHEAD_MIN_DOWNSTREAM_FINAL', 0.25) or 0.25)
        min_ms2 = float(getattr(config, 'NAM_LOOKAHEAD_MIN_DOWNSTREAM_MS2', 0.25) or 0.25)
        allow_flash_only = bool(getattr(config, 'NAM_ALLOW_FLASH_ONLY', False))
        allow_ms1_fallback_only = bool(getattr(config, 'NAM_ALLOW_MS1_FALLBACK_ONLY', False))
        for cand_list in (results or {}).values():
            for res in cand_list or []:
                final_score = float(getattr(res, 'final_score', 0.0) or 0.0)
                ms1_score = float(getattr(res, 'ms1_score', 0.0) or 0.0)
                ms2_score = float(getattr(res, 'ms2_score', 0.0) or 0.0)
                if final_score < min_final or ms1_score <= 0 or ms2_score < min_ms2:
                    continue
                rt_status = str(getattr(res, 'rt_gate_status', '') or '').strip().lower()
                if 'reject' in rt_status or 'kill' in rt_status:
                    continue
                source_type = MetaboliteIdentifier._infer_candidate_source_type(res)
                if not allow_flash_only and source_type == 'flash_only':
                    continue
                if not allow_ms1_fallback_only and source_type == 'ms1_fallback_only':
                    continue
                has_direct = int(getattr(res, 'n_direct_supports', 0) or 0) > 0
                has_frontier = int(getattr(res, 'n_frontier_supports', 0) or 0) > 0
                has_prpn = MetaboliteIdentifier._has_prpn_supported_support(res)
                if not bool(getattr(config, 'NAM_ALLOW_FRONTIER_ONLY', False)):
                    if has_frontier and not has_direct and not has_prpn:
                        continue
                if not (has_direct or has_frontier or has_prpn):
                    continue
                candidate_id = str(getattr(res, 'annotation_key', '') or '').strip()
                if candidate_id:
                    candidate_to_hits[candidate_id].append(res)
        return candidate_to_hits

    @staticmethod
    def _compute_downstream_reach_score(candidate_id: str,
                                        pathway_graph: nx.DiGraph,
                                        candidate_to_hits: Dict[str, List[ScoringResult]],
                                        candidate_degree: int,
                                        config: Config,
                                        source_unknown_id: str = "") -> Tuple[int, float, float]:
        if not bool(getattr(config, 'NAM_LOOKAHEAD_ENABLED', True)):
            return 0, 0.0, 0.0
        cid = str(candidate_id or '').strip()
        if not cid or pathway_graph is None or cid not in pathway_graph:
            return 0, 0.0, 0.0
        max_depth = max(1, int(getattr(config, 'NAM_LOOKAHEAD_MAX_DEPTH', 2) or 2))
        decay = float(getattr(config, 'NAM_LOOKAHEAD_DEPTH_DECAY', 0.5) or 0.5)
        max_unknowns = max(1, int(getattr(config, 'NAM_LOOKAHEAD_MAX_UNKNOWN_CAP', 50) or 50))
        source_uid = str(source_unknown_id or '').strip()
        weighted = 0.0
        downstream_unknowns: Set[str] = set()
        try:
            lengths = nx.single_source_shortest_path_length(pathway_graph, cid, cutoff=max_depth)
        except Exception:
            return 0, 0.0, 0.0
        for reachable_cid, depth in lengths.items():
            if int(depth) == 0:
                continue
            depth_weight = decay ** (int(depth) - 1)
            for hit in candidate_to_hits.get(str(reachable_cid), []):
                uid = str(getattr(hit, 'unknown_id', '') or '').strip()
                if uid == source_uid:
                    continue
                if not uid or uid in downstream_unknowns:
                    continue
                evidence_weight = (
                    0.45 * float(getattr(hit, 'ms2_score', 0.0) or 0.0)
                    + 0.25 * float(getattr(hit, 'ms1_score', 0.0) or 0.0)
                    + 0.15 * float(getattr(hit, 'rt_score', 0.0) or 0.0)
                    + 0.15 * float(getattr(hit, 'neighbor_score', 0.0) or 0.0)
                )
                weighted += float(depth_weight) * float(evidence_weight)
                downstream_unknowns.add(uid)
                if len(downstream_unknowns) >= max_unknowns:
                    break
            if len(downstream_unknowns) >= max_unknowns:
                break
        degree_penalty = 1.0 + 0.35 * np.log1p(max(0, int(candidate_degree or 0)))
        score = np.log1p(max(0.0, weighted)) / degree_penalty
        return len(downstream_unknowns), float(weighted), float(score)

    @staticmethod
    def annotate_network_advantage_scores(results: Dict[str, List[ScoringResult]],
                                          pathway_graph: nx.DiGraph,
                                          config: Config,
                                          valid_feature_ids: Optional[Set[str]] = None) -> Dict[str, List[ScoringResult]]:
        if not results or not bool(getattr(config, 'NAM_ENABLED', True)):
            return results
        graph_degrees = [int(d) for _, d in pathway_graph.degree()] if pathway_graph is not None else []
        if graph_degrees:
            sorted_degrees = np.asarray(sorted(graph_degrees), dtype=float)
            degree_p95 = float(np.percentile(sorted_degrees, float(getattr(config, 'NAM_HUB_DEGREE_PERCENTILE', 95.0) or 95.0)))
            degree_p99 = float(np.percentile(sorted_degrees, float(getattr(config, 'NAM_HUB_HARD_BLOCK_PERCENTILE', 99.0) or 99.0)))
        else:
            sorted_degrees = np.asarray([], dtype=float)
            degree_p95 = 0.0
            degree_p99 = 0.0

        degree_cache: Dict[str, int] = {}
        downstream_cache: Dict[Tuple[str, str], Tuple[int, float, float]] = {}
        candidate_to_hits = MetaboliteIdentifier._build_nam_candidate_to_hits(results, config)
        lookahead_topn = max(2, int(getattr(config, 'NAM_LOOKAHEAD_EVALUATE_TOPN', 5) or 5))

        def degree_for(candidate_id: str) -> int:
            cid = str(candidate_id or '').strip()
            if cid in degree_cache:
                return degree_cache[cid]
            degree = 0
            try:
                if pathway_graph is not None and cid in pathway_graph:
                    degree = int(pathway_graph.degree(cid))
            except Exception:
                degree = 0
            degree_cache[cid] = degree
            return degree

        def degree_percentile(degree: int) -> float:
            if sorted_degrees.size == 0:
                return 0.0
            return float(np.searchsorted(sorted_degrees, float(degree), side='right') / sorted_degrees.size * 100.0)

        for cand_list in results.values():
            if not cand_list:
                continue
            for res in cand_list:
                MetaboliteIdentifier._apply_nam_support_fallback(res, config, valid_feature_ids)
                degree = degree_for(str(getattr(res, 'annotation_key', '') or ''))
                res.candidate_graph_degree = int(degree)
                res.candidate_degree_percentile = degree_percentile(degree)
                res.seed_support_raw, res.seed_support_score = MetaboliteIdentifier._compute_seed_support_score(res, degree)
                res.hub_penalty, res.hub_status = MetaboliteIdentifier._compute_hub_penalty(
                    degree, degree_p95, degree_p99, config
                )

            for res in cand_list[:lookahead_topn]:
                cid = str(getattr(res, 'annotation_key', '') or '').strip()
                if not cid:
                    continue
                source_unknown_id = str(getattr(res, 'unknown_id', '') or '').strip()
                cache_key = (cid, source_unknown_id)
                if cache_key not in downstream_cache:
                    downstream_cache[cache_key] = MetaboliteIdentifier._compute_downstream_reach_score(
                        cid,
                        pathway_graph,
                        candidate_to_hits,
                        int(getattr(res, 'candidate_graph_degree', 0) or 0),
                        config,
                        source_unknown_id=source_unknown_id,
                    )
                count, weighted, score = downstream_cache[cache_key]
                res.downstream_reach_count = int(count)
                res.downstream_reach_weighted_count = float(weighted)
                res.downstream_reach_score = float(score)

            seed_norm = MetaboliteIdentifier._local_minmax([
                float(getattr(res, 'seed_support_score', 0.0) or 0.0) for res in cand_list
            ])
            downstream_norm = MetaboliteIdentifier._local_minmax([
                float(getattr(res, 'downstream_reach_score', 0.0) or 0.0) for res in cand_list
            ])
            specificity_norm = MetaboliteIdentifier._local_minmax([
                1.0 / (1.0 + np.log1p(max(0, int(getattr(res, 'candidate_graph_degree', 0) or 0))))
                for res in cand_list
            ])
            for idx, res in enumerate(cand_list):
                res.network_advantage_score = float(
                    0.55 * seed_norm[idx]
                    + 0.30 * downstream_norm[idx]
                    + 0.15 * specificity_norm[idx]
                    - float(getattr(res, 'hub_penalty', 0.0) or 0.0)
                )
        return results

    def identify_unknowns(self,
                          unknowns: pd.DataFrame,
                          seeds: pd.DataFrame,
                          spectra: Dict[str, SpectrumData],
                          network_df: pd.DataFrame,
                          pathway_graph: nx.DiGraph,
                          cid_to_smiles: Dict[str, str],
                          cid_to_rt: Dict[str, float],
                          cid_to_peaks: Dict[str, np.ndarray],
                          cid_to_library_entries: Dict[str, List[Dict[str, Any]]],
                          iteration: int = 0,
                          last_round_new_seed_ids: Optional[Set[str]] = None,
                          seed_iteration_map: Optional[Dict[str, int]] = None,
                          seed_depth_map: Optional[Dict[str, int]] = None,
                          seed_root_ids_map: Optional[Dict[str, Set[str]]] = None,
                          annotation_lookup: Optional[Dict[str, Dict[str, str]]] = None) -> Dict[str, List[ScoringResult]]:
        logger.info(f"Starting qualification of {len(unknowns)} unknown signals in iteration {iteration + 1}...")
        logger.info(f"Maximum pathway-neighborhood distance: {self.config.PATHWAY_MAX_DISTANCE} steps")

        results = {}
        prefer_pmd_ids = bool(DataLoader.resolve_pmd_db_dir(
            getattr(self.config, 'PMD_DB_DIR', ''),
            getattr(self.config, 'PMD_COMPOUND_ID_MAP_PATH', ''),
            getattr(self.config, 'PATHWAY_PATH', ''),
        ))
        seed_id_to_cid = {}
        seed_id_to_inchikey14: Dict[str, str] = {}
        seed_id_to_cluster: Dict[str, str] = {}
        for _, row in seeds.iterrows():
            signal_id = str(row.get('compound_id', '')).strip()
            chemical_id = DataLoader.seed_row_to_chemical_id(row, prefer_pmd=prefer_pmd_ids)
            if signal_id and chemical_id:
                seed_id_to_cid[signal_id] = chemical_id
            if signal_id:
                seed_id_to_inchikey14[signal_id] = DataLoader._normalize_inchikey14_text(row.get('inchikey14', ''))
                cluster_value = ''
                for col in ['seed_cluster', 'cluster_id', 'cluster', 'source_cluster']:
                    if col in seeds.columns:
                        cluster_value = DataLoader._clean_meta_text(row.get(col, ''))
                        if cluster_value:
                            break
                seed_id_to_cluster[signal_id] = cluster_value
        cid_to_seed_id = {v: k for k, v in seed_id_to_cid.items()}
        seed_confidence_map = self._build_seed_confidence_map(seeds)
        seed_iteration_map = dict(seed_iteration_map or {})
        seed_depth_map = dict(seed_depth_map or {})
        seed_root_ids_map = {str(k): set(v) for k, v in (seed_root_ids_map or {}).items()}

        if getattr(self.config, 'USE_SEED_SCORE_CALIBRATION', True):
            score_calibration = self._estimate_score_calibration(seeds, spectra, cid_to_smiles, cid_to_rt, self.config)
        else:
            score_calibration = {
                'sigma_ppm': float(self.config.MZ_SIGMA_PPM_FALLBACK),
                'sigma_rt': float(self.config.RT_SIGMA_FALLBACK),
                'n_seed_ppm': 0,
                'n_seed_rt': 0,
            }
        logger.info(
            "Score calibration parameters: sigma_ppm=%.4f ppm (n=%d), sigma_rt=%.4f min (n=%d)",
            score_calibration['sigma_ppm'], score_calibration['n_seed_ppm'],
            score_calibration['sigma_rt'], score_calibration['n_seed_rt']
        )

        unknown_ids = [str(x) for x in unknowns['compound_id'].tolist()]
        seed_ids_set = set(seed_id_to_cid.keys())
        unknown_set = set(unknown_ids)
        unknown_to_seed_neighbors: Dict[str, List[SupportRecord]] = {}
        _neighbor_stage_start = time.perf_counter()
        _cv_record_runtime_stage(
            "seed_neighbor_prefilter_started",
            "started",
            iteration=int(iteration),
            unknown_count=len(unknown_ids),
            seed_count=len(seed_ids_set),
        )
        try:
            m1 = network_df['signal_a'].isin(unknown_set) & network_df['signal_b'].isin(seed_ids_set)
            m2 = network_df['signal_b'].isin(unknown_set) & network_df['signal_a'].isin(seed_ids_set)
            for a, b, score, edge_type, nmatch in network_df.loc[m1, ['signal_a', 'signal_b', 'edge_score', 'network_type', 'n_matched_peaks']].itertuples(index=False):
                seed_id = str(b)
                roots = tuple(sorted(seed_root_ids_map.get(seed_id, {seed_id})))
                unknown_to_seed_neighbors.setdefault(str(a), []).append(
                    SupportRecord(
                        unknown_id=str(a),
                        source_seed_id=seed_id,
                        source_seed_iteration=int(seed_iteration_map.get(seed_id, 0)),
                        source_seed_depth=int(seed_depth_map.get(seed_id, 0)),
                        source_root_ids=roots,
                        seed_inchikey14=seed_id_to_inchikey14.get(seed_id, ''),
                        seed_cluster=seed_id_to_cluster.get(seed_id, '') or ';'.join(roots) or seed_id,
                        pathway_branch=seed_id_to_cid.get(seed_id, '') or seed_id,
                        support_mode='direct',
                        support_hop=1,
                        pathway_anchor_seed_cid=seed_id_to_cid.get(seed_id, None),
                        edge_type=str(edge_type),
                        edge_score_raw=float(score),
                        edge_score_norm=float(score),
                        matched_peaks=int(nmatch),
                        active_iteration=iteration,
                    )
                )
            for a, b, score, edge_type, nmatch in network_df.loc[m2, ['signal_a', 'signal_b', 'edge_score', 'network_type', 'n_matched_peaks']].itertuples(index=False):
                seed_id = str(a)
                roots = tuple(sorted(seed_root_ids_map.get(seed_id, {seed_id})))
                unknown_to_seed_neighbors.setdefault(str(b), []).append(
                    SupportRecord(
                        unknown_id=str(b),
                        source_seed_id=seed_id,
                        source_seed_iteration=int(seed_iteration_map.get(seed_id, 0)),
                        source_seed_depth=int(seed_depth_map.get(seed_id, 0)),
                        source_root_ids=roots,
                        seed_inchikey14=seed_id_to_inchikey14.get(seed_id, ''),
                        seed_cluster=seed_id_to_cluster.get(seed_id, '') or ';'.join(roots) or seed_id,
                        pathway_branch=seed_id_to_cid.get(seed_id, '') or seed_id,
                        support_mode='direct',
                        support_hop=1,
                        pathway_anchor_seed_cid=seed_id_to_cid.get(seed_id, None),
                        edge_type=str(edge_type),
                        edge_score_raw=float(score),
                        edge_score_norm=float(score),
                        matched_peaks=int(nmatch),
                        active_iteration=iteration,
                    )
                )
        except Exception as e:
            logger.warning(
                f"Failed to precompute unknown-to-seed neighbors; falling back to slower per-unknown "
                f"network scanning: {e}"
            )
            unknown_to_seed_neighbors = {}
        logger.info(
            f"Unknown-to-seed neighbor precomputation complete: {len(unknown_to_seed_neighbors)} / "
            f"{len(unknown_ids)} unknown signals have seed neighbors"
        )

        _cv_record_runtime_stage(
            "seed_neighbor_prefilter_finished",
            "finished",
            elapsed_seconds=time.perf_counter() - _neighbor_stage_start,
            iteration=int(iteration),
            unknown_count=len(unknown_ids),
            seed_neighbor_unknown_count=len(unknown_to_seed_neighbors),
        )

        unknown_to_active_supports: Dict[str, List[SupportRecord]] = {
            str(uid): list(entries) for uid, entries in unknown_to_seed_neighbors.items()
        }

        frontier_twohop_supports: Dict[str, List[SupportRecord]] = {}
        frontier_seed_ids: Set[str] = set()
        if getattr(self.config, 'ENABLE_FRONTIER_2HOP_PREFILTER', False):
            if getattr(self.config, 'FRONTIER_ONLY_LAST_ROUND_NEW_SEEDS', True):
                frontier_seed_ids = set(str(x) for x in (last_round_new_seed_ids or set()) if str(x) in seed_ids_set)
            else:
                frontier_seed_ids = set(str(x) for x in seed_ids_set)

            if frontier_seed_ids:
                signal_neighbors = self._build_signal_neighbors(network_df)
                frontier_twohop_supports = self._build_frontier_twohop_supports(
                    signal_neighbors=signal_neighbors,
                    frontier_seed_ids=frontier_seed_ids,
                    current_seed_ids=seed_ids_set,
                    unknown_set=unknown_set,
                    config=self.config,
                    seed_iteration_map=seed_iteration_map,
                    seed_depth_map=seed_depth_map,
                    seed_root_ids_map=seed_root_ids_map,
                    seed_id_to_cid=seed_id_to_cid,
                    seed_id_to_inchikey14=seed_id_to_inchikey14,
                    seed_id_to_cluster=seed_id_to_cluster,
                    iteration=iteration
                )
                frontier_only_unknowns = [uid for uid in frontier_twohop_supports.keys() if uid not in unknown_to_seed_neighbors]
                logger.info(
                    f"Frontier two-hop expansion complete: frontier seeds={len(frontier_seed_ids)}, "
                    f"newly supported unknowns={len(frontier_only_unknowns)}, "
                    f"total frontier-supported unknowns={len(frontier_twohop_supports)}"
                )
                for uid, entries in frontier_twohop_supports.items():
                    unknown_to_active_supports.setdefault(str(uid), []).extend(entries)
            else:
                logger.info("Frontier two-hop expansion skipped: no new seeds from the previous iteration")

        phase4c_independent_library_mode = bool(
            getattr(self.config, 'PHASE4C_INDEPENDENT_FLASH_LOCAL_MODE', False)
        )
        if phase4c_independent_library_mode:
            logger.info(
                "Phase4C independent Flash/local mode enabled: seed, frontier, pathway, and network support "
                "records are disabled for candidate generation and neighbor scoring."
            )
            unknown_to_seed_neighbors = {}
            frontier_twohop_supports = {}
            frontier_seed_ids = set()
            unknown_to_active_supports = {}

        if getattr(self.config, 'PROCESS_ONLY_UNKNOWNS_WITH_SEED_NEIGHBORS', False):
            if (
                getattr(self.flash_reference_searcher, 'enabled', False)
                and getattr(self.config, 'FLASH_ALLOW_LIBRARY_ONLY_FALLBACK', True)
            ):
                process_unknown_ids = list(unknown_ids)
            else:
                process_unknown_ids = [uid for uid in unknown_ids if uid in unknown_to_active_supports]
            skipped = len(unknown_ids) - len(process_unknown_ids)
            direct_count = len([uid for uid in process_unknown_ids if uid in unknown_to_seed_neighbors])
            frontier_only_count = len([uid for uid in process_unknown_ids if uid not in unknown_to_seed_neighbors])
            logger.info(
                f"Unknown prefilter enabled for this iteration: processing {len(process_unknown_ids)} "
                f"direct+frontier unknowns (direct={direct_count}, frontier_only={frontier_only_count}); "
                f"skipped {skipped}"
            )
        else:
            process_unknown_ids = unknown_ids

        if not process_unknown_ids:
            logger.info(f"No processable unknowns in iteration {iteration + 1}; returning an empty result")
            return results

        active_seed_ids = sorted({
            str(support.source_seed_id)
            for uid in process_unknown_ids
            for support in unknown_to_active_supports.get(str(uid), [])
        })
        active_seed_cids = sorted({seed_id_to_cid.get(seed_id) for seed_id in active_seed_ids if seed_id in seed_id_to_cid and seed_id_to_cid.get(seed_id)})
        logger.info(
            f"Active seeds for this iteration: {len(active_seed_ids)} signals, "
            f"{len(active_seed_cids)} unique CIDs"
        )

        pathway_expansion_degree_cap = int(
            getattr(self.config, 'PATHWAY_EXPANSION_MAX_INTERMEDIATE_DEGREE', 0) or 0
        )
        pathway_candidate_cap = int(getattr(self.config, 'PATHWAY_MAX_CANDIDATES_PER_SEED', 0) or 0)
        if pathway_expansion_degree_cap > 0:
            logger.info(
                "Pathway expansion intermediate-degree cap enabled: degree<=%d nodes can propagate beyond direct neighbors",
                pathway_expansion_degree_cap,
            )
        if pathway_candidate_cap > 0:
            logger.info(
                "Pathway per-seed candidate cap enabled: keeping top %d by distance and candidate node degree",
                pathway_candidate_cap,
            )
        _pathway_stage_start = time.perf_counter()
        _cv_record_runtime_stage(
            "pathway_candidate_generation_started",
            "started",
            iteration=int(iteration),
            active_seed_cid_count=len(active_seed_cids),
            pathway_max_distance=int(self.config.PATHWAY_MAX_DISTANCE),
            pathway_max_candidates_per_seed=int(pathway_candidate_cap),
        )
        seed_path_cache = self._precompute_seed_path_cache(
            pathway_graph,
            active_seed_cids,
            self.config.PATHWAY_MAX_DISTANCE,
            max_intermediate_degree=pathway_expansion_degree_cap,
            max_candidates_per_seed=pathway_candidate_cap,
        )
        reachable_candidate_cids: Set[str] = set()
        for seed_cid, dist_map in seed_path_cache.items():
            if dist_map:
                reachable_candidate_cids.update(dist_map.keys())
        logger.info(
            f"Seed pathway-neighborhood precomputation complete: {len(seed_path_cache)} seed CIDs, "
            f"covering {len(reachable_candidate_cids)} candidate CIDs"
        )

        _cv_record_runtime_stage(
            "pathway_candidate_generation_finished",
            "finished",
            elapsed_seconds=time.perf_counter() - _pathway_stage_start,
            iteration=int(iteration),
            seed_path_cache_count=len(seed_path_cache),
            reachable_candidate_count=len(reachable_candidate_cids),
        )

        flash_candidates_by_unknown: Dict[str, Dict[str, Dict[str, Any]]] = {}
        flash_metadata_cache: Dict[str, Dict[str, Any]] = {}
        if getattr(self.flash_reference_searcher, 'enabled', False):
            _flash_stage_start = time.perf_counter()
            _cv_record_runtime_stage(
                "flash_search_started",
                "started",
                iteration=int(iteration),
                process_unknown_count=len(process_unknown_ids),
                flash_topn_candidates=int(getattr(self.config, 'FLASH_TOPN_CANDIDATES', 0) or 0),
            )
            flash_candidates_by_unknown, flash_metadata_cache = self.flash_reference_searcher.search_candidates_for_unknowns(
                process_unknown_ids, spectra
            )
            flash_search_stats = dict(getattr(self.flash_reference_searcher, 'last_flash_search_stats', {}) or {})
            flash_candidate_cids = {
                cid
                for candidate_map in flash_candidates_by_unknown.values()
                for cid in candidate_map.keys()
            }
            logger.info(
                "Flash reference candidate statistics: matched unknowns=%d, unique candidate CIDs=%d",
                len(flash_candidates_by_unknown), len(flash_candidate_cids)
            )
            _cv_record_runtime_stage(
                "flash_search_finished",
                "finished",
                elapsed_seconds=time.perf_counter() - _flash_stage_start,
                iteration=int(iteration),
                flash_unknown_hit_count=len(flash_candidates_by_unknown),
                flash_unique_candidate_count=len(flash_candidate_cids),
                flash_candidate_link_count=sum(len(v) for v in flash_candidates_by_unknown.values()),
                **flash_search_stats,
            )
        else:
            flash_candidate_cids = set()

        ms1_fallback_candidates_by_unknown: Dict[str, Dict[str, Dict[str, Any]]] = {}
        if getattr(self.config, 'MS1_FALLBACK_ENABLED', False):
            ms1_fallback_eligible_unknown_ids = [
                uid for uid in process_unknown_ids
                if unknown_to_active_supports.get(str(uid), [])
            ]
            ms1_fallback_candidates_by_unknown = self._search_ms1_fallback_candidates_for_unknowns(
                ms1_fallback_eligible_unknown_ids,
                spectra,
            )
            ms1_fallback_candidate_cids = {
                cid
                for candidate_map in ms1_fallback_candidates_by_unknown.values()
                for cid in candidate_map.keys()
            }
            logger.info(
                "MS1 fallback candidate statistics: matched unknowns=%d, unique candidate CIDs=%d",
                len(ms1_fallback_candidates_by_unknown),
                len(ms1_fallback_candidate_cids),
            )
        else:
            ms1_fallback_candidate_cids = set()
        if phase4c_independent_library_mode:
            ms1_fallback_candidates_by_unknown = {}
            ms1_fallback_candidate_cids = set()

        pathway_unknown_candidate_cap = int(getattr(self.config, 'PATHWAY_MAX_CANDIDATES_PER_UNKNOWN', 0) or 0)
        streaming_pathway_ms1_prefilter = bool(
            getattr(self.config, 'PATHWAY_MS1_PREFILTER_BEFORE_SCORING_ENABLED', True)
        )
        if streaming_pathway_ms1_prefilter:
            _pathway_ms1_scoring_prefilter_start = time.perf_counter()
            _cv_record_runtime_stage(
                "pathway_ms1_scoring_prefilter_started",
                "started",
                iteration=int(iteration),
                pathway_unknown_count=len(process_unknown_ids),
                pathway_candidate_universe_count=len(reachable_candidate_cids),
                pathway_union_mode='streaming_mass_intersection',
            )
            unknown_to_pathway_candidate_cids, pathway_ms1_scoring_prefilter_stats = (
                MetaboliteIdentifier._stream_filter_unknown_pathway_candidates_by_ms1(
                    process_unknown_ids,
                    unknown_to_active_supports,
                    seed_id_to_cid,
                    seed_path_cache,
                    reachable_candidate_cids,
                    spectra,
                    cid_to_smiles,
                    annotation_lookup,
                    self.config,
                    sigma_ppm=float(score_calibration.get('sigma_ppm', self.config.MZ_SIGMA_PPM_FALLBACK)),
                    pathway_unknown_candidate_cap=pathway_unknown_candidate_cap,
                )
            )
            logger.info(
                "Pathway scoring streaming MS1 prefilter: unknowns=%d -> %d, pairs=%d -> %d, rejected=%d, unique_cids=%d -> %d, marker_bytes=%d",
                int(pathway_ms1_scoring_prefilter_stats.get('pathway_ms1_scoring_prefilter_unknown_count', 0)),
                int(pathway_ms1_scoring_prefilter_stats.get('pathway_ms1_scoring_prefilter_output_unknown_count', 0)),
                int(pathway_ms1_scoring_prefilter_stats.get('pathway_ms1_scoring_prefilter_input_pair_count', 0)),
                int(pathway_ms1_scoring_prefilter_stats.get('pathway_ms1_scoring_prefilter_kept_pair_count', 0)),
                int(pathway_ms1_scoring_prefilter_stats.get('pathway_ms1_scoring_prefilter_rejected_pair_count', 0)),
                int(pathway_ms1_scoring_prefilter_stats.get('pathway_ms1_scoring_prefilter_input_unique_candidate_count', 0)),
                int(pathway_ms1_scoring_prefilter_stats.get('pathway_ms1_scoring_prefilter_kept_unique_candidate_count', 0)),
                int(pathway_ms1_scoring_prefilter_stats.get('pathway_ms1_scoring_prefilter_streaming_marker_bytes', 0)),
            )
            _cv_record_runtime_stage(
                "pathway_ms1_scoring_prefilter_finished",
                "finished",
                elapsed_seconds=time.perf_counter() - _pathway_ms1_scoring_prefilter_start,
                iteration=int(iteration),
                **pathway_ms1_scoring_prefilter_stats,
            )
        else:
            unknown_to_pathway_candidate_cids = {}
            pathway_unknown_candidate_truncated_count = 0
            for uid in process_unknown_ids:
                rescue_candidate_cids: Set[str] = set()
                for support in unknown_to_active_supports.get(str(uid), []):
                    seed_cid = seed_id_to_cid.get(str(support.source_seed_id))
                    if seed_cid and seed_cid in seed_path_cache:
                        if pathway_unknown_candidate_cap > 0:
                            for candidate_cid in seed_path_cache[seed_cid].keys():
                                rescue_candidate_cids.add(candidate_cid)
                                if len(rescue_candidate_cids) >= pathway_unknown_candidate_cap:
                                    break
                            if len(rescue_candidate_cids) >= pathway_unknown_candidate_cap:
                                pathway_unknown_candidate_truncated_count += 1
                                break
                        else:
                            rescue_candidate_cids.update(seed_path_cache[seed_cid].keys())
                if rescue_candidate_cids:
                    unknown_to_pathway_candidate_cids[str(uid)] = rescue_candidate_cids
            pathway_ms1_scoring_prefilter_stats = {
                'pathway_ms1_scoring_prefilter_enabled': False,
                'pathway_ms1_scoring_prefilter_input_pair_count': int(
                    sum(len(cids or set()) for cids in unknown_to_pathway_candidate_cids.values())
                ),
                'pathway_unknown_candidate_cap': int(pathway_unknown_candidate_cap),
                'pathway_unknown_candidate_truncated_count': int(pathway_unknown_candidate_truncated_count),
            }
        if phase4c_independent_library_mode:
            unknown_to_pathway_candidate_cids = {}
            pathway_ms1_scoring_prefilter_stats = {
                **dict(pathway_ms1_scoring_prefilter_stats or {}),
                'phase4c_independent_flash_local_mode': True,
                'pathway_candidate_generation_disabled_for_phase4c': True,
                'pathway_ms1_scoring_prefilter_input_pair_count': 0,
                'pathway_ms1_scoring_prefilter_kept_pair_count': 0,
                'pathway_unknown_candidate_cap': int(pathway_unknown_candidate_cap),
            }

        path_only_candidate_cids: Set[str] = {
            candidate_cid
            for candidate_cids in unknown_to_pathway_candidate_cids.values()
            for candidate_cid in candidate_cids
        }
        if flash_candidate_cids:
            logger.info(
                "Unknown-level pathway rescue retained alongside Flash hits: unknowns_with_pathway=%d, unique_pathway_cids=%d",
                len(unknown_to_pathway_candidate_cids),
                len(path_only_candidate_cids),
            )

        pathway_first_candidates = bool(getattr(self.config, 'PATHWAY_FIRST_CANDIDATE_GENERATION', True))
        if pathway_first_candidates:
            effective_flash_candidate_cids = set(flash_candidate_cids) & set(path_only_candidate_cids)
            effective_ms1_fallback_candidate_cids = (
                set(ms1_fallback_candidate_cids)
                if bool(getattr(self.config, 'PATHWAY_FIRST_ALLOW_MS1_FALLBACK_CANDIDATES', False))
                else set()
            )
            logger.info(
                "Pathway-first candidate generation enabled: pathway_cids=%d, flash_overlap_cids=%d, flash_only_excluded_cids=%d, ms1_fallback_included_cids=%d",
                len(path_only_candidate_cids),
                len(effective_flash_candidate_cids),
                len(set(flash_candidate_cids) - set(effective_flash_candidate_cids)),
                len(effective_ms1_fallback_candidate_cids),
            )
        else:
            effective_flash_candidate_cids = set(flash_candidate_cids)
            effective_ms1_fallback_candidate_cids = set(ms1_fallback_candidate_cids)

        all_candidate_cids = set(path_only_candidate_cids) | set(effective_flash_candidate_cids) | set(effective_ms1_fallback_candidate_cids)
        targeted_pathway_spectral_candidates_by_unknown: Dict[str, Dict[str, Dict[str, Any]]] = {}
        if getattr(self.flash_reference_searcher, 'supports_lazy_library_loading', lambda: False)():
            pathway_preload_candidate_cids = set(path_only_candidate_cids)
            pathway_ms1_prefilter_stats: Dict[str, Any] = {}
            if (
                pathway_preload_candidate_cids
                and bool(getattr(self.config, 'HDF5_LAZY_PATHWAY_MS1_PREFILTER_ENABLED', True))
            ):
                pathway_preload_candidate_cids, pathway_ms1_prefilter_stats = (
                    MetaboliteIdentifier._filter_pathway_hdf5_preload_candidates_by_ms1(
                        unknown_to_pathway_candidate_cids,
                        spectra,
                        cid_to_smiles,
                        annotation_lookup,
                        self.config,
                    )
                )
                logger.info(
                    "Pathway HDF5 MS1 prefilter: candidates=%d, kept=%d, rejected=%d, missing_exact_mass=%d",
                    int(pathway_ms1_prefilter_stats.get('pathway_candidate_count', len(path_only_candidate_cids))),
                    int(pathway_ms1_prefilter_stats.get('pathway_hdf5_ms1_prefilter_kept_count', len(pathway_preload_candidate_cids))),
                    int(pathway_ms1_prefilter_stats.get('pathway_hdf5_ms1_prefilter_rejected_count', 0)),
                    int(pathway_ms1_prefilter_stats.get('pathway_hdf5_ms1_prefilter_exact_mass_missing_count', 0)),
            )
            score_mode_requires_flash_spectra = (
                SimilarityCalculator.normalize_ms2_score_mode(getattr(self.config, 'MS2_SCORE_MODE', 'msdial-like'))
                in {'msdial-like', 'asfam_ms2_no_rt'}
            )
            flash_spectral_preload_candidate_cids = (
                set(effective_flash_candidate_cids)
                if (
                    bool(getattr(self.config, 'HDF5_LAZY_LOAD_FLASH_TOPN_SPECTRA', False))
                    or score_mode_requires_flash_spectra
                )
                else set()
            )
            ms1_fallback_spectral_preload_candidate_cids = (
                set(effective_ms1_fallback_candidate_cids)
                if (
                    getattr(self.config, 'MS1_FALLBACK_ENABLED', False)
                    and getattr(self.config, 'MS1_FALLBACK_LOAD_LIBRARY_ENTRIES', False)
                )
                else set()
            )
            preload_candidate_cids = (
                set(pathway_preload_candidate_cids)
                | set(flash_spectral_preload_candidate_cids)
                | set(ms1_fallback_spectral_preload_candidate_cids)
                | set(active_seed_cids)
            )
            _hdf5_stage_start = time.perf_counter()
            _cv_record_runtime_stage(
                "hdf5_lazy_load_started",
                "started",
                iteration=int(iteration),
                preload_candidate_count=len(preload_candidate_cids),
                all_candidate_count=len(all_candidate_cids),
                pathway_preload_candidate_count=len(pathway_preload_candidate_cids),
                flash_spectral_preload_candidate_count=len(flash_spectral_preload_candidate_cids),
                ms1_fallback_spectral_preload_candidate_count=len(ms1_fallback_spectral_preload_candidate_cids),
                active_seed_preload_candidate_count=len(active_seed_cids),
                **pathway_ms1_prefilter_stats,
            )
            lazy_rt, lazy_peaks, lazy_entries, lazy_meta = self.flash_reference_searcher.load_library_entries_for_candidates(
                preload_candidate_cids,
                annotation_lookup=annotation_lookup,
                metadata_hint=flash_metadata_cache,
                ce_target=self.config.PRED_LIB_CE_TARGET,
            )
            lazy_stats = dict(getattr(self.flash_reference_searcher, 'last_lazy_load_stats', {}) or {})
            if lazy_rt or lazy_peaks or lazy_entries or lazy_meta:
                cid_to_rt = dict(cid_to_rt)
                cid_to_rt.update(lazy_rt)
                cid_to_peaks = dict(cid_to_peaks)
                cid_to_peaks.update(lazy_peaks)
                cid_to_library_entries = dict(cid_to_library_entries)
                cid_to_library_entries.update(lazy_entries)
                merged_meta = dict(flash_metadata_cache)
                for cid, meta in lazy_meta.items():
                    base = dict(merged_meta.get(cid, {}))
                    for key, value in meta.items():
                        if value not in (None, '', []):
                            base[key] = value
                    merged_meta[cid] = base
                flash_metadata_cache = merged_meta
                logger.info(
                    "Lazy HDF5 candidate-spectrum loading complete: candidates=%d, entries=%d, default_rt=%d",
                    len(lazy_entries),
                    sum(len(v) for v in lazy_entries.values()),
                    len(lazy_rt),
                )
            if lazy_stats:
                logger.info(
                    "HDF5 lazy load stats: requested=%d, cache_hits=%d, hdf5_lookup=%d, hdf5_loaded=%d, hdf5_entries=%d, returned_entries=%d, cache_size=%d",
                    int(lazy_stats.get('requested_candidate_count', len(preload_candidate_cids))),
                    int(lazy_stats.get('cache_hit_candidate_count', 0)),
                    int(lazy_stats.get('hdf5_lookup_candidate_count', 0)),
                    int(lazy_stats.get('hdf5_loaded_candidate_count', len(lazy_entries))),
                    int(lazy_stats.get('hdf5_entry_count', sum(len(v) for v in lazy_entries.values()))),
                    int(lazy_stats.get('returned_entry_count', sum(len(v) for v in lazy_entries.values()))),
                    int(lazy_stats.get('cache_size', 0)),
                )
            _cv_record_runtime_stage(
                "hdf5_lazy_load_finished",
                "finished",
                elapsed_seconds=time.perf_counter() - _hdf5_stage_start,
                iteration=int(iteration),
                hdf5_candidate_count=len(lazy_entries),
                hdf5_entry_count=sum(len(v) for v in lazy_entries.values()),
                hdf5_default_rt_count=len(lazy_rt),
                pathway_preload_candidate_count=len(pathway_preload_candidate_cids),
                flash_spectral_preload_candidate_count=len(flash_spectral_preload_candidate_cids),
                ms1_fallback_spectral_preload_candidate_count=len(ms1_fallback_spectral_preload_candidate_cids),
                **pathway_ms1_prefilter_stats,
                **{f"hdf5_lazy_{key}": value for key, value in lazy_stats.items()},
            )
            if getattr(self.config, 'FLASH_TARGETED_PATHWAY_LOOKUP_ENABLED', True):
                _targeted_pathway_lookup_stage_start = time.perf_counter()
                targeted_pathway_cids = set(path_only_candidate_cids)
                targeted_with_entries = targeted_pathway_cids & set(cid_to_library_entries.keys())
                targeted_with_default_spectrum = targeted_pathway_cids & set(cid_to_peaks.keys())
                targeted_spectral_cids = targeted_with_entries | targeted_with_default_spectrum
                for uid, pathway_candidate_cids in unknown_to_pathway_candidate_cids.items():
                    targeted_hits: Dict[str, Dict[str, Any]] = {}
                    for candidate_cid in sorted(set(pathway_candidate_cids) & targeted_spectral_cids):
                        meta = dict(flash_metadata_cache.get(candidate_cid, {}))
                        targeted_hits[candidate_cid] = {
                            'candidate_id': candidate_cid,
                            'targeted_pathway_spectral_lookup': True,
                            'hdf5_entry_count': len(cid_to_library_entries.get(candidate_cid, []) or []),
                            'lib_rt': cid_to_rt.get(candidate_cid, meta.get('rt', None)),
                            'lib_precursor_mz': meta.get('precursor_mz', None),
                            'adduct': DataLoader._normalize_adduct_text(meta.get('adduct', '')),
                            'pmd_compound_id': meta.get('pmd_compound_id', ''),
                            'inchikey': meta.get('inchikey', ''),
                            'inchikey14': meta.get('inchikey14', ''),
                            'pubchem_cid': meta.get('pubchem_cid', ''),
                            'pms_id': meta.get('pms_id', ''),
                            'compound_name': meta.get('compound_name', ''),
                            'smiles': meta.get('smiles', ''),
                        }
                    if targeted_hits:
                        targeted_pathway_spectral_candidates_by_unknown[str(uid)] = targeted_hits
                logger.info(
                    "Targeted pathway HDF5 candidate generation: pathway_cids=%d, with_library_entries=%d, with_default_spectrum=%d, unknowns_with_candidates=%d, candidate_links=%d",
                    len(targeted_pathway_cids),
                    len(targeted_with_entries),
                    len(targeted_with_default_spectrum),
                    len(targeted_pathway_spectral_candidates_by_unknown),
                    sum(len(v) for v in targeted_pathway_spectral_candidates_by_unknown.values()),
                )
                _cv_record_runtime_stage(
                    "targeted_pathway_hdf5_lookup_finished",
                    "finished",
                    elapsed_seconds=time.perf_counter() - _targeted_pathway_lookup_stage_start,
                    iteration=int(iteration),
                    pathway_candidate_count=len(targeted_pathway_cids),
                    pathway_hdf5_entry_candidate_count=len(targeted_with_entries),
                    pathway_hdf5_default_spectrum_candidate_count=len(targeted_with_default_spectrum),
                    targeted_pathway_unknown_count=len(targeted_pathway_spectral_candidates_by_unknown),
                    targeted_pathway_candidate_link_count=sum(len(v) for v in targeted_pathway_spectral_candidates_by_unknown.values()),
                )

        if getattr(self.config, 'USE_SEED_SCORE_CALIBRATION', True):
            score_calibration = self._estimate_score_calibration(seeds, spectra, cid_to_smiles, cid_to_rt, self.config)
        else:
            score_calibration = {
                'sigma_ppm': float(self.config.MZ_SIGMA_PPM_FALLBACK),
                'sigma_rt': float(self.config.RT_SIGMA_FALLBACK),
                'n_seed_ppm': 0,
                'n_seed_rt': 0,
            }
        logger.info(
            "Score calibration parameters: sigma_ppm=%.4f ppm (n=%d), sigma_rt=%.4f min (n=%d)",
            score_calibration['sigma_ppm'], score_calibration['n_seed_ppm'],
            score_calibration['sigma_rt'], score_calibration['n_seed_rt']
        )
        _candidate_cache_stage_start = time.perf_counter()
        _cv_record_runtime_stage(
            "candidate_cache_started",
            "started",
            iteration=int(iteration),
            all_candidate_count=len(all_candidate_cids),
        )
        candidate_cache = self._prepare_candidate_cache(
            all_candidate_cids,
            cid_to_smiles,
            cid_to_rt,
            cid_to_peaks,
            cid_to_library_entries,
            self.config,
            flash_metadata_cache=flash_metadata_cache,
            annotation_lookup=annotation_lookup,
        )
        logger.info(
            f"Candidate-cache precompilation complete: {len(candidate_cache)} / "
            f"{len(all_candidate_cids)} candidates are available for scoring"
        )

        _cv_record_runtime_stage(
            "candidate_cache_finished",
            "finished",
            elapsed_seconds=time.perf_counter() - _candidate_cache_stage_start,
            iteration=int(iteration),
            candidate_cache_count=len(candidate_cache),
            all_candidate_count=len(all_candidate_cids),
        )

        batch_size = max(int(getattr(self.config, 'PARALLEL_BATCH_SIZE', 64)), 1)
        unknown_chunks = self._chunk_list(process_unknown_ids, batch_size)
        logger.info(
            f"Parallel chunking: {len(process_unknown_ids)} unknowns -> {len(unknown_chunks)} chunks, "
            f"batch_size={batch_size}, n_jobs={self.config.NUM_PROCESSES}"
        )

        parallel_backend = str(getattr(self.config, 'PARALLEL_BACKEND', 'processes') or 'processes').strip().lower()
        parallel_kwargs: Dict[str, Any] = {'n_jobs': self.config.NUM_PROCESSES, 'batch_size': 1}
        if parallel_backend in {'thread', 'threads', 'threading'}:
            parallel_kwargs['backend'] = 'threading'
            logger.info("Parallel backend override: threading (avoids process pickle for large pathway graphs)")

        def _run_parallel_chunks(parallel_kwargs_local: Dict[str, Any]):
            return Parallel(**parallel_kwargs_local)(
            delayed(MetaboliteIdentifier._process_unknown_chunk)(
                unknown_ids_chunk=unknown_chunk,
                morgan_radius=self.config.MORGAN_RADIUS,
                seed_id_to_cid=seed_id_to_cid,
                cid_to_seed_id=cid_to_seed_id,
                seed_confidence_map=seed_confidence_map,
                score_calibration=score_calibration,
                iteration=iteration,
                config=self.config,
                spectra={uid: spectra[uid] for uid in unknown_chunk if uid in spectra},
                unknown_to_active_supports={uid: unknown_to_active_supports.get(uid, []) for uid in unknown_chunk},
                seed_path_cache={
                    seed_cid: seed_path_cache[seed_cid]
                    for seed_cid in {
                        seed_id_to_cid.get(seed_id)
                        for uid in unknown_chunk
                        for support in unknown_to_active_supports.get(uid, [])
                        for seed_id in [support.source_seed_id]
                        if seed_id in seed_id_to_cid and seed_id_to_cid.get(seed_id) in seed_path_cache
                    }
                },
                candidate_cache={
                    cid: candidate_cache[cid]
                    for cid in (
                        {
                            candidate_cid
                            for uid in unknown_chunk
                            for candidate_cid in unknown_to_pathway_candidate_cids.get(str(uid), set())
                            if candidate_cid in candidate_cache
                        }
                        |
                        {
                            candidate_cid
                            for uid in unknown_chunk
                            for candidate_cid in flash_candidates_by_unknown.get(uid, {}).keys()
                            if candidate_cid in candidate_cache
                        }
                        |
                        {
                            candidate_cid
                            for uid in unknown_chunk
                            for candidate_cid in targeted_pathway_spectral_candidates_by_unknown.get(uid, {}).keys()
                            if candidate_cid in candidate_cache
                        }
                        |
                        {
                            candidate_cid
                            for uid in unknown_chunk
                            for candidate_cid in ms1_fallback_candidates_by_unknown.get(uid, {}).keys()
                            if candidate_cid in candidate_cache
                        }
                    )
                },
                pathway_candidate_filter_by_unknown={
                    uid: set(unknown_to_pathway_candidate_cids.get(str(uid), set()))
                    for uid in unknown_chunk
                    if str(uid) in unknown_to_pathway_candidate_cids
                },
                flash_candidates_by_unknown={
                    uid: flash_candidates_by_unknown.get(uid, {})
                    for uid in unknown_chunk
                    if uid in flash_candidates_by_unknown
                },
                targeted_pathway_spectral_candidates_by_unknown={
                    uid: targeted_pathway_spectral_candidates_by_unknown.get(uid, {})
                    for uid in unknown_chunk
                    if uid in targeted_pathway_spectral_candidates_by_unknown
                },
                ms1_fallback_candidates_by_unknown={
                    uid: ms1_fallback_candidates_by_unknown.get(uid, {})
                    for uid in unknown_chunk
                    if uid in ms1_fallback_candidates_by_unknown
                },
                seed_cid_to_smiles={
                    seed_cid: cid_to_smiles.get(seed_cid, '')
                    for seed_cid in {
                        seed_id_to_cid.get(seed_id)
                        for uid in unknown_chunk
                        for support in unknown_to_active_supports.get(uid, [])
                        for seed_id in [support.source_seed_id]
                        if seed_id in seed_id_to_cid and seed_id_to_cid.get(seed_id)
                    }
                }
            ) for unknown_chunk in tqdm(
                unknown_chunks,
                desc=f"Processing unknown chunks in parallel (iteration {iteration + 1})",
            )
            )

        attempts: List[Tuple[str, Dict[str, Any]]] = [('configured', parallel_kwargs)]
        if parallel_kwargs.get('backend') != 'threading':
            threading_kwargs = dict(parallel_kwargs)
            threading_kwargs['backend'] = 'threading'
            attempts.append(('threading_fallback', threading_kwargs))
        if int(parallel_kwargs.get('n_jobs', 1) or 1) != 1:
            attempts.append(('sequential_fallback', {'n_jobs': 1, 'batch_size': 1}))

        parallel_results = None
        last_permission_error: Optional[PermissionError] = None
        for attempt_name, attempt_kwargs in attempts:
            try:
                _parallel_stage_start = time.perf_counter()
                _cv_record_runtime_stage(
                    "parallel_scoring_started",
                    "started",
                    iteration=int(iteration),
                    attempt=attempt_name,
                    process_unknown_count=len(process_unknown_ids),
                    chunk_count=len(unknown_chunks),
                    n_jobs=int(attempt_kwargs.get('n_jobs', 1) or 1),
                    backend=str(attempt_kwargs.get('backend', 'processes')),
                    pathway_candidate_pair_count=sum(len(cids or set()) for cids in unknown_to_pathway_candidate_cids.values()),
                    pathway_candidate_unknown_count=sum(1 for cids in unknown_to_pathway_candidate_cids.values() if cids),
                    **pathway_ms1_scoring_prefilter_stats,
                )
                parallel_results = _run_parallel_chunks(attempt_kwargs)
                _ms2_cache_stats = MetaboliteIdentifier.get_ms2_result_cache_stats()
                _ms2_cache_stats['enabled'] = bool(getattr(self.config, 'MS2_RESULT_CACHE_ENABLED', True))
                _cv_record_runtime_stage(
                    "parallel_scoring_finished",
                    "finished",
                    elapsed_seconds=time.perf_counter() - _parallel_stage_start,
                    iteration=int(iteration),
                    attempt=attempt_name,
                    chunk_result_count=len(parallel_results or []),
                    ms2_result_cache_stats=_ms2_cache_stats,
                )
                if attempt_name != 'configured':
                    logger.warning("Parallel backend fallback succeeded: %s", attempt_name)
                break
            except PermissionError as exc:
                last_permission_error = exc
                logger.warning(
                    "Parallel backend attempt failed with permission error (%s); trying next fallback if available: %s",
                    attempt_name,
                    exc,
                )
        if parallel_results is None:
            if last_permission_error is not None:
                raise last_permission_error
            parallel_results = []

        for chunk_results in parallel_results:
            for unknown_id, scoring_results in chunk_results:
                if scoring_results:
                    results[unknown_id] = scoring_results

        _network_advantage_stage_start = time.perf_counter()
        _cv_record_runtime_stage(
            "network_advantage_started",
            "started",
            iteration=int(iteration),
            result_unknown_count=len(results),
        )
        valid_feature_ids = set(str(feature_id) for feature_id in spectra.keys())
        valid_feature_ids.update(seeds['compound_id'].astype(str) if 'compound_id' in seeds.columns else [])
        valid_feature_ids.update(unknowns['compound_id'].astype(str) if 'compound_id' in unknowns.columns else [])
        results = self.annotate_network_advantage_scores(
            results,
            pathway_graph,
            self.config,
            valid_feature_ids=valid_feature_ids,
        )
        _cv_record_runtime_stage(
            "network_advantage_finished",
            "finished",
            elapsed_seconds=time.perf_counter() - _network_advantage_stage_start,
            iteration=int(iteration),
            result_unknown_count=len(results),
        )
        total_candidates = sum(len(res) for res in results.values())
        logger.info(
            f"Pathway search for iteration {iteration + 1} complete: processed {len(results)} "
            f"unknown signals and generated {total_candidates} candidates"
        )
        return results

    @staticmethod
    def _process_unknown_chunk(unknown_ids_chunk: List[str],
                               morgan_radius: int,
                               seed_id_to_cid: Dict[str, str],
                               cid_to_seed_id: Dict[str, str],
                               seed_confidence_map: Dict[str, float],
                               score_calibration: Dict[str, float],
                               iteration: int,
                               config: Config,
                               spectra: Dict[str, SpectrumData],
                               unknown_to_active_supports: Dict[str, List[SupportRecord]],
                               seed_path_cache: Dict[str, Dict[str, int]],
                               candidate_cache: Dict[str, Dict[str, Any]],
                               pathway_candidate_filter_by_unknown: Optional[Dict[str, Set[str]]],
                               flash_candidates_by_unknown: Dict[str, Dict[str, Dict[str, Any]]],
                               targeted_pathway_spectral_candidates_by_unknown: Dict[str, Dict[str, Dict[str, Any]]],
                               ms1_fallback_candidates_by_unknown: Dict[str, Dict[str, Dict[str, Any]]],
                               seed_cid_to_smiles: Dict[str, str]) -> List[Tuple[str, List[ScoringResult]]]:
        similarity_calc = SimilarityCalculator(morgan_radius)
        sigma_ppm = float(score_calibration.get('sigma_ppm', config.MZ_SIGMA_PPM_FALLBACK))
        sigma_rt = float(score_calibration.get('sigma_rt', config.RT_SIGMA_FALLBACK))
        chunk_results: List[Tuple[str, List[ScoringResult]]] = []

        for unknown_id in unknown_ids_chunk:
            if unknown_id not in spectra:
                logger.warning(f"Skipping unknown signal {unknown_id}: no spectral data")
                chunk_results.append((unknown_id, []))
                continue

            unknown_spec = spectra[unknown_id]
            unknown_prepared = SimilarityCalculator.prepare_spectrum_payload(unknown_spec.ms2_mz, unknown_spec.ms2_intensity)
            unknown_neutral_loss_prepared = SimilarityCalculator.prepare_neutral_loss_payload(
                unknown_spec.precursor_mz,
                unknown_spec.ms2_mz,
                unknown_spec.ms2_intensity,
            )
            flash_hits_for_unknown = flash_candidates_by_unknown.get(str(unknown_id), {})
            targeted_pathway_hits_for_unknown = targeted_pathway_spectral_candidates_by_unknown.get(str(unknown_id), {})
            ms1_fallback_hits_for_unknown = ms1_fallback_candidates_by_unknown.get(str(unknown_id), {})
            connected_seed_entries = unknown_to_active_supports.get(str(unknown_id), [])
            phase4c_independent_library_mode = bool(getattr(config, 'PHASE4C_INDEPENDENT_FLASH_LOCAL_MODE', False))
            if phase4c_independent_library_mode:
                connected_seed_entries = []
                targeted_pathway_hits_for_unknown = {}
                ms1_fallback_hits_for_unknown = {}
            if len(connected_seed_entries) == 0 and not flash_hits_for_unknown and not targeted_pathway_hits_for_unknown and not ms1_fallback_hits_for_unknown:
                logger.debug(f"Skipping unknown signal {unknown_id}: no seed network neighbors")
                chunk_results.append((unknown_id, []))
                continue

            best_support_by_seed: Dict[str, SupportRecord] = {}
            for support in connected_seed_entries:
                seed_id = str(support.source_seed_id)
                edge_score = float(support.edge_score_norm if support.edge_score_norm is not None else (support.edge_score_raw or 0.0))
                prev = best_support_by_seed.get(seed_id)
                prev_score = float(prev.edge_score_norm if prev and prev.edge_score_norm is not None else (prev.edge_score_raw or 0.0)) if prev is not None else float('-inf')
                if edge_score > prev_score:
                    best_support_by_seed[seed_id] = support

            connected_seeds = list(best_support_by_seed.keys())
            connected_seed_cids = [seed_id_to_cid.get(seed_id) for seed_id in connected_seeds if seed_id in seed_id_to_cid]
            connected_seed_cids = [cid for cid in connected_seed_cids if cid]
            if not connected_seed_cids and not flash_hits_for_unknown and not targeted_pathway_hits_for_unknown and not ms1_fallback_hits_for_unknown:
                chunk_results.append((unknown_id, []))
                continue

            pathway_candidate_filter: Optional[Set[str]] = None
            if pathway_candidate_filter_by_unknown is not None and str(unknown_id) in pathway_candidate_filter_by_unknown:
                pathway_candidate_filter = set(pathway_candidate_filter_by_unknown.get(str(unknown_id), set()) or set())
            pathway_neighbors_with_distances: Dict[str, Dict[str, int]] = defaultdict(dict)
            for seed_cid in connected_seed_cids:
                for candidate_cid, distance in seed_path_cache.get(seed_cid, {}).items():
                    if pathway_candidate_filter is not None and str(candidate_cid) not in pathway_candidate_filter:
                        continue
                    prev_d = pathway_neighbors_with_distances[candidate_cid].get(seed_cid)
                    if prev_d is None or prev_d > distance:
                        pathway_neighbors_with_distances[candidate_cid][seed_cid] = int(distance)

            if len(pathway_neighbors_with_distances) == 0 and not flash_hits_for_unknown and not targeted_pathway_hits_for_unknown and not ms1_fallback_hits_for_unknown:
                logger.debug(
                    f"Skipping unknown signal {unknown_id}: no pathway neighbors within "
                    f"{config.PATHWAY_MAX_DISTANCE} steps and no Flash candidates"
                )
                chunk_results.append((unknown_id, []))
                continue

            seed_infos: List[Tuple[SupportRecord, str, str, float, float]] = []
            for seed_id in connected_seeds:
                support = best_support_by_seed.get(seed_id)
                if support is None:
                    continue
                seed_cid = seed_id_to_cid.get(seed_id)
                if not seed_cid:
                    continue
                edge_evidence = MetaboliteIdentifier._normalize_network_edge(
                    edge_score=float(support.edge_score_norm if support.edge_score_norm is not None else (support.edge_score_raw or 0.0)),
                    edge_type=str(support.edge_type or 'generic'),
                    n_matched_peaks=int(support.matched_peaks or 0),
                    dp_threshold=config.SIMILARITY_NETWORK_MIN_DP,
                    corr_threshold=max(config.CORRELATION_NETWORK_MIN_ABS_SCORE, config.NEIGHBOR_CORR_THRESHOLD),
                    matched_peak_target=config.NEIGHBOR_MATCHED_PEAK_TARGET
                )
                seed_smiles = seed_cid_to_smiles.get(seed_cid, '')
                seed_conf = float(np.clip(seed_confidence_map.get(seed_id, 1.0), 0.0, 1.0))
                if edge_evidence > 0:
                    seed_infos.append((support, seed_cid, seed_smiles, edge_evidence, seed_conf))

            pathway_candidate_ids = list(pathway_neighbors_with_distances.keys())
            targeted_pathway_candidate_ids = list(targeted_pathway_hits_for_unknown.keys())
            pathway_first_candidates = bool(getattr(config, 'PATHWAY_FIRST_CANDIDATE_GENERATION', True))
            ms1_fallback_candidate_ids = (
                list(ms1_fallback_hits_for_unknown.keys())
                if (
                    not pathway_first_candidates
                    or bool(getattr(config, 'PATHWAY_FIRST_ALLOW_MS1_FALLBACK_CANDIDATES', False))
                )
                else []
            )
            if flash_hits_for_unknown:
                flash_candidate_ids = list(flash_hits_for_unknown.keys())
                if pathway_first_candidates:
                    filtered_flash_candidate_ids = [
                        cid for cid in flash_candidate_ids
                        if cid in pathway_neighbors_with_distances
                    ]
                else:
                    filtered_flash_candidate_ids = list(flash_candidate_ids)
                if (not pathway_first_candidates) and getattr(config, 'FLASH_REQUIRE_PATHWAY_OVERLAP', False):
                    intersect_ids = []
                    for cid in flash_candidate_ids:
                        candidate_entry = candidate_cache.get(cid)
                        matched_seed_distance_map, _ = MetaboliteIdentifier._collect_candidate_seed_distances(
                            cid,
                            candidate_entry,
                            pathway_neighbors_with_distances,
                        )
                        if matched_seed_distance_map:
                            intersect_ids.append(cid)
                    if intersect_ids:
                        filtered_flash_candidate_ids = intersect_ids
                    elif not getattr(config, 'FLASH_ALLOW_LIBRARY_ONLY_FALLBACK', True):
                        filtered_flash_candidate_ids = []
                candidate_ids = list(dict.fromkeys(pathway_candidate_ids + targeted_pathway_candidate_ids + filtered_flash_candidate_ids + ms1_fallback_candidate_ids))
            else:
                candidate_ids = list(dict.fromkeys(pathway_candidate_ids + targeted_pathway_candidate_ids + ms1_fallback_candidate_ids))

            if not candidate_ids:
                chunk_results.append((unknown_id, []))
                continue

            scoring_results: List[ScoringResult] = []
            for cid in candidate_ids:
                candidate_entry = candidate_cache.get(cid)
                if candidate_entry is None:
                    continue

                smiles = candidate_entry.get('smiles', '')
                exact_mass = candidate_entry.get('exact_mass', None)
                predicted_rt = candidate_entry.get('predicted_rt', None)
                prepared_predicted_spec = candidate_entry.get('prepared_spec', None)
                prepared_predicted_nl_spec = candidate_entry.get('prepared_neutral_loss_spec', None)
                multi_ce_specs = candidate_entry.get('prepared_multi_ce_specs', []) or []
                lib_precursor_mz = candidate_entry.get('lib_precursor_mz', None)
                candidate_default_adduct = DataLoader._normalize_adduct_text(candidate_entry.get('default_adduct', ''))
                unknown_adduct = DataLoader._normalize_adduct_text(getattr(unknown_spec, 'adduct', ''))

                flash_hit = flash_hits_for_unknown.get(cid)
                targeted_pathway_hit = targeted_pathway_hits_for_unknown.get(cid)
                ms1_fallback_hit = ms1_fallback_hits_for_unknown.get(cid)
                flash_adduct = ''
                if flash_hit is not None:
                    if flash_hit.get('lib_rt', None) is not None and predicted_rt is None:
                        predicted_rt = flash_hit.get('lib_rt')
                    if flash_hit.get('lib_precursor_mz', None) is not None and lib_precursor_mz is None:
                        lib_precursor_mz = flash_hit.get('lib_precursor_mz')
                    flash_adduct = DataLoader._normalize_adduct_text(flash_hit.get('adduct', ''))
                if targeted_pathway_hit is not None:
                    if targeted_pathway_hit.get('lib_rt', None) is not None and predicted_rt is None:
                        predicted_rt = targeted_pathway_hit.get('lib_rt')
                    if targeted_pathway_hit.get('lib_precursor_mz', None) is not None and lib_precursor_mz is None:
                        lib_precursor_mz = targeted_pathway_hit.get('lib_precursor_mz')
                    if not flash_adduct:
                        flash_adduct = DataLoader._normalize_adduct_text(targeted_pathway_hit.get('adduct', ''))

                if exact_mass is not None:
                    ms1_score, predicted_mz, best_adduct, best_ppm = MetaboliteIdentifier._best_adduct_match(
                        exact_mass=float(exact_mass),
                        observed_mz=float(unknown_spec.precursor_mz),
                        sigma_ppm=sigma_ppm,
                        ppm_ceiling=float(config.MS1_PPM_CEILING),
                        adducts=config.ADDUCTS,
                        score_mode=str(getattr(config, 'MS1_SCORE_MODE', 'gaussian')),
                        config=config,
                    )
                else:
                    best_adduct = None
                    best_ppm = None
                    predicted_mz = None
                    ms1_score = 0.0
                requested_adduct = unknown_adduct or (best_adduct or '') or flash_adduct or candidate_default_adduct

                multi_ce_summary = MetaboliteIdentifier._aggregate_multi_ce_match(
                    unknown_prepared,
                    unknown_neutral_loss_prepared,
                    multi_ce_specs,
                    config,
                    target_adduct=requested_adduct,
                    unknown_precursor_mz=float(unknown_spec.precursor_mz),
                    cache_unknown_id=str(unknown_id),
                    cache_candidate_id=str(cid),
                ) if multi_ce_specs else None
                if multi_ce_summary is not None:
                    if multi_ce_summary.get('rt_consensus', None) is not None:
                        predicted_rt = multi_ce_summary.get('rt_consensus')
                    if multi_ce_summary.get('precursor_mz_consensus', None) is not None and lib_precursor_mz is None:
                        lib_precursor_mz = multi_ce_summary.get('precursor_mz_consensus')

                if exact_mass is None:
                    ms1_score, predicted_mz, best_adduct, best_ppm = MetaboliteIdentifier._best_library_precursor_match(
                        lib_precursor_mz=lib_precursor_mz,
                        observed_mz=float(unknown_spec.precursor_mz),
                        sigma_ppm=sigma_ppm,
                        ppm_ceiling=float(config.MS1_PPM_CEILING),
                        score_mode=str(getattr(config, 'MS1_SCORE_MODE', 'gaussian')),
                    )
                    if not requested_adduct and multi_ce_summary is not None:
                        requested_adduct = (
                            unknown_adduct
                            or flash_adduct
                            or DataLoader._normalize_adduct_text(multi_ce_summary.get('selected_adduct', ''))
                            or candidate_default_adduct
                        )

                best_adduct_prior: Optional[float] = None
                if best_adduct:
                    for adduct_spec in MetaboliteIdentifier._get_adduct_specs(config.ADDUCTS):
                        if DataLoader._normalize_adduct_text(adduct_spec.get('name', '')) == DataLoader._normalize_adduct_text(best_adduct):
                            try:
                                best_adduct_prior = float(adduct_spec.get('prior', 1.0) or 1.0)
                            except Exception:
                                best_adduct_prior = None
                            break
                adduct_prior_used_in_ms1 = bool(
                    best_adduct_prior is not None and MetaboliteIdentifier._adduct_prior_used_in_ms1(config)
                )
                ms1_mass_accuracy_score = MetaboliteIdentifier._ms1_mass_accuracy_score_from_ppm(
                    best_ppm,
                    sigma_ppm=sigma_ppm,
                    ppm_ceiling=float(config.MS1_PPM_CEILING),
                    score_mode=str(getattr(config, 'MS1_SCORE_MODE', 'gaussian')),
                )
                if ms1_mass_accuracy_score <= 0 and ms1_score > 0:
                    ms1_mass_accuracy_score = MetaboliteIdentifier._clip01(ms1_score)

                if ms1_score <= 0 or predicted_mz is None:
                    continue

                seed_distance_map, matched_pathway_aliases = MetaboliteIdentifier._collect_candidate_seed_distances(
                    cid,
                    candidate_entry,
                    pathway_neighbors_with_distances,
                )
                assoc_seed_cids = set(seed_distance_map.keys())
                min_distance = min(seed_distance_map.values()) if seed_distance_map else config.PATHWAY_MAX_DISTANCE + 1
                associated_seeds = [(cid_to_seed_id.get(s_cid, 'Unknown'), s_cid) for s_cid in assoc_seed_cids]
                targeted_pathway_spectral_hit = (
                    bool(getattr(config, 'FLASH_TARGETED_PATHWAY_LOOKUP_ENABLED', True))
                    and (targeted_pathway_hit is not None or flash_hit is None)
                    and bool(seed_distance_map)
                    and (bool(multi_ce_specs) or prepared_predicted_spec is not None)
                )

                ms2_score = 0.0
                ms2_prob_for_fusion: Optional[float] = 0.0
                spectrum_match_mode = ''
                ms2_score_method = SimilarityCalculator.normalize_ms2_score_mode(getattr(config, 'MS2_SCORE_MODE', 'msdial-like'))
                ms2_peak_match_mode = ''
                selected_spectrum_adduct = ''
                adduct_fallback_penalty = 1.0
                used_neutral_loss_rescue = False
                precursor_only_fallback = False
                if (
                    multi_ce_summary is not None
                    and multi_ce_summary.get('ms2_prob_for_fusion', None) is not None
                    and multi_ce_summary.get('total_count', 0) > 0
                ):
                    ms2_score = MetaboliteIdentifier._clip01(float(multi_ce_summary.get('ms2_score', 0.0) or 0.0))
                    ms2_prob_for_fusion = multi_ce_summary.get('ms2_prob_for_fusion', ms2_score)
                    spectrum_match_mode = str(multi_ce_summary.get('match_mode', '') or '')
                    ms2_score_method = str(multi_ce_summary.get('score_method', ms2_score_method) or ms2_score_method)
                    ms2_peak_match_mode = str(multi_ce_summary.get('best_entry_match_mode', '') or '')
                    selected_spectrum_adduct = DataLoader._normalize_adduct_text(multi_ce_summary.get('selected_adduct', ''))
                    adduct_fallback_penalty = float(multi_ce_summary.get('fallback_penalty', 1.0) or 1.0)
                    used_neutral_loss_rescue = bool(multi_ce_summary.get('used_neutral_loss_rescue', False))
                elif flash_hit is not None:
                    ms2_score = MetaboliteIdentifier._clip01(float(flash_hit.get('entropy_similarity', 0.0) or 0.0))
                    ms2_prob_for_fusion = ms2_score
                    ms2_score_method = 'flash_entropy'
                    spectrum_match_mode = 'flash_identity'
                    selected_spectrum_adduct = flash_adduct
                elif multi_ce_summary is not None and str(multi_ce_summary.get('match_mode', '')) == 'precursor_only_fallback':
                    ms2_score = 0.0
                    ms2_prob_for_fusion = None
                    spectrum_match_mode = 'precursor_only_fallback'
                    ms2_score_method = str(multi_ce_summary.get('score_method', ms2_score_method) or ms2_score_method)
                    ms2_peak_match_mode = str(multi_ce_summary.get('best_entry_match_mode', '') or '')
                    selected_spectrum_adduct = DataLoader._normalize_adduct_text(multi_ce_summary.get('selected_adduct', ''))
                    adduct_fallback_penalty = float(multi_ce_summary.get('fallback_penalty', 1.0) or 1.0)
                    used_neutral_loss_rescue = bool(multi_ce_summary.get('used_neutral_loss_rescue', False))
                    precursor_only_fallback = True
                else:
                    score_detail = MetaboliteIdentifier._score_prepared_spectrum_match(
                        unknown_prepared,
                        unknown_neutral_loss_prepared,
                        prepared_predicted_spec,
                        prepared_predicted_nl_spec,
                        config,
                        unknown_precursor_mz=float(unknown_spec.precursor_mz),
                        ref_precursor_mz=lib_precursor_mz,
                        cache_unknown_id=str(unknown_id),
                        cache_candidate_id=str(cid),
                        cache_context='single_candidate',
                    )
                    if prepared_predicted_spec is None and not getattr(config, 'PRECURSOR_ONLY_FALLBACK_ENABLED', False):
                        continue
                    if prepared_predicted_spec is None:
                        ms2_score = 0.0
                        ms2_prob_for_fusion = None
                        spectrum_match_mode = 'precursor_only_fallback'
                        precursor_only_fallback = True
                    else:
                        ms2_score = MetaboliteIdentifier._clip01(float(score_detail.get('score', 0.0) or 0.0))
                        ms2_score_method = str(score_detail.get('score_method', ms2_score_method) or ms2_score_method)
                        ms2_peak_match_mode = str(score_detail.get('match_mode', '') or '')
                        used_neutral_loss_rescue = ms2_peak_match_mode == 'neutral_loss_rescue'
                        spectrum_match_mode = 'generic_library_default'
                        if used_neutral_loss_rescue:
                            spectrum_match_mode = 'generic_library_neutral_loss_rescue'
                        elif ms2_peak_match_mode == 'shifted':
                            spectrum_match_mode = 'generic_library_shifted'
                        ms2_prob_for_fusion = ms2_score
                        if (
                            ms2_score <= 0
                            and getattr(config, 'PRECURSOR_ONLY_FALLBACK_ENABLED', False)
                            and requested_adduct
                        ):
                            ms2_prob_for_fusion = None
                            spectrum_match_mode = 'precursor_only_fallback'
                            precursor_only_fallback = True

                pathway_min_ms2 = max(0.0, float(getattr(config, 'PATHWAY_CANDIDATE_MIN_MS2_SCORE', 0.0) or 0.0))
                if pathway_min_ms2 > 0.0 and seed_distance_map:
                    flash_exempt = bool(getattr(config, 'PATHWAY_CANDIDATE_MS2_GATE_FLASH_EXEMPT', True))
                    if not (flash_exempt and (flash_hit is not None or targeted_pathway_spectral_hit)) and ms2_score < pathway_min_ms2:
                        continue

                predicted_rt_raw = predicted_rt

                rt_eval = MetaboliteIdentifier._evaluate_rt_gate(
                    query_rt=float(unknown_spec.rt),
                    predicted_rt_raw=predicted_rt_raw,
                    sigma_rt=sigma_rt,
                    config=config
                )

                if rt_eval['rt_gate_status'] == 'reject_hard':
                    continue

                rt_prob = rt_eval['rt_prob']
                rt_score = MetaboliteIdentifier._clip01(rt_eval['rt_score'])
                predicted_rt_cal = rt_eval['candidate_rt_calibrated']
                delta_rt_raw = rt_eval['delta_rt_raw']
                delta_rt = rt_eval['delta_rt']
                abs_delta_rt = rt_eval['abs_delta_rt']
                rt_gate_status = rt_eval['rt_gate_status']
                rt_gate_factor = rt_eval['rt_gate_factor']
                rt_confidence_cap = rt_eval['rt_confidence_cap']

                ms1_ppm_diff = None
                if predicted_mz is not None and float(predicted_mz) > 0:
                    ms1_ppm_diff = (float(unknown_spec.precursor_mz) - float(predicted_mz)) / float(predicted_mz) * 1e6

                neighbor_summary = MetaboliteIdentifier._aggregate_neighbor_supports(
                    seed_infos=seed_infos,
                    similarity_calc=similarity_calc,
                    candidate_smiles=smiles,
                    seed_distance_map=seed_distance_map,
                    config=config
                )
                candidate_support_trace = neighbor_summary['candidate_support_trace']
                for trace in candidate_support_trace:
                    trace['candidate_cid'] = cid
                    if matched_pathway_aliases:
                        trace['candidate_pathway_alias'] = matched_pathway_aliases[0]
                top_support_records = neighbor_summary['top_support_records']
                neighbor_score = MetaboliteIdentifier._clip01(neighbor_summary['neighbor_score'])
                neighbor_prob_for_fusion = neighbor_summary['neighbor_prob_for_fusion']
                neighbor_used_in_fusion = bool(neighbor_summary['neighbor_used_in_fusion'])
                neighbor_evidence_mode = str(neighbor_summary['neighbor_evidence_mode'])
                neighbor_struct_support_count = int(neighbor_summary['struct_support_count'])
                neighbor_path_only_support_count = int(neighbor_summary['path_only_support_count'])
                neighbor_fusion_policy = str(neighbor_summary.get('neighbor_fusion_policy', '') or '').strip()
                neighbor_score_raw = neighbor_summary.get('neighbor_score_raw', None)
                neighbor_score_direct = neighbor_summary.get('neighbor_score_direct', None)
                neighbor_score_frontier = neighbor_summary.get('neighbor_score_frontier', None)
                neighbor_frontier_supplement = neighbor_summary.get('neighbor_frontier_supplement', None)

                support_modes = sorted({str(x.get('support_mode', '')) for x in top_support_records if str(x.get('support_mode', '')).strip()})
                support_mode = support_modes[0] if len(support_modes) == 1 else ('hybrid' if len(support_modes) > 1 else '')
                support_seed_ids_all = _canonical_support_feature_ids(
                    top_support_records,
                    field_name='source_seed_id',
                    context='Candidate support source seed',
                )
                support_bridges_all = _canonical_support_feature_ids(
                    top_support_records,
                    field_name='bridge_id',
                    context='Candidate support bridge',
                )
                root_ids_union = sorted({
                    require_feature_id(rid.strip(), context='Candidate support root seed')
                    for support_row in top_support_records
                    for root_text in [support_row.get('source_root_ids', '')]
                    if root_text is not None and str(root_text).strip().lower() not in {'', 'nan', 'none', 'null', '<na>'}
                    for rid in str(root_text).split(';')
                    if rid.strip()
                })
                winning_trace = top_support_records[0] if top_support_records else {}
                propagation_depth = (min([int(x.get('source_seed_depth', 0)) for x in top_support_records]) + 1) if top_support_records else 0
                n_direct_supports = sum(1 for x in candidate_support_trace if str(x.get('support_mode', '')) == 'direct')
                n_frontier_supports = sum(1 for x in candidate_support_trace if str(x.get('support_mode', '')) == 'frontier_2hop')
                n_unique_source_seeds = len({str(x.get('source_seed_id', '')) for x in candidate_support_trace if str(x.get('source_seed_id', '')).strip()})
                n_unique_bridges = len({str(x.get('bridge_id', '')) for x in candidate_support_trace if str(x.get('bridge_id', '')).strip()})

                base_final_score = MetaboliteIdentifier._fuse_component_scores(
                    ms1_prob=ms1_score,
                    ms2_prob=ms2_prob_for_fusion,
                    rt_prob=rt_prob,
                    neighbor_prob=neighbor_prob_for_fusion,
                    config=config
                )
                final_score = MetaboliteIdentifier._clip01(base_final_score * rt_gate_factor)
                local_evidence_score = MetaboliteIdentifier._compute_local_evidence_score(
                    ms1_score=ms1_score,
                    ms2_score=ms2_score,
                    rt_score=rt_score,
                    config=config,
                )
                score_cap_reason = ''
                score_before_cap = final_score
                if ms1_fallback_hit is not None:
                    has_ms2_evidence = ms2_prob_for_fusion is not None and float(ms2_score or 0.0) > 0.0
                    has_pathway_evidence = bool(seed_distance_map)
                    has_flash_evidence = flash_hit is not None or targeted_pathway_spectral_hit
                    fallback_only = not has_ms2_evidence and not has_pathway_evidence and not has_flash_evidence
                    cap_value = float(getattr(config, 'MS1_FALLBACK_ONLY_SCORE_CAP', 1.0) or 1.0)
                    if fallback_only and cap_value < 1.0:
                        cap_value = float(np.clip(cap_value, 0.0, 1.0))
                        if final_score > cap_value:
                            final_score = cap_value
                            score_cap_reason = 'ms1_fallback_only'
                if final_score <= 0:
                    continue

                has_pathway_candidate = bool(seed_distance_map)
                has_flash_candidate = flash_hit is not None or targeted_pathway_spectral_hit
                has_ms1_fallback_candidate = ms1_fallback_hit is not None
                if has_pathway_candidate and has_flash_candidate:
                    candidate_source_type = "pathway_plus_flash"
                elif has_pathway_candidate:
                    candidate_source_type = "pathway_only"
                elif has_flash_candidate and has_ms1_fallback_candidate:
                    candidate_source_type = "mixed"
                elif has_flash_candidate:
                    candidate_source_type = "flash_only"
                elif has_ms1_fallback_candidate:
                    candidate_source_type = "ms1_fallback_only"
                else:
                    candidate_source_type = "mixed"
                if phase4c_independent_library_mode:
                    if has_flash_candidate:
                        candidate_source_type = "flash_library_only"
                    elif has_ms1_fallback_candidate:
                        candidate_source_type = "ms1_only_exploratory"
                    else:
                        candidate_source_type = "phase4c_unexpected_non_library_source"

                flash_only_score_before_control = final_score
                flash_only_score_penalty_factor = 1.0
                flash_only_score_cap = 1.0
                if candidate_source_type == "flash_only":
                    flash_only_score_penalty_factor = float(np.clip(
                        float(getattr(config, 'FLASH_ONLY_SCORE_PENALTY_FACTOR', 1.0) or 0.0),
                        0.0,
                        1.0,
                    ))
                    flash_only_score_cap = float(np.clip(
                        float(getattr(config, 'FLASH_ONLY_SCORE_CAP', 1.0) or 0.0),
                        0.0,
                        1.0,
                    ))
                    final_score = min(
                        MetaboliteIdentifier._clip01(final_score * flash_only_score_penalty_factor),
                        flash_only_score_cap,
                    )
                    if final_score <= 0:
                        continue

                assoc_meta = associated_seeds + [('pathway_distance', str(min_distance))]
                assoc_meta.append(('neighbor_mode', neighbor_evidence_mode))
                assoc_meta.append(('neighbor_used_in_fusion', '1' if neighbor_used_in_fusion else '0'))
                if neighbor_fusion_policy:
                    assoc_meta.append(('neighbor_fusion_policy', neighbor_fusion_policy))
                    if neighbor_score_raw is not None:
                        assoc_meta.append(('neighbor_score_raw', f'{float(neighbor_score_raw):.4f}'))
                    if neighbor_score_direct is not None:
                        assoc_meta.append(('neighbor_score_direct', f'{float(neighbor_score_direct):.4f}'))
                    if neighbor_score_frontier is not None:
                        assoc_meta.append(('neighbor_score_frontier', f'{float(neighbor_score_frontier):.4f}'))
                    if neighbor_frontier_supplement is not None:
                        assoc_meta.append(('neighbor_frontier_supplement', f'{float(neighbor_frontier_supplement):.4f}'))
                if best_adduct is not None:
                    assoc_meta.append(('best_adduct', best_adduct))
                if best_adduct_prior is not None:
                    assoc_meta.append(('adduct_prior', f'{float(best_adduct_prior):.4f}'))
                assoc_meta.append(('adduct_prior_used_in_ms1', '1' if adduct_prior_used_in_ms1 else '0'))
                assoc_meta.append(('ms1_mass_accuracy_score', f'{float(ms1_mass_accuracy_score):.4f}'))
                if best_ppm is not None:
                    assoc_meta.append(('ms1_ppm', f'{best_ppm:.3f}'))
                if requested_adduct:
                    assoc_meta.append(('requested_adduct', requested_adduct))
                if ms2_score_method:
                    assoc_meta.append(('ms2_score_method', ms2_score_method))
                if ms2_peak_match_mode:
                    assoc_meta.append(('ms2_peak_match_mode', ms2_peak_match_mode))
                if selected_spectrum_adduct:
                    assoc_meta.append(('selected_spectrum_adduct', selected_spectrum_adduct))
                if spectrum_match_mode:
                    assoc_meta.append(('spectrum_match_mode', spectrum_match_mode))
                if adduct_fallback_penalty < 1.0:
                    assoc_meta.append(('adduct_fallback_penalty', f'{adduct_fallback_penalty:.3f}'))
                if used_neutral_loss_rescue:
                    assoc_meta.append(('neutral_loss_rescue', '1'))
                if precursor_only_fallback:
                    assoc_meta.append(('precursor_only_fallback', '1'))
                if flash_hit is not None:
                    assoc_meta.append(('flash_entropy_similarity', f"{float(flash_hit.get('entropy_similarity', 0.0) or 0.0):.3f}"))
                if candidate_source_type == "flash_only" and (
                    flash_only_score_penalty_factor < 1.0 or flash_only_score_cap < 1.0
                ):
                    assoc_meta.append(('flash_only_score_before_control', f'{flash_only_score_before_control:.4f}'))
                    assoc_meta.append(('flash_only_score_penalty_factor', f'{flash_only_score_penalty_factor:.4f}'))
                    assoc_meta.append(('flash_only_score_cap', f'{flash_only_score_cap:.4f}'))
                    assoc_meta.append(('flash_only_score_after_control', f'{final_score:.4f}'))
                if targeted_pathway_spectral_hit:
                    assoc_meta.append(('targeted_pathway_candidate', '1' if targeted_pathway_hit is not None else 'implicit'))
                    assoc_meta.append(('targeted_pathway_spectral_lookup', '1'))
                    assoc_meta.append(('targeted_pathway_spectral_entries', str(
                        int(targeted_pathway_hit.get('hdf5_entry_count', 0) or 0)
                        if targeted_pathway_hit is not None
                        else (len(multi_ce_specs) if multi_ce_specs else 1)
                    )))
                if ms1_fallback_hit is not None:
                    assoc_meta.append(('ms1_fallback_candidate', '1'))
                    assoc_meta.append(('ms1_fallback_ppm', f"{float(ms1_fallback_hit.get('ms1_fallback_ppm', 0.0) or 0.0):.3f}"))
                    assoc_meta.append(('ms1_fallback_adduct', str(ms1_fallback_hit.get('ms1_fallback_adduct', '') or '')))
                    if score_cap_reason:
                        assoc_meta.append(('ms1_fallback_score_cap', score_cap_reason))
                        assoc_meta.append(('ms1_fallback_score_before_cap', f'{score_before_cap:.4f}'))
                        assoc_meta.append(('ms1_fallback_score_after_cap', f'{final_score:.4f}'))
                if multi_ce_summary is not None and multi_ce_summary.get('total_count', 0) > 0:
                    assoc_meta.append(('multi_ce_entries', str(int(multi_ce_summary.get('total_count', 0) or 0))))
                    assoc_meta.append(('multi_ce_active', str(int(multi_ce_summary.get('active_count', 0) or 0))))
                    assoc_meta.append(('multi_ce_aggregation', str(multi_ce_summary.get('aggregation_mode', '') or '')))
                    if multi_ce_summary.get('best_entry_match_mode', ''):
                        assoc_meta.append(('best_entry_match_mode', str(multi_ce_summary.get('best_entry_match_mode', '') or '')))
                    if multi_ce_summary.get('best_ce', None) is not None:
                        assoc_meta.append(('best_ce', f"{float(multi_ce_summary.get('best_ce')):.2f}"))

                scoring_results.append(ScoringResult(
                    unknown_id=unknown_id,
                    annotation_key=cid,
                    final_score=final_score,
                    ms1_score=MetaboliteIdentifier._clip01(ms1_score),
                    ms2_score=ms2_score,
                    rt_score=rt_score,
                    neighbor_score=neighbor_score,
                    associated_seeds=assoc_meta,
                    iteration=iteration,
                    support_mode=support_mode,
                    support_hop=int(winning_trace.get('support_hop', 0) or 0),
                    source_seed_id=str(winning_trace.get('source_seed_id', '') or ''),
                    source_seed_iteration=int(winning_trace.get('source_seed_iteration', 0) or 0),
                    source_seed_depth=int(winning_trace.get('source_seed_depth', 0) or 0),
                    bridge_id=str(winning_trace.get('bridge_id', '') or ''),
                    edge_type_used=str(winning_trace.get('edge_type', '') or ''),
                    winning_edge_score_norm=float(winning_trace.get('edge_evidence_norm', winning_trace.get('edge_score_norm', 0.0)) or 0.0),
                    winning_support_count=len(top_support_records),
                    winning_support_records_json=json.dumps(top_support_records, ensure_ascii=False),
                    support_modes_all_json=json.dumps(support_modes, ensure_ascii=False),
                    support_seed_ids_all_json=json.dumps(support_seed_ids_all, ensure_ascii=False),
                    support_bridges_all_json=json.dumps(support_bridges_all, ensure_ascii=False),
                    root_seed_count=len(root_ids_union),
                    root_seed_ids=';'.join(root_ids_union),
                    propagation_depth=int(propagation_depth),
                    candidate_support_trace_json=json.dumps(candidate_support_trace, ensure_ascii=False),
                    n_direct_supports=int(n_direct_supports),
                    n_frontier_supports=int(n_frontier_supports),
                    n_unique_source_seeds=int(n_unique_source_seeds),
                    n_unique_bridges=int(n_unique_bridges),
                    neighbor_used_in_fusion=bool(neighbor_used_in_fusion),
                    neighbor_evidence_mode=neighbor_evidence_mode,
                    neighbor_fusion_policy=neighbor_fusion_policy,
                    neighbor_score_raw=float(neighbor_score_raw) if neighbor_score_raw is not None else None,
                    neighbor_score_direct=float(neighbor_score_direct) if neighbor_score_direct is not None else None,
                    neighbor_score_frontier=float(neighbor_score_frontier) if neighbor_score_frontier is not None else None,
                    neighbor_frontier_supplement=float(neighbor_frontier_supplement) if neighbor_frontier_supplement is not None else None,
                    neighbor_struct_support_count=int(neighbor_struct_support_count),
                    neighbor_path_only_support_count=int(neighbor_path_only_support_count),
                    query_precursor_mz=float(unknown_spec.precursor_mz),
                    predicted_precursor_mz=float(predicted_mz) if predicted_mz is not None else None,
                    query_rt=float(unknown_spec.rt),
                    candidate_rt_raw=float(predicted_rt_raw) if predicted_rt_raw is not None else None,
                    annotation_rt=float(predicted_rt_cal) if predicted_rt_cal is not None else None,
                    candidate_rt_calibrated=float(predicted_rt_cal) if predicted_rt_cal is not None else None,
                    delta_rt_raw=delta_rt_raw,
                    delta_rt=delta_rt,
                    abs_delta_rt=abs_delta_rt,
                    rt_gate_status=rt_gate_status,
                    rt_gate_factor=rt_gate_factor,
                    rt_confidence_cap=rt_confidence_cap,
                    ms1_ppm_diff=ms1_ppm_diff,
                    ms1_mass_accuracy_score=ms1_mass_accuracy_score,
                    adduct_prior=best_adduct_prior,
                    adduct_prior_used_in_ms1=adduct_prior_used_in_ms1,
                    base_final_score=base_final_score,
                    local_evidence_score=local_evidence_score,
                    candidate_source_type=candidate_source_type,
                ))

            scoring_results = MetaboliteIdentifier._apply_rt_uncertainty_cap(scoring_results, config)
            scoring_results = MetaboliteIdentifier._apply_taxonomy_occurrence_prior(
                scoring_results,
                config,
                candidate_meta_lookup=candidate_cache,
            )
            scoring_results = MetaboliteIdentifier._apply_candidate_reranker(
                scoring_results,
                config,
                candidate_meta_lookup=candidate_cache,
            )
            reranker_rank_only_active = (
                bool(getattr(config, 'RERANKER_ENABLED', False))
                and str(getattr(config, 'RERANKER_APPLY_MODE', 'rank_only') or 'rank_only').strip().lower() == 'rank_only'
                and any(getattr(x, 'rerank_score', None) is not None for x in scoring_results)
            )
            taxonomy_prior_active = any(
                getattr(x, 'taxonomy_prior_rank_score', None) is not None for x in scoring_results
            )
            if taxonomy_prior_active:
                scoring_results = MetaboliteIdentifier._sort_with_taxonomy_occurrence_prior(
                    scoring_results,
                    reranker_rank_only_active=reranker_rank_only_active,
                )
            elif not reranker_rank_only_active:
                scoring_results.sort(key=lambda x: x.final_score, reverse=True)
            chunk_results.append((unknown_id, scoring_results[:config.TOP_N_RESULTS]))

        return chunk_results


@dataclass
class MappingRecord:
    signal_id: str
    annotation_key: str
    final_score: float
    iteration: int
    ms1_score: float = 0.0
    ms2_score: float = 0.0
    rt_score: float = 0.0
    neighbor_score: float = 0.0
    pathway_distance: int = 999
    associated_seeds: List[Tuple[str, str]] = field(default_factory=list)
    timestamp: str = field(default_factory=lambda: datetime.now().isoformat())
    confidence_level: str = "low"
    support_mode: str = ""
    support_hop: int = 0
    source_seed_id: str = ""
    source_seed_iteration: int = 0
    source_seed_depth: int = 0
    bridge_id: str = ""
    edge_type_used: str = ""
    winning_edge_score_norm: float = 0.0
    winning_support_count: int = 0
    winning_support_records_json: str = "[]"
    support_modes_all_json: str = "[]"
    support_seed_ids_all_json: str = "[]"
    support_bridges_all_json: str = "[]"
    root_seed_count: int = 0
    root_seed_ids: str = ""
    propagation_depth: int = 0
    candidate_support_trace_json: str = "[]"
    n_direct_supports: int = 0
    n_frontier_supports: int = 0
    n_unique_source_seeds: int = 0
    n_unique_bridges: int = 0
    neighbor_used_in_fusion: bool = False
    neighbor_evidence_mode: str = ""
    neighbor_struct_support_count: int = 0
    neighbor_path_only_support_count: int = 0
    query_precursor_mz: Optional[float] = None
    predicted_precursor_mz: Optional[float] = None
    query_rt: Optional[float] = None
    candidate_rt_raw: Optional[float] = None
    annotation_rt: Optional[float] = None
    candidate_rt_calibrated: Optional[float] = None
    delta_rt_raw: Optional[float] = None
    delta_rt: Optional[float] = None
    abs_delta_rt: Optional[float] = None
    rt_gate_status: str = ""
    rt_gate_factor: float = 1.0
    rt_confidence_cap: str = "high"
    ms1_ppm_diff: Optional[float] = None
    ms1_mass_accuracy_score: float = 0.0
    adduct_prior: Optional[float] = None
    adduct_prior_used_in_ms1: bool = False
    base_final_score: Optional[float] = None
    local_evidence_score: float = 0.0
    rerank_score: Optional[float] = None
    rerank_model_id: str = ""
    taxonomy_prior_plant_support_count: int = 0
    taxonomy_prior_target_support_count: int = 0
    taxonomy_prior_plant_reported: bool = False
    taxonomy_prior_target_reported: bool = False
    taxonomy_prior_log1p_plant_support: float = 0.0
    taxonomy_prior_log1p_target_support: float = 0.0
    taxonomy_prior_boost: float = 0.0
    taxonomy_prior_rank_score: Optional[float] = None
    taxonomy_prior_source: str = ""
    taxonomy_prior_target_name: str = ""
    candidate_source_type: str = ""
    candidate_graph_degree: int = 0
    candidate_degree_percentile: float = 0.0
    hub_penalty: float = 0.0
    hub_status: str = ""
    seed_support_raw: float = 0.0
    seed_support_score: float = 0.0
    downstream_reach_count: int = 0
    downstream_reach_weighted_count: float = 0.0
    downstream_reach_score: float = 0.0
    network_advantage_score: float = 0.0
    network_advantage_margin: float = 0.0
    final_score_margin: float = 0.0
    nam_gate_passed: bool = False
    auto_accept_path: str = ""
    auto_accept_reason: str = ""
    nam_fallback_seed_count: int = 0
    nam_fallback_seed_ids: str = ""
    nam_support_fallback_used: bool = False

    @property
    def pubchem_cid(self):
        return self.annotation_key

    @pubchem_cid.setter
    def pubchem_cid(self, value):
        self.annotation_key = value

    @property
    def candidate_rt(self):
        return self.annotation_rt

    @candidate_rt.setter
    def candidate_rt(self, value):
        self.annotation_rt = value

    @staticmethod
    def infer_confidence_level(final_score: float,
                               ms1_score: float,
                               ms2_score: float,
                               rt_score: float,
                               neighbor_score: float,
                               neighbor_used_in_fusion: bool = False,
                               rt_gate_status: str = "",
                               rt_confidence_cap: str = "high") -> str:
        fs = float(np.clip(final_score, 0.0, 1.0))
        ms1 = float(np.clip(ms1_score, 0.0, 1.0))
        ms2 = float(np.clip(ms2_score, 0.0, 1.0))
        rt = float(np.clip(rt_score, 0.0, 1.0))
        nb = float(np.clip(neighbor_score, 0.0, 1.0))

        if fs >= 0.32 and ms2 >= 0.30 and ms1 >= 0.20 and (rt >= 0.15 or (neighbor_used_in_fusion and nb >= 0.08)):
            level = "high"
        elif fs >= 0.20 and ms2 >= 0.18 and ms1 >= 0.08:
            level = "medium"
        else:
            level = "low"

        order = {"low": 0, "medium": 1, "high": 2}

        if rt_gate_status == "reject_hard":
            return "low"

        if rt_confidence_cap == "reject":
            return "low"

        if rt_confidence_cap in order and order[level] > order[rt_confidence_cap]:
            level = rt_confidence_cap

        return level

    def __post_init__(self):
        self.confidence_level = self.infer_confidence_level(
            final_score=self.final_score,
            ms1_score=self.ms1_score,
            ms2_score=self.ms2_score,
            rt_score=self.rt_score,
            neighbor_score=self.neighbor_score,
            neighbor_used_in_fusion=self.neighbor_used_in_fusion,
            rt_gate_status=self.rt_gate_status,
            rt_confidence_cap=self.rt_confidence_cap
        )


class MetaboliteFeatureMappingTable:
    def __init__(self, min_score_threshold: float = 0.0, auto_annotation_threshold: float = 0.7):
        self.mapping_table: Dict[str, MappingRecord] = {}
        self.signal_candidates: Dict[str, List[ScoringResult]] = {}  # 新增：存储每个信号的候选列表
        self.signal_candidate_history: Dict[str, List[ScoringResult]] = {}
        self.history: List[Dict] = []
        self.min_score_threshold = min_score_threshold
        self.auto_annotation_threshold = auto_annotation_threshold
        self.stats = {
            'total_updates': 0,
            'score_improvements': 0,
            'annotations_overridden': 0,
            'new_annotations': 0,
            'rejected_low_scores': 0,
            'withdrawals': 0,
            'conflict_withdrawals': 0,
            'dependency_withdrawals': 0,
        }
        self.propagation_edges: List[Dict[str, Any]] = []
        self.support_records: List[Dict[str, Any]] = []
        self.last_batch_summary: Dict[str, Any] = {}

    @staticmethod
    def _safe_json_loads(text: Any, default: Any) -> Any:
        if text is None or text == "":
            return default
        if isinstance(text, (list, dict)):
            return text
        try:
            return json.loads(text)
        except Exception:
            return default

    @staticmethod
    def _extract_pathway_distance_and_associated(associated_seeds: Optional[List[Tuple[str, str]]]) -> Tuple[int, List[Tuple[str, str]]]:
        return _split_associated_seed_entries(associated_seeds)

    def _record_signal_candidate_history(self, signal_id: str, scoring_results: List['ScoringResult']) -> None:
        if not scoring_results:
            return
        existing = list(self.signal_candidate_history.get(signal_id, []) or [])
        best_by_key: Dict[str, ScoringResult] = {}
        for candidate in existing + list(scoring_results):
            key = str(getattr(candidate, 'annotation_key', '') or '').strip()
            if not key:
                continue
            prev = best_by_key.get(key)
            if prev is None or float(getattr(candidate, 'final_score', 0.0) or 0.0) > float(getattr(prev, 'final_score', 0.0) or 0.0):
                best_by_key[key] = candidate
        self.signal_candidate_history[signal_id] = sorted(
            best_by_key.values(),
            key=lambda x: float(getattr(x, 'final_score', 0.0) or 0.0),
            reverse=True,
        )

    def _record_provenance_event(self, mapping_record: MappingRecord, update_type: str) -> None:
        support_rows = self._safe_json_loads(mapping_record.winning_support_records_json, [])
        if not isinstance(support_rows, list):
            support_rows = []
        if not support_rows:
            support_rows = [{
                'unknown_id': mapping_record.signal_id,
                'source_seed_id': mapping_record.source_seed_id,
                'source_seed_iteration': mapping_record.source_seed_iteration,
                'source_seed_depth': mapping_record.source_seed_depth,
                'source_root_ids': mapping_record.root_seed_ids,
                'support_mode': mapping_record.support_mode,
                'support_hop': mapping_record.support_hop,
                'bridge_id': mapping_record.bridge_id,
                'edge_type': mapping_record.edge_type_used,
                'edge_score_norm': mapping_record.winning_edge_score_norm,
            }]
        for row in support_rows:
            row = dict(row)
            row.update({
                'target_signal_id': mapping_record.signal_id,
                'target_pubchem_cid': mapping_record.annotation_key,
                'target_iteration': mapping_record.iteration + 1,
                'target_propagation_depth': mapping_record.propagation_depth,
                'target_final_score': mapping_record.final_score,
                'accepted': True,
                'update_type': update_type,
                'timestamp': mapping_record.timestamp,
            })
            self.support_records.append(row)
            self.propagation_edges.append({
                'source_seed_id': row.get('source_seed_id', ''),
                'source_seed_iteration': row.get('source_seed_iteration', 0),
                'source_seed_depth': row.get('source_seed_depth', 0),
                'source_root_ids': row.get('source_root_ids', ''),
                'target_signal_id': mapping_record.signal_id,
                'target_iteration': mapping_record.iteration + 1,
                'target_depth': mapping_record.propagation_depth,
                'support_mode': row.get('support_mode', mapping_record.support_mode),
                'support_hop': row.get('support_hop', mapping_record.support_hop),
                'bridge_id': row.get('bridge_id', ''),
                'edge_type': row.get('edge_type', row.get('bridge_edge_type', mapping_record.edge_type_used)),
                'edge_score_norm': row.get('edge_score_norm', mapping_record.winning_edge_score_norm),
                'pathway_distance': mapping_record.pathway_distance if mapping_record.pathway_distance != 999 else None,
                'final_score': mapping_record.final_score,
                'accepted': True,
                'update_type': update_type,
                'timestamp': mapping_record.timestamp,
            })

    def update_mapping(self, signal_id: str, candidate_record: MappingRecord, force_update: bool = False) -> Tuple[bool, str]:
        if candidate_record.final_score < self.min_score_threshold and not force_update:
            self.stats['rejected_low_scores'] += 1
            return False, f"Score {candidate_record.final_score:.4f} below threshold {self.min_score_threshold}"
        current_record = self.mapping_table.get(signal_id)
        operation_desc = ""
        updated = False
        update_type = ""
        if current_record is None:
            self.mapping_table[signal_id] = candidate_record
            self.stats['new_annotations'] += 1
            operation_desc = f"NEW: Added {signal_id} -> ID {candidate_record.annotation_key} (score: {candidate_record.final_score:.4f})"
            updated = True
            update_type = "new"
        elif candidate_record.final_score > current_record.final_score or force_update:
            old_cid = current_record.annotation_key
            old_score = current_record.final_score
            old_iteration = current_record.iteration
            history_entry = {
                'signal_id': signal_id,
                'old_cid': old_cid,
                'old_score': old_score,
                'old_iteration': old_iteration,
                'new_cid': candidate_record.annotation_key,
                'new_score': candidate_record.final_score,
                'new_iteration': candidate_record.iteration,
                'timestamp': datetime.now().isoformat(),
                'improvement': candidate_record.final_score - old_score,
                'old_support_mode': getattr(current_record, 'support_mode', ''),
                'new_support_mode': getattr(candidate_record, 'support_mode', ''),
            }
            self.history.append(history_entry)
            self.mapping_table[signal_id] = candidate_record
            if old_cid != candidate_record.annotation_key:
                self.stats['annotations_overridden'] += 1
                operation_desc = f"OVERRIDE: {signal_id} ID {old_cid} -> {candidate_record.annotation_key} (score: {old_score:.4f} -> {candidate_record.final_score:.4f})"
                update_type = "override"
            else:
                self.stats['score_improvements'] += 1
                operation_desc = f"IMPROVE: {signal_id} ID {candidate_record.annotation_key} (score: {old_score:.4f} -> {candidate_record.final_score:.4f})"
                update_type = "improve"
            updated = True
        else:
            operation_desc = f"SKIP: {signal_id} current score {current_record.final_score:.4f} >= new score {candidate_record.final_score:.4f}"
        if updated:
            self.stats['total_updates'] += 1
            self._record_provenance_event(candidate_record, update_type or 'update')
        return updated, operation_desc

    @staticmethod
    def _candidate_source_kind(annotation_key: Any) -> str:
        key = str(annotation_key or '').strip()
        if key.startswith('CAND_') or key.startswith('CMPD_'):
            return 'generated'
        if key.startswith('met_'):
            return 'met'
        if key.startswith('Mid'):
            return 'mid'
        return 'named_or_key'

    @staticmethod
    def _candidate_margin_group_key(scoring_result: ScoringResult,
                                    annotation_lookup: Optional[Dict[str, Dict[str, Any]]] = None,
                                    group_by: str = "none") -> str:
        annotation_key = str(getattr(scoring_result, 'annotation_key', '') or '').strip()
        mode = str(group_by or 'none').strip().lower()
        if mode in {'', 'none', 'candidate', 'annotation_key'}:
            return annotation_key
        meta: Dict[str, Any] = {}
        if annotation_lookup:
            try:
                meta = DataLoader.resolve_annotation_meta(annotation_lookup, annotation_key)
            except Exception:
                meta = {}
        if mode in {'compound_id', 'pmd_compound_id', 'pmd', 'internal_id'}:
            pmd_id = DataLoader._normalize_pmd_compound_id_text(
                (meta or {}).get('pmd_compound_id', '') or
                (meta or {}).get('internal_id', '') or
                annotation_key
            )
            if pmd_id:
                return pmd_id
            internal_id = DataLoader._clean_meta_text((meta or {}).get('internal_id', ''))
            if internal_id:
                return internal_id
        if mode == 'inchikey14':
            ik14 = DataLoader._normalize_inchikey14_text(
                (meta or {}).get('inchikey14', '') or
                (meta or {}).get('inchikey', '') or
                annotation_key
            )
            if ik14:
                return ik14
        internal_id = DataLoader._clean_meta_text((meta or {}).get('internal_id', ''))
        return internal_id or annotation_key

    @classmethod
    def _margin_to_next_distinct_group(cls,
                                       scoring_results: List[ScoringResult],
                                       annotation_lookup: Optional[Dict[str, Dict[str, Any]]] = None,
                                       group_by: str = "none") -> float:
        if not scoring_results:
            return 0.0
        top1 = scoring_results[0]
        top1_score = float(getattr(top1, 'final_score', 0.0) or 0.0)
        if len(scoring_results) <= 1:
            return top1_score
        mode = str(group_by or 'none').strip().lower()
        if mode in {'', 'none', 'candidate', 'annotation_key'}:
            second_score = max(float(getattr(candidate, 'final_score', 0.0) or 0.0) for candidate in scoring_results[1:])
            return top1_score - second_score
        top_group = cls._candidate_margin_group_key(top1, annotation_lookup, mode)
        competitor_scores: List[float] = []
        for candidate in scoring_results[1:]:
            if cls._candidate_margin_group_key(candidate, annotation_lookup, mode) != top_group:
                competitor_scores.append(float(getattr(candidate, 'final_score', 0.0) or 0.0))
        if competitor_scores:
            return top1_score - max(competitor_scores)
        return top1_score

    @classmethod
    def _required_score_margin(cls,
                               best_result: ScoringResult,
                               base_margin: float,
                               dynamic_margin_mode: str = "none",
                               strong_evidence_margin: float = 0.02,
                               default_margin: float = 0.03,
                               generated_candidate_margin: float = 0.05,
                               strong_rt_abs_delta: float = 1.0,
                               strong_ms2_score: float = 0.50) -> float:
        base = max(0.0, float(base_margin or 0.0))
        mode = str(dynamic_margin_mode or 'none').strip().lower()
        if mode in {'', 'none', 'off', 'false'}:
            return base
        if mode != 'source_evidence':
            return base

        if cls._candidate_source_kind(getattr(best_result, 'annotation_key', '')) == 'generated':
            return max(base, float(generated_candidate_margin or base))

        has_direct_support = int(getattr(best_result, 'n_direct_supports', 0) or 0) > 0
        try:
            abs_delta_rt = float(getattr(best_result, 'abs_delta_rt', np.inf))
        except Exception:
            abs_delta_rt = np.inf
        try:
            ms2_score = float(getattr(best_result, 'ms2_score', 0.0) or 0.0)
        except Exception:
            ms2_score = 0.0
        strong_evidence = (
            has_direct_support and
            np.isfinite(abs_delta_rt) and abs_delta_rt <= float(strong_rt_abs_delta or 1.0) and
            ms2_score >= float(strong_ms2_score or 0.50)
        )
        if strong_evidence:
            return max(0.0, float(strong_evidence_margin or 0.0))
        return max(0.0, float(default_margin or base))

    @classmethod
    def _evidence_policy_skip_reason(cls,
                                     result: ScoringResult,
                                     evidence_policy: str = "any") -> str:
        policy = str(evidence_policy or "any").strip().lower()
        if bool(getattr(result, 'auto_accept_layer_gate_excluded', False)):
            reason = str(getattr(result, 'auto_accept_layer_gate_exclusion_reason', '') or '').strip()
            return "layer_specific_gate_excluded" + (f":{reason}" if reason else "")
        if bool(getattr(result, 'auto_accept_controlled_propagation_excluded', False)):
            reason = str(getattr(result, 'auto_accept_controlled_propagation_exclusion_reason', '') or '').strip()
            return "controlled_propagation_excluded" + (f":{reason}" if reason else "")
        if bool(getattr(result, 'auto_accept_near_tie_excluded', False)):
            reason = str(getattr(result, 'auto_accept_near_tie_exclusion_reason', '') or '').strip()
            return "near_tie_excluded" + (f":{reason}" if reason else "")
        if policy in {"", "any", "none", "off", "false"}:
            return ""

        support_mode = str(getattr(result, 'support_mode', '') or '').strip().lower()
        try:
            support_hop = int(getattr(result, 'support_hop', 0) or 0)
        except Exception:
            support_hop = 0
        try:
            n_direct = int(getattr(result, 'n_direct_supports', 0) or 0)
        except Exception:
            n_direct = 0
        try:
            n_frontier = int(getattr(result, 'n_frontier_supports', 0) or 0)
        except Exception:
            n_frontier = 0

        is_2hop = support_hop >= 2 or support_mode == 'frontier_2hop'
        has_frontier = n_frontier > 0 or support_mode in {'frontier_2hop', 'hybrid'} or is_2hop
        has_direct = n_direct > 0
        has_seed_consistent_prpn_pathway = bool(
            getattr(result, 'seed_consistent_prpn_pathway_support', False)
            or support_mode in {'seed_consistent_prpn_pathway', 'seed_consistent_prpn_d_pathway'}
        )
        has_seed_consistent_prpn_supported = MetaboliteIdentifier._has_prpn_supported_support(result)

        if policy in {'direct_only', 'require_direct', 'direct'} and not has_direct:
            return "evidence_policy_requires_direct"
        if policy in {'direct_or_prpn_pathway', 'direct_or_seed_consistent_prpn_pathway'} and not (
            has_direct or has_seed_consistent_prpn_pathway
        ):
            return "evidence_policy_requires_direct_or_seed_consistent_prpn_pathway"
        if policy in {'direct_or_prpn_supported', 'prpn_supported_propagation'} and not (
            has_direct or has_seed_consistent_prpn_supported
        ):
            return "evidence_policy_requires_direct_or_seed_consistent_prpn_supported"
        if policy in {'direct_no_frontier', 'pure_direct'}:
            if not has_direct:
                return "evidence_policy_requires_direct"
            if has_frontier:
                return "evidence_policy_blocks_frontier"
        if policy in {'no_frontier'} and has_frontier:
            return "evidence_policy_blocks_frontier"
        if policy in {'no_2hop', 'no_two_hop'} and is_2hop:
            return "evidence_policy_blocks_2hop"
        return ""

    @classmethod
    def _auto_accept_global_block_reason(cls, result: ScoringResult, config: Any) -> str:
        if config is None:
            return ""
        source_type = cls._infer_candidate_source_type(result)
        hub_status = str(getattr(result, 'hub_status', '') or '').strip().lower()
        try:
            n_direct = int(getattr(result, 'n_direct_supports', 0) or 0)
        except Exception:
            n_direct = 0
        try:
            n_frontier = int(getattr(result, 'n_frontier_supports', 0) or 0)
        except Exception:
            n_frontier = 0
        has_prpn = MetaboliteIdentifier._has_prpn_supported_support(result)
        if bool(getattr(config, 'AUTO_ACCEPT_BLOCK_HUB_ANY_PATH', False)) and hub_status == 'hub_blocked':
            return "auto_accept_blocks_hub_any_path"
        if bool(getattr(config, 'AUTO_ACCEPT_BLOCK_FLASH_ONLY_ANY_PATH', False)) and source_type == 'flash_only':
            return "auto_accept_blocks_flash_only_any_path"
        if (
            bool(getattr(config, 'AUTO_ACCEPT_BLOCK_FRONTIER_ONLY_ANY_PATH', False))
            and n_direct <= 0
            and n_frontier > 0
            and not has_prpn
        ):
            return "auto_accept_blocks_frontier_only_any_path"
        return ""

    @staticmethod
    def _infer_candidate_source_type(result: ScoringResult) -> str:
        source_type = str(getattr(result, 'candidate_source_type', '') or '').strip().lower()
        if source_type:
            return source_type
        assoc = dict(getattr(result, 'associated_seeds', []) or [])
        has_pathway = str(assoc.get('pathway_distance', '') or '').strip() not in {'', '999', 'N/A'}
        has_flash = 'flash_entropy_similarity' in assoc or 'targeted_pathway_spectral_lookup' in assoc
        has_ms1_fallback = 'ms1_fallback_candidate' in assoc
        if has_pathway and has_flash:
            return 'pathway_plus_flash'
        if has_pathway:
            return 'pathway_only'
        if has_flash and has_ms1_fallback:
            return 'mixed'
        if has_flash:
            return 'flash_only'
        if has_ms1_fallback:
            return 'ms1_fallback_only'
        return 'mixed'

    @staticmethod
    def _has_direct_support(result: ScoringResult) -> bool:
        return int(getattr(result, 'n_direct_supports', 0) or 0) > 0

    @staticmethod
    def _has_prpn_supported_support(result: ScoringResult) -> bool:
        return MetaboliteIdentifier._has_prpn_supported_support(result)

    @staticmethod
    def _config_float(config: Any, name: str, default: float) -> float:
        try:
            value = float(getattr(config, name, default))
        except Exception:
            value = float(default)
        if not np.isfinite(value):
            return float(default)
        return float(value)

    @classmethod
    def _nam_shared_basic_gate(cls, result: ScoringResult, config: Any) -> Tuple[bool, str]:
        if float(getattr(result, 'final_score', 0.0) or 0.0) < cls._config_float(config, 'NAM_MIN_FINAL_SCORE', 0.0):
            return False, "low_final_score"
        if float(getattr(result, 'ms2_score', 0.0) or 0.0) < cls._config_float(config, 'NAM_MIN_MS2_SCORE', 0.20):
            return False, "low_ms2_score"
        if float(getattr(result, 'ms1_score', 0.0) or 0.0) <= cls._config_float(config, 'NAM_MIN_MS1_SCORE', 1e-6):
            return False, "no_ms1_match"
        if float(getattr(result, 'rt_score', 0.0) or 0.0) < cls._config_float(config, 'NAM_MIN_RT_SCORE', 0.10):
            return False, "low_rt_score"
        rt_status = str(getattr(result, 'rt_gate_status', '') or '').strip().lower()
        if 'reject' in rt_status or 'kill' in rt_status:
            return False, "rt_rejected"
        if bool(getattr(config, 'LOCAL_EVIDENCE_ENABLED', True)):
            local_score = MetaboliteIdentifier._local_evidence_score_from_result(result, config)
            result.local_evidence_score = local_score
            local_min_score_raw = getattr(config, 'LOCAL_EVIDENCE_MIN_SCORE', 0.50)
            try:
                local_min_score = float(local_min_score_raw)
            except Exception:
                local_min_score = 0.50
            if local_score < max(0.0, local_min_score):
                return False, "low_local_evidence_score"
        return True, "pass"

    @classmethod
    def _nam_aggressive_basic_gate(cls, result: ScoringResult, config: Any) -> Tuple[bool, str]:
        if float(getattr(result, 'ms2_score', 0.0) or 0.0) < cls._config_float(config, 'NAM_MIN_MS2_SCORE', 0.20):
            return False, "low_ms2_score"
        if float(getattr(result, 'ms1_score', 0.0) or 0.0) <= cls._config_float(config, 'NAM_MIN_MS1_SCORE', 1e-6):
            return False, "no_ms1_match"
        min_final = cls._config_float(config, 'NAM_AGGRESSIVE_MIN_FINAL_SCORE', 0.0)
        if min_final > 0.0 and float(getattr(result, 'final_score', 0.0) or 0.0) < min_final:
            return False, "low_final_score"
        min_rt = cls._config_float(config, 'NAM_AGGRESSIVE_MIN_RT_SCORE', 0.0)
        if min_rt > 0.0 and float(getattr(result, 'rt_score', 0.0) or 0.0) < min_rt:
            return False, "low_rt_score"
        if bool(getattr(config, 'NAM_AGGRESSIVE_RESPECT_RT_REJECT', True)):
            rt_status = str(getattr(result, 'rt_gate_status', '') or '').strip().lower()
            if 'reject' in rt_status or 'kill' in rt_status:
                return False, "rt_rejected"
        return True, "pass"

    @classmethod
    def _nam_network_tiebreak_gate(cls, result: ScoringResult, config: Any) -> Tuple[bool, str]:
        n_direct = int(getattr(result, 'n_direct_supports', 0) or 0)
        n_frontier = int(getattr(result, 'n_frontier_supports', 0) or 0)
        require_direct = bool(getattr(
            config,
            'NAM_REQUIRE_DIRECT_SUPPORT_FOR_TIEBREAK',
            getattr(config, 'NAM_REQUIRE_DIRECT_SUPPORT', True),
        ))
        allow_prpn = bool(getattr(config, 'NAM_ALLOW_PRPN_SUPPORTED_FOR_TIEBREAK', True))
        has_direct = cls._has_direct_support(result)
        has_prpn = allow_prpn and cls._has_prpn_supported_support(result)
        if require_direct and not (has_direct or has_prpn):
            return False, "no_direct_or_strong_prpn_support"
        if not bool(getattr(config, 'NAM_ALLOW_FRONTIER_ONLY', False)):
            if n_direct <= 0 and n_frontier > 0 and not has_prpn:
                return False, "frontier_only_not_allowed"
        if int(getattr(result, 'root_seed_count', 0) or 0) < int(getattr(config, 'NAM_MIN_ROOT_SEED_COUNT', 2) or 2):
            return False, "insufficient_independent_root_seeds"
        source_type = cls._infer_candidate_source_type(result)
        if not bool(getattr(config, 'NAM_ALLOW_FLASH_ONLY', False)) and source_type == 'flash_only':
            return False, "flash_only_not_allowed_for_nam"
        if not bool(getattr(config, 'NAM_ALLOW_MS1_FALLBACK_ONLY', False)) and source_type == 'ms1_fallback_only':
            return False, "ms1_fallback_only_not_allowed_for_nam"
        return True, "pass"

    @classmethod
    def _top_distinct_competitor(cls,
                                 scoring_results: List[ScoringResult],
                                 annotation_lookup: Optional[Dict[str, Dict[str, Any]]] = None,
                                 group_by: str = "none") -> Optional[ScoringResult]:
        if len(scoring_results) <= 1:
            return None
        top1 = scoring_results[0]
        top_group = cls._candidate_margin_group_key(top1, annotation_lookup, group_by)
        for candidate in scoring_results[1:]:
            if cls._candidate_margin_group_key(candidate, annotation_lookup, group_by) != top_group:
                return candidate
        return None

    @classmethod
    def _is_structurally_ambiguous(cls,
                                   top1: ScoringResult,
                                   top2: ScoringResult,
                                   config: Any,
                                   annotation_lookup: Optional[Dict[str, Dict[str, Any]]] = None,
                                   group_by: str = "none") -> bool:
        final_margin = abs(float(getattr(top1, 'final_score', 0.0) or 0.0) - float(getattr(top2, 'final_score', 0.0) or 0.0))
        ms2_margin = abs(float(getattr(top1, 'ms2_score', 0.0) or 0.0) - float(getattr(top2, 'ms2_score', 0.0) or 0.0))
        eps = 1e-12
        if final_margin > float(getattr(config, 'NAM_ISOMER_FINAL_MARGIN_MAX', 0.03) or 0.03) + eps:
            return False
        if ms2_margin > float(getattr(config, 'NAM_ISOMER_MS2_MARGIN_MAX', 0.05) or 0.05) + eps:
            return False
        meta1 = DataLoader.resolve_annotation_meta(annotation_lookup, getattr(top1, 'annotation_key', '')) if annotation_lookup else {}
        meta2 = DataLoader.resolve_annotation_meta(annotation_lookup, getattr(top2, 'annotation_key', '')) if annotation_lookup else {}

        ik1 = DataLoader._normalize_inchikey14_text(meta1.get('inchikey14', '') or meta1.get('inchikey', ''))
        ik2 = DataLoader._normalize_inchikey14_text(meta2.get('inchikey14', '') or meta2.get('inchikey', ''))
        if ik1 and ik2 and ik1 == ik2:
            return True

        formula1 = DataLoader._clean_meta_text(
            meta1.get('formula', '') or meta1.get('pubchem_formula', '') or meta1.get('molecular_formula', '')
        )
        formula2 = DataLoader._clean_meta_text(
            meta2.get('formula', '') or meta2.get('pubchem_formula', '') or meta2.get('molecular_formula', '')
        )
        if formula1 and formula2 and formula1 == formula2:
            return True

        smiles1 = DataLoader._clean_meta_text(meta1.get('canonical_smiles', '') or meta1.get('smiles', ''))
        smiles2 = DataLoader._clean_meta_text(meta2.get('canonical_smiles', '') or meta2.get('smiles', ''))
        if smiles1 and smiles2:
            try:
                sim = SimilarityCalculator().calculate_structural_similarity(smiles1, smiles2)
            except Exception:
                sim = 0.0
            if sim >= float(getattr(config, 'NAM_STRUCTURE_SIMILARITY_THRESHOLD', 0.85) or 0.85):
                return True

        def _mass_value(result: ScoringResult, meta: Dict[str, Any]) -> Optional[float]:
            for value in (
                getattr(result, 'predicted_precursor_mz', None),
                meta.get('exact_mass'),
                meta.get('monoisotopic_mass'),
                meta.get('neutral_mass'),
            ):
                try:
                    val = float(value)
                except Exception:
                    continue
                if np.isfinite(val) and val > 0:
                    return val
            return None

        mass1 = _mass_value(top1, meta1)
        mass2 = _mass_value(top2, meta2)
        if mass1 is not None and mass2 is not None:
            if abs(mass1 - mass2) <= float(getattr(config, 'NAM_AMBIGUITY_MASS_DIFF_DA', 0.01) or 0.01):
                return True
        return False

    @classmethod
    def _nam_accept_decision(cls,
                             scoring_results: List[ScoringResult],
                             config: Any,
                             annotation_lookup: Optional[Dict[str, Dict[str, Any]]] = None,
                             margin_group_by: str = "none") -> Tuple[bool, str]:
        if not scoring_results:
            return False, "no_candidate"
        top1 = scoring_results[0]
        top2 = cls._top_distinct_competitor(scoring_results, annotation_lookup, margin_group_by)
        nam_mode = str(getattr(config, 'NAM_APPLY_MODE', 'tie_break_only') or 'tie_break_only').strip().lower()
        aggressive_tie_break = bool(getattr(config, 'NAM_AGGRESSIVE_TIE_BREAK', False)) or nam_mode in {
            'aggressive',
            'aggressive_tie_break',
            'force_top1',
            'force_top1_tie_break',
            'top1',
        }
        if aggressive_tie_break:
            ok, reason = cls._nam_aggressive_basic_gate(top1, config)
        else:
            ok, reason = cls._nam_shared_basic_gate(top1, config)
        if not ok:
            top1.nam_gate_passed = False
            top1.auto_accept_path = "rejected"
            top1.auto_accept_reason = reason
            return False, reason
        if top2 is None:
            if not aggressive_tie_break:
                source_type = cls._infer_candidate_source_type(top1)
                if source_type == "flash_only" and not bool(getattr(config, "NAM_ALLOW_FLASH_ONLY", False)):
                    top1.nam_gate_passed = False
                    top1.auto_accept_path = "rejected"
                    top1.auto_accept_reason = "single_candidate_flash_only_not_propagated"
                    return False, "single_candidate_flash_only_not_propagated"
                if source_type == "ms1_fallback_only" and not bool(getattr(config, "NAM_ALLOW_MS1_FALLBACK_ONLY", False)):
                    top1.nam_gate_passed = False
                    top1.auto_accept_path = "rejected"
                    top1.auto_accept_reason = "single_candidate_ms1_fallback_only_not_propagated"
                    return False, "single_candidate_ms1_fallback_only_not_propagated"
                if str(getattr(top1, "hub_status", "") or "") == "hub_blocked":
                    top1.nam_gate_passed = False
                    top1.auto_accept_path = "rejected"
                    top1.auto_accept_reason = "single_candidate_hub_blocked"
                    return False, "single_candidate_hub_blocked"
            top1.final_score_margin = 999.0
            top1.network_advantage_margin = 999.0
            top1.nam_gate_passed = True
            top1.auto_accept_path = "single_candidate"
            top1.auto_accept_reason = (
                "aggressive_single_candidate_pass_basic_gate"
                if aggressive_tie_break
                else "single_candidate_pass_basic_gate"
            )
            return True, "single_candidate"

        final_margin = float(getattr(top1, 'final_score', 0.0) or 0.0) - float(getattr(top2, 'final_score', 0.0) or 0.0)
        network_margin = float(getattr(top1, 'network_advantage_score', 0.0) or 0.0) - float(getattr(top2, 'network_advantage_score', 0.0) or 0.0)
        top1.final_score_margin = float(final_margin)
        top1.network_advantage_margin = float(network_margin)

        if final_margin >= cls._config_float(config, 'AUTO_ACCEPT_CLEAR_FINAL_MARGIN', 0.08):
            top1.nam_gate_passed = True
            top1.auto_accept_path = "clear_final_margin"
            top1.auto_accept_reason = "final_margin_sufficient"
            return True, "clear_final_margin"
        if aggressive_tie_break:
            top1.nam_gate_passed = True
            top1.auto_accept_path = "aggressive_tie_break"
            top1.auto_accept_reason = "aggressive_top1_selected_for_near_tie"
            return True, "aggressive_tie_break"
        if final_margin < cls._config_float(config, 'AUTO_ACCEPT_NEAR_TIE_MIN_MARGIN', 0.0):
            top1.nam_gate_passed = False
            top1.auto_accept_path = "rejected"
            top1.auto_accept_reason = "final_margin_too_small"
            return False, "final_margin_too_small"
        if network_margin < cls._config_float(config, 'NAM_MARGIN_THRESHOLD', 0.15):
            top1.nam_gate_passed = False
            top1.auto_accept_path = "rejected"
            top1.auto_accept_reason = "network_margin_insufficient"
            return False, "network_margin_insufficient"
        ok, reason = cls._nam_network_tiebreak_gate(top1, config)
        if not ok:
            top1.nam_gate_passed = False
            top1.auto_accept_path = "rejected"
            top1.auto_accept_reason = reason
            return False, reason
        if float(getattr(top1, 'downstream_reach_score', 0.0) or 0.0) <= float(getattr(top2, 'downstream_reach_score', 0.0) or 0.0):
            top1.nam_gate_passed = False
            top1.auto_accept_path = "rejected"
            top1.auto_accept_reason = "no_downstream_advantage"
            return False, "no_downstream_advantage"
        if str(getattr(top1, 'hub_status', '') or '') == "hub_blocked":
            top1.nam_gate_passed = False
            top1.auto_accept_path = "rejected"
            top1.auto_accept_reason = "hub_blocked"
            return False, "hub_blocked"
        if bool(getattr(config, 'NAM_BLOCK_ISOMERIC_AMBIGUITY', True)) and cls._is_structurally_ambiguous(
            top1, top2, config, annotation_lookup, margin_group_by
        ):
            top1.nam_gate_passed = False
            top1.auto_accept_path = "ambiguous"
            top1.auto_accept_reason = "near_tie_structural_or_identity_ambiguity_not_propagated"
            return False, "near_tie_structural_or_identity_ambiguity"

        top1.nam_gate_passed = True
        top1.auto_accept_path = "network_advantage_margin"
        top1.auto_accept_reason = "near_tie_resolved_by_nam"
        return True, "network_advantage_margin"

    def batch_update_from_results(self, results: Dict[str, List],
                                  iteration: int,
                                  min_accept_score: Optional[float] = None,
                                  min_score_margin: Optional[float] = None,
                                  annotation_lookup: Optional[Dict[str, Dict[str, Any]]] = None,
                                  margin_group_by: str = "none",
                                  dynamic_margin_mode: str = "none",
                                  strong_evidence_margin: float = 0.02,
                                  default_margin: float = 0.03,
                                  generated_candidate_margin: float = 0.05,
                                  strong_rt_abs_delta: float = 1.0,
                                  strong_ms2_score: float = 0.50,
                                  min_ms2_for_auto_accept: Optional[float] = None,
                                  min_rerank_accept_score: Optional[float] = None,
                                  evidence_policy: str = "any",
                                  candidate_history_results: Optional[Dict[str, List['ScoringResult']]] = None,
                                  require_unpruned_top1: bool = False,
                                  config: Optional[Any] = None,
                                  proposal_planner: Optional[Any] = None,
                                  commit_updates: bool = True) -> Dict[str, Any]:
        logger.info(f"Starting batch mapping-table update (iteration {iteration + 1})...")
        updates: Dict[str, str] = {}
        proposals: Dict[str, MappingRecord] = {}
        update_log: List[str] = []
        threshold = float(min_accept_score) if min_accept_score is not None else None
        min_ms2_threshold = None
        if min_ms2_for_auto_accept is not None:
            min_ms2_threshold = max(0.0, float(min_ms2_for_auto_accept or 0.0))
            if min_ms2_threshold <= 0.0:
                min_ms2_threshold = None
        rerank_threshold = None
        if min_rerank_accept_score is not None:
            rerank_threshold = max(0.0, float(min_rerank_accept_score or 0.0))
            if rerank_threshold <= 0.0:
                rerank_threshold = None
        margin_threshold = max(0.0, float(min_score_margin or 0.0))
        nam_mode = str(getattr(config, 'NAM_APPLY_MODE', 'tie_break_only') or 'tie_break_only').strip().lower()
        nam_enabled = bool(config is not None and getattr(config, 'NAM_ENABLED', True))
        if nam_mode in {'disabled', 'off', 'false', '0'}:
            nam_enabled = False
        batch_summary = {
            'accepted_direct': 0,
            'accepted_frontier_2hop': 0,
            'accepted_hybrid': 0,
            'processed_signals': 0,
            'updated_signals': 0,
            'processed_candidate_count': int(sum(len(v) for v in results.values())) if results else 0,
            'filtered_below_auto_threshold': 0,
            'filtered_below_min_ms2_for_auto_accept': 0,
            'filtered_below_reranker_threshold': 0,
            'filtered_by_evidence_policy': 0,
            'filtered_by_auto_accept_global_block': 0,
            'filtered_by_conflict_top1_change': 0,
            'filtered_below_score_margin': 0,
            'filtered_by_nam_gate': 0,
            'accepted_clear_final_margin': 0,
            'accepted_network_advantage_margin': 0,
            'accepted_aggressive_tie_break': 0,
            'accepted_single_candidate': 0,
            'accepted_legacy_margin': 0,
            'nam_reason_counts': {},
            'auto_accept_global_block_reason_counts': {},
            'nam_enabled': bool(nam_enabled),
            'nam_apply_mode': str(nam_mode),
            'auto_annotation_threshold': threshold,
            'auto_accept_min_ms2_score': min_ms2_threshold,
            'reranker_auto_accept_min_score': rerank_threshold,
            'auto_accept_score_margin': margin_threshold,
            'auto_accept_margin_group_by': str(margin_group_by or 'none'),
            'auto_accept_dynamic_margin_mode': str(dynamic_margin_mode or 'none'),
            'auto_accept_evidence_policy': str(evidence_policy or 'any'),
        }
        for unknown_id, scoring_results in results.items():
            history_results = (candidate_history_results or {}).get(unknown_id, scoring_results)
            if commit_updates:
                self._record_signal_candidate_history(unknown_id, history_results)
                self.signal_candidates[unknown_id] = scoring_results
            if not scoring_results:
                continue
            batch_summary['processed_signals'] += 1
            best_result = scoring_results[0]
            history_best_result = history_results[0] if history_results else best_result
            if require_unpruned_top1 and history_best_result.annotation_key != best_result.annotation_key:
                batch_summary['filtered_by_conflict_top1_change'] += 1
                update_log.append(
                    f"SKIP_CONFLICT_TOP1_CHANGED: {unknown_id} original top1 {history_best_result.annotation_key} "
                    f"!= post-conflict top1 {best_result.annotation_key}"
                )
                continue
            if threshold is not None and float(best_result.final_score) < threshold:
                batch_summary['filtered_below_auto_threshold'] += 1
                update_log.append(
                    f"SKIP_AUTO_THRESHOLD: {unknown_id} top1 score {best_result.final_score:.4f} < auto threshold {threshold:.4f}"
                )
                continue
            if min_ms2_threshold is not None and float(getattr(best_result, 'ms2_score', 0.0) or 0.0) < min_ms2_threshold:
                batch_summary['filtered_below_min_ms2_for_auto_accept'] += 1
                update_log.append(
                    f"SKIP_MIN_MS2_AUTO_ACCEPT: {unknown_id} top1 ms2_score {float(getattr(best_result, 'ms2_score', 0.0) or 0.0):.4f} < min MS2 {min_ms2_threshold:.4f}"
                )
                continue
            if rerank_threshold is not None:
                rerank_score = getattr(best_result, 'rerank_score', None)
                try:
                    rerank_value = float(rerank_score)
                except Exception:
                    rerank_value = float('nan')
                if rerank_score is None or not np.isfinite(rerank_value) or rerank_value < rerank_threshold:
                    batch_summary['filtered_below_reranker_threshold'] += 1
                    display_value = 'NA' if rerank_score is None or not np.isfinite(rerank_value) else f"{rerank_value:.4f}"
                    update_log.append(
                        f"SKIP_RERANKER_THRESHOLD: {unknown_id} top1 rerank_score {display_value} < reranker threshold {rerank_threshold:.4f}"
                    )
                    continue
            evidence_skip_reason = self._evidence_policy_skip_reason(best_result, evidence_policy=evidence_policy)
            if evidence_skip_reason:
                batch_summary['filtered_by_evidence_policy'] += 1
                update_log.append(
                    f"SKIP_EVIDENCE_POLICY: {unknown_id} {evidence_skip_reason}"
                )
                continue
            global_block_reason = self._auto_accept_global_block_reason(best_result, config)
            if global_block_reason:
                batch_summary['filtered_by_auto_accept_global_block'] += 1
                reason_counts = batch_summary.setdefault('auto_accept_global_block_reason_counts', {})
                reason_counts[global_block_reason] = int(reason_counts.get(global_block_reason, 0)) + 1
                best_result.auto_accept_path = "rejected"
                best_result.auto_accept_reason = global_block_reason
                update_log.append(
                    f"SKIP_AUTO_ACCEPT_GLOBAL_BLOCK: {unknown_id} {global_block_reason}"
                )
                continue
            if nam_enabled:
                accepted_by_nam, nam_reason = self._nam_accept_decision(
                    scoring_results,
                    config,
                    annotation_lookup=annotation_lookup,
                    margin_group_by=margin_group_by,
                )
                if not accepted_by_nam:
                    batch_summary['filtered_by_nam_gate'] += 1
                    batch_summary['filtered_below_score_margin'] += 1
                    reason_counts = batch_summary.setdefault('nam_reason_counts', {})
                    reason_key = str(nam_reason or 'unknown')
                    reason_counts[reason_key] = int(reason_counts.get(reason_key, 0)) + 1
                    update_log.append(
                        f"SKIP_NAM_GATE: {unknown_id} {nam_reason}; "
                        f"final_margin={float(getattr(best_result, 'final_score_margin', 0.0) or 0.0):.4f}, "
                        f"network_margin={float(getattr(best_result, 'network_advantage_margin', 0.0) or 0.0):.4f}"
                    )
                    continue
                accept_path = str(getattr(best_result, 'auto_accept_path', '') or '')
                if accept_path == 'clear_final_margin':
                    batch_summary['accepted_clear_final_margin'] += 1
                elif accept_path == 'network_advantage_margin':
                    batch_summary['accepted_network_advantage_margin'] += 1
                elif accept_path == 'aggressive_tie_break':
                    batch_summary['accepted_aggressive_tie_break'] += 1
                elif accept_path == 'single_candidate':
                    batch_summary['accepted_single_candidate'] += 1
            else:
                required_margin = self._required_score_margin(
                    best_result,
                    margin_threshold,
                    dynamic_margin_mode=dynamic_margin_mode,
                    strong_evidence_margin=strong_evidence_margin,
                    default_margin=default_margin,
                    generated_candidate_margin=generated_candidate_margin,
                    strong_rt_abs_delta=strong_rt_abs_delta,
                    strong_ms2_score=strong_ms2_score,
                )
                if required_margin > 0:
                    score_margin = self._margin_to_next_distinct_group(
                        scoring_results,
                        annotation_lookup=annotation_lookup,
                        group_by=margin_group_by,
                    )
                    best_result.final_score_margin = float(score_margin)
                    if score_margin < required_margin:
                        batch_summary['filtered_below_score_margin'] += 1
                        update_log.append(
                            f"SKIP_SCORE_MARGIN: {unknown_id} group margin {score_margin:.4f} < required margin {required_margin:.4f}"
                        )
                        continue
                best_result.auto_accept_path = "legacy_margin"
                best_result.auto_accept_reason = "legacy_acceptance_path"
                batch_summary['accepted_legacy_margin'] += 1
            pathway_distance, associated_seeds = self._extract_pathway_distance_and_associated(best_result.associated_seeds)
            mapping_record = MappingRecord(
                signal_id=unknown_id,
                annotation_key=best_result.annotation_key,
                final_score=best_result.final_score,
                iteration=iteration,
                ms1_score=best_result.ms1_score,
                ms2_score=best_result.ms2_score,
                rt_score=best_result.rt_score,
                neighbor_score=best_result.neighbor_score,
                pathway_distance=pathway_distance,
                associated_seeds=associated_seeds,
                support_mode=getattr(best_result, 'support_mode', ''),
                support_hop=getattr(best_result, 'support_hop', 0),
                source_seed_id=getattr(best_result, 'source_seed_id', ''),
                source_seed_iteration=getattr(best_result, 'source_seed_iteration', 0),
                source_seed_depth=getattr(best_result, 'source_seed_depth', 0),
                bridge_id=getattr(best_result, 'bridge_id', ''),
                edge_type_used=getattr(best_result, 'edge_type_used', ''),
                winning_edge_score_norm=getattr(best_result, 'winning_edge_score_norm', 0.0),
                winning_support_count=getattr(best_result, 'winning_support_count', 0),
                winning_support_records_json=getattr(best_result, 'winning_support_records_json', '[]'),
                support_modes_all_json=getattr(best_result, 'support_modes_all_json', '[]'),
                support_seed_ids_all_json=getattr(best_result, 'support_seed_ids_all_json', '[]'),
                support_bridges_all_json=getattr(best_result, 'support_bridges_all_json', '[]'),
                root_seed_count=getattr(best_result, 'root_seed_count', 0),
                root_seed_ids=getattr(best_result, 'root_seed_ids', ''),
                propagation_depth=getattr(best_result, 'propagation_depth', 0),
                candidate_support_trace_json=getattr(best_result, 'candidate_support_trace_json', '[]'),
                n_direct_supports=getattr(best_result, 'n_direct_supports', 0),
                n_frontier_supports=getattr(best_result, 'n_frontier_supports', 0),
                n_unique_source_seeds=getattr(best_result, 'n_unique_source_seeds', 0),
                n_unique_bridges=getattr(best_result, 'n_unique_bridges', 0),
                neighbor_used_in_fusion=getattr(best_result, 'neighbor_used_in_fusion', False),
                neighbor_evidence_mode=getattr(best_result, 'neighbor_evidence_mode', ''),
                neighbor_struct_support_count=getattr(best_result, 'neighbor_struct_support_count', 0),
                neighbor_path_only_support_count=getattr(best_result, 'neighbor_path_only_support_count', 0),
                candidate_source_type=getattr(best_result, 'candidate_source_type', ''),
                candidate_graph_degree=getattr(best_result, 'candidate_graph_degree', 0),
                candidate_degree_percentile=getattr(best_result, 'candidate_degree_percentile', 0.0),
                hub_penalty=getattr(best_result, 'hub_penalty', 0.0),
                hub_status=getattr(best_result, 'hub_status', ''),
                seed_support_raw=getattr(best_result, 'seed_support_raw', 0.0),
                seed_support_score=getattr(best_result, 'seed_support_score', 0.0),
                downstream_reach_count=getattr(best_result, 'downstream_reach_count', 0),
                downstream_reach_weighted_count=getattr(best_result, 'downstream_reach_weighted_count', 0.0),
                downstream_reach_score=getattr(best_result, 'downstream_reach_score', 0.0),
                network_advantage_score=getattr(best_result, 'network_advantage_score', 0.0),
                network_advantage_margin=getattr(best_result, 'network_advantage_margin', 0.0),
                final_score_margin=getattr(best_result, 'final_score_margin', 0.0),
                nam_gate_passed=getattr(best_result, 'nam_gate_passed', False),
                auto_accept_path=getattr(best_result, 'auto_accept_path', ''),
                auto_accept_reason=getattr(best_result, 'auto_accept_reason', ''),
                nam_fallback_seed_count=getattr(best_result, 'nam_fallback_seed_count', 0),
                nam_fallback_seed_ids=getattr(best_result, 'nam_fallback_seed_ids', ''),
                nam_support_fallback_used=getattr(best_result, 'nam_support_fallback_used', False),
                query_precursor_mz=getattr(best_result, 'query_precursor_mz', None),
                predicted_precursor_mz=getattr(best_result, 'predicted_precursor_mz', None),
                query_rt=getattr(best_result, 'query_rt', None),
                candidate_rt_raw=getattr(best_result, 'candidate_rt_raw', None),
                annotation_rt=getattr(best_result, 'annotation_rt', None),
                candidate_rt_calibrated=getattr(best_result, 'candidate_rt_calibrated', None),
                delta_rt_raw=getattr(best_result, 'delta_rt_raw', None),
                delta_rt=getattr(best_result, 'delta_rt', None),
                abs_delta_rt=getattr(best_result, 'abs_delta_rt', None),
                rt_gate_status=getattr(best_result, 'rt_gate_status', ''),
                rt_gate_factor=getattr(best_result, 'rt_gate_factor', 1.0),
                rt_confidence_cap=getattr(best_result, 'rt_confidence_cap', 'high'),
                ms1_ppm_diff=getattr(best_result, 'ms1_ppm_diff', None),
                ms1_mass_accuracy_score=getattr(best_result, 'ms1_mass_accuracy_score', 0.0),
                adduct_prior=getattr(best_result, 'adduct_prior', None),
                adduct_prior_used_in_ms1=getattr(best_result, 'adduct_prior_used_in_ms1', False),
                base_final_score=getattr(best_result, 'base_final_score', None),
                local_evidence_score=getattr(best_result, 'local_evidence_score', 0.0),
                rerank_score=getattr(best_result, 'rerank_score', None),
                rerank_model_id=getattr(best_result, 'rerank_model_id', ''),
                taxonomy_prior_plant_support_count=getattr(best_result, 'taxonomy_prior_plant_support_count', 0),
                taxonomy_prior_target_support_count=getattr(best_result, 'taxonomy_prior_target_support_count', 0),
                taxonomy_prior_plant_reported=getattr(best_result, 'taxonomy_prior_plant_reported', False),
                taxonomy_prior_target_reported=getattr(best_result, 'taxonomy_prior_target_reported', False),
                taxonomy_prior_log1p_plant_support=getattr(best_result, 'taxonomy_prior_log1p_plant_support', 0.0),
                taxonomy_prior_log1p_target_support=getattr(best_result, 'taxonomy_prior_log1p_target_support', 0.0),
                taxonomy_prior_boost=getattr(best_result, 'taxonomy_prior_boost', 0.0),
                taxonomy_prior_rank_score=getattr(best_result, 'taxonomy_prior_rank_score', None),
                taxonomy_prior_source=getattr(best_result, 'taxonomy_prior_source', ''),
                taxonomy_prior_target_name=getattr(best_result, 'taxonomy_prior_target_name', ''),
            )
            current_record = self.mapping_table.get(str(unknown_id))
            if current_record is not None and mapping_record.final_score <= current_record.final_score:
                update_log.append(
                    f"NO_UPDATE: {unknown_id} candidate score {mapping_record.final_score:.4f} "
                    f"does not improve current score {current_record.final_score:.4f}"
                )
                continue
            proposals[str(unknown_id)] = mapping_record

        if not commit_updates:
            # Gate-aware conflict allocation needs the exact proposals produced
            # by the normal qualification gates, but it must not mutate mapping,
            # provenance, statistics, or withdrawal history while searching for
            # a stable one-CID-per-Feature allocation.
            batch_summary['planned_proposal_count'] = len(proposals)
            self.last_batch_summary = batch_summary
            return proposals

        planned_proposals = proposals
        planned_withdrawals: List[Dict[str, str]] = []
        planner_summary: Dict[str, Any] = {}
        if proposal_planner is not None and proposals:
            planned_proposals, planned_withdrawals, planner_summary = proposal_planner(proposals)
            planned_proposals = dict(planned_proposals or {})
            planned_withdrawals = list(planned_withdrawals or [])
            planner_summary = dict(planner_summary or {})
        batch_summary.update(planner_summary)

        for signal_id, mapping_record in planned_proposals.items():
            updated, desc = self.update_mapping(signal_id, mapping_record)
            update_log.append(desc)
            if not updated:
                continue
            updates[signal_id] = mapping_record.annotation_key
            mode = (mapping_record.support_mode or '').strip().lower()
            if mode == 'direct':
                batch_summary['accepted_direct'] += 1
            elif mode == 'frontier_2hop':
                batch_summary['accepted_frontier_2hop'] += 1
            elif mode == 'hybrid':
                batch_summary['accepted_hybrid'] += 1

        atomic_withdrawn_ids: List[str] = []
        for withdrawal in planned_withdrawals:
            winner_signal_id = str(withdrawal.get('winner_signal_id', '') or '').strip()
            loser_signal_id = str(withdrawal.get('loser_signal_id', '') or '').strip()
            annotation_key = str(withdrawal.get('annotation_key', '') or '').strip()
            if not winner_signal_id or winner_signal_id not in updates or not loser_signal_id:
                continue
            removed = self.withdraw_mapping(
                loser_signal_id,
                event_type='withdraw_conflict',
                reason='duplicate_annotation_key_atomic_conflict',
                iteration=iteration,
                replacement_signal_id=winner_signal_id,
                conflict_annotation_key=annotation_key,
            )
            if removed is not None:
                atomic_withdrawn_ids.append(loser_signal_id)

        batch_summary['updated_signals'] = len(updates)
        batch_summary['atomic_conflict_withdrawal_count'] = len(atomic_withdrawn_ids)
        batch_summary['atomic_conflict_withdrawn_signal_ids'] = sorted(
            set(atomic_withdrawn_ids),
            key=feature_id_sort_key,
        )
        batch_summary['nam_reason_counts'] = dict(batch_summary.get('nam_reason_counts', {}) or {})
        self.last_batch_summary = batch_summary
        logger.info(
            f"Mapping-table update complete: processed {len(results)} signals and updated "
            f"{len(updates)} mappings"
        )
        for log_entry in update_log:
            logger.info(f"  {log_entry}")
        return updates

    def get_current_annotations(self) -> Dict[str, str]:
        return {signal_id: record.annotation_key for signal_id, record in self.mapping_table.items()}

    def get_high_confidence_annotations(self, min_confidence: str = "medium") -> Dict[str, str]:
        confidence_order = {"low": 0, "medium": 1, "high": 2}
        min_level = confidence_order.get(min_confidence, 1)
        return {signal_id: record.annotation_key for signal_id, record in self.mapping_table.items() if confidence_order.get(record.confidence_level, 0) >= min_level}

    def get_auto_annotations(self) -> Dict[str, str]:
        return {signal_id: record.annotation_key for signal_id, record in self.mapping_table.items() if record.final_score >= self.auto_annotation_threshold}

    def remove_mapping(self, signal_id: str) -> bool:
        if signal_id in self.mapping_table:
            removed_record = self.mapping_table.pop(signal_id)
            logger.info(f"Removed mapping: {signal_id} -> ID {removed_record.annotation_key}")
            return True
        return False

    def withdraw_mapping(self,
                         signal_id: str,
                         *,
                         event_type: str,
                         reason: str,
                         iteration: Optional[int] = None,
                         replacement_signal_id: str = '',
                         conflict_annotation_key: str = '',
                         dependency_seed_ids: Optional[Iterable[str]] = None) -> Optional[MappingRecord]:
        """Remove an active mapping while preserving a machine-readable audit event."""
        sid = require_feature_id(signal_id, context='Withdrawn mapping signal_id')
        removed_record = self.mapping_table.pop(sid, None)
        if removed_record is None:
            return None
        replacement_sid = optional_require_feature_id(
            replacement_signal_id,
            context='Withdrawal replacement_signal_id',
        )
        dependency_ids = sorted({
            require_feature_id(value, context='Withdrawal dependency_seed_id')
            for value in (dependency_seed_ids or [])
        }, key=feature_id_sort_key)
        history_entry = {
            'event_type': str(event_type or 'withdraw_mapping'),
            'signal_id': sid,
            'old_cid': removed_record.annotation_key,
            'old_score': removed_record.final_score,
            'old_iteration': removed_record.iteration,
            'new_cid': '',
            'new_score': np.nan,
            'new_iteration': iteration if iteration is not None else removed_record.iteration,
            'timestamp': datetime.now().isoformat(),
            'improvement': np.nan,
            'old_support_mode': getattr(removed_record, 'support_mode', ''),
            'new_support_mode': '',
            'withdraw_reason': str(reason or ''),
            'replacement_signal_id': replacement_sid,
            'conflict_annotation_key': str(conflict_annotation_key or ''),
            'dependency_seed_ids': ';'.join(dependency_ids),
        }
        self.history.append(history_entry)
        self.stats['withdrawals'] = int(self.stats.get('withdrawals', 0)) + 1
        if event_type == 'withdraw_conflict':
            self.stats['conflict_withdrawals'] = int(self.stats.get('conflict_withdrawals', 0)) + 1
        elif event_type == 'withdraw_dependency':
            self.stats['dependency_withdrawals'] = int(self.stats.get('dependency_withdrawals', 0)) + 1
        logger.info(
            "Withdrew mapping: %s -> ID %s (%s: %s)",
            sid,
            removed_record.annotation_key,
            event_type,
            reason,
        )
        return removed_record

    def get_mapping_by_score_range(self, min_score: float, max_score: float = 1.0) -> Dict[str, MappingRecord]:
        return {signal_id: record for signal_id, record in self.mapping_table.items() if min_score <= record.final_score <= max_score}

    def get_iteration_statistics(self) -> Dict:
        iter_stats = defaultdict(lambda: {'count': 0, 'avg_score': 0.0, 'max_score': 0.0})
        for record in self.mapping_table.values():
            iter_stats[record.iteration]['count'] += 1
            iter_stats[record.iteration]['max_score'] = max(iter_stats[record.iteration]['max_score'], record.final_score)
        for iteration, stats in iter_stats.items():
            scores = [r.final_score for r in self.mapping_table.values() if r.iteration == iteration]
            stats['avg_score'] = np.mean(scores) if scores else 0.0
        return dict(iter_stats)

    def export_to_dataframe(self, annotation_lookup: Optional[Dict[str, Dict[str, str]]] = None) -> pd.DataFrame:
        if not self.mapping_table:
            return pd.DataFrame()
        data = []
        for signal_id, record in self.mapping_table.items():
            assoc_str = ', '.join([f"{sid}({scid})" for sid, scid in record.associated_seeds])
            ann_meta = DataLoader.resolve_annotation_meta(annotation_lookup, record.annotation_key)
            ann_label = DataLoader._best_annotation_label(ann_meta)
            data.append({
                'signal_id': signal_id,
                'annotation_primary_id': ann_meta.get('internal_id', str(record.annotation_key)),
                'annotation_pmd_compound_id': (
                    ann_meta.get('pmd_compound_id', '') or
                    DataLoader._normalize_pmd_compound_id_text(ann_meta.get('internal_id', '') or record.annotation_key)
                ),
                'annotation_inchikey': ann_meta.get('inchikey', ''),
                'annotation_inchikey14': ann_meta.get('inchikey14', ''),
                'annotation_pubchem_cid': ann_meta.get('pubchem_cid', ''),
                'annotation_pms_id': ann_meta.get('pms_id', ''),
                'annotation_name': ann_meta.get('compound_name', ann_label),
                'annotation_display_name': ann_label,
                'annotation_canonical_smiles': ann_meta.get('canonical_smiles', '') or ann_meta.get('smiles', ''),
                'signal_precursor_mz': record.query_precursor_mz,
                'signal_rt': record.query_rt,
                'annotation_precursor_mz': record.predicted_precursor_mz,
                'candidate_rt_raw': record.candidate_rt_raw,
                'annotation_rt_used': record.annotation_rt,
                'candidate_rt_calibrated': record.candidate_rt_calibrated,
                'delta_rt_raw': record.delta_rt_raw,
                'delta_rt': record.delta_rt,
                'abs_delta_rt': record.abs_delta_rt,
                'rt_gate_status': record.rt_gate_status,
                'rt_gate_factor': record.rt_gate_factor,
                'rt_confidence_cap': record.rt_confidence_cap,
                'ms1_ppm_diff': record.ms1_ppm_diff,
                'ms1_mass_accuracy_score': record.ms1_mass_accuracy_score,
                'adduct_prior': record.adduct_prior,
                'adduct_prior_used_in_ms1': record.adduct_prior_used_in_ms1,
                'final_score': record.final_score,
                'base_final_score': record.base_final_score,
                'local_evidence_score': record.local_evidence_score,
                'rerank_score': record.rerank_score,
                'rerank_model_id': record.rerank_model_id,
                'taxonomy_prior_plant_support_count': record.taxonomy_prior_plant_support_count,
                'taxonomy_prior_target_support_count': record.taxonomy_prior_target_support_count,
                'taxonomy_prior_plant_reported': record.taxonomy_prior_plant_reported,
                'taxonomy_prior_target_reported': record.taxonomy_prior_target_reported,
                'taxonomy_prior_log1p_plant_support': record.taxonomy_prior_log1p_plant_support,
                'taxonomy_prior_log1p_target_support': record.taxonomy_prior_log1p_target_support,
                'taxonomy_prior_boost': record.taxonomy_prior_boost,
                'taxonomy_prior_rank_score': record.taxonomy_prior_rank_score,
                'taxonomy_prior_source': record.taxonomy_prior_source,
                'taxonomy_prior_target_name': record.taxonomy_prior_target_name,
                'confidence_level': record.confidence_level,
                'iteration': record.iteration + 1,
                'ms1_score': record.ms1_score,
                'ms2_score': record.ms2_score,
                'rt_score': record.rt_score,
                'neighbor_score': record.neighbor_score,
                'pathway_distance': record.pathway_distance if record.pathway_distance != 999 else 'N/A',
                'associated_seeds': assoc_str,
                'support_mode': record.support_mode,
                'support_hop': record.support_hop,
                'source_seed_id': record.source_seed_id,
                'source_seed_iteration': record.source_seed_iteration,
                'source_seed_depth': record.source_seed_depth,
                'bridge_id': record.bridge_id,
                'edge_type_used': record.edge_type_used,
                'winning_edge_score_norm': record.winning_edge_score_norm,
                'winning_support_count': record.winning_support_count,
                'root_seed_count': record.root_seed_count,
                'root_seed_ids': record.root_seed_ids,
                'propagation_depth': record.propagation_depth,
                'n_direct_supports': record.n_direct_supports,
                'n_frontier_supports': record.n_frontier_supports,
                'n_unique_source_seeds': record.n_unique_source_seeds,
                'n_unique_bridges': record.n_unique_bridges,
                'neighbor_used_in_fusion': record.neighbor_used_in_fusion,
                'neighbor_evidence_mode': record.neighbor_evidence_mode,
                'neighbor_struct_support_count': record.neighbor_struct_support_count,
                'neighbor_path_only_support_count': record.neighbor_path_only_support_count,
                'candidate_source_type': record.candidate_source_type,
                'candidate_graph_degree': record.candidate_graph_degree,
                'candidate_degree_percentile': record.candidate_degree_percentile,
                'hub_penalty': record.hub_penalty,
                'hub_status': record.hub_status,
                'seed_support_raw': record.seed_support_raw,
                'seed_support_score': record.seed_support_score,
                'downstream_reach_count': record.downstream_reach_count,
                'downstream_reach_weighted_count': record.downstream_reach_weighted_count,
                'downstream_reach_score': record.downstream_reach_score,
                'network_advantage_score': record.network_advantage_score,
                'network_advantage_margin': record.network_advantage_margin,
                'final_score_margin': record.final_score_margin,
                'nam_gate_passed': record.nam_gate_passed,
                'auto_accept_path': record.auto_accept_path,
                'auto_accept_reason': record.auto_accept_reason,
                'nam_fallback_seed_count': record.nam_fallback_seed_count,
                'nam_fallback_seed_ids': record.nam_fallback_seed_ids,
                'nam_support_fallback_used': record.nam_support_fallback_used,
                'winning_support_records_json': record.winning_support_records_json,
                'candidate_support_trace_json': record.candidate_support_trace_json,
                'support_modes_all_json': record.support_modes_all_json,
                'support_seed_ids_all_json': record.support_seed_ids_all_json,
                'support_bridges_all_json': record.support_bridges_all_json,
                'timestamp': record.timestamp
            })
        frame = pd.DataFrame(data).sort_values('final_score', ascending=False)
        return _require_backend_feature_id_frame(
            frame,
            context='Mapping-table output',
            required_columns=('signal_id',),
            optional_columns=('source_seed_id', 'bridge_id'),
        )

    def export_history_to_dataframe(self) -> pd.DataFrame:
        if not self.history:
            return pd.DataFrame()
        frame = pd.DataFrame(self.history).sort_values('timestamp')
        return _require_backend_feature_id_frame(
            frame,
            context='Mapping-history output',
            required_columns=('signal_id',),
        )

    def save_mapping_table(self, filepath: str = "enhanced_mapping_table.csv",
                           annotation_lookup: Optional[Dict[str, Dict[str, str]]] = None):
        Path(filepath).parent.mkdir(parents=True, exist_ok=True)
        df = self.export_to_dataframe(annotation_lookup=annotation_lookup)
        df.to_csv(filepath, index=False, float_format="%.6f")
        logger.info(f"Mapping table saved to: {filepath}")

    def save_history(self, filepath: str = "enhanced_mapping_history.csv"):
        Path(filepath).parent.mkdir(parents=True, exist_ok=True)
        df = self.export_history_to_dataframe()
        if not df.empty:
            df.to_csv(filepath, index=False, float_format="%.6f")
            logger.info(f"Change history saved to: {filepath}")

    def save_statistics(self, filepath: str = "enhanced_mapping_statistics.json"):
        Path(filepath).parent.mkdir(parents=True, exist_ok=True)
        stats_data = {
            'general_stats': self.stats,
            'iteration_stats': self.get_iteration_statistics(),
            'confidence_distribution': self._get_confidence_distribution(),
            'score_distribution': self._get_score_distribution(),
            'total_mappings': len(self.mapping_table),
            'export_timestamp': datetime.now().isoformat(),
            'provenance_statistics': self.get_provenance_statistics()
        }
        with open(filepath, 'w', encoding='utf-8') as f:
            json.dump(stats_data, f, indent=2, ensure_ascii=False)
        logger.info(f"Statistics saved to: {filepath}")

    def _get_confidence_distribution(self) -> Dict[str, int]:
        dist = defaultdict(int)
        for record in self.mapping_table.values():
            dist[record.confidence_level] += 1
        return dict(dist)

    def _get_score_distribution(self) -> Dict[str, float]:
        scores = [record.final_score for record in self.mapping_table.values()]
        if not scores:
            return {}
        return {
            'min_score': float(np.min(scores)),
            'max_score': float(np.max(scores)),
            'mean_score': float(np.mean(scores)),
            'median_score': float(np.median(scores)),
            'std_score': float(np.std(scores))
        }

    def export_support_records_dataframe(self) -> pd.DataFrame:
        if not self.support_records:
            return pd.DataFrame()
        return _require_backend_feature_id_frame(
            pd.DataFrame(self.support_records),
            context='Support-record output',
            required_columns=('unknown_id', 'target_signal_id'),
            optional_columns=('source_seed_id', 'bridge_id'),
        )

    def export_propagation_edges_dataframe(self) -> pd.DataFrame:
        if not self.propagation_edges:
            return pd.DataFrame()
        return _require_backend_feature_id_frame(
            pd.DataFrame(self.propagation_edges),
            context='Propagation-edge output',
            required_columns=('target_signal_id',),
            optional_columns=('source_seed_id', 'bridge_id'),
        )

    def get_provenance_statistics(self) -> Dict[str, Any]:
        mapping_df = self.export_to_dataframe()
        stats: Dict[str, Any] = {
            'overall_support_mode_distribution': {},
            'accepted_by_iteration_and_mode': {},
            'accepted_by_pathway_distance': {},
            'accepted_by_propagation_depth': {},
            'top_source_seeds': [],
            'top_frontier_source_seeds': [],
            'top_bridges': [],
            'top_root_seeds': [],
            'multi_root_fraction': 0.0,
            'hybrid_fraction': 0.0,
        }
        if mapping_df.empty:
            return stats
        mode_series = mapping_df['support_mode'].fillna('').replace('', 'unknown')
        stats['overall_support_mode_distribution'] = mode_series.value_counts().to_dict()
        stats['hybrid_fraction'] = float((mode_series == 'hybrid').mean()) if len(mode_series) else 0.0
        root_counts = pd.to_numeric(mapping_df.get('root_seed_count', pd.Series(dtype=float)), errors='coerce').fillna(0)
        stats['multi_root_fraction'] = float((root_counts > 1).mean()) if len(root_counts) else 0.0
        stats['accepted_by_iteration_and_mode'] = (
            mapping_df.groupby(['iteration', 'support_mode']).size().unstack(fill_value=0).to_dict(orient='index')
            if {'iteration', 'support_mode'}.issubset(mapping_df.columns) else {}
        )
        if 'pathway_distance' in mapping_df.columns:
            stats['accepted_by_pathway_distance'] = mapping_df['pathway_distance'].astype(str).value_counts().to_dict()
        if 'propagation_depth' in mapping_df.columns:
            stats['accepted_by_propagation_depth'] = mapping_df['propagation_depth'].astype(str).value_counts().to_dict()
        if 'source_seed_id' in mapping_df.columns:
            stats['top_source_seeds'] = (
                mapping_df['source_seed_id'].replace('', np.nan).dropna().value_counts().head(20).to_dict()
            )
            stats['top_frontier_source_seeds'] = (
                mapping_df.loc[mapping_df['support_mode'] == 'frontier_2hop', 'source_seed_id']
                .replace('', np.nan).dropna().value_counts().head(20).to_dict()
            )
        if 'bridge_id' in mapping_df.columns:
            stats['top_bridges'] = mapping_df['bridge_id'].replace('', np.nan).dropna().value_counts().head(20).to_dict()
        root_counter: Dict[str, int] = defaultdict(int)
        for item in mapping_df.get('root_seed_ids', []):
            if pd.isna(item) or str(item).strip() == '':
                continue
            for rid in str(item).split(';'):
                rid = rid.strip()
                if rid:
                    root_counter[rid] += 1
        stats['top_root_seeds'] = dict(sorted(root_counter.items(), key=lambda kv: kv[1], reverse=True)[:20])
        return stats

    def save_support_records(self, filepath: str = "support_records.csv"):
        Path(filepath).parent.mkdir(parents=True, exist_ok=True)
        df = self.export_support_records_dataframe()
        if not df.empty:
            df.to_csv(filepath, index=False, float_format="%.6f")
            logger.info(f"Support-evidence details saved to: {filepath}")

    def save_propagation_edges(self, filepath: str = "propagation_edges.csv"):
        Path(filepath).parent.mkdir(parents=True, exist_ok=True)
        df = self.export_propagation_edges_dataframe()
        if not df.empty:
            df.to_csv(filepath, index=False, float_format="%.6f")
            logger.info(f"Propagation edge table saved to: {filepath}")

    def save_provenance_statistics(self, filepath: str = "provenance_statistics.json"):
        Path(filepath).parent.mkdir(parents=True, exist_ok=True)
        with open(filepath, 'w', encoding='utf-8') as f:
            json.dump(self.get_provenance_statistics(), f, indent=2, ensure_ascii=False)
        logger.info(f"Propagation statistics saved to: {filepath}")

    def print_summary(self):
        print(f"\n{'='*60}")
        print("Metabolite-to-feature Mapping Summary")
        print(f"{'='*60}")
        print("📊 Overall statistics:")
        print(f"  - Current mappings: {len(self.mapping_table)}")
        print(f"  - Total updates: {self.stats['total_updates']}")
        print(f"  - New annotations: {self.stats['new_annotations']}")
        print(f"  - Overridden annotations: {self.stats['annotations_overridden']}")
        print(f"  - Score improvements: {self.stats['score_improvements']}")
        print(f"  - Rejected for low score: {self.stats['rejected_low_scores']}")
        if self.mapping_table:
            scores = [r.final_score for r in self.mapping_table.values()]
            print("\n📈 Score distribution:")
            print(f"  - Mean score: {np.mean(scores):.4f}")
            print(f"  - Highest score: {np.max(scores):.4f}")
            print(f"  - Lowest score: {np.min(scores):.4f}")
            conf_dist = self._get_confidence_distribution()
            print("\n🎯 Confidence distribution:")
            for conf, count in conf_dist.items():
                print(f"  - {conf}: {count} ({count/len(self.mapping_table)*100:.1f}%)")
            prov_stats = self.get_provenance_statistics()
            if prov_stats.get('overall_support_mode_distribution'):
                print("\n🧭 Propagation-source distribution:")
                for mode, count in prov_stats['overall_support_mode_distribution'].items():
                    print(f"  - {mode}: {count}")
            iter_stats = self.get_iteration_statistics()
            print("\n🔄 Contribution by iteration:")
            for iteration in sorted(iter_stats.keys()):
                stats = iter_stats[iteration]
                print(
                    f"  Iteration {iteration + 1}: {stats['count']} mappings "
                    f"(mean score: {stats['avg_score']:.4f}, highest score: {stats['max_score']:.4f})"
                )
        auto_annotations = self.get_auto_annotations()
        high_conf = self.get_high_confidence_annotations()
        print("\n✅ Quality assessment:")
        print(
            f"  - Auto-annotation level (≥{self.auto_annotation_threshold}): {len(auto_annotations)}"
        )
        print(f"  - Medium-to-high confidence: {len(high_conf)}")
        if self.history:
            print("\n📝 Change history:")
            print(f"  - History records: {len(self.history)}")
            recent_changes = len([h for h in self.history if
                                 datetime.fromisoformat(h['timestamp']) >
                                 datetime.now().replace(hour=0, minute=0, second=0, microsecond=0)])
            print(f"  - Changes today: {recent_changes}")


# ==================== 迭代注释管理模块 ====================
class IterativeAnnotationManager:
    def __init__(self, config: Config):
        self.config = config
        self.iteration_history: List[IterationResult] = []
        self.mapping_manager = MetaboliteFeatureMappingTable(
            min_score_threshold=config.MIN_SCORE_THRESHOLD,
            auto_annotation_threshold=config.AUTO_ACCEPT_SCORE_THRESHOLD
        )
        self.seed_iteration_map: Dict[str, int] = {}
        self.seed_depth_map: Dict[str, int] = {}
        self.seed_root_ids_map: Dict[str, Set[str]] = {}
        self._annotation_lookup_cache: Optional[Dict[str, Dict[str, str]]] = None
        self.runtime_seeds_snapshot: Optional[pd.DataFrame] = None
        self.last_conflict_summary: Dict[str, Any] = {}
        self.original_seeds_baseline: Optional[pd.DataFrame] = None
        self.unknown_catalog_baseline: Optional[pd.DataFrame] = None
        self.original_seed_ids: Set[str] = set()
        self.unknown_catalog_ids: Set[str] = set()
        self.last_authoritative_mapping_ids: Set[str] = set()
        self.last_authoritative_mapping_keys: Dict[str, str] = {}
        self.last_conflict_withdrawn_signal_ids: Set[str] = set()
        self.last_dependency_withdrawn_signal_ids: Set[str] = set()
        self.last_state_reconciliation: Dict[str, Any] = {}
        self.last_conflict_precheck_summary: Dict[str, Any] = {}
        self.last_iteration_decision_reason: str = ''

    def _get_annotation_lookup(self) -> Dict[str, Dict[str, str]]:
        if self._annotation_lookup_cache is None:
            self._annotation_lookup_cache = DataLoader.build_annotation_lookup(
                self.config.SEED_PATH,
                self.config.PUBCHEM_MAP_PATH,
                self.config.MSP_PATH,
                getattr(self.config, 'PMD_DB_DIR', ''),
                getattr(self.config, 'PMD_COMPOUND_ID_MAP_PATH', ''),
            )
        return self._annotation_lookup_cache

    def set_runtime_seeds_snapshot(self, seeds: pd.DataFrame) -> None:
        self.runtime_seeds_snapshot = seeds.copy() if seeds is not None else None

    @classmethod
    def _canonical_state_value(cls, value: Any) -> Any:
        """Convert runtime mapping state into an exact, deterministic JSON value."""
        if isinstance(value, np.generic):
            return cls._canonical_state_value(value.item())
        if isinstance(value, dict):
            return {
                str(key): cls._canonical_state_value(item)
                for key, item in sorted(value.items(), key=lambda pair: str(pair[0]))
            }
        if isinstance(value, (list, tuple)):
            return [cls._canonical_state_value(item) for item in value]
        if isinstance(value, set):
            normalized = [cls._canonical_state_value(item) for item in value]
            return sorted(
                normalized,
                key=lambda item: json.dumps(item, sort_keys=True, separators=(',', ':'), ensure_ascii=True),
            )
        if isinstance(value, float):
            if np.isnan(value):
                return 'NaN'
            if np.isposinf(value):
                return 'Infinity'
            if np.isneginf(value):
                return '-Infinity'
            return value.hex()
        return value

    def authoritative_state_payload(self) -> Dict[str, Any]:
        """Return the complete scientifically relevant mapping state for convergence checks."""
        mapping_rows: List[Dict[str, Any]] = []
        for signal_id in sorted(self.mapping_manager.mapping_table, key=feature_id_sort_key):
            record = self.mapping_manager.mapping_table[signal_id]
            record_payload = asdict(record)
            # Wall-clock timestamps are audit metadata and cannot affect the next qualification round.
            record_payload.pop('timestamp', None)
            mapping_rows.append(self._canonical_state_value(record_payload))
        mapping_ids = set(self.mapping_manager.mapping_table)
        unknown_ids = sorted(
            self.unknown_catalog_ids - mapping_ids,
            key=feature_id_sort_key,
        )
        return {
            'mappings': mapping_rows,
            'unknown_feature_ids': unknown_ids,
        }

    def authoritative_state_fingerprint(self) -> str:
        payload = json.dumps(
            self.authoritative_state_payload(),
            sort_keys=True,
            separators=(',', ':'),
            ensure_ascii=True,
        ).encode('utf-8')
        return hashlib.sha256(payload).hexdigest().upper()

    _CYCLE_AUDIT_KEYS = {
        'timestamp',
        'iteration',
        'active_iteration',
        'source_seed_iteration',
        'target_iteration',
        'old_iteration',
        'new_iteration',
    }

    @classmethod
    def _cycle_projection_value(cls, value: Any, *, field_name: str = '') -> Any:
        """Remove monotonic audit iteration fields from a semantic cycle projection."""
        if isinstance(value, np.generic):
            return cls._cycle_projection_value(value.item(), field_name=field_name)
        if isinstance(value, str) and field_name.endswith('_json'):
            try:
                parsed = json.loads(value)
            except Exception:
                return value
            return cls._cycle_projection_value(parsed, field_name=field_name)
        if isinstance(value, dict):
            return {
                str(key): cls._cycle_projection_value(item, field_name=str(key))
                for key, item in sorted(value.items(), key=lambda pair: str(pair[0]))
                if str(key) not in cls._CYCLE_AUDIT_KEYS
            }
        if isinstance(value, (list, tuple)):
            return [cls._cycle_projection_value(item, field_name=field_name) for item in value]
        if isinstance(value, set):
            projected = [cls._cycle_projection_value(item, field_name=field_name) for item in value]
            return sorted(
                projected,
                key=lambda item: json.dumps(
                    cls._canonical_state_value(item),
                    sort_keys=True,
                    separators=(',', ':'),
                    ensure_ascii=True,
                ),
            )
        return value

    def authoritative_cycle_state_payload(self,
                                          next_frontier_feature_ids: Iterable[str]) -> Dict[str, Any]:
        """Return semantic mapping state plus the frontier that drives the next round."""
        mapping_rows: List[Dict[str, Any]] = []
        for signal_id in sorted(self.mapping_manager.mapping_table, key=feature_id_sort_key):
            record = self.mapping_manager.mapping_table[signal_id]
            projected = self._cycle_projection_value(asdict(record))
            mapping_rows.append(self._canonical_state_value(projected))
        mapping_ids = set(self.mapping_manager.mapping_table)
        unknown_ids = sorted(
            self.unknown_catalog_ids - mapping_ids,
            key=feature_id_sort_key,
        )
        frontier_ids = sorted({
            require_feature_id(value, context='Cycle-projection frontier Feature ID')
            for value in (next_frontier_feature_ids or [])
        }, key=feature_id_sort_key)
        return {
            'mappings': mapping_rows,
            'unknown_feature_ids': unknown_ids,
            'next_frontier_feature_ids': frontier_ids,
        }

    def authoritative_cycle_state_fingerprint(self,
                                              next_frontier_feature_ids: Iterable[str]) -> str:
        payload = json.dumps(
            self.authoritative_cycle_state_payload(next_frontier_feature_ids),
            sort_keys=True,
            separators=(',', ':'),
            ensure_ascii=True,
        ).encode('utf-8')
        return hashlib.sha256(payload).hexdigest().upper()

    @staticmethod
    def _canonicalize_runtime_feature_frame(frame: pd.DataFrame, *, context: str) -> pd.DataFrame:
        fixed = frame.copy()
        if 'compound_id' not in fixed.columns:
            if fixed.empty:
                fixed['compound_id'] = pd.Series(dtype='object')
            else:
                raise FeatureIdError(f"{context} is missing the required 'compound_id' column.")
        fixed['compound_id'] = [
            require_feature_id(value, context=f'{context} compound_id[{index}]')
            for index, value in enumerate(fixed['compound_id'].tolist())
        ]
        if fixed['compound_id'].duplicated().any():
            duplicates = fixed.loc[fixed['compound_id'].duplicated(keep=False), 'compound_id'].tolist()
            raise FeatureIdError(f'{context} contains duplicate Feature IDs: {duplicates[:20]}')
        # ``feature_id`` is an explicit output-facing alias.  Rebuilding it from
        # compound_id prevents promoted rows from carrying the historical blank
        # values that previously escaped into the final runtime snapshot.
        fixed['feature_id'] = fixed['compound_id']
        return _require_backend_feature_id_frame(
            fixed,
            context=context,
            required_columns=('compound_id', 'feature_id'),
        )

    def initialize_authoritative_runtime_state(self,
                                               seeds: pd.DataFrame,
                                               unknowns: pd.DataFrame) -> Tuple[pd.DataFrame, pd.DataFrame]:
        """Freeze the immutable input partitions used for every later reconciliation."""
        original = self._canonicalize_runtime_feature_frame(seeds, context='Original seed baseline')
        unknown_catalog = self._canonicalize_runtime_feature_frame(unknowns, context='Unknown catalog baseline')
        if 'seed_confidence' not in original.columns:
            original['seed_confidence'] = 1.0
        original_ids = set(original['compound_id'].tolist())
        unknown_ids = set(unknown_catalog['compound_id'].tolist())
        overlap = sorted(original_ids & unknown_ids, key=feature_id_sort_key)
        if overlap:
            raise DataProcessingError(
                f'Original seeds and unknown catalog overlap for Feature IDs: {overlap[:20]}'
            )
        self.original_seeds_baseline = original.copy(deep=True)
        self.unknown_catalog_baseline = unknown_catalog.copy(deep=True)
        self.original_seed_ids = original_ids
        self.unknown_catalog_ids = unknown_ids
        self.last_authoritative_mapping_ids = set()
        self.last_authoritative_mapping_keys = {}
        self.last_conflict_withdrawn_signal_ids = set()
        self.last_dependency_withdrawn_signal_ids = set()
        self.last_conflict_precheck_summary = {}
        self.last_iteration_decision_reason = ''
        return self.reconcile_authoritative_runtime_state(iteration=-1, revalidate_dependencies=False)

    @staticmethod
    def _mapping_support_seed_ids(record: MappingRecord) -> List[str]:
        winning_raw_ids: List[Any] = []
        support_rows = MetaboliteFeatureMappingTable._safe_json_loads(
            getattr(record, 'winning_support_records_json', '[]'),
            [],
        )
        if isinstance(support_rows, list):
            for row in support_rows:
                if isinstance(row, dict):
                    winning_raw_ids.append(row.get('source_seed_id', ''))
        winning_raw_ids.append(getattr(record, 'source_seed_id', ''))

        # ``support_seed_ids_all_json`` may include candidate-trace or fallback
        # supports that did not decide the accepted mapping.  It must not keep a
        # mapping alive after its actual winning/pathway source was withdrawn.
        # Use it only for legacy records that lack explicit winning provenance.
        raw_ids = [value for value in winning_raw_ids if DataLoader._clean_meta_text(value)]
        if not raw_ids:
            support_ids = MetaboliteFeatureMappingTable._safe_json_loads(
                getattr(record, 'support_seed_ids_all_json', '[]'),
                [],
            )
            if isinstance(support_ids, list):
                raw_ids.extend(support_ids)
        canonical: Set[str] = set()
        for index, value in enumerate(raw_ids):
            sid = optional_require_feature_id(
                value,
                context=f'Mapping {record.signal_id} support_seed_id[{index}]',
            )
            if sid:
                canonical.add(sid)
        return sorted(canonical, key=feature_id_sort_key)

    def _projected_dependency_closure(self,
                                      mapping_table: Dict[str, MappingRecord],
                                      *,
                                      invalidated_source_ids: Optional[Iterable[str]] = None) -> Tuple[
                                          Set[str],
                                          Dict[str, List[str]],
                                          Set[str],
                                      ]:
        """Evaluate dependency reachability without mutating authoritative state.

        The atomic conflict planner uses this projection before committing any
        owner displacement.  A proposed mapping is not admissible when its
        declared winning support disappears in the same plan, or when proposed
        mappings form an unrooted dependency cycle.  Records without declared
        winning support remain valid independent/direct evidence, matching the
        authoritative reconciliation policy.
        """
        valid_sources = set(self.original_seed_ids)
        invalidated_sources = {
            require_feature_id(value, context='Projected invalidated dependency source')
            for value in (invalidated_source_ids or [])
        }
        support_by_signal: Dict[str, List[str]] = {}
        unresolved: Dict[str, List[str]] = {}
        forced_invalid: Set[str] = set()
        for raw_signal_id, record in mapping_table.items():
            signal_id = require_feature_id(
                raw_signal_id,
                context='Projected dependency mapping Feature ID',
            )
            support_ids = self._mapping_support_seed_ids(record)
            support_by_signal[signal_id] = support_ids
            if support_ids:
                unresolved[signal_id] = support_ids
                if signal_id not in invalidated_sources and invalidated_sources.intersection(support_ids):
                    forced_invalid.add(signal_id)
            else:
                valid_sources.add(signal_id)

        progress = True
        while progress and unresolved:
            progress = False
            for signal_id in list(unresolved):
                if signal_id in forced_invalid:
                    continue
                if all(source_id in valid_sources for source_id in unresolved[signal_id]):
                    valid_sources.add(signal_id)
                    unresolved.pop(signal_id)
                    progress = True

        return set(unresolved), support_by_signal, forced_invalid

    def revalidate_mapping_dependency_closure(self,
                                               *,
                                               iteration: Optional[int] = None,
                                               invalidated_source_ids: Optional[Iterable[str]] = None) -> Set[str]:
        """Withdraw mappings that have no path to an original or independent seed.

        Empty-support records are retained for backwards-compatible local/direct
        evidence.  Records with declared winning support are retained only when
        every declared source is reachable and its mapping identity is unchanged.
        The fixed-point scan is deterministic and recursively removes stale
        descendants.
        """
        invalid_ids, support_by_signal, forced_invalid = self._projected_dependency_closure(
            self.mapping_manager.mapping_table,
            invalidated_source_ids=invalidated_source_ids,
        )

        withdrawn: Set[str] = set()
        for signal_id in sorted(invalid_ids, key=feature_id_sort_key):
            support_ids = support_by_signal.get(signal_id, [])
            removed = self.mapping_manager.withdraw_mapping(
                signal_id,
                event_type='withdraw_dependency',
                reason=(
                    'declared_winning_support_mapping_changed'
                    if signal_id in forced_invalid
                    else 'declared_winning_support_unavailable'
                ),
                iteration=iteration,
                dependency_seed_ids=support_ids,
            )
            if removed is not None:
                withdrawn.add(signal_id)
        self.last_dependency_withdrawn_signal_ids = withdrawn
        return withdrawn

    def _rebuild_seed_provenance_from_current_mapping(self) -> None:
        self.initialize_seed_provenance(self.original_seeds_baseline if self.original_seeds_baseline is not None else pd.DataFrame())
        mapping_table = self.mapping_manager.mapping_table
        root_cache: Dict[str, Set[str]] = {sid: {sid} for sid in self.original_seed_ids}

        def resolve_roots(signal_id: str, stack: Set[str]) -> Set[str]:
            if signal_id in root_cache:
                return set(root_cache[signal_id])
            if signal_id in stack:
                return set()
            record = mapping_table.get(signal_id)
            if record is None:
                return set()
            roots: Set[str] = set()
            next_stack = set(stack)
            next_stack.add(signal_id)
            for source_id in self._mapping_support_seed_ids(record):
                if source_id in self.original_seed_ids or source_id in mapping_table:
                    roots.update(resolve_roots(source_id, next_stack))
            if not roots:
                for value in str(getattr(record, 'root_seed_ids', '') or '').split(';'):
                    root_id = optional_require_feature_id(
                        value,
                        context=f'Mapping {signal_id} root_seed_id',
                    )
                    if root_id in self.original_seed_ids:
                        roots.add(root_id)
            if not roots:
                roots.add(signal_id)
            root_cache[signal_id] = set(roots)
            return roots

        for signal_id, record in mapping_table.items():
            self.seed_iteration_map[signal_id] = int(record.iteration) + 1
            self.seed_depth_map[signal_id] = int(record.propagation_depth or 1)
            self.seed_root_ids_map[signal_id] = resolve_roots(signal_id, set())

    def authoritative_feature_ids(self) -> Set[str]:
        return set(self.original_seed_ids) | set(self.mapping_manager.mapping_table)

    def reconcile_authoritative_runtime_state(self,
                                              *,
                                              iteration: Optional[int] = None,
                                              revalidate_dependencies: bool = True) -> Tuple[pd.DataFrame, pd.DataFrame]:
        if self.original_seeds_baseline is None or self.unknown_catalog_baseline is None:
            raise DataProcessingError('Authoritative seed/unknown baselines have not been initialized.')
        current_mapping_keys = self.mapping_manager.get_current_annotations()
        identity_changed_ids = {
            signal_id
            for signal_id, annotation_key in current_mapping_keys.items()
            if (
                signal_id in self.last_authoritative_mapping_keys and
                self.last_authoritative_mapping_keys[signal_id] != annotation_key
            )
        }
        dependency_withdrawn = (
            self.revalidate_mapping_dependency_closure(
                iteration=iteration,
                invalidated_source_ids=identity_changed_ids,
            )
            if revalidate_dependencies
            else set()
        )
        mapping_ids = set(self.mapping_manager.mapping_table)
        invalid_mapping_ids = sorted(mapping_ids - self.unknown_catalog_ids, key=feature_id_sort_key)
        if invalid_mapping_ids:
            raise DataProcessingError(
                'Current mappings contain Feature IDs outside the immutable unknown catalog: '
                f'{invalid_mapping_ids[:20]}'
            )

        current_annotations = self.mapping_manager.get_current_annotations()
        seeds = self.update_seed_data(self.original_seeds_baseline.copy(deep=True), current_annotations)
        seeds = self._canonicalize_runtime_feature_frame(seeds, context='Authoritative runtime seeds')
        unknowns = self.unknown_catalog_baseline[
            ~self.unknown_catalog_baseline['compound_id'].isin(mapping_ids)
        ].copy(deep=True)
        unknowns = self._canonicalize_runtime_feature_frame(unknowns, context='Authoritative runtime unknowns')
        self._rebuild_seed_provenance_from_current_mapping()
        self.set_runtime_seeds_snapshot(seeds)

        authoritative_ids = self.authoritative_feature_ids()
        runtime_ids = set(seeds['compound_id'].tolist())
        unknown_ids = set(unknowns['compound_id'].tolist())
        expected_unknown_ids = self.unknown_catalog_ids - mapping_ids
        if runtime_ids != authoritative_ids or unknown_ids != expected_unknown_ids:
            raise DataProcessingError(
                'Authoritative runtime-state invariant failed: '
                f'runtime={len(runtime_ids)}/{len(authoritative_ids)}, '
                f'unknown={len(unknown_ids)}/{len(expected_unknown_ids)}'
            )
        if runtime_ids & unknown_ids:
            raise DataProcessingError('Authoritative runtime seeds and unknowns are not disjoint.')

        withdrawn_this_round = (
            set(self.last_conflict_withdrawn_signal_ids) | set(dependency_withdrawn)
        ) - mapping_ids
        reentered_unknown_ids = withdrawn_this_round & self.unknown_catalog_ids
        preexisting_reentered_ids = reentered_unknown_ids & self.last_authoritative_mapping_ids
        same_round_transient_ids = reentered_unknown_ids - self.last_authoritative_mapping_ids
        self.last_state_reconciliation = {
            'original_seed_count': len(self.original_seed_ids),
            'unknown_catalog_count': len(self.unknown_catalog_ids),
            'current_mapping_count': len(mapping_ids),
            'runtime_seed_count': len(runtime_ids),
            'runtime_unknown_count': len(unknown_ids),
            'dependency_withdrawn_count': len(dependency_withdrawn),
            'dependency_withdrawn_signal_ids': sorted(dependency_withdrawn, key=feature_id_sort_key),
            'mapping_identity_changed_count': len(identity_changed_ids),
            'mapping_identity_changed_signal_ids': sorted(identity_changed_ids, key=feature_id_sort_key),
            'reentered_unknown_count': len(reentered_unknown_ids),
            'reentered_unknown_signal_ids': sorted(reentered_unknown_ids, key=feature_id_sort_key),
            'revalidation_reentered_unknown_count': len(preexisting_reentered_ids),
            'revalidation_reentered_unknown_signal_ids': sorted(
                preexisting_reentered_ids,
                key=feature_id_sort_key,
            ),
            'same_round_transient_withdrawal_count': len(same_round_transient_ids),
            'same_round_transient_withdrawal_signal_ids': sorted(
                same_round_transient_ids,
                key=feature_id_sort_key,
            ),
            'state_invariants_ok': True,
        }
        self.last_authoritative_mapping_ids = mapping_ids
        self.last_authoritative_mapping_keys = self.mapping_manager.get_current_annotations()
        return seeds, unknowns

    def assert_final_artifact_frames(self,
                                     runtime_seeds: pd.DataFrame,
                                     final_annotated_seeds: pd.DataFrame) -> None:
        authoritative_ids = self.authoritative_feature_ids()
        runtime_ids = set(runtime_seeds['compound_id'].astype(str))
        final_ids = set(final_annotated_seeds['compound_id'].astype(str))
        if runtime_ids != authoritative_ids:
            raise DataProcessingError(
                'Final runtime seed snapshot does not equal original seeds plus current mappings.'
            )
        unexpected_final = sorted(final_ids - authoritative_ids, key=feature_id_sort_key)
        if unexpected_final:
            raise DataProcessingError(
                f'Final annotated seeds contain non-authoritative Feature IDs: {unexpected_final[:20]}'
            )

    def initialize_seed_provenance(self, seeds: pd.DataFrame) -> None:
        self.seed_iteration_map = {}
        self.seed_depth_map = {}
        self.seed_root_ids_map = {}
        if 'compound_id' not in seeds.columns:
            return
        for signal_id in seeds['compound_id'].astype(str):
            sid = str(signal_id).strip()
            if not sid:
                continue
            self.seed_iteration_map[sid] = 0
            self.seed_depth_map[sid] = 0
            self.seed_root_ids_map[sid] = {sid}

    def get_seed_provenance_maps(self) -> Tuple[Dict[str, int], Dict[str, int], Dict[str, Set[str]]]:
        return self.seed_iteration_map.copy(), self.seed_depth_map.copy(), {k: set(v) for k, v in self.seed_root_ids_map.items()}

    @property
    def all_annotations(self) -> Dict[str, Tuple[str, float, int]]:
        result = {}
        for signal_id, record in self.mapping_manager.mapping_table.items():
            result[signal_id] = (record.annotation_key, record.final_score, record.iteration)
        return result

    def should_continue_iteration(self,
                                  current_iteration: int,
                                  new_annotations_this_round: int,
                                  *,
                                  state_changed_requires_revalidation: bool = False,
                                  authoritative_state_changed: Optional[bool] = None) -> bool:
        if authoritative_state_changed is False:
            self.last_iteration_decision_reason = 'converged_no_authoritative_change'
            logger.info("Authoritative mapping state did not change; iteration has converged")
            return False
        if current_iteration >= self.config.MAX_ITERATIONS - 1:
            self.last_iteration_decision_reason = 'maximum_iterations_reached'
            logger.info(f"🛑 Maximum iteration count ({self.config.MAX_ITERATIONS}) reached; stopping")
            return False
        if state_changed_requires_revalidation:
            self.last_iteration_decision_reason = 'continue_revalidate_withdrawn_authoritative_mapping'
            logger.info(
                "Continuing because withdrawn mappings re-entered the authoritative unknown catalog"
            )
            return True
        if new_annotations_this_round < self.config.MIN_NEW_EFFECTIVE_ANNOTATIONS:
            self.last_iteration_decision_reason = 'below_minimum_effective_updates'
            logger.info(
                f"🛑 Effective new annotations ({new_annotations_this_round}) are below the "
                f"threshold ({self.config.MIN_NEW_EFFECTIVE_ANNOTATIONS}); stopping"
            )
            return False
        self.last_iteration_decision_reason = 'continue_effective_updates'
        return True

    @staticmethod
    def _candidate_to_inchikey14(candidate_id: str) -> Optional[str]:
        s = DataLoader._clean_meta_text(candidate_id).upper()
        if re.fullmatch(r'[A-Z]{14}-[A-Z]{10}-[A-Z]', s):
            return s.split('-', 1)[0]
        if re.fullmatch(r'[A-Z]{14}', s):
            return s
        return None

    @staticmethod
    def _conflict_rt_diff(query_rt: Any, predicted_rt: Any) -> float:
        try:
            qrt = float(query_rt)
            prt = float(predicted_rt)
        except Exception:
            return float('inf')
        if not np.isfinite(qrt) or not np.isfinite(prt) or qrt <= 0 or prt <= 0:
            return float('inf')
        return abs(qrt - prt)

    @staticmethod
    def _get_result_rt_for_conflict(result_obj: Any, cid_to_rt: Dict[str, float]) -> Optional[float]:
        for attr in ['candidate_rt_calibrated', 'annotation_rt', 'candidate_rt_raw']:
            value = getattr(result_obj, attr, None)
            try:
                if value is not None and np.isfinite(float(value)) and float(value) > 0:
                    return float(value)
            except Exception:
                pass
        fallback = cid_to_rt.get(getattr(result_obj, 'pubchem_cid', ''), None)
        try:
            if fallback is not None and np.isfinite(float(fallback)) and float(fallback) > 0:
                return float(fallback)
        except Exception:
            pass
        return None

    @staticmethod
    def _get_record_rt_for_conflict(record_obj: Any, cid_to_rt: Dict[str, float]) -> Optional[float]:
        for attr in ['candidate_rt_calibrated', 'annotation_rt', 'candidate_rt_raw']:
            value = getattr(record_obj, attr, None)
            try:
                if value is not None and np.isfinite(float(value)) and float(value) > 0:
                    return float(value)
            except Exception:
                pass
        fallback = cid_to_rt.get(getattr(record_obj, 'pubchem_cid', ''), None)
        try:
            if fallback is not None and np.isfinite(float(fallback)) and float(fallback) > 0:
                return float(fallback)
        except Exception:
            pass
        return None

    def _resolve_candidate_identity(self, candidate_id: Any) -> Dict[str, str]:
        raw = DataLoader._clean_meta_text(candidate_id)
        meta = DataLoader.resolve_annotation_meta(self._get_annotation_lookup(), raw)
        resolved = {
            'internal_id': DataLoader._clean_meta_text(meta.get('internal_id', '')) or raw,
            'pmd_compound_id': DataLoader._normalize_pmd_compound_id_text(meta.get('pmd_compound_id', '') or meta.get('internal_id', '') or raw),
            'inchikey': DataLoader._normalize_inchikey_text(meta.get('inchikey', '') or raw),
            'inchikey14': DataLoader._normalize_inchikey14_text(meta.get('inchikey14', '') or meta.get('inchikey', '') or raw),
            'pubchem_cid': DataLoader._normalize_pubchem_cid_text(meta.get('pubchem_cid', '') or raw),
            'pms_id': DataLoader._clean_meta_text(meta.get('pms_id', '')),
            'compound_name': DataLoader._clean_meta_text(meta.get('compound_name', '')),
            'canonical_smiles': DataLoader._clean_meta_text(meta.get('canonical_smiles', '') or meta.get('smiles', '')),
        }
        if not resolved['inchikey14']:
            resolved['inchikey14'] = self._candidate_to_inchikey14(raw) or ''
        if not resolved['compound_name']:
            resolved['compound_name'] = DataLoader._best_annotation_label(resolved)
        return resolved

    def _register_runtime_annotation_meta(self, candidate_id: Any, resolved: Dict[str, str]) -> None:
        aliases = [candidate_id, resolved.get('internal_id', ''), resolved.get('pmd_compound_id', ''), resolved.get('inchikey', ''), resolved.get('inchikey14', ''), resolved.get('pubchem_cid', ''), resolved.get('pms_id', '')]
        DataLoader._register_annotation_aliases(
            self._get_annotation_lookup(),
            aliases,
            internal_id=resolved.get('internal_id', ''),
            pmd_compound_id=resolved.get('pmd_compound_id', ''),
            inchikey=resolved.get('inchikey', ''),
            inchikey14=resolved.get('inchikey14', ''),
            pubchem_cid=resolved.get('pubchem_cid', ''),
            pms_id=resolved.get('pms_id', ''),
            compound_name=resolved.get('compound_name', ''),
            canonical_smiles=resolved.get('canonical_smiles', ''),
        )

    def enrich_seed_identities(self, seeds: pd.DataFrame) -> pd.DataFrame:
        if seeds is None or len(seeds) == 0:
            return seeds
        seeds = seeds.copy()
        for col in [DataLoader.PMD_COMPOUND_ID_COLUMN, 'annotation_primary_id', 'inchikey', 'inchikey14', 'PubChem CID', 'PMS_ID', 'compound_name']:
            if col not in seeds.columns:
                seeds[col] = pd.Series(np.nan, index=seeds.index, dtype='object')
        if 'seed_confidence' not in seeds.columns:
            seeds['seed_confidence'] = 1.0

        def _clean_or_nan(v: Any) -> Any:
            s = DataLoader._clean_meta_text(v)
            return s if s else np.nan
        def _ik_or_nan(v: Any) -> Any:
            s = DataLoader._normalize_inchikey_text(v)
            return s if s else np.nan
        def _ik14_or_nan(v: Any) -> Any:
            s = DataLoader._normalize_inchikey14_text(v)
            return s if s else np.nan
        def _cid_or_nan(v: Any) -> Any:
            s = DataLoader._normalize_pubchem_cid_text(v)
            return s if s else np.nan
        def _pmd_or_nan(v: Any) -> Any:
            s = DataLoader._normalize_pmd_compound_id_text(v)
            return s if s else np.nan

        use_pmd_ids = bool(DataLoader.resolve_pmd_db_dir(getattr(self.config, 'PMD_DB_DIR', ''), getattr(self.config, 'PMD_COMPOUND_ID_MAP_PATH', ''), getattr(self.config, 'PATHWAY_PATH', '')))
        diff_col = DataLoader.PMD_COMPOUND_ID_COLUMN if use_pmd_ids else 'inchikey14'
        before_diffusable = int(seeds[diff_col].notna().sum())
        fill_counts = defaultdict(int)
        for idx, row in seeds.iterrows():
            probe_keys = [
                row.get(DataLoader.PMD_COMPOUND_ID_COLUMN, ''),
                row.get('inchikey14', ''), row.get('inchikey', ''), row.get('PubChem CID', ''), row.get('PMS_ID', ''),
                row.get('annotation_primary_id', ''), row.get('compound_id', '')
            ]
            primary_key = ''
            resolved: Dict[str, str] = {}
            for probe in probe_keys:
                probe_clean = DataLoader._clean_meta_text(probe)
                if not probe_clean:
                    continue
                if not primary_key:
                    primary_key = probe_clean
                meta = self._resolve_candidate_identity(probe_clean)
                if (DataLoader._clean_meta_text(meta.get('internal_id', '')) or
                        DataLoader._normalize_pmd_compound_id_text(meta.get('pmd_compound_id', '')) or
                        DataLoader._normalize_inchikey14_text(meta.get('inchikey14', '')) or
                        DataLoader._normalize_pubchem_cid_text(meta.get('pubchem_cid', '')) or
                        DataLoader._clean_meta_text(meta.get('pms_id', ''))):
                    resolved = meta
                    break
            if not primary_key or not resolved:
                continue
            self._register_runtime_annotation_meta(primary_key, resolved)
            if pd.isna(row.get('annotation_primary_id')) and resolved.get('internal_id'):
                seeds.at[idx, 'annotation_primary_id'] = resolved['internal_id']
                fill_counts['annotation_primary_id'] += 1
            if not DataLoader._normalize_pmd_compound_id_text(row.get(DataLoader.PMD_COMPOUND_ID_COLUMN, '')) and resolved.get('pmd_compound_id'):
                seeds.at[idx, DataLoader.PMD_COMPOUND_ID_COLUMN] = resolved['pmd_compound_id']
                fill_counts[DataLoader.PMD_COMPOUND_ID_COLUMN] += 1
            if not DataLoader._normalize_inchikey_text(row.get('inchikey', '')) and resolved.get('inchikey'):
                seeds.at[idx, 'inchikey'] = resolved['inchikey']
                fill_counts['inchikey'] += 1
            if not DataLoader._normalize_inchikey14_text(row.get('inchikey14', '')) and resolved.get('inchikey14'):
                seeds.at[idx, 'inchikey14'] = resolved['inchikey14']
                fill_counts['inchikey14'] += 1
            if not DataLoader._normalize_pubchem_cid_text(row.get('PubChem CID', '')) and resolved.get('pubchem_cid'):
                seeds.at[idx, 'PubChem CID'] = resolved['pubchem_cid']
                fill_counts['PubChem CID'] += 1
            if not DataLoader._clean_meta_text(row.get('PMS_ID', '')) and resolved.get('pms_id'):
                seeds.at[idx, 'PMS_ID'] = resolved['pms_id']
                fill_counts['PMS_ID'] += 1
            if not DataLoader._clean_meta_text(row.get('compound_name', '')) and resolved.get('compound_name'):
                seeds.at[idx, 'compound_name'] = resolved['compound_name']
                fill_counts['compound_name'] += 1
        seeds['annotation_primary_id'] = seeds['annotation_primary_id'].apply(_clean_or_nan)
        seeds[DataLoader.PMD_COMPOUND_ID_COLUMN] = seeds[DataLoader.PMD_COMPOUND_ID_COLUMN].apply(_pmd_or_nan)
        seeds['inchikey'] = seeds['inchikey'].apply(_ik_or_nan)
        seeds['inchikey14'] = seeds['inchikey14'].apply(_ik14_or_nan)
        seeds['PubChem CID'] = seeds['PubChem CID'].apply(lambda x: _cid_or_nan(x) if DataLoader._normalize_pubchem_cid_text(x) else (_clean_or_nan(x)))
        seeds['PMS_ID'] = seeds['PMS_ID'].apply(_clean_or_nan)
        seeds['compound_name'] = seeds['compound_name'].apply(_clean_or_nan)
        after_diffusable = int(seeds[diff_col].notna().sum())
        logger.info(
            "seed identity enrichment completed: %s %d -> %d (+%d), filled pmd_compound_id=%d, internal_id=%d, inchikey=%d, PubChem CID=%d, PMS_ID=%d, compound_name=%d",
            diff_col, before_diffusable, after_diffusable, after_diffusable - before_diffusable,
            fill_counts.get(DataLoader.PMD_COMPOUND_ID_COLUMN, 0),
            fill_counts.get('annotation_primary_id', 0), fill_counts.get('inchikey', 0),
            fill_counts.get('PubChem CID', 0), fill_counts.get('PMS_ID', 0), fill_counts.get('compound_name', 0),
        )
        return seeds

    def get_effective_updates(self, signal_ids: Iterable[str]) -> Dict[str, str]:
        effective: Dict[str, str] = {}
        for signal_id in signal_ids:
            sid = str(signal_id).strip()
            if not sid:
                continue
            record = self.mapping_manager.mapping_table.get(sid)
            if record is not None:
                effective[sid] = record.annotation_key
        return effective

    @staticmethod
    def _conflict_feature_sort_key(signal_id: str) -> Tuple[Tuple[Any, ...], ...]:
        sid = require_feature_id(signal_id, context='Conflict contender Feature ID')
        return feature_id_sort_key(sid)

    def _select_conflict_winner(self,
                                contenders: List[Tuple[str, Any]],
                                spectra: Dict[str, SpectrumData],
                                cid_to_rt: Dict[str, float],
                                *,
                                incumbent_signal_ids: Optional[Set[str]] = None) -> str:
        """Select one CID owner with the same RT/score policy everywhere."""
        incumbent_ids = set(incumbent_signal_ids or set())
        evaluated: List[Tuple[str, Any, float, float, bool, int, Tuple[int, str]]] = []
        auto_thr = float(self.config.AUTO_ACCEPT_SCORE_THRESHOLD)
        min_ms2_auto = max(0.0, float(getattr(self.config, 'AUTO_ACCEPT_MIN_MS2_SCORE', 0.0) or 0.0))
        for signal_id, contender in contenders:
            sid = require_feature_id(signal_id, context='Conflict contender Feature ID')
            if isinstance(contender, MappingRecord):
                predicted_rt = self._get_record_rt_for_conflict(contender, cid_to_rt)
            else:
                predicted_rt = self._get_result_rt_for_conflict(contender, cid_to_rt)
            query_rt = spectra.get(sid).rt if sid in spectra else getattr(contender, 'query_rt', None)
            rt_diff = self._conflict_rt_diff(query_rt, predicted_rt)
            final_score = float(getattr(contender, 'final_score', 0.0) or 0.0)
            ms2_score = float(getattr(contender, 'ms2_score', 0.0) or 0.0)
            high = final_score >= auto_thr and (min_ms2_auto <= 0.0 or ms2_score >= min_ms2_auto)
            evaluated.append((
                sid,
                contender,
                rt_diff,
                final_score,
                high,
                0 if sid in incumbent_ids else 1,
                self._conflict_feature_sort_key(sid),
            ))
        if not evaluated:
            raise DataProcessingError('Conflict arbitration received no contenders.')
        high_items = [item for item in evaluated if item[4]]
        if high_items:
            winner = min(high_items, key=lambda item: (item[2], -item[3], item[5], item[6]))
        else:
            winner = min(evaluated, key=lambda item: (-item[3], item[5], item[6]))
        return winner[0]

    def _plan_atomic_conflict_updates(self,
                                      proposals: Dict[str, MappingRecord],
                                      spectra: Dict[str, SpectrumData],
                                      cid_to_rt: Dict[str, float]) -> Tuple[
                                          Dict[str, MappingRecord],
                                          List[Dict[str, str]],
                                          Dict[str, Any],
                                      ]:
        """Plan final proposal commits before any duplicate CID enters the mapping table."""
        current = {
            str(signal_id): record
            for signal_id, record in self.mapping_manager.mapping_table.items()
        }
        accepted: Dict[str, MappingRecord] = {
            str(signal_id): record for signal_id, record in proposals.items()
        }
        conflict_rejected_ids: Set[str] = set()
        dependency_rejected_ids: Set[str] = set()
        dependency_rejected_pairs: Dict[Tuple[str, str], Dict[str, Any]] = {}
        planning_passes = 0
        dependency_planning_passes = 0
        planned_withdrawals: List[Dict[str, str]] = []

        # A proposal that ultimately loses must retain its old mapping.  Planning
        # CIDs independently would incorrectly treat that old CID as vacated and
        # could admit a second owner.  Rebuild the complete projected mapping
        # after every rejection until no accepted proposal loses a conflict.
        while True:
            planning_passes += 1
            projected: Dict[str, MappingRecord] = dict(current)
            projected.update(accepted)
            by_key: Dict[str, List[Tuple[str, MappingRecord]]] = defaultdict(list)
            for signal_id, record in projected.items():
                by_key[str(record.annotation_key)].append((signal_id, record))

            conflict_rejected_this_pass: Set[str] = set()
            for annotation_key in sorted(by_key):
                contenders = by_key[annotation_key]
                if len(contenders) <= 1:
                    continue
                same_key_incumbents = {
                    signal_id
                    for signal_id, record in current.items()
                    if str(record.annotation_key) == annotation_key
                }
                winner_signal_id = self._select_conflict_winner(
                    contenders,
                    spectra,
                    cid_to_rt,
                    incumbent_signal_ids=same_key_incumbents,
                )
                conflict_rejected_this_pass.update(
                    signal_id
                    for signal_id, _record in contenders
                    if signal_id != winner_signal_id and signal_id in accepted
                )
            if conflict_rejected_this_pass:
                conflict_rejected_ids.update(conflict_rejected_this_pass)
                for signal_id in conflict_rejected_this_pass:
                    accepted.pop(signal_id, None)
                continue

            # Conflict ownership is now stable.  Project the exact post-commit
            # table, including incumbent withdrawals, before accepting the
            # proposals.  This closes the transaction gap where a challenger
            # could win by using an incumbent as support and then remove that
            # same support in the atomic owner displacement.
            planned_withdrawals = []
            for annotation_key in sorted(by_key):
                contenders = by_key[annotation_key]
                if len(contenders) <= 1:
                    continue
                same_key_incumbents = {
                    signal_id
                    for signal_id, record in current.items()
                    if str(record.annotation_key) == annotation_key
                }
                winner_signal_id = self._select_conflict_winner(
                    contenders,
                    spectra,
                    cid_to_rt,
                    incumbent_signal_ids=same_key_incumbents,
                )
                if winner_signal_id not in accepted:
                    # Any remaining duplicate is legacy incumbent state.  The
                    # residual invariant repair handles it without inventing a
                    # proposal-side withdrawal.
                    continue
                for loser_signal_id, _record in contenders:
                    if loser_signal_id == winner_signal_id or loser_signal_id in accepted:
                        continue
                    planned_withdrawals.append({
                        'loser_signal_id': loser_signal_id,
                        'winner_signal_id': winner_signal_id,
                        'annotation_key': annotation_key,
                    })

            final_projected = dict(projected)
            displaced_ids = {
                str(item['loser_signal_id']) for item in planned_withdrawals
            }
            for signal_id in displaced_ids:
                final_projected.pop(signal_id, None)
            changed_identity_ids = {
                signal_id
                for signal_id, record in accepted.items()
                if (
                    signal_id in current and
                    str(current[signal_id].annotation_key) != str(record.annotation_key)
                )
            }

            # Attribute self-undermining owner changes before evaluating the
            # whole projected closure.  If winner A displaces incumbent B and
            # A's own declared support reaches B, A is the causal invalid
            # proposal.  Other proposals that also depend on B are collateral:
            # restore B, remove only A, and replan so those proposals can remain
            # eligible when their support becomes valid again.
            projected_supports = {
                signal_id: self._mapping_support_seed_ids(record)
                for signal_id, record in projected.items()
            }

            def dependency_reaches(start_signal_id: str, target_signal_id: str) -> bool:
                pending = list(projected_supports.get(start_signal_id, []))
                visited: Set[str] = set()
                while pending:
                    source_id = pending.pop()
                    if source_id == target_signal_id:
                        return True
                    if source_id in visited:
                        continue
                    visited.add(source_id)
                    pending.extend(projected_supports.get(source_id, []))
                return False

            causal_displaced_by_winner: Dict[str, Set[str]] = defaultdict(set)
            for withdrawal in planned_withdrawals:
                winner_signal_id = str(withdrawal['winner_signal_id'])
                loser_signal_id = str(withdrawal['loser_signal_id'])
                if (
                    winner_signal_id in accepted and
                    dependency_reaches(winner_signal_id, loser_signal_id)
                ):
                    causal_displaced_by_winner[winner_signal_id].add(loser_signal_id)

            if causal_displaced_by_winner:
                dependency_planning_passes += 1
                self_undermining_ids = set(causal_displaced_by_winner)
                dependency_rejected_ids.update(self_undermining_ids)
                for signal_id in sorted(
                    self_undermining_ids,
                    key=feature_id_sort_key,
                ):
                    record = accepted[signal_id]
                    dependency_rejected_pairs[(signal_id, str(record.annotation_key))] = {
                        'signal_id': signal_id,
                        'annotation_key': str(record.annotation_key),
                        'reason': 'support_cannibalized_by_conflict',
                        'invalidated_support_ids': sorted(
                            causal_displaced_by_winner[signal_id],
                            key=feature_id_sort_key,
                        ),
                    }
                accepted = {
                    str(signal_id): record
                    for signal_id, record in proposals.items()
                    if str(signal_id) not in dependency_rejected_ids
                }
                conflict_rejected_ids.clear()
                planned_withdrawals = []
                continue

            dependency_planning_passes += 1
            invalid_ids, support_by_signal, _forced_invalid = self._projected_dependency_closure(
                final_projected,
                invalidated_source_ids=changed_identity_ids,
            )
            dependency_rejected_this_pass = set(accepted).intersection(invalid_ids)
            if not dependency_rejected_this_pass:
                break

            dependency_rejected_ids.update(dependency_rejected_this_pass)
            for signal_id in sorted(
                dependency_rejected_this_pass,
                key=feature_id_sort_key,
            ):
                record = accepted[signal_id]
                support_ids = support_by_signal.get(signal_id, [])
                missing_ids = {
                    source_id for source_id in support_ids
                    if source_id not in self.original_seed_ids and source_id not in final_projected
                }
                invalidated_support_ids = sorted(
                    set(support_ids).intersection(displaced_ids | changed_identity_ids) | missing_ids,
                    key=feature_id_sort_key,
                )
                if set(support_ids).intersection(displaced_ids):
                    reason = 'support_removed_by_atomic_conflict'
                elif set(support_ids).intersection(changed_identity_ids):
                    reason = 'support_identity_changed_in_atomic_plan'
                else:
                    reason = 'unrooted_dependency_cycle_or_missing_support'
                dependency_rejected_pairs[(signal_id, str(record.annotation_key))] = {
                    'signal_id': signal_id,
                    'annotation_key': str(record.annotation_key),
                    'reason': reason,
                    'invalidated_support_ids': invalidated_support_ids,
                }
                accepted.pop(signal_id, None)

            # A dependency-invalid conflict winner may have suppressed an
            # otherwise valid contender.  Restart ownership planning from the
            # original proposal set minus only the dependency-invalid signals;
            # retaining conflict losers from the abandoned plan would advance
            # both candidates and recreate a different form of false pruning.
            accepted = {
                str(signal_id): record
                for signal_id, record in proposals.items()
                if str(signal_id) not in dependency_rejected_ids
            }
            conflict_rejected_ids.clear()
            planned_withdrawals = []

        rejected_ids = conflict_rejected_ids | dependency_rejected_ids | (set(proposals) - set(accepted))

        summary = {
            'atomic_conflict_proposal_count': len(proposals),
            'atomic_conflict_committed_proposal_count': len(accepted),
            'atomic_conflict_rejected_proposal_count': len(conflict_rejected_ids),
            'atomic_conflict_rejected_signal_ids': sorted(
                conflict_rejected_ids,
                key=feature_id_sort_key,
            ),
            'atomic_dependency_rejected_proposal_count': len(dependency_rejected_ids),
            'atomic_dependency_rejected_signal_ids': sorted(
                dependency_rejected_ids,
                key=feature_id_sort_key,
            ),
            'atomic_dependency_rejected_pairs': [
                dependency_rejected_pairs[key]
                for key in sorted(
                    dependency_rejected_pairs,
                    key=lambda item: (int(item[0]), item[0], item[1]),
                )
            ],
            'atomic_planner_rejected_proposal_count': len(rejected_ids),
            'atomic_planner_rejected_signal_ids': sorted(
                rejected_ids,
                key=feature_id_sort_key,
            ),
            'atomic_conflict_planned_owner_displacement_count': len(planned_withdrawals),
            'atomic_conflict_planning_pass_count': planning_passes,
            'atomic_dependency_planning_pass_count': dependency_planning_passes,
        }
        return accepted, planned_withdrawals, summary

    def _resolve_conflicts_by_rt(self, results: Dict[str, List[ScoringResult]], spectra: Dict[str, SpectrumData], cid_to_rt: Dict[str, float]) -> Dict[str, List[ScoringResult]]:
        pruned = {k: v[:] for k, v in results.items()}
        incumbent_ids = set(self.mapping_manager.mapping_table)
        incumbent_by_key: Dict[str, List[Tuple[str, MappingRecord]]] = defaultdict(list)
        for signal_id, record in self.mapping_manager.mapping_table.items():
            incumbent_by_key[str(record.annotation_key)].append((str(signal_id), record))
        removed_pairs: Set[Tuple[str, str]] = set()
        passes = 0
        while True:
            passes += 1
            top1_per_unknown = {uid: reslist[0] for uid, reslist in pruned.items() if reslist}
            cid_groups: Dict[str, List[Tuple[str, Any]]] = defaultdict(list)
            for uid, result in top1_per_unknown.items():
                cid_groups[str(result.annotation_key)].append((str(uid), result))
            removals: Set[Tuple[str, str]] = set()
            for annotation_key, proposal_items in cid_groups.items():
                incumbent_items = [
                    item for item in incumbent_by_key.get(annotation_key, [])
                    if item[0] not in top1_per_unknown
                ]
                contenders = list(incumbent_items) + list(proposal_items)
                if len(contenders) <= 1:
                    continue
                winner_signal_id = self._select_conflict_winner(
                    contenders,
                    spectra,
                    cid_to_rt,
                    incumbent_signal_ids=incumbent_ids,
                )
                for proposal_signal_id, _ in proposal_items:
                    if proposal_signal_id != winner_signal_id:
                        removals.add((proposal_signal_id, annotation_key))
            if not removals:
                break
            removed_pairs.update(removals)
            for loser_signal_id, annotation_key in removals:
                pruned[loser_signal_id] = [
                    result for result in pruned.get(loser_signal_id, [])
                    if str(result.annotation_key) != annotation_key
                ]
        self.last_conflict_precheck_summary = {
            'conflict_precheck_pass_count': passes,
            'conflict_precheck_pruned_proposal_count': len(removed_pairs),
            'conflict_precheck_pruned_signal_ids': sorted(
                {signal_id for signal_id, _ in removed_pairs},
                key=feature_id_sort_key,
            ),
            'conflict_precheck_incumbent_aware': True,
        }
        if removed_pairs:
            logger.info(
                "Incumbent-aware conflict precheck pruned %d proposal/CID pairs in %d passes",
                len(removed_pairs),
                passes,
            )
        return pruned

    def resolve_global_conflicts(self, spectra: Dict[str, SpectrumData], cid_to_rt: Dict[str, float]) -> Dict[str, str]:
        logger.info("Starting global conflict resolution to enforce one signal per CID...")
        atomic_withdrawn = set(
            self.mapping_manager.last_batch_summary.get('atomic_conflict_withdrawn_signal_ids', [])
        )
        self.last_conflict_withdrawn_signal_ids = set(atomic_withdrawn)
        cid_to_signals = defaultdict(list)
        for signal_id, record in list(self.mapping_manager.mapping_table.items()):
            cid = record.annotation_key
            pred_rt = self._get_record_rt_for_conflict(record, cid_to_rt)
            unk_rt = spectra.get(signal_id).rt if signal_id in spectra else None
            rt_diff = self._conflict_rt_diff(unk_rt, pred_rt)
            cid_to_signals[cid].append((signal_id, record, rt_diff, record.final_score))
        residual_removed_count = 0
        removed_without_reassignment = 0
        for cid, items in cid_to_signals.items():
            if len(items) <= 1:
                continue
            winner_signal = self._select_conflict_winner(
                [(item[0], item[1]) for item in items],
                spectra,
                cid_to_rt,
                incumbent_signal_ids=set(self.mapping_manager.mapping_table),
            )
            losers = [item[0] for item in items if item[0] != winner_signal]
            for loser_signal in losers:
                removed_record = self.mapping_manager.withdraw_mapping(
                    loser_signal,
                    event_type='withdraw_conflict',
                    reason='duplicate_annotation_key_global_conflict',
                    replacement_signal_id=winner_signal,
                    conflict_annotation_key=cid,
                )
                if removed_record is None:
                    continue
                self.last_conflict_withdrawn_signal_ids.add(loser_signal)
                residual_removed_count += 1
                # Residual duplicates are invariant-repair cases, not a second
                # qualification path.  Re-enter the loser into the authoritative
                # unknown catalog and let the next iteration apply the complete
                # gate-aware allocation instead of accepting a partially gated
                # same-round fallback.
                removed_without_reassignment += 1
        total_removed_count = len(atomic_withdrawn) + residual_removed_count
        self.last_conflict_summary = {
            **self.last_conflict_precheck_summary,
            'conflict_removed_count': total_removed_count,
            'atomic_conflict_removed_count': len(atomic_withdrawn),
            'residual_conflict_removed_count': residual_removed_count,
            'conflict_reassignment_count': 0,
            'conflict_removed_without_reassignment': removed_without_reassignment,
            'conflict_withdrawn_signal_ids': sorted(
                self.last_conflict_withdrawn_signal_ids,
                key=feature_id_sort_key,
            ),
        }
        logger.info(
            f"Global conflict resolution complete: removed {total_removed_count} duplicate CID mappings "
            f"({len(atomic_withdrawn)} atomic, {residual_removed_count} residual), "
            f"updated 0 signals, and left {removed_without_reassignment} for gated requalification"
        )
        return {}

    def _run_mapping_batch(self,
                           results: Dict[str, List[ScoringResult]],
                           iteration: int,
                           spectra: Dict[str, SpectrumData],
                           cid_to_rt: Dict[str, float],
                           *,
                           candidate_history_results: Dict[str, List[ScoringResult]],
                           commit_updates: bool) -> Dict[str, Any]:
        return self.mapping_manager.batch_update_from_results(
            results,
            iteration,
            min_accept_score=self.config.AUTO_ACCEPT_SCORE_THRESHOLD,
            min_score_margin=getattr(self.config, 'AUTO_ACCEPT_SCORE_MARGIN', 0.0),
            annotation_lookup=self._get_annotation_lookup(),
            margin_group_by=getattr(self.config, 'AUTO_ACCEPT_MARGIN_GROUP_BY', 'none'),
            dynamic_margin_mode=getattr(self.config, 'AUTO_ACCEPT_DYNAMIC_MARGIN_MODE', 'none'),
            strong_evidence_margin=getattr(self.config, 'AUTO_ACCEPT_STRONG_EVIDENCE_MARGIN', 0.02),
            default_margin=getattr(self.config, 'AUTO_ACCEPT_DEFAULT_MARGIN', 0.03),
            generated_candidate_margin=getattr(self.config, 'AUTO_ACCEPT_GENERATED_CANDIDATE_MARGIN', 0.05),
            strong_rt_abs_delta=getattr(self.config, 'AUTO_ACCEPT_STRONG_RT_ABS_DELTA', 1.0),
            strong_ms2_score=getattr(self.config, 'AUTO_ACCEPT_STRONG_MS2_SCORE', 0.50),
            min_ms2_for_auto_accept=getattr(self.config, 'AUTO_ACCEPT_MIN_MS2_SCORE', 0.0),
            min_rerank_accept_score=(
                getattr(self.config, 'RERANKER_AUTO_ACCEPT_MIN_SCORE', 0.0)
                if bool(getattr(self.config, 'RERANKER_ENABLED', False))
                else None
            ),
            evidence_policy=getattr(self.config, 'AUTO_ACCEPT_EVIDENCE_POLICY', 'any'),
            candidate_history_results=candidate_history_results,
            require_unpruned_top1=bool(getattr(self.config, 'AUTO_ACCEPT_REQUIRE_UNPRUNED_TOP1', False)),
            config=self.config,
            proposal_planner=(
                (lambda proposals: self._plan_atomic_conflict_updates(proposals, spectra, cid_to_rt))
                if self.config.RESOLVE_CONFLICTS and commit_updates else None
            ),
            commit_updates=commit_updates,
        )

    def _allocate_gate_aware_conflict_results(self,
                                              results: Dict[str, List[ScoringResult]],
                                              iteration: int,
                                              spectra: Dict[str, SpectrumData],
                                              cid_to_rt: Dict[str, float]) -> Dict[str, List[ScoringResult]]:
        """Advance only conflict losers while preserving every normal acceptance gate."""
        original_results = {str(signal_id): list(items) for signal_id, items in results.items()}
        remaining = {signal_id: list(items) for signal_id, items in original_results.items()}
        removed_pairs: Set[Tuple[str, str]] = set()
        conflict_removed_pairs: Set[Tuple[str, str]] = set()
        dependency_removed_pairs: Set[Tuple[str, str]] = set()
        dependency_pair_details: Dict[Tuple[str, str], Dict[str, Any]] = {}
        passes = 0
        while True:
            passes += 1
            proposals = self._run_mapping_batch(
                remaining,
                iteration,
                spectra,
                cid_to_rt,
                candidate_history_results=original_results,
                commit_updates=False,
            )
            _accepted, _withdrawals, planner_summary = self._plan_atomic_conflict_updates(
                proposals,
                spectra,
                cid_to_rt,
            )
            conflict_rejected_ids = {
                str(signal_id)
                for signal_id in planner_summary.get('atomic_conflict_rejected_signal_ids', [])
            }
            dependency_rejected_ids = {
                str(signal_id)
                for signal_id in planner_summary.get('atomic_dependency_rejected_signal_ids', [])
            }
            rejected_ids = {
                str(signal_id)
                for signal_id in planner_summary.get(
                    'atomic_planner_rejected_signal_ids',
                    sorted(conflict_rejected_ids | dependency_rejected_ids),
                )
            }
            detail_lookup = {
                (str(item.get('signal_id', '')), str(item.get('annotation_key', ''))): dict(item)
                for item in planner_summary.get('atomic_dependency_rejected_pairs', [])
                if isinstance(item, dict)
            }
            if not rejected_ids:
                break
            progress = False
            for signal_id in rejected_ids:
                proposal = proposals.get(signal_id)
                if proposal is None:
                    continue
                rejected_key = str(proposal.annotation_key)
                previous = remaining.get(signal_id, [])
                filtered = [
                    candidate for candidate in previous
                    if str(candidate.annotation_key) != rejected_key
                ]
                if len(filtered) < len(previous):
                    pair = (signal_id, rejected_key)
                    removed_pairs.add(pair)
                    if signal_id in dependency_rejected_ids:
                        dependency_removed_pairs.add(pair)
                        dependency_pair_details[pair] = detail_lookup.get(pair, {
                            'signal_id': signal_id,
                            'annotation_key': rejected_key,
                            'reason': 'unrooted_dependency_cycle_or_missing_support',
                            'invalidated_support_ids': [],
                        })
                    if signal_id in conflict_rejected_ids:
                        conflict_removed_pairs.add(pair)
                    remaining[signal_id] = filtered
                    progress = True
            if not progress:
                raise DataProcessingError(
                    'Gate-aware conflict allocation could not advance rejected proposals.'
                )

        self.last_conflict_precheck_summary = {
            'conflict_precheck_pass_count': passes,
            'conflict_precheck_pruned_proposal_count': len(removed_pairs),
            'conflict_precheck_pruned_signal_ids': sorted(
                {signal_id for signal_id, _annotation_key in removed_pairs},
                key=feature_id_sort_key,
            ),
            'conflict_precheck_conflict_pruned_proposal_count': len(conflict_removed_pairs),
            'conflict_precheck_conflict_pruned_signal_ids': sorted(
                {signal_id for signal_id, _annotation_key in conflict_removed_pairs},
                key=feature_id_sort_key,
            ),
            'conflict_precheck_dependency_pruned_proposal_count': len(dependency_removed_pairs),
            'conflict_precheck_dependency_pruned_signal_ids': sorted(
                {signal_id for signal_id, _annotation_key in dependency_removed_pairs},
                key=feature_id_sort_key,
            ),
            'conflict_precheck_dependency_pruned_pairs': [
                dependency_pair_details[pair]
                for pair in sorted(
                    dependency_pair_details,
                    key=lambda item: (int(item[0]), item[0], item[1]),
                )
            ],
            'conflict_precheck_incumbent_aware': True,
            'conflict_precheck_gate_aware': True,
            'conflict_precheck_dependency_aware': True,
        }
        if removed_pairs:
            logger.info(
                "Gate-aware atomic allocation advanced %d proposal/CID pairs "
                "(%d conflict, %d dependency) in %d passes",
                len(removed_pairs),
                len(conflict_removed_pairs),
                len(dependency_removed_pairs),
                passes,
            )
        return remaining

    def auto_annotate_signals(self, results: Dict[str, List[ScoringResult]], iteration: int, spectra: Dict[str, SpectrumData], cid_to_rt: Dict[str, float]) -> Dict[str, str]:
        logger.info(f"Starting automatic annotation for iteration {iteration + 1}...")
        candidate_history_results = {str(signal_id): list(items) for signal_id, items in results.items()}
        self.last_conflict_precheck_summary = {
            'conflict_precheck_pass_count': 0,
            'conflict_precheck_pruned_proposal_count': 0,
            'conflict_precheck_pruned_signal_ids': [],
            'conflict_precheck_conflict_pruned_proposal_count': 0,
            'conflict_precheck_conflict_pruned_signal_ids': [],
            'conflict_precheck_dependency_pruned_proposal_count': 0,
            'conflict_precheck_dependency_pruned_signal_ids': [],
            'conflict_precheck_dependency_pruned_pairs': [],
            'conflict_precheck_incumbent_aware': bool(self.config.RESOLVE_CONFLICTS),
            'conflict_precheck_gate_aware': bool(self.config.RESOLVE_CONFLICTS),
            'conflict_precheck_dependency_aware': bool(self.config.RESOLVE_CONFLICTS),
        }
        if self.config.RESOLVE_CONFLICTS and results:
            results = self._allocate_gate_aware_conflict_results(
                results,
                iteration,
                spectra,
                cid_to_rt,
            )
        updates = self._run_mapping_batch(
            results,
            iteration,
            spectra,
            cid_to_rt,
            candidate_history_results=candidate_history_results,
            commit_updates=True,
        )
        if updates:
            logger.info(
                f"✅ Primary mapping update for iteration {iteration + 1}: {len(updates)} mappings changed"
            )
            update_stats = self.mapping_manager.stats
            logger.info(f"  - New mappings: {update_stats.get('new_annotations', 0)}")
            logger.info(f"  - Overridden annotations: {update_stats.get('annotations_overridden', 0)}")
            logger.info(f"  - Score improvements: {update_stats.get('score_improvements', 0)}")
        return updates

    def update_seed_data(self, seeds: pd.DataFrame, new_annotations: Dict[str, str]) -> pd.DataFrame:
        if not new_annotations:
            seeds = self.enrich_seed_identities(seeds)
            self.set_runtime_seeds_snapshot(seeds)
            return seeds
        seeds = seeds.copy()
        for col in [DataLoader.PMD_COMPOUND_ID_COLUMN, 'annotation_primary_id', 'inchikey', 'inchikey14', 'PubChem CID', 'PMS_ID', 'compound_name']:
            if col not in seeds.columns:
                seeds[col] = pd.Series(np.nan, index=seeds.index, dtype='object')
        if 'seed_confidence' not in seeds.columns:
            seeds['seed_confidence'] = 1.0
        for signal_id, candidate_id in new_annotations.items():
            candidate_str = DataLoader._clean_meta_text(candidate_id)
            resolved = self._resolve_candidate_identity(candidate_str)
            self._register_runtime_annotation_meta(candidate_str, resolved)
            mapping_record = self.mapping_manager.mapping_table.get(str(signal_id))
            seed_conf = float(mapping_record.final_score) if mapping_record is not None else 1.0
            row_data = {
                'compound_id': str(signal_id),
                'feature_id': str(signal_id),
                'annotation_primary_id': resolved.get('internal_id', '') or candidate_str,
                DataLoader.PMD_COMPOUND_ID_COLUMN: resolved.get('pmd_compound_id', '') or DataLoader._normalize_pmd_compound_id_text(candidate_str) or np.nan,
                'inchikey': resolved.get('inchikey', '') or np.nan,
                'inchikey14': resolved.get('inchikey14', '') or np.nan,
                'PubChem CID': resolved.get('pubchem_cid', '') or np.nan,
                'PMS_ID': resolved.get('pms_id', '') or np.nan,
                'compound_name': resolved.get('compound_name', '') or np.nan,
                'seed_confidence': seed_conf,
            }
            mask = seeds['compound_id'].astype(str) == str(signal_id)
            if mask.any():
                for col, value in row_data.items():
                    if col == 'compound_id':
                        continue
                    if value is not None and not (isinstance(value, float) and pd.isna(value)):
                        seeds.loc[mask, col] = value
            else:
                seeds = pd.concat([seeds, pd.DataFrame([row_data])], ignore_index=True)
            if mapping_record is not None:
                self.seed_iteration_map[str(signal_id)] = int(mapping_record.iteration) + 1
                self.seed_depth_map[str(signal_id)] = int(mapping_record.propagation_depth or 1)
                root_ids = set()
                if str(mapping_record.root_seed_ids).strip():
                    root_ids = {x for x in str(mapping_record.root_seed_ids).split(';') if x}
                if not root_ids:
                    root_ids = {str(signal_id)}
                self.seed_root_ids_map[str(signal_id)] = root_ids
            else:
                self.seed_iteration_map[str(signal_id)] = self.seed_iteration_map.get(str(signal_id), 0)
                self.seed_depth_map[str(signal_id)] = self.seed_depth_map.get(str(signal_id), 0)
                self.seed_root_ids_map[str(signal_id)] = self.seed_root_ids_map.get(str(signal_id), {str(signal_id)})
        seeds = self.enrich_seed_identities(seeds)
        self.set_runtime_seeds_snapshot(seeds)
        use_pmd_ids = bool(DataLoader.resolve_pmd_db_dir(
            getattr(self.config, 'PMD_DB_DIR', ''),
            getattr(self.config, 'PMD_COMPOUND_ID_MAP_PATH', ''),
            getattr(self.config, 'PATHWAY_PATH', ''),
        ))
        diff_col = DataLoader.PMD_COMPOUND_ID_COLUMN if use_pmd_ids else 'inchikey14'
        diffusable_n = int(seeds[diff_col].notna().sum()) if diff_col in seeds.columns else 0
        logger.info(
            "seed data updated: total=%d (+%d), diffusable %s seeds=%d",
            len(seeds), len(new_annotations), diff_col, diffusable_n,
        )
        return seeds

    def update_unknown_data(self, unknowns: pd.DataFrame, new_annotations: Dict[str, str]) -> pd.DataFrame:
        if not new_annotations:
            return unknowns
        updated_unknowns = unknowns[~unknowns['compound_id'].isin(new_annotations.keys())].copy()
        logger.info(
            f"📉 Unknown signals updated: {len(unknowns)} -> {len(updated_unknowns)} "
            f"(-{len(new_annotations)})"
        )
        return updated_unknowns

    def record_iteration(self, result: IterationResult) -> None:
        if not result.provenance_summary:
            result.provenance_summary = dict(self.mapping_manager.last_batch_summary)
        self.iteration_history.append(result)

    def _original_seed_rows_for_enhanced_table(self,
                                               annotation_lookup: Optional[Dict[str, Dict[str, str]]] = None) -> pd.DataFrame:
        runtime_seeds = self.runtime_seeds_snapshot
        if runtime_seeds is None or runtime_seeds.empty:
            return pd.DataFrame()
        rows: List[Dict[str, Any]] = []
        for _, row in runtime_seeds.iterrows():
            signal_id = str(row.get('compound_id', '')).strip()
            if not signal_id or int(self.seed_iteration_map.get(signal_id, 0) or 0) != 0:
                continue
            pmd_id = DataLoader._normalize_pmd_compound_id_text(
                row.get(DataLoader.PMD_COMPOUND_ID_COLUMN, '') or row.get('annotation_primary_id', '')
            )
            lookup_key = (
                pmd_id
                or DataLoader._clean_meta_text(row.get('annotation_primary_id', ''))
                or DataLoader._normalize_inchikey14_text(row.get('inchikey14', '') or row.get('inchikey', ''))
                or DataLoader._normalize_pubchem_cid_text(row.get('PubChem CID', ''))
                or signal_id
            )
            meta = DataLoader.resolve_annotation_meta(annotation_lookup, lookup_key)
            label = DataLoader._best_annotation_label(meta)
            try:
                seed_score = float(row.get('seed_confidence', 1.0))
            except Exception:
                seed_score = 1.0
            rows.append({
                'signal_id': signal_id,
                'annotation_primary_id': DataLoader._clean_meta_text(row.get('annotation_primary_id', '')) or meta.get('internal_id', pmd_id),
                'annotation_pmd_compound_id': pmd_id or meta.get('pmd_compound_id', ''),
                'annotation_inchikey': DataLoader._normalize_inchikey_text(row.get('inchikey', '')) or meta.get('inchikey', ''),
                'annotation_inchikey14': DataLoader._normalize_inchikey14_text(row.get('inchikey14', '') or row.get('inchikey', '')) or meta.get('inchikey14', ''),
                'annotation_pubchem_cid': DataLoader._normalize_pubchem_cid_text(row.get('PubChem CID', '')) or meta.get('pubchem_cid', ''),
                'annotation_pms_id': DataLoader._clean_meta_text(row.get('PMS_ID', '')) or meta.get('pms_id', ''),
                'annotation_name': DataLoader._clean_meta_text(row.get('compound_name', '')) or meta.get('compound_name', label),
                'annotation_display_name': label,
                'annotation_canonical_smiles': DataLoader._clean_meta_text(row.get('canonical_smiles', '')) or meta.get('canonical_smiles', '') or meta.get('smiles', ''),
                'signal_precursor_mz': row.get('precursor_mz', None),
                'signal_rt': row.get('rt', None),
                'final_score': seed_score,
                'base_final_score': seed_score,
                'confidence_level': 'high',
                'iteration': 0,
                'pathway_distance': 'seed',
                'support_mode': 'original_seed',
                'support_hop': 0,
                'source_seed_id': signal_id,
                'source_seed_iteration': 0,
                'source_seed_depth': 0,
                'root_seed_count': 1,
                'root_seed_ids': signal_id,
                'propagation_depth': 0,
                'candidate_source_type': 'original_seed',
                'nam_gate_passed': True,
                'auto_accept_path': 'original_seed',
                'auto_accept_reason': 'input_seed',
                'winning_support_records_json': '[]',
                'candidate_support_trace_json': '[]',
                'support_modes_all_json': '[]',
                'support_seed_ids_all_json': '[]',
                'support_bridges_all_json': '[]',
                'adduct_prior_used_in_ms1': False,
                'annotation_source': 'original',
                'is_original_seed': True,
            })
        return pd.DataFrame(rows)

    def export_enhanced_mapping_table_with_seeds(self,
                                                 annotation_lookup: Optional[Dict[str, Dict[str, str]]] = None) -> pd.DataFrame:
        iterative_df = self.mapping_manager.export_to_dataframe(annotation_lookup=annotation_lookup)
        if not iterative_df.empty:
            iterative_df = iterative_df.copy()
            iterative_df['annotation_source'] = 'iterative'
            iterative_df['is_original_seed'] = False
        seed_df = self._original_seed_rows_for_enhanced_table(annotation_lookup=annotation_lookup)
        if seed_df.empty:
            return iterative_df
        if iterative_df.empty:
            return _require_backend_feature_id_frame(
                seed_df,
                context='Enhanced mapping-table output',
                required_columns=('signal_id',),
                optional_columns=('source_seed_id', 'bridge_id'),
            )
        all_columns = list(dict.fromkeys(list(iterative_df.columns) + list(seed_df.columns)))
        for col in all_columns:
            if col not in iterative_df.columns:
                iterative_df[col] = np.nan
            if col not in seed_df.columns:
                seed_df[col] = np.nan
        combined = pd.concat([seed_df[all_columns], iterative_df[all_columns]], ignore_index=True, sort=False)
        return _require_backend_feature_id_frame(
            combined,
            context='Enhanced mapping-table output',
            required_columns=('signal_id',),
            optional_columns=('source_seed_id', 'bridge_id'),
        )

    def save_iteration_summary(self, output_dir: str = None) -> None:
        if output_dir is None:
            output_dir = self.config.OUTPUT_DIR
        Path(output_dir).mkdir(exist_ok=True)
        history_data = []
        for result in self.iteration_history:
            row = {
                'iteration': result.iteration,
                'total_seeds_before': result.total_seeds_before,
                'total_unknowns_before': result.total_unknowns_before,
                'new_annotations': result.new_annotations,
                'total_candidates_scored': result.total_candidates_scored,
                'execution_time': result.execution_time,
                'avg_best_score': np.mean(result.best_scores) if result.best_scores else 0.0,
                'max_best_score': np.max(result.best_scores) if result.best_scores else 0.0
            }
            if result.provenance_summary:
                row.update(result.provenance_summary)
            history_data.append(row)
        history_df = pd.DataFrame(history_data)
        if history_df.empty:
            history_df = pd.DataFrame(columns=[
                'iteration',
                'total_seeds_before',
                'total_unknowns_before',
                'new_annotations',
                'total_candidates_scored',
                'execution_time',
                'avg_best_score',
                'max_best_score',
            ])
        history_path = Path(output_dir) / "iteration_history.csv"
        history_df.to_csv(history_path, index=False, float_format="%.6f")
        annotation_lookup = self._get_annotation_lookup()
        annotations_data = []
        for signal_id, record in self.mapping_manager.mapping_table.items():
            cid = record.annotation_key
            ann_meta = DataLoader.resolve_annotation_meta(annotation_lookup, cid)
            ann_label = DataLoader._best_annotation_label(ann_meta)
            annotations_data.append({
                'signal_id': signal_id,
                'annotation_primary_id': ann_meta.get('internal_id', str(cid)),
                'annotation_pmd_compound_id': (
                    ann_meta.get('pmd_compound_id', '') or
                    DataLoader._normalize_pmd_compound_id_text(ann_meta.get('internal_id', '') or cid)
                ),
                'annotation_inchikey': ann_meta.get('inchikey', ''),
                'annotation_inchikey14': ann_meta.get('inchikey14', ''),
                'annotation_pubchem_cid': ann_meta.get('pubchem_cid', ''),
                'annotation_pms_id': ann_meta.get('pms_id', ''),
                'annotation_name': ann_meta.get('compound_name', ann_label),
                'annotation_display_name': ann_label,
                'annotation_canonical_smiles': ann_meta.get('canonical_smiles', '') or ann_meta.get('smiles', ''),
                'signal_precursor_mz': record.query_precursor_mz,
                'signal_rt': record.query_rt,
                'annotation_precursor_mz': record.predicted_precursor_mz,
                'candidate_rt_raw': record.candidate_rt_raw,
                'annotation_rt_used': record.annotation_rt,
                'candidate_rt_calibrated': record.candidate_rt_calibrated,
                'delta_rt_raw': record.delta_rt_raw,
                'delta_rt': record.delta_rt,
                'abs_delta_rt': record.abs_delta_rt,
                'rt_gate_status': record.rt_gate_status,
                'rt_gate_factor': record.rt_gate_factor,
                'rt_confidence_cap': record.rt_confidence_cap,
                'ms1_ppm_diff': record.ms1_ppm_diff,
                'ms1_mass_accuracy_score': record.ms1_mass_accuracy_score,
                'adduct_prior': record.adduct_prior,
                'adduct_prior_used_in_ms1': record.adduct_prior_used_in_ms1,
                'final_score': record.final_score,
                'annotation_iteration': record.iteration + 1
            })
        annotations_df = pd.DataFrame(annotations_data)
        annotations_df = _require_backend_feature_id_frame(
            annotations_df,
            context='All-annotations output',
            required_columns=('signal_id',),
        )
        annotations_path = Path(output_dir) / "all_annotations.csv"
        annotations_df.to_csv(annotations_path, index=False, float_format="%.6f")
        iterative_mapping_df = self.mapping_manager.export_to_dataframe(annotation_lookup=self._get_annotation_lookup())
        iterative_mapping_df.to_csv(Path(output_dir) / "iterative_added_annotations.csv", index=False, float_format="%.6f")
        enhanced_mapping_df = self.export_enhanced_mapping_table_with_seeds(annotation_lookup=self._get_annotation_lookup())
        if not enhanced_mapping_df.empty:
            if 'unknown_id' not in enhanced_mapping_df.columns and 'signal_id' in enhanced_mapping_df.columns:
                enhanced_mapping_df.insert(0, 'unknown_id', enhanced_mapping_df['signal_id'].fillna('').astype(str))
            if 'annotation_key' not in enhanced_mapping_df.columns:
                if 'annotation_pmd_compound_id' in enhanced_mapping_df.columns:
                    annotation_key = enhanced_mapping_df['annotation_pmd_compound_id'].fillna('').astype(str)
                elif 'annotation_primary_id' in enhanced_mapping_df.columns:
                    annotation_key = enhanced_mapping_df['annotation_primary_id'].fillna('').astype(str)
                else:
                    annotation_key = ''
                insert_at = enhanced_mapping_df.columns.get_loc('unknown_id') + 1 if 'unknown_id' in enhanced_mapping_df.columns else 0
                enhanced_mapping_df.insert(insert_at, 'annotation_key', annotation_key)
            enhanced_mapping_df = _require_backend_feature_id_frame(
                enhanced_mapping_df,
                context='Enhanced mapping-table output',
                required_columns=('signal_id', 'unknown_id'),
                optional_columns=('source_seed_id', 'bridge_id'),
            )
        enhanced_mapping_df.to_csv(Path(output_dir) / "enhanced_mapping_table.csv", index=False, float_format="%.6f")
        logger.info(f"Complete mapping table saved to: {Path(output_dir) / 'enhanced_mapping_table.csv'}")
        self.mapping_manager.save_history(Path(output_dir) / "enhanced_mapping_history.csv")
        self.mapping_manager.save_statistics(Path(output_dir) / "enhanced_mapping_statistics.json")
        if self.config.WRITE_SUPPORT_RECORDS:
            self.mapping_manager.save_support_records(Path(output_dir) / "support_records.csv")
        if self.config.WRITE_PROPAGATION_EDGES:
            self.mapping_manager.save_propagation_edges(Path(output_dir) / "propagation_edges.csv")
        self.mapping_manager.save_provenance_statistics(Path(output_dir) / "provenance_statistics.json")
        summary = {
            'pipeline_info': {
                'total_iterations': len(self.iteration_history),
                'total_annotations': len(self.all_annotations),
                'execution_time': datetime.now().isoformat()
            },
            'iteration_summary': history_data,
            'final_annotations': len(self.all_annotations),
            'mapping_stats': self.mapping_manager.stats,
            'provenance_statistics': self.mapping_manager.get_provenance_statistics()
        }
        summary_path = Path(output_dir) / "iteration_summary.json"
        with open(summary_path, 'w', encoding='utf-8') as f:
            json.dump(summary, f, indent=2, ensure_ascii=False)
        logger.info(f"📊 Complete results saved to {output_dir}/")


# ==================== 主流水线 ====================
class IterativeMetabolitePipeline:
    def __init__(self, config: Config = None):
        self.config = config or Config()
        self.identifier = MetaboliteIdentifier(self.config)
        self.annotation_manager = IterativeAnnotationManager(self.config)
        self._annotation_lookup_cache: Optional[Dict[str, Dict[str, str]]] = None

    @staticmethod
    def _evaluate_authoritative_state_transition(*,
                                                 iteration: int,
                                                 before_fingerprint: str,
                                                 after_fingerprint: str,
                                                 seen_fingerprints: Dict[str, int],
                                                 before_cycle_fingerprint: Optional[str] = None,
                                                 after_cycle_fingerprint: Optional[str] = None) -> Dict[str, Any]:
        cycle_before = str(before_cycle_fingerprint or before_fingerprint)
        cycle_after = str(after_cycle_fingerprint or after_fingerprint)
        seen_fingerprints.setdefault(cycle_before, int(iteration) - 1)
        if after_fingerprint == before_fingerprint:
            return {
                'status': 'converged_no_authoritative_change',
                'authoritative_state_changed': False,
                'cycle_first_seen_iteration': None,
                'cycle_state_sha256': cycle_after,
            }
        if cycle_after in seen_fingerprints:
            return {
                'status': 'authoritative_state_cycle_detected',
                'authoritative_state_changed': True,
                'cycle_first_seen_iteration': int(seen_fingerprints[cycle_after]),
                'cycle_state_sha256': cycle_after,
            }
        seen_fingerprints[cycle_after] = int(iteration)
        return {
            'status': 'authoritative_state_changed',
            'authoritative_state_changed': True,
            'cycle_first_seen_iteration': None,
            'cycle_state_sha256': cycle_after,
        }

    def _get_annotation_lookup(self) -> Dict[str, Dict[str, str]]:
        if self._annotation_lookup_cache is None:
            self._annotation_lookup_cache = DataLoader.build_annotation_lookup(
                self.config.SEED_PATH,
                self.config.PUBCHEM_MAP_PATH,
                self.config.MSP_PATH,
                getattr(self.config, 'PMD_DB_DIR', ''),
                getattr(self.config, 'PMD_COMPOUND_ID_MAP_PATH', ''),
            )
        return self._annotation_lookup_cache

    @staticmethod
    def _expand_unknowns_from_mgf(spectra: Dict[str, SpectrumData],
                                  seeds: pd.DataFrame,
                                  unknowns: pd.DataFrame) -> pd.DataFrame:
        """把 MGF 中未出现在 seed 表的所有 signal 自动补成 unknown。"""
        seed_ids = set(seeds['compound_id'].astype(str)) if 'compound_id' in seeds.columns else set()
        unknown_ids = set(unknowns['compound_id'].astype(str)) if 'compound_id' in unknowns.columns else set()
        mgf_ids = set(str(k) for k in spectra.keys())

        extra_unknown_ids = sorted(mgf_ids - seed_ids - unknown_ids)
        extra_df = pd.DataFrame({'compound_id': extra_unknown_ids}) if extra_unknown_ids else pd.DataFrame(columns=['compound_id'])

        merged = pd.concat([unknowns.copy(), extra_df], ignore_index=True, sort=False)
        if 'compound_id' not in merged.columns:
            merged['compound_id'] = []
        merged['compound_id'] = merged['compound_id'].astype(str).str.strip()
        merged = merged[(merged['compound_id'] != '') & merged['compound_id'].notna()].copy()
        merged = merged.drop_duplicates(subset=['compound_id'], keep='first').reset_index(drop=True)
        return merged

    @staticmethod
    def _read_eval_unknown_ids(eval_unknown_ids_path: str) -> Tuple[List[str], str]:
        path = Path(str(eval_unknown_ids_path or '').strip())
        if not path.is_file():
            raise FileNotFoundError(f"EVAL_UNKNOWN_IDS_PATH not found: {path}")
        df = pd.read_csv(path, sep=None, engine='python', dtype=str)
        if df.empty:
            return [], ''
        preferred = ['compound_id', 'unknown_id', 'feature_id', 'seed_id', 'signal_id']
        id_col = next((col for col in preferred if col in df.columns), df.columns[0])
        ids = []
        for index, value in enumerate(df[id_col].dropna().astype(str)):
            raw = str(value).strip()
            if not raw:
                continue
            try:
                ids.append(migrate_feature_id(raw, context=f'EVAL_UNKNOWN_IDS_PATH {id_col}[{index}]'))
            except FeatureIdError:
                ids.append(raw)
        return sorted(set(ids)), str(id_col)

    def _write_eval_id_table(self, filename: str, ids: Iterable[str]) -> str:
        output_dir = Path(self.config.OUTPUT_DIR)
        output_dir.mkdir(parents=True, exist_ok=True)
        path = output_dir / filename
        pd.DataFrame({'compound_id': sorted(set(str(x) for x in ids))}).to_csv(path, sep='\t', index=False)
        return str(path)

    def _write_candidate_space_fast_diagnostics(self, diagnostics: Dict[str, Any]) -> None:
        output_dir = Path(self.config.OUTPUT_DIR)
        output_dir.mkdir(parents=True, exist_ok=True)
        path = output_dir / "candidate_space_fast_diagnostics.json"
        payload = dict(diagnostics)
        payload['written_at'] = datetime.now().isoformat()
        with open(path, 'w', encoding='utf-8') as f:
            json.dump(payload, f, indent=2, ensure_ascii=False)

    def _apply_eval_unknown_ids_filter(self,
                                       seeds: pd.DataFrame,
                                       unknowns: pd.DataFrame,
                                       spectra: Dict[str, SpectrumData]) -> Tuple[pd.DataFrame, Dict[str, Any]]:
        eval_path = str(getattr(self.config, 'EVAL_UNKNOWN_IDS_PATH', '') or '').strip()
        diagnostics: Dict[str, Any] = {
            'eval_mode': str(getattr(self.config, 'EVAL_MODE', '') or ''),
            'output_mode': str(getattr(self.config, 'OUTPUT_MODE', '') or ''),
            'eval_id_column_used': '',
            'eval_unknown_requested_count': 0,
            'eval_unknown_resolved_count': 0,
            'eval_unknown_missing_ids': [],
            'metadata_fallback_used': False,
        }
        if not eval_path:
            return unknowns, diagnostics

        eval_ids, input_col = self._read_eval_unknown_ids(eval_path)
        diagnostics['eval_id_column_used'] = f'{input_col}->compound_id'
        diagnostics['eval_unknown_requested_count'] = len(eval_ids)
        seed_ids = set(seeds['compound_id'].astype(str)) if 'compound_id' in seeds.columns else set()
        leaked = sorted(set(eval_ids) & seed_ids)
        if leaked:
            diagnostics['eval_unknown_missing_ids'] = leaked
            self._write_eval_id_table('eval_unknown_missing_ids.tsv', leaked)
            self._write_candidate_space_fast_diagnostics(diagnostics)
            raise RuntimeError(f"EVAL_UNKNOWN_IDS_PATH contains train seed IDs: {leaked[:10]}")

        metadata_unknowns = self._expand_unknowns_from_mgf(spectra, seeds, unknowns)
        metadata_unknowns['compound_id'] = metadata_unknowns['compound_id'].astype(str).str.strip()
        available_ids = set(metadata_unknowns['compound_id'].astype(str))
        missing = sorted(set(eval_ids) - available_ids)
        diagnostics['eval_unknown_missing_ids'] = missing
        if missing:
            self._write_eval_id_table('eval_unknown_missing_ids.tsv', missing)
            self._write_candidate_space_fast_diagnostics(diagnostics)
            raise RuntimeError(f"EVAL_UNKNOWN_IDS_PATH IDs missing from metadata-backed unknown table: {missing[:10]}")

        filtered = metadata_unknowns[metadata_unknowns['compound_id'].astype(str).isin(set(eval_ids))].copy()
        filtered = filtered.drop_duplicates(subset=['compound_id'], keep='first').reset_index(drop=True)
        diagnostics['eval_unknown_resolved_count'] = int(filtered['compound_id'].nunique())
        logger.info("Candidate-space eval mode: restricted unknowns to %d metadata-backed eval IDs", len(filtered))
        return filtered, diagnostics

    @staticmethod
    def _log_id_overlap_diagnostics(seeds: pd.DataFrame,
                                    unknowns: pd.DataFrame,
                                    spectra: Dict[str, SpectrumData],
                                    pathway_graph: nx.DiGraph,
                                    cid_to_peaks: Dict[str, np.ndarray]) -> None:
        try:
            seed_ids = set(seeds['compound_id'].astype(str)) if 'compound_id' in seeds.columns else set()
            unk_ids = set(unknowns['compound_id'].astype(str)) if 'compound_id' in unknowns.columns else set()
            mgf_ids = set(str(k) for k in spectra.keys())
            seeds_in_mgf = sum(1 for x in seed_ids if x in mgf_ids)
            unknowns_in_mgf = sum(1 for x in unk_ids if x in mgf_ids)

            if DataLoader.PMD_COMPOUND_ID_COLUMN in seeds.columns and seeds[DataLoader.PMD_COMPOUND_ID_COLUMN].notna().any():
                seed_ik = seeds[DataLoader.PMD_COMPOUND_ID_COLUMN].dropna().astype(str).str.strip().str.upper()
                seed_key_label = 'PMD compound_id'
            elif 'inchikey14' in seeds.columns:
                seed_ik = seeds['inchikey14'].dropna().astype(str).str.strip().str.upper()
                seed_key_label = 'inchikey14'
            else:
                seed_ik = pd.Series([], dtype=str)
                seed_key_label = 'chemical_id'
            seed_ik = seed_ik[seed_ik != '']
            seed_ik_set = set(seed_ik)
            pathway_nodes = set(str(n).strip().upper() for n in pathway_graph.nodes())
            pred_ids = set(str(k).strip().upper() for k in cid_to_peaks.keys())
            seed_ik_in_pathway = len(seed_ik_set & pathway_nodes)
            seed_ik_in_predlib = len(seed_ik_set & pred_ids)

            logger.info("ID diagnostics: seed-table rows=%d, seeds=%d, unknowns=%d, MGF spectra=%d",
                        len(seeds) + len(unknowns), len(seed_ids), len(unk_ids), len(mgf_ids))
            logger.info("ID diagnostics: seeds in MGF=%d/%d, unknowns in MGF=%d/%d",
                        seeds_in_mgf, len(seed_ids), unknowns_in_mgf, len(unk_ids))
            logger.info("ID diagnostics: seed %s in pathway graph=%d/%d, in prediction library=%d/%d",
                        seed_key_label, seed_ik_in_pathway, len(seed_ik_set), seed_ik_in_predlib, len(seed_ik_set))
        except Exception as e:
            logger.warning(f"ID-overlap diagnostics failed (non-fatal): {e}")

    def run(self) -> None:
        try:
            logger.info("🚀 Starting iterative metabolite qualification pipeline")
            MetaboliteIdentifier.reset_ms2_result_cache()
            start_time = datetime.now()
            resolved_pmd_dir = DataLoader.resolve_pmd_db_dir(
                getattr(self.config, 'PMD_DB_DIR', ''),
                getattr(self.config, 'PMD_COMPOUND_ID_MAP_PATH', ''),
                self.config.PATHWAY_PATH,
                self.config.MSP_PATH,
            )
            if resolved_pmd_dir:
                self.config.PMD_DB_DIR = resolved_pmd_dir
                reaction_edge_path = Path(resolved_pmd_dir) / 'reaction_edge.tsv'
                pathway_path_text = str(getattr(self.config, 'PATHWAY_PATH', '') or '').strip()
                use_release_reaction_edge = bool(getattr(self.config, 'PMD_AUTO_USE_RELEASE_REACTION_EDGE', False))
                if pathway_path_text:
                    try:
                        use_release_reaction_edge = use_release_reaction_edge or Path(pathway_path_text).resolve() == Path(resolved_pmd_dir).resolve()
                    except Exception:
                        pass
                else:
                    use_release_reaction_edge = True
                if use_release_reaction_edge and reaction_edge_path.is_file():
                    self.config.PATHWAY_PATH = str(reaction_edge_path)
                if str(getattr(self.config, 'AUTO_ACCEPT_MARGIN_GROUP_BY', '') or '').strip().lower() == 'inchikey14':
                    self.config.AUTO_ACCEPT_MARGIN_GROUP_BY = 'compound_id'
                if str(getattr(self.config, 'RERANKER_GROUP_BY', '') or '').strip().lower() == 'inchikey14':
                    self.config.RERANKER_GROUP_BY = 'compound_id'
                logger.info("PMD compound_id mode enabled: release=%s", resolved_pmd_dir)
            FileValidator.validate_all_files(self.config)
            logger.info("📥 Loading static data...")
            spectra = DataLoader.load_mgf(self.config.MGF_PATH)
            network_df = DataLoader.load_network_data(self.config.NETWORK_PATH, self.config)
            pathway_graph, cid_to_smiles = DataLoader.load_pathway_data(self.config.PATHWAY_PATH)
            seeds, unknowns = DataLoader.load_seed_data(
                self.config.SEED_PATH,
                self.config.PUBCHEM_MAP_PATH,
                self.config.PMD_DB_DIR,
                self.config.PMD_COMPOUND_ID_MAP_PATH,
            )
            seeds = self.annotation_manager.enrich_seed_identities(seeds)
            annotation_lookup = self._get_annotation_lookup()
            if self.identifier.flash_reference_searcher.supports_lazy_library_loading():
                cid_to_rt, cid_to_peaks, cid_to_library_entries = {}, {}, {}
                logger.info(
                    "Flash-backed lazy HDF5 loading enabled; skipping the startup scan of all HDF5 spectra"
                )
            else:
                cid_to_rt, cid_to_peaks, cid_to_library_entries = DataLoader.load_msp_predictions(
                    self.config.MSP_PATH,
                    ce_target=self.config.PRED_LIB_CE_TARGET,
                    pmd_db_dir=self.config.PMD_DB_DIR,
                    pmd_map_path=self.config.PMD_COMPOUND_ID_MAP_PATH,
                )

            fast_diagnostics: Dict[str, Any] = {
                'eval_mode': str(getattr(self.config, 'EVAL_MODE', '') or ''),
                'output_mode': str(getattr(self.config, 'OUTPUT_MODE', '') or ''),
                'resolve_conflicts_requested': bool(getattr(self.config, 'RESOLVE_CONFLICTS', True)),
                'resolve_conflicts_executed': False,
                'actual_iterations': 0,
                'phase4c_independent_flash_local_mode': bool(getattr(self.config, 'PHASE4C_INDEPENDENT_FLASH_LOCAL_MODE', False)),
                'phase4c_candidate_output_only': bool(getattr(self.config, 'PHASE4C_CANDIDATE_OUTPUT_ONLY', False)),
                'allow_preannotation_as_anchor': bool(getattr(self.config, 'ALLOW_PREANNOTATION_AS_ANCHOR', False)),
            }
            if self.config.USE_ALL_MGF_SIGNALS_AS_UNKNOWN_UNIVERSE:
                before_unknown_n = len(unknowns)
                unknowns = self._expand_unknowns_from_mgf(spectra, seeds, unknowns)
                added_from_mgf = len(unknowns) - before_unknown_n
                logger.info(
                    f"Expanded the unknown set from all MGF spectra: unknowns in seed table={before_unknown_n}, "
                    f"additional unannotated MGF signals={added_from_mgf}, total unknowns={len(unknowns)}"
                )

            if str(getattr(self.config, 'EVAL_UNKNOWN_IDS_PATH', '') or '').strip():
                unknowns, eval_diagnostics = self._apply_eval_unknown_ids_filter(seeds, unknowns, spectra)
                fast_diagnostics.update(eval_diagnostics)

            unknown_ids_with_spectra = [uid for uid in unknowns['compound_id'].astype(str) if uid in spectra]
            unknowns = unknowns[unknowns['compound_id'].astype(str).isin(unknown_ids_with_spectra)].copy()
            logger.info(
                f"Unknown signals after preprocessing: {len(unknowns)} "
                "(signals without spectral data removed)"
            )

            self._log_id_overlap_diagnostics(seeds, unknowns, spectra, pathway_graph, cid_to_peaks)

            if len(unknowns) == 0:
                logger.warning("⚠️ No unknown signals require qualification")
                self._write_candidate_space_fast_diagnostics(fast_diagnostics)
                return
            seeds, unknowns = self.annotation_manager.initialize_authoritative_runtime_state(seeds, unknowns)
            logger.info(f"📊 Initial state: {len(seeds)} seeds, {len(unknowns)} unknown signals")

            iteration = 0
            all_results = {}
            last_round_new_seed_ids: Set[str] = set()
            initial_cycle_fingerprint = self.annotation_manager.authoritative_cycle_state_fingerprint(
                last_round_new_seed_ids
            )
            seen_cycle_fingerprints: Dict[str, int] = {initial_cycle_fingerprint: -1}
            while True:
                logger.info(f"\n{'='*60}")
                logger.info(f"🔄 Starting iteration {iteration + 1}")
                logger.info(f"{'='*60}")
                iter_start_time = datetime.now()
                total_seeds_before_iteration = len(seeds)
                total_unknowns_before_iteration = len(unknowns)
                state_before_fingerprint = self.annotation_manager.authoritative_state_fingerprint()
                cycle_before_fingerprint = self.annotation_manager.authoritative_cycle_state_fingerprint(
                    last_round_new_seed_ids
                )
                seed_iteration_map, seed_depth_map, seed_root_ids_map = self.annotation_manager.get_seed_provenance_maps()
                current_unknown_signal_ids = set(unknowns['compound_id'].astype(str))
                results = self.identifier.identify_unknowns(
                    unknowns, seeds, spectra, network_df,
                    pathway_graph, cid_to_smiles, cid_to_rt, cid_to_peaks, cid_to_library_entries, iteration,
                    last_round_new_seed_ids=last_round_new_seed_ids,
                    seed_iteration_map=seed_iteration_map,
                    seed_depth_map=seed_depth_map,
                    seed_root_ids_map=seed_root_ids_map,
                    annotation_lookup=annotation_lookup,
                )
                if not results:
                    fast_diagnostics['termination_reason'] = 'no_candidates_generated'
                    logger.info("🛑 No candidates were generated in this iteration; stopping")
                    break

                phase4c_candidate_output_only = bool(getattr(self.config, 'PHASE4C_CANDIDATE_OUTPUT_ONLY', False))
                if phase4c_candidate_output_only:
                    primary_updates = {}
                    conflict_updates = {}
                    self.annotation_manager.last_conflict_withdrawn_signal_ids = set()
                    self.annotation_manager.last_conflict_summary = {
                        'conflict_removed_count': 0,
                        'conflict_reassignment_count': 0,
                        'conflict_removed_without_reassignment': 0,
                        'conflict_withdrawn_signal_ids': [],
                        'phase4c_candidate_output_only': True,
                    }
                    self.annotation_manager.mapping_manager.last_batch_summary = {
                        'processed_signals': len(results),
                        'processed_candidate_count': int(sum(len(v) for v in results.values())),
                        'updated_signals': 0,
                        'phase4c_candidate_output_only': True,
                        'auto_accept_disabled_for_phase4c': True,
                    }
                    fast_diagnostics['phase4c_candidate_output_only'] = True
                    fast_diagnostics['auto_accept_executed'] = False
                    fast_diagnostics['resolve_conflicts_executed'] = False
                else:
                    primary_updates = self.annotation_manager.auto_annotate_signals(results, iteration, spectra, cid_to_rt)
                if (not phase4c_candidate_output_only) and self.config.RESOLVE_CONFLICTS:
                    conflict_updates = self.annotation_manager.resolve_global_conflicts(spectra, cid_to_rt)
                    fast_diagnostics['resolve_conflicts_executed'] = True
                elif not phase4c_candidate_output_only:
                    conflict_updates = {}
                    self.annotation_manager.last_conflict_withdrawn_signal_ids = set()
                    self.annotation_manager.last_conflict_summary = {
                        'conflict_removed_count': 0,
                        'conflict_reassignment_count': 0,
                        'conflict_removed_without_reassignment': 0,
                        'conflict_withdrawn_signal_ids': [],
                    }
                seeds, unknowns = self.annotation_manager.reconcile_authoritative_runtime_state(
                    iteration=iteration,
                    revalidate_dependencies=True,
                )
                state_after_fingerprint = self.annotation_manager.authoritative_state_fingerprint()
                touched_signals = set(primary_updates.keys()) | set(conflict_updates.keys())
                effective_updates_this_round = self.annotation_manager.get_effective_updates(touched_signals)
                primary_effective_updates = self.annotation_manager.get_effective_updates(primary_updates.keys())
                new_seed_signal_ids_this_round = {
                    str(k) for k in effective_updates_this_round.keys()
                    if str(k) in current_unknown_signal_ids
                }
                cycle_after_fingerprint = self.annotation_manager.authoritative_cycle_state_fingerprint(
                    new_seed_signal_ids_this_round
                )
                state_transition = self._evaluate_authoritative_state_transition(
                    iteration=iteration,
                    before_fingerprint=state_before_fingerprint,
                    after_fingerprint=state_after_fingerprint,
                    seen_fingerprints=seen_cycle_fingerprints,
                    before_cycle_fingerprint=cycle_before_fingerprint,
                    after_cycle_fingerprint=cycle_after_fingerprint,
                )

                iter_end_time = datetime.now()
                best_scores = [res[0].final_score for res in results.values() if res]
                provenance_summary = dict(self.annotation_manager.mapping_manager.last_batch_summary)
                provenance_summary.update(self.annotation_manager.last_conflict_summary)
                provenance_summary.update(self.annotation_manager.last_state_reconciliation)
                provenance_summary.update({
                    'primary_updates_before_conflict': len(primary_updates),
                    'primary_effective_updates': len(primary_effective_updates),
                    'effective_final_updates': len(effective_updates_this_round),
                    'new_seed_signals_this_round': len(new_seed_signal_ids_this_round),
                    'authoritative_state_before_sha256': state_before_fingerprint,
                    'authoritative_state_after_sha256': state_after_fingerprint,
                    'authoritative_cycle_state_before_sha256': cycle_before_fingerprint,
                    'authoritative_cycle_state_after_sha256': cycle_after_fingerprint,
                    'authoritative_state_transition': state_transition['status'],
                    'authoritative_state_changed': bool(state_transition['authoritative_state_changed']),
                    'authoritative_state_cycle_first_seen_iteration': state_transition['cycle_first_seen_iteration'],
                })
                iteration_result = IterationResult(
                    iteration=iteration,
                    total_seeds_before=total_seeds_before_iteration,
                    total_unknowns_before=total_unknowns_before_iteration,
                    new_annotations=len(primary_effective_updates),
                    total_candidates_scored=sum(len(res) for res in results.values()),
                    best_scores=best_scores,
                    annotated_signals=effective_updates_this_round,
                    execution_time=(iter_end_time - iter_start_time).total_seconds(),
                    provenance_summary=provenance_summary
                )
                self.annotation_manager.record_iteration(iteration_result)
                all_results[f"iteration_{iteration}"] = results
                fast_diagnostics['actual_iterations'] = int(iteration + 1)
                self._output_iteration_results(results, iteration, effective_updates_this_round)
                if state_transition['status'] == 'authoritative_state_cycle_detected':
                    fast_diagnostics.update({
                        'termination_reason': state_transition['status'],
                        'authoritative_state_cycle_sha256': state_transition['cycle_state_sha256'],
                        'authoritative_state_cycle_full_state_sha256': state_after_fingerprint,
                        'authoritative_state_cycle_first_seen_iteration': state_transition['cycle_first_seen_iteration'],
                        'authoritative_state_cycle_repeated_iteration': int(iteration),
                    })
                    self._write_candidate_space_fast_diagnostics(fast_diagnostics)
                    raise DataProcessingError(
                        'AUTHORITATIVE_STATE_CYCLE: authoritative mapping state at iteration '
                        f'{iteration} repeats iteration {state_transition["cycle_first_seen_iteration"]}; '
                        f'fingerprint={state_transition["cycle_state_sha256"]}'
                    )
                reentered_unknown_ids = set(
                    self.annotation_manager.last_state_reconciliation.get(
                        'revalidation_reentered_unknown_signal_ids', []
                    )
                )
                if not self.annotation_manager.should_continue_iteration(
                    iteration,
                    len(primary_effective_updates),
                    state_changed_requires_revalidation=bool(reentered_unknown_ids),
                    authoritative_state_changed=bool(state_transition['authoritative_state_changed']),
                ):
                    fast_diagnostics['termination_reason'] = self.annotation_manager.last_iteration_decision_reason
                    break
                last_round_new_seed_ids = set(new_seed_signal_ids_this_round)
                if len(unknowns) == 0:
                    fast_diagnostics['termination_reason'] = 'all_unknown_features_annotated'
                    logger.info("🎉 All unknown signals have been annotated")
                    break
                iteration += 1

            seeds, unknowns = self.annotation_manager.reconcile_authoritative_runtime_state(
                iteration=iteration,
                revalidate_dependencies=True,
            )
            self._save_final_results(all_results)
            self.annotation_manager.save_iteration_summary()
            self._write_candidate_space_fast_diagnostics(fast_diagnostics)
            end_time = datetime.now()
            total_time = (end_time - start_time).total_seconds()
            self._print_final_summary(total_time)
            logger.info("✅ Iterative pipeline execution complete")
        except Exception as e:
            logger.error(f"❌ Iterative pipeline execution failed: {str(e)}", exc_info=True)
            raise

    def _output_iteration_results(self,
                                  results: Dict[str, List[ScoringResult]],
                                  iteration: int,
                                  new_annotations: Dict[str, str]) -> None:
        if not results:
            logger.warning(f"⚠️ Iteration {iteration + 1} produced no valid qualification results")
            return
        print(f"\n{'='*60}")
        print(f"Iteration {iteration + 1} results:")
        print(f"{'='*60}")
        print("📊 Statistics:")
        print(f"  - Unknown signals processed: {len(results)}")
        print(f"  - Annotations added or updated in this iteration: {len(new_annotations)}")
        print(f"  - Annotation threshold (statistics): {self.config.AUTO_ACCEPT_SCORE_THRESHOLD:.2f}")
        print(f"  - Maximum pathway-neighborhood distance: {self.config.PATHWAY_MAX_DISTANCE} steps")
        mapping_stats = self.annotation_manager.mapping_manager.stats
        print(
            f"  - Mapping-table changes: added {mapping_stats.get('new_annotations', 0)}, "
            f"overridden {mapping_stats.get('annotations_overridden', 0)}, "
            f"improved {mapping_stats.get('score_improvements', 0)}"
        )
        batch_summary = self.annotation_manager.mapping_manager.last_batch_summary or {}
        if batch_summary:
            print(f"  - provenance: direct={batch_summary.get('accepted_direct', 0)}, frontier_2hop={batch_summary.get('accepted_frontier_2hop', 0)}, hybrid={batch_summary.get('accepted_hybrid', 0)}")
        if new_annotations:
            print("\n✅ Annotations added or updated in this iteration:")
            for signal_id, cid in new_annotations.items():
                if signal_id in results and results[signal_id]:
                    score = results[signal_id][0].final_score
                    mapping_record = self.annotation_manager.mapping_manager.mapping_table.get(signal_id)
                    if mapping_record:
                        confidence = mapping_record.confidence_level
                        history = [h for h in self.annotation_manager.mapping_manager.history if h['signal_id'] == signal_id]
                        if history:
                            last_change = history[-1]
                            old_score = last_change['old_score']
                            print(
                                f"  🔄 {signal_id} -> ID {cid} "
                                f"(score: {old_score:.4f} → {score:.4f}, confidence: {confidence})"
                            )
                        else:
                            print(
                                f"  ✨ {signal_id} -> ID {cid} "
                                f"(score: {score:.4f}, confidence: {confidence})"
                            )
        print("\n🏆 Best qualification results in this iteration (top 5):")
        all_best_results = []
        for unknown_id, res_list in results.items():
            if res_list:
                all_best_results.append(res_list[0])
        all_best_results.sort(key=lambda x: x.final_score, reverse=True)
        for i, result in enumerate(all_best_results[:5], 1):
            pathway_distance_raw, associated_seeds = _split_associated_seed_entries(result.associated_seeds)
            pathway_distance = pathway_distance_raw if pathway_distance_raw != 999 else "N/A"
            assoc_str = ', '.join([f"{sid}({scid})" for sid, scid in associated_seeds[:2]])
            annotation_status = "❌ Not annotated"
            if result.unknown_id in new_annotations:
                annotation_status = "✅ Annotated in this iteration"
            elif result.unknown_id in self.annotation_manager.mapping_manager.mapping_table:
                current_record = self.annotation_manager.mapping_manager.mapping_table[result.unknown_id]
                annotation_status = (
                    "📋 Already present"
                    if current_record.annotation_key == result.annotation_key
                    else "⬆️ Can be improved"
                )
            print(f"{i:2d}. {result.unknown_id} -> ID {result.annotation_key}")
            print(f"    Final score: {result.final_score:.4f} | {annotation_status}")
            print(f"    MS1: {result.ms1_score:.3f} | MS2: {result.ms2_score:.3f}")
            print(f"    RT: {result.rt_score:.3f} | Neighbor: {result.neighbor_score:.3f}")
            print(f"    Pathway distance: {pathway_distance} steps | Associated seeds: {assoc_str}")
        print("\n📋 Current mapping-table status:")
        total_mappings = len(self.annotation_manager.mapping_manager.mapping_table)
        high_conf = len(self.annotation_manager.mapping_manager.get_high_confidence_annotations())
        auto_level = len(self.annotation_manager.mapping_manager.get_auto_annotations())
        print(f"  - Total mappings: {total_mappings}")
        if total_mappings > 0:
            print(f"  - High confidence: {high_conf} ({high_conf/total_mappings*100:.1f}%)")
            print(f"  - Auto-annotation level: {auto_level} ({auto_level/total_mappings*100:.1f}%)")

    def _save_final_results(self, all_results: Dict[str, Dict[str, List[ScoringResult]]]) -> None:
        output_dir = Path(self.config.OUTPUT_DIR)
        output_dir.mkdir(parents=True, exist_ok=True)
        write_taxonomy_prior_manifest(self.config, output_dir)
        all_detailed_results = []
        for iteration_key, results in all_results.items():
            for unknown_id, scoring_results in results.items():
                for rank, result in enumerate(scoring_results, 1):
                    pathway_distance_raw, associated_seeds = _split_associated_seed_entries(result.associated_seeds)
                    pathway_distance = pathway_distance_raw if pathway_distance_raw != 999 else "N/A"
                    assoc_str = ', '.join([f"{sid}({scid})" for sid, scid in associated_seeds])
                    annotation_lookup = self._get_annotation_lookup()
                    result_meta = DataLoader.resolve_annotation_meta(annotation_lookup, result.annotation_key)
                    result_label = DataLoader._best_annotation_label(result_meta)
                    is_in_final_mapping = unknown_id in self.annotation_manager.mapping_manager.mapping_table
                    final_mapping_internal_id = ""
                    final_mapping_score = 0.0
                    confidence_level = ""
                    final_mapping_meta = DataLoader.resolve_annotation_meta(annotation_lookup, '')
                    final_mapping_label = DataLoader._best_annotation_label(final_mapping_meta)
                    if is_in_final_mapping:
                        mapping_record = self.annotation_manager.mapping_manager.mapping_table[unknown_id]
                        final_mapping_internal_id = mapping_record.annotation_key
                        final_mapping_score = mapping_record.final_score
                        confidence_level = mapping_record.confidence_level
                        final_mapping_meta = DataLoader.resolve_annotation_meta(annotation_lookup, final_mapping_internal_id)
                        final_mapping_label = DataLoader._best_annotation_label(final_mapping_meta)
                    all_detailed_results.append({
                        'iteration': result.iteration + 1,
                        'unknown_id': result.unknown_id,
                        'rank': rank,
                        'candidate_internal_id': result_meta.get('internal_id', str(result.annotation_key)),
                        'candidate_pmd_compound_id': (
                            result_meta.get('pmd_compound_id', '') or
                            DataLoader._normalize_pmd_compound_id_text(result_meta.get('internal_id', '') or result.annotation_key)
                        ),
                        'candidate_inchikey': result_meta.get('inchikey', ''),
                        'candidate_inchikey14': result_meta.get('inchikey14', ''),
                        'candidate_pubchem_cid': result_meta.get('pubchem_cid', ''),
                        'candidate_pms_id': result_meta.get('pms_id', ''),
                        'candidate_name': result_meta.get('compound_name', result_label),
                        'candidate_display_name': result_label,
                        'candidate_canonical_smiles': result_meta.get('canonical_smiles', '') or result_meta.get('smiles', ''),
                        'query_precursor_mz': getattr(result, 'query_precursor_mz', None),
                        'query_rt': getattr(result, 'query_rt', None),
                        'candidate_precursor_mz': getattr(result, 'predicted_precursor_mz', None),
                        'candidate_rt_raw': getattr(result, 'candidate_rt_raw', None),
                        'annotation_rt_used': getattr(result, 'annotation_rt', None),
                        'candidate_rt_calibrated': getattr(result, 'candidate_rt_calibrated', None),
                        'delta_rt_raw': getattr(result, 'delta_rt_raw', None),
                        'delta_rt': getattr(result, 'delta_rt', None),
                        'abs_delta_rt': getattr(result, 'abs_delta_rt', None),
                        'rt_gate_status': getattr(result, 'rt_gate_status', ''),
                        'rt_gate_factor': getattr(result, 'rt_gate_factor', 1.0),
                        'rt_confidence_cap': getattr(result, 'rt_confidence_cap', 'high'),
                        'ms1_ppm_diff': getattr(result, 'ms1_ppm_diff', None),
                        'ms1_mass_accuracy_score': getattr(result, 'ms1_mass_accuracy_score', 0.0),
                        'adduct_prior': getattr(result, 'adduct_prior', None),
                        'adduct_prior_used_in_ms1': getattr(result, 'adduct_prior_used_in_ms1', False),
                        'final_score': result.final_score,
                        'base_final_score': getattr(result, 'base_final_score', None),
                        'local_evidence_score': getattr(result, 'local_evidence_score', 0.0),
                        'rerank_score': getattr(result, 'rerank_score', None),
                        'rerank_model_id': getattr(result, 'rerank_model_id', ''),
                        'taxonomy_prior_plant_support_count': getattr(result, 'taxonomy_prior_plant_support_count', 0),
                        'taxonomy_prior_target_support_count': getattr(result, 'taxonomy_prior_target_support_count', 0),
                        'taxonomy_prior_plant_reported': getattr(result, 'taxonomy_prior_plant_reported', False),
                        'taxonomy_prior_target_reported': getattr(result, 'taxonomy_prior_target_reported', False),
                        'taxonomy_prior_log1p_plant_support': getattr(result, 'taxonomy_prior_log1p_plant_support', 0.0),
                        'taxonomy_prior_log1p_target_support': getattr(result, 'taxonomy_prior_log1p_target_support', 0.0),
                        'taxonomy_prior_boost': getattr(result, 'taxonomy_prior_boost', 0.0),
                        'taxonomy_prior_rank_score': getattr(result, 'taxonomy_prior_rank_score', None),
                        'taxonomy_prior_source': getattr(result, 'taxonomy_prior_source', ''),
                        'taxonomy_prior_target_name': getattr(result, 'taxonomy_prior_target_name', ''),
                        'ms1_score': result.ms1_score,
                        'ms2_score': result.ms2_score,
                        'rt_score': result.rt_score,
                        'neighbor_score': result.neighbor_score,
                        'pathway_distance': pathway_distance,
                        'associated_seeds': assoc_str,
                        'support_mode': getattr(result, 'support_mode', ''),
                        'support_hop': getattr(result, 'support_hop', 0),
                        'source_seed_id': getattr(result, 'source_seed_id', ''),
                        'source_seed_iteration': getattr(result, 'source_seed_iteration', 0),
                        'source_seed_depth': getattr(result, 'source_seed_depth', 0),
                        'bridge_id': getattr(result, 'bridge_id', ''),
                        'edge_type_used': getattr(result, 'edge_type_used', ''),
                        'winning_edge_score_norm': getattr(result, 'winning_edge_score_norm', 0.0),
                        'winning_support_count': getattr(result, 'winning_support_count', 0),
                        'root_seed_count': getattr(result, 'root_seed_count', 0),
                        'root_seed_ids': getattr(result, 'root_seed_ids', ''),
                        'propagation_depth': getattr(result, 'propagation_depth', 0),
                        'n_direct_supports': getattr(result, 'n_direct_supports', 0),
                        'n_frontier_supports': getattr(result, 'n_frontier_supports', 0),
                        'n_unique_source_seeds': getattr(result, 'n_unique_source_seeds', 0),
                        'n_unique_bridges': getattr(result, 'n_unique_bridges', 0),
                        'neighbor_used_in_fusion': getattr(result, 'neighbor_used_in_fusion', False),
                        'neighbor_evidence_mode': getattr(result, 'neighbor_evidence_mode', ''),
                        'neighbor_fusion_policy': getattr(result, 'neighbor_fusion_policy', ''),
                        'neighbor_score_raw': getattr(result, 'neighbor_score_raw', None),
                        'neighbor_score_direct': getattr(result, 'neighbor_score_direct', None),
                        'neighbor_score_frontier': getattr(result, 'neighbor_score_frontier', None),
                        'neighbor_frontier_supplement': getattr(result, 'neighbor_frontier_supplement', None),
                        'neighbor_struct_support_count': getattr(result, 'neighbor_struct_support_count', 0),
                        'neighbor_path_only_support_count': getattr(result, 'neighbor_path_only_support_count', 0),
                        'candidate_source_type': getattr(result, 'candidate_source_type', ''),
                        'candidate_graph_degree': getattr(result, 'candidate_graph_degree', 0),
                        'candidate_degree_percentile': getattr(result, 'candidate_degree_percentile', 0.0),
                        'hub_penalty': getattr(result, 'hub_penalty', 0.0),
                        'hub_status': getattr(result, 'hub_status', ''),
                        'seed_support_raw': getattr(result, 'seed_support_raw', 0.0),
                        'seed_support_score': getattr(result, 'seed_support_score', 0.0),
                        'downstream_reach_count': getattr(result, 'downstream_reach_count', 0),
                        'downstream_reach_weighted_count': getattr(result, 'downstream_reach_weighted_count', 0.0),
                        'downstream_reach_score': getattr(result, 'downstream_reach_score', 0.0),
                        'network_advantage_score': getattr(result, 'network_advantage_score', 0.0),
                        'network_advantage_margin': getattr(result, 'network_advantage_margin', 0.0),
                        'final_score_margin': getattr(result, 'final_score_margin', 0.0),
                        'nam_gate_passed': getattr(result, 'nam_gate_passed', False),
                        'auto_accept_path': getattr(result, 'auto_accept_path', ''),
                        'auto_accept_reason': getattr(result, 'auto_accept_reason', ''),
                        'nam_fallback_seed_count': getattr(result, 'nam_fallback_seed_count', 0),
                        'nam_fallback_seed_ids': getattr(result, 'nam_fallback_seed_ids', ''),
                        'nam_support_fallback_used': getattr(result, 'nam_support_fallback_used', False),
                        'winning_support_records_json': getattr(result, 'winning_support_records_json', '[]'),
                        'candidate_support_trace_json': getattr(result, 'candidate_support_trace_json', '[]'),
                        'support_modes_all_json': getattr(result, 'support_modes_all_json', '[]'),
                        'support_seed_ids_all_json': getattr(result, 'support_seed_ids_all_json', '[]'),
                        'support_bridges_all_json': getattr(result, 'support_bridges_all_json', '[]'),
                        'is_in_final_mapping': is_in_final_mapping,
                        'final_mapping_internal_id': final_mapping_meta.get('internal_id', final_mapping_internal_id),
                        'final_mapping_pmd_compound_id': (
                            final_mapping_meta.get('pmd_compound_id', '') or
                            DataLoader._normalize_pmd_compound_id_text(final_mapping_meta.get('internal_id', '') or final_mapping_internal_id)
                        ),
                        'final_mapping_inchikey': final_mapping_meta.get('inchikey', ''),
                        'final_mapping_inchikey14': final_mapping_meta.get('inchikey14', ''),
                        'final_mapping_pubchem_cid': final_mapping_meta.get('pubchem_cid', ''),
                        'final_mapping_pms_id': final_mapping_meta.get('pms_id', ''),
                        'final_mapping_name': final_mapping_meta.get('compound_name', final_mapping_label),
                        'final_mapping_display_name': final_mapping_label,
                        'final_mapping_canonical_smiles': final_mapping_meta.get('canonical_smiles', '') or final_mapping_meta.get('smiles', ''),
                        'final_mapping_score': final_mapping_score,
                        'confidence_level': confidence_level
                    })
        detailed_df = pd.DataFrame(all_detailed_results)
        if detailed_df.empty:
            # A scientifically valid run may have no scored candidates or no
            # iterative additions.  Publish an explicit empty contract table
            # instead of a zero-byte/headerless CSV that looks corrupted to
            # the desktop and result validator.
            detailed_df = pd.DataFrame(columns=[
                'unknown_id',
                'annotation_key',
                'rank',
                'final_score',
            ])
        if not detailed_df.empty and 'annotation_key' not in detailed_df.columns:
            if 'candidate_pmd_compound_id' in detailed_df.columns:
                annotation_key = detailed_df['candidate_pmd_compound_id'].fillna('').astype(str)
            elif 'candidate_internal_id' in detailed_df.columns:
                annotation_key = detailed_df['candidate_internal_id'].fillna('').astype(str)
            else:
                annotation_key = ''
            detailed_df.insert(
                detailed_df.columns.get_loc('unknown_id') + 1 if 'unknown_id' in detailed_df.columns else 0,
                'annotation_key',
                annotation_key,
            )
        detailed_df = _require_backend_feature_id_frame(
            detailed_df,
            context='Detailed-result output',
            required_columns=('unknown_id',),
            optional_columns=('source_seed_id', 'bridge_id'),
        )
        detailed_path = output_dir / "detailed_results_all_iterations.csv"
        detailed_df.to_csv(detailed_path, index=False, float_format="%.6f")
        latest_detailed_path = _write_latest_detailed_results_sidecar(detailed_df, output_dir)
        if self.annotation_manager.runtime_seeds_snapshot is not None:
            annotation_lookup = self._get_annotation_lookup()
            runtime_seeds = self.annotation_manager.runtime_seeds_snapshot
            iterative_mapping_df = self.annotation_manager.mapping_manager.export_to_dataframe(annotation_lookup=annotation_lookup)
            if runtime_seeds is not None and not runtime_seeds.empty:
                runtime_seeds = self.annotation_manager.enrich_seed_identities(runtime_seeds.copy())
                final_seeds_data = []
                for _, row in runtime_seeds.iterrows():
                    row_pmd_id = DataLoader._normalize_pmd_compound_id_text(
                        row.get(DataLoader.PMD_COMPOUND_ID_COLUMN, '') or row.get('annotation_primary_id', '')
                    )
                    lookup_key = (
                        row_pmd_id
                        or row.get(DataLoader.PMD_COMPOUND_ID_COLUMN, '')
                        or row.get('annotation_primary_id', '')
                        or row.get('inchikey14', '')
                        or row.get('PubChem CID', '')
                        or row.get('compound_id', '')
                    )
                    row_meta = DataLoader.resolve_annotation_meta(annotation_lookup, lookup_key)
                    row_pmd_id = (
                        row_pmd_id or
                        DataLoader._normalize_pmd_compound_id_text(row_meta.get('pmd_compound_id', '') or row_meta.get('internal_id', ''))
                    )
                    row_label = DataLoader._best_annotation_label(row_meta)
                    signal_id = str(row.get('compound_id', '')).strip()
                    seed_iter = int(self.annotation_manager.seed_iteration_map.get(signal_id, 0))
                    source = 'original' if seed_iter == 0 else 'iterative'
                    final_seeds_data.append({
                        'compound_id': signal_id,
                        'feature_id': signal_id,
                        'pmd_compound_id': row_pmd_id,
                        'annotation_pmd_compound_id': row_pmd_id,
                        'annotation_primary_id': DataLoader._clean_meta_text(row.get('annotation_primary_id', '')) or row_meta.get('internal_id', ''),
                        'annotation_inchikey': DataLoader._normalize_inchikey_text(row.get('inchikey', '')) or row_meta.get('inchikey', ''),
                        'annotation_inchikey14': DataLoader._normalize_inchikey14_text(row.get('inchikey14', '')) or row_meta.get('inchikey14', ''),
                        'PubChem CID': DataLoader._normalize_pubchem_cid_text(row.get('PubChem CID', '')) or row_meta.get('pubchem_cid', ''),
                        'PMS_ID': DataLoader._clean_meta_text(row.get('PMS_ID', '')) or row_meta.get('pms_id', ''),
                        'annotation_name': DataLoader._clean_meta_text(row.get('compound_name', '')) or row_meta.get('compound_name', row_label),
                        'annotation_display_name': row_label,
                        'annotation_canonical_smiles': row_meta.get('canonical_smiles', '') or row_meta.get('smiles', ''),
                        'signal_precursor_mz': None,
                        'signal_rt': None,
                        'annotation_precursor_mz': None,
                        'candidate_rt_raw': None,
                        'annotation_rt_used': None,
                        'candidate_rt_calibrated': None,
                        'delta_rt_raw': None,
                        'delta_rt': None,
                        'abs_delta_rt': None,
                        'rt_gate_status': '',
                        'rt_gate_factor': 1.0,
                        'rt_confidence_cap': 'high',
                        'ms1_ppm_diff': None,
                        'ms1_mass_accuracy_score': None,
                        'adduct_prior': None,
                        'adduct_prior_used_in_ms1': False,
                        'annotation_source': source,
                        'annotation_iteration': seed_iter,
                        'annotation_score': float(row.get('seed_confidence', 1.0)) if pd.notna(row.get('seed_confidence', np.nan)) else 1.0,
                        'confidence_level': 'high' if seed_iter == 0 else 'medium'
                    })
                final_seeds_df = pd.DataFrame(final_seeds_data)
            else:
                final_seeds_df = iterative_mapping_df.rename(columns={
                    'signal_id': 'compound_id',
                    'annotation_pubchem_cid': 'PubChem CID',
                    'annotation_pms_id': 'PMS_ID',
                    'annotation_name': 'annotation_name',
                    'annotation_inchikey': 'annotation_inchikey',
                    'annotation_inchikey14': 'annotation_inchikey14',
                    'annotation_primary_id': 'annotation_primary_id',
                    'annotation_canonical_smiles': 'annotation_canonical_smiles',
                    'final_score': 'annotation_score',
                    'iteration': 'annotation_iteration',
                }).copy()
                final_seeds_df['annotation_source'] = 'iterative'
                final_seeds_df['feature_id'] = final_seeds_df['compound_id']

            if 'annotation_pmd_compound_id' not in final_seeds_df.columns:
                final_seeds_df['annotation_pmd_compound_id'] = final_seeds_df.get('annotation_primary_id', '').apply(
                    DataLoader._normalize_pmd_compound_id_text
                )
            if DataLoader.PMD_COMPOUND_ID_COLUMN not in final_seeds_df.columns:
                final_seeds_df[DataLoader.PMD_COMPOUND_ID_COLUMN] = final_seeds_df['annotation_pmd_compound_id']

            if 'annotation_pmd_compound_id' in final_seeds_df.columns and final_seeds_df['annotation_pmd_compound_id'].astype(str).str.strip().ne('').any():
                dedup_key = 'annotation_pmd_compound_id'
            elif 'annotation_inchikey14' in final_seeds_df.columns:
                dedup_key = 'annotation_inchikey14'
            else:
                dedup_key = 'PubChem CID'
            final_seeds_df['_dedup_key'] = final_seeds_df[dedup_key].astype(str).replace('nan', '')
            final_seeds_df['_dedup_key'] = final_seeds_df['_dedup_key'].where(final_seeds_df['_dedup_key'].str.strip() != '', final_seeds_df['annotation_primary_id'].astype(str))
            final_seeds_df['_annotation_score_sort'] = pd.to_numeric(final_seeds_df.get('annotation_score', 0.0), errors='coerce').fillna(0.0)
            final_seeds_df['_annotation_iteration_sort'] = pd.to_numeric(final_seeds_df.get('annotation_iteration', 0), errors='coerce').fillna(0).astype(int)
            final_seeds_df['_source_priority'] = final_seeds_df.get('annotation_source', '').astype(str).map({'iterative': 1, 'original': 0}).fillna(0).astype(int)
            final_seeds_df = final_seeds_df.sort_values(
                ['_annotation_score_sort', '_annotation_iteration_sort', '_source_priority', 'compound_id'],
                ascending=[False, False, False, True]
            )
            final_seeds_df = final_seeds_df.drop_duplicates(subset=['_dedup_key'], keep='first').drop(
                columns=['_dedup_key', '_annotation_score_sort', '_annotation_iteration_sort', '_source_priority']
            )
            final_seeds_df = _require_backend_feature_id_frame(
                final_seeds_df,
                context='Final annotated-seed output',
                required_columns=('compound_id', 'feature_id'),
                optional_columns=('source_seed_id', 'bridge_id'),
            )
            runtime_seeds = self.annotation_manager._canonicalize_runtime_feature_frame(
                runtime_seeds,
                context='Runtime seed-snapshot output',
            )
            self.annotation_manager.assert_final_artifact_frames(runtime_seeds, final_seeds_df)
            final_seeds_path = output_dir / "final_annotated_seeds.csv"
            final_seeds_df.to_csv(final_seeds_path, index=False, float_format="%.6f")

            if iterative_mapping_df is not None and not iterative_mapping_df.empty:
                iterative_added_path = output_dir / "iterative_added_annotations.csv"
                iterative_mapping_df.to_csv(iterative_added_path, index=False, float_format="%.6f")
            if runtime_seeds is not None:
                runtime_seed_path = output_dir / "final_runtime_seeds_snapshot.csv"
                runtime_seeds.to_csv(runtime_seed_path, index=False, float_format="%.6f")

            logger.info(f"💾 Detailed results saved to: {detailed_path}")
            logger.info(f"💾 Latest candidate results saved to: {latest_detailed_path}")
            logger.info(f"💾 Final seed file saved to: {final_seeds_path}")

    def _print_final_summary(self, total_time: float) -> None:
        print(f"\n{'='*80}")
        print("🎯 Iterative Metabolite Qualification Pipeline - Final Summary")
        print(f"{'='*80}")
        total_iterations = len(self.annotation_manager.iteration_history)
        total_annotations = len(self.annotation_manager.all_annotations)
        print("📊 Execution statistics:")
        print(f"  - Total iterations: {total_iterations}")
        print(f"  - Total execution time: {total_time:.2f} seconds")
        print(f"  - Total mappings added or updated: {total_annotations}")
        print(f"  - Maximum pathway-neighborhood distance: {self.config.PATHWAY_MAX_DISTANCE} steps")
        mapping_stats = self.annotation_manager.mapping_manager.stats
        print(f"  - Mapping-table updates: {mapping_stats['total_updates']}")
        print(f"  - Annotation overrides: {mapping_stats['annotations_overridden']}")
        print(f"  - Score improvements: {mapping_stats['score_improvements']}")
        if self.annotation_manager.iteration_history:
            print("\n📈 Iteration details:")
            for result in self.annotation_manager.iteration_history:
                avg_score = np.mean(result.best_scores) if result.best_scores else 0.0
                print(
                    f"  Iteration {result.iteration + 1}: {result.total_seeds_before} seeds -> "
                    f"{result.new_annotations} added or updated "
                    f"(mean best score: {avg_score:.4f})"
                )
        print("\n🏆 Annotation-quality distribution:")
        if self.annotation_manager.mapping_manager.mapping_table:
            self.annotation_manager.mapping_manager.print_summary()
        print(f"\n📁 Output files (directory: {self.config.OUTPUT_DIR}):")
        output_dir = Path(self.config.OUTPUT_DIR)
        output_descriptions = [
            ('detailed_results_all_iterations.csv', 'candidate details across all iterations'),
            (LATEST_DETAILED_RESULTS_FILENAME, 'latest candidate details for desktop loading'),
            ('final_annotated_seeds.csv', 'deduplicated authoritative annotations'),
            ('final_runtime_seeds_snapshot.csv', 'original seeds plus current mappings'),
            ('all_annotations.csv', 'current iterative mappings'),
            ('iteration_history.csv', 'iteration-level diagnostics'),
            ('iteration_summary.json', 'run summary'),
            ('enhanced_mapping_table.csv', 'original seeds plus current mapping table'),
            ('enhanced_mapping_history.csv', 'mapping changes and withdrawals'),
            ('enhanced_mapping_statistics.json', 'mapping statistics'),
            ('support_records.csv', 'support-evidence details'),
            ('propagation_edges.csv', 'propagation edge table'),
            ('provenance_statistics.json', 'propagation statistics'),
        ]
        for filename, description in output_descriptions:
            if (output_dir / filename).is_file():
                print(f"  - {filename} ({description})")
        prov_stats = self.annotation_manager.mapping_manager.get_provenance_statistics()
        if prov_stats.get('overall_support_mode_distribution'):
            print("\n🧭 Final propagation-source distribution:")
            for mode, count in prov_stats['overall_support_mode_distribution'].items():
                print(f"  - {mode}: {count}")


def main():
    try:
        config = Config()
        config.RESOLVE_CONFLICTS = True
        # config.OUTPUT_DIR = "custom_results"  # 自定义示例
        try:
            FileValidator.validate_all_files(config)
        except FileValidationError:
            logger.warning("Default configuration failed; trying fallback files...")
            actual_files = {
                'MGF_PATH': ['Pall.mgf', 'Pall_cleaned.mgf', 'data.mgf'],
                'SEED_PATH': ['Seed_0820.xlsx', 'seed_data.xlsx', 'compounds.xlsx'],
                'NETWORK_PATH': ['Pearson_ML_filtered_pairs_0820.csv', 'ms2samiliar_0309.tsv', 'metdna3_similarity_pairs.tsv', 'network.csv', 'pairs.csv'],
                'PATHWAY_PATH': ['PMN_KEGG_Reaction_0820.csv', 'pathway.csv', 'reactions.csv'],
                'MSP_PATH': ['Predict_1009.msp', 'Predict_0820.msp', './Predict_0820.msp', 'predictions.msp'],
                'FLASH_INDEX_PATH': [
                    'all_metabolites_predictions_retip_adducts.flashindex',
                    'all_metabolites_predictions_retip.flashindex',
                    'all_metabolites_predictions.flashindex',
                    'predictions.flashindex'
                ]
            }
            for attr, candidates in actual_files.items():
                for candidate in candidates:
                    if os.path.exists(candidate):
                        setattr(config, attr, candidate)
                        break
        if not str(getattr(config, 'FLASH_INDEX_PATH', '') or '').strip():
            config.USE_FLASH_HDF5_LIBRARY = False
        pipeline = IterativeMetabolitePipeline(config)
        pipeline.run()
    except KeyboardInterrupt:
        logger.info("Execution interrupted by the user")
        sys.exit(0)
    except Exception as e:
        logger.error(f"Program execution failed: {str(e)}", exc_info=True)
        sys.exit(1)

if __name__ == '__main__':
    # 可选profiling
    # profiler = cProfile.Profile()
    # profiler.enable()
    main()
    # profiler.disable()
    # profiler.print_stats(sort='cumtime')  # 输出profiling结果，按累计时间排序
