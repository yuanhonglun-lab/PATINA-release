# PATINA 1.0.0 Team Demo

> Free for non-commercial academic research, teaching, scientific replication and review. Commercial use requires a separate paid licence. See LICENSE and THIRD_PARTY.md in the distribution.

## Quick start

1. Extract the complete ZIP to a writable, short local path such as `C:\PATINA`. Do not run it inside the ZIP or from a deeply nested folder.
2. Double-click `Start_Demo.cmd`.
3. No Python, Conda, R, or R package installation is required for the portable build.
4. To check the packaged runtimes and data first, run `Validate_Demo.cmd`. The final report should contain `"ok": true`.

The launcher automatically opens `demo/PRPN121_SpeciesPrior_Demo.mnqproj`.

## Included demonstration

- Real PRPN subset with 121 non-empty, unique Feature IDs and 978 raw edges. This fixture happens to use digit-only IDs, but the product policy is `opaque_string_nfc_trimmed_v1`: alphanumeric, prefixed, zero-padded, and Unicode IDs are supported without changing their identity.
- Default Cytoscape layout with GNPS-inspired family packing, Top-K 10 per node, and isolated features hidden by default.
- The demo's Top-K 10 is a display-only filter for its precomputed network. It is not the locked abundance-network model setting; Build Network uses the NTD32-WT2 endpoint Top-200 union profile and ignores legacy `|r| = 0.30 / Top-K = 10` values.
- 159 displayed edges, 70 connected features, 51 hidden isolated features, four molecular families, and a largest family of 50 features.
- Interactive Feature search, selection, and temporary inspection of isolated features.
- Working layout, similarity-threshold, and Top-K controls.
- Seventeen candidate rows across five features, with candidate review, accept, reject, save, and export interactions.
- Real mirrored MS/MS evidence for Feature `2339`: 39 query peaks and 36 source-seed peaks, with left-drag box zoom, wheel zoom, and double-click reset.
- Real RDKit depictions for the selected source seed and candidate; all 17 candidate rows carry candidate structures.
- Fuzzy search over 18,037 curated reported species under `Qualification > Species Prior`; the demo project selects `Oryza sativa`.
- Read-only occurrence index containing 52,600 plant structure keys and 1,101,041 species–structure relations.

Use `docs/DEMO_WALKTHROUGH.md` for a concise 5–8 minute team walkthrough.

## Scope boundary

This is an **interactive precomputed real-data review demo**. Project opening, network exploration, Feature interaction, species-prior configuration, candidate review, save, and export are available.

The bundled precomputed results retain their truthful historical provenance from `PRPN_DB_v26.06.05`. That release identifier documents how the demo results were produced; it is not the recommended database for a new analysis.

The portable package includes the complete application, the locked Relational workflow, Python, and the minimum R runtime. A scientific rerun still requires the user's MGF, Seed and abundance tables plus the external `PRPN_DB_v26.07.22_candidate` data release; these large scientific inputs are intentionally not duplicated in the application archive. The Run Qualification control performs real input validation and blocks execution when required data are unavailable; it never fabricates results.

The application also includes the optional **Build Network > Add an ML-filtered abundance network (PRPN-R + PRPN-C)** workflow. The NTD32-WT2 scientific profile, relational source, minimum R runtime, and required R packages are built in and require no user configuration. Running the analysis still requires the project's abundance matrix, full PRPN release, Seed input, and MGF input; these large scientific data files are not bundled.

The real MGF, seed, and network subsets are retained in `demo_inputs` for provenance review. They do not replace the full PRPN database.

## File guide

- `Start_Demo.cmd`: starts the application and opens the real demo project.
- `.runtime/env/`: portable Python application runtime.
- `runtime/R/`: minimum portable R runtime for the relational workflow.
- `Setup_Demo_Environment.cmd`: repair-only fallback when the portable Python runtime was removed.
- `Validate_Demo.cmd`: verifies the portable runtimes, hashes, SQLite integrity, species search, and the real project contract.
- `demo/`: precomputed real project.
- `demo_inputs/`: real MGF, seed, and network subsets.
- `screenshots/`: interface previews.
- `SHA256SUMS.txt`: package-content integrity list.
- `PACKAGE_MANIFEST.json`: version, scope, and key-asset metadata.
