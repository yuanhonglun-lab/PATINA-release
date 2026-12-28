# PATINA 1.0.0

**Plant Annotation Through Integration of Networks and Abundance**

PATINA is a Windows desktop workbench for molecular-network-assisted metabolite
qualification. It combines experimental spectra, PRPN reaction/co-occurrence
evidence, MS/MS similarity, and an optional ML-filtered abundance-correlation
network in a reviewable iterative workflow.

## Quick start

The [v1.0.0 release](https://github.com/yuanhonglun-lab/PATINA-release/releases/tag/v1.0.0) contains the
portable Windows build and a versioned source archive. The 121-feature
example uses 978 raw edges and 17 candidate rows. The precomputed project
can be inspected offline. A fresh search requires the scientific inputs
listed below. See [the walkthrough](team_demo_assets/docs/DEMO_WALKTHROUGH_EN.md).

## Main workflow

1. **Import Data** — configure MGF, seed, network, PRPN, spectral-library, and
   optional abundance inputs.
2. **Build Network** — load an existing feature network or build and merge
   supported experimental networks.
3. **Run Qualification** — execute the packaged backend in a separate process
   and validate the result contract before loading results.
4. **Review and Export** — inspect feature evidence, accept or reject
   candidates, save projects, and export CSV or JSON results.

## Highlights

- Searchable and sortable Feature table supporting opaque identifiers such as
  `M0032-p`, `RMP1029`, zero-padded IDs, and Unicode IDs.
- Synchronized molecular-network, mirrored MS/MS, structure, candidate, and
  evidence views.
- Deterministic Cytoscape-style molecular-family layout with mutual Top-K
  display filtering.
- Packaged iterative qualification backend with explicit input and output
  contracts.
- Optional locked NTD32-WT2 abundance-network workflow using PRPN-R/C labels.
  Training parameters and runtime paths are application-managed rather than
  user settings.
- Optional plant-wide or target-species occurrence evidence used only for
  bounded candidate reranking; it never creates or removes candidates.
- Portable team build containing Python, the Relational workflow, a minimal R
  runtime, and the packages required by the locked abundance workflow.

## Scientific inputs

The source repository and portable demo do not include the complete
`PRPN_DB_v26.07.22_candidate` release or the full experimental cohorts. A full
qualification run requires, as applicable:

- MGF spectra;
- seed annotations;
- a quantitative abundance table;
- the authorized PRPN database release and spectral index;
- an output directory with sufficient free space.

The portable package includes a precomputed 121-feature review project for
interface evaluation. It is not a replacement for a complete scientific rerun.

## Run from source

Use Python 3.10 on Windows.

```powershell
python -m pip install -r requirements.txt
python app.py
```

An equivalent Conda environment specification is provided in
`environment.yml`.

## Portable release

Download the [Windows Team Demo from the v1.0.0 release](https://github.com/yuanhonglun-lab/PATINA-release/releases/tag/v1.0.0), extract it to a short writable path such as `C:\PATINA`, and run:

```text
Start_Demo.cmd
```

No separate Python or R installation is required for the portable build. Run
`Validate_Demo.cmd` before first use to verify packaged runtimes, hashes,
SQLite integrity, and the project contract.

## Locked abundance-network workflow

When **Add an ML-filtered abundance network (PRPN-R + PRPN-C)** is enabled,
PATINA:

1. reads TSV, CSV, or XLSX abundance data and maps it to the MGF Feature
   universe;
2. reuses the configured seed input and PRPN release;
3. derives labels from the PRPN-R and PRPN-C layers;
4. runs the packaged NTD32-WT2 relational workflow;
5. selects the retained-edge threshold from out-of-fold predictions; and
6. merges retained abundance edges with the MS/MS network while preserving
   evidence provenance.

The application discovers its packaged R runtime first and can fall back to a
compatible system R installation. It does not require users to configure a
workflow source path, model path, or `Rscript` path.

## Feature ID contract

Feature IDs follow `opaque_string_nfc_trimmed_v1`:

- identifiers are trimmed and Unicode NFC-normalized;
- identifiers are never coerced to integers;
- `1`, `001`, `RMP1`, and `M001-p` remain distinct;
- all imported tables and network endpoints must resolve to the same exact
  Feature ID values.

## Project structure

- `app.py` — application entry point.
- `iterative_annotation_studio/` — desktop application, backend, resources,
  and packaged Relational workflow.
- `tests/` — contract, backend, Feature ID, network, packaging, and UI tests.
- `tools/build_team_demo_package.ps1` — portable Windows package builder.
- `tools/audit_team_demo_package_sources.py` — source and packaging audit.
- `team_demo_assets/` — demonstration assets and guides.

## Verification

```powershell
python -m unittest discover -s tests -v
python audit_project.py
```

The package validator can be run independently:

```powershell
python team_demo_assets\demo_launcher.py --validate
```

## Distribution and licensing

The research group makes this v1.0.0 snapshot available for non-commercial
academic research, teaching, replication and peer evaluation at no charge.
Commercial use requires a separate paid licence. See [LICENSE](LICENSE)
for the terms and [third-party notices](THIRD_PARTY.md) for independent
components. Please cite the version and archive identifier in derived work.

This distribution preserves the application logic and demo data from build
20260728g. It updates the distribution notices and release documentation,
adds dependency information, omits machine-specific package installation
paths and retains the byte representation of the original demo registry
for checksum verification. The tag identifies the desktop application.
Analysis-specific scripts, databases and spectral search indexes for
individual publications are versioned separately.
