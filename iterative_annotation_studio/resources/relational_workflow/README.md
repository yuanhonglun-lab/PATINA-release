# Bundled relational workflow

This directory identifies the relational abundance-network implementation
shipped with PATINA. The executable workflow is intentionally kept
inside the application package:

- Python orchestration, input preprocessing, and PRPN-R/C path labeling:
  `iterative_annotation_studio/services/relational_network.py`
- Frozen scientific parameters:
  `iterative_annotation_studio/relational_profile.py`
- Locked R all-pairs feature, probability-random-forest, and screening runner:
  `iterative_annotation_studio/tools/relational_ntd32_allpairs_train_screen.R`

The application does not load source code from the historical
`Relational_inference_model` project and does not ask the user to select a
workflow directory. A portable build includes the minimum compatible R runtime
under `runtime/R`.
