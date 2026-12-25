# gdTAI | GDetector V4.6

GDetector scores candidate human gamma-delta T cells in single-cell RNA-seq
data from a T/NK compartment. The [V4.6 inference package](GDetector/) contains
the two frozen XGBoost models, calibration, feature contract, CPU runner and
synthetic tests. No training database or GPU is needed for inference.

**[Installation and H5AD instructions](GDetector/README.md)**

This is a research inference snapshot, not a clinical test, a retraining
pipeline or promotion of a new default. The older V2/V3 scripts and historical
pipeline notes outside `GDetector/` are not the V4.6 inference instructions.
Use the commit containing the package, not the older `v4.6-dev` tag.
