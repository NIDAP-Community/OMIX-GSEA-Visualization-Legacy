# Changelog

## Unreleased

- Discover one unambiguous GSEA Filters result and DEG Analysis table across
  workflow-generated data mounts; report matching paths when inputs conflict.
- Permit ES and ES+RNK workflow plots to use one unambiguous
  `DEG_Analysis.csv` without `Sample_Metadata.csv`. Leading-edge heatmaps
  continue to require the matched DEG/metadata pair and now report that
  requirement explicitly.
- Align every public and advanced App Panel control with the completed
  canonical OMIX interface, including canonical names, choices, order, and
  defaults.
- Remove the unused divergent `code/GSEA_Visualization_Local_v1.R` copy so the
  managed canonical export is the sole active scientific implementation.
- Make the three dataset-backed workflow inputs deterministic, remove the
  duplicate historical DEG attachment, and document explicit DEG/metadata
  override precedence.
- Record canonical file and schema hashes, tagged runtime provenance, pending
  external validation gates, and adapter contract tests.
