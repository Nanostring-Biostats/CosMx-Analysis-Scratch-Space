# HierAnnot change log

## 0.8.55

- Released Dec 11th, 2026
- The default control gene selection has changed (`control_sampling="all_in_bin"`, `control_aggregation="median"`): Each marker is now compared with every control gene in its expression bin, summarised by the median. 
- A floor on each program's MAD stops programs with few markers from winning on a tiny spread (`robust_scale_floor_fraction=1.0`).
- The built-in hierarchy for `immune_core` is optimized with CosMx RNA data. 
    - B cell lineage: `IGKC` added to `B cell` parent node, with a new `Naive/memory B` sibling next to `Plasma cell`.
    - neutrophil markers: reworked so S100A8/9 no longer pull `Monocyte` into `Neutrophil`.
    - Refined `Dendritic cell` and `CD4 T` nodes.
- The built-in hierarhcies for pancreas endocrine and tonsil squamous epithelial has been refined. 
- The `tissue_origin_screen` used by `detect_tissue_type` is optimized for the CosMx 6k panel: tissue anchors use tissue-specific genes present on the 6k panel instead of generic epithelial genes (EPCAM, KRT8/18/19, KRT7, MUC1, SOX9, TTR), and a new `Mucosal squamous epithelial anchor` recommends `tonsil_tme`. Detection remains limited on 1k panels.

## 0.8.54

- Released Nov 20th, 2026
- Enabled flag immune clusters from the final export labels with `score_immune_export_labels()`

## 0.8.53

- Released June 15th, 2026
- Refined normal hierarchies for selected tissue type: `liver_tme`, `pancreas_tme`, `skin_tme`, `tonsil_tme`.
- Enabled built-ins, parallel scoring and reporting for flat `MaligantProgram` sets.
- Enabled automatic tissue type detection via `detect_tissue_type()` function and special `tissue_origin_screen` shallow built-in hierarchy. 

## 0.7.55 

- Released April 30th, 2026
- Initial release.