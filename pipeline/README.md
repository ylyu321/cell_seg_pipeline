# MATLAB somite pipeline

Open the repository root in MATLAB with Image Processing Toolbox. Keep the downloaded TIFF and metadata together in `data/`. The controller calls the Python environment specified in `pipeline_config.m`. Set the `SOMITE_PYTHON` environment variable to the interpreter path to override discovery. The launcher uses a POSIX shell. The tested environment uses Cellpose 4.0.7 with the cpsam model, NumPy, SciPy, scikit-image and tifffile.

## Review a completed test run

```matlab
addpath('visualization')
root = fullfile(pwd,'results','test_v1');
browse_pipeline_cells(root)         % linked XY, XZ, YZ
review_surfaces(root)               % raw and 30-pass display meshes
```

Use the cell browser's second argument to choose labels from step 3, 5, 6 or 7. The default is step 7. Use `review_surfaces(root,ids)` with target IDs from step 8 for a subset. The MATLAB viewer numbers refer to label IDs in that run. They can change after a new segmentation.

## Start a run

For interactive use open [pipeline_sections.m](../pipeline_sections.m) and run sections in order. To run everything from the command window use

```matlab
cfg = pipeline_config('test','test_v1');
root = run_pipeline(cfg);
```

The test preset uses the 256 × 256 × 96 box from large_B. Its five target IDs are resolved by looking up the metadata landmarks in the current watershed. These positions do not establish somite membership. To work on a different test box, set `cfg.box` and set `cfg.pointsXYZ1` to one-based XYZ positions in the repository image, or `[]` for all interior labels above the fragment threshold.

For a padded region use `cfg = pipeline_config('full','roi_v1')` and set `cfg.box = [x0 y0 z0 width height depth]` before starting. The first three numbers are zero-based offsets within the TIFF. Full mode defaults to all interior targets. It requires a chosen box because no reviewed somite boundary is available. Both presets run the same functions. Step 0 always uses the entire TIFF to keep the intensity scale and CLAHE tiles consistent. Cellpose uses additional context where available. Include surrounding tissue in the box and review membership separately. The pipeline processes a box in memory and has not been benchmarked on the entire somite.

## Resume and compare

`run_pipeline(cfg,0:4)` stops after nuclear assignment. `run_pipeline(cfg,5:9)` continues from those saved results. Use a single index for an individual stage. Every step writes config.mat and config.json in its own directory under `results/<name>/`. A successful step is published after it finishes. Failed work directories remain separate. Completed stages are reused when their configuration matches. Choose a fresh name after changing parameters, source files, model weights or implementation. The controller does not fingerprint code or weights.

To reuse only Cellpose predictions in a new run set `cfg.cachedPredictions` to the prior absolute step01 directory before starting. Settings and geometry must match. Leave it empty for fresh inference. The optional `verify_pipeline()` regression test depends on the local experimental outputs under `test/`. It reuses large_B predictions, compares B planes, nuclear seeds and all five label stages, then checks mesh geometry. It verifies reproducibility of these steps, not biological accuracy. The normal workflow has no dependency on `test/`.

## Outputs

| Stage | Primary output | Purpose |
|---|---|---|
| 00 | C1*.tif, settings.mat | B normalization and per-plane CLAHE |
| 01 | XY, XZ, YZ, nuclear/nuclei.mat | Cellpose-SAM 2D masks and padded 3D nuclei |
| 02 | labels.mat | Three-view fusion with bracket repair |
| 03 | labels.mat, changes.csv | Fragment merging and gap filling |
| 04 | seeds.mat, cell_review.csv, merged_gaps_* | Seed membership and nuclear matching |
| 05 | labels.mat | Membrane watershed at eligible interfaces |
| 06 | labels.mat | R3 labels and selected target IDs |
| 07 | labels.mat, candidates.csv, contacts.csv | Trimmed candidate labels and changed contact areas in µm² |
| 08 | meshes.mat, meshes.csv | Raw and smoothed target meshes, with volume and displacement checks |
| 09 | cells.csv, lost_contacts.csv, review.png | Label checks, nuclear flags and three-plane overlays |

Labels use native Y,X,Z order with zero background and positive uint32 IDs. Configurations record source CZI XYZ origins, spacing in µm, t = 0 and channels 0 and 1. Surface coordinates are XYZ in µm relative to the first ROI voxel center. Use native labels for measurement and keep display smoothing separate. In cells.csv, voxels and volumeUm3 describe step 3. finalVolumeUm3 describes step 7. Review edge labels, nuclear conflicts and lost contacts before interpreting measurements. A lost one-face contact is ambiguous even when the surface looks cleaner.
