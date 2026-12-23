# Cell segmentation pipeline

MATLAB controls ten stages of 3D cell segmentation for the t = 0 somite crop. Python runs Cellpose-SAM, watershed refinement, membrane regularization and protrusion removal. Measurement labels and smoothed display meshes are saved separately.

## Quick start

1. Install MATLAB with Image Processing Toolbox. The Python launcher uses a POSIX shell.
2. In a Python environment, run `python -m pip install -r requirements.txt`. The development environment used Python 3.10. Cellpose needs access to its cpsam weights.
3. Follow the [image setup instructions](data/README.md). The TIFF, trial outputs and experimental fixtures are external to this repository.
4. Open this repository root in MATLAB. Set `SOMITE_PYTHON` to the interpreter path if automatic discovery does not select your environment.

Open [pipeline_sections.m](pipeline_sections.m) to run individual stages or run the test box in one call.

```matlab
cfg = pipeline_config('test','test_v1');
root = run_pipeline(cfg);
browse_pipeline_cells(root);
review_surfaces(root);
```

Adjust settings in [pipeline_config.m](pipeline_config.m). Use a new run name after changing parameters. The [pipeline guide](pipeline/README.md) describes each output, crop coordinates, full ROI mode and the optional local regression check.

## Validation status

The five-landmark regression used saved Cellpose predictions. Recomputed label stages matched the experimental outputs voxel for voxel. Fresh inference was tested separately on a small box. The full somite ROI and biological accuracy remain unvalidated. Inspect uncertain interfaces and lost contacts before measuring cells.
