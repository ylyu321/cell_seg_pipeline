# Working on cell_seg_pipeline

Read [README.md](README.md) and [the pipeline guide](pipeline/README.md) before changing the workflow. Read [the image guide](data/README.md) before editing input handling or coordinate transforms.

## Scope and code ownership

- The current task is individual cell segmentation in the t = 0 somite context crop. The five landmarks are test locations. Their common somite membership and a whole-somite ROI are unconfirmed.
- Keep [run_pipeline.m](run_pipeline.m) as the MATLAB controller. Update [pipeline_sections.m](pipeline_sections.m) alongside it when changing stage order or invocation.
- Keep tunable defaults in [pipeline_config.m](pipeline_config.m). Both presets use the same stage functions. Resolve targets from coordinates or interior labels. Cell IDs are local to a run.
- Put stage entry points in `pipeline/`, MATLAB helpers in `utils/`, Python processing in `python/` and viewers in `visualization/`. Use `utils/pipeline_python.m` to launch the configured interpreter. Python stages consume the stage configuration JSON.
- Keep the standard workflow independent of local experiments and reviewed reference masks. Treat the separate somite_test and 5_cell_test projects as read-only references unless the user requests changes there.

## Data and coordinates

- Check `data/metadata.mat` and the actual TIFF before extraction. Check byte count, page order, channel identity, time, spacing and origin. A Git LFS pointer is insufficient. Use `load_somite_tiff.m` for MATLAB input.
- The repository TIFF covers 800 × 800 × 529 voxels in XYZ. Its zero-based CZI origin is [240 560 0]. Treat metadata as authoritative. The older 432 × 406 × 233 experiment uses different calibration.
- MATLAB labels use Y,X,Z array order, uint32, background 0 and positive instance IDs. Python reads TIFF axes Z,C,Y,X. The original zero-based channels are 0 for membrane and 1 for nuclei. Transpose labels back to Y,X,Z for MATLAB.
- `cfg.box(1:3)` is the zero-based offset within the repository TIFF. `cfg.pointsXYZ1` holds one-based XYZ coordinates in that TIFF. For a one-based XYZ point in the ROI, compute zero-based CZI XYZ as `M.originXYZ0 + cfg.box(1:3) + pointXYZ1 - 1` using row vectors.
- Keep spacing in XYZ µm in metadata. Reorder it to match array axes for distance calculations. XZ and YZ are reslices of the same acquisition. Map inference rows back to native Z before fusion. Plane-local instance IDs have no cross-plane identity.

## Preserve scientific outputs

- Retain per-stage configuration, acquisition origin, channel indices and physical units. Keep step 6 and step 7 labels separately. Step 8 smoothing must never write back to measurement labels.
- For steps 5–7 check foreground, surviving IDs, face connectivity, crop faces and labels at nuclear and seed voxels. Check volume drift relative to the watershed. R3 preserves adjacency. Trimming can remove tiny contacts, so inspect changed pairs and record losses.
- Inspect XY, XZ and YZ against raw membrane and nuclei. Flag truncation, ambiguous nuclear matches and uncertain contacts. A smoother rendering alone does not establish a better segmentation.
- If adding ROI selection, distinguish the padded processing box from the anatomical membership mask. Keep neighboring cells available during reconstruction. Document how coordinates and ROI revisions are saved.

## Run and verify changes

1. Start from the repository root. Set `SOMITE_PYTHON` before calling `pipeline_config`. Check MATLAB Image Processing Toolbox, the Python dependencies and access to cpsam weights when running inference.
2. Use a fresh run name when changing code, parameters, data or weights. The controller checks saved configuration but does not fingerprint code or model weights. Keep failed work directories separate from completed stages.
3. With the TIFF available, use `cfg = pipeline_config('test','check_v1')` and `root = run_pipeline(cfg)`. Pick an unused name for each new experiment. Review `step09/cells.csv`, `lost_contacts.csv` and `review.png`. Use `browse_pipeline_cells(root,6)` and `browse_pipeline_cells(root,7)` to inspect pre- and post-trim labels.
4. For exact regression, [verify_pipeline.m](verify_pipeline.m) expects `test/B_XY_toolbox/` and `test/runs/large_B/` with the original predictions, labels, seeds and meshes. It uses the fixed run name `regression_v2`. Ensure it is testing newly computed outputs when verifying edits. Preserve prior runs. A cached regression does not exercise new Cellpose inference.
5. When fixtures or images are missing, run available checks and state what remains unverified. Report the run name, stages executed, cached inputs, observed differences and any uncertain contacts. Separate software reproducibility from anatomical validation.

## Repository hygiene

Keep raw images, local experiments, generated results, model weights, environments, credentials and machine-specific paths out of commits. Preserve the tracked metadata sidecar and input guide. Update the relevant documentation when configuration, stage outputs or coordinate conventions change. Check `git status`, `git diff --cached --check` and staged file sizes before committing.
