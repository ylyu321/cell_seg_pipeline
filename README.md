# Cell segmentation pipeline

Segment individual cells in a two-channel 3D somite image at **t = 0**. MATLAB runs ten stages, calls Python for Cellpose-SAM and boundary refinement, and provides linked slice and surface viewers.

**Start with the five-landmark test.** It processes a 256 × 256 × 96 voxel box and selects five cells for detailed refinement and mesh review. A whole-somite boundary has yet to be established. The five landmarks locate the experiment and do not establish which somite each cell belongs to.

[Setup and image metadata](data/README.md) · [Stage outputs and settings](pipeline/README.md) · [Contributor instructions](AGENTS.md)

## Set up a fresh clone

Use MATLAB with Image Processing Toolbox and a POSIX shell. Development used macOS, Python 3.10 and Cellpose 4.0.7. The first inference run needs access to the Cellpose-SAM `cpsam` weights.

```sh
git clone https://github.com/ylyu321/cell_seg_pipeline.git
cd cell_seg_pipeline
python3.10 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
```

Download the [matching TIFF from somite_test](https://github.com/ylyu321/somite_test/blob/main/data/somite_context_t0.tif) and place it beside the included [metadata.mat](data/metadata.mat) as `data/somite_context_t0.tif`. The [image guide](data/README.md) includes the checksum and axis conventions. The raw CZI is optional.

Open the repository root in MATLAB. Set the interpreter **before** creating the configuration. If you use an existing environment, substitute its Python executable.

```matlab
setenv('SOMITE_PYTHON',fullfile(pwd,'.venv','bin','python'))
M = load('data/metadata.mat');
d = dir(fullfile('data',M.tiffFile));
assert(isscalar(d) && d.bytes == M.tiffBytes,'Missing or incomplete TIFF')
cfg = pipeline_config('test','test_v1');
disp(cfg.python)
```

## Run and inspect the test

Run the following in the same MATLAB session, or open [pipeline_sections.m](pipeline_sections.m) to execute one section at a time.

```matlab
root = run_pipeline(cfg);
browse_pipeline_cells(root)   % linked XY, XZ and YZ views
review_surfaces(root)         % raw and smoothed target meshes
```

The controller writes to `results/test_v1/`. To reopen a completed run in a new session, use the following commands.

```matlab
addpath('visualization')
root = fullfile(pwd,'results','test_v1');
browse_pipeline_cells(root,6)   % before protrusion removal
browse_pipeline_cells(root,7)   % after protrusion removal
review_surfaces(root)
```

Inspect the original membrane and nuclear channels in all three planes. Start with `step09/review.png`, then check the flags in `step09/cells.csv` and the contact changes in `step09/lost_contacts.csv`. In the five-cell trial, trimming removed one voxel face between cells 2 and 5. Whether those cells truly touch remains uncertain.

## How the pipeline works

| Step | Operation | Default behavior |
|---|---|---|
| 00 | Membrane preprocessing B | Global 0.5–99.5 percentile scaling and per-XY-plane CLAHE |
| 01 | Cellpose-SAM | Independent XY, XZ and YZ masks with flow 0.8, cell probability −2 and default diameter. Separate 3D nuclear inference |
| 02 | Three-view fusion | Equal-weight foreground voting, single-plane gap repair and distance-based watershed |
| 03 | Fragment cleanup | Merge eligible fragments up to 4 µm³ and fill eligible enclosed gaps up to 0.6 µm³ |
| 04 | Nuclear assignment | Match cells to nuclei using 1 µm radius centroid seeds and overlap checks |
| 05 | Constrained watershed | Adjust eligible shared boundaries within a 1.5 µm band |
| 06 | Membrane regularization (R3) | Three passes with membrane evidence and a 0.99% per-label volume budget |
| 07 | Protrusion removal | Reassign thin extensions to neighbors and record changes in contact area |
| 08 | Display smoothing | Save raw meshes and 30-pass volume-preserving smoothed meshes |
| 09 | Quality control | Check connectivity, nuclear locks, volumes, crop edges and lost contacts |

**For measurements**, retain both `step06/labels.mat` and `step07/labels.mat`. The latter contains candidate trimmed labels. In `step09/cells.csv`, use `finalVolumeUm3` for step 7 volumes. The `volumeUm3` column describes step 3. Step 8 meshes are for display. Validate any surface area or curvature measurements separately.

## Resume or run another region

[run_pipeline.m](run_pipeline.m) accepts a stage number or an increasing list. For example, run `run_pipeline(cfg,0:4)` and later `run_pipeline(cfg,5:9)` with the same configuration. Completed stages are reused when settings match. Use a fresh run name after changing settings, source data, code or model weights. See the [pipeline guide](pipeline/README.md) for prediction reuse and the output layout.

[pipeline_config.m](pipeline_config.m) defines both presets. For a larger region, start with `cfg = pipeline_config('full','roi_v1')` and set `cfg.box` before running. Use the order `[x0 y0 z0 width height depth]`, with zero-based offsets in the repository TIFF. Include neighboring tissue. Full mode selects interior labels above the fragment threshold. Anatomical membership still needs separate review.

The box is processed in memory. Step 0 uses the entire TIFF in both modes. The full somite has yet to be benchmarked.

## What has been verified

With saved Cellpose predictions, the regression reproduced all 529 preprocessed planes, nuclear seeds and the five label stages exactly. Raw and smoothed meshes agreed within 0.000001 µm. Fresh inference was checked separately on a small box. These checks establish reproducibility of the implementation. Biological accuracy across the somite remains unvalidated.

[verify_pipeline.m](verify_pipeline.m) requires local experimental fixtures excluded from this repository. The standard test run above uses the TIFF and metadata directly.
