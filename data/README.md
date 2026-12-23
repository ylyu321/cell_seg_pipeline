# Input image

This repository includes the MATLAB metadata sidecar. Obtain the matching [TIFF from somite_test](https://github.com/ylyu321/somite_test/blob/main/data/somite_context_t0.tif) using the Git LFS download option. Place the actual image at `data/somite_context_t0.tif` in this repository. A Git LFS pointer file will fail the size check.

Open the TIFF in Fiji. Expect 1,354,415,862 bytes, 800 x 800 pixels, 529 Z slices and two uint16 channels. Channel 1 is membrane and channel 2 is nuclei. XYZ voxel spacing is 0.176104547, 0.176104547, 0.468569251 micrometers. Python tifffile reads the axes as Z,C,Y,X.

The crop origin is (240, 560, 0) in zero-based CZI XYZ. The five reference nuclei are centered near local X 401, Y 403 and ImageJ slice 398. This is unsegmented tissue including neighboring structures. Keep the source image intact and save masks separately.

SHA-256: d26f6dd079defdd8fbbba5279330ef819a3c9b65318876facfed2ab48e0db38f

## MATLAB metadata

Load the small sidecar alone with `M = load('data/metadata.mat');`. It contains the five nucleus IDs, zero-based CZI centroids and crop origin, one-based local XYZ centers, time, spacing, channel and TIFF information. Access a voxel as (Y,X,Z) in MATLAB.

From the repository root use `S = load_somite_tiff();` to reconstruct the original eight fields in memory. Use `load_somite_tiff('data/somite_context_t0.mat');` to save a local copy if that path is unused. The loader checks file size and page count. The SHA-256 for independent verification is stored in M.tiffSHA256.
