# KZ-filter-for-TIE

MATLAB code for phase retrieval from a through-focus microscopy TIFF stack
using the transport of intensity equation (TIE).
This program applies a Kolmogorov-Zurbenko (KZ) filter to suppress cloudy
background noise in quantitative phase imaging based on TIE.

This repository is intended to accompany the related microscopy paper. The
repository can be kept private while the manuscript is under review, and made
public after acceptance or publication.

## Contents

- `src/run_tie_phase_retrieval.m`: main MATLAB script.
- `data/example/`: small public example TIFF stacks for reproducible demos.
- `data/raw/` and `data/private/`: local input data directories excluded from
  version control.
- `results/`: generated phase maps, diagnostic images, and TIFF stacks.
- `CITATION.cff`: citation metadata for this software and the related paper.
- `LICENSE`: software license.

## Requirements

- MATLAB R2020b or later is recommended.
- Image Processing Toolbox may be required for TIFF stack and image I/O
  functions such as `tiffreadVolume`, `imwrite`, and `imshow`.

## Example Data

The example TIFF stack included in `data/example/` was converted to 8-bit to
fit within GitHub file-size constraints. The original microscopy data were
acquired and analyzed as 16-bit images. If the original 16-bit TIFF stack is
needed for validation or reuse, please contact the corresponding author.

## Usage

1. Place a through-focus TIFF stack in `data/example/` for a public example, or
   in `data/raw/` for local-only analysis.
2. Open `src/run_tie_phase_retrieval.m`.
3. Set `inputTiffPath` to the TIFF file path. The default expects
   `data/example/example_tie_stack.tif`.
4. Adjust the microscope and reconstruction parameters near the top of the
   script:

```matlab
wavelength = 561e-9;
pixelSize = 212.55 / 512 * 1e-6;
sliceOffset = 2;
sliceSpacing = 0.61e-6;
```

5. Run the script from the repository root.

The script writes output files under `results/` and opens an interactive
z-stack browser. In the browser, the slider changes the displayed z position.
White scale bars are drawn in the lower-right corner of each panel; the scale
label is shown in the upper-left phase panel only.

## Z-slice selection

The following setting controls which focal planes are reconstructed:

```matlab
centerSelectionMode = 'all';  % 'all', 'middle', or 'custom'
customCenterSlices = [];
```

- `all`: reconstructs all valid center slices from `sliceOffset + 1` to
  `numSlices - sliceOffset`.
- `middle`: reconstructs only the middle slice.
- `custom`: reconstructs the slice indices specified by `customCenterSlices`.

## Citation

If you use this code in your research, please cite the related paper and this
software repository. Citation metadata are provided in `CITATION.cff`.

Before release, replace the TODO fields in `CITATION.cff` with the final paper
title, author list, journal, year, DOI, and repository URL.

## License

This software is released under the BSD 3-Clause License. See `LICENSE`.

The citation request above is not an additional license restriction; it is a
scholarly request so that the associated method and implementation can be
properly credited.

## Notes For Private GitHub Release

For initial limited sharing, create the GitHub repository as **Private** and
add only specific collaborators. Before making the repository public, check
that no raw data, generated results, credentials, reviewer-only material, or
unpublished manuscript files are included.
