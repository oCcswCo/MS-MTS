# MS-MTS

Microvascular Shape-based Microbubble Trajectory Simulator.

MS-MTS generates two-dimensional microbubble motion from a vascular skeleton and a velocity-magnitude map. It provides exact trajectories, perturbed localization observations, and optional synthetic Gaussian-PSF image sequences. Tracking algorithms and tracking-performance experiments are maintained separately and are not included here.

## Requirements

- MATLAB with Image Processing Toolbox.
- Validated with MATLAB R2026a Update 3 and Image Processing Toolbox 26.1. R2020b or later is the intended compatibility target, but other releases have not been runtime-tested.
- No Python or GPU is required. Video export uses MATLAB `VideoWriter` / `VideoReader` with Motion JPEG AVI.

## Quick start

Open this directory in MATLAB. Edit the parameter section of `main.m`, then run:

```matlab
main
```

When prompted, click near the intended vessel inlet. The click snaps to the nearest skeleton endpoint. Set `params.manual_start = false` to choose the endpoint with the largest estimated radius; inspect this choice for your data.

The distributed example defaults to map 1, 30 microbubbles per frame, 300 frames, motion seed 101, 5 µm localization-noise SD per axis and a 0.1 observation-dropout probability. Set both `params.localization_noise_sigma_um` and `params.out_of_plane_probability` to zero for exact localization observations without dropout. Image generation is disabled by default to avoid allocating a large image stack. Trajectory figures and MAT data are saved under `results/tracking_experiments/map1/mb030/seed101/`.

The scripts contain `clear`, so edit their parameter sections instead of assigning a `params` variable before calling them. Existing result prefixes are given numeric suffixes to avoid overwriting earlier results.

## Project layout

The root contains two MATLAB entry scripts. Both automatically add the functional subfolders to the MATLAB path. Input and output paths are resolved relative to the entry script, so no manual `addpath` or `cd` is needed when using the editor Run button.

| Location | Purpose |
| --- | --- |
| `main.m` | Single-structure simulation and settings |
| `main_composite.m` | Composite simulation and settings |
| `functions/geometry/` | Skeleton tracing, vascular trees, branch probabilities and auxiliary maps |
| `functions/motion/` | Microbubble initialization and trajectory simulation |
| `functions/observation/` | Localization observations and synthetic ULM images |
| `functions/composite/` | Composite layout, coordinate transforms and merging |
| `functions/output/` | Data saving, trajectory plotting and image/video export |
| `map/` | Example skeletons and speed maps |
| `results/` | Generated outputs, created automatically |

Keep the complete folder structure when downloading or moving the project. Edit simulation settings in the two entry scripts.

## Input maps

`map/` contains three corresponding pairs:

| File | Variable | Meaning |
| --- | --- | --- |
| `skeleton1.mat` ... `skeleton3.mat` | `skeleton` | Logical, single-pixel vascular skeleton |
| `vel1.mat` ... `vel3.mat` | `vel` | Velocity magnitude in mm/s; zero outside vessels |

Select a pair using `frame_idx` in `main.m`. Arrays must have the same dimensions, and every skeleton pixel must lie inside the positive vessel mask. Coordinates in trajectory arrays are **[row, column]**, in original pixels. `params.lambda` is the physical pitch in **mm/pixel**, not an acoustic wavelength used by the image synthesizer.

The current implementation assumes a rooted binary vascular tree, at most nine bifurcations per source, and at most four branch choices along a route. Loops and arbitrary graph junctions are not supported. The vessel mask is defined by `vel_field > 0`; zero-valued pixels are outside the vessel mask.

## Main parameters

| Parameter | Meaning |
| --- | --- |
| `frame_idx` | Source map: 1, 2 or 3 |
| `params.num_mb` | Number of simultaneously simulated bubbles per frame |
| `params.num_frame` | Number of saved frames |
| `params.motion_seed` | Initialization and motion RNG seed |
| `params.lambda` | Pixel pitch in mm/pixel |
| `params.dt` | Time between saved frames in seconds |
| `params.vel_factor` | Number of motion substeps; each uses `dt / vel_factor` |
| `params.k_restore` | Over-relaxed boundary correction factor; default 2 |
| `params.localization_noise_sigma_um` | Gaussian localization-error SD per axis in micrometres |
| `params.out_of_plane_probability` | Independent deletion probability per GT point |
| `params.localization_noise_seed`, `params.out_of_plane_seed` | Independent observation-model seeds |

Bubble positions are initialized within eligible vessel regions. Terminal exits and failed boundary recovery cause respawning with a **new track ID**, retaining a constant number of bubbles per frame. Respawning is not restricted to the inlet. `exitProbabilities` contains theoretical terminal probabilities and realized terminal-hit counts; random interior initialization and respawning mean those counts are not automatically an inlet-injection probability experiment.

## Observations and synthetic images

Both outputs share exactly the same out-of-plane visibility mask:

1. **Localization observations:** retain visible GT points and add independent zero-mean Gaussian row/column errors. GT is unchanged; noisy coordinates are not clipped to the vessel or image.
2. **Images:** place PSFs at the **original visible GT positions**, sum their contributions within each frame, and add image noise. Localization noise does **not** move the PSFs.

The dropout model is an independent Bernoulli deletion per point. It approximates missing detections/out-of-plane visibility; it does not simulate continuous 3D motion. Observations are generated directly from GT, not estimated by applying a localization algorithm to the synthetic images.

To generate and save images, set these flags in the parameter section:

```matlab
params.generate_ulm_images = true;
params.save_ulm_images = true;
```

PSF widths `psf_sigma_x` and `psf_sigma_y` are specified in mm and converted to pixels by the main script. Internally, `x` denotes row and `y` denotes column. Widths and peak amplitudes evolve per track via bounded random walks, including invisible frames. The resulting images are real Gaussian-PSF intensity surrogates, **not RF/IQ simulations**.

`image_snr_db` specifies sequence-wide mean-square clean signal / noise power, including background pixels. Noise is real, additive, independent Gaussian noise. Negative raw values are retained. `Inf` disables image noise. If the entire clean sequence is zero, noise SD is also zero because this relative-SNR definition cannot set an absolute noise level.

Use `psf_seed` and `image_noise_seed` for reproducibility. With GT, visibility, PSF parameters and seeds fixed, changing localization noise must leave images exactly unchanged.

A single-precision image stack needs approximately `height * width * num_frame * 4` bytes, excluding temporary arrays. Enable image generation only when needed.

## Output schema

| Field | Format |
| --- | --- |
| `ground_truth` / `trackingMatrix` | N-by-4 `[row_px, col_px, frame, trackID]`; frame starts at 1 |
| `observations` | M-by-3 `[row_px, col_px, frame]`; no identity column |
| `observation_gt_indices` | M-by-1 mapping from observation rows to GT rows |
| `out_of_plane_mask` | N-by-1 logical; true means absent |
| `observation_tracks` | M-by-4 observations plus GT identity, for evaluation/plotting only |
| `bubbleTrajectories` | Cell per track; `[row_px, col_px, speed_mm_s, frame0]`; frame starts at 0 |
| `exitProbabilities` | `[terminal_row, terminal_col, theoretical_probability, hit_count]` |
| `psf_parameters` | N-by-3 `[sigma_row_px, sigma_col_px, peak_amplitude]`, aligned to GT rows |
| `ulm_images` | Single-precision `[row, column, frame]` |

Do not supply `observation_gt_indices` or `observation_tracks` identity columns as tracking-algorithm inputs. They are simulation ground truth for evaluation.

`save_results` is the master data-saving switch. `save_mat` saves the combined `sim.mat` and, when `save_separate_mat` is enabled, separate GT/observation MAT files. `save_csv` adds text tables. `save_ulm_images` writes `sim_ulm.mat` in MATLAB v7.3 format independently of `save_mat`. The combined MAT file contains image metadata and PSF parameters, but not the large image stack. A `sim_params.txt` log records parameters.

## Plotting and video

`plot_trajectories` displays GT and observations side by side in one figure, using a uniform gray vessel background on black, without colored bifurcation regions. Each panel includes a title and coordinate labels. Observation gaps are not joined. The figure is saved as `*_trajectories.png` (or the configured `figure_format`).

`plot_vessel_gray` controls vessel brightness from 0 to 1 (default 0.18). `plot_max_tracks` limits the first trajectory cells shown. `plot_raw_tracks = true` marks every point; otherwise `plot_sample_tracks = true` marks every tenth point. Start/end markers are always shown. `save_figures`, `show_figures` and `figure_format` control export and visibility. Composite plotting selects tracks from each component and remaps identities only in the temporary display data. Saved global identities are unchanged.

`plot_ulm_image` previews one frame; `save_ulm_video` exports consecutive frames with a fixed display scale. Video FPS controls playback only and does not change the simulation time step.

## Composite scenes

```matlab
main_composite
```

This entry point simulates three independent copies of each of the three source structures, then transforms and merges their coordinates. Select an inlet once for each source. `num_mb` is **per component**: nine components with 30 bubbles produce 270 points per frame before dropout. `composite_seed` controls component seeds.

`composite_angle`, `composite_flip_lr`, `composite_dx` and `composite_dy` configure the layout. For compatibility with the implementation, **dx shifts rows and dy shifts columns**. Transforms preserve subpixel trajectories; display masks use nearest-neighbor rasterization. The merged OR mask is only a display background. Overlapping structures do not exchange bubbles or create new flow connections.

The layout is checked for clipping before simulation. Outputs also include `*_composite.mat` with component/identity metadata and the display mask. All observation and image conventions above apply to the merged GT.

## License

MIT License. See `LICENSE.txt`. Copyright (c) 2026 Shaowei Chen.
