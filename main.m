% main.m - Main script for Microvascular Shape-based Microbubble Trajectory Simulator
% Author: Shaowei Chen
% Description: Reconstructs vascular tree from skeleton data, computes flow field and branch probabilities, and simulates microbubble trajectories.

clear; clc; close all;

%% ==================== Step 1: Parameter setup ====================
% Data file paths
project_root = fileparts(mfilename('fullpath'));
addpath(project_root);
% Register functional modules relative to this script, not the working folder.
addpath(fullfile(project_root, 'functions', 'geometry'), ...
        fullfile(project_root, 'functions', 'motion'), ...
        fullfile(project_root, 'functions', 'observation'), ...
        fullfile(project_root, 'functions', 'composite'), ...
        fullfile(project_root, 'functions', 'output'));
data_root = fullfile(project_root,'map');
skeleton_files = {fullfile(data_root, 'skeleton1.mat'), ...
                  fullfile(data_root, 'skeleton2.mat'), ...
                  fullfile(data_root, 'skeleton3.mat')};
vel_files = {fullfile(data_root, 'vel1.mat'), ...
             fullfile(data_root, 'vel2.mat'), ...
             fullfile(data_root, 'vel3.mat')};

% Select frame index to process
% Select the source map, motion seed, bubble count and frame count below.
frame_idx = 1;                 % 1=map1, 2=map2, 3=map3
params.motion_seed = 101;      % 101, 202, 303
params.num_mb = 30;              % Number of microbubbles
params.num_frame = 300;           % Number of simulation frames

% Organize outputs by source map, bubble count and motion seed.
params.output_dir = fullfile( ...
    fileparts(mfilename('fullpath')), ...
    'results', 'tracking_experiments', ...
    sprintf('map%d', frame_idx), ...
    sprintf('mb%03d', params.num_mb), ...
    sprintf('seed%d', params.motion_seed));

rng(params.motion_seed, 'twister');

% Processing parameters
params.manual_start = true;       % Recommended to use manual selection
params.num_guide = 10;
params.gap = 2*5;
params.disttoend = 10;
params.vel_factor = 4;
params.lambda = 11/3568;          % mm/pixel
params.dt = 0.001;                % Time step (s)

% Simulation parameters
params.base_theta = 120;
params.base_sigma = 4.5;
params.k_restore = 2;  % Original boundary rebound factor.

% Output control parameters
params.save_results = true;           % Whether to save result files
params.save_mat = true;               % Whether to save .mat files
params.save_csv = false;              % Whether to also save CSV format (for external software)
params.save_separate_mat = true;      % Save additional *_ground_truth.mat and *_observations.mat

% Optional localization measurement noise (applied ONLY after motion simulation).
% 0 um: exact coordinates for retained points; out-of-plane may still delete rows.
% Per-axis independent Gaussian SD, in micrometers; GT is never modified.
params.localization_noise_sigma_um = 5;
params.localization_noise_seed = 12345;  % Independent of the trajectory RNG

% Observation dropout: independent probability per GT point (not per trajectory).
params.out_of_plane_probability = 0.1;
params.out_of_plane_seed = 23456;

% Synthetic image parameters. x = row, y = column, as in the motion code.
% Example settings, not calibrated to a particular ultrasound system.
params.generate_ulm_images = false;
params.save_ulm_images = false;
params.psf_sigma_x = [0.030, 0.050];    % mm
params.psf_sigma_y = [0.030, 0.050];
params.psf_sigma_x_range_px = params.psf_sigma_x / params.lambda;
params.psf_sigma_y_range_px = params.psf_sigma_y / params.lambda;
params.psf_amplitude_range = [0.8, 1.2]; % Peak amplitude, not integrated energy
params.psf_sigma_step_fraction = 0.02; % SD as a fraction of configured range
params.psf_amplitude_step_fraction = 0.02;
params.psf_seed = 34567;
params.image_noise_seed = 45678;
params.image_snr_db = 20; % Sequence mean-square signal / noise power; Inf = no noise
params.psf_truncate_sigma = 4;

% Image preview and video. Playback fps does not alter params.dt.
params.plot_ulm_image = false;
params.ulm_preview_frame = 1;
params.save_ulm_video = false;
params.video_start_frame = 1;
params.video_num_frames = 300; % Inf = all remaining consecutive frames
params.video_fps = 30;
params.plot_vessel_gray = 0.18;  % Vessel brightness: 0 = black, 1 = white.
params.plot_max_tracks = 10;     % Plot the first available trajectory cells.

params.output_prefix = 'sim'; % Existing outputs receive _001, _002, ...; no timestamps

% Visualization control parameters
params.plot_trajectories = true;      % Whether to plot trajectory overlay
params.plot_raw_tracks = false;       % Whether to plot raw tracks (all points)
params.plot_sample_tracks = true;     % Whether to plot sampled tracks (spaced points)
params.save_figures = true;           % Whether to save figure files
params.figure_format = 'png';         % Image format ('png', 'fig', 'eps')
params.show_figures = false;          % Whether to display figures on screen (can turn off for batch processing)

%% ==================== Step 2: Data loading ====================
fprintf('Loading data...\n');
skeleton = load(skeleton_files{frame_idx}).skeleton;
vel_field = load(vel_files{frame_idx}).vel;

%% ==================== Step 3: Skeleton tracing and vascular tree construction ====================
fprintf('Tracing skeleton and building vascular tree...\n');
[totalTracks, trackTree, widthMatrix] = track_skeleton(skeleton, vel_field, params);

%% ==================== Step 4: Compute branch volumes and bifurcation probabilities ====================
fprintf('Computing volumes and bifurcation probabilities...\n');
[totalVolume, bifurcations] = analyze_tree(trackTree, widthMatrix, params);

% Compute cumulative probabilities for each terminal point
terminalProbs = compute_probabilities(trackTree, bifurcations);

%% ==================== Step 5: Generate auxiliary maps ====================
fprintf('Generating flow direction and bifurcation zone maps...\n');
[direction_map, radius_map, branching_map, idx_to_skel] = ...
    build_maps(skeleton, vel_field, totalTracks, trackTree, widthMatrix, bifurcations, params);

%% ==================== Step 6: Initialize microbubbles ====================
fprintf('Initializing microbubble positions...\n');
[MBs, route_record, MBs_track] = init_microbubbles(vel_field, skeleton, idx_to_skel, trackTree, branching_map, params);

%% ==================== Step 7: Run microbubble motion simulation ====================
fprintf('Starting microbubble motion simulation...\n');
[MBs_track, MBs_metrix, terminalProbs, collisionFail] = simulate_microbubbles(MBs, route_record, MBs_track, ...
    vel_field, direction_map, radius_map, branching_map, skeleton, idx_to_skel, trackTree, bifurcations, terminalProbs, params);

%% ==================== Step 8: Generate observations from GT ====================
[ground_truth, observations, localization_noise_metadata, observation_gt_indices, ...
    out_of_plane_mask, observation_tracks] = make_localization_observations(MBs_metrix, params);
observation_data = struct('ground_truth', ground_truth, 'observations', observations, ...
    'localization_noise_metadata', localization_noise_metadata, ...
    'observation_gt_indices', observation_gt_indices, ...
    'out_of_plane_mask', out_of_plane_mask, 'observation_tracks', observation_tracks);

%% ==================== Step 9: Generate optional synthetic ULM images ====================
ulm_images = [];
psf_parameters = [];
ulm_metadata = struct('generated', false);
if params.generate_ulm_images
    [ulm_images, psf_parameters, ulm_metadata] = generate_ulm_images( ...
        ground_truth, observations, observation_gt_indices, size(vel_field), params);
end

%% ==================== Step 10: Save data ====================
output_prefix = make_output_prefix(params);
if params.save_results
    save_results(MBs_metrix, MBs_track, terminalProbs, params, observation_data, ...
        ulm_images, psf_parameters, ulm_metadata, collisionFail, output_prefix);
end

%% ==================== Step 11: Visualize and export video ====================
if params.plot_trajectories
    plot_trajectories(vel_field, skeleton, MBs_track, branching_map, params, ...
        observation_data, output_prefix);
end
visualize_ulm_images(ulm_images, ulm_metadata, params, output_prefix);
