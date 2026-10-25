% main_composite.m - Nine independent vessel components on one imaging plane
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
data_root = fullfile(project_root, 'map');  % Input maps distributed with the project
skeleton_files = {fullfile(data_root, 'skeleton1.mat'), ...
                  fullfile(data_root, 'skeleton2.mat'), ...
                  fullfile(data_root, 'skeleton3.mat')};
vel_files = {fullfile(data_root, 'vel1.mat'), ...
             fullfile(data_root, 'vel2.mat'), ...
             fullfile(data_root, 'vel3.mat')};

% Processing parameters
params.manual_start = true;       % Recommended to use manual selection
params.num_guide = 10;
params.gap = 2*5;
params.disttoend = 10;
params.vel_factor = 4;
params.lambda = 11/3568;          % mm/pixel
params.dt = 0.001;                % Time step (s)

% Simulation parameters
params.num_mb = 30;              % Number of microbubbles
params.num_frame = 500;           % Number of simulation frames
params.base_theta = 120;
params.base_sigma = 4.5;
params.k_restore = 2;  % Original boundary rebound factor.

% Output control parameters
params.save_results = true;           % Whether to save result files
params.output_dir = fullfile(project_root,'results');        % Output folder (created automatically)
params.save_mat = true;               % Whether to save .mat files
params.save_csv = false;              % Whether to also save CSV format (for external software)
params.save_separate_mat = true;      % Save additional *_ground_truth.mat and *_observations.mat

% Optional localization measurement noise (applied ONLY after motion simulation).
% 0 um: exact coordinates for retained points; out-of-plane may still delete rows.
% Per-axis independent Gaussian SD, in micrometers; GT is never modified.
params.localization_noise_sigma_um = 0.0;
params.localization_noise_seed = 12345;  % Independent of the trajectory RNG

% Observation dropout: independent probability per GT point (not per trajectory).
params.out_of_plane_probability = 0.0;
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
params.plot_max_tracks = 10;
params.output_prefix = 'sim'; % Existing outputs receive _001, _002, ...; no timestamps

% Visualization control parameters
params.plot_trajectories = false;      % Whether to plot trajectory overlay
params.plot_raw_tracks = false;       % Whether to plot raw tracks (all points)
params.plot_sample_tracks = false;     % Whether to plot sampled tracks (spaced points)
params.save_figures = false;           % Whether to save figure files
params.figure_format = 'png';         % Image format ('png', 'fig', 'eps')
params.show_figures = false;          % Whether to display figures on screen (can turn off for batch processing)

% Composite layout: independent flips for each source copy.
% Source 1: [0 0 1]; source 2: [0 1 1]; source 3: [1 0 0].
params.composite_canvas_size = [1000,1000];
params.composite_angle = [5,0,180; -30,-15,180; 15,-10,-130];
params.composite_dx = [130,130,-130; 260,0,-200; 30,140,-370];
params.composite_dy = [-120,50,-70; 220,300,160; 130,-90,250];
params.composite_flip_lr = [0,0,1; 0,1,1; 1,0,0];
params.composite_plot_tracks_per_component = 10;

params.composite_seed = 303;
params.output_dir = fullfile( ...
    project_root, ...
    'results', 'tracking_experiments', ...
    'composite', ...
    sprintf('mb%03d', params.num_mb), ...
    sprintf('seed%d', params.composite_seed));
%% ==================== Step 2: Load sources and preflight layout ====================
vel_fields=cell(3,1); skeletons=cell(3,1); masks=cell(3,1);
for k=1:3
    vel_fields{k}=load(vel_files{k}).vel;
    skeletons{k}=load(skeleton_files{k}).skeleton;
    masks{k}=vel_fields{k}>0;
end
% Checks all transformed foregrounds BEFORE any motion simulation or manual input.
layout=prepare_composite_layout(masks,skeletons,params);
assert(params.composite_seed>=0 && params.composite_seed==floor(params.composite_seed) && ...
    params.composite_seed+numel(layout.components)-1<=2^32-1,'Invalid composite_seed.');
parts=cell(numel(layout.components),1); component_id=0;
for k=1:3
    vel_field=vel_fields{k}; skeleton=skeletons{k};
    fprintf('Preparing source %d of 3 (select its entrance if manual_start=true).\n',k);
    %% ==================== Step 3: Trace source skeleton ====================
    [totalTracks,trackTree,widthMatrix]=track_skeleton(skeleton,vel_field,params);
    %% ==================== Step 4: Source branch probabilities ====================
    [totalVolume,bifurcations]=analyze_tree(trackTree,widthMatrix,params);
    terminal_base=compute_probabilities(trackTree,bifurcations);
    %% ==================== Step 5: Source auxiliary maps ====================
    [direction_map,radius_map,branching_map,idx_to_skel]=build_maps( ...
        skeleton,vel_field,totalTracks,trackTree,widthMatrix,bifurcations,params);
    for j=1:size(params.composite_angle,2)
        component_id=component_id+1;
        seed=params.composite_seed+component_id-1;
        rng(seed,'twister');
        fprintf('Simulating component %d: source %d copy %d, seed %d\n',component_id,k,j,seed);
        %% ==================== Step 6: Independent initialization ====================
        [MBs,route_record,MBs_track]=init_microbubbles( ...
            vel_field,skeleton,idx_to_skel,trackTree,branching_map,params);
        %% ==================== Step 7: Unmodified motion simulation ====================
        [MBs_track,MBs_metrix,terminalProbs,collisionFail]=simulate_microbubbles( ...
            MBs,route_record,MBs_track,vel_field,direction_map,radius_map,branching_map, ...
            skeleton,idx_to_skel,trackTree,bifurcations,terminal_base,params);
        parts{component_id}=struct('MBs_track',{MBs_track},'MBs_metrix',MBs_metrix, ...
            'terminalProbs',terminalProbs,'collisionFail',collisionFail,'seed',seed);
    end
end

%% ==================== Step 7b: Transform and merge all components ====================
[MBs_metrix,MBs_track,terminalProbs,collisionFail,composite_metadata]= ...
    merge_composite_results(parts,layout,params);
% The OR mask is a display background only, NEVER a flow field for simulation.
vel_field=layout.mask; skeleton=layout.skeleton; branching_map=zeros(size(vel_field));
composite_mask=layout.mask; composite_coverage=layout.coverage;
clear parts;
fprintf('Merged %d GT points, %d components, %d points per frame.\n', ...
    size(MBs_metrix,1),composite_metadata.num_components,composite_metadata.num_mb_total);

%% ==================== Step 8: Generate observations from GT ====================
[ground_truth, observations, localization_noise_metadata, observation_gt_indices, ...
    out_of_plane_mask, observation_tracks] = make_localization_observations(MBs_metrix, params);
observation_data = struct('ground_truth', ground_truth, 'observations', observations, ...
    'localization_noise_metadata', localization_noise_metadata, ...
    'observation_gt_indices', observation_gt_indices, ...
    'out_of_plane_mask', out_of_plane_mask, 'observation_tracks', observation_tracks);

composite_metadata.observation_component_id = composite_metadata.gt_component_id(observation_gt_indices);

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
    save([output_prefix,'_composite.mat'],'composite_metadata','composite_mask', ...
        'composite_coverage','skeleton','params','-v7.3');
end

%% ==================== Step 11: Visualize and export video ====================
if params.plot_trajectories
    % Balanced display sampling across components; saved global IDs are unchanged.
    selected=[];
    for k=1:numel(composite_metadata.components)
        range=composite_metadata.components(k).global_id_range;
        selected=[selected,range(1):min(range(2),range(1)+params.composite_plot_tracks_per_component-1)]; %#ok<AGROW>
    end
    display_tracks=MBs_track(selected);
    display_data=observation_data;
    [keep,display_id]=ismember(observation_tracks(:,4),selected);
    display_data.observation_tracks=observation_tracks(keep,:);
    display_data.observation_tracks(:,4)=display_id(keep);
    display_params=params; display_params.plot_max_tracks=numel(selected);
    plot_trajectories(vel_field,skeleton,display_tracks,branching_map,display_params, ...
        display_data,output_prefix);
end
visualize_ulm_images(ulm_images, ulm_metadata, params, output_prefix);
