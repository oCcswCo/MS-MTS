function [ground_truth, observations, localization_noise_metadata, observation_gt_indices, out_of_plane_mask, observation_tracks] = make_localization_observations(trackingMatrix, params)
% MAKE_LOCALIZATION_OBSERVATIONS Create localization observations from simulation GT.
%
% This is a measurement model, NOT a change to microbubble motion:
%   ground_truth  : N-by-4 [row_px, col_px, frame, trackID], exact simulation output.
%   observations  : M-by-3 [row_px, col_px, frame], without ground-truth track IDs.
%   observation_gt_indices maps each observed row to the unchanged GT.
%   Dropout is independent per GT row; frame numbers and track IDs are preserved.
%
% For independent localization uncertainty of sigma_loc_um in each axis:
%   observed_position_px = true_position_px + randn(1,2) * sigma_loc_um/(1000*lambda)
% where params.lambda is the map pitch in millimetres per pixel.
%
% Parameters (both optional for older callers):
%   params.localization_noise_sigma_um  default 0
%   params.localization_noise_seed      default 12345
%   params.out_of_plane_probability     default 0
%   params.out_of_plane_seed            default 23456
%
% The local RNG is restored after sampling. In particular, sigma=0 consumes
% no random numbers, so adding this function does not alter simulation RNG.
% No clipping to vessel bounds is applied: observed points may lie outside
% the vessel, unlike the true motion positions.

    if ~isnumeric(trackingMatrix) || ~isreal(trackingMatrix) || ...
            size(trackingMatrix, 2) ~= 4 || any(~isfinite(trackingMatrix(:)))
        error('make_localization_observations:InvalidGT', ...
            'trackingMatrix must be a finite, real N-by-4 array [row,col,frame,trackID].');
    end
    if ~isstruct(params) || ~isscalar(params) || ~isfield(params, 'lambda') || ...
            ~isnumeric(params.lambda) || ~isscalar(params.lambda) || ...
            ~isreal(params.lambda) || ~isfinite(params.lambda) || params.lambda <= 0
        error('make_localization_observations:InvalidPitch', ...
            'params.lambda must be a finite positive scalar in mm/pixel.');
    end
    if isfield(params, 'localization_noise_sigma_um')
        sigma_um = params.localization_noise_sigma_um;
    else
        sigma_um = 0;
    end
    if ~isnumeric(sigma_um) || ~isscalar(sigma_um) || ...
            ~isreal(sigma_um) || ~isfinite(sigma_um) || sigma_um < 0
        error('make_localization_observations:InvalidSigma', ...
            'localization_noise_sigma_um must be a finite nonnegative scalar in um.');
    end
    if isfield(params, 'localization_noise_seed')
        noise_seed = params.localization_noise_seed;
    else
        noise_seed = 12345;
    end
    if ~isnumeric(noise_seed) || ~isscalar(noise_seed) || ~isreal(noise_seed) || ...
            ~isfinite(noise_seed) || noise_seed < 0 || ...
            noise_seed > double(intmax('uint32')) || noise_seed ~= floor(noise_seed)
        error('make_localization_observations:InvalidSeed', ...
            'localization_noise_seed must be an integer in [0, 2^32-1].');
    end

    ground_truth = double(trackingMatrix); % Preserve original positions, frame, and identity.
    observations = ground_truth(:, 1:3); % DO NOT expose trackID to the tracker.
    sigma_px = double(sigma_um) / (1000 * double(params.lambda));

    if sigma_um > 0 && ~isempty(observations)
        old_rng_state = rng;
        rng_restore = onCleanup(@() rng(old_rng_state)); %#ok<NASGU>
        rng(double(noise_seed), 'twister');
        observations(:, 1:2) = observations(:, 1:2) + ...
            sigma_px * randn(size(observations, 1), 2);
    end

    probability = get_param(params, 'out_of_plane_probability', 0);
    dropout_seed = get_param(params, 'out_of_plane_seed', 23456);
    validateattributes(probability, {'numeric'}, {'real','finite','scalar','>=',0,'<=',1});
    validateattributes(dropout_seed, {'numeric'}, {'real','finite','scalar','integer','>=',0,'<=',2^32-1});
    out_of_plane_mask = false(size(ground_truth,1),1);
    if probability == 1
        out_of_plane_mask(:) = true;
    elseif probability > 0
        stream = RandStream('mt19937ar', 'Seed', double(dropout_seed));
        out_of_plane_mask = rand(stream,size(ground_truth,1),1) < probability;
    end
    observation_gt_indices = find(~out_of_plane_mask);
    observations = observations(observation_gt_indices,:);
    observation_tracks = [observations, ground_truth(observation_gt_indices,4)];

    if isfield(params, 'dt')
        dt_s = double(params.dt);
    else
        dt_s = NaN;  % Optional for callers of the standalone noise function.
    end

    localization_noise_metadata = struct( ...
        'sigma_um', double(sigma_um), ...
        'sigma_px', sigma_px, ...
        'seed', double(noise_seed), ...
        'mm_per_pixel', double(params.lambda), ...
        'dt_s', dt_s, ...
        'gt_columns', 'row_px,col_px,frame,trackID', ...
        'observation_columns', 'row_px,col_px,frame', ...
        'row_alignment', 'observations(k,:) maps to ground_truth(observation_gt_indices(k),:)', ...
        'out_of_plane_probability', double(probability), 'out_of_plane_seed', double(dropout_seed), ...
        'num_gt', size(ground_truth,1), 'num_observations', size(observations,1), ...
        'dropout_model', 'independent Bernoulli deletion per GT row', ...
        'noise_model', 'independent zero-mean Gaussian noise in row and col; no clipping');
end

function value = get_param(params, name, fallback)
    if isfield(params,name), value = params.(name); else, value = fallback; end
end
