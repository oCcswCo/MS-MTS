function [direction_map, radius_map, branching_map, idx_to_skel] = build_maps(skeleton, vel_field, totalTracks, trackTree, widthMatrix, bifurcations, params)
% BUILD_MAPS Generates auxiliary maps including direction map, radius map, bifurcation zone coding map, and nearest skeleton index.
%
% Outputs:
%   direction_map  - Flow direction map (radians)
%   radius_map     - Local radius map
%   branching_map  - Bifurcation zone coding map (0=none, 1~N=upstream, 11~N+10=branch1, 21~N+20=branch2)
%   idx_to_skel    - Linear indices of nearest skeleton point for each pixel

    assert(numel(bifurcations)<10,'MSMTS:TooManyBifurcations', ...
        'The current decimal zone encoding supports at most 9 bifurcations per source.');
    %% 1. Compute skeleton direction map
    directionmap_original = compute_skeleton_direction(skeleton, totalTracks, params.gap);

    %% 2. Nearest skeleton indices
    [~, idx_to_skel] = bwdist(skeleton);
    idx_to_skel_temp = idx_to_skel;
    idx_to_skel_temp(~vel_field) = 0;

    %% 3. Radius mapping
    radius_map = zeros(size(vel_field));
    valid_mask = idx_to_skel_temp > 0;
    radius_map(valid_mask) = widthMatrix(idx_to_skel_temp(valid_mask));

    %% 4. Extend direction to entire vessel region
    [direction_map, ~] = extend_direction_to_vessel(vel_field, skeleton, directionmap_original, idx_to_skel);

    %% 5. Generate bifurcation zone coding map (original encoding scheme)
    branching_map = zeros(size(vel_field));
    branching_map = build_branching_map(branching_map, trackTree, widthMatrix, bifurcations, idx_to_skel, vel_field);

end
