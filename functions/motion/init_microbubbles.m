function [MBs, route_record, MBs_track] = init_microbubbles(vel_field, skeleton, idx_to_skel, trackTree, branching_map, params)
% INIT_MICROBUBBLES Initializes microbubble positions, states, and paths (only in non-bifurcation zones).
%
% Inputs:
%   vel_field     - Velocity field image (vessel region > 0).
%   skeleton      - Binary skeleton image.
%   idx_to_skel   - Nearest skeleton index map.
%   trackTree     - Root node of vascular tree (struct).
%   branching_map - Bifurcation zone coding map.
%   params        - Parameter dictionary.
%
% Outputs:
%   MBs          - State matrix (num_mb × 6), columns: [x, y, v_ax, v_lat, state, junction_idx].
%   route_record - Path matrix (num_mb × 4), elements 1/2 indicate branch selection, 0 for padding.
%   MBs_track    - Trajectory cell array, each element: [x, y, speed, frame].

    num_mb = params.num_mb;
    if isfield(params, 'initial_lat_fraction'), init_lat_fraction = params.initial_lat_fraction; else, init_lat_fraction = 0.10; end

    % 1. Generate available region (non-bifurcation zones)
    ves_avail = branching_map;
    ves_avail(ves_avail > 10) = 1;
    ves_avail = ~ves_avail & logical(vel_field);
    [ves_x, ves_y] = find(ves_avail);
    if isempty(ves_x)
        error('init_microbubbles: No non-bifurcation region available. Check data.');
    end

    % 2. Randomly select initial positions
    index = randperm(numel(ves_x), num_mb);
    mb_xy = [ves_x(index), ves_y(index)];
    MBs = zeros(num_mb, 6);
    MBs(:, 1:2) = mb_xy;

    % 3. Initialize path record (1/2 encoding)
    route_record = zeros(num_mb, 4);

    % 4. Initialize trajectory cell array
    MBs_track = cell(1, num_mb);

    for i = 1:num_mb
        x = MBs(i, 1);
        y = MBs(i, 2);
        
        % Velocity initialization
        MBs(i, 3) = vel_field(round(x), round(y));
        MBs(i, 4) = (2*rand()-1) * init_lat_fraction * MBs(i, 3);
        
        % Bifurcation state initialization
        branching = branching_map(round(x), round(y));
        if branching == 0
            MBs(i, 5) = 0;
        elseif branching > 10
            MBs(i, 5) = 2;
        else
            MBs(i, 5) = 0;  % Should not be born in direction decision zone, but safe-guard
        end
        MBs(i, 6) = 0;
        
        % Compute path (using function that returns 1/2 encoding)
        nearest_skel = idx_to_skel(round(x), round(y));
        [skx, sky] = ind2sub(size(skeleton), nearest_skel);
        [route_i, found] = find_route_in_tree(trackTree, skx, sky, []);
        assert(found && numel(route_i)<=4,'MSMTS:UnsupportedRoute', ...
            'Nearest skeleton point must belong to the tree, with route depth <= 4.');
        while length(route_i) < 4
            route_i = [route_i, 0];
        end
        route_record(i, :) = route_i(1:4);
        
        % Initial trajectory record (frame number 0)
        MBs_track{i} = [x, y, norm([MBs(i,3), MBs(i,4)]), 0];
    end
end
