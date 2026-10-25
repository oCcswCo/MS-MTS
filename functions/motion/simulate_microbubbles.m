function [MBs_track, MBs_metrix, terminalProbs, collisionFail] = simulate_microbubbles(MBs, route_record, MBs_track, ...
    vel_field, direction_map, radius_map, branching_map, skeleton, idx_to_skel, trackTree, bifurcations, terminalProbs, params)
% SIMULATE_MICROBUBBLES Simulates microbubble motion trajectories in the vascular network.
%
% Inputs:
%   MBs               - Initial microbubble state struct array.
%   route_record      - Path matrix (num_mb × 4), elements 1/2, 0 padded.
%   MBs_track         - Trajectory cell array (stores complete trajectory for each bubble).
%   vel_field         - Velocity field matrix (velocity magnitude in mm/s inside vessels).
%   direction_map     - Flow direction map (radians).
%   radius_map        - Local radius map (pixels).
%   branching_map     - Bifurcation zone map.
%   idx_to_skel       - Nearest skeleton point index map.
%   trackTree         - Vascular tree root node struct.
%   bifurcations      - Bifurcation information struct array.
%   terminalProbs     - Cumulative probability matrix at terminals (updated during run).
%   params            - Parameter dictionary.
%
% Outputs:
%   MBs_track     - Trajectory cell array.
%   MBs_metrix    - Trajectory matrix [x, y, frame, trackID].
%   terminalProbs - Updated terminal cumulative probabilities (last column = hit counts).

    num_mb = params.num_mb;
    num_frame = params.num_frame;
    dt = params.dt;
    dt_sub = dt / params.vel_factor;  % Each inner loop is one physical substep.
    lambda = params.lambda;
    vel_factor = params.vel_factor;
    base_theta = params.base_theta;
    base_sigma = params.base_sigma;
    k_restore = params.k_restore; % Configured over-relaxed boundary rebound.
    if isfield(params, 'lat_speed_fraction'), lat_fraction = params.lat_speed_fraction; else, lat_fraction = 0.01; end
    if isfield(params, 'initial_lat_fraction'), init_lat_fraction = params.initial_lat_fraction; else, init_lat_fraction = 0.10; end
    disttoend = params.disttoend;

    % Available respawn region (non-bifurcation zones)
    ves_avail = branching_map;
    ves_avail(ves_avail > 10) = 1;
    ves_avail = ~ves_avail & logical(vel_field);
    [ves_x, ves_y] = find(ves_avail);
    if isempty(ves_x)
        [ves_x, ves_y] = find(vel_field);  % Fallback
    end

    max_r = max(radius_map(:));
    size_up = size(vel_field);
    num_bifurcations = length(bifurcations);

    % Initialize terminal hit counter
    terminalProbs(:, 4) = 0;
    collisionFail = 0;

    % Initialize output matrix (4 columns: x, y, frame, trackID)
    MBs_metrix = zeros(num_mb * num_frame, 4);
    MBs_metrix(1:num_mb, 1:2) = MBs(:, 1:2);
    MBs_metrix(1:num_mb, 3) = 1;
    MBs_metrix(1:num_mb, 4) = 1:num_mb;

    % Track ID management
    num_track = num_mb;
    track_index = 1:num_track;

    for i = 1:num_mb
        % Current path (1/2 encoding)
        route_i = route_record(i, :);
        record = nnz(route_i) + 1;  % Next record position

        % Descend tree according to path to obtain current node (for endpoint check)
        currentNode = trackTree;
        for j = 1:4
            if route_i(j) == 0, break; end
            currentNode = currentNode.children{route_i(j)};  % 1 or 2
        end

        % State auxiliary variables
        last_branching = NaN;
        last_x_vel = NaN;
        last_y_vel = NaN;
        out_count = 0;
        distend = Inf;


        for frame = 2:num_frame
            new_track = false;
            for time = 1:vel_factor
                x = MBs(i, 1);
                y = MBs(i, 2);
                assert(isfinite(x) && isfinite(y) && round(x)>=1 && round(y)>=1 && ...
                    round(x)<=size_up(1) && round(y)<=size_up(2), ...
                    'MSMTS:InvalidPosition', 'Microbubble position invalid before substep.');
                v = vel_field(round(x), round(y));
                MBs(i, 3) = v;
                numj = MBs(i, 6);
                branching = branching_map(round(x), round(y));

                % ---------- State machine (fully replicates third version logic, only path index mapped to 1/2) ----------
                if MBs(i, 5) == 0
                    if branching > 0
                        if branching <= num_bifurcations
                            % Enter direction decision zone
                            numj = branching;
                            MBs(i, 5) = 1;
                            prob1 = bifurcations(numj).probBranch1;
                            route_choice = 1 + (rand > prob1);  % 1 or 2
                            route_record(i, record) = route_choice; 
                            record = record + 1;
                            route_i = route_record(i, :);
                            % Descend tree
                            currentNode = currentNode.children{route_choice};
                            % Get guide point
                            if route_choice == 1
                                xj = bifurcations(numj).guideBranch1(1);
                                yj = bifurcations(numj).guideBranch1(2);
                            else
                                xj = bifurcations(numj).guideBranch2(1);
                                yj = bifurcations(numj).guideBranch2(2);
                            end
                            MBs(i, 6) = numj;
                        else
                            MBs(i, 5) = 2;
                            if ~isnan(last_branching) && mod(last_branching, 10) ~= mod(branching, 10)
                                % Derive branch choice from tens digit: 10->1, 20->2
                                route_choice = floor(branching/10);  % 11..19 -> 1; 21..29 -> 2
                                route_record(i, record) = route_choice;
                                record = record + 1;
                                route_i = route_record(i, :);
                                currentNode = currentNode.children{route_choice};
                            end
                            last_branching = branching;
                        end
                    end
                elseif MBs(i, 5) == 1
                    % Check if entered correct branch zone
                    if branching > num_bifurcations
                        expected_choice = floor(branching/10);  % 1 or 2
                        if route_i(record-1) == expected_choice
                            MBs(i, 5) = 2;
                            last_branching = branching;
                        end
                        %% Issue
                    elseif branching == 0 % Here is problematic; branching==0 doesn't necessarily mean passed, could be tricky angle returning to main trunk non-selection area
                        % Add a check? Determine which segment the nearest skeleton belongs to; should be straightforward
                        [skel_x, skel_y] = ind2sub(size(vel_field), idx_to_skel(round(x), round(y)));
                        if any(currentNode.track(:,1) == skel_x & currentNode.track(:,2) == skel_y)
                            MBs(i, 5) = 0;
                        end
                    end
                else  % state == 2
                    if branching == 0
                        MBs(i, 5) = 0;
                    elseif branching <= num_bifurcations && mod(last_branching, 10) ~= mod(branching, 10)
                        numj = branching;
                        MBs(i, 5) = 1;
                        prob1 = bifurcations(numj).probBranch1;
                        route_choice = 1 + (rand > prob1);
                        route_record(i, record) = route_choice;
                        record = record + 1;
                        route_i = route_record(i, :);
                        currentNode = currentNode.children{route_choice};
                        if route_choice == 1
                            xj = bifurcations(numj).guideBranch1(1);
                            yj = bifurcations(numj).guideBranch1(2);
                        else
                            xj = bifurcations(numj).guideBranch2(1);
                            yj = bifurcations(numj).guideBranch2(2);
                        end
                        MBs(i, 6) = numj;
                    end
                end

                % ---------- Compute displacement ----------
                if MBs(i, 5) == 1
                    distj = [xj - x, yj - y];
                    distance_to_guide = norm(distj);
                    if distance_to_guide > eps
                        cos_skel = distj(1) / distance_to_guide;
                        sin_skel = distj(2) / distance_to_guide;
                    else
                        theta = direction_map(round(x),round(y));
                        cos_skel = cos(theta); sin_skel = sin(theta);
                    end
                else
                    theta = direction_map(round(x), round(y));
                    cos_skel = cos(theta);
                    sin_skel = sin(theta);
                end

                % Lateral diffusion
                max_lat_speed = lat_fraction * MBs(i, 3);
                r = radius_map(round(x), round(y));
                sigma = base_sigma * (r / max_r);
                theta_lat = base_theta * (max_r / max(r, eps));
                v_lat = MBs(i, 4);
                v_lat = v_lat + theta_lat * (-v_lat) * dt_sub + sigma * sqrt(dt_sub) * randn;
                MBs(i, 4) = max(-max_lat_speed, min(max_lat_speed, v_lat));
                cos_lat = -sin_skel;
                sin_lat = cos_skel;

                dx = (cos_skel * MBs(i, 3) + cos_lat * MBs(i, 4)) * dt_sub / lambda;
                dy = (sin_skel * MBs(i, 3) + sin_lat * MBs(i, 4)) * dt_sub / lambda;

                new_x = x + dx;
                new_y = y + dy;


                % Boundary and collision
                if round(new_x) > 1 && round(new_x) < size_up(1) && round(new_y) > 1 && round(new_y) < size_up(2)
                    if vel_field(round(new_x), round(new_y)) > 0
                        MBs(i, 1) = new_x;
                        MBs(i, 2) = new_y;
                    else
                        if is_terminal_node(currentNode)
                            endpoint = get_endpoint(currentNode);
                            distend = sqrt((new_x - endpoint(1))^2 + (new_y - endpoint(2))^2);
                            if distend < disttoend
                                new_track = true;
                                for e = 1:size(terminalProbs, 1)
                                    if isequal(terminalProbs(e, 1:2), endpoint)
                                        terminalProbs(e, 4) = terminalProbs(e, 4) + 1;
                                        break;
                                    end
                                end
                            end
                        end
                        if ~new_track
                            [x_vel, y_vel] = findbouncelocation(new_x,new_y,skeleton,idx_to_skel,vel_field);
                            if last_x_vel == x_vel && last_y_vel == y_vel
                                out_count = out_count + 1;
                                if out_count > 1
                                    new_track = true;
                                    break;
                                end
                            else
                                out_count = 0;
                            end
                            corr = ([x_vel, y_vel] - [new_x, new_y]) * k_restore;
                            new_x1 = new_x + corr(1);
                            new_y1 = new_y + corr(2);
                            if isfinite(new_x1) && isfinite(new_y1) && ...
                                    round(new_x1)>=1 && round(new_x1)<=size_up(1) && ...
                                    round(new_y1)>=1 && round(new_y1)<=size_up(2) && ...
                                    vel_field(round(new_x1), round(new_y1)) > 0
                                MBs(i, 1) = new_x1;
                                MBs(i, 2) = new_y1;
                                MBs(i, 4) = -MBs(i, 4);
                                last_x_vel = x_vel;
                                last_y_vel = y_vel;
                            else
                                collisionFail = collisionFail + 1;
                                new_track = true;
                                break;
                            end
                        end
                    end
                else
                    if is_terminal_node(currentNode)
                        endpoint = get_endpoint(currentNode);
                        distend = sqrt((new_x - endpoint(1))^2 + (new_y - endpoint(2))^2);
                        if distend < disttoend
                            for e = 1:size(terminalProbs, 1)
                                if isequal(terminalProbs(e, 1:2), endpoint)
                                    terminalProbs(e, 4) = terminalProbs(e, 4) + 1;
                                    break;
                                end
                            end
                        end
                    end
                    new_track = true;
                    break;
                end

                if new_track, break; end
            end

            if new_track
                % Respawn microbubble (only in non-bifurcation zones)
                idx_new = randi(length(ves_x));
                MBs(i, 1) = ves_x(idx_new);
                MBs(i, 2) = ves_y(idx_new);
                MBs(i, 3) = vel_field(round(MBs(i,1)), round(MBs(i,2)));
                MBs(i, 4) = (2*rand()-1) * init_lat_fraction * MBs(i, 3);
                nearest_skel = idx_to_skel(round(MBs(i,1)), round(MBs(i,2)));
                [skx, sky] = ind2sub(size_up, nearest_skel);
                [new_route, found] = find_route_in_tree(trackTree, skx, sky, []);
        assert(found && numel(new_route)<=4,'MSMTS:UnsupportedRoute', ...
            'Nearest skeleton point must belong to the tree, with route depth <= 4.');
                while length(new_route) < 4
                    new_route = [new_route, 0];
                end
                route_record(i, :) = new_route(1:4);
                route_i = route_record(i, :);
                record = nnz(route_i) + 1;
                % Reset current node
                currentNode = trackTree;
                for j = 1:4
                    if route_i(j) == 0, break; end
                    currentNode = currentNode.children{route_i(j)};
                end
                MBs(i, 5) = 0;
                MBs(i, 6) = 0;
                num_track = num_track + 1;
                track_index(i) = num_track;
                MBs_track{num_track} = [MBs(i,1), MBs(i,2), norm([MBs(i,3), MBs(i,4)]), frame-1];
                last_branching = NaN;
                last_x_vel = NaN; last_y_vel = NaN; out_count = 0;
            else
                MBs_track{track_index(i)} = [MBs_track{track_index(i)}; MBs(i,1), MBs(i,2), norm([MBs(i,3), MBs(i,4)]), frame-1];
            end

            MBs_metrix(i + (frame-1)*num_mb, :) = [MBs(i,1), MBs(i,2), frame, track_index(i)];
        end

        fprintf('Generated microbubble %d\n', i);
    end
end

function ep = get_endpoint(node)
    if strcmp(node.type, 'branch')
        ep = node.track(end, :);
    else
        ep = node.junctionCoord;
    end
end

function tf = is_terminal_node(node)
    tf = strcmp(node.type, 'branch');
end

function [x_vel, y_vel] = findbouncelocation(new_x,new_y,skeleton,idx_to_skel,vel_field)
    nearest_skel = idx_to_skel(round(new_x), round(new_y));
    [skx, sky] = ind2sub(size(skeleton), nearest_skel);
    N = ceil(2 * hypot(skx-new_x, sky-new_y)) + 1;
    x = round(linspace(new_x, skx, N));
    y = round(linspace(new_y, sky, N));
    valid = x >= 1 & x <= size(vel_field,1) & y >= 1 & y <= size(vel_field,2);
    x = x(valid);
    y = y(valid);
    idx = find(vel_field(sub2ind(size(vel_field), x, y)) > 0, 1, 'first');
    assert(~isempty(idx),'MSMTS:NoBoundaryPoint', ...
        'No vessel pixel found between proposed position and skeleton. Check input geometry.');
    x_vel = x(idx);
    y_vel = y(idx);
end
