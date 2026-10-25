function [totalTracks, trackTree, widthMatrix] = track_skeleton(skeleton, vel_field, params)
% TRACK_SKELETON Traces skeleton and builds tree structure.
%
% Outputs:
%   totalTracks  - Cell array, each element contains coordinate sequence of a branch.
%   trackTree    - Nested cell array describing vascular tree topology.
%   widthMatrix  - Matrix of half-width values at skeleton points.
%   skeleton     - Cleaned skeleton (isolated untracked points removed).

    assert(isequal(size(skeleton),size(vel_field)) && islogical(skeleton), ...
        'Skeleton must be a logical array matching the velocity map.');
    assert(all(isfinite(vel_field(:))) && all(vel_field(:)>=0), ...
        'Velocity map must contain finite nonnegative values.');
    assert(any(skeleton(:)) && all(vel_field(skeleton)>0), ...
        'Skeleton must be nonempty and lie inside the vessel.');
    % The pixel-wise tracer needs one recursion level per skeleton pixel.
    old_limit=get(0,'RecursionLimit');
    restore_limit=onCleanup(@() set(0,'RecursionLimit',old_limit)); %#ok<NASGU>
    set(0,'RecursionLimit',max(old_limit,nnz(skeleton)+100));
    % Compute distance transform and width matrix
    distanceMap = bwdist(~vel_field);
    skeletonDistances = distanceMap(skeleton);
    widthMatrix = zeros(size(vel_field));
    widthMatrix(skeleton) = skeletonDistances;
    
    % Find start point (endpoint with largest radius)
    endpoints = bwmorph(skeleton, 'endpoints');
    [epY, epX] = find(endpoints);
    assert(~isempty(epY),'No skeleton endpoints found; a rooted tree is required.');
    % --- Start point selection method ---
    if isfield(params, 'manual_start') && params.manual_start
        % Manual mode: display image, user clicks approximate location
        figure('Name', 'Select start point region');
        imshow(vel_field, []);
        title('Click near the vessel entrance (will snap to nearest endpoint)');
        [x_click, y_click] = ginput(1);
        close(gcf);
        assert(~isempty(x_click),'No entrance selected. Run again and click an endpoint.');
        
        % Compute Euclidean distance from click to all endpoints
        dists = sqrt((epX - x_click).^2 + (epY - y_click).^2);
        [~, minIdx] = min(dists);
        startPoint = [epY(minIdx), epX(minIdx)];
        fprintf('Manually selected start point: (%.1f, %.1f)\n', startPoint(2), startPoint(1));
    else
        % Automatic mode: choose endpoint with largest radius (original logic)
        widths = widthMatrix(sub2ind(size(skeleton), epY, epX));
        [~, maxIdx] = max(widths);
        startPoint = [epY(maxIdx), epX(maxIdx)];
        fprintf('Automatically selected start point: (%.1f, %.1f)\n', startPoint(2), startPoint(1));
    end
    
    % Find junction points
    junctions = bwmorph(skeleton, 'branchpoints');
    
    % Recursive tracing
    [totalTracks, trackTree_cell, ~] = make_tree(startPoint, [], skeleton, junctions, false(size(skeleton)), {}, {});
    trackTree = tree_to_struct(trackTree_cell);
end
