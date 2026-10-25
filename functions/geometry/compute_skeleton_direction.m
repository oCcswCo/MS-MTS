function directionmap_original = compute_skeleton_direction(skeleton, totalTracks, gap)
% COMPUTE_SKELETON_DIRECTION Computes direction angles (along blood flow) for skeleton points based on branch trajectories.
%
% Inputs:
%   skeleton    - Binary skeleton image.
%   totalTracks - Cell array of branch trajectories, each a [row, col] matrix.
%   gap         - Interval used for gradient calculation (gap = 2 * halfgap).
%
% Output:
%   directionmap_original - Same size as skeleton; contains direction angles (radians) at skeleton points, zero elsewhere.

    directionmap_original = zeros(size(skeleton));
    halfgap = gap / 2;

    for i = 1:length(totalTracks)
        tracks = totalTracks{i};
        row = tracks(:, 1);
        col = tracks(:, 2);

        % Skip single-point branches (rarely occur)
        if isscalar(row)
            continue;
        end

        L = length(row);
        if L > gap + 1
            % Branch long enough: use large interval for gradient
            Gx = row(gap+1:end) - row(1:end-gap);
            Gy = col(gap+1:end) - col(1:end-gap);
            direction = atan2(Gy, Gx);

            linear_idx = sub2ind(size(skeleton), row, col);
            directionmap_original(linear_idx(halfgap+1:end-halfgap)) = direction;
            directionmap_original(linear_idx(1:halfgap)) = direction(1);
            directionmap_original(linear_idx(end-halfgap+1:end)) = direction(end);
        else
            % Branch too short: use adjacent differences
            Gx = row(2:end) - row(1:end-1);
            Gy = col(2:end) - col(1:end-1);
            direction = atan2(Gy, Gx);

            linear_idx = sub2ind(size(skeleton), row, col);
            directionmap_original(linear_idx(1:end-1)) = direction;
            directionmap_original(linear_idx(end)) = direction(end);
        end
    end
end
