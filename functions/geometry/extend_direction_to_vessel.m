function [directionmap_skeleton, directionmap_center] = extend_direction_to_vessel(vel_field, skeleton, directionmap_original, idx_to_skel)
% EXTEND_DIRECTION_TO_VESSEL Extends direction information from skeleton to the entire vessel region.
%
% Outputs:
%   directionmap_skeleton - Angle along blood flow direction for each vessel pixel (flow direction).
%   directionmap_center   - Angle pointing toward vessel center for each vessel pixel (toward center).

    [row_skel, col_skel] = ind2sub(size(skeleton), idx_to_skel);
    directionmap_skeleton = zeros(size(directionmap_original));
    directionmap_center   = zeros(size(directionmap_original));

    [rows, cols] = size(vel_field);
    for i = 1:rows
        for j = 1:cols
            if skeleton(i, j)
                % Skeleton point itself
                dir_val = directionmap_original(i, j);
                directionmap_skeleton(i, j) = dir_val;
                directionmap_center(i, j)   = dir_val;
            elseif vel_field(i, j) && idx_to_skel(i, j) > 0
                % Non-skeleton vessel pixel
                r_skel = row_skel(i, j);
                c_skel = col_skel(i, j);
                if r_skel > 0 && c_skel > 0
                    directionmap_skeleton(i, j) = directionmap_original(r_skel, c_skel);
                    gx = r_skel - i;
                    gy = c_skel - j;
                    directionmap_center(i, j) = atan2(gy, gx);
                end
            end
        end
    end
end
