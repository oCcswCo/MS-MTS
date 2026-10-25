function [totalVolume, bifurcations] = analyze_tree(node, widthMatrix, params)
% ANALYZE_TREE Recursively analyzes vascular tree to compute volumes and extract bifurcation information.
%
% Inputs:
%   node         - Current node of the vascular tree (struct).
%   widthMatrix  - Matrix of half-width values at skeleton points.
%   params       - Parameter dictionary, must contain .num_guide field.
%
% Outputs:
%   totalVolume  - Total volume of the vascular tree (scalar).
%   bifurcations - Struct array, each element describes a bifurcation point with fields:
%                  .junctionCoord : Coordinates of bifurcation point [row, col]
%                  .radius        : Radius at the bifurcation point
%                  .probBranch1   : Probability of entering main branch (branch 1)
%                  .guideMain     : Upstream guide point on main branch [row, col]
%                  .guideBranch1  : Downstream guide point on branch 1 [row, col]
%                  .guideBranch2  : Downstream guide point on branch 2 [row, col]

    % Determine node type
    if strcmp(node.type, 'bifurcation')
        % Bifurcation node: contains main track, two children, and junction coordinates
        mainTrack = node.track;
        child1 = node.children{1};
        child2 = node.children{2};
        junctionCoord = node.junctionCoord;
        
        % Recursively compute volumes and bifurcation info for subtrees
        [vol1, bif1] = analyze_tree(child1, widthMatrix, params);
        [vol2, bif2] = analyze_tree(child2, widthMatrix, params);
        
        % Compute volume of current main branch
        volMain = compute_branch_volume(mainTrack, widthMatrix);
        totalVolume = volMain + vol1 + vol2;
        
        % Radius at the bifurcation point
        rJunction = widthMatrix(junctionCoord(1), junctionCoord(2));
        
        % Probability of entering branch 1 (proportional to volume)
        probBranch1 = vol1 / (vol1 + vol2);
        
        % Select guide points (used for direction determination in bifurcation zone)
        % Upstream guide point on main branch: distance params.num_guide backwards
        distUpstream = min(params.num_guide, size(mainTrack, 1));
        guideMain = mainTrack(end - distUpstream + 1, :);
        
        % Downstream guide points on child branches: distance params.num_guide forwards
        distDown1 = min(params.num_guide, size(child1.track, 1));
        distDown2 = min(params.num_guide, size(child2.track, 1));
        guideBranch1 = child1.track(distDown1, :);
        guideBranch2 = child2.track(distDown2, :);
        
        % Construct current bifurcation info struct
        currentBif = struct(...
            'junctionCoord', junctionCoord, ...
            'radius', rJunction, ...
            'probBranch1', probBranch1, ...
            'guideMain', guideMain, ...
            'guideBranch1', guideBranch1, ...
            'guideBranch2', guideBranch2);
        
        % Concatenate all bifurcation info
        bifurcations = [currentBif; bif1; bif2];
        
    else
        % Leaf node: contains only a branch track
        branchTrack = node.track;
        totalVolume = compute_branch_volume(branchTrack, widthMatrix);
        bifurcations = [];
    end
end

function vol = compute_branch_volume(track, widthMatrix)
% COMPUTE_BRANCH_VOLUME Approximates volume of a single branch (mean radius squared * length).
    L = size(track, 1);
    r_sum = 0;
    for i = 1:L
        r_sum = r_sum + widthMatrix(track(i,1), track(i,2));
    end
    r_avg = r_sum / L;
    vol = r_avg^2 * L;
end
