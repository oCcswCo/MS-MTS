function [totalTracks, trackTree, visited] = make_tree(currentPoint, currentTrack, ...
                                                      skeleton, junctions, ...
                                                      visited, totalTracks, trackTree)
% MAKE_TREE Recursively traces skeleton and builds vascular tree topology.
%
% Inputs:
%   currentPoint - [row, col] coordinates of the current point being processed.
%   currentTrack - List of points in the current branch being traced, format [row1, col1; row2, col2; ...].
%   skeleton     - Binary skeleton image (logical matrix).
%   junctions    - Binary image of junction points, same size as skeleton.
%   visited      - Logical matrix marking visited skeleton points.
%   totalTracks  - Cell array collecting trajectory point lists of all complete branches.
%   trackTree    - Cell array representing the vascular tree rooted at the current point:
%                  If leaf branch: a single element containing the branch's point list.
%                  If bifurcation: 4 elements:
%                     {1} Main branch point list
%                     {2} Subtree of child branch 1 (cell)
%                     {3} Subtree of child branch 2 (cell)
%                     {4} Bifurcation point coordinates [row, col]
%
% Outputs:
%   totalTracks  - Updated collection of all branch trajectories.
%   trackTree    - Updated vascular tree structure.
%   visited      - Updated visited marker matrix.

    %% Initialization
    [nRows, nCols] = size(skeleton);
    
    % Add current point to current branch trajectory
    currentTrack = [currentTrack; currentPoint];
    visited(currentPoint(1), currentPoint(2)) = true;
    
    %% Get 8-neighborhood coordinates and filter out-of-bounds points
    neighborOffsets = [-1, -1; -1, 0; -1, 1;
                        0, -1;        0, 1;
                        1, -1;  1, 0;  1, 1];
    neighbors = currentPoint + neighborOffsets;
    
    % Keep only neighbors within image bounds
    inBounds = neighbors(:,1) >= 1 & neighbors(:,1) <= nRows & ...
               neighbors(:,2) >= 1 & neighbors(:,2) <= nCols;
    validNeighbors = neighbors(inBounds, :);
    
    % Convert to linear indices for convenience
    neighborIndices = sub2ind([nRows, nCols], validNeighbors(:,1), validNeighbors(:,2));
    
    %% Determine if current point is a bifurcation point
    % Bifurcation condition: >2 skeleton neighbors and current point marked as a junction
    skeletonNeighborCount = sum(skeleton(neighborIndices));
    visitedNeighborCount = sum(visited(neighborIndices));
    
    isJunctionCandidate = (skeletonNeighborCount > 2) && (visitedNeighborCount == 1);
    if isJunctionCandidate && junctions(currentPoint(1), currentPoint(2))
        % Current point is a junction in the junctions image
        % End current main branch and prepare for branch handling
        totalTracks{end+1} = currentTrack;
        trackTree{end+1} = currentTrack;
        junctionFlag = true;
    elseif isJunctionCandidate && ~junctions(currentPoint(1), currentPoint(2))
        % Current point is not directly a junction but adjacent to one (common due to thinning artifacts)
        % Attempt to find adjacent junction and jump to it
        neighborJunctionMask = false(size(junctions));
        neighborJunctionMask(neighborIndices) = true;
        [adjRow, adjCol] = find(junctions & neighborJunctionMask);
        
        unvisited = ~visited(sub2ind(size(visited),adjRow,adjCol));
        adjRow = adjRow(unvisited); adjCol = adjCol(unvisited);
        if ~isempty(adjRow)
            adjRow = adjRow(1); adjCol = adjCol(1);
            % Unvisited adjacent junction exists; jump to it and continue current branch
            [totalTracks, trackTree, visited] = make_tree([adjRow, adjCol], ...
                currentTrack, skeleton, junctions, visited, totalTracks, trackTree);
            return;
        else
            % Adjacent junction already visited; treat as normal skeleton point
            junctionFlag = false;
        end
    else
        junctionFlag = false;
    end
    
    %% Traverse unvisited skeleton points in 8-neighborhood
    foundNext = false;
    for k = 1:size(validNeighbors, 1)
        nr = validNeighbors(k, 1);
        nc = validNeighbors(k, 2);
        
        if skeleton(nr, nc) && ~visited(nr, nc)
            foundNext = true;
            
            if junctionFlag
                % Current point is a bifurcation: create new branch subtree for each unvisited neighbor
                % Temporarily mark neighbor points and junction area as visited to prevent backtracking in sub-recursion
                localVisited = visited;
                localVisited(neighborIndices) = true;  % Block the junction area
                
                [totalTracks, newSubTree, ~] = make_tree([nr, nc], [], ...
                    skeleton, junctions, localVisited, totalTracks, {});
                
                % Add new subtree to the tree structure
                trackTree{end+1} = newSubTree;
                % Restore visited markers (only points actually traversed remain marked, sibling branches unaffected)
                visited(nr, nc) = true;
            else
                % Normal skeleton point: continue along current branch
                [totalTracks, trackTree, visited] = make_tree([nr, nc], currentTrack, ...
                    skeleton, junctions, visited, totalTracks, trackTree);
            end
        end
    end
    
    %% Post-processing for bifurcation: record bifurcation point coordinates
    if junctionFlag
        trackTree{end+1} = currentPoint;
    end
    
    %% Termination condition for current branch
    if ~foundNext
        % No unvisited neighbors; current branch ends
        totalTracks{end+1} = currentTrack;
        trackTree{end+1} = currentTrack;
    end
end
