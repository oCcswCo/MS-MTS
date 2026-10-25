function [route, found] = find_route_in_tree(node, targetRow, targetCol, currentRoute)
% FIND_ROUTE_IN_TREE Recursively searches for a path containing the target point (targetRow, targetCol) in the struct tree.
%
% Inputs:
%   node         - Current tree node (struct).
%   targetRow    - Target point row coordinate.
%   targetCol    - Target point column coordinate.
%   currentRoute - Current accumulated path vector, elements 1 (child1) or 2 (child2).
%
% Outputs:
%   route - Complete path vector.
%   found - Boolean indicating whether the target was found.

    found = false;
    route = currentRoute;

    % Check if current node's track contains the target point
    track = node.track;
    if any(track(:,1) == targetRow & track(:,2) == targetCol)
        found = true;
        return;
    end

    % If bifurcation node, recursively search subtrees
    if strcmp(node.type, 'bifurcation')
        [route1, found1] = find_route_in_tree(node.children{1}, targetRow, targetCol, [currentRoute, 1]);
        if found1
            route = route1;
            found = true;
            return;
        end
        [route2, found2] = find_route_in_tree(node.children{2}, targetRow, targetCol, [currentRoute, 2]);
        if found2
            route = route2;
            found = true;
            return;
        end
    end
end
