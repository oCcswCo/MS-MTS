function structTree = tree_to_struct(cellTree)
% TREE_TO_STRUCT Converts cell-format vascular tree output by make_tree into struct format.
    if length(cellTree) == 4
        % Bifurcation node
        node.type = 'bifurcation';
        node.track = cellTree{1};
        node.children = {tree_to_struct(cellTree{2}), ...
                         tree_to_struct(cellTree{3})};
        node.junctionCoord = cellTree{4};
        structTree = node;
    elseif length(cellTree) == 1
        % Leaf node
        node.type = 'branch';
        node.track = cellTree{1};
        structTree = node;
    else
        error('MSMTS:UnsupportedTopology', ...
            'Expected a binary tree (one leaf entry or four bifurcation entries).');
    end
end
