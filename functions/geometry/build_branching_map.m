function branching_map = build_branching_map(branching_map, node, widthMatrix, bifurcations, idx_to_skel, ves_up)
% BUILD_BRANCHING_MAP Recursively constructs bifurcation zone coding map.
    if strcmp(node.type, 'bifurcation')
        junctionCoord = node.junctionCoord;
        r = widthMatrix(junctionCoord(1), junctionCoord(2));
        
        % Find index of this bifurcation in bifurcations array
        idx_junction = find(arrayfun(@(b) isequal(b.junctionCoord, junctionCoord), bifurcations));
        
        % Mark upstream direction decision zone
        track_main = node.track;
        len_main = min(round(1.2 * r), size(track_main, 1));
        for i = 1:len_main
            point = track_main(end - i + 1, :);
            idx_skel = sub2ind(size(ves_up), point(1), point(2));
            branching_map(idx_to_skel == idx_skel) = idx_junction;
        end
        
        % Mark downstream zone of branch 1
        track1 = node.children{1}.track;
        len1 = min(round(r), size(track1, 1));
        for i = 1:len1
            point = track1(i, :);
            idx_skel = sub2ind(size(ves_up), point(1), point(2));
            branching_map(idx_to_skel == idx_skel) = 10 + idx_junction;
        end
        
        % Mark downstream zone of branch 2
        track2 = node.children{2}.track;
        len2 = min(round(r), size(track2, 1));
        for i = 1:len2
            point = track2(i, :);
            idx_skel = sub2ind(size(ves_up), point(1), point(2));
            branching_map(idx_to_skel == idx_skel) = 20 + idx_junction;
        end
        
        % Recursively process subtrees
        branching_map = build_branching_map(branching_map, node.children{1}, widthMatrix, bifurcations, idx_to_skel, ves_up);
        branching_map = build_branching_map(branching_map, node.children{2}, widthMatrix, bifurcations, idx_to_skel, ves_up);
    end
end
