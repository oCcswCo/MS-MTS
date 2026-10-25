function terminalProbs = compute_probabilities(node, bifurcations)
% COMPUTE_PROBABILITIES Computes cumulative arrival probability for each terminal point.
%
% Inputs:
%   node         - Root node of the vascular tree (struct).
%   bifurcations - Struct array of bifurcation information returned by analyze_tree.
%
% Output:
%   terminalProbs - N×3 matrix, each row: [row, col, probability]
%                   where (row, col) are terminal point coordinates, probability is cumulative.

    % Use nested function for recursive accumulation
    terminalProbs = [];
    bifIdx = 1;
    accumulate(node, 1.0);
    
    function accumulate(currNode, currentProb)
        if strcmp(currNode.type, 'bifurcation')
            probBranch1 = bifurcations(bifIdx).probBranch1;
            bifIdx = bifIdx + 1;  % Advance to next bifurcation
            accumulate(currNode.children{1}, currentProb * probBranch1);
            accumulate(currNode.children{2}, currentProb * (1 - probBranch1));
        else
            endpoint = currNode.track(end, :);
            terminalProbs = [terminalProbs; endpoint, currentProb];
        end
    end
end
