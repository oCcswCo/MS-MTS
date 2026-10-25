function [MBs_metrix,MBs_track,terminalProbs,collisionFail,composite_metadata]=merge_composite_results(parts,layout,params)
% MERGE_COMPOSITE_RESULTS Rigid coordinate transforms, then concatenate identities.
% Global ID = local ID + maximum global ID assigned to all preceding parts.
% No ID/frame ordering constraint. Matrix frame origin=1; cell frame origin=0.
    assert(numel(parts)==numel(layout.components),'Parts/layout mismatch.');
    blocks=cell(numel(parts),1); cells=cell(numel(parts),1); terminals=cell(numel(parts),1);
    point_sources=cell(numel(parts),1); track_maps=cell(numel(parts),1); terminal_sources=cell(numel(parts),1);
    id_offset=0; collisionFail=0; components=layout.components;
    for k=1:numel(parts)
        p=parts{k}; q=components(k); g=double(p.MBs_metrix); tracks=p.MBs_track;
        validateattributes(g,{'numeric'},{'2d','ncols',4,'real','finite'});
        assert(~isempty(g) && all(g(:,4)>=1 & g(:,4)==floor(g(:,4))),'Invalid track IDs.');
        assert(all(g(:,3)>=1 & g(:,3)<=params.num_frame & g(:,3)==floor(g(:,3))),'Invalid frames.');
        assert(size(g,1)==params.num_mb*params.num_frame,'Unexpected component GT count.');
        assert(all(accumarray(g(:,3),1,[params.num_frame,1])==params.num_mb),'Unexpected per-frame count.');
        assert(size(unique(g(:,[4,3]),'rows'),1)==size(g,1),'Duplicate local ID-frame pair.');
        max_id=max(g(:,4)); assert(numel(tracks)==max_id,'Track cell/ID range mismatch.');
        local_ids=unique(g(:,4));
        transformed=g(:,1:2)*q.affine_A+q.affine_b;
        assert(all(transformed(:,1)>=0.5 & transformed(:,1)<=layout.canvas_size(1)+0.5 & ...
            transformed(:,2)>=0.5 & transformed(:,2)<=layout.canvas_size(2)+0.5), ...
            'Composite:TrajectoryOutside','Component %d has GT positions outside the canvas.',k);
        g(:,1:2)=transformed; g(:,4)=g(:,4)+id_offset;
        local_cells=cell(1,max_id); reconstructed=cell(max_id,1);
        for t=1:max_id
            track=tracks{t};
            if isempty(track)
                local_cells{t}=zeros(0,4); reconstructed{t}=zeros(0,4); continue;
            end
            moved=track; moved(:,1:2)=track(:,1:2)*q.affine_A+q.affine_b;
            % Explicit dimension: a one-point track has zero displacements.
            before=sqrt(sum(diff(track(:,1:2),1,1).^2,2)); after=sqrt(sum(diff(moved(:,1:2),1,1).^2,2));
            assert(all(abs(before-after)<1e-8),'Rigid transform changed displacement magnitude.');
            local_cells{t}=moved;
            reconstructed{t}=[moved(:,1:2),moved(:,4)+1,repmat(t+id_offset,size(moved,1),1)];
        end
        reconstructed=sortrows(vertcat(reconstructed{:}),[4,3]); sorted=sortrows(g,[4,3]);
        assert(isequal(size(reconstructed),size(sorted)) && isequal(reconstructed(:,3:4),sorted(:,3:4)), ...
            'Matrix and cell frame/identity records disagree.');
        delta=abs(reconstructed(:,1:2)-sorted(:,1:2));
        assert(all(delta(:)<1e-8),'Transformed matrix/cell coordinates disagree.');
        blocks{k}=g; cells{k}=local_cells;
        point_sources{k}=repmat(k,size(g,1),1);
        track_maps{k}=[local_ids+id_offset,repmat([k,q.source_structure_id,q.copy_id],numel(local_ids),1),local_ids];
        terminal=p.terminalProbs; terminal(:,1:2)=terminal(:,1:2)*q.affine_A+q.affine_b;
        terminals{k}=terminal; terminal_sources{k}=repmat(k,size(terminal,1),1);
        components(k).global_id_offset=id_offset;
        components(k).global_id_range=[id_offset+1,id_offset+max_id];
        components(k).seed=p.seed;
        components(k).collisionFail=p.collisionFail;
        collisionFail=collisionFail+p.collisionFail;
        id_offset=id_offset+max_id;
    end
    [MBs_metrix,order]=sortrows(vertcat(blocks{:}),[3,4]);
    MBs_track=[cells{:}]; terminalProbs=vertcat(terminals{:});
    source=vertcat(point_sources{:}); source=source(order);
    assert(size(unique(MBs_metrix(:,[4,3]),'rows'),1)==size(MBs_metrix,1),'Duplicate global ID-frame pair.');
    composite_metadata=struct('components',components,'track_identity_map',vertcat(track_maps{:}), ...
        'track_identity_columns','global_track_id,component_id,source_structure_id,copy_id,local_track_id', ...
        'gt_component_id',source,'terminal_component_id',vertcat(terminal_sources{:}), ...
        'terminal_probability_note','Probabilities are conditional on each component entrance; not a combined distribution.', ...
        'canvas_size',layout.canvas_size,'num_components',numel(parts), ...
        'num_mb_per_component',params.num_mb,'num_mb_total',params.num_mb*numel(parts), ...
        'matrix_frame_origin',1,'cell_frame_origin',0,'frame_time_s',(0:params.num_frame-1)*params.dt, ...
        'coordinate_note','row/column in pixels; transforms preserve subpixel coordinates; raster masks have nearest-neighbor quantization');
end
