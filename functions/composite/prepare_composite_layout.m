function layout=prepare_composite_layout(masks,skeletons,params)
% PREPARE_COMPOSITE_LAYOUT Match imrotate(...,'nearest','loose') then integer placement.
% Coordinates are row/column. Every copy starts from its original source mask.
    canvas=params.composite_canvas_size;
    validateattributes(canvas,{'numeric'},{'vector','numel',2,'integer','positive','finite'});
    canvas=reshape(canvas,1,2);
    angles=params.composite_angle; dx=params.composite_dx; dy=params.composite_dy;
    flips=params.composite_flip_lr;
    assert(size(angles,1)==numel(masks) && isequal(size(angles),size(dx),size(dy),size(flips)), ...
        'Layout arrays must have one row per source and identical sizes.');
    validateattributes(angles,{'numeric'},{'real','finite'});
    validateattributes(dx,{'numeric'},{'real','finite','integer'});
    validateattributes(dy,{'numeric'},{'real','finite','integer'});
    assert(all(flips(:)==0 | flips(:)==1),'Flip values must be 0 or 1.');
    % Declare the complete schema before indexed assignment (MATLAB struct rules).
    template=struct('component_id',0,'source_structure_id',0,'copy_id',0, ...
        'angle_deg',0,'flip_lr',false,'translation_rc',[0,0], ...
        'source_size',[0,0],'rotated_size',[0,0],'placement_shift_rc',[0,0], ...
        'affine_A',eye(2),'affine_b',[0,0], ...
        'transform_convention','global_rc = local_rc * affine_A + affine_b');
    layout=struct();
    layout.canvas_size=canvas;
    layout.mask=false(canvas);
    layout.skeleton=false(canvas);
    layout.coverage=zeros(canvas,'uint16');
    layout.components=repmat(template,1,numel(angles));
    count=0;
    for k=1:numel(masks)
        source=logical(masks{k}); source_size=size(source);
        assert(isequal(size(skeletons{k}),source_size),'Skeleton/mask sizes differ.');
        for j=1:size(angles,2)
            count=count+1;
            BW=source; SK=logical(skeletons{k}); % Independent flips; never modify source
            F=eye(2); flip_offset=[0,0];
            if flips(k,j)
                BW=fliplr(BW); SK=fliplr(SK);
                F(2,2)=-1; flip_offset=[0,source_size(2)+1];
            end
            theta=angles(k,j);
            rotated=imrotate(BW,theta,'nearest','loose');
            rotated_sk=imrotate(SK,theta,'nearest','loose');
            rotated_size=size(rotated);
            shift=ceil(canvas/2)+[dx(k,j),dy(k,j)]-ceil(rotated_size/2);
            R=[cosd(theta),sind(theta);-sind(theta),cosd(theta)];
            A=F*R;
            b=(flip_offset-(source_size+1)/2)*R+(rotated_size+1)/2+shift;
            [r,c]=find(rotated); dest=[r,c]+shift;
            valid=dest(:,1)>=1 & dest(:,1)<=canvas(1) & dest(:,2)>=1 & dest(:,2)<=canvas(2);
            assert(all(valid),'Composite:MaskOutside','Source %d copy %d: %d vessel pixels outside canvas.',k,j,nnz(~valid));
            [sr,sc]=find(source); transformed=[sr,sc]*A+b;
            assert(all(transformed(:,1)>=0.5 & transformed(:,1)<=canvas(1)+0.5 & ...
                transformed(:,2)>=0.5 & transformed(:,2)<=canvas(2)+0.5), ...
                'Composite:SourceOutside','Source %d copy %d: transformed source centers outside canvas.',k,j);
            idx=sub2ind(canvas,dest(:,1),dest(:,2));
            layout.mask(idx)=true; layout.coverage(idx)=layout.coverage(idx)+1;
            [r,c]=find(rotated_sk); dst=[r,c]+shift;
            assert(all(dst(:,1)>=1 & dst(:,1)<=canvas(1) & dst(:,2)>=1 & dst(:,2)<=canvas(2)), ...
                'Transformed skeleton outside canvas.');
            layout.skeleton(sub2ind(canvas,dst(:,1),dst(:,2)))=true;
            layout.components(count).component_id=count;
            layout.components(count).source_structure_id=k;
            layout.components(count).copy_id=j;
            layout.components(count).angle_deg=theta;
            layout.components(count).flip_lr=logical(flips(k,j));
            layout.components(count).translation_rc=[dx(k,j),dy(k,j)];
            layout.components(count).source_size=source_size;
            layout.components(count).rotated_size=rotated_size;
            layout.components(count).placement_shift_rc=shift;
            layout.components(count).affine_A=A;
            layout.components(count).affine_b=b;
        end
    end
end
