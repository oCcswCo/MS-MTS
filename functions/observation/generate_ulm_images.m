function [ulm_images, psf_parameters, metadata] = generate_ulm_images(gt, observations, gt_indices, image_size, params)
% GENERATE_ULM_IMAGES Positive Gaussian signals plus real additive Gaussian noise.
% x is ROW, y is COLUMN. Images are single [row,col,frame], NOT RF/IQ data.
% psf_parameters is GT-row aligned [sigma_x_px,sigma_y_px,peak_amplitude].
% Invisible bubbles evolve on GT frames but do not contribute to the image.
% observations supplies frame/visibility alignment only, never PSF positions.
    validateattributes(gt, {'numeric'}, {'real','finite','2d','ncols',4});
    validateattributes(observations, {'numeric'}, {'real','finite','2d','ncols',3});
    validateattributes(image_size, {'numeric'}, {'real','finite','vector','numel',2,'integer','positive'});
    validateattributes(params.num_frame, {'numeric'}, {'scalar','integer','positive','finite'});
    assert(numel(gt_indices)==size(observations,1), 'Observation mapping size mismatch.');
    assert(all(gt_indices>=1 & gt_indices<=size(gt,1) & gt_indices==floor(gt_indices)), 'Invalid GT indices.');
    assert(numel(unique(gt_indices))==numel(gt_indices), 'Duplicate GT indices.');
    assert(isequal(observations(:,3),gt(gt_indices,3)), 'Observation frames disagree with GT.');
    assert(all(gt(:,3)>=1 & gt(:,3)<=params.num_frame & gt(:,3)==floor(gt(:,3))), 'Invalid GT frames.');
    assert(all(gt(:,4)>=1 & gt(:,4)==floor(gt(:,4))), 'Invalid GT identities.');
    ranges = {params.psf_sigma_x_range_px, params.psf_sigma_y_range_px, params.psf_amplitude_range};
    bounds = zeros(3,2);
    for k=1:3
        validateattributes(ranges{k}, {'numeric'}, {'real','finite','vector','numel',2,'positive'});
        bounds(k,:) = reshape(ranges{k},1,2);
        assert(bounds(k,2)>=bounds(k,1), 'PSF range must be [minimum,maximum].');
    end
    validateattributes(params.psf_sigma_step_fraction, {'numeric'}, {'real','scalar','finite','nonnegative'});
    validateattributes(params.psf_amplitude_step_fraction, {'numeric'}, {'real','scalar','finite','nonnegative'});
    validateattributes(params.psf_truncate_sigma, {'numeric'}, {'real','scalar','finite','positive'});
    validateattributes(params.image_snr_db, {'numeric'}, {'real','scalar','nonnan'});
    assert(params.image_snr_db~=-Inf, 'SNR must be finite or +Inf.');
    for seed=[params.psf_seed, params.image_noise_seed]
        validateattributes(seed, {'numeric'}, {'real','scalar','finite','integer','>=',0,'<=',2^32-1});
    end
    stream = RandStream('mt19937ar','Seed',double(params.psf_seed));
    noise_stream = RandStream('mt19937ar','Seed',double(params.image_noise_seed));
    lo = bounds(:,1)'; width = (bounds(:,2)-bounds(:,1))';
    step = [params.psf_sigma_step_fraction,params.psf_sigma_step_fraction,params.psf_amplitude_step_fraction].*width;
    psf_parameters = zeros(size(gt,1),3);
    [~, order] = sortrows(gt(:,[4,3]),[1,2]);
    previous_id = NaN; previous_frame = NaN; state = zeros(1,3);
    for j=1:numel(order)
        k=order(j); id=gt(k,4); frame=gt(k,3);
        if id~=previous_id
            state=lo+rand(stream,1,3).*width;
        else
            assert(frame>previous_frame, 'Duplicate frame within a GT track.');
            for t=previous_frame+1:frame
                state=reflect_bounds(state+step.*randn(stream,1,3),lo,width);
            end
        end
        psf_parameters(k,:)=state;
        previous_id=id; previous_frame=frame;
    end
    H=image_size(1); W=image_size(2); T=params.num_frame;
    fprintf('Generating %d x %d x %d single images (%.2f GB).\n',H,W,T,H*W*T*4/1e9);
    ulm_images=zeros(H,W,T,'single');
    [~,obs_order]=sort(observations(:,3));
    cursor=1; signal_sum_sq=0; data_min=Inf; data_max=-Inf;
    for t=1:T
        frame=zeros(H,W,'single');
        while cursor<=numel(obs_order) && observations(obs_order(cursor),3)==t
            k = obs_order(cursor);
            gt_row = gt_indices(k);
            r = gt(gt_row, 1);
            c = gt(gt_row, 2);
            v=psf_parameters(gt_indices(k),:); sx=v(1); sy=v(2); A=v(3);
            rr=max(1,ceil(r-params.psf_truncate_sigma*sx)):min(H,floor(r+params.psf_truncate_sigma*sx));
            cc=max(1,ceil(c-params.psf_truncate_sigma*sy)):min(W,floor(c+params.psf_truncate_sigma*sy));
            if ~isempty(rr) && ~isempty(cc)
                kernel=A*exp(-0.5*((rr(:)-r)/sx).^2)*exp(-0.5*((cc-c)/sy).^2);
                frame(rr,cc)=frame(rr,cc)+single(kernel);
            end
            cursor=cursor+1;
        end
        ulm_images(:,:,t)=frame;
        signal_sum_sq=signal_sum_sq+sum(double(frame(:)).^2);
    end
    signal_power=signal_sum_sq/(H*W*T);
    if signal_power==0 || isinf(params.image_snr_db)
        noise_sd=0;
    else
        noise_sd=exp(0.5*log(signal_power)-params.image_snr_db*log(10)/20);
        assert(isfinite(noise_sd) && noise_sd<realmax('single')/100, 'SNR produces unrepresentable noise.');
    end
    for t=1:T
        frame=ulm_images(:,:,t);
        if noise_sd>0
            frame=frame+single(noise_sd*randn(noise_stream,H,W));
        end
        assert(all(isfinite(frame(:))), 'Image overflow: reduce PSF amplitude or noise.');
        ulm_images(:,:,t)=frame;
        data_min=min(data_min,double(min(frame(:)))); data_max=max(data_max,double(max(frame(:))));
    end
    display_limits=[0,data_max];
    if data_max<=0, display_limits=[0,1]; end
    metadata=struct('generated',true,'image_size',image_size,'num_frames',T, ...
        'frame_indices',1:T,'time_s',(0:T-1)*params.dt,'mm_per_pixel',params.lambda, ...
        'array_axes','row,col,frame; x=row, y=col','frame_origin',1, ...
        'psf_columns','sigma_x_px,sigma_y_px,peak_amplitude; rows aligned to ground_truth', ...
        'signal_power',signal_power,'noise_sigma',noise_sd,'image_snr_db',params.image_snr_db, ...
        'zero_signal',signal_power==0,'data_limits',[data_min,data_max], ...
        'display_limits',display_limits,'truncate_sigma',params.psf_truncate_sigma, ...
        'noise_model','real iid zero-mean Gaussian; fixed sequence-wide SD; negatives retained', ...
        'signal_model','positive axis-aligned Gaussian PSF sum at visible GT coordinates, not RF/IQ');
end

function v=reflect_bounds(v,lo,width)
    for k=1:3
        if width(k)==0
            v(k)=lo(k);
        else
            q=mod(v(k)-lo(k),2*width(k));
            v(k)=lo(k)+width(k)-abs(q-width(k));
        end
    end
end
