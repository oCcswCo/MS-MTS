function visualize_ulm_images(ulm_images,metadata,params,prefix)
% Fixed display scale for preview and all video frames; raw data stay unchanged.
    if isempty(ulm_images), return; end
    T=size(ulm_images,3); limits=metadata.display_limits;
    if params.plot_ulm_image
        validateattributes(params.ulm_preview_frame,{'numeric'},{'scalar','integer','>=',1,'<=',T});
        visible='off'; if params.show_figures, visible='on'; end
        fig=figure('Name','Synthetic ULM image','Visible',visible);
        imagesc(ulm_images(:,:,params.ulm_preview_frame),limits);
        axis image; colormap(gray(256)); colorbar;
        xlabel('Column / y (pixel)'); ylabel('Row / x (pixel)');
        title(sprintf('Frame %d; t = %.4f s',params.ulm_preview_frame,metadata.time_s(params.ulm_preview_frame)));
        if params.save_figures
            saveas(fig,[prefix,'_ulm_preview.',params.figure_format]);
        end
        if ~params.show_figures, close(fig); end
    end
    if ~params.save_ulm_video, return; end
    validateattributes(params.video_start_frame,{'numeric'},{'scalar','finite','integer','>=',1,'<=',T});
    validateattributes(params.video_fps,{'numeric'},{'scalar','real','finite','positive'});
    n=params.video_num_frames;
    assert(isnumeric(n) && isreal(n) && isscalar(n) && n>0 && (n==Inf || (isfinite(n) && n==floor(n))), ...
        'video_num_frames must be a positive integer or Inf.');
    first=params.video_start_frame; last=min(T,first+n-1);
    % Motion JPEG AVI works across MATLAB platforms and needs no screen capture.
    filename=[prefix,'_ulm_video.avi'];
    writer=VideoWriter(filename,'Motion JPEG AVI');
    writer.FrameRate=params.video_fps; writer.Quality=95;
    open(writer);
    cleanup=onCleanup(@() close(writer)); %#ok<NASGU>
    for t=first:last
        frame=(double(ulm_images(:,:,t))-limits(1))/(limits(2)-limits(1));
        frame=uint8(round(255*max(0,min(1,frame))));
        writeVideo(writer,repmat(frame,1,1,3));
    end
    fprintf('Saved video: %s (%d consecutive frames, %g fps).\n',filename,last-first+1,params.video_fps);
end
