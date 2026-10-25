function plot_trajectories(vel_field,skeleton,MBs_track,branching_map,params,observation_data,prefix)
% GT/observation comparison. Observation gaps are never joined by solid lines.
% Legacy trajectory cells retain frame origin 0; observation matrices use origin 1.
    if nargin<7, prefix=make_output_prefix(params); end
    visible='off'; if params.show_figures, visible='on'; end
    % Uniform gray vessels on black; no bifurcation-region coloring.
    vessel_gray=0.18;
    if isfield(params,'plot_vessel_gray'), vessel_gray=params.plot_vessel_gray; end
    validateattributes(vessel_gray,{'numeric'},{'real','finite','scalar','>=',0,'<=',1});
    background=vessel_gray*double(vel_field>0);
    RGB=cat(3,background,background,background);
    max_tracks=min(params.plot_max_tracks,numel(MBs_track));
    colors=lines(max_tracks);
    fig=figure('Name','GT and observations','Visible',visible,'Position',[100,100,1200,550]);
    panels=1+(nargin>=6);
    for panel=1:panels
        ax=subplot(1,panels,panel,'Parent',fig);
        imshow(RGB,'Parent',ax); hold(ax,'on');
        for k=1:max_tracks
            if panel==1
                track=MBs_track{k};
                if isempty(track), continue; end
                r=track(:,1); c=track(:,2); frames=track(:,4);
            else
                track=observation_data.observation_tracks;
                track=track(track(:,4)==k,:);
                if isempty(track), continue; end
                [frames,order]=sort(track(:,3)); r=track(order,1); c=track(order,2);
            end
            % Insert NaNs at missing frames before drawing a line.
            breaks=[false;diff(frames)>1];
            rr=nan(numel(r)+nnz(breaks),1); cc=rr;
            pos=(1:numel(r))'+cumsum(breaks);
            rr(pos)=r; cc(pos)=c;
            plot(ax,cc,rr,'-','Color',colors(k,:),'LineWidth',1);
            if params.plot_raw_tracks
                plot(ax,c,r,'.','Color',colors(k,:));
            elseif params.plot_sample_tracks
                select=1:10:numel(r);
                plot(ax,c(select),r(select),'.','Color',colors(k,:));
            end
            plot(ax,c(1),r(1),'o','Color',colors(k,:),'MarkerSize',4);
            plot(ax,c(end),r(end),'s','Color',colors(k,:),'MarkerSize',4);
        end
        if panel==1, title(ax,'Ground truth'); else, title(ax,'Observations (gaps preserved)'); end
        xlabel(ax,'Column / y (pixel)'); ylabel(ax,'Row / x (pixel)');
    end
    if params.save_figures
        saveas(fig,[prefix,'_trajectories.',params.figure_format]);
    end
    if ~params.show_figures, close(fig); end
end
