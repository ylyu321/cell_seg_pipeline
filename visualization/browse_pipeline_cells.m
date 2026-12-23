function fig=browse_pipeline_cells(root,stage)
% Linked native XY/XZ/YZ review of any post-merge label stage.
if nargin<2, stage=7; end
assert(ismember(stage,[3 5 6 7]));
method=sprintf('step%02d',stage);
A=load(fullfile(root,method,'labels.mat'),'labels');
A.cfg=jsondecode(fileread(fullfile(root,'step01','settings.json')));
report=readtable(fullfile(root,'step04','merged_gaps_cells.csv'));
U=readtable(fullfile(root,'step04','merged_gaps_nuclei.csv'));
S=load_somite_tiff(); o=A.cfg.offsetXYZ0'; n=A.cfg.sizeXYZ'; s=A.cfg.spacingXYZum';
region=arrayfun(@(a,b)a+(1:b),o,n,'UniformOutput',false);
raw={S.membrane(region{2},region{1},region{3}),S.nuclei(region{2},region{1},region{3})};
clear S
limits={A.cfg.bounds,prctile(double(raw{2}(:)),[1 99.8])};
xyz=ceil(n/2);
fig=figure('Name',['Three-view cell review / ' method],'NumberTitle','off','Color','w','Position',[10 10 1300 585]);
mappings=[1 2 3;1 3 2;2 3 1]; names={'XY','XZ','YZ'};
for r=1:3
    ax(r)=axes(fig,'Position',[.017+(r-1)*.33 .21 .30 .69]);
    h(r)=image(ax(r),zeros(2,2,3),'ButtonDownFcn',@(src,event)selectPoint(r,event));
    set(ax(r),'XTick',[],'YTick',[],'YDir','reverse');
    daspect(ax(r),[1 s(mappings(r,1))/s(mappings(r,2)) 1]);
end
status=uicontrol(fig,'Style','text','Units','normalized','Position',[0 .94 1 .05],'FontSize',14,'BackgroundColor','w');
channel=uicontrol(fig,'Style','popupmenu','Units','normalized','Position',[.015 .13 .13 .05],'String',{'Membrane','Nuclei'},'Callback',@redraw);
bounds=uicontrol(fig,'Style','checkbox','String','Outlines','Value',1,'Units','normalized','Position',[.16 .13 .095 .05],'BackgroundColor','w','Callback',@redraw);
for j=1:3
    uicontrol(fig,'Style','text','Units','normalized','String',char('X'+j-1),'BackgroundColor','w','Position',[.25+(j-1)*.24 .13 .03 .04]);
    slider(j)=uicontrol(fig,'Style','slider','Units','normalized','Position',[.28+(j-1)*.24 .13 .19 .05], ...
        'Min',1,'Max',n(j),'Value',xyz(j),'SliderStep',[1 min(10,n(j)-1)]/(n(j)-1),'Callback',@move);
end
uicontrol(fig,'Style','text','Units','normalized','String','Click a section to recenter. Jump to an interior cell by ID and nuclear seed count.', ...
    'Position',[.005 .035 .56 .055],'FontSize',12,'BackgroundColor','w');
sizes=accumarray(double(A.labels(A.labels>0)),1);
report.voxels=sizes(report.cellID);
inner=sortrows(report(~report.edge,:),'voxels','descend');
choices={'ROI center'};
for i=1:height(inner)
    choices{end+1}=sprintf('Cell %d   /   %d seeds   /   %.2f µm³',inner.cellID(i),inner.seedCount(i),inner.voxels(i)*prod(s));
end
uicontrol(fig,'Style','popupmenu','String',choices,'Units','normalized','Position',[.58 .04 .23 .05],'Callback',@jump);
redraw();
    function move(~,~)
        xyz=round([slider.Value]); redraw()
    end
    function selectPoint(r,event)
        coords=mappings(r,1:2);
        xyz(coords)=max(1,min(n(coords),round(event.IntersectionPoint(1:2))));
        redraw()
    end
    function jump(src,~)
        if src.Value==1
            xyz=ceil(n/2);
        else
            id=inner.cellID(src.Value-1);
            [y,x,z]=ind2sub(size(A.labels),find(A.labels==id));
            pts=[x y z]; [~,at]=min(sum(((pts-mean(pts,1)).*s).^2,2));
            xyz=pts(at,:);
        end
        redraw()
    end
    function redraw(varargin)
        id=A.labels(xyz(2),xyz(1),xyz(3));
        info='Background';
        if id>0
            row=report(report.cellID==id,:);
            seedIDs=U.nucleusID(U.centerCell==id);
            info=sprintf('Cell %d   |   %d qualifying seeds   |   centers %s   |   touches edge %d',id,row.seedCount,mat2str(seedIDs'),row.edge);
        end
        status.String=sprintf('X %d     Y %d     Z %d      /      %s',xyz+o,info);
        for t=1:3
            slider(t).Value=xyz(t);
            p=mappings(t,:); ch=channel.Value; lim=limits{ch};
            if t==1, section=@(V)V(:,:,xyz(3));
            elseif t==2, section=@(V)squeeze(V(xyz(2),:,:)).';
            else, section=@(V)squeeze(V(:,xyz(1),:)).'; end
            I=(double(section(raw{ch}))-lim(1))/max(1,diff(lim));
            rgb=repmat(max(0,min(1,I)),1,1,3);
            if bounds.Value
                L=section(A.labels);
                e=false(size(L));e(:,1:end-1)=L(:,1:end-1)~=L(:,2:end);
                e(1:end-1,:)=e(1:end-1,:) | L(1:end-1,:)~=L(2:end,:);
                color=[0 1 .8]; focus=[1 .68 .1];
                for k=1:3
                    v=rgb(:,:,k);v(e)=color(k);
                    if id>0, v(e & imdilate(L==id,ones(3)))=focus(k); end
                    rgb(:,:,k)=v;
                end
            end
            set(h(t),'CData',rgb,'XData',[1 n(p(1))],'YData',[1 n(p(2))]);
            set(ax(t),'XLim',[.5 n(p(1))+.5],'YLim',[.5 n(p(2))+.5]);
            title(ax(t),names{t});
        end
    end
end
