function f=review_surfaces(root,ids)
% Display unsmoothed and smoothed target meshes with synchronized rotation.
D=load(fullfile(root,'step08','meshes.mat'));
if nargin<2, ids=D.ids; end
[found,rows]=ismember(ids,D.ids);
assert(all(found) && ~isempty(rows),'Select target IDs from step08/meshes.csv');
colors=lines(numel(D.ids));
bg=[.05 .075 .12];
f=figure('Color',bg,'Name','Target surface review','NumberTitle','off','Position',[50 50 1180 610]);
labels={'Raw mesh',sprintf('Smoothed    /    %d passes',D.cfg.smoothing.iterations)};
for k=1:2
    ax(k)=axes(f,'Position',[.01+.49*(k-1) .07 .48 .82]);
    hold(ax(k),'on');
    for r=rows(:)'
        patch(ax(k),D.meshes{r,k},'FaceColor',colors(r,:),'EdgeColor','none',...
            'FaceLighting','gouraud','DisplayName',sprintf('Cell %d',D.ids(r)));
    end
    axis(ax(k),'equal'); axis(ax(k),'vis3d'); axis(ax(k),'off');
    view(ax(k),215,22); camlight(ax(k),'headlight');
    title(ax(k),labels{k},'Color','white','FontSize',15);
end
sync=linkprop(ax,{'CameraTarget','CameraPosition','CameraUpVector','CameraViewAngle'});
setappdata(f,'cameraLink',sync);
rotate3d(f,'on');
end
