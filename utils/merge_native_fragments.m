function [merged,filled,log] = merge_native_fragments(L,spacingXYZ,opts)
% Use face-connected groups and physical contact area. Keep original IDs.
assert(isa(L,'uint32') && ndims(L)==3);
s=spacingXYZ([2 1 3]); voxel=prod(s);
ids=unique(L(L>0));
tiny=false(size(L));
for id=ids(:)'
    r=L==id;
    if nnz(r)*voxel<=opts.fragmentUm3, tiny=tiny|r; end
end
border=true(size(L)); border(2:end-1,2:end-1,2:end-1)=false;
merged=L; records=cell(0,8);
for stage=1:2
    if stage==1
        source=L; candidates=tiny; kind='fragment';
    else
        source=merged; filled=merged; candidates=source==0; kind='gap';
    end
    cc=bwconncomp(candidates,6);
    for i=1:cc.NumObjects
        idx=cc.PixelIdxList{i}; vol=numel(idx)*voxel;
        edge=any(border(idx));
        if stage==2 && (edge || vol>opts.gapUm3), continue; end
        % Only visit six neighbors per candidate voxel, with no wrap at faces.
        [y,x,z]=ind2sub(size(L),idx);
        coords=[y(:) x(:) z(:)]; dims=size(L);
        stride=[1 dims(1) dims(1)*dims(2)];
        adjacent=[]; area=[];
        for dim=1:3
            for delta=[-1 1]
                pos=coords(:,dim)+delta;
                nbr=idx(pos>=1 & pos<=dims(dim))+delta*stride(dim);
                keep=~candidates(nbr) & source(nbr)>0;
                a=source(nbr(keep));
                adjacent=[adjacent;double(a(:))]; %#ok<AGROW>
                area=[area;repmat(voxel/s(dim),numel(a),1)]; %#ok<AGROW>
            end
        end
        target=0; fraction=0;
        if ~isempty(adjacent)
            [neighbors,~,g]=unique(adjacent);
            contact=accumarray(g,area);
            [best,at]=max(contact); fraction=best/sum(contact);
            if stage==1 && vol<=opts.fragmentUm3 && numel(neighbors)==1
                target=neighbors(at); merged(idx)=target;
            elseif stage==2 && fraction>=opts.gapShare
                target=neighbors(at); filled(idx)=target;
            end
        end
        records(end+1,:)={kind,i,mat2str(double(unique(source(idx)))'),numel(idx),vol,edge,target,fraction}; %#ok<AGROW>
    end
end
assert(isequal(merged>0,L>0));
assert(all(filled(merged>0)==merged(merged>0)));
for id=unique(filled(filled>0))'
    for A={merged,filled}
        parts=bwconncomp(A{1}==id,6); assert(parts.NumObjects==1);
    end
end
log=cell2table(records,'VariableNames',{'kind','group','sourceIDs','voxels','volumeUm3','touchesCrop','targetID','contactShare'});
end
