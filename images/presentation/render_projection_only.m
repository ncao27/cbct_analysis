function render_projection_only(stage)
% Projection-only presentation figures; existing research outputs stay read-only.
% compute: reuse Case A's selected Hann result, reconstruct Case B, export both.
% figures: export again from this workflow's local arrays without reconstruction.
if nargin<1,stage='compute';end
assert(ismember(stage,{'compute','figures'}));
here=fileparts(mfilename('fullpath'));root=fileparts(fileparts(here));
out=fullfile(here,'02_insertions','projection_only');
names={'arrays.mat','01_projection_insertion.png','02_full_image.png', ...
 '03_lesion_detail.png','qa_dark.png'};
for id={'a','b'}
 folder=fullfile(out,['case_' id{1}]);
 for k=1:numel(names)
  [status,~]=system(sprintf('git -C "%s" check-ignore -q -- "%s"',root,fullfile(folder,names{k})));
  assert(status==0,'Output must be Git-ignored.');
 end
 if ~isfolder(folder),mkdir(folder);end
end
cache=tempname;mkdir(cache);cleanup=onCleanup(@()removeCache(cache));
source=fileread(fullfile(here,'insert_muscle_lesions.m'));
first=strfind(source,'function finish(');last=strfind(source,'function installHelper(');
assert(isscalar(first)&&isscalar(last)&&first<last);
exporter=strrep(source(first:last-1),'function finish(','function projection_finish(');
exporter=[exporter newline 'function removeCache(cache)' newline ...
 'if isfolder(cache),rmdir(cache,''s'');end' newline 'end' newline];
writeCode(fullfile(cache,'projection_finish.m'),exporter);
% Reuse the exact numerical helper saved with the approved Hann experiment.
referencePath=fullfile(root,'images/case_a_hann_filter/arrays.mat');
reference=load(referencePath,'metadata');
writeCode(fullfile(cache,'hann_backproject.m'),reference.metadata.numerical_helper_source);
addpath(cache);pathCleanup=onCleanup(@()rmpath(cache));
for id={'a','b'}
 key=id{1};folder=fullfile(out,['case_' key]);
 if strcmp(stage,'compute')
  sourcePath=fullfile(here,'02_insertions',['case_' key '_muscle'],'arrays.mat');
  s=load(sourcePath,'healthy','lesionMask','lesionPatch','lesionDelta','placement','metadata', ...
   'grid','healthyProjections','deltaProjections','projectionDomainProjections','imageDomainProjections');
  g=s.metadata.geometry;
  assert(g.views==2000 && g.detector_elements==2480 && g.fov_mm==400);
  assert(g.source_to_isocenter_mm==750 && g.source_to_detector_mm==1200 && g.detector_pitch_mm==.35);
  assert(isequal(size(s.projectionDomainProjections),[2000 2480]));
  assert(isequal(s.projectionDomainProjections,s.healthyProjections+s.deltaProjections));
  [r,c]=find(s.lesionMask);rows=max(1,min(r)-20):min(512,max(r)+20);
  cols=max(1,min(c)-20):min(512,max(c)+20);
  a=struct; a.case_id=upper(key);a.lesionMask=s.lesionMask;
  a.placement=s.placement;a.rows=rows;a.cols=cols;
  if strcmp(key,'a')
   h=load(referencePath);
   assert(h.cutoffs(h.selected)==960 && isequal(h.healthy,s.healthy));
   assert(isequal(h.lesionMask,s.lesionMask) && isequal(h.lesionPatch,s.lesionPatch));
   assert(isequal(h.lesionDelta,s.lesionDelta) && isequal(h.placement,s.placement));
   a.reconstruction=h.projectionReconstruction;
   a.checks=h.checks;
   a.metadata.computation='Exact reuse of selected Case A Hann-960 reconstruction.';
  else
   old=hann_backproject(s.projectionDomainProjections,rows,cols,480,'hard','linear');
   a.checks.original_crop_reproduction_max=max(abs(old-s.grid.projection_insertion(rows,cols)),[],'all');
   assert(a.checks.original_crop_reproduction_max<1e-7);
   fprintf('Reconstructing Case B with the existing Hann-960 helper.\n');
   a.reconstruction=hann_backproject(s.projectionDomainProjections,1:512,1:512,960,'hann','linear');
   local=a.reconstruction(rows,cols);
   independent=hann_backproject(s.imageDomainProjections,rows,cols,960,'hann','linear');
   healthy=hann_backproject(s.healthyProjections,rows,cols,960,'hann','linear');
   delta=hann_backproject(s.deltaProjections,rows,cols,960,'hann','linear');
   a.checks.matched_crop_max=max(abs(local-independent),[],'all');
   a.checks.additivity_crop_max=max(abs(local-healthy-delta),[],'all');
   assert(a.checks.matched_crop_max<1e-7 && a.checks.additivity_crop_max<1e-7);
   a.metadata.computation='Hann-960 FBP of the unchanged saved Case B combined projections.';
  end
  assert(isequal(size(a.reconstruction),[512 512]) && all(isfinite(a.reconstruction(:))));
  intended=s.healthy+s.lesionDelta;error=a.reconstruction-intended;
  a.checks.lesion_rmse=sqrt(mean(error(s.lesionMask).^2));
  a.checks.detail_rmse=sqrt(mean(error(rows,cols).^2,'all'));
  a.metadata.source_arrays=sourcePath;
  a.metadata.source_sha256=fileHash(sourcePath);
  a.metadata.hann_reference_sha256=fileHash(referencePath);
  a.metadata.geometry=g;
  a.metadata.filter='Hann-windowed ramp: zero cutoff 960 cycles/radian, half amplitude at grid-derived 480 cycles/radian.';
  a.metadata.display='Stored value minus 8192; window [-200,300]; assumed display offset, not calibrated HU.';
  a.metadata.method='FBP(F(healthy)+F(mask.*(lesion-healthy))); same saved muscle placement and replacement difference.';
  a.metadata.limits='Hann trades ringing for resolution; not a guarantee of lower pixel error. No baseline correction or post-reconstruction denoising.';
  a.metadata.numerical_helper_source=reference.metadata.numerical_helper_source;
  save(fullfile(folder,'arrays.mat'),'-struct','a','-v7.3');
 else
  a=load(fullfile(folder,'arrays.mat'));
 end
 render(a,folder);
 fprintf('Case %s checks:\n',a.case_id);disp(a.checks);
end
clear pathCleanup cleanup
end

function render(a,folder)
[r,c]=find(a.lesionMask);box=[min(c)-.5 min(r)-.5 max(c)-min(c)+1 max(r)-min(r)+1];
crop=[a.cols(1)-.5 a.cols(end)+.5 a.rows(1)-.5 a.rows(end)+.5];
f=figure('Visible','off','Color','w','Position',[20 20 800 1400]);
t=tiledlayout(f,2,1,'Padding','compact','TileSpacing','compact');
title(t,sprintf('Case %s: projection-domain lesion insertion',a.case_id),'FontSize',18);
ax=ct(a.reconstruction,'Reconstructed image');mark(ax,box);
ax=ct(a.reconstruction,'Muscle lesion detail');axis(ax,crop);mark(ax,box);
projection_finish(f,fullfile(folder,'01_projection_insertion.png'),2);
% Additional standalone assets for flexible slide layouts.
for detail=0:1
 f=figure('Visible','off','Color','w','Position',[20 20 760 800]);
 t=tiledlayout(f,1,1,'Padding','loose');
 if detail,name='03_lesion_detail.png';label='Muscle lesion detail';
 else,name='02_full_image.png';label='Reconstructed image';end
 title(t,sprintf('Case %s: projection-domain insertion',a.case_id),'FontSize',16);
 ax=ct(a.reconstruction,label);mark(ax,box);
 if detail,axis(ax,crop);end
 projection_finish(f,fullfile(folder,name),1);
end
[rgb,~,alpha]=imread(fullfile(folder,'01_projection_insertion.png'));
assert(~isempty(alpha) && any(alpha(:)==0) && any(alpha(:)==255));
background=reshape([.035 .045 .07],1,1,3);
preview=im2double(rgb).*im2double(alpha)+background.*(1-im2double(alpha));
imwrite(imresize(preview,[NaN 1400]),fullfile(folder,'qa_dark.png'));
end
function ax=ct(a,label)
ax=nexttile;displayValues=a-8192;h=imagesc(ax,displayValues,[-200 300]);
axis(ax,'image');axis(ax,'off');colormap(ax,gray(256));
title(ax,label,'FontSize',15);c=colorbar(ax);
c.Label.String='Stored value - 8192 (assumed; not HU)';
assert(isequal(h.CData,displayValues));
end
function mark(ax,box)
hold(ax,'on');rectangle(ax,'Position',box,'EdgeColor',[1 .3 .1],'LineWidth',1.1);
end
function writeCode(path,code)
fid=fopen(path,'w');assert(fid>=0);guard=onCleanup(@()fclose(fid));fprintf(fid,'%s',code);
end
function value=fileHash(path)
fid=fopen(path,'r');assert(fid>=0);guard=onCleanup(@()fclose(fid));
digest=java.security.MessageDigest.getInstance('SHA-256');
while true
 bytes=fread(fid,4*1024*1024,'uint8=>uint8');if isempty(bytes),break;end
 digest.update(typecast(bytes,'int8'));
end
value=lower(reshape(dec2hex(typecast(digest.digest(),'uint8'),2)',1,[]));
end
function removeCache(cache)
if isfolder(cache),rmdir(cache,'s');end
end
