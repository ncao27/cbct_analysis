function insert_muscle_lesions(stage,caseID)
% Muscle-target insertion using the existing validated grid-bandwidth pipeline.
% Stages: placement, compute, figures, metrics, placement_presentation.
% placement_presentation exports a new figure with lesion outlines only after insertion.
% Cases: a, b, all (default).
% Never reads annotated PNG pixels as reconstruction inputs. No baseline fix.
if nargin<1,stage='compute';end
if nargin<2,caseID='all';end
out=fileparts(mfilename('fullpath'));root=fileparts(fileparts(out));
assert(ismember(stage,{'placement','compute','figures','metrics','placement_presentation'}));
assert(ismember(caseID,{'a','b','all'}));
if strcmp(stage,'metrics')
 target=fullfile(out,'metrics.json');payload=jsondecode(fileread(target));
 payload.insertion=struct;
 for id={'a','b'}
  key=['case_' id{1}];folder=caseFolder(out,id{1});
  s=load(fullfile(folder,'arrays.mat'),'metrics','checks','metadata','placement');
  payload.insertion.(key)=s;
 end
 if isfield(payload,'case_a_insertion'),payload=rmfield(payload,'case_a_insertion');end
 fid=fopen(target,'w');assert(fid>=0);fprintf(fid,'%s\n',jsonencode(payload,'PrettyPrint',true));fclose(fid);
 return
end
ids={caseID};if strcmp(caseID,'all'),ids={'a','b'};end
for k=1:numel(ids)
 id=ids{k};folder=caseFolder(out,id);checkIgnored(root,folder);
 if ~isfolder(folder),mkdir(folder);end
 if strcmp(stage,'placement_presentation')
  s=load(fullfile(folder,'arrays.mat'));renderPlacement(s,folder,false);continue
 end
 if strcmp(stage,'figures')
  s=load(fullfile(folder,'arrays.mat'));renderPlacement(s,folder);renderResults(s,folder);continue
 end
 s=preparePlacement(root,id);
 if strcmp(stage,'placement')
  save(fullfile(folder,'placement.mat'),'-struct','s');renderPlacement(s,folder);continue
 end
 cache=tempname;mkdir(cache);cacheCleanup=onCleanup(@()removeCache(cache));
 code=fileread(fullfile(root,'images/direct_reference_case_b_del_slice071/validate_reference_numerics.m'));
 installHelper(code,'function p=project(','function ph=phantomChecks(', ...
  'function p=muscle_project(',fullfile(cache,'muscle_project.m'));
 installHelper(code,'function r=fbp(','function ct(', ...
  'function r=muscle_fbp(',fullfile(cache,'muscle_fbp.m'));
 addpath(cache);pathCleanup=onCleanup(@()rmpath(cache));
 source=fullfile(root,'images/direct_reference_case_b_del_slice071/07_arrays.mat');
 reference=load(source,'metadata');g=reference.metadata.geometry;
 assert(g.fov_mm==400 && g.views==2000 && g.detector_elements==2480);
 assert(g.source_to_isocenter_mm==750 && g.source_to_detector_mm==1200 && g.detector_pitch_mm==.35);
 step=reference.metadata.selected_max_step_mm;
 assert(step==1200/ceil((750+1200)/((400/512)/2))/2);
 if strcmp(id,'b')
  b=load(source,'healthy','healthy_projections','healthy_reconstruction');
  assert(isequal(b.healthy',s.healthy),'Saved Case B does not match the raw input.');
  s.healthyProjections=b.healthy_projections;H=b.healthy_reconstruction';
  healthyComputation='Reused unchanged validated Case B projections and grid-bandwidth reconstruction after exact raw-slice equality check.';
 else
  s.healthyProjections=muscle_project(s.healthy',step,4,1:2000,'Case A healthy');
  H=muscle_fbp(s.healthyProjections,root,cache,'healthy',true)';
  healthyComputation='Fresh full forward projection and grid-bandwidth FBP of Case A raw DEL slice 71.';
 end
 s.deltaProjections=muscle_project(s.lesionDelta',step,4,1:2000,['Case ' upper(id) ' replacement delta']);
 % Independent projection is essential: do not synthesize this by addition.
 s.imageDomainProjections=muscle_project(s.imageDomain',step,4,1:2000,['Case ' upper(id) ' independent image replacement']);
 s.projectionDomainProjections=s.healthyProjections+s.deltaProjections;
 s.checks.projection_linearity_relative_l2=relative(s.projectionDomainProjections,s.imageDomainProjections);
 assert(s.checks.projection_linearity_relative_l2<1e-12);
 P=muscle_fbp(s.projectionDomainProjections,root,cache,'projection_insertion',true)';
 C=muscle_fbp(s.imageDomainProjections,root,cache,'image_insertion',true)';
 D=muscle_fbp(s.deltaProjections,root,cache,'delta',true)';
 s.grid=struct('healthy_reconstruction',H,'projection_insertion',P,'matched_image_reconstruction',C, ...
  'reconstructed_delta',D,'healthy_error',H-s.healthy,'insertion_error',P-s.imageDomain, ...
  'matched_error',P-C,'incremental_error',(P-H)-s.lesionDelta);
 s.checks.fbp_additivity_max_absolute=max(abs(P-H-D),[],'all');
 s.checks.matched_methods_max_absolute=max(abs(P-C),[],'all');
 assert(s.checks.fbp_additivity_max_absolute<1e-6 && s.checks.matched_methods_max_absolute<1e-6);
 % Confirm quadrature convergence at 17 angles on each new healthy input.
 selected=unique(round(linspace(1,2000,17)));
 finer=muscle_project(s.healthy',step/2,4,selected,['Case ' upper(id) ' finer integration']);
 s.checks.healthy_finer_integration_relative_l2=relative(s.healthyProjections(selected,:),finer);
 assert(s.checks.healthy_finer_integration_relative_l2<1e-5);
 [x,y]=meshgrid(((1:512)-256.5)*(400/512));
 masks=struct('all_pixels',true(512),'central150mm',hypot(x,y)<150, ...
  'placement_region',s.muscleROI,'lesion',s.lesionMask, ...
  'surrounding10pixels',imdilate(s.lesionMask,strel('disk',10,0)) & ~s.lesionMask);
 s.metrics=measure(s.grid,masks);s.masks=masks;
 s.metadata.geometry=g;s.metadata.selected_max_step_mm=step;
 s.metadata.healthy_computation=healthyComputation;
 s.metadata.forward_model=reference.metadata.forward_model;
 s.metadata.backprojector=reference.metadata.backprojector;
 s.metadata.filter=reference.metadata.filter;
 s.metadata.angular_cutoff_cycles_per_radian=750/(2*(400/512));
 s.metadata.boundary=reference.metadata.boundary;
 s.metadata.filter_domain=reference.metadata.filter_domain;
 s.metadata.filter_limit=reference.metadata.filter_limit;
 s.metadata.validation_source='images/direct_reference_case_b_del_slice071/validate_reference_numerics.m';
 s.metadata.validation_source_sha256=fileHash(fullfile(root,s.metadata.validation_source));
 s.metadata.reference_fbp_sha256=fileHash(fullfile(root,'li_fbp/c2_fbp_v6_curved_detector.m'));
 s.metadata.workflow_sha256=fileHash([mfilename('fullpath') '.m']);
 s.metadata.matlab_version=version;
 s.numericalHelperSource=code;
 s.referenceFBPSource=fileread(fullfile(root,'li_fbp/c2_fbp_v6_curved_detector.m'));
 validateArrays(s);
 save(fullfile(folder,'arrays.mat'),'-struct','s','-v7.3');
 renderPlacement(s,folder);renderResults(s,folder);
 disp(s.placement);disp(s.checks);disp(s.metrics.insertion.lesion);
 fprintf('PASS: Case %s muscle insertion, independent matched reconstruction and placement checks.\n',upper(id));
 clear pathCleanup cacheCleanup
end
end

function folder=caseFolder(out,id)
folder=fullfile(out,'02_insertions',['case_' id '_muscle']);
end
function checkIgnored(root,folder)
% Check privacy before writing any patient image, mask, sinogram or array.
for name={'arrays.mat','placement.mat','00_muscle_placement.png','01_healthy_input_reconstruction_error.png', ...
 '02_insertion_comparison.png','03_insertion_errors.png','04_lesion_source_and_mask.png', ...
 '00_muscle_placement_target_only_before.png'}
 target=fullfile(folder,name{1});
 [status,~]=system(['git -C ' shellQuote(root) ' check-ignore -q -- ' shellQuote(target)]);
 assert(status==0,'Output is not Git-ignored: %s',target);
end
end
function q=shellQuote(text)
q=['''' strrep(char(text),'''','''"''"''') ''''];
end
function s=preparePlacement(root,id)
% Display coordinates: x = column, y = row, MATLAB one-based pixel centers.
% Polygons are deliberately limited placement ROIs, not muscle segmentations.
if strcmp(id,'a')
 count=155;location='Viewer-right lateral body-wall muscle, within the owner-marked strip';
 polygon=[439 222;452 222;455 232;455 252;453 262;439 262;439 250;438 237;437 230];
else
 count=142;location='Viewer-left posterior muscle, within the owner-marked posterior region';
 polygon=[226 355;231 352;238 353;240 350;247 351;250 358;257 364;256 369;248 372;235 371;226 368;223 362];
end
 raw=sprintf('lesion_insertion_project/cases without lesion/case %s/ABD PEL AX 3 DEL_40cm_512x512x%d.raw',id,count);
 lesion='lesion_insertion_project/lesion modesl/case a/S13_I137_DEL_19x18.raw';
 annotation=sprintf('images/original_case_a/original_case_%s_del_slice071.png',id);
 info=dir(fullfile(root,raw));assert(info.bytes==512*512*count*2);
 fid=fopen(fullfile(root,raw),'r','b');assert(fid>=0);guard=onCleanup(@()fclose(fid));
 assert(fseek(fid,70*512*512*2,'bof')==0);
 s.healthy=fread(fid,[512 512],'uint16=>double')';clear guard
 fid=fopen(fullfile(root,lesion),'r','b');assert(fid>=0);guard=onCleanup(@()fclose(fid));
 s.sourcePatch=fread(fid,[19 18],'uint16=>double')';clear guard
 assert(isequal(size(s.sourcePatch),[18 19]) && nnz(s.sourcePatch)==246);
 s.muscleROI=poly2mask(polygon(:,1),polygon(:,2),512,512);
 % Test original size first. If necessary, select the largest fitting scale
 % on a fixed 5%-step grid. No rotation, anisotropic distortion or cropping.
 attempts=struct('scale',{},'patch_rows',{},'patch_columns',{},'mask_pixels',{},'valid_translations',{});found=false;
 for scale=1:-.05:.5
  [patch,mask]=resizeLesion(s.sourcePatch,scale);
  [row,col,~,numberFits]=findPlacement(mask,s.muscleROI);
  attempts(end+1)=struct('scale',scale,'patch_rows',size(patch,1),'patch_columns',size(patch,2), ...
   'mask_pixels',nnz(mask),'valid_translations',numberFits); %#ok<AGROW>
  if numberFits>0,found=true;break;end
 end
 assert(found,'No safe placement found even at half size; inspect the ROI before proceeding.');
 % Preserve the fitted patch/scale. Case A is one display column right of
 % the initial fit (two left of the previous +3); retain the original ROI.
 fittedRow=row;fittedCol=col;displayTranslation=[0 0];
 if strcmp(id,'a')
  assert(row==230 && col==439 && scale==.95,'Review the original Case A fit before applying its prescribed shift.');
  displayTranslation=[0 1];
 end
 row=row+displayTranslation(1);col=col+displayTranslation(2);
 rr=row+(0:size(patch,1)-1);cc=col+(0:size(patch,2)-1);
 assert(rr(1)>=1 && rr(end)<=512 && cc(1)>=1 && cc(end)<=512);
 s.lesionPatch=patch;s.lesionMask=false(512);s.lesionMask(rr,cc)=mask;
 contained=all(s.muscleROI(s.lesionMask));
 if ~any(displayTranslation),assert(contained);end
 distance=bwdist(~s.muscleROI);clearance=min(distance(s.lesionMask));
 s.imageDomain=s.healthy;local=s.healthy(rr,cc);local(mask)=patch(mask);s.imageDomain(rr,cc)=local;
 s.lesionDelta=s.imageDomain-s.healthy;
 assert(isequal(s.imageDomain(~s.lesionMask),s.healthy(~s.lesionMask)));
 assert(isequal(s.imageDomain(s.lesionMask),patch(mask)));
 assert(isequal(s.healthy+s.lesionDelta,s.imageDomain));
 s.placement=struct('location',location,'polygon_columns_rows',polygon,'scale',scale, ...
  'display_patch_rows',[rr(1) rr(end)],'display_patch_columns',[cc(1) cc(end)], ...
  'initial_fit_patch_rows',fittedRow+[0 size(patch,1)-1], ...
  'initial_fit_patch_columns',fittedCol+[0 size(patch,2)-1], ...
  'display_translation_rows_columns',displayTranslation, ...
  'translation_note','Case A: owner-requested two columns left of the previous +3 placement, yielding +1 display column after the original fit. Patch and 95% scale retained. Original ROI retained; containment is measured. Case B: no translation.', ...
  'source_patch_size_rows_columns',size(s.sourcePatch),'inserted_patch_size_rows_columns',size(patch), ...
  'source_mask_pixels',nnz(s.sourcePatch),'inserted_mask_pixels',nnz(mask), ...
  'fraction_inside_placement_region',nnz(s.muscleROI & s.lesionMask)/nnz(s.lesionMask), ...
  'minimum_distance_to_outside_region_pixel_centers',clearance,'scale_fit_attempts',attempts, ...
  'roi_interpretation','Manually selected interior placement region informed by the owner-marked muscle and clean slice; not an independently validated anatomical segmentation.', ...
  'physical_size_limit','Lesion source spacing is unknown. Scale refers to pixel geometry; no true tumor size in millimeters is asserted.');
 s.metadata=struct('case',['Case ' upper(id) ' DEL slice 71'],'raw_input',raw, ...
  'raw_sha256',fileHash(fullfile(root,raw)),'lesion_source',lesion,'lesion_sha256',fileHash(fullfile(root,lesion)), ...
  'annotation_source',annotation,'annotation_sha256',fileHash(fullfile(root,annotation)), ...
  'decoding','Big-endian uint16 inferred from file size and prior checks; HU conversion metadata unavailable.', ...
  'array_orientation','All image/mask arrays use display orientation (row vertical, column horizontal). Transpose only at the reference projector/FBP boundary. Sinograms: views by detector elements.', ...
  'display','Uniform stored value minus 8192, window [-200,300], display only; not confirmed HU.', ...
  'replacement','delta = mask .* (absolute lesion - healthy). Direct input = healthy + delta. Exactly the same delta and mask are used in both methods.', ...
  'matched_comparison','Projection method B(A(H)+A(delta)); image method independently B(A(H+delta)). Direct replacement H+delta is also shown.', ...
  'errors','Signed pixel errors: healthy B(A(H))-H; insertion B(A(H)+A(delta))-(H+delta); matched B(A(H)+A(delta))-B(A(H+delta)); incremental (B(A(H)+A(delta))-B(A(H)))-delta. The incremental difference is diagnostic only.', ...
  'resize','Identity at scale 1. Otherwise isotropic imresize with bilinear antialiasing of intensity*mask and mask, divided for foreground-only averaging; nearest-neighbor output mask. Zero background is excluded from intensity averages.', ...
  'not_applied','No baseline subtraction/restoration, gain or offset fitting, error-map correction, post-reconstruction denoising, rotation or anisotropic deformation.');
 s.checks=struct('unmodified_outside_mask',true,'identical_replacement_values',true, ...
  'placement_containment',contained,'native_lesion_preserved',scale==1);
 if scale==1,assert(isequal(patch,s.sourcePatch));end
 fprintf('Case %s: scale %.2f; %d mask pixels; rows %d:%d, columns %d:%d; %d valid translations.\n', ...
  upper(id),scale,nnz(mask),rr(1),rr(end),cc(1),cc(end),numberFits);
end
function [patch,mask]=resizeLesion(source,scale)
mask=source~=0;
if scale==1,patch=source;return;end
weights=imresize(double(mask),scale,'bilinear','Antialiasing',true);
numerator=imresize(source,scale,'bilinear','Antialiasing',true);
mask=imresize(mask,scale,'nearest');patch=zeros(size(mask));
assert(all(weights(mask)>0));patch(mask)=numerator(mask)./weights(mask);
values=source(source~=0);
assert(all(isfinite(patch(:))) && min(patch(mask))>=min(values)-1e-9 && max(patch(mask))<=max(values)+1e-9);
end
function [row,col,best,count]=findPlacement(mask,roi)
% Search integer translations of the complete mask. No partial/clipped fit.
overlap=conv2(double(roi),rot90(double(mask),2),'valid');
[rows,cols]=find(overlap==nnz(mask));count=numel(rows);row=NaN;col=NaN;best=-Inf;
if count==0,return;end
distance=bwdist(~roi);meanBest=-Inf;[dy,dx]=find(mask);
for k=1:count
 indices=sub2ind(size(roi),rows(k)+dy-1,cols(k)+dx-1);
 minimum=min(distance(indices));average=mean(distance(indices));
 if minimum>best || (minimum==best && average>meanBest)
  best=minimum;meanBest=average;row=rows(k);col=cols(k);
 end
end
end
function validateArrays(s)
contained=all(s.muscleROI(s.lesionMask));
assert(contained==s.checks.placement_containment && nnz(s.lesionMask)==s.placement.inserted_mask_pixels);
assert(nnz(s.muscleROI & s.lesionMask)/nnz(s.lesionMask)==s.placement.fraction_inside_placement_region);
if ~contained
 assert(strcmp(s.metadata.case,'Case A DEL slice 71') && ...
  isequal(s.placement.display_translation_rows_columns,[0 1]),'Unapproved placement outside the selected ROI.');
 assert(isequal(s.placement.display_patch_rows,s.placement.initial_fit_patch_rows) && ...
  isequal(s.placement.display_patch_columns,s.placement.initial_fit_patch_columns+1));
end
assert(isequal(s.healthy+s.lesionDelta,s.imageDomain));
assert(isequal(s.healthy(~s.lesionMask),s.imageDomain(~s.lesionMask)));
names=fieldnames(s.grid);
for k=1:numel(names),a=s.grid.(names{k});assert(isequal(size(a),[512 512]) && all(isfinite(a(:))));end
assert(isequal(s.grid.healthy_error,s.grid.healthy_reconstruction-s.healthy));
assert(isequal(s.grid.insertion_error,s.grid.projection_insertion-s.imageDomain));
assert(isequal(s.grid.matched_error,s.grid.projection_insertion-s.grid.matched_image_reconstruction));
end
function metrics=measure(s,masks)
names={'healthy','insertion','matched','incremental'};regions=fieldnames(masks);
for k=1:numel(names)
 a=s.([names{k} '_error']);
 for j=1:numel(regions)
  e=a(masks.(regions{j}));assert(~isempty(e));
  metrics.(names{k}).(regions{j})=struct('pixels',numel(e),'mae',mean(abs(e)), ...
   'rmse',sqrt(mean(e.^2)),'bias',mean(e),'max_absolute',max(abs(e)));
 end
end
end
function renderPlacement(s,folder,showLesionBefore)
if nargin<3,showLesionBefore=true;end
[box,crop]=lesionBox(s.lesionMask);label=s.metadata.case;
% Reserve a fixed header band: the differently cropped contour axes can make
% tiledlayout overlap its shared title when exported by MATLAB R2023b.
f=figure('Visible','off','Color','w','Position',[20 20 1550 650]);
annotation(f,'textbox',[.02 .93 .96 .06],'String', ...
 sprintf('%s: muscle placement (%.0f%% scale)',label,100*s.placement.scale), ...
 'EdgeColor','none','HorizontalAlignment','center','FontSize',14);
legendText='Cyan: placement region | Orange: lesion mask';
if isfield(s.placement,'display_translation_rows_columns') && any(s.placement.display_translation_rows_columns)
 legendText='Cyan: original placement region | Orange: lesion mask shifted 1 pixel right of initial fit';
end
annotation(f,'textbox',[.02 .01 .96 .05],'String',legendText, ...
 'EdgeColor','none','HorizontalAlignment','center','FontSize',12);
ax=ct(s.healthy,'Healthy input with target',axes(f,'Position',[.02 .12 .27 .73]));outlines(ax,s,showLesionBefore);
if showLesionBefore,mark(ax,box);end
ax=ct(s.healthy,'Target muscle: before insertion',axes(f,'Position',[.35 .12 .27 .73]));axis(ax,crop);outlines(ax,s,showLesionBefore);
ax=ct(s.imageDomain,'Image-domain replacement',axes(f,'Position',[.68 .12 .27 .73]));axis(ax,crop);outlines(ax,s);
if ~showLesionBefore
 assert(numel(findall(f,'Type','contour'))==4,'Expected three cyan contours and one orange contour.');
 assert(isempty(findall(f,'Type','rectangle')),'Before panels must not have orange boxes.');
 finish(f,fullfile(folder,'00_muscle_placement_target_only_before.png'),3);return
end
finish(f,fullfile(folder,'00_muscle_placement.png'),3);
f=figure('Visible','off','Color','w','Position',[20 20 1250 650]);t=tiledlayout(f,1,3,'Padding','loose');
title(t,{'Source lesion and inserted lesion',sprintf('Same source lesion for both cases; Case %s scale %.0f%%',label(6),100*s.placement.scale)});
ct(s.sourcePatch,'Source lesion: 19 columns x 18 rows');
ct(s.lesionPatch,sprintf('Inserted patch: %d columns x %d rows',size(s.lesionPatch,2),size(s.lesionPatch,1)));
map(double(s.lesionPatch~=0),[0 1],sprintf('Insertion mask: %d pixels',nnz(s.lesionMask)));
finish(f,fullfile(folder,'04_lesion_source_and_mask.png'),3);
end
function renderResults(s,folder)
validateArrays(s);[box,crop]=lesionBox(s.lesionMask);label=s.metadata.case;
f=figure('Visible','off','Color','w','Position',[20 20 1550 600]);t=tiledlayout(f,1,3,'Padding','loose');
title(t,{[label ': healthy patient reconstruction'],'FBP: grid-derived bandwidth'});
ct(s.healthy,'Input image');ct(s.grid.healthy_reconstruction,'Reconstructed image');
map(s.grid.healthy_error,[-100 100],'Reconstruction - input (stored units)');
finish(f,fullfile(folder,'01_healthy_input_reconstruction_error.png'),3);
f=figure('Visible','off','Color','w','Position',[20 20 1250 1000]);t=tiledlayout(f,2,2,'Padding','loose');
title(t,{[label ': muscle lesion insertion'],'FBP: grid-derived bandwidth'});
arrays={s.imageDomain,s.grid.projection_insertion};
labels={'Image-domain replacement (direct)','Projection-domain insertion + FBP'};
for k=1:2,ax=ct(arrays{k},labels{k});mark(ax,box);end
for k=1:2,ax=ct(arrays{k},[labels{k} ': detail']);axis(ax,crop);mark(ax,box);end
finish(f,fullfile(folder,'02_insertion_comparison.png'),4);
f=figure('Visible','off','Color','w','Position',[20 20 1250 1050]);t=tiledlayout(f,2,2,'Padding','loose');
title(t,{[label ': insertion errors in stored units'],'FBP: grid-derived bandwidth'});
map(s.grid.insertion_error,[-100 100],'Projection reconstruction - direct insertion');
ax=map(s.grid.insertion_error,[-50 50],'Same difference: lesion detail');axis(ax,crop);mark(ax,box);
ax=map(s.grid.incremental_error,[-25 25],'Reconstructed lesion change - intended change');axis(ax,crop);mark(ax,box);
map(s.grid.matched_error,[-1e-8 1e-8],sprintf('Matched reconstruction residual (max %.2g)',max(abs(s.grid.matched_error(:)))));
finish(f,fullfile(folder,'03_insertion_errors.png'),4);
end
function [box,crop]=lesionBox(mask)
[rows,cols]=find(mask);box=[min(cols)-.5 min(rows)-.5 max(cols)-min(cols)+1 max(rows)-min(rows)+1];
crop=[max(1,min(cols)-20) min(512,max(cols)+20) max(1,min(rows)-20) min(512,max(rows)+20)];
end
function outlines(ax,s,showLesion)
if nargin<3,showLesion=true;end
hold(ax,'on');contour(ax,double(s.muscleROI),[.5 .5],'Color',[0 .75 .85],'LineWidth',1.2);
if showLesion,contour(ax,double(s.lesionMask),[.5 .5],'Color',[1 .3 .1],'LineWidth',1.2);end
end
function ax=ct(a,label,ax)
if nargin<3,ax=nexttile;end
ax=map(double(a)-8192,[-200 300],label,ax);c=colorbar(ax);c.Label.String='Stored value - 8192 (assumed; not HU)';
end
function ax=map(a,limits,label,ax)
if nargin<4,ax=nexttile;end
h=imagesc(ax,a,limits);axis(ax,'image');axis(ax,'off');
colormap(ax,gray(256));colorbar(ax);title(ax,label);assert(isequaln(h.CData,a));
end
function mark(ax,box)
hold(ax,'on');rectangle(ax,'Position',box,'EdgeColor',[1 .3 .1],'LineWidth',1.1);
end
function finish(f,target,expectedImages)
assert(numel(findall(f,'Type','image'))==expectedImages);
% White labels for dark slides. Keep image CData and color limits unchanged.
set(findall(f,'Type','text'),'Color','w');
set(findall(f,'Type','textbox'),'Color','w');
set(findall(f,'Type','colorbar'),'Color','w');
set(findall(f,'Type','axes'),'Color','none','XColor','w','YColor','w');
layouts=findall(f,'-isa','matlab.graphics.layout.TiledChartLayout');
for k=1:numel(layouts)
 layouts(k).Title.Color='w';layouts(k).Subtitle.Color='w';
end
drawnow;
% Render a fixed canvas over black and white to recover PNG alpha, including
% antialiased text. print avoids exportgraphics' background-dependent crop.
% Opaque image pixels agree in both renders, even pure white anatomy/masks.
cache=tempname(fileparts(target));mkdir(cache);guard=onCleanup(@()removeCache(cache));
blackPath=fullfile(cache,'black.png');whitePath=fullfile(cache,'white.png');
set(f,'InvertHardcopy','off','PaperPositionMode','auto','Color','k');
print(f,blackPath,'-dpng','-r160');
set(f,'Color','w');print(f,whitePath,'-dpng','-r160');close(f);
black=im2double(imread(blackPath));white=im2double(imread(whitePath));
assert(isequal(size(black),size(white)),'Background renders must align.');
coverage=1-median(white-black,3);coverage=max(0,min(1,coverage));
rgb=black./max(coverage,1/255);rgb=max(0,min(1,rgb));
alpha=im2uint8(coverage);assert(any(alpha(:)==0) && any(alpha(:)==255));
% Check compositing accuracy before quantizing the straight-alpha PNG.
assert(max(abs(rgb.*coverage-black),[],'all')<=2/255);
assert(max(abs(rgb.*coverage+1-coverage-white),[],'all')<=2/255);
imwrite(im2uint8(rgb),target,'Alpha',alpha);
[~,~,savedAlpha]=imread(target);assert(isequal(savedAlpha,alpha));
clear guard
info=imfinfo(target);assert(info.Width>1000 && info.Height>500);
end
function installHelper(code,startText,endText,newSignature,target)
first=strfind(code,startText);last=strfind(code,endText);assert(isscalar(first)&&isscalar(last)&&first<last);
body=strrep(code(first:last-1),startText,newSignature);
fid=fopen(target,'w');assert(fid>=0);fprintf(fid,'%s',body);fclose(fid);
end
function value=relative(a,b)
value=norm(a(:)-b(:))/max(norm(b(:)),eps);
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
% Only this invocation's tempname directory contains these disposable copies.
if isfolder(cache),rmdir(cache,'s');end
end
