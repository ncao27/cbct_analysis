function prepare_reconstruction_projections(stage)
% Presentation exports from corrected results; no new/relocated insertions.
% Stages: reconstruction, figures, projections, metrics. Patient outputs remain ignored.
% Eight projections are freshly evaluated using the validated projector body.
% Presentation selection: grid bandwidth, matching the owner's chosen panels.
if nargin<1,stage='reconstruction';end
out=fileparts(mfilename('fullpath'));root=fileparts(fileparts(out));
source=fullfile(root,'images/direct_reference_case_b_del_slice071/07_arrays.mat');
insertionFolder=fullfile(out,'02_insertions/case_b_existing_placement');
projectionFolder=fullfile(out,'04_projections/case_b_del_slice071');
if strcmp(stage,'figures')
 % Title/layout-only regeneration leaves saved numerical results untouched.
 s=load(fullfile(insertionFolder,'arrays.mat'),'healthy','imageDomain','lesionMask','grid');
 renderSet(insertionFolder,'FBP: grid-derived bandwidth',s.healthy,s.imageDomain,s.lesionMask,s.grid);
 return
end
if strcmp(stage,'metrics')
 a=load(fullfile(insertionFolder,'arrays.mat'),'metrics','metadata');
 p=load(fullfile(projectionFolder,'profiles.mat'),'checks','metadata');
 payload=struct('insertion',a,'projections',p, ...
  'case_a_insertion','Deferred at owner request: wait for location instructions before changing or adding insertions.', ...
  'registration','Existing audited results copied exactly. No demons implementation defect was found; no Case B correction was needed.');
 fid=fopen(fullfile(out,'metrics.json'),'w');assert(fid>=0);
 fprintf(fid,'%s\n',jsonencode(payload,'PrettyPrint',true));fclose(fid);return
end
if strcmp(stage,'reconstruction')
 fields={'healthy','image_domain','lesion_patch','lesion_mask','lesion_delta','interior_mask','central_mask', ...
  'unwindowed_healthy','unwindowed_insertion','unwindowed_matched_image', ...
  'healthy_reconstruction','projection_domain','matched_image_domain','metrics'};
 s=load(source,fields{:});
 healthy=double(s.healthy)';imageDomain=double(s.image_domain)';lesionMask=s.lesion_mask';
 lesionPatch=s.lesion_patch';lesionDelta=s.lesion_delta';
 assert(isequal(healthy+lesionDelta,imageDomain));
 assert(isequal(healthy(~lesionMask),imageDomain(~lesionMask)) && nnz(lesionMask)==246);
 assert(isequal(imageDomain(lesionMask),lesionPatch(lesionPatch~=0)));
 native=makeSet(s.unwindowed_healthy',s.unwindowed_insertion',s.unwindowed_matched_image',healthy,imageDomain,lesionDelta);
 grid=makeSet(s.healthy_reconstruction',s.projection_domain',s.matched_image_domain',healthy,imageDomain,lesionDelta);
 masks=struct('all_pixels',true(512),'interior',s.interior_mask','central150mm',s.central_mask','lesion',lesionMask);
 metrics=struct('reference_bandwidth',measure(native,masks),'grid_bandwidth',measure(grid,masks));
 assert(abs(metrics.reference_bandwidth.healthy.all_pixels.rmse-s.metrics.unwindowed_corrected.all_pixels.rmse)<1e-9);
 assert(abs(metrics.reference_bandwidth.insertion.lesion.rmse-s.metrics.unwindowed_insertion.lesion.rmse)<1e-9);
 assert(abs(metrics.reference_bandwidth.incremental.lesion.rmse-s.metrics.unwindowed_incremental_lesion.lesion.rmse)<1e-9);
 assert(abs(metrics.grid_bandwidth.insertion.lesion.rmse-s.metrics.grid_bandwidth_insertion.lesion.rmse)<1e-9);
 assert(metrics.reference_bandwidth.matched.all_pixels.max_absolute<1e-6 && metrics.grid_bandwidth.matched.all_pixels.max_absolute<1e-6);
 metadata=struct('case','Case B DEL slice 71','source','images/direct_reference_case_b_del_slice071/07_arrays.mat', ...
  'status','Existing illustrative placement only. Not an approved muscle location. No new or moved insertion.', ...
  'lesion','Case A S13_I137_DEL_19x18.raw; 246 nonzero pixels; original values and 1:1 pixel mapping retained.', ...
  'display_patch_rows',[251 268],'display_patch_columns',[166 184], ...
  'array_orientation','All arrays in this presentation MAT use display orientation: row vertical, column horizontal.', ...
  'primary_filter','Grid-derived ramp bandwidth: matches the owner-selected Updated FBP: grid-bandwidth result and Projection insertion: grid bandwidth panels.', ...
  'primary_source_fields',{{'healthy_reconstruction','projection_domain','matched_image_domain'}}, ...
  'primary_array_field','grid','primary_metrics_field','grid_bandwidth', ...
  'reference_filter_control','Original reference-bandwidth arrays/metrics retained as numerical controls only; not rendered in the presentation figures.', ...
  'units','Stored pixel values, not calibrated HU. Display only: assumed offset 8192 and window [-200,300].', ...
  'errors','Insertion: projection reconstruction minus direct image replacement. Matched: projection reconstruction minus reconstructed image replacement. Incremental: (projection reconstruction - healthy reconstruction) - intended lesion delta.', ...
  'computation','Numerical arrays reused unchanged; only layout and error summaries regenerated. No baseline correction, gain fitting, denoising or new insertion.');
 if ~isfolder(insertionFolder),mkdir(insertionFolder);end
 save(fullfile(insertionFolder,'arrays.mat'),'healthy','imageDomain','lesionPatch','lesionMask','lesionDelta','native','grid','masks','metrics','metadata','-v7.3');
 % These are precisely the arrays used in the two selected source panels.
 assert(isequal(grid.healthy_reconstruction,s.healthy_reconstruction'));
 assert(isequal(grid.projection_insertion,s.projection_domain'));
 assert(isequal(grid.matched_image_reconstruction,s.matched_image_domain'));
 renderSet(insertionFolder,'FBP: grid-derived bandwidth',healthy,imageDomain,lesionMask,grid);
 % Standalone lesion and a larger labeled view suitable for slides.
 originalFolder=fullfile(out,'01_originals');if ~isfolder(originalFolder),mkdir(originalFolder);end
 preview=uint8(round(255*min(max((lesionPatch-8192+200)/500,0),1)));
 target=fullfile(originalFolder,'lesion_case_a_s13_i137_del.png');imwrite(preview,target);assert(isequal(imread(target),preview));
 f=figure('Visible','off','Color','w','Position',[20 20 1050 550]);t=tiledlayout(f,1,2,'Padding','loose');
 title(t,{'Original segmented lesion: Case A S13 I137 DEL','19 columns x 18 rows; physical pixel spacing unknown'});
 ct(lesionPatch,'Lesion source: assumed-offset display');map(double(lesionPatch~=0),[0 1],'Nonzero source mask: 246 pixels');
 finish(f,fullfile(insertionFolder,'04_lesion_source_and_mask.png'),2);
 fprintf('PASS: corrected insertion/reconstruction arrays and metrics reused without changing placement.\n');
elseif strcmp(stage,'projections')
 s=load(source,'healthy','healthy_projections','metadata');g=s.metadata.geometry;
 assert(g.views==2000 && g.detector_elements==2480 && g.fov_mm==400 && g.source_to_isocenter_mm==750 && g.source_to_detector_mm==1200);
 anglesDegrees=0:45:315;viewIndices=1+anglesDegrees*g.views/360;assert(all(viewIndices==fix(viewIndices)));
 % Use the actual validated helper text, avoiding a second numerical implementation.
 code=fileread(fullfile(root,'images/direct_reference_case_b_del_slice071/validate_reference_numerics.m'));
 first=strfind(code,'function p=project(');last=strfind(code,'function ph=phantomChecks(');
 assert(isscalar(first)&&isscalar(last)&&first<last);
 helper=strrep(code(first:last-1),'function p=project(','function p=presentation_project(');
 cache=tempname;mkdir(cache);fid=fopen(fullfile(cache,'presentation_project.m'),'w');assert(fid>=0);fprintf(fid,'%s',helper);fclose(fid);
 addpath(cache);pathCleanup=onCleanup(@()rmpath(cache));
 profiles=presentation_project(double(s.healthy),s.metadata.selected_max_step_mm,4,viewIndices,'presentation views');
 reference=s.healthy_projections(viewIndices,:);residual=profiles-reference;
 checks=struct('fresh_projection_relative_l2',norm(residual(:))/norm(reference(:)), ...
  'fresh_projection_max_absolute',max(abs(residual(:))),'finite',all(isfinite(profiles(:))), ...
  'shape_correct',isequal(size(profiles),[8 2480]),'actual_angles_degrees',(viewIndices-1)*360/g.views);
 assert(checks.fresh_projection_relative_l2<1e-12 && checks.shape_correct && checks.finite);
 assert(isequal(checks.actual_angles_degrees,anglesDegrees));
 gammaDegrees=((1:g.detector_elements)-(g.detector_elements/2+.5))*(g.detector_pitch_mm/g.source_to_detector_mm)*180/pi;
 metadata=struct('case','Case B DEL slice 71; original image without inserted lesion', ...
  'method','Validated cubic sampled-ray fan-beam projector with bounded midpoint integration and four exterior zero samples.', ...
  'angles','0:45:315 degrees are views 1:250:1751 of the unchanged 2000-view geometry. 360 duplicates 0 and is omitted.', ...
  'angle_convention','Source position in the reference reconstruction coordinates is SID*[cos(theta),sin(theta)]. Display images are transposed relative to that matrix.', ...
  'units','Line integrals in stored pixel units times mm; no HU/attenuation calibration or baseline subtraction.', ...
  'interpretation','Each angle is a one-dimensional curved-detector profile from a 2D slice. It is not a 2D detector radiograph.', ...
  'source','images/direct_reference_case_b_del_slice071/07_arrays.mat', ...
  'computation','Eight selected angles freshly projected and verified against the validated full sinogram. Sinogram overview reuses all 2000 saved views.', ...
  'geometry',g,'maximum_integration_step_mm',s.metadata.selected_max_step_mm);
 if ~isfolder(projectionFolder),mkdir(projectionFolder);end
 save(fullfile(projectionFolder,'profiles.mat'),'profiles','anglesDegrees','gammaDegrees','viewIndices','checks','metadata','helper');
 limits=[min(0,min(profiles(:))) max(profiles(:))*1.04];
 for k=1:8
  f=figure('Visible','off','Color','w','Position',[20 20 1100 600]);ax=axes(f);
  profilePanel(ax,gammaDegrees,profiles(k,:),limits,sprintf('Case B DEL slice 71 | projection %03d degrees',anglesDegrees(k)));
  exportgraphics(f,fullfile(projectionFolder,sprintf('projection_%03ddeg.png',anglesDegrees(k))),'Resolution',160);close(f);
 end
 f=figure('Visible','off','Color','w','Position',[20 20 1700 850]);t=tiledlayout(f,2,4,'Padding','loose','TileSpacing','loose');
 title(t,{'Case B: forward projections every 45 degrees','2D fan-beam model: one detector profile per angle; shared axes and scale'});
 for k=1:8,ax=nexttile(t);profilePanel(ax,gammaDegrees,profiles(k,:),limits,sprintf('%03d degrees',anglesDegrees(k)));end
 exportgraphics(f,fullfile(projectionFolder,'00_eight_angles.png'),'Resolution',160);close(f);
 f=figure('Visible','off','Color','w','Position',[20 20 1200 800]);ax=axes(f);
 imagesc(ax,gammaDegrees,(0:g.views-1)*360/g.views,s.healthy_projections);
 colormap(ax,gray(256));c=colorbar(ax);c.Label.String='Line integral (stored units x mm)';
 xlabel(ax,'Detector fan angle (degrees)');ylabel(ax,'Source angle (degrees)');
 title(ax,{'Case B DEL slice 71: full validated sinogram','All 2000 views; eight requested profiles freshly verified against these rows'});
 hold(ax,'on');for angle=anglesDegrees,yline(ax,angle,':','Color',[1 .4 0],'LineWidth',.6);end
 exportgraphics(f,fullfile(projectionFolder,'09_sinogram.png'),'Resolution',160);close(f);
 disp(checks);fprintf('PASS: eight exact requested projection angles freshly computed and verified.\n');
else
 error('Unknown stage: %s',stage);
end
end

function s=makeSet(H,P,C,healthy,imageDomain,delta)
s=struct('healthy_reconstruction',double(H),'projection_insertion',double(P),'matched_image_reconstruction',double(C), ...
 'healthy_error',double(H)-healthy,'insertion_error',double(P)-imageDomain, ...
 'matched_error',double(P)-double(C),'incremental_error',(double(P)-double(H))-delta);
names=fieldnames(s);for k=1:numel(names),a=s.(names{k});assert(isequal(size(a),[512 512])&&all(isfinite(a(:))));end
end
function metrics=measure(s,masks)
names={'healthy','insertion','matched','incremental'};regions=fieldnames(masks);
for k=1:numel(names)
 a=s.([names{k} '_error']);
 for j=1:numel(regions)
  e=a(masks.(regions{j}));metrics.(names{k}).(regions{j})=struct('pixels',numel(e),'mae',mean(abs(e)), ...
   'rmse',sqrt(mean(e.^2)),'bias',mean(e),'max_absolute',max(abs(e)));
 end
end
end
function renderSet(folder,filterLabel,healthy,imageDomain,mask,s)
[rows,cols]=find(mask);box=[min(cols)-.5 min(rows)-.5 max(cols)-min(cols)+1 max(rows)-min(rows)+1];
crop=[max(1,min(cols)-20) min(512,max(cols)+20) max(1,min(rows)-20) min(512,max(rows)+20)];
f=figure('Visible','off','Color','w','Position',[20 20 1550 600]);t=tiledlayout(f,1,3,'Padding','loose');
title(t,{'Case B DEL slice 71: healthy patient reconstruction',filterLabel});
ct(healthy,'Input image');ct(s.healthy_reconstruction,'Reconstructed image');
map(s.healthy_error,[-100 100],'Reconstruction - input (stored units)');
finish(f,fullfile(folder,'01_healthy_input_reconstruction_error.png'),3);
f=figure('Visible','off','Color','w','Position',[20 20 1550 1000]);t=tiledlayout(f,2,3,'Padding','loose');
title(t,{'Case B insertion: EXISTING placement; awaiting muscle-location instructions',filterLabel});
arrays={imageDomain,s.projection_insertion,s.matched_image_reconstruction};
labels={'Image-domain replacement (direct)','Projection-domain insertion + FBP','Image-domain replacement + FBP'};
for k=1:3,ax=ct(arrays{k},labels{k});mark(ax,box);end
for k=1:3,ax=ct(arrays{k},[labels{k} ': detail']);mark(ax,box);axis(ax,crop);end
finish(f,fullfile(folder,'02_insertion_comparison.png'),6);
f=figure('Visible','off','Color','w','Position',[20 20 1250 1050]);t=tiledlayout(f,2,2,'Padding','loose');
title(t,{'Case B existing placement: errors in stored units',filterLabel});
map(s.insertion_error,[-100 100],'Projection reconstruction - direct insertion');
ax=map(s.insertion_error,[-50 50],'Same difference: lesion detail');axis(ax,crop);mark(ax,box);
ax=map(s.incremental_error,[-25 25],'Reconstructed lesion change - intended change');axis(ax,crop);mark(ax,box);
map(s.matched_error,[-1e-8 1e-8],sprintf('Matched reconstruction residual (max %.2g)',max(abs(s.matched_error(:)))));
finish(f,fullfile(folder,'03_insertion_errors.png'),4);
end
function ax=ct(a,label)
ax=map(double(a)-8192,[-200 300],label);c=colorbar(ax);c.Label.String='Stored value - 8192 (assumed; not HU)';
end
function ax=map(a,limits,label)
ax=nexttile;h=imagesc(ax,a,limits);h.AlphaData=isfinite(a);axis(ax,'image');axis(ax,'off');
colormap(ax,gray(256));colorbar(ax);title(ax,label);assert(isequaln(h.CData,a));
end
function mark(ax,box)
hold(ax,'on');rectangle(ax,'Position',box,'EdgeColor',[1 .3 .1],'LineWidth',1.1);
end
function finish(f,target,expectedImages)
assert(numel(findall(f,'Type','image'))==expectedImages);
exportgraphics(f,target,'Resolution',160);close(f);
info=imfinfo(target);assert(info.Width>1000&&info.Height>500);
end
function profilePanel(ax,gamma,profile,limits,label)
plot(ax,gamma,profile,'LineWidth',1.5,'Color',[.05 .3 .6]);xlim(ax,[gamma(1) gamma(end)]);ylim(ax,limits);grid(ax,'on');
xlabel(ax,'Detector fan angle (degrees)');ylabel(ax,'Line integral (stored units x mm)');title(ax,label);
end
