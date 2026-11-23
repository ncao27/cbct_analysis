function validate_case_a_registration(stage)
% Case A: content-matched DEL -> PV; global translation then local demons.
% Run compute, inspect ignored figures/arrays, then metrics for the small report.
% No DICOM origins/spacing: this is NOT whole-volume physical registration.
if nargin<1,stage='compute';end
out=fileparts(mfilename('fullpath'));root=fileparts(fileparts(out));addpath(root);
result=fullfile(out,'registration_arrays.mat');
if strcmp(stage,'metrics')
 s=load(result,'metrics','metadata');target=fullfile(out,'05_metrics.json');
 fid=fopen(target,'w');assert(fid>=0);fprintf(fid,'%s\n',jsonencode(s,'PrettyPrint',true));fclose(fid);
 check=jsondecode(fileread(target));assert(check.metrics.phase_2d.fold_fraction==0);return
end
assert(strcmp(stage,'compute'));
audit=load(fullfile(root,'images/registration_algorithm_audit/audit_arrays.mat'),'report');
assert(startsWith(audit.report.status,'PASS:'),'Run tests/audit_demons_registration first.');
compositionSelfTest();
pvPath=fullfile(root,'lesion_insertion_project/cases without lesion/case a/ABD PEL AX 3 PV_40cm_512x512x206.raw');
delPath=fullfile(root,'lesion_insertion_project/cases without lesion/case a/ABD PEL AX 3 DEL_40cm_512x512x155.raw');
pv=readVolume(pvPath,206);del=readVolume(delPath,155);moving=double(del(:,:,71));
scores=zeros(206,1);template=imresize(boneFeature(moving),[128 128]);
for k=1:206
 c=normxcorr2(template,imresize(boneFeature(pv(:,:,k)),[128 128]));
 scores(k)=max(c(116:140,116:140),[],'all');
end
[score,fixedSlice]=max(scores);assert(fixedSlice==100,'Slice match changed: inspect anatomy before continuing.');
fixed=double(pv(:,:,fixedSlice));
[forwardTranslation,peak]=estimateTranslation(boneFeature(fixed),boneFeature(moving),32);
fprintf('PV %d <- DEL 71; score %.4f; moving-to-fixed translation [%.4f %.4f] pixels\n',fixedSlice,score,forwardTranslation);
% Verify the estimator's sign on a known image shift before patient registration.
controlFeature=boneFeature(fixed);controlMoved=imtranslate(controlFeature,[12 -3],'OutputView','same','FillValues',0);
controlEstimate=estimateTranslation(controlFeature,controlMoved,32);
assert(norm(controlEstimate-[-12 3])<.1,'Initial translation estimator convention failed.');
t=tic;two=registerPair(fixed,moving,forwardTranslation);seconds=toc(t);
roi=imerode(bodyMask(fixed),strel('disk',5,0)) & two.commonValid;
metrics=struct;metrics.phase_2d=quality2(fixed,moving,two,roi);
metrics.phase_2d.seconds=seconds;metrics.phase_2d.initial_translation_peak_correlation=peak;
metrics.phase_2d.slice_match_correlation=score;
metrics.phase_2d.known_translation_estimator_error_pixels=norm(controlEstimate-[-12 3]);
% Reverse consistency is a diagnostic, not a ground-truth displacement error.
reverse=registerPair(moving,fixed,-forwardTranslation);
[x,y]=meshgrid(1:512,1:512);qx=x+two.totalD(:,:,1);qy=y+two.totalD(:,:,2);
reverseX=interp2(reverse.totalD(:,:,1),qx,qy,'linear',NaN);
reverseY=interp2(reverse.totalD(:,:,2),qx,qy,'linear',NaN);
reverseSupport=interp2(double(reverse.valid),qx,qy,'linear',0)>.999999;
consistency=hypot(two.totalD(:,:,1)+reverseX,two.totalD(:,:,2)+reverseY);
consistencyROI=roi & reverseSupport & isfinite(consistency);
metrics.phase_2d.reverse_consistency=struct('evaluation_pixels',nnz(consistencyROI), ...
 'median_pixels',median(consistency(consistencyROI)),'p95_pixels',prctile(consistency(consistencyROI),95), ...
 'maximum_pixels',max(consistency(consistencyROI)),'reverse_fold_fraction',reverse.info.NonpositiveJacobianFraction);

% Local slab only. Preserve slice count; resize only the in-plane grid.
fixed3=imresize3(single(pv(:,:,92:108)),[256 256 17],'linear');
moving3=imresize3(single(del(:,:,63:79)),[256 256 17],'linear');
t=tic;three=registerPair(fixed3,moving3,[forwardTranslation/2 0]);seconds3=toc(t);
roi3=false(size(fixed3));
for k=3:15,roi3(:,:,k)=imerode(bodyMask(fixed3(:,:,k)),strel('disk',3,0));end
roi3=roi3 & three.commonValid;
metrics.slab_3d=quality3(fixed3,moving3,three,roi3);metrics.slab_3d.seconds=seconds3;
metrics.slab_3d.fixed_slices=[92 108];metrics.slab_3d.moving_slices=[63 79];
metrics.slab_3d.grid=[256 256 17];
metrics.checks=struct('audit_completed_before_registration',true, ...
 'composition_matches_analytic_2d_and_3d',true,'output_samples_original_moving_once',true, ...
 'outside_support_is_nan',all(isnan(two.registered(~two.valid)))&&all(isnan(three.registered(~three.valid))), ...
 'no_detected_folds',two.info.NonpositiveJacobianFraction==0&&three.info.NonpositiveJacobianFraction==0, ...
 'body_overlap_improved',metrics.phase_2d.final.body_dice>metrics.phase_2d.before.body_dice, ...
 'bright_overlap_improved',metrics.phase_2d.final.bright_dice>metrics.phase_2d.before.bright_dice, ...
 'propagated_edges_improved',metrics.phase_2d.final.propagated_edge_distance_pixels<metrics.phase_2d.before.propagated_edge_distance_pixels);
metadata=struct('fixed_phase','portal venous','moving_phase','delayed','case','A', ...
 'fixed_slice',100,'moving_slice',71,'encoding','Inferred big-endian uint16 from file lengths; reported float32 conflicts with two bytes per voxel.', ...
 'orientation','Raw MATLAB slices transposed before registration; x=columns, y=rows, z=slices.', ...
 'inplane_fov_mm',400,'native_pixel_spacing_mm',400/512,'reported_slice_thickness_mm',3, ...
 'spatial_limit','Missing DICOM origins/directions/confirmed slice spacing. Content-matched 2D and local slab experiment, not whole-volume physical registration. 3D smoothing is in anisotropic voxel units.', ...
 'phase_limit','PV and DEL are both post-contrast. This does not validate pre-injection versus post-injection registration.', ...
 'intensity_units','Stored pixel values, not calibrated HU. Display only: subtract assumed offset 8192, window [-200,300].', ...
 'method','Bounded normalized cross-correlation of bright-structure features for global translation, then unchanged default local-normalized demons.', ...
 'composition','Forward initial translation t; backward total D(x)=residualD(x)-t. Final values sample ORIGINAL moving image at x+D(x) once.', ...
 'slice_selection','Scan all 206 PV slices with bright-structure correlation allowing +/-48 native pixels. Highest score for DEL71 is PV100; visually inspect.', ...
 'analysis_thresholds','Slice/translation features: clip stored-8450 to [0,1000], exclude peripheral/table region. Body >7700 largest filled component; bright >8650 within body. Edges: clipped [7400,8800], Gaussian1, Canny [.05,.15]. Not calibrated tissue segmentations.', ...
 'evaluation','Before, translation-only and final metrics use identical common-valid masks/ROIs. Body/bright Dice use common-valid image support; intensity/edge metrics use eroded fixed body. Intensity mismatch includes real contrast changes.', ...
 'contrast_warning','Synthetic zero-motion enhancement causes up to 3.10 pixels spurious default-demons motion. Better similarity and positive Jacobians do not establish anatomical truth.', ...
 'settings',two.info.Options,'matlab_version',version);
% Save all diagnostics before quality assertions so failures remain inspectable.
save(result,'fixed','moving','two','reverse','consistency','consistencyROI','roi','scores', ...
 'fixed3','moving3','three','roi3','metrics','metadata','-v7.3');
render(out,fixed,moving,two,roi,consistency,consistencyROI,fixed3,moving3,three);
disp(jsonencode(metrics,'PrettyPrint',true));
assert(metrics.checks.outside_support_is_nan && metrics.checks.no_detected_folds);
assert(metrics.checks.body_overlap_improved && metrics.checks.bright_overlap_improved && metrics.checks.propagated_edges_improved, ...
 'Structural quality gate failed; inspect saved results, do not call this registration validated.');
fprintf('PASS: Case A software/support/fold and structural-improvement checks. Anatomical accuracy remains unproven.\n');
end

function v=readVolume(path,n)
entry=dir(path);assert(entry.bytes==512*512*n*2);fid=fopen(path,'r','b');assert(fid>=0);
clean=onCleanup(@()fclose(fid));v=permute(reshape(fread(fid,inf,'uint16=>uint16'),512,512,n),[2 1 3]);
end
function a=boneFeature(v)
a=min(max(double(v)-8450,0),1000);a(1:40,:)=0;a(437:end,:)=0;a(:,1:40)=0;a(:,473:end)=0;
end
function [shift,peak]=estimateTranslation(fixed,moving,bound)
c=normxcorr2(moving,fixed);origin=size(moving);rows=origin(1)+(-bound:bound);cols=origin(2)+(-bound:bound);
search=c(rows,cols);[peak,index]=max(search(:));[r,q]=ind2sub(size(search),index);
assert(r>1&&r<size(search,1)&&q>1&&q<size(search,2),'Translation peak hits search boundary.');
r=rows(r);q=cols(q);shift=[q-origin(2)+subpixel(c(r,q-1:q+1)),r-origin(1)+subpixel(c(r-1:r+1,q)')];
end
function d=subpixel(v)
den=v(1)-2*v(2)+v(3);if abs(den)<eps,d=0;else,d=.5*(v(1)-v(3))/den;end
d=min(max(d,-.5),.5);
end
function s=registerPair(fixed,moving,t)
nd=ndims(fixed);initialD=zeros([size(fixed) nd]);
for c=1:nd,ix=repmat({':'},1,nd+1);ix{end}=c;initialD(ix{:})=-t(c);end
[initial,initialValid]=sampleOriginal(moving,initialD,'linear');
% Fill is only for estimating features; unsupported final samples stay NaN.
featureMoving=initial;featureMoving(~initialValid)=0;
[~,residualD,info]=demons_iodine_registration(fixed,featureMoving);
totalD=residualD+initialD;[registered,valid]=sampleOriginal(moving,totalD,'linear');
% Independent MATLAB resampler verifies both component ordering and intensity preservation.
check=imwarp(double(moving),totalD,'linear','FillValues',0,'SmoothEdges',false);
err=max(abs(check(valid)-registered(valid)));assert(err<1e-8);
s=struct('initial',initial,'initialD',initialD,'initialValid',initialValid, ...
 'residualD',residualD,'totalD',totalD,'registered',registered,'valid',valid, ...
 'commonValid',initialValid & valid,'info',info,'forward_initial_translation',t,'independent_warp_max_abs',err);
end
function [r,valid]=sampleOriginal(a,D,method)
if ismatrix(a)
 [x,y]=meshgrid(1:size(a,2),1:size(a,1));qx=x+D(:,:,1);qy=y+D(:,:,2);
 valid=qx>=1 & qx<=size(a,2) & qy>=1 & qy<=size(a,1);
 r=interp2(double(a),qx,qy,method,NaN);
else
 [x,y,z]=meshgrid(1:size(a,2),1:size(a,1),1:size(a,3));
 qx=x+D(:,:,:,1);qy=y+D(:,:,:,2);qz=z+D(:,:,:,3);
 valid=qx>=1 & qx<=size(a,2) & qy>=1 & qy<=size(a,1) & qz>=1 & qz<=size(a,3);
 r=interp3(double(a),qx,qy,qz,method,NaN);
end
r(~valid)=NaN;
end
function compositionSelfTest()
% Analytic coordinate map: T_initial(T_residual(x))=x+residual(x)-t.
[x,y]=meshgrid(1:40,1:32);a=2*x+3*y;residual=cat(3,.3*sin(y/9),.4*cos(x/8));t=[-4 2];
total=residual-reshape(t,1,1,2);[r,valid]=sampleOriginal(a,total,'linear');
truth=2*(x+residual(:,:,1)-t(1))+3*(y+residual(:,:,2)-t(2));assert(max(abs(r(valid)-truth(valid)))<1e-10);
[x,y,z]=meshgrid(1:24,1:20,1:16);a=2*x+3*y+5*z;t=[-2 1 .5];
residual=cat(4,.3*sin(y/9),.4*cos(x/8),.2*sin(z/6));total=residual-reshape(t,1,1,1,3);
[r,valid]=sampleOriginal(a,total,'linear');truth=2*(x+total(:,:,:,1))+3*(y+total(:,:,:,2))+5*(z+total(:,:,:,3));
assert(max(abs(r(valid)-truth(valid)))<1e-10);
end
function m=quality2(f,moving,s,roi)
body=bodyMask(f);mbody=bodyMask(moving);fb=f>8650 & body;mb=moving>8650 & mbody;
fe=edges(f)&roi;me=edges(moving);fields={zeros(size(s.totalD)),s.initialD,s.totalD};
images={moving,s.initial,s.registered};names={'before','translation_only','final'};
for k=1:3
 wb=sampleOriginal(mbody,fields{k},'nearest')>.5;bright=sampleOriginal(mb,fields{k},'nearest')>.5;
 propagated=sampleOriginal(me,fields{k},'nearest')>.5;v=images{k};delta=v(roi)-f(roi);
 m.(names{k})=struct('body_dice',dice(body & s.commonValid,wb & s.commonValid), ...
 'bright_dice',dice(fb & s.commonValid,bright & s.commonValid),'phase_rmse',sqrt(mean(delta.^2)), ...
 'phase_mae',mean(abs(delta)),'propagated_edge_distance_pixels',edgeDistance(fe,propagated&roi), ...
 'redetected_edge_distance_pixels',edgeDistance(fe,edges(v)&roi));
end
m.evaluation_pixels=nnz(roi);m.initial_translation_forward_pixels=s.forward_initial_translation;
m.min_jacobian=s.info.MinJacobian;m.fold_fraction=s.info.NonpositiveJacobianFraction;
m.valid_fraction=nnz(s.valid)/numel(s.valid);m.common_valid_fraction=nnz(s.commonValid)/numel(s.commonValid);
mag=hypot(s.totalD(:,:,1),s.totalD(:,:,2));res=hypot(s.residualD(:,:,1),s.residualD(:,:,2));
m.body_median_total_displacement_pixels=median(mag(roi));m.body_p95_total_displacement_pixels=prctile(mag(roi),95);
m.body_median_residual_displacement_pixels=median(res(roi));m.body_p95_residual_displacement_pixels=prctile(res(roi),95);
m.feature_rmse_before_local=s.info.FeatureRMSEBefore;m.feature_rmse_after_local=s.info.FeatureRMSEAfter;
m.independent_warp_max_abs=s.independent_warp_max_abs;
m.jacobian_diagnostics=jacobianDiagnostics(s.totalD,roi,s.info.MinJacobian);
end
function m=quality3(f,moving,s,roi)
m=struct;images={moving,s.initial,s.registered};names={'before','translation_only','final'};
body=false(size(f));movingBody=body;
for k=1:size(f,3),body(:,:,k)=bodyMask(f(:,:,k));movingBody(:,:,k)=bodyMask(moving(:,:,k));end
fixedBright=f>8650 & body;movingBright=moving>8650 & movingBody;
support=s.commonValid;support(:,:,[1:2 16:17])=false;
fields={zeros(size(s.totalD)),s.initialD,s.totalD};
for k=1:3
 delta=double(images{k}(roi))-double(f(roi));
 warpedBody=sampleOriginal(movingBody,fields{k},'nearest')>.5;
 warpedBright=sampleOriginal(movingBright,fields{k},'nearest')>.5;
 m.(names{k})=struct('phase_rmse',sqrt(mean(delta.^2)),'phase_mae',mean(abs(delta)), ...
 'body_dice',dice(body & support,warpedBody & support), ...
 'bright_dice',dice(fixedBright & support,warpedBright & support));
end
m.evaluation_voxels=nnz(roi);m.initial_translation_forward_voxels=s.forward_initial_translation;
m.min_jacobian=s.info.MinJacobian;m.fold_fraction=s.info.NonpositiveJacobianFraction;
m.valid_fraction=nnz(s.valid)/numel(s.valid);m.common_valid_fraction=nnz(s.commonValid)/numel(s.commonValid);
m.feature_rmse_before_local=s.info.FeatureRMSEBefore;m.feature_rmse_after_local=s.info.FeatureRMSEAfter;
m.independent_warp_max_abs=s.independent_warp_max_abs;
mag=sqrt(sum(s.residualD.^2,4));m.body_p95_residual_voxels=prctile(mag(roi),95);
dz=s.residualD(:,:,:,3);m.body_p95_absolute_slice_displacement=prctile(abs(dz(roi)),95);
m.jacobian_diagnostics=jacobianDiagnostics(s.totalD,roi,s.info.MinJacobian);
end
function m=jacobianDiagnostics(D,roi,expectedMinimum)
if ndims(D)==3
 [ux,uy]=gradient(D(:,:,1));[vx,vy]=gradient(D(:,:,2));J=(1+ux).*(1+vy)-uy.*vx;
else
 [ux,uy,uz]=gradient(D(:,:,:,1));[vx,vy,vz]=gradient(D(:,:,:,2));[wx,wy,wz]=gradient(D(:,:,:,3));
 J=(1+ux).*((1+vy).*(1+wz)-vz.*wy)-uy.*(vx.*(1+wz)-vz.*wx)+uz.*(vx.*wy-(1+vy).*wx);
end
[minimum,ix]=min(J(:));assert(abs(minimum-expectedMinimum)<1e-10);
m=struct('minimum_in_body_roi',min(J(roi)),'maximum_in_body_roi',max(J(roi)), ...
 'body_percentiles_1_5_50_95_99',prctile(J(roi),[1 5 50 95 99]), ...
 'body_fraction_below_0p2',mean(J(roi)<.2),'body_fraction_above_5',mean(J(roi)>5), ...
 'global_minimum_is_in_body_roi',roi(ix));
end
function b=bodyMask(a),b=imfill(bwareafilt(a>7700,1),'holes');end
function w=window(a),w=min(max((double(a)-7400)/1400,0),1);w(~isfinite(w))=0;end
function e=edges(a),e=edge(imgaussfilt(window(a),1),'Canny',[.05 .15]);end
function d=edgeDistance(a,b)
if ~any(a(:))||~any(b(:)),d=NaN;return;end
da=bwdist(a);db=bwdist(b);d=mean([da(b);db(a)]);
end
function render(out,fixed,moving,s,roi,consistency,consistencyROI,f3,m3,s3)
f=figure('Visible','off','Color','w','Position',[20 20 1500 900]);t=tiledlayout(f,2,3,'Padding','loose');
title(t,{'Case A: delayed to portal venous','Display: stored values - 8192 (assumed offset), window [-200,300]; not calibrated HU'});
grayPanel(fixed,'Fixed: PV slice 100');grayPanel(moving,'Moving: DEL slice 71');grayPanel(s.registered,'DEL after translation + demons');
overlay(fixed,moving,'Before: PV green / DEL magenta');overlay(fixed,s.initial,'After whole-image translation');overlay(fixed,s.registered,'After translation + demons');
drawnow;exportgraphics(f,fullfile(out,'01_registration_comparison.png'),'Resolution',130);close(f);
f=figure('Visible','off','Color','w','Position',[20 20 1550 550]);t=tiledlayout(f,1,3,'Padding','loose');
title(t,'DEL minus PV on identical valid support: includes genuine phase/contrast differences');
views={moving,s.initial,s.registered};labels={'Before','Translation only','Translation + demons'};
for k=1:3,a=views{k}-fixed;a(~s.commonValid)=NaN;mapPanel(a,[-200 200],[labels{k} ': stored-unit difference'],gray);end
drawnow;exportgraphics(f,fullfile(out,'02_phase_subtractions.png'),'Resolution',130);close(f);
f=figure('Visible','off','Color','w','Position',[20 20 1450 850]);t=tiledlayout(f,2,3,'Padding','loose');
title(t,'Registration diagnostics: positive Jacobians and consistency do not establish anatomical accuracy');
mapPanel(hypot(s.totalD(:,:,1),s.totalD(:,:,2)),[0 18],'Total sampling displacement (pixels)',parula);
mapPanel(hypot(s.residualD(:,:,1),s.residualD(:,:,2)),[0 8],'Residual demons displacement (pixels)',parula);
[ux,uy]=gradient(s.totalD(:,:,1));[vx,vy]=gradient(s.totalD(:,:,2));J=(1+ux).*(1+vy)-uy.*vx;
mapPanel(J,[0 2],'Jacobian of total sampling map',parula);
c=consistency;c(~consistencyROI)=NaN;mapPanel(c,[0 3],'Forward/reverse inconsistency (pixels)',parula);
mapPanel(double(roi),[0 1],'Common evaluation ROI',gray);
ax=nexttile;image(ax,displayRGB(s.registered));axis(ax,'image');axis(ax,'off');hold(ax,'on');
[x,y]=meshgrid(1:20:512);ix=1:20:512;quiver(ax,x,y,s.residualD(ix,ix,1),s.residualD(ix,ix,2),0,'y');title(ax,'Residual backward vectors (unscaled)');
drawnow;exportgraphics(f,fullfile(out,'03_deformation_checks.png'),'Resolution',130);close(f);
f=figure('Visible','off','Color','w','Position',[20 20 1500 900]);t=tiledlayout(f,2,3,'Padding','loose');
title(t,{'Exploratory local 3D slab: PV 92-108 / DEL 63-79, grid 256 x 256 x 17','No DICOM positions or confirmed slice spacing; not whole-volume physical registration'});
grayPanel(f3(:,:,9),'PV slab center');grayPanel(m3(:,:,9),'DEL slab center before');grayPanel(s3.registered(:,:,9),'DEL slab center after');
overlay(f3(:,:,9),m3(:,:,9),'Before: PV green / DEL magenta');overlay(f3(:,:,9),s3.initial(:,:,9),'Translation only');overlay(f3(:,:,9),s3.registered(:,:,9),'Translation + 3D demons');
drawnow;exportgraphics(f,fullfile(out,'04_local_slab.png'),'Resolution',130);close(f);
end
function grayPanel(a,label),mapPanel(double(a)-8192,[-200 300],label,gray);end
function mapPanel(a,limits,label,cmap)
ax=nexttile;h=imagesc(ax,a,limits);h.AlphaData=isfinite(a);set(ax,'Color','k');axis(ax,'image');axis(ax,'off');colormap(ax,cmap);colorbar(ax);title(ax,label);
end
function rgb=displayRGB(a)
w=min(max((double(a)-8192+200)/500,0),1);w(~isfinite(w))=0;rgb=repmat(w,1,1,3);
end
function overlay(f,m,label)
ax=nexttile;a=displayRGB(f);b=displayRGB(m);valid=isfinite(m);a=a(:,:,1);b=b(:,:,1);a(~valid)=0;
image(ax,cat(3,b,a,b));axis(ax,'image');axis(ax,'off');title(ax,label);
end
