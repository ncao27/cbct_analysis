function audit_demons_registration(stage,cache)
% Independent synthetic checks before applying demons to another patient.
% All image/field arrays and figures stay local under ignored images paths.
% Run 'compute', inspect the results, then run 'metrics' for the small report.
root=fileparts(fileparts(mfilename('fullpath')));addpath(root);
out=fullfile(root,'images','registration_algorithm_audit');
if nargin<1,stage='compute';end
if nargin<2,cache=fullfile(tempdir,'cbct_registration_algorithm_audit');end
if ~isfolder(cache),mkdir(cache);end
if ~isfolder(out),mkdir(out);end
result=fullfile(out,'audit_arrays.mat');
if strcmp(stage,'metrics')
 s=load(result,'report');fid=fopen(fullfile(out,'audit_metrics.json'),'w');assert(fid>=0);
 fprintf(fid,'%s\n',jsonencode(s.report,'PrettyPrint',true));fclose(fid);return
end
assert(strcmp(stage,'compute'));
report=struct('matlab_version',version,'scope','Synthetic software/numerical audit; not clinical accuracy validation', ...
 'limits','Motion accuracy is evaluated only on declared informative interior ROIs. Contrast-only response is diagnostic, not assumed zero.', ...
 'acceptance',struct('warp_max_abs',1e-9,'jacobian_max_abs',1e-12, ...
 'median_endpoint_2d_pixels',.5,'p95_endpoint_2d_pixels',1.5, ...
 'median_endpoint_3d_voxels',.75,'p95_endpoint_3d_voxels',2));
[x,y]=meshgrid(1:128,1:112);fixed=scene2(x,y);
[gx,gy]=gradient(fixed);roi=fixed>.15 & hypot(gx,gy)>.003 & x>12 & x<117 & y>12 & y<101;
assert(nnz(roi)>500);
[r,d,info]=demons_iodine_registration(fixed,fixed);
assert(isequal(r,fixed)&&all(d(:)==0)&&all(info.ValidMask(:))&&info.MinJacobian==1);
report.identity_2d_exact=true;
shifts=[4 -3;-3 2.5];translations=cell(2,1);
for k=1:2
 shift=shifts(k,:);moving=scene2(x-shift(1),y-shift(2));
 [r,d,info]=demons_iodine_registration(fixed,moving);
 truth=cat(3,ones(size(x))*shift(1),ones(size(y))*shift(2));
 m=fieldMetrics(fixed,moving,r,d,truth,info,roi);
 assert(m.median_endpoint<.5 && m.p95_endpoint<1.5,'2D translation recovery failed.');
 assert(m.rmse_after<m.rmse_before && m.nonpositive_jacobian_fraction==0);
 translations{k}=struct('shift',shift,'metrics',m);
end
report.translations_2d=translations;
truth2=cat(3,3+1.2*sin(2*pi*y/112),-2*ones(size(y)));
sourceY=y+2;sourceX=x-(3+1.2*sin(2*pi*sourceY/112));
moving2=scene2(sourceX,sourceY);
[registered2,D2,info2]=demons_iodine_registration(fixed,moving2);
report.nonlinear_2d=fieldMetrics(fixed,moving2,registered2,D2,truth2,info2,roi);
assert(report.nonlinear_2d.median_endpoint<.5 && report.nonlinear_2d.p95_endpoint<1.5,'2D nonlinear recovery failed.');
assert(report.nonlinear_2d.nonpositive_jacobian_fraction==0);

% External-tool agreement in intensity mode, with the same declared scaling.
[~,wrapperD]=demons_iodine_registration(fixed,moving2,'RegistrationMode','intensity','Iterations',[30 20]);
lo=min(fixed(:));span=max(fixed(:))-lo;
directD=imregdemons(single((moving2-lo)/span),single((fixed-lo)/span),[30 20], ...
 'PyramidLevels',2,'AccumulatedFieldSmoothing',1.5,'DisplayWaitbar',false);
report.direct_matlab_field_max_difference=max(abs(wrapperD(:)-directD(:)));
assert(report.direct_matlab_field_max_difference<1e-12);

% Feature images must never replace or normalize the returned source pixels.
iodine=.35*exp(-((x-87)/10).^2-((y-77)/12).^2);
source=8192+500*fixed+2000*iodine;
[returned,Dpair,pairInfo]=demons_iodine_registration(8192+500*fixed,source, ...
 'RegistrationPair',{fixed,fixed});
assert(isequal(returned,source)&&all(Dpair(:)==0)&&pairInfo.UsedRegistrationPair);
report.feature_pair_preserves_source_intensities_exactly=true;
[contrastRegistered,contrastD,contrastInfo]=demons_iodine_registration(fixed,fixed+iodine);
contrastROI=roi & contrastInfo.ValidMask;
contrastMagnitude=hypot(contrastD(:,:,1),contrastD(:,:,2));
report.contrast_only_no_true_motion=struct('median_spurious_displacement',median(contrastMagnitude(contrastROI)), ...
 'p95_spurious_displacement',prctile(contrastMagnitude(contrastROI),95), ...
 'maximum_spurious_displacement',max(contrastMagnitude(contrastROI)), ...
 'min_jacobian',contrastInfo.MinJacobian,'nonpositive_fraction',contrastInfo.NonpositiveJacobianFraction);
% Known enhancement plus motion: structural features supplied independently.
enhancedMoving=scene2(sourceX,sourceY)+.35*exp(-((sourceX-87)/10).^2-((sourceY-77)/12).^2);
[enhancedRegistered,enhancedD,enhancedInfo]=demons_iodine_registration(fixed,enhancedMoving, ...
 'RegistrationPair',{fixed,moving2});
report.structural_pair_motion=fieldMetrics(fixed+iodine,enhancedMoving,enhancedRegistered,enhancedD,truth2,enhancedInfo,roi);
assert(report.structural_pair_motion.median_endpoint<.5);

% Noncubic volumes expose x/y/z ordering errors which square 2-D tests miss.
[x3,y3,z3]=meshgrid(1:56,1:48,1:40);fixed3=scene3(x3,y3,z3);
[gx,gy,gz]=gradient(fixed3);
roi3=fixed3>.15 & sqrt(gx.^2+gy.^2+gz.^2)>.005 & x3>8 & x3<49 & y3>8 & y3<41 & z3>8 & z3<33;
assert(nnz(roi3)>500);
[r,d,info]=demons_iodine_registration(fixed3,fixed3);
assert(isequal(r,fixed3)&&all(d(:)==0)&&all(info.ValidMask(:))&&info.MinJacobian==1);
report.identity_3d_exact=true;
moving3=scene3(x3-2,y3+1,z3-1);
truth3=cat(4,2*ones(size(x3)),-ones(size(x3)),ones(size(x3)));
[registered3,D3,info3]=demons_iodine_registration(fixed3,moving3);
report.translation_3d=fieldMetrics(fixed3,moving3,registered3,D3,truth3,info3,roi3);
assert(report.translation_3d.median_endpoint<.75 && report.translation_3d.p95_endpoint<2,'3D translation recovery failed.');
assert(report.translation_3d.nonpositive_jacobian_fraction==0);
truthN=cat(4,1.5+.4*sin(2*pi*z3/40),-ones(size(x3)),.75*ones(size(x3)));
sz=z3-.75;sy=y3+1;sx=x3-(1.5+.4*sin(2*pi*sz/40));movingN=scene3(sx,sy,sz);
[rN,dN,iN]=demons_iodine_registration(fixed3,movingN);
report.nonlinear_3d=fieldMetrics(fixed3,movingN,rN,dN,truthN,iN,roi3);
assert(report.nonlinear_3d.median_endpoint<.75 && report.nonlinear_3d.p95_endpoint<2,'3D nonlinear recovery failed.');
assert(report.nonlinear_3d.nonpositive_jacobian_fraction==0);

% Test exact production helper bodies against independent analytic affine maps.
code=fileread(fullfile(root,'demons_iodine_registration.m'));
writeHelper(code,'function valid = validSamplingMask','function [minimum, nonpositiveFraction] = jacobianSummary', ...
 'validSamplingMask','cbct_audit_valid',cache);
writeHelper(code,'function [minimum, nonpositiveFraction] = jacobianSummary','function [postRegistered, D, info] = syntheticDemo', ...
 'jacobianSummary','cbct_audit_jacobian',cache);
addpath(cache);cleanPath=onCleanup(@()rmpath(cache));
A=[-.2 .3;.1 .2];affine2=cat(3,A(1,1)*x+A(1,2)*y,A(2,1)*x+A(2,2)*y);
[j,fraction]=cbct_audit_jacobian(affine2);assert(abs(j-det(eye(2)+A))<1e-12 && fraction==0);
report.affine_jacobian_2d_abs_error=abs(j-det(eye(2)+A));
A=[.10 .08 -.03;.04 -.06 .02;-.02 .05 .12];affine3=zeros([size(x3) 3]);
for k=1:3,affine3(:,:,:,k)=A(k,1)*x3+A(k,2)*y3+A(k,3)*z3;end
[j,fraction]=cbct_audit_jacobian(affine3);assert(abs(j-det(eye(3)+A))<1e-12 && fraction==0);
report.affine_jacobian_3d_abs_error=abs(j-det(eye(3)+A));
fold2=cat(3,-2*x,zeros(size(y)));[j,fraction]=cbct_audit_jacobian(fold2);assert(j==-1&&fraction==1);
fold3=cat(4,zeros(size(x3)),zeros(size(y3)),-2*z3);[j,fraction]=cbct_audit_jacobian(fold3);assert(j==-1&&fraction==1);
report.analytic_folds_detected_2d_and_3d=true;
constant3=cat(4,2.25*ones(size(x3)),-1.5*ones(size(x3)),.75*ones(size(x3)));
valid=cbct_audit_valid(constant3,size(x3));expected=x3+2.25<=56 & y3-1.5>=1 & z3+.75<=40;
assert(isequal(valid,expected));report.analytic_3d_sampling_mask_exact=true;
rejections={@()demons_iodine_registration(fixed,fixed(:,1:end-1)), ...
 @()demons_iodine_registration(ones(16),ones(16)), ...
 @()demons_iodine_registration(fixed,NaN(size(fixed))), ...
 @()demons_iodine_registration(fixed,fixed,'RegistrationPair',{fixed,ones(16)}), ...
 @()demons_iodine_registration(ones(4),ones(4),'Iterations',[10 10 10])};
for k=1:numel(rejections),assertThrows(rejections{k});end
report.invalid_inputs_rejected=numel(rejections);
report.status='PASS: implementation/convention and declared synthetic recovery checks. Contrast-induced motion remains a measured limitation.';
save(result,'report','fixed','moving2','registered2','D2','truth2','roi','fixed3','moving3','registered3','D3','truth3','roi3', ...
 'iodine','contrastRegistered','contrastD','enhancedRegistered','-v7.3');
f=figure('Visible','off','Color','w','Position',[20 20 1450 850]);cleanup=onCleanup(@()close(f));
t=tiledlayout(f,2,3,'Padding','loose','TileSpacing','loose');title(t,'Independent synthetic audit: known nonlinear motion');
panel(fixed,[0 1],'Fixed synthetic image');panel(moving2,[0 1],'Moving: analytic known deformation');
panel(registered2,[0 1],'Registered original moving intensities');
endpoint=sqrt(sum((D2-truth2).^2,3));endpoint(~roi)=NaN;panel(endpoint,[0 1.5],'Field error in declared ROI (pixels)');
panel(hypot(contrastD(:,:,1),contrastD(:,:,2)),[0 2],'Contrast alone: spurious displacement');
panel(enhancedRegistered-fixed,[-.1 .4],'Structural-feature registration: enhancement retained');
exportgraphics(f,fullfile(out,'01_known_motion.png'),'Resolution',130);
disp(report);fprintf('PASS: audit completed before patient registration.\n');
end

function a=scene2(x,y)
a=.1+.65*exp(-((x-38)/16).^2-((y-37)/17).^2) ...
 +.45*exp(-((x-87)/14).^2-((y-77)/15).^2) ...
 +.35*exp(-((x-89)/9).^2-((y-30)/10).^2) ...
 +.30*exp(-((x-39)/10).^2-((y-87)/9).^2);
end
function a=scene3(x,y,z)
a=.1+.65*exp(-((x-18)/8).^2-((y-17)/9).^2-((z-15)/7).^2) ...
 +.45*exp(-((x-39)/7).^2-((y-33)/7).^2-((z-27)/6).^2) ...
 +.35*exp(-((x-40)/5).^2-((y-15)/6).^2-((z-24)/5).^2) ...
 +.30*exp(-((x-18)/5).^2-((y-35)/5).^2-((z-25)/5).^2);
end
function m=fieldMetrics(fixed,moving,registered,D,truth,info,roi)
if ismatrix(fixed)
 [x,y]=meshgrid(1:size(fixed,2),1:size(fixed,1));qx=x+D(:,:,1);qy=y+D(:,:,2);
 expected=interp2(double(moving),qx,qy,'linear',NaN);
 valid=qx>=1 & qx<=size(fixed,2) & qy>=1 & qy<=size(fixed,1);
 endpoint=sqrt(sum((D-truth).^2,3));
else
 [x,y,z]=meshgrid(1:size(fixed,2),1:size(fixed,1),1:size(fixed,3));
 qx=x+D(:,:,:,1);qy=y+D(:,:,:,2);qz=z+D(:,:,:,3);
 expected=interp3(double(moving),qx,qy,qz,'linear',NaN);
 valid=qx>=1 & qx<=size(fixed,2) & qy>=1 & qy<=size(fixed,1) & qz>=1 & qz<=size(fixed,3);
 endpoint=sqrt(sum((D-truth).^2,4));
end
assert(isequal(valid,info.ValidMask)&&all(isnan(registered(~valid))));
warpError=max(abs(registered(valid)-expected(valid)));assert(warpError<1e-9);
roi=roi&valid;assert(nnz(roi)>500);
m=struct('evaluation_voxels',nnz(roi),'median_endpoint',median(endpoint(roi)), ...
 'p95_endpoint',prctile(endpoint(roi),95),'maximum_endpoint',max(endpoint(roi)), ...
 'rmse_before',sqrt(mean((double(moving(roi))-fixed(roi)).^2)), ...
 'rmse_after',sqrt(mean((registered(roi)-fixed(roi)).^2)), ...
 'independent_warp_max_abs',warpError,'valid_fraction',info.ValidFraction, ...
 'min_jacobian',info.MinJacobian,'nonpositive_jacobian_fraction',info.NonpositiveJacobianFraction);
fprintf('Known-motion check: median %.4f, p95 %.4f; RMSE %.5f -> %.5f\n',m.median_endpoint,m.p95_endpoint,m.rmse_before,m.rmse_after);
end
function writeHelper(code,startText,stopText,oldName,newName,cache)
first=strfind(code,startText);last=strfind(code,stopText);assert(numel(first)==1&&numel(last)==1);
body=code(first:last-1);body=strrep(body,[oldName '('],[newName '(']);
fid=fopen(fullfile(cache,[newName '.m']),'w');assert(fid>=0);fprintf(fid,'%s',body);fclose(fid);
end
function assertThrows(action)
threw=false;try,action();catch,threw=true;end
assert(threw,'Invalid input was silently accepted.');
end
function panel(a,limits,label)
ax=nexttile;artist=imagesc(ax,a,limits);artist.AlphaData=isfinite(a);axis(ax,'image');axis(ax,'off');colormap(ax,gray);colorbar(ax);title(ax,label);
end
