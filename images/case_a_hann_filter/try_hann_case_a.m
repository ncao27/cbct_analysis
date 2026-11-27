function try_hann_case_a(stage)
% Separate Case A Hann experiment; source arrays/presentation stay read-only.
if nargin<1,stage='compute';end
out=fileparts(mfilename('fullpath'));root=fileparts(fileparts(out));
names={'arrays.mat','01_healthy_input_reconstruction_error.png','02_insertion_comparison.png', ...
 '03_insertion_errors.png','04_hann_cutoff_comparison.png','05_filter_and_phantom.png','qa_overview.png'};
for k=1:numel(names)
 [status,~]=system(sprintf('git -C "%s" check-ignore -q -- "%s"',root,fullfile(out,names{k})));
 assert(status==0,'Output must be ignored.');
end
if strcmp(stage,'metrics')
 a=load(fullfile(out,'arrays.mat'),'metrics','checks','metadata','phantom');
 a.phantom=a.phantom.metrics;
 a.metadata=rmfield(a.metadata,{'numerical_helper_source','export_helper_source'});
 fid=fopen(fullfile(out,'metrics.json'),'w');assert(fid>=0);
 fprintf(fid,'%s\n',jsonencode(a,'PrettyPrint',true));fclose(fid);return
end
cache=tempname;mkdir(cache);guard=onCleanup(@()removeCache(cache));
numerical=fileread(fullfile(root,'images/case_a_stripe_diagnosis/diagnose_case_a_stripes.m'));
first=strfind(numerical,'function r=backproject(');last=strfind(numerical,'function installProjector(');
assert(isscalar(first)&&isscalar(last));helper=numerical(first:last-1);
helper=strrep(helper,'function r=backproject(','function r=hann_backproject(');
writeCode(fullfile(cache,'hann_backproject.m'),helper);
renderSource=fileread(fullfile(root,'images/presentation/insert_muscle_lesions.m'));
first=strfind(renderSource,'function finish(');last=strfind(renderSource,'function installHelper(');
assert(isscalar(first)&&isscalar(last));exporter=renderSource(first:last-1);
exporter=strrep(exporter,'function finish(','function hann_finish(');
exporter=[exporter newline 'function removeCache(cache)' newline ...
 'if isfolder(cache),rmdir(cache,''s'');end' newline 'end' newline];
writeCode(fullfile(cache,'hann_finish.m'),exporter);
addpath(cache);pathGuard=onCleanup(@()rmpath(cache));
if strcmp(stage,'compute')
 s=load(fullfile(root,'images/presentation/02_insertions/case_a_muscle/arrays.mat'));
 assert(s.metadata.geometry.views==2000 && s.metadata.geometry.detector_elements==2480);
 assert(isequal(s.placement.display_patch_columns,[440 458]));
 dx=400/512;sid=750;dg=.35/1200;
 cutoffs=[sid/(2*dx),sid/dx,1/(2*dg)];selected=2;
 assert(isequal(cutoffs(1:2),[480 960]) && cutoffs(selected)<cutoffs(3));
 [r,c]=find(s.lesionMask);rows=min(r)-20:max(r)+20;cols=min(c)-20:max(c)+20;
 check=hann_backproject(s.projectionDomainProjections,rows,cols,480,'hard','linear');
 checks.original_reproduction_max=max(abs(check-s.grid.projection_insertion(rows,cols)),[],'all');
 assert(checks.original_reproduction_max<1e-7);
 reconstructions=zeros(512,512,3);
 for k=1:3
  reconstructions(:,:,k)=hann_backproject(s.projectionDomainProjections,1:512,1:512,cutoffs(k),'hann','linear');
  fprintf('Hann projection reconstruction complete: %.6f cycles/radian\n',cutoffs(k));
 end
 healthyReconstruction=hann_backproject(s.healthyProjections,1:512,1:512,cutoffs(selected),'hann','linear');
 reconstructedDelta=hann_backproject(s.deltaProjections,1:512,1:512,cutoffs(selected),'hann','linear');
 matched=hann_backproject(s.imageDomainProjections,1:512,1:512,cutoffs(selected),'hann','linear');
 projectionReconstruction=reconstructions(:,:,selected);
 checks.additivity_max=max(abs(projectionReconstruction-healthyReconstruction-reconstructedDelta),[],'all');
 checks.matched_methods_max=max(abs(projectionReconstruction-matched),[],'all');
 assert(checks.additivity_max<1e-7 && checks.matched_methods_max<1e-7);
 masks=s.masks;masks.detail=false(512);masks.detail(rows,cols)=true;
 for k=1:3
  metrics.hann(k).cutoff_cycles_per_radian=cutoffs(k);
  metrics.hann(k).isocenter_cutoff_cycles_per_mm=cutoffs(k)/sid;
  metrics.hann(k).window_at_grid_nyquist=.5*(1+cos(pi*480/cutoffs(k)));
  metrics.hann(k).insertion=regions(reconstructions(:,:,k)-s.imageDomain,masks);
 end
 metrics.reference_hard480.insertion=regions(s.grid.projection_insertion-s.imageDomain,masks);
 metrics.selected_healthy=regions(healthyReconstruction-s.healthy,masks);
 metrics.selected_incremental=regions(projectionReconstruction-healthyReconstruction-s.lesionDelta,masks);
 phantom=phantomChecks(cutoffs,rows,cols);
 a.healthy=s.healthy;a.imageDomain=s.imageDomain;a.lesionMask=s.lesionMask;
 a.lesionPatch=s.lesionPatch;a.lesionDelta=s.lesionDelta;a.placement=s.placement;
 a.healthyReconstruction=healthyReconstruction;a.projectionReconstruction=projectionReconstruction;
 a.reconstructedDelta=reconstructedDelta;a.matchedResidual=projectionReconstruction-matched;
 a.reconstructions=reconstructions;a.cutoffs=cutoffs;a.selected=selected;a.rows=rows;a.cols=cols;
 a.metrics=metrics;a.checks=checks;a.phantom=phantom;
 a.metadata.source='images/presentation/02_insertions/case_a_muscle/arrays.mat';
 a.metadata.geometry=s.metadata.geometry;
 a.metadata.selection='Predeclared sampling-based trial: Hann zero cutoff 960 cycles/radian, half-amplitude point at 480 (image-grid Nyquist at isocenter). Not optimized against patient ground truth.';
 a.metadata.filter='Frequency response abs(f)*0.5*(1+cos(pi*f/b)) for abs(f)<=b; zero otherwise. Retains fan-beam (gamma/sin(gamma))^2 correction.';
 a.metadata.caution='The 960 and detector-Nyquist windows pass frequencies above output-grid Nyquist. They are resolution/ringing tradeoffs, not strict antialias filters; fan response is position dependent.';
 a.metadata.display='Stored value minus 8192; [-200,300] display only, not calibrated HU. Transparent canvas, white text, opaque image panels.';
 a.metadata.preserved='Same saved projections, geometry, insertion patch, mask and difference. No input offsets, baseline restoration, error-map correction or post-reconstruction denoising.';
 a.metadata.numerical_helper_source=helper;a.metadata.export_helper_source=exporter;
 a.metadata.matlab_version=version;
 save(fullfile(out,'arrays.mat'),'-struct','a','-v7.3');
 disp(checks);for k=1:3,disp(metrics.hann(k));end
elseif strcmp(stage,'figures')
 a=load(fullfile(out,'arrays.mat'));
else
 error('Unknown stage.');
end
render(a,out);
clear pathGuard guard
end

function ph=phantomChecks(cutoffs,rows,cols)
% Analytic disk projections near the lesion's location, independent of patient.
dx=400/512;sid=750;dg=.35/1200;cx=(238.5-256.5)*dx;cy=(449-256.5)*dx;
radius=6;theta=(0:1999)'*2*pi/2000;gamma=((1:2480)-1240.5)*dg;
xs=sid*cos(theta);ys=sid*sin(theta);ux=-cos(theta+gamma);uy=-sin(theta+gamma);
distance=abs((cx-xs).*uy-(cy-ys).*ux);p=2*sqrt(max(radius^2-distance.^2,0));
[R,C]=ndgrid(rows,cols);x=(R-256.5)*dx;y=(C-256.5)*dx;
target=double(hypot(x-cx,y-cy)<=radius);inner=hypot(x-cx,y-cy)<radius-2*dx;
edgeOffset=linspace(0,12,601);edgeCols=256.5+(cy+edgeOffset)/dx;
for k=1:3
 r=hann_backproject(p,rows,cols,cutoffs(k),'hann','linear');
 profile=hann_backproject(p,238.5,edgeCols,cutoffs(k),'hann','linear');
 ph.metrics(k).cutoff_cycles_per_radian=cutoffs(k);
 ph.metrics(k).interior_rmse=sqrt(mean((r(inner)-1).^2));
 ph.metrics(k).crop_rmse=sqrt(mean((r(:)-target(:)).^2));
 ph.metrics(k).edge_width_10_90_mm=edgeWidth(edgeOffset,profile,radius);
 ph.metrics(k).overshoot=max(0,max(profile)-1);ph.metrics(k).undershoot=max(0,-min(profile));
 ph.profiles(k,:)=profile;
 assert(all(isfinite(r(:))) && ph.metrics(k).interior_rmse<.05);
end
ph.edge_offset_mm=edgeOffset;ph.radius_mm=radius;ph.center_xy_mm=[cx cy];
ph.interpretation='Continuous unit disk, analytic point-ray projections. Local edge response at lesion position; no patient data used to tune cutoff.';
end
function width=edgeWidth(x,p,edge)
levels=[.9 .1];cross=zeros(1,2);
for j=1:2
 ids=find(p(1:end-1)>=levels(j)&p(2:end)<levels(j)&abs(x(1:end-1)-edge)<3);
 assert(~isempty(ids));[~,k]=min(abs(x(ids)-edge));i=ids(k);
 cross(j)=x(i)+(levels(j)-p(i))*(x(i+1)-x(i))/(p(i+1)-p(i));
end
width=cross(2)-cross(1);assert(width>0);
end
function m=regions(e,masks)
names=fieldnames(masks);
for k=1:numel(names)
 v=e(masks.(names{k}));m.(names{k})=struct('pixels',numel(v),'rmse',sqrt(mean(v.^2)), ...
  'mae',mean(abs(v)),'bias',mean(v),'max_absolute',max(abs(v)));
end
end
function render(a,out)
label='Case A DEL slice 71';subtitle=sprintf('Hann FBP: cutoff %.0f cycles/radian',a.cutoffs(a.selected));
[r,c]=find(a.lesionMask);box=[min(c)-.5 min(r)-.5 max(c)-min(c)+1 max(r)-min(r)+1];
crop=[a.cols(1) a.cols(end) a.rows(1) a.rows(end)];
f=figure('Visible','off','Color','w','Position',[20 20 1550 600]);t=tiledlayout(f,1,3,'Padding','loose');
title(t,{[label ': healthy patient reconstruction'],subtitle});
ct(a.healthy,'Input image');ct(a.healthyReconstruction,'Reconstructed image');
map(a.healthyReconstruction-a.healthy,[-100 100],'Reconstruction - input (stored units)');
hann_finish(f,fullfile(out,'01_healthy_input_reconstruction_error.png'),3);
f=figure('Visible','off','Color','w','Position',[20 20 1250 1000]);t=tiledlayout(f,2,2,'Padding','loose');
title(t,{[label ': muscle lesion insertion'],subtitle});
values={a.imageDomain,a.projectionReconstruction};labels={'Image-domain replacement (direct)','Projection-domain insertion + FBP'};
for k=1:2,ax=ct(values{k},labels{k});mark(ax,box);end
for k=1:2,ax=ct(values{k},[labels{k} ': detail']);axis(ax,crop);mark(ax,box);end
hann_finish(f,fullfile(out,'02_insertion_comparison.png'),4);
f=figure('Visible','off','Color','w','Position',[20 20 1250 1050]);t=tiledlayout(f,2,2,'Padding','loose');
title(t,{[label ': insertion errors in stored units'],subtitle});e=a.projectionReconstruction-a.imageDomain;
map(e,[-100 100],'Projection reconstruction - direct insertion');
ax=map(e,[-50 50],'Same difference: lesion detail');axis(ax,crop);mark(ax,box);
ax=map(a.projectionReconstruction-a.healthyReconstruction-a.lesionDelta,[-25 25],'Reconstructed lesion change - intended change');axis(ax,crop);mark(ax,box);
map(a.matchedResidual,[-1e-8 1e-8],sprintf('Matched reconstruction residual (max %.2g)',max(abs(a.matchedResidual(:)))));
hann_finish(f,fullfile(out,'03_insertion_errors.png'),4);
f=figure('Visible','off','Color','w','Position',[20 20 1550 1000]);t=tiledlayout(f,2,3,'Padding','loose');
title(t,{[label ': Hann cutoff comparison'],'Same projections and display window; cutoff is the zero-response endpoint'});
for k=1:3
 ax=ct(a.reconstructions(:,:,k),sprintf('Hann cutoff %.2f cycles/radian',a.cutoffs(k)));axis(ax,crop);mark(ax,box);
end
for k=1:3
 ax=map(a.reconstructions(:,:,k)-a.imageDomain,[-25 25], ...
  sprintf('Error: detail RMSE %.2f, lesion RMSE %.2f',a.metrics.hann(k).insertion.detail.rmse,a.metrics.hann(k).insertion.lesion.rmse));
 axis(ax,crop);mark(ax,box);
end
hann_finish(f,fullfile(out,'04_hann_cutoff_comparison.png'),6);
f=figure('Visible','off','Color','w','Position',[20 20 1400 650]);t=tiledlayout(f,1,2,'Padding','loose');
title(t,'Hann response and independent local disk-edge validation');colors=[.25 .75 1;1 .65 .2;.7 .45 1];
ax=nexttile;hold(ax,'on');frequency=linspace(0,1/(2*(.35/1200)),1001);
for k=1:3
 w=.5*(1+cos(pi*frequency/a.cutoffs(k)));w(frequency>a.cutoffs(k))=0;
 plot(ax,frequency/750,w,'LineWidth',1.7,'Color',colors(k,:));
end
xline(ax,.64,'--','Image-grid Nyquist','Color','w');grid(ax,'on');
xlabel(ax,'Spatial frequency at isocenter (cycles/mm)');ylabel(ax,'Hann window amplitude');
title(ax,'Window response (before ramp multiplication)');
l=legend(ax,{'480 cutoff','960 cutoff','1714.29 cutoff'},'Location','northeast');l.TextColor='w';l.Color='none';l.EdgeColor='none';
ax=nexttile;hold(ax,'on');
for k=1:3,plot(ax,a.phantom.edge_offset_mm,a.phantom.profiles(k,:),'LineWidth',1.7,'Color',colors(k,:));end
plot(ax,a.phantom.edge_offset_mm,double(a.phantom.edge_offset_mm<=a.phantom.radius_mm),'w--','LineWidth',1);
xlim(ax,[3 9]);ylim(ax,[-.1 1.1]);grid(ax,'on');xlabel(ax,'Distance from disk center (mm)');ylabel(ax,'Reconstructed unit amplitude');
title(ax,'Analytic disk at lesion location: edge profiles');
hann_finish(f,fullfile(out,'05_filter_and_phantom.png'),0);
end
function ax=ct(a,label)
ax=map(a-8192,[-200 300],label);c=colorbar(ax);c.Label.String='Stored value - 8192 (assumed; not HU)';
end
function ax=map(a,limits,label)
ax=nexttile;h=imagesc(ax,a,limits);axis(ax,'image');axis(ax,'off');colormap(ax,gray(256));colorbar(ax);title(ax,label);
assert(isequal(h.CData,a));
end
function mark(ax,box)
hold(ax,'on');rectangle(ax,'Position',box,'EdgeColor',[1 .3 .1],'LineWidth',1.1);
end
function writeCode(path,code)
fid=fopen(path,'w');assert(fid>=0);fprintf(fid,'%s',code);fclose(fid);
end
function removeCache(cache)
if isfolder(cache),rmdir(cache,'s');end
end
