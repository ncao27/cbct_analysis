function diagnose_case_a_stripes(stage)
% Diagnostic experiments only. Never overwrites the presentation or li_fbp.
if nargin<1,stage='inspect';end
out=fileparts(mfilename('fullpath'));root=fileparts(fileparts(out));
for name={'inspection.mat','controls.mat','synthetic.mat','angles.mat','edges.mat', ...
 '01_saved_array_details.png','02_filter_controls.png','03_synthetic_controls.png','04_angle_controls.png'}
 [status,~]=system(sprintf('git -C "%s" check-ignore -q -- "%s"',root,fullfile(out,name{1})));
 assert(status==0,'Diagnostic output must be ignored.');
end
s=load(fullfile(root,'images/presentation/02_insertions/case_a_muscle/arrays.mat'));
[r,c]=find(s.lesionMask);rows=min(r)-20:max(r)+20;cols=min(c)-20:max(c)+20;
crop=@(a)a(rows,cols);mask=crop(s.lesionMask);outside=~mask;
I=crop(s.imageDomain);H=crop(s.healthy);P=crop(s.grid.projection_insertion);
RH=crop(s.grid.healthy_reconstruction);E=P-I;EH=RH-H;ED=E-EH;
if strcmp(stage,'inspect')
 metrics.crop_rows=rows([1 end]);metrics.crop_columns=cols([1 end]);
 metrics.insertion_crop=stats(E,true(size(E)));metrics.healthy_crop=stats(EH,true(size(EH)));
 metrics.insertion_lesion=stats(E,mask);metrics.healthy_lesion=stats(EH,mask);
 metrics.incremental_lesion=stats(ED,mask);metrics.incremental_outside_lesion=stats(ED,outside);
 metrics.healthy_insertion_error_correlation_outside=correlation(E(outside),EH(outside));
 metrics.healthy_insertion_error_correlation_all=correlation(E(:),EH(:));
 metrics.crop_error_column_profile=profileStats(E);metrics.healthy_error_column_profile=profileStats(EH);
 metrics.input_range=[min(s.healthy(:)) max(s.healthy(:))];
 metrics.input_boundary_range=[min([s.healthy(1,:) s.healthy(end,:) s.healthy(:,1)' s.healthy(:,end)']) ...
  max([s.healthy(1,:) s.healthy(end,:) s.healthy(:,1)' s.healthy(:,end)'])];
 metrics.right_boundary_at_detail_rows=struct('minimum',min(s.healthy(rows,end)), ...
  'median',median(s.healthy(rows,end)),'maximum',max(s.healthy(rows,end)));
 metrics.detector_edge_max_absolute=max(abs(s.projectionDomainProjections(:,[1 end])),[],'all');
 metrics.detector_edge_nonzero_fraction=nnz(s.projectionDomainProjections(:,[1 end]))/(2*2000);
 metrics.saved_checks=s.checks;
 save(fullfile(out,'inspection.mat'),'metrics','I','H','P','RH','E','EH','ED','rows','cols','mask');
 panel({I-8192,P-8192,E,H-8192,RH-8192,EH}, ...
  {'Direct insertion','Saved projection reconstruction','Reconstruction - direct insertion', ...
   'Healthy input','Saved healthy reconstruction','Healthy reconstruction error'}, ...
  {[-200 300],[-200 300],[-25 25],[-200 300],[-200 300],[-25 25]}, ...
  fullfile(out,'01_saved_array_details.png'));
 disp(metrics);return
end
if strcmp(stage,'filters')
 p=s.projectionDomainProjections;
 current=backproject(p,rows,cols,480,'hard','linear');
 checks.reproduction_max=max(abs(current-P),[],'all');assert(checks.reproduction_max<1e-7);
 native=backproject(p,rows,cols,1/(2*(.35/1200)),'hard','linear');
 hann=backproject(p,rows,cols,480,'hann','linear');
 cubic=backproject(p,rows,cols,480,'hard','pchip');
 names={'current','native','hann','cubic'};values={current,native,hann,cubic};
 for k=1:numel(names)
  e=values{k}-I;metrics.(names{k}).crop=stats(e,true(size(e)));
  metrics.(names{k}).lesion=stats(e,mask);metrics.(names{k}).column_profile=profileStats(e);
 end
 save(fullfile(out,'controls.mat'),'current','native','hann','cubic','checks','metrics','rows','cols');
 panel({current-8192,native-8192,hann-8192,current-I,native-I,hann-I}, ...
  {'Current hard cutoff 480','Detector-Nyquist control','Hann-window control (480)', ...
   'Current error','Detector-Nyquist error','Hann-window error'}, ...
  {[-200 300],[-200 300],[-200 300],[-25 25],[-25 25],[-25 25]}, ...
  fullfile(out,'02_filter_controls.png'));
 disp(checks);disp(metrics);return
end
if strcmp(stage,'synthetic')
 % A unit square has no anatomy or lesion. It is never subtracted from data.
 cache=tempname;mkdir(cache);guard=onCleanup(@()removeCache(cache));
 installProjector(root,cache,0);addpath(cache);pathGuard=onCleanup(@()rmpath(cache));
 unitProjections=stripe_project(ones(512),s.metadata.selected_max_step_mm,4,1:2000,'unit-square control');
 unit=backproject(unitProjections,rows,cols,480,'hard','linear');
 unitHann=backproject(unitProjections,rows,cols,480,'hann','linear');
 unitError=unit-1;
 metrics.unit_error=stats(unitError,true(size(unitError)));
 metrics.unit_hann_error=stats(unitHann-1,true(size(unitError)));
 metrics.healthy_unit_error_correlation=correlation(EH(:),unitError(:));
 metrics.insertion_unit_error_correlation=correlation(E(:),unitError(:));
 metrics.unit_column_profile=profileStats(unitError);
 save(fullfile(out,'synthetic.mat'),'unitProjections','unit','unitHann','unitError','metrics','rows','cols');
 panel({EH,E,8192*unitError,ED,8192*(unitHann-1),unit}, ...
  {'Healthy reconstruction error','Insertion reconstruction error','Unit-square error x 8192 (diagnostic)', ...
   'Additional lesion error','Hann unit-square error x 8192','Reconstructed unit square'}, ...
  {[-25 25],[-25 25],[-25 25],[-25 25],[-25 25],[.997 1.003]}, ...
  fullfile(out,'03_synthetic_controls.png'));
 disp(metrics);clear pathGuard guard;return
end
if strcmp(stage,'angles')
 % Only the diagnostic changes angular sampling. Presentation stays at 2000.
 cache=tempname;mkdir(cache);guard=onCleanup(@()removeCache(cache));
 installProjector(root,cache,pi/2000);addpath(cache);pathGuard=onCleanup(@()rmpath(cache));
 halfStepProjections=stripe_project(s.imageDomain',s.metadata.selected_max_step_mm,4,1:2000,'interleaved angle control');
 projections4000=zeros(4000,2480);projections4000(1:2:end,:)=s.projectionDomainProjections;
 projections4000(2:2:end,:)=halfStepProjections;
 recon4000=backproject(projections4000,rows,cols,480,'hard','linear');
 recon1000=backproject(s.projectionDomainProjections(1:2:end,:),rows,cols,480,'hard','linear');
 metrics.views1000=stats(recon1000-I,true(size(I)));metrics.views2000=stats(E,true(size(E)));
 metrics.views4000=stats(recon4000-I,true(size(I)));
 metrics.change2000to4000=stats(recon4000-P,true(size(P)));
 metrics.profile4000=profileStats(recon4000-I);
 save(fullfile(out,'angles.mat'),'halfStepProjections','recon4000','recon1000','metrics','rows','cols','-v7.3');
 panel({recon1000-8192,P-8192,recon4000-8192,recon1000-I,E,recon4000-I}, ...
  {'1000-view diagnostic','Current 2000 views','4000-view diagnostic','1000-view error','2000-view error','4000-view error'}, ...
  {[-200 300],[-200 300],[-200 300],[-25 25],[-25 25],[-25 25]}, ...
  fullfile(out,'04_angle_controls.png'));
 disp(metrics);clear pathGuard guard;return
end
if strcmp(stage,'edges')
 % Extra synthetic detector rays isolate truncation; no scanner data change.
 cache=tempname;mkdir(cache);guard=onCleanup(@()removeCache(cache));
 installProjector(root,cache,0,true);addpath(cache);pathGuard=onCleanup(@()rmpath(cache));
 outerUnit=stripe_project(ones(512),s.metadata.selected_max_step_mm,4,1:2000,'unit outer-ray control');
 outerPatient=stripe_project(s.imageDomain',s.metadata.selected_max_step_mm,4,1:2000,'patient outer-ray control');
 q=load(fullfile(out,'synthetic.mat'),'unitProjections','unit');
 wideUnit=[outerUnit(:,1:128) q.unitProjections outerUnit(:,129:end)];
 widePatient=[outerPatient(:,1:128) s.projectionDomainProjections outerPatient(:,129:end)];
 unitWide=backproject(wideUnit,rows,cols,480,'hard','linear');
 patientWide=backproject(widePatient,rows,cols,480,'hard','linear');
 metrics.patient_change=stats(patientWide-P,true(size(P)));
 metrics.patient_error=stats(patientWide-I,true(size(I)));
 metrics.unit_change=stats(unitWide-q.unit,true(size(P)));
 metrics.unit_error=stats(unitWide-1,true(size(P)));
 metrics.unit_correlation_with_healthy_error=correlation(unitWide-1,EH);
 metrics.extra_detector_rays=256;metrics.physical_detectors_unchanged=2480;
 save(fullfile(out,'edges.mat'),'outerUnit','outerPatient','unitWide','patientWide','metrics','rows','cols');
 disp(jsonencode(metrics,'PrettyPrint',true));clear pathGuard guard;return
end
if strcmp(stage,'summary')
 report.scope='Case A DEL slice 71 detail crop. Diagnostic controls only; presentation, physical geometry, and inputs preserved.';
 for name={'inspection','controls','synthetic','angles','edges'}
  q=load(fullfile(out,[name{1} '.mat']),'metrics');report.(name{1})=q.metrics;
 end
 q=load(fullfile(out,'controls.mat'),'checks');report.reproduction_check=q.checks;
 report.units='Stored pixel units, except the unit-square control (dimensionless). Not calibrated HU.';
 report.control_limits='Hann/native bandwidth, PCHIP interpolation, 1000/4000 views, and extra simulated detector rays are diagnostic variations, not adopted changes.';
 report.crop_display_rows=rows([1 end]);report.crop_display_columns=cols([1 end]);
 fid=fopen(fullfile(out,'metrics.json'),'w');assert(fid>=0);fprintf(fid,'%s\n',jsonencode(report,'PrettyPrint',true));fclose(fid);
 return
end
error('Unknown stage.');
end

function r=backproject(p,rows,cols,cutoff,window,method)
% Same fan geometry, kernel and linear convolution as the validated helper.
% FFT filtering is cross-checked against its saved result before experiments.
dg=.35/1200;sid=750;dx=400/512;
extent=sqrt(2)*255.5*dx;
padding=max(0,ceil((asin(extent/sid)-(size(p,2)/2-.5)*dg)/dg)+2);
p=padarray(p,[0 padding],0,'both');[views,nu]=size(p);
gamma=((1:nu)-(nu/2+.5))*dg;g=(-(nu-1):nu-1)*dg;
h=flatRamp(g,cutoff);
if strcmp(window,'hann')
 h=.5*h+.25*(flatRamp(g+1/(2*cutoff),cutoff)+flatRamp(g-1/(2*cutoff),cutoff));
end
correction=ones(size(g));nz=g~=0;correction(nz)=(g(nz)./sin(g(nz))).^2;
h=h.*correction;
nfft=2^nextpow2(nu+numel(h)-1);hf=fft(h,nfft);filtered=zeros(size(p));
for first=1:64:views
 ids=first:min(first+63,views);q=p(ids,:).*cos(gamma);
 q=real(ifft(fft(q,nfft,2).*hf,[],2));filtered(ids,:)=q(:,nu:2*nu-1)*dg;
end
[R,C]=ndgrid(rows,cols);x=(R-256.5)*dx;y=(C-256.5)*dx;r=zeros(size(x));
for v=1:views
 theta=(v-1)*2*pi/views;ct=cos(theta);st=sin(theta);
 L=hypot(x-sid*ct,y-sid*st);gamma0=asin((x*st-y*ct)./L);
 if strcmp(method,'linear')
  k=floor((gamma0-gamma(1))/dg)+1;valid=k>=1 & k<nu;k(~valid)=1;
  w=(gamma0-gamma(k))/dg;
  val=(1-w).*reshape(filtered(v,k),size(x))+w.*reshape(filtered(v,k+1),size(x));val(~valid)=0;
 else
  val=interp1(gamma,filtered(v,:),gamma0,method,0);
 end
 r=r+sid./L.^2.*val*(pi/views);
end
assert(all(isfinite(r(:))));
end
function h=flatRamp(g,b)
h=zeros(size(g));nz=abs(g)>1e-12;
h(nz)=(b*g(nz).*sin(2*pi*b*g(nz))/pi+(cos(2*pi*b*g(nz))-1)/(2*pi^2))./g(nz).^2;
h(~nz)=b^2;
end
function installProjector(root,cache,shift,outerOnly)
if nargin<4,outerOnly=false;end
code=fileread(fullfile(root,'images/direct_reference_case_b_del_slice071/validate_reference_numerics.m'));
a=strfind(code,'function p=project(');b=strfind(code,'function ph=phantomChecks(');
assert(isscalar(a)&&isscalar(b));code=code(a:b-1);
code=strrep(code,'function p=project(','function p=stripe_project(');
if outerOnly
 old="gamma=((1:nu)'-(nu/2+.5))*dg;";assert(numel(strfind(code,old))==1);
 code=strrep(code,old,"gamma=[(-1367.5:-1240.5) (1240.5:1367.5)]'*dg;nu=numel(gamma);");
end
if shift~=0
 old='theta=(v-1)*2*pi/2000;';assert(numel(strfind(code,old))==1);
 code=strrep(code,old,sprintf('theta=(v-1)*2*pi/2000+%.17g;',shift));
end
fid=fopen(fullfile(cache,'stripe_project.m'),'w');assert(fid>=0);fprintf(fid,'%s',code);fclose(fid);
end
function r=correlation(a,b)
a=a(:)-mean(a(:));b=b(:)-mean(b(:));r=dot(a,b)/(norm(a)*norm(b));
end
function m=stats(e,mask)
e=e(mask);m=struct('pixels',numel(e),'rmse',sqrt(mean(e.^2)),'mae',mean(abs(e)), ...
 'bias',mean(e),'max_absolute',max(abs(e)));
end
function m=profileStats(e)
p=mean(e,1);q=p-mean(p);f=abs(fft(q)).^2;n=numel(p);ids=2:floor(n/2)+1;
[~,j]=max(f(ids));bin=ids(j)-1;
m=struct('column_mean_rms',sqrt(mean(q.^2)),'column_mean_peak_to_peak',max(p)-min(p), ...
 'dominant_cycles_per_pixel',bin/n,'dominant_period_pixels',n/bin);
end
function panel(arrays,labels,limits,target)
f=figure('Visible','off','Color','w','Position',[20 20 1500 950]);
tiledlayout(f,2,3,'Padding','loose');
for k=1:6
 ax=nexttile;imagesc(ax,arrays{k},limits{k});axis(ax,'image');axis(ax,'off');
 colormap(ax,gray(256));colorbar(ax);title(ax,labels{k});
end
exportgraphics(f,target,'Resolution',120);close(f);
end
function removeCache(cache)
if isfolder(cache),rmdir(cache,'s');end
end
