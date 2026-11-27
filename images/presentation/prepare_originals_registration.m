function prepare_originals_registration(stage)
% Curate original slices and already-validated registration figures locally.
% Never writes to historical result folders or the owner's annotated image.
if nargin<1,stage='all';end
out=fileparts(mfilename('fullpath'));root=fileparts(fileparts(out));
assert(any(strcmp(stage,{'all','originals','registration','case_b_comparison'})));
if any(strcmp(stage,{'all','originals'}))
 destination=fullfile(out,'01_originals');if ~isfolder(destination),mkdir(destination);end
 names={'a','b'};depths=[206 155;171 142];indices=[100 71;91 71];phases={'PV','DEL'};
 for c=1:2
  for k=1:2
   source=fullfile(root,'lesion_insertion_project','cases without lesion',['case ' names{c}], ...
    sprintf('ABD PEL AX 3 %s_40cm_512x512x%d.raw',phases{k},depths(c,k)));
   a=readSlice(source,depths(c,k),indices(c,k));
   if c==1
    check=load(fullfile(root,'images/registration_case_a_del_to_pv/registration_arrays.mat'),'fixed','moving');
   else
    check=load(fullfile(root,'images/registration_case_b_del_to_pv/04_registration_arrays.mat'),'fixed','moving');
   end
   if k==1,expected=check.fixed;else,expected=check.moving;end
   assert(isequal(a,double(expected)),'Original slice disagrees with saved registration input.');
   preview=uint8(round(255*min(max((a-8192+200)/500,0),1)));
   target=fullfile(destination,sprintf('case_%s_%s_slice%03d.png',names{c},lower(phases{k}),indices(c,k)));
   imwrite(preview,target);assert(isequal(imread(target),preview));
   fprintf('Original, native 512x512: %s\n',target);
  end
 end
 % Keep the owner's location instructions separately from the clean originals.
 copyExact(fullfile(root,'images/original_case_a/original_case_a_del_slice071.png'), ...
  fullfile(destination,'case_a_del_slice071_muscle_annotations.png'));
end
if any(strcmp(stage,{'all','registration','case_b_comparison'}))
 destination=fullfile(out,'03_registration');
 archive=fullfile(root,'images/presentation_archive/registration_white_background_20261127');
 % Preserve existing presentation exports once; source results are read only.
 for name={'case_a','case_b'}
  folder=fullfile(destination,name{1});
  old=dir(fullfile(folder,'*.png'));
  for k=1:numel(old)
   saved=fullfile(archive,name{1},old(k).name);
   if ~isfile(saved),copyExact(fullfile(folder,old(k).name),saved);end
  end
  if ~isfolder(folder),mkdir(folder);end
 end
 if ~strcmp(stage,'case_b_comparison')
 a=load(fullfile(root,'images/registration_case_a_del_to_pv/registration_arrays.mat'), ...
  'fixed','moving','two','roi','consistency','consistencyROI','fixed3','moving3','three');
 renderCaseA(fullfile(destination,'case_a'),a.fixed,a.moving,a.two,a.roi, ...
  a.consistency,a.consistencyROI,a.fixed3,a.moving3,a.three);
 end
 b=load(fullfile(root,'images/registration_case_b_del_to_pv/04_registration_arrays.mat'), ...
  'fixed','moving','registered','D','info','fixed3','moving3','registered3','translated','knownRegistered');
 renderCaseB(fullfile(destination,'case_b'),b,strcmp(stage,'case_b_comparison'));
end
fprintf('PASS: requested stage %s; registration exports use saved arrays only.\n',stage);
end
function a=readSlice(path,depth,index)
entry=dir(path);assert(entry.bytes==512*512*depth*2);
fid=fopen(path,'r','b');assert(fid>=0);cleanup=onCleanup(@()fclose(fid));
assert(fseek(fid,(index-1)*512*512*2,'bof')==0);
a=fread(fid,[512 512],'uint16=>double')';assert(isequal(size(a),[512 512]));
end
function copyExact(source,target)
folder=fileparts(target);if ~isfolder(folder),mkdir(folder);end
copyfile(source,target);assert(isequal(bytes(source),bytes(target)),'Copy changed bytes.');
fprintf('Verified copy: %s\n',target);
end
function b=bytes(path)
fid=fopen(path,'rb');assert(fid>=0);cleanup=onCleanup(@()fclose(fid));b=fread(fid,inf,'*uint8');
end

% Rendering layouts and values retained from the validated case exporters.
function renderCaseA(out,fixed,moving,s,roi,consistency,consistencyROI,f3,m3,s3)
f=figure('Visible','off','Color','w','Position',[20 20 1500 900]);t=tiledlayout(f,2,3,'Padding','loose');
title(t,{'Case A: delayed to portal venous','Display: stored values - 8192 (assumed offset), window [-200,300]; not calibrated HU'});
grayPanel(fixed,'Fixed: PV slice 100');grayPanel(moving,'Moving: DEL slice 71');grayPanel(s.registered,'DEL after translation + demons');
overlay(fixed,moving,'Before: PV green / DEL magenta');overlay(fixed,s.initial,'After whole-image translation');overlay(fixed,s.registered,'After translation + demons');
finishRegistration(f,fullfile(out,'01_registration_comparison.png'));
f=figure('Visible','off','Color','w','Position',[20 20 1550 550]);t=tiledlayout(f,1,3,'Padding','loose');
title(t,'DEL minus PV on identical valid support: includes genuine phase/contrast differences');
views={moving,s.initial,s.registered};labels={'Before','Translation only','Translation + demons'};
for k=1:3,a=views{k}-fixed;a(~s.commonValid)=NaN;mapPanel(a,[-200 200],[labels{k} ': stored-unit difference'],gray);end
finishRegistration(f,fullfile(out,'02_phase_subtractions.png'));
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
finishRegistration(f,fullfile(out,'03_deformation_checks.png'));
f=figure('Visible','off','Color','w','Position',[20 20 1500 900]);t=tiledlayout(f,2,3,'Padding','loose');
title(t,{'Exploratory local 3D slab: PV 92-108 / DEL 63-79, grid 256 x 256 x 17','No DICOM positions or confirmed slice spacing; not whole-volume physical registration'});
grayPanel(f3(:,:,9),'PV slab center');grayPanel(m3(:,:,9),'DEL slab center before');grayPanel(s3.registered(:,:,9),'DEL slab center after');
overlay(f3(:,:,9),m3(:,:,9),'Before: PV green / DEL magenta');overlay(f3(:,:,9),s3.initial(:,:,9),'Translation only');overlay(f3(:,:,9),s3.registered(:,:,9),'Translation + 3D demons');
finishRegistration(f,fullfile(out,'04_local_slab.png'));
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

function renderCaseB(out,s,comparisonOnly)
assumedOffset=8192;
stages={'registration','controls'};
if comparisonOnly,stages={'registration'};end
for stage=stages
 f=figure('Visible','off','Color','white','Position',[50 50 1400 950]);
 layout=tiledlayout(f,2,3,'Padding','loose','TileSpacing','loose');
 title(layout,sprintf('Window [-200, 300] | stored value minus %g | assumed offset, NOT confirmed HU',assumedOffset),'FontSize',12);
 switch stage{1}
    case 'registration'
        ctPanel(s.fixed,'PV fixed: slice 91',assumedOffset);
        ctPanel(s.moving,'DEL before: slice 71',assumedOffset);
        ctPanel(s.registered,'DEL after registration',assumedOffset);
        overlayPanel(s.fixed,s.moving,'Before: PV green / DEL magenta',assumedOffset);
        % Case B has no separate translation-only result: show the fixed
        % reference centrally, with the final overlay in panel six as in A.
        ax=nexttile;image(ax,displayRGB(s.fixed));axis(ax,'image');axis(ax,'off');
        title(ax,'PV reference');
        overlayPanel(s.fixed,s.registered,'After demons: PV green / DEL magenta',assumedOffset);
        target='01_registration_comparison.png';
    case 'controls'
        ctPanel(s.fixed3(:,:,9),'3D slab: PV center',assumedOffset);
        ctPanel(s.moving3(:,:,9),'3D slab: DEL before',assumedOffset);
        ctPanel(s.registered3(:,:,9),'3D slab: DEL after',assumedOffset);
        ctPanel(s.fixed,'Known-motion control: PV',assumedOffset);
        ctPanel(s.translated,'Known shift: +4 x, -3 y pixels',assumedOffset);
        ctPanel(s.knownRegistered,'Recovered from known shift',assumedOffset);
        target='03_local_slab_and_motion_control.png';
 end
 finishRegistration(f,fullfile(out,target));
end
% Preserve displacement as a standalone diagnostic, in pixels (not CT intensity).
f=figure('Visible','off','Color','white','Position',[50 50 850 750]);
tiledlayout(f,1,1,'Padding','loose');ax=nexttile;
displacement=hypot(s.D(:,:,1),s.D(:,:,2));
h=imagesc(ax,displacement);axis(ax,'image');axis(ax,'off');colormap(ax,parula);
c=colorbar(ax);c.Label.String='Displacement magnitude (pixels)';
title(ax,'Backward sampling displacement');assert(isequaln(h.CData,displacement));
finishRegistration(f,fullfile(out,'04_displacement_magnitude.png'));
if comparisonOnly,return;end
        f=figure('Visible','off','Color','white','Position',[50 50 1200 560]);tiledlayout(1,2,'Padding','loose');
        a=s.moving-s.fixed;a(~s.info.ValidMask)=NaN;
        b=s.registered-s.fixed;
        for k=1:2
            ax=nexttile;if k==1,p=a;label='Before: DEL - PV';else,p=b;label='After: registered DEL - PV';end
            h=imagesc(ax,p,[-200 200]);h.AlphaData=isfinite(p);set(ax,'Color','black');axis(ax,'image');axis(ax,'off');colormap(ax,gray(256));colorbar(ax);
            title(ax,{label,'Display +/-200 stored units; includes genuine phase differences'});
        end
        finishRegistration(f,fullfile(out,'02_phase_subtractions.png'));
end
function ax=ctPanel(a,label,offset)
ax=nexttile;shifted=double(a)-offset;
h=imagesc(ax,shifted,[-200 300]);h.AlphaData=isfinite(shifted);
axis(ax,'image');axis(ax,'off');colormap(ax,gray(256));c=colorbar(ax);
c.Label.String=sprintf('Stored value - %g (assumed)',offset);
assert(isequal(ax.CLim,[-200 300]));
assert(isequaln(h.CData,shifted));
title(ax,label);
end
function rgb=displayGray(a,offset)
rgb=min(max((double(a)-offset+200)/500,0),1);
end
function overlayPanel(f,m,label,offset)
ax=nexttile;a=displayGray(f,offset);b=displayGray(m,offset);
valid=isfinite(f) & isfinite(m);a(~valid)=0;b(~valid)=0;
image(ax,cat(3,b,a,b));axis(ax,'image');axis(ax,'off');title(ax,label);
end
function finishRegistration(f,target)
% Add opaque black support beneath each image, including invalid/NaN pixels.
% Preserve the scientific image CData, AlphaData, and color limits exactly.
drawnow;
axesList=findall(f,'Type','axes');
for k=1:numel(axesList)
 ax=axesList(k);if isempty(findall(ax,'Type','image')),continue;end
 images=findall(ax,'Type','image');
 values=get(images,{'CData','AlphaData'});limits=ax.CLim;
 xl=ax.XLim;yl=ax.YLim;
 backing=patch(ax,[xl(1) xl(2) xl(2) xl(1)],[yl(1) yl(1) yl(2) yl(2)], ...
  'k','EdgeColor','none','HandleVisibility','off');
 uistack(backing,'bottom');
 assert(isequaln(values,get(images,{'CData','AlphaData'})) && isequal(limits,ax.CLim));
end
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
function removeCache(cache)
% Remove only disposable rendering passes from this invocation.
if isfolder(cache),rmdir(cache,'s');end
end
