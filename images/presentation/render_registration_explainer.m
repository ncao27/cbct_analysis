function render_registration_explainer(stage)
% Presentation figures from saved registration arrays; no registration rerun.
% Local, ignored PNGs: 2:1 workflow and 16:9 comparison, transparent/dark pairs.
if nargin<1,stage='all';end
assert(any(strcmp(stage,{'all','workflow','panels'})));
here=fileparts(mfilename('fullpath'));root=fileparts(fileparts(here));
out=fullfile(here,'03_registration','explainer');
if ~isfolder(out),mkdir(out);end
if strcmp(stage,'panels')
 exportStandalonePanels(out);return
end
sources={fullfile(root,'images/registration_case_a_del_to_pv/registration_arrays.mat'), ...
 fullfile(root,'images/registration_case_b_del_to_pv/04_registration_arrays.mat')};
before=cellfun(@fileHash,sources,'UniformOutput',false);
a=load(sources{1},'fixed','moving','two','metrics');
b=load(sources{2},'fixed','moving','registered','metrics');
ma=a.metrics.phase_2d;mb=b.metrics.phase_2d;
ea=[ma.before.propagated_edge_distance_pixels, ...
 ma.translation_only.propagated_edge_distance_pixels,ma.final.propagated_edge_distance_pixels];
eb=[mb.edge_distance_before_pixels,mb.propagated_edge_distance_after_pixels];
assert(all(isfinite([ea eb])) && all([ea eb]>0));
accent=[.40 .84 .94];muted=[.77 .80 .86];

% General workflow illustrated by actual Case A overlays; no case metrics.
f=canvas(18);
label(f,[.04 .925 .92 .055],'Image registration workflow',29,'w','bold');
label(f,[.04 .875 .92 .037], ...
 'Align the moving scan to the fixed reference using global alignment and local demons refinement.',16,muted);
legendLabels(f,.831);
x=[.12 .61];w=.27;
headings={'1  Before registration','2  After registration'};
descriptions={'Fixed reference + moving scan', ...
 'Apply smooth, locally varying displacements'};
% The final saved result still includes global initialization plus demons;
% only the intermediate translation panel is omitted from this presentation.
moving={a.moving,a.two.registered};diagramStages=[1 3];
for k=1:2
 label(f,[x(k) .781 .35 .036],headings{k},18,'w','bold');
 % Square image panels on the retained 2:1 canvas.
 imagePanel(f,[x(k) .23 w 2*w],overlayRGB(a.fixed,moving{k}));
 label(f,[x(k) .185 .35 .035],descriptions{k},15,muted);
 motionDiagram(f,[x(k) .052 w .115],diagramStages(k),accent);
end
annotation(f,'arrow',[.445 .555],[.50 .50], ...
 'Color',accent,'LineWidth',2,'HeadLength',9,'HeadWidth',9);
label(f,[.04 .019 .92 .025], ...
 'Motion diagrams are schematic. CT overlays illustrate the registration stages.',11,muted);
exportFigure(f,fullfile(out,'01_registration_workflow'),2);
exportStandalonePanels(out);
if strcmp(stage,'workflow')
 after=cellfun(@fileHash,sources,'UniformOutput',false);
 assert(isequal(before,after),'Saved registration arrays must remain byte-identical.');
 fprintf('PASS: general workflow exported; source arrays unchanged.\n');return
end

% Companion: show both cases, including the conflicting Case B edge measure.
f=canvas();
label(f,[.04 .925 .92 .055],'Registration benefit depends on the starting alignment',27,'w','bold');
label(f,[.04 .875 .92 .037], ...
 'Case A has a large global offset. Case B starts closer and shows a smaller, mixed benefit.',16,muted);
legendLabels(f,.832);
label(f,[.17 .789 .215 .035],'Before registration',18,'w','bold');
label(f,[.423 .789 .215 .035],'After registration',18,'w','bold');
label(f,[.69 .789 .27 .035],'Measured change',18,'w','bold');
rowY=[.423 .052];
fixed={a.fixed,b.fixed};moving={a.moving,b.moving};registered={a.two.registered,b.registered};
for k=1:2
 imagePanel(f,[.17 rowY(k) .20 .20*16/9],overlayRGB(fixed{k},moving{k}));
 imagePanel(f,[.423 rowY(k) .20 .20*16/9],overlayRGB(fixed{k},registered{k}));
 annotation(f,'arrow',[.382 .411],rowY(k)+[.18 .18], ...
  'Color',accent,'LineWidth',2,'HeadLength',9,'HeadWidth',9);
end
label(f,[.04 .657 .115 .04],'CASE A',21,'w','bold');
label(f,[.04 .58 .12 .065],{'Translation','+ demons'},14,muted);
label(f,[.04 .286 .115 .04],'CASE B',21,'w','bold');
label(f,[.04 .21 .12 .065],{'Demons','without a global shift'},13,muted);
label(f,[.69 .703 .27 .04],sprintf('%.0f%% lower edge distance',100*(1-ea(3)/ea(1))),20,accent,'bold');
label(f,[.69 .648 .27 .031],sprintf('Propagated edges: %.2f to %.2f px',ea(1),ea(3)),14,'w');
label(f,[.69 .605 .27 .031],sprintf('Re-detected edges: %.2f to %.2f px', ...
 ma.before.redetected_edge_distance_pixels,ma.final.redetected_edge_distance_pixels),14,muted);
label(f,[.69 .499 .27 .075],{'Most improvement follows translation.', ...
 'Demons provides further refinement.'},13,muted);
label(f,[.69 .332 .27 .04],sprintf('%.0f%% lower edge distance',100*(1-eb(2)/eb(1))),20,accent,'bold');
label(f,[.69 .277 .27 .031],sprintf('Propagated edges: %.2f to %.2f px',eb(1),eb(2)),14,'w');
label(f,[.69 .234 .27 .031],sprintf('Re-detected edges: %.2f to %.2f px', ...
 eb(1),mb.redetected_edge_distance_after_pixels),14,muted);
label(f,[.69 .128 .27 .075],{'Smaller gain; re-detected edges worsen.', ...
 'Residual internal differences remain.'},13,muted);
label(f,[.04 .011 .92 .027], ...
 'Within-case comparisons; evaluation masks differ between cases. Edge measures are proxies, not anatomical ground truth. PV and DEL have different contrast.',10.5,muted);
exportFigure(f,fullfile(out,'02_case_comparison'),4);
after=cellfun(@fileHash,sources,'UniformOutput',false);
assert(isequal(before,after),'Saved registration arrays must remain byte-identical.');
fprintf('PASS: 2 presentation figures, transparent/dark pairs, preserved source hashes.\n');
fprintf('Case A: %.5f -> %.5f -> %.5f px; Case B: %.5f -> %.5f px.\n',ea,eb);
end

function exportStandalonePanels(out)
% Lossless panel exports from the native renderer's saved RGBA canvas.
% Each includes its title, CT image, caption, and schematic underneath.
source=fullfile(out,'01_registration_workflow.png');before=fileHash(source);
[rgb,~,alpha]=imread(source);
assert(isequal(size(rgb),[1800 3600 3]) && ~isempty(alpha));
left=[.105 .595];bottom=.045;width=.30;height=.78;
names={'03_before_registration','04_after_registration'};
qa=fullfile(out,'qa');if ~isfolder(qa),mkdir(qa);end
for k=1:2
 cols=floor(left(k)*size(rgb,2))+1:round((left(k)+width)*size(rgb,2));
 rows=round((1-bottom-height)*size(rgb,1))+1:round((1-bottom)*size(rgb,1));
 panel=rgb(rows,cols,:);a=alpha(rows,cols);
 % Clear margins on every side verify no foreground is clipped by the crop.
 assert(all(a(1,:)==0) && all(a(end,:)==0));
 assert(all(a(:,1)==0) && all(a(:,end)==0));
 target=fullfile(out,[names{k} '.png']);imwrite(panel,target,'Alpha',a);
 [check,~,checkAlpha]=imread(target);
 assert(isequal(check,panel) && isequal(checkAlpha,a));
 bg=reshape([.035 .045 .07],1,1,3);
 dark=im2double(panel).*im2double(a)+bg.*(1-im2double(a));
 imwrite(dark,fullfile(out,[names{k} '_dark.png']));
 imwrite(imresize(dark,[NaN 700]),fullfile(qa,[names{k} '.png']));
 fprintf('Saved %s: %d x %d, exact RGBA crop.\n',target,size(panel,2),size(panel,1));
end
assert(strcmp(before,fileHash(source)),'Combined figure must remain unchanged.');
fprintf('PASS: two standalone panels, intact titles/captions/diagrams and alpha.\n');
end

function f=canvas(width)
if nargin<1,width=16;end
f=figure('Visible','off','Color','k','Position',[50 50 width*100 900], ...
 'InvertHardcopy','off','PaperUnits','inches','PaperPosition',[0 0 width 9], ...
 'PaperSize',[width 9]);
end
function label(f,box,value,sz,color,weight)
if nargin<7,weight='normal';end
annotation(f,'textbox',box,'String',value,'Color',color,'FontSize',sz, ...
 'FontName','Arial','FontWeight',weight,'Interpreter','none', ...
 'EdgeColor','none','Margin',0,'VerticalAlignment','middle','FitBoxToText','off');
end
function legendLabels(f,y)
label(f,[.04 y .245 .028],'GREEN  Portal venous (fixed)',13,[.2 1 .2],'bold');
label(f,[.305 y .24 .028],'MAGENTA  Delayed (moving)',13,[1 .35 1],'bold');
label(f,[.59 y .37 .028],'Gray/white: similar displayed intensities',12,[.77 .80 .86]);
end
function imagePanel(f,box,rgb)
ax=axes(f,'Position',box);image(ax,rgb);axis(ax,'image');axis(ax,'off');
end
function motionDiagram(f,box,stage,accent)
% Explanatory drawings only: these are not patient displacement fields.
ax=axes(f,'Position',box,'Color','none');hold(ax,'on');
xlim(ax,[0 1]);ylim(ax,[0 1]);axis(ax,'off');
if stage==1
 t=linspace(0,2*pi,150);
 x=.43+.26*cos(t);y=.50+.32*sin(t);
 plot(ax,x,y,'Color',[.2 1 .2],'LineWidth',2.5);
 plot(ax,x+.14,y+.08,'Color',[1 .35 1],'LineWidth',2.5);
else
 [x,y]=meshgrid(linspace(.12,.80,5),linspace(.20,.80,3));
 if stage==2
  dx=.10*ones(size(x));dy=zeros(size(y));
 else
  dx=.10*cos(pi*y).*sin(pi*x);
  dy=.12*sin(2*pi*x).*sin(pi*y);
 end
 % Thin grid exposes shape preservation versus smooth deformation.
 for v=linspace(.12,.80,5)
  xx=v*ones(1,100);yy=linspace(.20,.80,100);
  if stage==3
   xw=xx+.10*cos(pi*yy).*sin(pi*xx);
   yw=yy+.12*sin(2*pi*xx).*sin(pi*yy);
  else,xw=xx;yw=yy;end
  plot(ax,xw,yw,'Color',[.40 .45 .53],'LineWidth',1);
 end
 for v=linspace(.20,.80,3)
  xx=linspace(.12,.80,100);yy=v*ones(1,100);
  if stage==3
   xw=xx+.10*cos(pi*yy).*sin(pi*xx);
   yw=yy+.12*sin(2*pi*xx).*sin(pi*yy);
  else,xw=xx;yw=yy;end
  plot(ax,xw,yw,'Color',[.40 .45 .53],'LineWidth',1);
 end
 quiver(ax,x,y,dx,dy,0,'Color',accent,'LineWidth',2,'MaxHeadSize',.8);
end
end
function rgb=overlayRGB(fixed,moving)
% Same display mapping as the existing scientific registration figures.
g=min(max((double(fixed)-8192+200)/500,0),1);
m=min(max((double(moving)-8192+200)/500,0),1);
valid=isfinite(fixed)&isfinite(moving);g(~valid)=0;m(~valid)=0;
rgb=cat(3,m,g,m);
end
function exportFigure(f,target,nImages)
assert(numel(findall(f,'Type','image'))==nImages);
pixels=round(f.PaperPosition(3:4)*200);
drawnow;
cache=tempname(fileparts(target));mkdir(cache);guard=onCleanup(@()removeCache(cache));
blackPath=fullfile(cache,'black.png');whitePath=fullfile(cache,'white.png');
set(f,'Color','k');print(f,blackPath,'-dpng','-r200');
set(f,'Color','w');print(f,whitePath,'-dpng','-r200');close(f);
black=im2double(imread(blackPath));white=im2double(imread(whitePath));
assert(isequal(size(black),size(white)) && isequal(size(black),[pixels(2) pixels(1) 3]));
coverage=max(0,min(1,1-median(white-black,3)));
rgb=max(0,min(1,black./max(coverage,1/255)));
assert(max(abs(rgb.*coverage-black),[],'all')<=2/255);
assert(max(abs(rgb.*coverage+1-coverage-white),[],'all')<=2/255);
alpha=im2uint8(coverage);assert(alpha(1,1)==0 && any(alpha(:)==255));
imwrite(im2uint8(rgb),[target '.png'],'Alpha',alpha);
[saved,~,savedAlpha]=imread([target '.png']);assert(isequal(savedAlpha,alpha));
% Composite the actual saved RGBA image, so this is also a transparency check.
bg=reshape([.035 .045 .07],1,1,3);
dark=im2double(saved).*im2double(savedAlpha)+bg.*(1-im2double(savedAlpha));
imwrite(dark,[target '_dark.png']);
qa=fullfile(fileparts(target),'qa');if ~isfolder(qa),mkdir(qa);end
[~,name]=fileparts(target);imwrite(imresize(dark,[NaN 1600]),fullfile(qa,[name '.png']));
clear guard
fprintf('Saved %s.png (%d x %d, RGBA), plus dark background version.\n',target,pixels(1),pixels(2));
end
function hash=fileHash(path)
fid=fopen(path,'rb');assert(fid>=0);guard=onCleanup(@()fclose(fid));
digest=java.security.MessageDigest.getInstance('SHA-256');
while true
 bytes=fread(fid,4*1024*1024,'*uint8');if isempty(bytes),break;end
 digest.update(typecast(bytes,'int8'));
end
hash=lower(reshape(dec2hex(typecast(digest.digest(),'uint8'),2)',1,[]));
end
function removeCache(path)
if isfolder(path),rmdir(path,'s');end
end
