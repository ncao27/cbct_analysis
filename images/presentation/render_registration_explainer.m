function render_registration_explainer()
% Presentation figures from saved registration arrays; no registration rerun.
% Outputs are local, ignored 16:9 PNGs, with transparent and dark backgrounds.
here=fileparts(mfilename('fullpath'));root=fileparts(fileparts(here));
out=fullfile(here,'03_registration','explainer');
if ~isfolder(out),mkdir(out);end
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
shift=norm(ma.initial_translation_forward_pixels);
accent=[.40 .84 .94];muted=[.77 .80 .86];

% Main figure: actual before, intermediate, and final overlays for Case A.
f=canvas();
label(f,[.04 .925 .92 .055],'Image registration: align the same anatomy',29,'w','bold');
label(f,[.04 .875 .92 .037], ...
 'Keep portal venous CT fixed. Align delayed CT globally, then refine it locally.',16,muted);
legendLabels(f,.831);
x=[.04 .3635 .687];w=.273;
headings={'1  Before registration','2  Global translation','3  Local demons registration'};
descriptions={'Scans start at different positions', ...
 sprintf('Shift the whole DEL image by %.1f pixels',shift), ...
 'Refine alignment with a smooth deformation'};
moving={a.moving,a.two.initial,a.two.registered};
for k=1:3
 label(f,[x(k) .781 w .036],headings{k},18,'w','bold');
 imagePanel(f,[x(k) .286 w w*16/9],overlayRGB(a.fixed,moving{k}));
 label(f,[x(k) .238 w .035],descriptions{k},13.5,muted);
 label(f,[x(k) .183 w .048],sprintf('%.2f px',ea(k)),27,accent,'bold');
 label(f,[x(k) .149 w .03],'Propagated-edge distance',12.5,muted);
end
for xx=[.323 .6465]
 annotation(f,'arrow',[xx xx+.027],[.53 .53], ...
  'Color',accent,'LineWidth',2,'HeadLength',9,'HeadWidth',9);
end
label(f,[.04 .095 .92 .035], ...
 'Case A: most of the visible correction comes from global alignment.',17,'w','bold');
label(f,[.04 .055 .92 .028], ...
 'Edge distance is a structural proxy, not landmark error. Lower is better; residual colors also reflect contrast differences.',11.5,muted);
label(f,[.04 .021 .92 .025], ...
 'Case A: PV 100 / DEL 71 | 2D slice registration | Same display window throughout: stored value - 8192, [-200, 300]; not calibrated HU.',10.5,muted);
exportFigure(f,fullfile(out,'01_registration_workflow'),3);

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

function f=canvas()
f=figure('Visible','off','Color','k','Position',[50 50 1600 900], ...
 'InvertHardcopy','off','PaperUnits','inches','PaperPosition',[0 0 16 9], ...
 'PaperSize',[16 9]);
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
function rgb=overlayRGB(fixed,moving)
% Same display mapping as the existing scientific registration figures.
g=min(max((double(fixed)-8192+200)/500,0),1);
m=min(max((double(moving)-8192+200)/500,0),1);
valid=isfinite(fixed)&isfinite(moving);g(~valid)=0;m(~valid)=0;
rgb=cat(3,m,g,m);
end
function exportFigure(f,target,nImages)
assert(numel(findall(f,'Type','image'))==nImages);
drawnow;
cache=tempname(fileparts(target));mkdir(cache);guard=onCleanup(@()removeCache(cache));
blackPath=fullfile(cache,'black.png');whitePath=fullfile(cache,'white.png');
set(f,'Color','k');print(f,blackPath,'-dpng','-r200');
set(f,'Color','w');print(f,whitePath,'-dpng','-r200');close(f);
black=im2double(imread(blackPath));white=im2double(imread(whitePath));
assert(isequal(size(black),size(white)) && isequal(size(black),[1800 3200 3]));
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
[~,name]=fileparts(target);imwrite(imresize(dark,[900 1600]),fullfile(qa,[name '.png']));
clear guard
fprintf('Saved %s.png (3200 x 1800, RGBA), plus dark background version.\n',target);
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
