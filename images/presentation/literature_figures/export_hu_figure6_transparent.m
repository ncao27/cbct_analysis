function export_hu_figure6_transparent()
% Display-only export of the published Figure 6 excerpt for dark slides.
% Preserve all scientific panel RGB pixels exactly; recolor only outer labels.
out=fileparts(mfilename('fullpath'));
source=fullfile(out,'hu2023_figure6_control_excerpt.png');
originalBytes=readBytes(source);rgb=imread(source);
assert(isequal(size(rgb),[416 2000 3]),'Inspect panel boundaries if the source changes.');

% The twelve rectangular panels are large separated components. Their full
% bounding rectangles protect white anatomy as well as black backgrounds.
components=regionprops(bwconncomp(any(rgb<255,3)), 'Area','BoundingBox');
panels=components([components.Area]>10000);
assert(numel(panels)==12,'Expected six concept and six CT panels.');
protected=false(size(rgb,1),size(rgb,2));
boxes=vertcat(panels.BoundingBox);
assert(nnz(boxes(:,2)<100)==6 && nnz(boxes(:,2)>200)==6);
for k=1:numel(panels)
 box=panels(k).BoundingBox;
 c=round(box(1)+.5):round(box(1)+box(3)-.5);
 r=round(box(2)+.5):round(box(2)+box(4)-.5);
 assert(numel(r)>=170 && numel(r)<=175);
 assert(numel(c)>=170 && numel(c)<=350);
 protected(r,c)=true;
end

% Outside the panels the artwork is grayscale text on white. Invert only its
% coverage, giving white text with antialiased transparent edges.
alpha=uint8(255)-uint8(median(double(rgb),3));
alpha(protected)=255;
result=rgb;
for k=1:3
 channel=result(:,:,k);channel(~protected)=255;result(:,:,k)=channel;
end
target=fullfile(out,'hu2023_figure6_control_transparent.png');
imwrite(result,target,'Alpha',alpha);
[saved,~,savedAlpha]=imread(target);
mask=repmat(protected,1,1,3);
assert(isequal(saved(mask),rgb(mask)),'Scientific panel pixels changed.');
assert(all(savedAlpha(protected)==255));
assert(savedAlpha(1,1)==0 && any(savedAlpha(:)>0 & savedAlpha(:)<255));
assert(isequal(originalBytes,readBytes(source)),'Original source was modified.');

qa=fullfile(out,'qa');if ~isfolder(qa),mkdir(qa);end
bg=reshape([.035 .045 .07],1,1,3);a=im2double(savedAlpha);
dark=im2double(saved).*a+bg.*(1-a);
imwrite(dark,fullfile(qa,'hu2023_figure6_control_dark.png'));
fprintf('PASS: 12 opaque panels preserved pixel-for-pixel; transparent canvas and white labels.\n');
disp(boxes);
end
function bytes=readBytes(path)
fid=fopen(path,'rb');assert(fid>=0);guard=onCleanup(@()fclose(fid));
bytes=fread(fid,inf,'*uint8');
end
