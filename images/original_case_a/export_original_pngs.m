function export_original_pngs()
% Standalone originals for marking insertion locations; no registration/lesion.
% Native 512x512 display grid, identical orientation to registration figures.
% Display only: assumed offset 8192, window [-200,300], saved as 8-bit grayscale.
% Neither the source raw values nor their files are modified.
out=fileparts(mfilename('fullpath'));root=fileparts(fileparts(out));
source=fullfile(root,'lesion_insertion_project','cases without lesion','case a');
phases={'PV','DEL'};depths=[206 155];slices=[100 71];
for k=1:2
    name=sprintf('ABD PEL AX 3 %s_40cm_512x512x%d.raw',phases{k},depths(k));
    path=fullfile(source,name);entry=dir(path);assert(entry.bytes==512*512*depths(k)*2);
    fid=fopen(path,'r','b');assert(fid>=0);cleanup=onCleanup(@()fclose(fid));
    assert(fseek(fid,(slices(k)-1)*512*512*2,'bof')==0);
    a=fread(fid,[512 512],'uint16=>double')';clear cleanup
    assert(isequal(size(a),[512 512]));
    preview=uint8(round(255*min(max((a-8192+200)/500,0),1)));
    target=fullfile(out,sprintf('original_case_a_%s_slice%03d.png',lower(phases{k}),slices(k)));
    imwrite(preview,target);
    assert(isequal(imread(target),preview),'PNG round-trip changed display pixels.');
    fprintf('Saved original %s slice %d, 512x512: %s\n',phases{k},slices(k),target);
end
end
