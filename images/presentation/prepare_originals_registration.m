function prepare_originals_registration(stage)
% Curate original slices and already-validated registration figures locally.
% Never writes to historical result folders or the owner's annotated image.
if nargin<1,stage='all';end
out=fileparts(mfilename('fullpath'));root=fileparts(fileparts(out));
assert(any(strcmp(stage,{'all','originals','registration'})));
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
if any(strcmp(stage,{'all','registration'}))
 a=fullfile(root,'images/registration_case_a_del_to_pv');
 b=fullfile(root,'images/registration_case_b_del_to_pv');
 display=fullfile(root,'images/display_window_minus200_to300');
 sources={fullfile(a,'01_registration_comparison.png'),fullfile(a,'02_phase_subtractions.png'), ...
  fullfile(a,'03_deformation_checks.png'),fullfile(a,'04_local_slab.png'), ...
  fullfile(display,'04_registration.png'),fullfile(b,'02_phase_subtractions.png'), ...
  fullfile(display,'05_registration_controls.png')};
 targets={'case_a/01_registration_comparison.png','case_a/02_phase_subtractions.png', ...
  'case_a/03_deformation_checks.png','case_a/04_local_slab.png', ...
  'case_b/01_registration_comparison.png','case_b/02_phase_subtractions.png', ...
  'case_b/03_local_slab_and_motion_control.png'};
 for k=1:numel(sources),copyExact(sources{k},fullfile(out,'03_registration',targets{k}));end
end
fprintf('PASS: original pixels checked against raw/saved inputs; copied figures verified byte-for-byte.\n');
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
