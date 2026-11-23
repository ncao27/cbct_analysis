function prepare_reconstruction_projections(stage)
% Current presentation entry point: muscle insertions and selected projections.
% Patient figures and arrays remain local and Git-ignored.
if nargin<1,stage='reconstruction';end
switch stage
 case 'reconstruction'
  insert_muscle_lesions('compute');return
 case 'figures'
  insert_muscle_lesions('figures');return
 case 'metrics'
  insert_muscle_lesions('metrics');return
 case 'projections'
  % Retain the validated eight-angle projection exporter below.
 otherwise
  error('Unknown stage: %s',stage);
end
out=fileparts(mfilename('fullpath'));root=fileparts(fileparts(out));
source=fullfile(root,'images/direct_reference_case_b_del_slice071/07_arrays.mat');
projectionFolder=fullfile(out,'04_projections/case_b_del_slice071');
 s=load(source,'healthy','healthy_projections','metadata');g=s.metadata.geometry;
 assert(g.views==2000 && g.detector_elements==2480 && g.fov_mm==400 && g.source_to_isocenter_mm==750 && g.source_to_detector_mm==1200);
 anglesDegrees=0:45:315;viewIndices=1+anglesDegrees*g.views/360;assert(all(viewIndices==fix(viewIndices)));
 % Use the actual validated helper text, avoiding a second numerical implementation.
 code=fileread(fullfile(root,'images/direct_reference_case_b_del_slice071/validate_reference_numerics.m'));
 first=strfind(code,'function p=project(');last=strfind(code,'function ph=phantomChecks(');
 assert(isscalar(first)&&isscalar(last)&&first<last);
 helper=strrep(code(first:last-1),'function p=project(','function p=presentation_project(');
 cache=tempname;mkdir(cache);fid=fopen(fullfile(cache,'presentation_project.m'),'w');assert(fid>=0);fprintf(fid,'%s',helper);fclose(fid);
 addpath(cache);pathCleanup=onCleanup(@()rmpath(cache));
 profiles=presentation_project(double(s.healthy),s.metadata.selected_max_step_mm,4,viewIndices,'presentation views');
 reference=s.healthy_projections(viewIndices,:);residual=profiles-reference;
 checks=struct('fresh_projection_relative_l2',norm(residual(:))/norm(reference(:)), ...
  'fresh_projection_max_absolute',max(abs(residual(:))),'finite',all(isfinite(profiles(:))), ...
  'shape_correct',isequal(size(profiles),[8 2480]),'actual_angles_degrees',(viewIndices-1)*360/g.views);
 assert(checks.fresh_projection_relative_l2<1e-12 && checks.shape_correct && checks.finite);
 assert(isequal(checks.actual_angles_degrees,anglesDegrees));
 gammaDegrees=((1:g.detector_elements)-(g.detector_elements/2+.5))*(g.detector_pitch_mm/g.source_to_detector_mm)*180/pi;
 metadata=struct('case','Case B DEL slice 71; original image without inserted lesion', ...
  'method','Validated cubic sampled-ray fan-beam projector with bounded midpoint integration and four exterior zero samples.', ...
  'angles','0:45:315 degrees are views 1:250:1751 of the unchanged 2000-view geometry. 360 duplicates 0 and is omitted.', ...
  'angle_convention','Source position in the reference reconstruction coordinates is SID*[cos(theta),sin(theta)]. Display images are transposed relative to that matrix.', ...
  'units','Line integrals in stored pixel units times mm; no HU/attenuation calibration or baseline subtraction.', ...
  'interpretation','Each angle is a one-dimensional curved-detector profile from a 2D slice. It is not a 2D detector radiograph.', ...
  'source','images/direct_reference_case_b_del_slice071/07_arrays.mat', ...
  'computation','Eight selected angles freshly projected and verified against the validated full sinogram. Sinogram overview reuses all 2000 saved views.', ...
  'geometry',g,'maximum_integration_step_mm',s.metadata.selected_max_step_mm);
 if ~isfolder(projectionFolder),mkdir(projectionFolder);end
 save(fullfile(projectionFolder,'profiles.mat'),'profiles','anglesDegrees','gammaDegrees','viewIndices','checks','metadata','helper');
 limits=[min(0,min(profiles(:))) max(profiles(:))*1.04];
 for k=1:8
  f=figure('Visible','off','Color','w','Position',[20 20 1100 600]);ax=axes(f);
  profilePanel(ax,gammaDegrees,profiles(k,:),limits,sprintf('Case B DEL slice 71 | projection %03d degrees',anglesDegrees(k)));
  exportgraphics(f,fullfile(projectionFolder,sprintf('projection_%03ddeg.png',anglesDegrees(k))),'Resolution',160);close(f);
 end
 f=figure('Visible','off','Color','w','Position',[20 20 1700 850]);t=tiledlayout(f,2,4,'Padding','loose','TileSpacing','loose');
 title(t,{'Case B: forward projections every 45 degrees','2D fan-beam model: one detector profile per angle; shared axes and scale'});
 for k=1:8,ax=nexttile(t);profilePanel(ax,gammaDegrees,profiles(k,:),limits,sprintf('%03d degrees',anglesDegrees(k)));end
 exportgraphics(f,fullfile(projectionFolder,'00_eight_angles.png'),'Resolution',160);close(f);
 f=figure('Visible','off','Color','w','Position',[20 20 1200 800]);ax=axes(f);
 imagesc(ax,gammaDegrees,(0:g.views-1)*360/g.views,s.healthy_projections);
 colormap(ax,gray(256));c=colorbar(ax);c.Label.String='Line integral (stored units x mm)';
 xlabel(ax,'Detector fan angle (degrees)');ylabel(ax,'Source angle (degrees)');
 title(ax,{'Case B DEL slice 71: full validated sinogram','All 2000 views; eight requested profiles freshly verified against these rows'});
 hold(ax,'on');for angle=anglesDegrees,yline(ax,angle,':','Color',[1 .4 0],'LineWidth',.6);end
 exportgraphics(f,fullfile(projectionFolder,'09_sinogram.png'),'Resolution',160);close(f);
 disp(checks);fprintf('PASS: eight exact requested projection angles freshly computed and verified.\n');
end

function profilePanel(ax,gamma,profile,limits,label)
plot(ax,gamma,profile,'LineWidth',1.5,'Color',[.05 .3 .6]);xlim(ax,[gamma(1) gamma(end)]);ylim(ax,limits);grid(ax,'on');
xlabel(ax,'Detector fan angle (degrees)');ylabel(ax,'Line integral (stored units x mm)');title(ax,label);
end
