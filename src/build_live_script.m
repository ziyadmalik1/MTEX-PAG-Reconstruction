function target = build_live_script()
% BUILD_LIVE_SCRIPT  Rebuild PAG_Reconstruction.mlx from PAG_Reconstruction.m.
% Run this after editing the .m file so that both versions stay identical.
% It uses an internal MATLAB function (tested in R2026a). If that fails in
% another release, open the .m file, choose Save As, and select "Live Script".
here = fileparts(mfilename('fullpath'));
source = fullfile(here,'PAG_Reconstruction.m');
target = fullfile(fileparts(here),'PAG_Reconstruction.mlx');
matlab.internal.liveeditor.openAndSave(source,target);
fprintf('Created %s\n',target);
end
