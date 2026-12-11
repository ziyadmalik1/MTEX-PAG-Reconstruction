%% Prior austenite grain (PAG) reconstruction from EBSD
% This script rebuilds the austenite grain structure that existed before
% transformation, using a CTF map that contains retained austenite (FCC) and
% its transformation product (BCC). It then measures the grain sizes.
%
% *How to use it:* press *Run*, choose a CTF file, and wait. All results are
% saved in a new folder next to the CTF file. The CTF file is never modified.
%
% *When it is valid:* the BCC phase must have formed from the austenite
% (martensite, for example), and retained austenite must be spread through the
% map, because it seeds the reconstruction. Ferrite that did not form from this
% austenite will be given a false parent orientation.
%
% *Before quoting a grain size,* read the quality checks in the last section.

%% 1. Settings
% The defaults are a reasonable starting point. Change them only for a reason,
% and use the same values for every specimen you intend to compare. All angles
% are in degrees.

clearvars; close all;

% ---- Input (leave empty for automatic behaviour) -------------------------
opt.ctfFile       = '';     % '' = ask with a file window
opt.specimenName  = '';     % '' = use the CTF file name
opt.outputRoot    = '';     % '' = save next to the CTF file
opt.parentPhase   = '';     % '' = detect FCC; otherwise the exact phase name
opt.childPhase    = '';     % '' = detect BCC; otherwise the exact phase name

% Rotation about the map normal that aligns the Euler angles with the map axes.
% 180 is the MTEX default for CTF files. It changes the meaning of X and Y in
% the IPF maps, but not the grain sizes. Verify it for each microscope.
opt.eulerCorrection = 180;

% ---- Reconstruction ------------------------------------------------------
opt.initialAngle  = 3;      % segmentation of the measured map
opt.orMode        = 'KS';   % orientation relationship: 'KS', 'GT', 'NW' or 'refine'
opt.growthAngle   = 4;      % largest misfit that counts as a good vote
opt.growthMinProb = [0.8 0.6 0.4 0.2 0 0];  % one value per growth pass: the
                            % most certain assignments are accepted first
opt.mergeAngle    = 5;      % join neighbouring parent grains below this angle
opt.inclusionSize = 50;     % absorb enclosed islands smaller than this (pixels)

% ---- Cleaning and final segmentation -------------------------------------
opt.finalAngle    = 5;      % grain boundary definition for the final map
opt.cleanMinPixels = 10;    % smaller fragments are treated as noise (pixels)
opt.denoise       = true;   % false = fill missing pixels but do not denoise

% ---- Grain size statistics -----------------------------------------------
opt.measureMinPixels = 50;  % smallest grain that is measured (pixels)
opt.twinPolicy    = 'separate'; % headline result: 'separate' counts twins as
                            % grains, 'merge' ignores twin boundaries.
                            % Both results are always reported.
opt.twinTolerance = 5;      % allowed deviation from the ideal Sigma3 twin

% ---- Checks --------------------------------------------------------------
opt.validate      = true;   % test against hidden austenite (recommended)
opt.holdoutFraction = 0.2;  % share of the map area in which it is hidden
opt.holdoutTile   = 25;     % size of the hidden squares (pixels)
opt.sensitivityAngles = [3 5 7.5 10 15];       % final segmentation angles tested
opt.mergeSensitivity  = [2 3 4 5 6 7.5 10];    % merge angles tested

% ---- Figures -------------------------------------------------------------
opt.figureResolution = 300; % dpi
opt.makeGif       = true;

opt = applyBatchOverrides(opt);   % used only for unattended runs (see README)
tStart = tic;

%% 2. Start MTEX
% MTEX is the free MATLAB toolbox that does the crystallography. The script
% looks for it on the MATLAB path and in nearby folders. If it cannot be found
% you are asked once for its location, which is then remembered.

mtexRoot = initialiseMTEX();
mtexVersion = getMTEXpref('version');
fprintf('MTEX ready: %s\n',mtexVersion);

%% 3. Choose the CTF file
% The specimen name is taken from the file name, and a new time-stamped results
% folder is created so that earlier results are never overwritten.

if isempty(opt.ctfFile)
    [f,d] = uigetfile('*.ctf','Select an EBSD map (.ctf)');
    assert(~isequal(f,0),'PAG:noFile','No CTF file was selected.');
    opt.ctfFile = fullfile(d,f);
end
assert(isfile(opt.ctfFile),'PAG:noFile','File not found: %s',opt.ctfFile);
[ctfFolder,ctfName] = fileparts(opt.ctfFile);
if isempty(opt.specimenName), opt.specimenName = ctfName; end
if isempty(opt.outputRoot),   opt.outputRoot   = ctfFolder; end
specimen = regexprep(opt.specimenName,'[^\w\-]+','_');
outDir = fullfile(opt.outputRoot, ...
    [specimen '_PAG_' char(datetime('now','Format','yyyyMMdd_HHmmss'))]);
assert(mkdir(outDir),'PAG:output','Cannot create the results folder %s',outDir);
label = strrep(specimen,'_',' ');
fprintf('Specimen: %s\nResults:  %s\n',specimen,outDir);

%% 4. Import the map and identify the phases
% Austenite and the transformed phase are recognised from the space group in
% the CTF header (225 = FCC, 229 = BCC), or failing that from the phase name.
% The indexing rate matters because every missing pixel has to be inferred.

rawEBSD = EBSD.load(opt.ctfFile,'EulerCorrection', ...
    rotation.byAxisAngle(vector3d.Z,opt.eulerCorrection*degree));
grid = mapGrid(rawEBSD);
[parentId,childId] = detectPhases(rawEBSD,opt);
parentPhase = rawEBSD.CSList(parentId).mineral;
childPhase  = rawEBSD.CSList(childId).mineral;

n = length(rawEBSD);
isParentPx = rawEBSD.phaseId(:)==parentId;
isChildPx  = rawEBSD.phaseId(:)==childId;
isOtherPx  = rawEBSD.isIndexed(:) & ~isParentPx & ~isChildPx;
indexedPct  = 100*mean(rawEBSD.isIndexed(:));
retainedPct = 100*nnz(isParentPx)/nnz(rawEBSD.isIndexed);

importStats = table(n,grid.dx,indexedPct,retainedPct, ...
    100*nnz(isChildPx)/nnz(rawEBSD.isIndexed),100*mean(isOtherPx), ...
    'VariableNames',{'Pixels','StepSize_um','Indexed_pct', ...
    'Austenite_pctOfIndexed','Transformed_pctOfIndexed','OtherPhases_pct'});
disp(importStats)
fprintf('Austenite: "%s".  Transformed phase: "%s".\n',parentPhase,childPhase);

%% 5. Raw phase and orientation maps
% Look for drift, stripes or large unindexed areas. The software cannot repair
% these, and they affect everything that follows.

ipfKeyP = ipfColorKey(rawEBSD.CSList(parentId));
ipfKeyC = ipfColorKey(rawEBSD.CSList(childId));
keyImage = renderKey(ipfKeyP);

phaseColour = [0.90 0.90 0.90; 0.25 0.52 0.78; 0.93 0.60 0.22; 0.45 0.45 0.45];
code = ones(n,1); code(isParentPx) = 2; code(isChildPx) = 3; code(isOtherPx) = 4;
drawMap(paint(grid,grid.index,phaseColour(code,:)),grid,[label ' | measured phases'],[],[], ...
    {'Not indexed','Austenite (FCC)','Transformed (BCC)'},phaseColour(1:3,:));
saveFigure(outDir,'01_raw_phase_map',opt);

rgb = ones(n,3);
rgb(isParentPx,:) = ipfRGB(ipfKeyP,rawEBSD.rotations(isParentPx),rawEBSD.CSList(parentId),vector3d.Z);
rgb(isChildPx,:)  = ipfRGB(ipfKeyC,rawEBSD.rotations(isChildPx), rawEBSD.CSList(childId), vector3d.Z);
drawMap(paint(grid,grid.index,rgb),grid,[label ' | measured orientations, IPF-Z'],[],keyImage);
saveFigure(outDir,'02_raw_IPF_Z',opt);
rgbP = rgb; rgbP(~isParentPx,:) = 1;
drawMap(paint(grid,grid.index,rgbP),grid,[label ' | retained austenite only, IPF-Z'],[],keyImage);
saveFigure(outDir,'03_raw_austenite_IPF_Z',opt);

%% 6. Segment the measured grains
% Neighbouring pixels of one phase that differ by less than |initialAngle| are
% joined. These small pieces are the building blocks of the reconstruction.
% Their number is *not* a prior austenite grain count.

ebsd = rawEBSD.subSet(isParentPx | isChildPx);
[grains,ebsd] = calcGrains(ebsd,'angle',opt.initialAngle*degree);
fprintf('Measured map: %d fragments (%d austenite, %d transformed)\n', ...
    length(grains),nnz(grains.phaseId==parentId),nnz(grains.phaseId==childId));

%% 7. Orientation relationship between austenite and BCC
% An orientation relationship (OR) says how the BCC crystal is rotated relative
% to its parent. The default is Kurdjumov-Sachs (KS). The table shows how well
% each candidate matches the austenite/BCC boundaries in *this* map: lower is
% better. With |orMode = 'refine'| the fitted OR is used only if it passes the
% validity tests; otherwise the script returns to KS and warns you.

[p2c,orTable,orNote] = chooseOR(ebsd,grains,parentId,childId,opt);
disp(orTable)
fprintf('%s\n',orNote);

%% 8. Grow the parent grains from retained austenite
% Every parent grain votes on the parent orientation of the BCC pieces it
% touches. Pieces with confident votes are converted first; they then vote in
% the next pass. The process stops early when nothing changes.

job = parentGrainReconstructor(ebsd,grains,p2c);
frames = {snapshot(job,grid,ipfKeyP)};
frameText = {'Measured retained austenite (seeds)'};
growth = table(0,nnz(job.isChild),0,coverage(job), ...
    'VariableNames',{'Pass','BCCpiecesLeft','MinProbability','ParentPixels_pct'});
for k = 1:numel(opt.growthMinProb)
    before = nnz(job.isChild);
    growOnce(job,opt,k);
    growth(end+1,:) = {k,nnz(job.isChild),opt.growthMinProb(k),coverage(job)}; %#ok<SAGROW>
    if nnz(job.isChild) < before
        frames{end+1} = snapshot(job,grid,ipfKeyP); %#ok<SAGROW>
        frameText{end+1} = sprintf('Growth pass %d: %.1f%% austenite',k,growth.ParentPixels_pct(end)); %#ok<SAGROW>
    elseif all(opt.growthMinProb(k:end)==opt.growthMinProb(k))
        break                        % converged
    end
end
disp(growth)
checkpoints = checkpoint(job,'growth');
grownGrains = job.grains; grownMergeId = job.mergeId;
localEBSD = quietly(@() job.calcParentEBSD);   % parent orientation of each piece

%% 9. Merge matching parent grains and small inclusions
% After growth each parent grain is still split into many pieces. Pieces that
% touch and differ by less than |mergeAngle| are joined, and small enclosed
% islands are absorbed.
%
% *Reading the fit:* the fit is the angle between a BCC pixel and the nearest
% variant predicted from its parent. Before merging it is always low, because
% each piece was given a parent calculated from itself. After merging it rises
% to the true mismatch, which includes the error of the chosen OR and bending
% of the crystal. A rise is therefore not evidence of wrong merging. The
% independent test in Section 12 answers that question.

job.mergeSimilar('threshold',opt.mergeAngle*degree);
checkpoints = [checkpoints; checkpoint(job,'mergeSimilar')];
frames{end+1} = snapshot(job,grid,ipfKeyP);
frameText{end+1} = 'Matching grains merged';
job.mergeInclusions('maxSize',opt.inclusionSize);
checkpoints = [checkpoints; checkpoint(job,'mergeInclusions')];
disp(checkpoints)

parentEBSD = quietly(@() job.calcParentEBSD);
fitDeg = parentEBSD.prop.fit(:)/degree;
drawScalar(grid,parentEBSD,fitDeg,[0 10],[label ' | reconstruction fit'],'Fit (deg)');
saveFigure(outDir,'04_fit_map',opt);

%% 10. Denoise, fill missing pixels and segment again
% Pieces that could not be reconstructed, and fragments below |cleanMinPixels|,
% are treated as missing. Missing pixels *inside* a grain are filled from it;
% large gaps between grains stay empty. Noise is reduced with a filter that
% keeps sharp steps. The result is then divided into the final grains.
%
% The merged grains define which pixels belong together, but each pixel keeps
% the orientation of its own piece. Using one average orientation per grain
% would create false boundaries inside bent grains.

[PAG,cleanEBSD,cleanInfo] = cleanAndSegment(localEBSD,parentEBSD,job,opt);
origin = pixelOrigin(grid,rawEBSD,parentEBSD,cleanEBSD,parentId);
fprintf(['Final map: %d austenite grains. Pixels: %.1f%% measured austenite, ' ...
    '%.1f%% reconstructed, %.1f%% filled, %.1f%% empty.\n'],length(PAG), ...
    100*mean(origin(:)==1),100*mean(origin(:)==2),100*mean(origin(:)==3),100*mean(origin(:)==0));

%% 11. Final IPF maps
% Colours show which crystal direction points along the map X, Y or Z axis (Z
% is normal to the map). White lines are twin boundaries; black lines are all
% other grain boundaries. Confirm how X and Y relate to your specimen, for
% example the rolling direction, before interpreting these maps.

[twinMerged,twinClusterId,twinInfo] = mergeTwins(PAG,opt);
axesList = {vector3d.X,vector3d.Y,vector3d.Z}; names = 'XYZ';
for k = 1:3
    colour = ipfRGB(ipfKeyP,PAG.prop.meanRotation,PAG.CSList(parentId),axesList{k});
    finalRGB = paintGrains(grid,cleanEBSD,PAG,colour);
    drawMap(finalRGB,grid,sprintf('%s | prior austenite, IPF-%s',label,names(k)), ...
        {PAG,opt.twinTolerance},keyImage);
    saveFigure(outDir,sprintf('05_PAG_IPF_%s',names(k)),opt,true);
end
frames{end+1} = finalRGB; frameText{end+1} = 'Cleaned and filled';

colour = ipfRGB(ipfKeyP,twinMerged.prop.meanRotation,PAG.CSList(parentId),vector3d.Z);
drawMap(paintGrains(grid,cleanEBSD,PAG,colour(twinClusterId,:)),grid, ...
    [label ' | twins merged into their parent, IPF-Z'], ...
    {twinMerged,0},keyImage);
saveFigure(outDir,'06_PAG_twins_merged_IPF_Z',opt);

%% 12. Test the reconstruction against hidden austenite
% Part of the measured austenite is hidden and the reconstruction is repeated
% without it. The orientation predicted from the nearest BCC pixel is then
% compared with the orientation that was really measured. This is the only check
% here that uses information the reconstruction has not seen. The table repeats
% it for several merge angles.

holdout = table();
if opt.validate
    holdout = holdoutTest(rawEBSD,grid,p2c,parentId,childId,opt);
    disp(holdout)
end

%% 13. Grain size statistics
% The size is the equivalent circular diameter (ECD), the diameter of a circle
% with the same area. Grains cut by the edge of the map are excluded because
% their size is unknown. *This makes the mean too small,* because large grains
% are the most likely to be cut. The edge-corrected mean compensates for this
% (Miles-Lantuejoul weighting). Four populations are reported so that the effect
% of twins and of edge grains is visible.

grainTable = measureGrains(PAG,twinClusterId,grid,cleanEBSD,origin,parentEBSD,opt);
twinTable  = measureTwinMerged(twinMerged,PAG,grid,cleanEBSD,twinClusterId,opt);
big = grainTable.Pixels >= opt.measureMinPixels;
bigT = twinTable.Pixels >= opt.measureMinPixels;
statistics = [
    sizeStats('Twins separate, interior grains',grainTable(big & ~grainTable.TouchesEdge,:),grid)
    sizeStats('Twins merged, interior grains',  twinTable(bigT & ~twinTable.TouchesEdge,:),grid)
    sizeStats('Twins separate, all grains',     grainTable(big,:),grid)
    sizeStats('Twins merged, all grains',       twinTable(bigT,:),grid)];
if strcmpi(opt.twinPolicy,'merge')
    headline = 2; measured = twinTable(bigT & ~twinTable.TouchesEdge,:);
else
    headline = 1; measured = grainTable(big & ~grainTable.TouchesEdge,:);
end
statistics.Headline = (1:height(statistics)).' == headline;
disp(rows2vars(statistics,'VariableNamesSource','Population','VariableNamingRule','preserve'))

if isempty(measured)
    warning('PAG:noGrains','No complete grain is large enough to measure. Scan a larger area.');
else
    drawHistogram(measured,statistics(headline,:),label);
    saveFigure(outDir,'07_grain_size_histogram',opt);
end

%% 14. Sensitivity to the settings
% A trustworthy grain size should not depend strongly on the angle chosen to
% define a boundary. *Do not use these plots to pick the angle that gives the
% size you expected.* The second table repeats the merging step of Section 9
% with different angles, always starting from the same grown map.

segSensitivity = segmentationSensitivity(cleanInfo.smoothedEBSD,parentId,grid,opt);
disp(segSensitivity)
mergeTable = mergeSensitivity(job,grownGrains,grownMergeId,opt);
disp(mergeTable)
drawSensitivity(segSensitivity,mergeTable,opt,label);
saveFigure(outDir,'08_sensitivity',opt);

%% 15. Animation of the reconstruction
% Each frame is the actual state of the calculation: measured austenite, every
% growth pass, merging, and the cleaned map.

if opt.makeGif
    gifFile = fullfile(outDir,'09_reconstruction.gif');
    writeGif(gifFile,frames,frameText,grid,label);
    fprintf('Animation saved (%d frames).\n',numel(frames));
end

%% 16. Quality checks
% *OK* means no problem was detected. It does not prove that the result is
% right. *REVIEW* means a result needs checking before it is used. The limits
% are practical guides, not standards.

quality = qualityChecks(importStats,orTable,orNote,checkpoints,growth,holdout, ...
    statistics,segSensitivity,grainTable,origin,grid,rawEBSD,opt);
disp(quality(:,1:4))
for k = find(quality.Status=="REVIEW").'
    warning('PAG:quality','%s: %s',quality.Check(k),quality.Advice(k));
end

%% 17. Save everything
% Tables are saved as CSV files and in one Excel workbook. |PAG_workspace.mat|
% holds the MATLAB variables, and |run_report.txt| records the settings and
% software versions needed to repeat the analysis.

tables = struct('Statistics',statistics,'Grains',grainTable,'TwinMergedGrains',twinTable, ...
    'QualityChecks',quality,'ReconstructionFit',checkpoints,'GrowthPasses',growth, ...
    'OrientationRelationship',orTable,'HiddenAusteniteTest',holdout, ...
    'SegmentationSensitivity',segSensitivity,'MergeSensitivity',mergeTable, ...
    'ImportStatistics',importStats);
exportTables(outDir,tables);
elapsedSeconds = toc(tStart);
writeReport(outDir,specimen,opt,tables,mtexVersion,parentPhase,childPhase,p2c,orNote,elapsedSeconds);
save(fullfile(outDir,'PAG_workspace.mat'),'rawEBSD','ebsd','grains','job','parentEBSD', ...
    'cleanEBSD','PAG','twinMerged','twinClusterId','p2c','tables','opt','specimen', ...
    'mtexVersion','-v7.3');

s = statistics(headline,:);
fprintf('\n===== %s =====\n',specimen);
fprintf('%s\n  N = %d,  mean = %.2f um,  median = %.2f um,  SD = %.2f um\n', ...
    s.Population,s.N,s.Mean_um,s.Median_um,s.SD_um);
fprintf('  Checks to review: %d of %d\n',nnz(quality.Status=="REVIEW"),height(quality));
fprintf('  Finished in %.1f min. Results: %s\n',elapsedSeconds/60,outDir);

%% Functions
% The functions below do the work. They do not need to be changed.

function opt = applyBatchOverrides(opt)
% Read settings from the environment variable PAG_CONFIG (JSON text or file).
cfg = getenv('PAG_CONFIG');
if isempty(cfg), return; end
if isfile(cfg), cfg = fileread(cfg); end
s = jsondecode(cfg);
for f = fieldnames(s).'
    assert(isfield(opt,f{1}),'PAG:config','Unknown setting "%s" in PAG_CONFIG.',f{1});
    v = s.(f{1}); if isnumeric(v), v = reshape(v,1,[]); end
    opt.(f{1}) = v;
end
end

function root = initialiseMTEX()
% Find and start MTEX. A session in which MTEX already runs is reused.
if ~isempty(which('parentGrainReconstructor')) && isappdata(0,'mtex')
    root = getMTEXpref('mtexPath'); return
end
root = fileparts(which('startup_mtex'));
if isempty(root) && ispref('PAGReconstruction','mtexRoot')
    root = getpref('PAGReconstruction','mtexRoot');
end
if isempty(root) || ~isfile(fullfile(root,'startup_mtex.m')), root = searchMTEX(); end
if isempty(root)
    [f,root] = uigetfile('startup_mtex.m','Select startup_mtex.m in your MTEX folder');
    assert(strcmp(f,'startup_mtex.m'),'PAG:noMTEX', ...
        'MTEX is required. Download it from https://mtex-toolbox.github.io');
end
root = regexprep(root,'[\\/]$','');
addpath(root);
startup_mtex('noMenu');
assert(~isempty(which('parentGrainReconstructor')),'PAG:noMTEX', ...
    'MTEX at %s is too old or incomplete: parentGrainReconstructor is missing.',root);
setpref('PAGReconstruction','mtexRoot',root);
end

function root = searchMTEX()
% Look for startup_mtex.m around this script and the current folder.
root = ''; here = {pwd,fileparts(mfilename('fullpath'))};
% A running Live Script reports a temporary location, so ask the editor as well.
try docs = matlab.desktop.editor.getAll(); docs = {docs.Filename}; catch, docs = {}; end
here = [here, cellfun(@fileparts,docs,'UniformOutput',false)];
here{end+1} = userpath;
for h = here(~cellfun(@isempty,here))
    folder = h{1};
    for up = 1:4
        if numel(folder) <= 3, break; end        % never scan a whole drive
        for depth = ["","*","*/*"]
            hit = dir(fullfile(folder,depth,'startup_mtex.m'));
            if ~isempty(hit), root = hit(1).folder; return; end
        end
        folder = fileparts(folder);
    end
end
end

function [parentId,childId] = detectPhases(ebsd,opt)
% Identify FCC and BCC from space group, phase name or lattice parameter.
header = readlines(opt.ctfFile); header = header(1:min(60,end));
at = find(startsWith(header,"Phases"),1);
nPhase = length(ebsd.CSList)-1;
isFcc = false(1,nPhase); isBcc = false(1,nPhase); count = zeros(1,nPhase);
minerals = strings(1,nPhase);
for k = 1:nPhase
    field = split(header(at+k),sprintf('\t'));
    sg = NaN; if numel(field) >= 5, sg = str2double(field(5)); end
    minerals(k) = string(ebsd.CSList(k+1).mineral);
    name = lower(minerals(k));
    a = sscanf(strrep(field(1),',','.'),'%f');
    cubic = numel(a) >= 1 && contains(ebsd.CSList(k+1).pointGroup,'m-3m');
    isFcc(k) = sg==225 && a(1)>3.4 && a(1)<3.8;
    isBcc(k) = sg==229 && a(1)>2.7 && a(1)<3.0;
    if isnan(sg) || sg==0
        isFcc(k) = cubic && (contains(name,["fcc","austenite","gamma"]) || (a(1)>3.4 && a(1)<3.8));
        isBcc(k) = cubic && ~isFcc(k) && (contains(name,["bcc","ferrite","martensite","alpha"]) || (a(1)>2.7 && a(1)<3.0));
    end
    count(k) = nnz(ebsd.phaseId==k+1);
end
parentId = pick(isFcc,opt.parentPhase,'austenite (FCC)','parentPhase');
childId  = pick(isBcc,opt.childPhase,'transformed (BCC)','childPhase');

    function id = pick(isType,requested,what,setting)
        if ~isempty(requested)
            id = find(minerals==string(requested),1);
            assert(~isempty(id),'PAG:phase','Phase "%s" is not in the file. Phases: %s', ...
                requested,join(minerals,', '));
        else
            assert(any(isType),'PAG:phase', ...
                'No %s phase recognised. Set opt.%s to one of: %s',what,setting,join(minerals,', '));
            if nnz(isType & count>0) > 1
                warning('PAG:phase','Several %s phases found; using the most frequent one.',what);
            end
            c = count; c(~isType) = -1; [~,id] = max(c);
        end
        assert(count(id)>0,'PAG:phase', ...
            'The %s phase "%s" has no indexed pixels, so this method cannot be used.',what,minerals(id));
        id = id + 1;                             % CSList(1) is "not indexed"
    end
end

function grid = mapGrid(ebsd)
% Row and column of every pixel, so that maps can be drawn as plain images.
x = ebsd.pos.x(:); y = ebsd.pos.y(:);
grid.dx = median(diff(unique(round(x,4)))); grid.dy = median(diff(unique(round(y,4))));
grid.x0 = min(x); grid.y0 = min(y);
grid.nc = round((max(x)-grid.x0)/grid.dx)+1;
grid.nr = round((max(y)-grid.y0)/grid.dy)+1;
grid.index = gridIndexOf(grid,ebsd);
end

function idx = gridIndexOf(grid,ebsd)
c = round((ebsd.pos.x(:)-grid.x0)/grid.dx)+1;
r = round((ebsd.pos.y(:)-grid.y0)/grid.dy)+1;
idx = sub2ind([grid.nr grid.nc],r,c);
end

function img = paint(grid,idx,rgb)
img = ones(grid.nr*grid.nc,3);
img(idx,:) = rgb;
img = reshape(img,grid.nr,grid.nc,3);
end

function img = paintGrains(grid,ebsd,grains,colour)
id = ebsd.grainId(:); ok = id > 0;
ind = zeros(size(id)); ind(ok) = grains.id2ind(id(ok)); ok = ind > 0;
idx = gridIndexOf(grid,ebsd);
map = zeros(grid.nr,grid.nc); map(idx(ok)) = ind(ok);
for pass = 1:2       % for display only: close one-pixel gaps along boundaries
    for shift = [0 1; 0 -1; 1 0; -1 0].'
        next = circshift(map,shift.'); gap = map==0; map(gap) = next(gap);
    end
end
idx = find(map>0);
img = paint(grid,idx,colour(map(idx),:));
end

function rgb = ipfRGB(key,rot,cs,direction)
key.inversePoleFigureDirection = direction;
rgb = key.orientation2color(orientation(rot(:),cs));
rgb(any(isnan(rgb),2),:) = 1;
end

function out = quietly(fun)
% Run a function without its progress messages.
[~,out] = evalc('fun()');
end

function [p2c,T,note] = chooseOR(ebsd,grains,parentId,childId,opt)
% Compare candidate ORs at the measured austenite/BCC boundaries and select one.
csP = ebsd.CSList(parentId); csC = ebsd.CSList(childId);
KS = orientation.KurdjumovSachs(csP,csC);
job = parentGrainReconstructor(ebsd,grains,KS);
% Use only parent-child boundaries. Without the 'p2c' flag MTEX averages in a
% second fit that can be a different, symmetry-equivalent solution.
quietly(@() job.calcParent2Child('p2c'));
names = ["KS";"GT";"NW";"refine"];
ORs = {KS,orientation.GreningerTrojano(csP,csC),orientation.NishiyamaWassermann(csP,csC),job.p2c};
gB = grains.boundary(csP.mineral,csC.mineral);
assert(~isempty(gB),'PAG:noBoundary','Austenite and BCC never touch, so nothing can be reconstructed.');
mori = gB.misorientation;
v = zeros(4,4);
for k = 1:4
    f = angle(mori,ORs{k})/degree;
    v(k,:) = [angle(ORs{k},KS)/degree,median(f),100*mean(f<=3),100*mean(f<=5)];
end
T = table(names,v(:,1),v(:,2),v(:,3),v(:,4),'VariableNames', ...
    {'OR','AngleFromKS_deg','MedianBoundaryMisfit_deg','Within3deg_pct','Within5deg_pct'});
use = find(strcmpi(names,opt.orMode));
assert(~isempty(use),'PAG:orMode','opt.orMode must be KS, GT, NW or refine.');
note = sprintf('Using %s.',names(use));
if use==4
    ok = v(4,1) <= 6 && v(4,2) < v(1,2) && v(4,4) >= v(1,4);
    if ok
        note = sprintf('Using the refined OR: %.2f deg from KS, misfit %.2f deg (KS: %.2f).',v(4,1),v(4,2),v(1,2));
    else
        use = 1; note = 'The refined OR failed validation. Using ideal KS instead.';
        warning('PAG:or','%s',note);
    end
end
T.Used = (1:4).' == use;
p2c = ORs{use};
end

function growOnce(job,opt,k)
quietly(@() job.calcGBVotes('p2c','threshold',opt.growthAngle*degree));
quietly(@() job.calcParentFromVote('minProb',opt.growthMinProb(k)));
end

function pct = coverage(job)
g = job.grains;
pct = 100*sum(g.numPixel(job.isParent))/sum(g.numPixel);
end

function img = snapshot(job,grid,key)
% Image of the present state: IPF-Z for austenite, grey for remaining BCC.
g = job.grains; isP = g.phaseId==job.parentPhaseId;
colour = 0.25*ones(length(g),3);
colour(isP,:) = ipfRGB(key,g.prop.meanRotation(isP),job.csParent,vector3d.Z);
id = job.ebsdPrior.grainId(:); ok = id > 0;
ind = g.id2ind(job.mergeId(id(ok)));
idx = gridIndexOf(grid,job.ebsdPrior);
img = paint(grid,idx(ok),colour(ind,:));
end

function T = checkpoint(job,stage)
E = quietly(@() job.calcParentEBSD);
f = fitValues(E);
T = table(string(stage),nnz(job.isParent),coverage(job),numel(f), ...
    median(f),100*mean(f<=5),100*mean(f>10),'VariableNames',{'Stage','ParentGrains', ...
    'ParentPixels_pct','PixelsTested','MedianFit_deg','FitWithin5deg_pct','FitAbove10deg_pct'});
end

function f = fitValues(E)
f = [];
if isfield(E.prop,'fit'), f = E.prop.fit(:)/degree; f = f(isfinite(f)); end
if isempty(f), f = NaN; end
end

function [PAG,E,info] = cleanAndSegment(localEBSD,mergedEBSD,job,opt)
% Fill and denoise the parent map, then segment it. The inputs are not changed.
% Pixels keep their local orientation; the merged grain IDs say which pixels
% belong together. Islands absorbed by mergeInclusions, recognised by a local
% orientation far from that of their host, are treated as missing and filled.
parentId = job.parentPhaseId; cs = job.csParent;
ok = localEBSD.phaseId(:)==parentId & mergedEBSD.grainId(:)>0;
host = mergedEBSD.grainId(:);
hostInd = job.grains.id2ind(host(ok));
hostOri = orientation(reshape(job.grains.prop.meanRotation(hostInd),[],1),cs);
ownOri  = orientation(reshape(localEBSD.rotations(ok),[],1),cs);
ok(ok) = job.grains.phaseId(hostInd)==parentId & angle(ownOri,hostOri) < 15*degree;
E = localEBSD.subSet(ok);
[G,E] = calcGrains(E,gbcCustom(double(host(ok)),0.5),'minPixel',opt.cleanMinPixels);
G = smoothBoundary(G,5);
if opt.denoise
    F = halfQuadraticFilter;      % keeps sharp steps. l1TVFilter/smooth does not
    F.tol = 0.1*degree;           % accept the arguments EBSD/smooth passes in MTEX 7.0
    F.iterMax = 200;              % 0.1 deg is far below the EBSD noise level
    E = quietly(@() smooth(E,F,'fill',G));
    info.filter = 'halfQuadraticFilter, tol 0.1 deg';
else
    E = fill(E,G);
    info.filter = 'none (nearest neighbour filling only)';
end
info.smoothedEBSD = E;            % starting point of the sensitivity analysis
[PAG,E] = calcGrains(E,'angle',opt.finalAngle*degree,'minPixel',opt.cleanMinPixels);
PAG = PAG.subSet(PAG.phaseId==parentId);
assert(~isempty(PAG),'PAG:noGrains','No austenite grains remain after cleaning.');
end

function origin = pixelOrigin(grid,raw,parentEBSD,cleanEBSD,parentId)
% 1 = measured austenite, 2 = reconstructed from BCC, 3 = filled, 0 = empty
origin = zeros(grid.nr,grid.nc);
in = cleanEBSD.phaseId(:)==parentId & cleanEBSD.grainId(:)>0;
idx = gridIndexOf(grid,cleanEBSD); origin(idx(in)) = 3;
idx = gridIndexOf(grid,parentEBSD); idx = idx(parentEBSD.phaseId(:)==parentId);
idx = idx(origin(idx)==3); origin(idx) = 2;
idx = grid.index(raw.phaseId(:)==parentId); idx = idx(origin(idx)>0); origin(idx) = 1;
end

function [M,clusterId,info] = mergeTwins(PAG,opt)
% Join grain pairs whose shared boundary is mainly a Sigma3 twin boundary.
[isTwin,inner,pairs] = twinSegments(PAG,opt.twinTolerance);
len = PAG.boundary.segLength; len = len(:);
info.twinLength_pct = 100*sum(len(isTwin))/max(sum(len(inner)),eps);
M = PAG; clusterId = (1:length(PAG)).';
if isempty(pairs), return; end
[M,clusterId] = merge(PAG,pairs,'calcMeanOrientation','maxArea');
clusterId = M.id2ind(clusterId(:));
end

function [isTwin,inner,pairs] = twinSegments(grains,tolerance)
% Two austenite grains are twins if most of their shared boundary is close to
% Sigma3. Judging the whole boundary is less sensitive to noise than judging
% single pixel edges. isTwin and inner have one entry per boundary segment.
gB = grains.boundary; id = grains.phaseId(1);
inner = all(gB.grainId>0,2) & all(gB.phaseId==id,2);
isTwin = false(length(gB),1); pairs = zeros(0,2);
if ~any(inner), return; end
sub = gB.subSet(inner);
nearTwin = angle(sub.misorientation,CSL(3,grains.CSList(id))) < tolerance*degree;
len = sub.segLength; len = len(:);
[pairs,~,j] = unique(sort(sub.grainId,2),'rows');
share = accumarray(j,len.*nearTwin(:))./accumarray(j,len);
good = share > 0.5 & all(ismember(pairs,grains.id),2);
isTwin(inner) = good(j);
pairs = pairs(good,:);
end

function [edge,gap] = edgeContact(grains,grid)
% edge: the grain reaches the frame of the map, so its full size is unknown.
% gap:  percentage of its perimeter that borders an unfilled area instead.
% (The MTEX function isBoundary does not separate these two situations.)
gB = grains.boundary; V = gB.allV; F = gB.F;
near = V.x(:) < grid.x0+grid.dx/2 | V.x(:) > grid.x0+(grid.nc-1.5)*grid.dx | ...
       V.y(:) < grid.y0+grid.dy/2 | V.y(:) > grid.y0+(grid.nr-1.5)*grid.dy;
onFrame = all(near(F),2) & any(gB.grainId==0,2);
isGap = any(gB.grainId==0,2) & ~onFrame;
len = gB.segLength; len = len(:); n = length(grains);
edge = false(n,1); total = zeros(n,1); open = zeros(n,1);
for side = 1:2
    id = gB.grainId(:,side); ok = ismember(id,grains.id);
    ind = zeros(size(id)); ind(ok) = grains.id2ind(id(ok));
    edge(ind(ok & onFrame)) = true;
    total = total + accumarray(ind(ok),len(ok),[n 1]);
    open  = open  + accumarray(ind(ok & isGap),len(ok & isGap),[n 1]);
end
gap = 100*open./max(total,eps);
end

function [w,h] = extentOf(ind,nGrains,grid,idx)
% Width and height (um) of every grain, from its pixels.
[r,c] = ind2sub([grid.nr grid.nc],idx);
span = @(v) accumarray(ind,v,[nGrains 1],@max)-accumarray(ind,v,[nGrains 1],@min)+1;
w = span(c)*grid.dx; h = span(r)*grid.dy;
end

function T = measureGrains(PAG,clusterId,grid,E,origin,parentEBSD,opt)
% One row per reconstructed grain, including those excluded from statistics.
[ind,idx] = pixelsOf(PAG,E,grid); nG = length(PAG);
[w,h] = extentOf(ind,nG,grid,idx);
[edge,gap] = edgeContact(PAG,grid);
share = @(k) accumarray(ind,origin(idx)==k,[nG 1],@mean)*100;
fitMap = nan(grid.nr,grid.nc);
if isfield(parentEBSD.prop,'fit')
    fitMap(gridIndexOf(grid,parentEBSD)) = parentEBSD.prop.fit(:)/degree;
end
A = PAG.area; A = A(:); c = PAG.centroid;
[p1,P,p2] = Euler(orientation(PAG.prop.meanRotation,PAG.CSList(PAG.phaseId(1))),'Bunge');
T = table(PAG.id(:),PAG.numPixel(:),A,2*sqrt(A/pi),w,h,PAG.aspectRatio(:), ...
    c.x(:),c.y(:),edge,gap,PAG.numPixel(:)>=opt.measureMinPixels & ~edge, ...
    share(1),share(2),share(3), ...
    accumarray(ind,fitMap(idx),[nG 1],@(v) median(v,'omitnan')), ...
    clusterId(:),p1(:)/degree,P(:)/degree,p2(:)/degree,'VariableNames', ...
    {'GrainID','Pixels','Area_um2','ECD_um','Width_um','Height_um','AspectRatio', ...
    'CentroidX_um','CentroidY_um','TouchesEdge','GapPerimeter_pct','UsedInStatistics', ...
    'MeasuredAustenite_pct','Reconstructed_pct','Filled_pct','MedianFit_deg', ...
    'TwinClusterID','phi1_deg','Phi_deg','phi2_deg'});
end

function T = measureTwinMerged(M,PAG,grid,E,clusterId,opt)
[ind,idx] = pixelsOf(PAG,E,grid); nG = length(M);
[w,h] = extentOf(clusterId(ind),nG,grid,idx);
edge = edgeContact(M,grid);
A = M.area; A = A(:);
T = table((1:nG).',M.numPixel(:),A,2*sqrt(A/pi),w,h,edge, ...
    M.numPixel(:)>=opt.measureMinPixels & ~edge,accumarray(clusterId(:),1,[nG 1]), ...
    'VariableNames',{'TwinClusterID','Pixels','Area_um2','ECD_um','Width_um','Height_um', ...
    'TouchesEdge','UsedInStatistics','GrainsInCluster'});
end

function [ind,idx] = pixelsOf(grains,E,grid)
id = E.grainId(:); ok = id>0;
ind = zeros(size(id)); ind(ok) = grains.id2ind(id(ok)); ok = ind>0;
idx = gridIndexOf(grid,E); idx = idx(ok); ind = ind(ok);
end

function T = sizeStats(name,G,grid)
% Number-weighted, area-weighted and edge-corrected size statistics.
D = G.ECD_um; A = G.Area_um2; N = numel(D);
if N==0, D = NaN; A = NaN; end
W = grid.nc*grid.dx; H = grid.nr*grid.dy;
weight = W*H./(max(W-G.Width_um,eps).*max(H-G.Height_um,eps));  % 1/probability that the
if N==0 || any(G.TouchesEdge)                                   % grain lies fully inside
    corrected = NaN;
else
    corrected = sum(weight.*D)/sum(weight);
end
T = table(string(name),N,mean(D),median(D),std(D),std(D)/sqrt(max(N,1)),min(D),max(D), ...
    sum(A.*D)/sum(A),corrected,100*sum(G.Area_um2)/(W*H),'VariableNames', ...
    {'Population','N','Mean_um','Median_um','SD_um','SEM_um','Min_um','Max_um', ...
    'AreaWeightedMean_um','EdgeCorrectedMean_um','MapAreaCovered_pct'});
end

function T = holdoutTest(raw,grid,p2c,parentId,childId,opt)
% Hide austenite in random squares, reconstruct, compare with the measurement.
old = rng(1,'twister'); restore = onCleanup(@() rng(old));   % repeatable
[r,c] = ind2sub([grid.nr grid.nc],grid.index);
tiles = rand(ceil(grid.nr/opt.holdoutTile),ceil(grid.nc/opt.holdoutTile)) < opt.holdoutFraction;
hidden = tiles(sub2ind(size(tiles),ceil(r/opt.holdoutTile),ceil(c/opt.holdoutTile)));
isP = raw.phaseId(:)==parentId;
hidden = hidden(:) & isP;
T = table();
if nnz(hidden) < 100 || nnz(isP & ~hidden) < 100
    warning('PAG:holdout','Too little austenite for the hidden-austenite test.'); return
end
E = raw.subSet((isP & ~hidden) | raw.phaseId(:)==childId);
[g,E] = calcGrains(E,'angle',opt.initialAngle*degree);
job = parentGrainReconstructor(E,g,p2c);
for k = 1:numel(opt.growthMinProb), growOnce(job,opt,k); end
truth = raw.subSet(hidden); cs = raw.CSList(parentId);
truthOri = orientation(truth.rotations(:),cs);
grown = job.grains; mergeId = job.mergeId; twin = CSL(3,cs);
angles = unique([0 opt.mergeSensitivity opt.mergeAngle]);
v = zeros(numel(angles),4);
for k = 1:numel(angles)
    job.grains = grown; job.mergeId = mergeId;
    if angles(k)>0, job.mergeSimilar('threshold',angles(k)*degree); end
    R = quietly(@() job.calcParentEBSD);
    if ~isfield(R.prop,'fit'), v(k,:) = NaN; continue; end
    R = R.subSet(isfinite(R.prop.fit(:)));
    F = scatteredInterpolant(R.pos.x(:),R.pos.y(:),(1:length(R)).','nearest','nearest');
    near = F(truth.pos.x(:),truth.pos.y(:));
    predicted = orientation(reshape(R.rotations(near),[],1),cs);
    err = angle(predicted,truthOri)/degree;
    isTwin = angle(inv(predicted).*truthOri,twin)/degree < opt.twinTolerance;
    v(k,:) = [median(err),100*mean(err<=5),100*mean(err<=10),100*mean(isTwin)];
end
T = table(angles(:),repmat(nnz(hidden),numel(angles),1),v(:,1),v(:,2),v(:,3),v(:,4), ...
    (angles(:)==opt.mergeAngle),'VariableNames',{'MergeAngle_deg','HiddenPixels', ...
    'MedianError_deg','Within5deg_pct','Within10deg_pct','TwinRelatedError_pct','Used'});
end

function T = segmentationSensitivity(E,parentId,grid,opt)
a = unique([opt.sensitivityAngles opt.finalAngle]); v = zeros(numel(a),9);
for k = 1:numel(a)
    G = calcGrains(E,'angle',a(k)*degree,'minPixel',opt.cleanMinPixels);
    G = G.subSet(G.phaseId==parentId);
    M = mergeTwins(G,opt);
    v(k,:) = [length(G),interiorSizes(G,grid,opt),interiorSizes(M,grid,opt)];
end
T = array2table([a(:) v],'VariableNames',{'Angle_deg','AllGrains','N','Mean_um','Median_um', ...
    'Max_um','N_twinsMerged','Mean_um_twinsMerged','Median_um_twinsMerged','Max_um_twinsMerged'});
T.Used = T.Angle_deg==opt.finalAngle;
end

function s = interiorSizes(G,grid,opt)
% Count, mean, median and maximum ECD of complete grains above the size limit.
G = G.subSet(~edgeContact(G,grid) & G.numPixel>=opt.measureMinPixels);
D = 2*sqrt(G.area/pi); if isempty(D), D = NaN; end
s = [nnz(isfinite(D)) mean(D) median(D) max(D)];
end

function T = mergeSensitivity(job,grown,mergeId,opt)
% Repeat the merge with other angles on a scratch copy of the grown state.
J = parentGrainReconstructor(job.ebsdPrior,job.grainsPrior,job.p2c);
a = unique([opt.mergeSensitivity opt.mergeAngle]); v = zeros(numel(a),5);
for k = 1:numel(a)
    J.grains = grown; J.mergeId = mergeId;
    J.mergeSimilar('threshold',a(k)*degree);
    f = fitValues(quietly(@() J.calcParentEBSD));
    px = J.parentGrains.numPixel;
    v(k,:) = [numel(px),nnz(px>=opt.measureMinPixels),100*max(px)/sum(J.grains.numPixel), ...
        median(f),100*mean(f<=5)];
end
T = array2table([a(:) v],'VariableNames',{'MergeAngle_deg','ParentGrains','LargeParentGrains', ...
    'LargestGrain_pctOfMap','MedianFit_deg','FitWithin5deg_pct'});
T.Used = T.MergeAngle_deg==opt.mergeAngle;
end

function Q = qualityChecks(imp,orT,orNote,cp,growth,hold,st,seg,G,origin,grid,raw,opt)
% Compare key numbers with practical limits. Limits are guides, not standards.
Q = table('Size',[0 5],'VariableTypes',{'string','double','string','string','string'}, ...
    'VariableNames',{'Check','Value','Limit','Status','Advice'});
low  = @(name,v,lim,advice) add(name,v,">= "+lim,v>=lim,advice);
high = @(name,v,lim,advice) add(name,v,"<= "+lim,v<=lim,advice);
low('Indexed pixels (%)',imp.Indexed_pct,70,'Many pixels are missing, so more of the map is inferred.');
low('Retained austenite (% of indexed)',imp.Austenite_pctOfIndexed,5, ...
    'Few seeds are available. Prefer a variant-graph reconstruction.');
high('Other phases (% of map)',imp.OtherPhases_pct,2,'Other phases are treated as missing pixels.');
used = orT(orT.Used,:);
high('OR misfit at boundaries, median (deg)',used.MedianBoundaryMisfit_deg,5, ...
    'The BCC may not have formed from this austenite, or the OR is wrong.');
gain = used.MedianBoundaryMisfit_deg-min(orT.MedianBoundaryMisfit_deg);
[~,b] = min(orT.MedianBoundaryMisfit_deg);
high('OR misfit above best candidate (deg)',gain,1, ...
    "Another OR describes this map better. Repeat with opt.orMode = '"+orT.OR(b)+"' and compare.");
add('Requested OR accepted',double(~contains(orNote,'failed')),"= 1",~contains(orNote,'failed'),orNote);
low('Map assigned to austenite after growth (%)',growth.ParentPixels_pct(end),95, ...
    'Part of the BCC has no parent; it may not have formed from austenite.');
high('Fit after merging, median (deg)',cp.MedianFit_deg(end),5,'Poor agreement between BCC and assigned parents.');
low('Fit after merging, within 5 deg (%)',cp.FitWithin5deg_pct(end),80,'Poor agreement between BCC and assigned parents.');
if isempty(hold)
    add('Hidden-austenite test run',0,"= 1",false,'The reconstruction was not tested independently.');
else
    h = hold(hold.Used,:);
    high('Hidden austenite, median error (deg)',h.MedianError_deg,5,'Predicted orientations disagree with the measurement.');
    low('Hidden austenite, within 10 deg (%)',h.Within10deg_pct,85,'Predicted orientations disagree with the measurement.');
end
high('Filled pixels (%)',100*mean(origin(:)==3),25,'A large part of the map is interpolated.');
high('Empty pixels (%)',100*mean(origin(:)==0),5,'Large areas could not be reconstructed.');
big = G.Pixels>=opt.measureMinPixels;
N = st.N(st.Headline);
low('Grains measured',N,100,'Too few grains for a reliable mean. Scan a larger area or combine maps.');
high('Area in grains cut by the map edge (%)',100*sum(G.Area_um2(big&G.TouchesEdge))/sum(G.Area_um2),30, ...
    'Edge exclusion biases the mean downwards. Compare the edge-corrected mean.');
high('Largest grain / shorter map side (%)',100*max(G.ECD_um)/min(grid.nc*grid.dx,grid.nr*grid.dy),20, ...
    'The map is small compared with the largest grains.');
high('Effect of segmentation angle on mean (%)',100*(max(seg.Mean_um)-min(seg.Mean_um))/seg.Mean_um(seg.Used),15, ...
    'The mean depends on the chosen boundary angle. Inspect the boundaries.');
high('Effect of merging twins on mean (%)',100*abs(st.Mean_um(2)/st.Mean_um(1)-1),20, ...
    'State clearly whether twins are counted as grains. Report both values.');
acq = 0; try hd = raw.opt.header; acq = max(abs([hd.AcqE1 hd.AcqE2 hd.AcqE3])); catch, end
add('Acquisition surface angle in file (deg)',acq,"= 0",acq<0.1, ...
    'The specimen frame was rotated at acquisition. Verify X, Y and Z against the AZtec IPF maps. Grain sizes are unaffected.');

    function add(name,value,limit,ok,advice)
        s = "REVIEW"; if ok, s = "OK"; advice = ""; end
        Q(end+1,:) = {string(name),round(value,2),string(limit),s,string(advice)};
    end
end

function f = newFigure(varargin)
% White figure with dark text, whatever theme the MATLAB desktop uses.
f = figure('Color','w',varargin{:});
if exist('theme','file') || exist('theme','builtin'), theme(f,'light'); end
end

function img = renderKey(key)
% Draw the MTEX colour key once, off screen, and keep it as an image.
f = newFigure('Visible','off','Position',[50 50 260 220]);
plot(key,'parent',axes(f)); drawnow;
set(findall(f,'Type','text'),'FontSize',16);
tmp = [tempname '.png'];
exportgraphics(f,tmp,'Resolution',300);
img = imread(tmp); delete(tmp); close(f);
end

function drawMap(img,grid,titleText,bnd,keyImg,names,colours)
% Plain image with boundaries, scale bar, and either a colour key or a legend.
W = grid.nc*grid.dx; H = grid.nr*grid.dy;
f = newFigure('Units','pixels','Position',[60 60 680 max(300,round(530*H/W)+70)]);
ax = axes(f,'Units','normalized','Position',[0.02 0.07 0.78 0.82]);
image(ax,[0.5 grid.nc-0.5]*grid.dx,[0.5 grid.nr-0.5]*grid.dy,img);
axis(ax,'image','off'); hold(ax,'on');
mapTitle(ax,titleText);
if nargin > 3 && ~isempty(bnd)
    g = smoothBoundary(bnd{1},3); b = g.boundary; twin = twinSegments(g,bnd{2});
    drawSegments(ax,b,~twin,'k',0.8,grid);
    drawSegments(ax,b,twin,'w',0.6,grid);
end
xlim(ax,[0 W]); ylim(ax,[0 H]);
scaleBar(ax,W,H);
if nargin > 4 && ~isempty(keyImg)
    k = axes(f,'Position',[0.82 0.35 0.16 0.3]);
    image(k,keyImg); axis(k,'image','off');
end
if nargin > 5
    for i = 1:numel(names)          % legend below the map
        x = (i-1)/numel(names);
        rectangle(ax,'Position',[x*W 1.02*H 0.03*W 0.03*H],'FaceColor',colours(i,:), ...
            'EdgeColor',[.3 .3 .3],'Clipping','off');
        text(ax,(x+0.04)*W,1.035*H,names{i},'FontSize',8,'Interpreter','none');
    end
end
drawnow;
end

function mapTitle(ax,str)
% Left-aligned, so that long titles run into the free space on the right.
text(ax,0,1.02,str,'Units','normalized','Interpreter','none','FontSize',10, ...
    'FontWeight','bold','VerticalAlignment','bottom');
end

function drawSegments(ax,b,sel,colour,width,grid)
if ~any(sel), return; end
V = b.allV; F = b.F(sel,:);
x = [V.x(F(:,1)) V.x(F(:,2)) nan(size(F,1),1)].'-grid.x0+grid.dx/2;
y = [V.y(F(:,1)) V.y(F(:,2)) nan(size(F,1),1)].'-grid.y0+grid.dy/2;
line(ax,x(:),y(:),'Color',colour,'LineWidth',width);
end

function scaleBar(ax,W,H)
nice = [1 2 5 10 20 50 100 200 500 1000]; L = nice(find(nice<=W/5,1,'last'));
if isempty(L), L = W/5; end
x = 0.03*W; y = 0.95*H; t = 0.012*H;
rectangle(ax,'Position',[x-0.015*W y-0.065*H L+0.03*W 0.095*H],'FaceColor','w','EdgeColor','none');
rectangle(ax,'Position',[x y L t],'FaceColor','k','EdgeColor','none');
text(ax,x+L/2,y-0.008*H,sprintf('%g \\mum',L),'HorizontalAlignment','center', ...
    'VerticalAlignment','bottom','FontSize',8,'FontWeight','bold','Color','k');
end

function drawScalar(grid,E,value,range,titleText,barText)
img = nan(grid.nr,grid.nc); img(gridIndexOf(grid,E)) = value;
W = grid.nc*grid.dx; H = grid.nr*grid.dy;
f = newFigure('Units','pixels','Position',[60 60 680 max(300,round(530*H/W)+70)]);
ax = axes(f,'Position',[0.02 0.07 0.78 0.82]);
imagesc(ax,[0.5 grid.nc-0.5]*grid.dx,[0.5 grid.nr-0.5]*grid.dy,img,'AlphaData',isfinite(img),range);
axis(ax,'image','off'); hold(ax,'on'); colormap(ax,parula);
xlim(ax,[0 W]); ylim(ax,[0 H]); scaleBar(ax,W,H);
mapTitle(ax,titleText);
cb = colorbar(ax,'Position',[0.83 0.25 0.02 0.5]); cb.Label.String = barText;
cb.FontSize = 8;
drawnow;
end

function drawHistogram(G,s,label)
D = G.ECD_um; A = G.Area_um2;
width = max(1,round(2*iqr1(D)*numel(D)^(-1/3)));             % Freedman-Diaconis
edges = 0:width:(ceil(max(D)/width)+1)*width;
f = newFigure('Position',[60 60 680 330]);
t = tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
title(t,sprintf('%s | %s (N = %d)',label,s.Population,s.N),'Interpreter','none','FontSize',10);
ax = nexttile(t); histogram(ax,D,edges,'FaceColor',[0.25 0.52 0.78],'FaceAlpha',1,'EdgeColor','w');
xline(ax,s.Mean_um,'k-','LineWidth',1.2); xline(ax,s.Median_um,'k--','LineWidth',1.2);
smallLabels(ax,'Equivalent circular diameter (\mum)','Number of grains', ...
    sprintf('Mean %.1f (solid), median %.1f (dashed)',s.Mean_um,s.Median_um));
ax = nexttile(t); share = accumarray(discretize(D,edges),A,[numel(edges)-1 1])/sum(A)*100;
histogram(ax,'BinEdges',edges,'BinCounts',share,'FaceColor',[0.93 0.60 0.22],'FaceAlpha',1,'EdgeColor','w');
xline(ax,s.AreaWeightedMean_um,'k-','LineWidth',1.2);
smallLabels(ax,'Equivalent circular diameter (\mum)','Share of area (%)', ...
    sprintf('Area-weighted mean %.1f',s.AreaWeightedMean_um));
drawnow;
end

function smallLabels(ax,x,y,note)
% Axis labels sized for a figure as wide as a Live Editor page.
ax.FontSize = 8; box(ax,'off'); xlabel(ax,x); ylabel(ax,y);
title(ax,note,'FontSize',8,'FontWeight','normal');
end

function r = iqr1(x)
r = diff(quantile(x,[0.25 0.75])); if ~(r>0), r = max(x)/5; end
end

function drawSensitivity(S,M,opt,label)
f = newFigure('Position',[60 60 680 330]);
t = tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
title(t,[label ' | sensitivity'],'Interpreter','none','FontSize',10);
ax = nexttile(t);
plot(ax,S.Angle_deg,S.Mean_um,'o-',S.Angle_deg,S.Median_um,'s-', ...
    S.Angle_deg,S.Mean_um_twinsMerged,'^--','LineWidth',1.2,'MarkerSize',4); hold(ax,'on');
xline(ax,opt.finalAngle,':'); ylim(ax,[0 inf]);
smallLabels(ax,'Final segmentation angle (deg)','Interior grain size (\mum)','');
legend(ax,{'Mean','Median','Twins merged'},'Location','northoutside','NumColumns',3, ...
    'Box','off','FontSize',7,'IconColumnWidth',15);
ax = nexttile(t);
semilogy(ax,M.MergeAngle_deg,M.LargeParentGrains,'o-','LineWidth',1.2,'MarkerSize',4); hold(ax,'on');
xline(ax,opt.mergeAngle,':');
smallLabels(ax,'Merge angle (deg)','Number of parent grains', ...
    sprintf('Grains of at least %d pixels',opt.measureMinPixels));
drawnow;
end

function saveFigure(outDir,name,opt,alsoPdf)
file = fullfile(outDir,name);
exportgraphics(gcf,[file '.png'],'Resolution',opt.figureResolution);
if nargin > 3 && alsoPdf
    exportgraphics(gcf,[file '.pdf'],'Resolution',opt.figureResolution);
end
end

function writeGif(file,frames,texts,grid,label)
% Draw every stored state at a fixed size and append it to the animation.
H = round(760*grid.nr*grid.dy/(grid.nc*grid.dx));
f = newFigure('Visible','off','Units','pixels','Position',[50 50 760 H+40], ...
    'PaperPositionMode','auto');
for k = 1:numel(frames)
    clf(f); ax = axes(f,'Position',[0.01 0.01 0.98 0.92]);
    image(ax,[0 grid.nc*grid.dx],[0 grid.nr*grid.dy],frames{k}); axis(ax,'image','off');
    scaleBar(ax,grid.nc*grid.dx,grid.nr*grid.dy);
    title(ax,sprintf('%s | %s',label,texts{k}),'Interpreter','none','FontSize',11,'Visible','on');
    [X,map] = rgb2ind(print(f,'-RGBImage','-r96'),256,'nodither');
    delay = 1; if k==numel(frames), delay = 4; end
    if k==1, imwrite(X,map,file,'gif','LoopCount',Inf,'DelayTime',delay);
    else,    imwrite(X,map,file,'gif','WriteMode','append','DelayTime',delay); end
end
close(f);
end

function exportTables(outDir,tables)
book = fullfile(outDir,'PAG_results.xlsx');
for f = fieldnames(tables).'
    T = tables.(f{1}); if isempty(T), continue; end
    writetable(T,fullfile(outDir,[f{1} '.csv']));
    writetable(T,book,'Sheet',f{1},'WriteMode','overwritesheet');
end
end

function writeReport(outDir,specimen,opt,tables,mtexVersion,parentPhase,childPhase,p2c,orNote,seconds)
info = dir(opt.ctfFile);
[a,b,c] = Euler(p2c,'Bunge');
settings = opt; settings.ctfFile = info.name; settings.outputRoot = '';
txt = ["Prior austenite grain reconstruction report"
    "Specimen:          " + specimen
    "Date:              " + string(datetime('now'))
    "Input file:        " + info.name + " (" + info.bytes + " bytes, not modified)"
    "MATLAB:            " + version
    "MTEX:              " + mtexVersion
    "Austenite phase:   " + parentPhase
    "Transformed phase: " + childPhase
    "OR:                " + orNote
    sprintf("OR Euler angles:   %.3f %.3f %.3f deg (parent to child, Bunge)",a/degree,b/degree,c/degree)
    sprintf("Run time:          %.1f min",seconds/60)
    ""
    "SETTINGS"
    string(jsonencode(settings,'PrettyPrint',true))];
for f = ["ImportStatistics","OrientationRelationship","ReconstructionFit","HiddenAusteniteTest", ...
        "Statistics","QualityChecks"]
    T = tables.(f); if isempty(T), continue; end
    if f=="Statistics", T = rows2vars(T,'VariableNamesSource','Population','VariableNamingRule','preserve'); end
    txt = [txt; ""; upper(f); string(formattedDisplayText(T,'SuppressMarkup',true,'LineSpacing','compact'))]; %#ok<AGROW>
end
writelines(txt,fullfile(outDir,'run_report.txt'));
end
