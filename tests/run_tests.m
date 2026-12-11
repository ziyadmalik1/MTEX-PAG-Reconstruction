function results = run_tests(outputRoot,caseNames)
% RUN_TESTS  Execute the complete workflow on artificial maps with known grains.
%
%   run_tests                         % all cases, results in a temporary folder
%   run_tests('C:\temp\pagtests')     % keep the output
%   run_tests('',"baseline")          % one case only
%
% Every case runs src/PAG_Reconstruction.m from start to finish, exactly as a
% user would, and compares the exported results with the known structure. No
% experimental data are needed. Allow about 2 minutes per case.

here = fileparts(mfilename('fullpath')); addpath(here);
script = fullfile(here,'..','src','PAG_Reconstruction.m');
if nargin < 1 || isempty(outputRoot), outputRoot = tempname; end
if ~isfolder(outputRoot), mkdir(outputRoot); end
clearCfg = onCleanup(@() setenv('PAG_CONFIG',''));
assert(~isempty(which('parentGrainReconstructor')), ...
    'Start MTEX before running the tests (startup_mtex).');

% name, map options, workflow settings, limits [mean error %, minimum purity %]
cases = {
 'baseline',       {},                                   struct(),                      [5 95]
 'repeat',         {},                                   struct(),                      [5 95]
 'refined_OR',     {},                                   struct('orMode','refine'),     [5 95]
 'true_OR_is_KS',  {'OR','KS'},                          struct(),                      [5 95]
 'low_retained',   {'retained',0.15},                    struct(),                      [10 90]
 'poor_indexing',  {'indexed',0.60},                     struct(),                      [10 90]
 'bent_lattice',   {'gradient',12,'seed',4},             struct(),                      [10 90]
 'second_map',     {'seed',7,'numGrains',90},            struct(),                      [5 95]
 'negative_control',{'randomChild',true},                struct(),                      [NaN NaN]};
if nargin > 1, cases = cases(ismember(string(cases(:,1)),string(caseNames)),:); end

results = table();
for k = 1:size(cases,1)
    [name,mapOpt,settings,limit] = cases{k,:};
    fprintf('\n################ %s\n',name);
    ctf = fullfile(outputRoot,[name '.ctf']);
    truth = make_synthetic_ctf(ctf,mapOpt{:});
    before = fileHash(ctf);
    settings.ctfFile = ctf; settings.outputRoot = outputRoot; settings.makeGif = k==1;
    setenv('PAG_CONFIG',jsonencode(settings));
    old = dir(fullfile(outputRoot,[name '_PAG_*']));
    runIsolated(script);
    new = dir(fullfile(outputRoot,[name '_PAG_*']));
    new = new(~ismember({new.name},{old.name}));
    out = fullfile(new(1).folder,new(1).name);
    assert(strcmp(before,fileHash(ctf)),'The input file was modified.');

    S = readtable(fullfile(out,'Statistics.csv'),'TextType','string');
    Q = readtable(fullfile(out,'QualityChecks.csv'),'TextType','string','Delimiter',',');
    t = trueSizes(truth.grainMap,truth.settings.step);
    tp = trueSizes(truth.parentMap,truth.settings.step);
    [purity,completeness] = compareLabels(out,truth);
    r = table(string(name),t.N,S.N(1),t.mean,S.Mean_um(1),100*(S.Mean_um(1)/t.mean-1), ...
        tp.N,S.N(2),tp.mean,S.Mean_um(2),t.meanAll,S.EdgeCorrectedMean_um(1), ...
        purity,completeness,nnz(Q.Status=="REVIEW"),'VariableNames', ...
        {'Case','TrueN','N','TrueMean_um','Mean_um','MeanError_pct','TrueN_twinsMerged', ...
        'N_twinsMerged','TrueMean_twinsMerged_um','Mean_twinsMerged_um', ...
        'TrueMean_allGrains_um','EdgeCorrectedMean_um','Purity_pct','Completeness_pct','ChecksToReview'});
    if strcmp(name,'negative_control')
        q = Q(contains(Q.Check,["OR misfit at","Hidden austenite","Fit after"]),:);
        r.Passed = any(q.Status=="REVIEW");        % the checks must raise the alarm
    else
        r.Passed = abs(r.MeanError_pct)<=limit(1) && purity>=limit(2) && completeness>=limit(2) ...
            && abs(r.N/t.N-1)<=0.1 && abs(r.N_twinsMerged/tp.N-1)<=0.1 ...
            && abs(r.Mean_twinsMerged_um/tp.mean-1)<=0.1;
        % the sensitivity table must reproduce the headline result exactly
        seg = readtable(fullfile(out,'SegmentationSensitivity.csv')); seg = seg(seg.Used==1,:);
        assert(seg.N==S.N(1) && abs(seg.Mean_um-S.Mean_um(1))<1e-9 && ...
            seg.N_twinsMerged==S.N(2),'Tables are inconsistent.');
    end
    results = [results; r]; %#ok<AGROW>
    writetable(results,fullfile(outputRoot,'test_results.csv'));
end

if all(ismember(["baseline","repeat"],results.Case))
    a = results(results.Case=="baseline",2:end); b = results(results.Case=="repeat",2:end);
    assert(isequaln(a,b),'Two runs of the same map gave different results.');
    fprintf('\nRepeatability: two independent runs gave identical results.\n');
end

% A map without austenite must stop with a clear message.
if nargin < 2
    ctf = fullfile(outputRoot,'no_austenite.ctf'); make_synthetic_ctf(ctf,'retained',0);
    setenv('PAG_CONFIG',jsonencode(struct('ctfFile',ctf,'outputRoot',outputRoot)));
    id = '';
    try runIsolated(script); catch err, id = err.identifier; end
    assert(strcmp(id,'PAG:phase'),'Expected a clear error for a map without austenite, got "%s".',id);
    fprintf('A map without austenite is rejected with a clear message.\n');
end

disp(results)
fprintf('%d of %d cases passed. Output: %s\n',nnz(results.Passed),height(results),outputRoot);
assert(all(results.Passed),'At least one test case failed.');
end

function runIsolated(script)
% The script clears its workspace, so it gets one of its own.
run(script);
close all;
end

function s = trueSizes(L,step)
% Sizes of the true grains, selected with the rules of the workflow.
A = accumarray(L(:),1);
edge = unique([L(1,:) L(end,:) L(:,1).' L(:,end).']);
big = find(A>=50); D = 2*sqrt(A*step^2/pi);
in = setdiff(big,edge);
s.N = numel(in); s.mean = mean(D(in)); s.meanAll = mean(D(big));
end

function [purity,completeness] = compareLabels(out,truth)
% Purity falls when true grains are joined, completeness when they are split.
w = load(fullfile(out,'PAG_workspace.mat'),'cleanEBSD'); E = w.cleanEBSD;
step = truth.settings.step; L = truth.grainMap;
ok = E.grainId(:)>0;
r = round(E.pos.y(:)/step)+1; c = round(E.pos.x(:)/step)+1;
t = L(sub2ind(size(L),r(ok),c(ok))); id = E.grainId(:); id = id(ok);
C = accumarray([double(id) t(:)],1,[],[],0,true);
purity = 100*full(sum(max(C,[],2)))/numel(id);
completeness = 100*full(sum(max(C,[],1)))/numel(id);
end

function h = fileHash(f)
md = java.security.MessageDigest.getInstance('SHA-256');
fid = fopen(f); b = fread(fid,Inf,'*uint8'); fclose(fid);
h = sprintf('%02x',typecast(md.digest(b),'uint8'));
end
