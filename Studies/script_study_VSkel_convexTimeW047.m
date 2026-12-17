% script_study_VSkel_convexTimeW047.m
% A research study of 2026-12-16 (drafted with Claude), moved into the repo
% on 2026-12-17 (Q172 A, D069) so it can be rerun: see Studies/README.md.
% Not on the path. Run from MATLAB with run('<repo>/Studies/script_study_VSkel_convexTimeW047.m').
studyRun_main();
function studyRun_main()
% W047 timing (drafted with Claude, 2026-12-16): one snapshot (L002: not
% a benchmark) of finding the shape at one cut two ways: the whole
% skeleton, then shapeAtCut; or bisector cuts, then the real-walls rule.
% Uses the helper functions of claudeRun_convexW047.m by copying the
% three that are needed. Writes convexTimeW047.txt.
scratch  = fullfile(tempdir,'VSkel_Studies'); % results (.txt, .mat) go here
if ~isfolder(scratch), mkdir(scratch); end
repoRoot = fileparts(fileparts(mfilename('fullpath'))); % this file is in <repo>/Studies
cd(repoRoot);
evalc('evalin(''base'',''run(''''script_demo_VSkel.m'''')'')');
addpath(fileparts(mfilename('fullpath'))); % the study helpers in Studies/
fid = fopen(fullfile(scratch,'convexTimeW047.txt'),'w','n','UTF-8');
cleanupObj = onCleanup(@() fclose('all')); %#ok<NASGU>
warningState = warning('off','all');
restoreWarnings = onCleanup(@() warning(warningState)); %#ok<NASGU>
names = {'two rooms','star, four tips inward','showcase floor plan','single bush'};
for k = 1:numel(names)
    loops = fcn_VSkel_loadTestShape(names{k}); v = loops{1};
    if ~isequal(v(1,:),v(end,:)), v = [v; v(1,:)]; end %#ok<AGROW>
    tic; [~, cuts, skel] = evalc('fcn_VSkel_polytopeFindVertexSkeleton(v, -1)');
    st = fcn_VSkel_storeSkeleton(cuts, skel, FigNum=-1); tSkel = toc;
    t = 0.25*cuts(end);
    tic; for r = 1:20, fcn_VSkel_shapeAtCut(st, t, FigNum=-1); end; tRead = toc/20;
    tic; out = fcn_VSkel_studyConvexGlue(v(1:end-1,:), t); tGlue = toc; %#ok<NASGU>
    fprintf(fid,'%-24s corners %3d | skeleton + store %.3f s, then each cut %.5f s | bisector cuts + real-walls glue, one cut %.3f s\n', ...
        names{k}, size(v,1)-1, tSkel, tRead, tGlue);
end
end
