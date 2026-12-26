function demoData = fcn_VSkel_studyLocalUpdateDemoData(resultsFile, demoDataFile)
% fcn_VSkel_studyLocalUpdateDemoData
% Research helper (card #2, W056, 2026-12-26, drafted with Claude): turns the
% results of script_study_VSkel_localUpdate into the small file that menu demo
% 13 (script_demo_VSkel_localUpdate) shows. Not part of the library and never
% on the path; see Studies/README.md.
%
% FORMAT:
%
%      demoData = fcn_VSkel_studyLocalUpdateDemoData(resultsFile, demoDataFile)
%
% INPUTS:
%
%      resultsFile: the study's localUpdate.mat (in VSkel_Studies in the
%      temporary folder)
%
%      demoDataFile: the file to write, Data/demoData_VSkel_localUpdate.mat
%
% OUTPUTS:
%
%      demoData: a structure with
%         Examples - four edits, each with its Name, OutlineBefore and
%                    OutlineAfter (closed loops, a NaN row after each), Kept and
%                    Changed (paths of the skeleton, [x1 y1 x2 y2] per row),
%                    ChangedPercent and WorkPercent
%         Drag     - the same for one corner of the horse moved step by step
%         ChangedPercent, WorkPercent - of every edit of the study
%         Nedits, NsameAsFull, Nchecked, NsameAsLibrary - its counts
%         Growth   - Ncorners, WorkFull, WorkUpdate, TimeRatio
%      It is an error if any update of Examples or Drag differs from a full run
%
% DEPENDENCIES: fcn_VSkel_studyLocalUpdate
%
% This function was written on 2026_12_26 by S. Brennan (drafted with Claude)
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - wrote the code (VertexSkeleton W061)

arguments
    resultsFile
    demoDataFile
end

%% Main code
study = load(resultsFile, 'res', 'growth');
results = study.res;

% EDIT HERE: the examples, as {shape, edit, size, name for the demo}
wanted = {
    'drawn horse', 'corner moved', 0.03, 'a corner moved';
    'drawn tree', 'notch added', 0.1, 'a notch added';
    'warehouse with perimeter pillars', 'hole moved', 0.03, 'a pillar moved';
    'random bush 1', 'wall moved', 0.03, 'a wall moved'};
for ith_example = 1:size(wanted,1)
    thisEdit = results(find(strcmp({results.shape},wanted{ith_example,1}) & strcmp({results.kind},wanted{ith_example,2}) & [results.magnitude]==wanted{ith_example,3},1));
    demoData.Examples(ith_example) = fcn_INTERNAL_oneExample(wanted{ith_example,4}, thisEdit.before, thisEdit.after);
end

% One corner of the horse, moved out step by step to where the first example
% has it and as far again
horseEdit = results(find(strcmp({results.shape},'drawn horse') & strcmp({results.kind},'corner moved') & [results.magnitude]==0.03,1));
cornersBefore = fcn_INTERNAL_corners(horseEdit.before);
cornersAfter  = fcn_INTERNAL_corners(horseEdit.after);
[~, movedCorner] = max(vecnorm(cornersAfter{1} - cornersBefore{1},2,2));
fullMove = 2*(cornersAfter{1}(movedCorner,:) - cornersBefore{1}(movedCorner,:));
Nsteps = 16;
Ncorners = size(cornersBefore{1},1);
nextCorner = mod(movedCorner,Ncorners) + 1;
previousCorner = mod(movedCorner-2,Ncorners) + 1;
Nlines = size(horseEdit.before.Lines,1);
for ith_step = 1:Nsteps
    newPlace = cornersBefore{1}(movedCorner,:) + ith_step/Nsteps*fullMove;
    movedShape = horseEdit.before;
    movedShape.Lines = [horseEdit.before.Lines; ...
        fcn_INTERNAL_lineThrough(cornersBefore{1}(previousCorner,:), newPlace); ...
        fcn_INTERNAL_lineThrough(newPlace, cornersBefore{1}(nextCorner,:))];
    movedShape.Loops{1}([movedCorner nextCorner]) = Nlines + [1 2];
    demoData.Drag(ith_step) = fcn_INTERNAL_oneExample('a corner moved', horseEdit.before, movedShape);
end

% Every edit of the study
demoData.ChangedPercent = 100*[results.changedShare];
demoData.WorkPercent    = 100*[results.workRatio];
demoData.Nedits         = numel(results);
demoData.NsameAsFull    = nnz([results.updateIsFull]);
demoData.Nchecked       = nnz([results.useLibrary]);
demoData.NsameAsLibrary = nnz([results.updateIsLibrary] & [results.useLibrary]);
demoData.Growth.Ncorners   = [study.growth.N];
demoData.Growth.WorkFull   = arrayfun(@(oneSize) mean(oneSize.w(:,2)), study.growth);
demoData.Growth.WorkUpdate = arrayfun(@(oneSize) mean(oneSize.w(:,1)), study.growth);
demoData.Growth.TimeRatio  = arrayfun(@(oneSize) median(oneSize.w(:,5)), study.growth);
save(demoDataFile, 'demoData');
end % Ends main function

%% Functions follow

%% fcn_INTERNAL_oneExample
function example = fcn_INTERNAL_oneExample(name, before, after)
% Updates the skeleton after the edit, checks it against a full run, and
% sorts its paths into kept and changed
old     = fcn_VSkel_studyLocalUpdate(before);
updated = fcn_VSkel_studyLocalUpdate(after, Old=old);
full    = fcn_VSkel_studyLocalUpdate(after);
updatedPaths = sortrows(round(fcn_INTERNAL_lastingPaths(updated, after.Size)/after.Size, 8));
fullPaths    = sortrows(round(fcn_INTERNAL_lastingPaths(full, after.Size)/after.Size, 8));
assert(isequal(size(updatedPaths),size(fullPaths)) && max(abs(updatedPaths - fullPaths),[],'all') < 1E-7, 'The update differs from a full run: %s', name);

times = updated.Arcs(:,3:4);
isKept = false(size(times,1),1);
for ith_path = 1:size(times,1)
    sameWalls = old.Arcs(:,1)==updated.Arcs(ith_path,1) & old.Arcs(:,2)==updated.Arcs(ith_path,2);
    isKept(ith_path) = any(max(abs(old.Arcs(sameWalls,3:4) - times(ith_path,:)),[],2) < 1E-7*after.Size);
end
allPaths = [updated.P0 + updated.V.*times(:,1), updated.P0 + updated.V.*times(:,2)];
pathLengths = vecnorm(allPaths(:,3:4) - allPaths(:,1:2),2,2);
example.Name = name;
example.OutlineBefore = fcn_INTERNAL_closedLoops(before);
example.OutlineAfter  = fcn_INTERNAL_closedLoops(after);
example.Kept    = allPaths(isKept,:);
example.Changed = allPaths(~isKept,:);
example.ChangedPercent = 100*sum(pathLengths(~isKept))/sum(pathLengths);
example.WorkPercent = 100*(updated.Ntests + updated.Ncollapse)/(full.Ntests + full.Ncollapse);
end % Ends fcn_INTERNAL_oneExample

%% fcn_INTERNAL_lastingPaths
function paths = fcn_INTERNAL_lastingPaths(run, shapeSize)
% The two ends of every path that lasts longer than rounding
times = run.Arcs(:,3:4);
isLasting = times(:,2) - times(:,1) > 1E-7*shapeSize;
paths = [run.P0 + run.V.*times(:,1), run.P0 + run.V.*times(:,2)];
paths = paths(isLasting,:);
end % Ends fcn_INTERNAL_lastingPaths

%% fcn_INTERNAL_closedLoops
function points = fcn_INTERNAL_closedLoops(shape)
% The loops of a shape, each closed, with a NaN row after each
points = zeros(0,2);
for oneLoop = fcn_INTERNAL_corners(shape)
    points = [points; oneLoop{1}([1:end 1],:); nan nan]; %#ok<AGROW>
end
end % Ends fcn_INTERNAL_closedLoops

%% fcn_INTERNAL_corners
function loops = fcn_INTERNAL_corners(shape)
% The corners of every loop: corner k is where wall k meets wall k+1
loops = cell(1,numel(shape.Loops));
for ith_loop = 1:numel(loops)
    wallNumbers = shape.Loops{ith_loop};
    Nwalls = numel(wallNumbers);
    corners = zeros(Nwalls,2);
    for ith_wall = 1:Nwalls
        twoLines = shape.Lines(wallNumbers([ith_wall mod(ith_wall,Nwalls)+1]),:);
        corners(ith_wall,:) = (twoLines(:,1:2)\twoLines(:,3))';
    end
    loops{ith_loop} = corners;
end
end % Ends fcn_INTERNAL_corners

%% fcn_INTERNAL_lineThrough
function lineRow = fcn_INTERNAL_lineThrough(firstPoint, secondPoint)
% The wall's line, [nx ny d], with the inside on the left
direction = (secondPoint - firstPoint)/norm(secondPoint - firstPoint);
normal = [-direction(2) direction(1)];
lineRow = [normal sum(normal.*firstPoint)];
end % Ends fcn_INTERNAL_lineThrough
