%% Introduction to and Purpose of the Code
% This is the explanation of the code that can be found by running
%       script_demo_VSkel.m
% This is a script to demonstrate the functions within the VSkel code
% library. This code repo is typically located at:
%   https://github.com/ivsg-psu/ivsg-psu-PathPlanning_MapTools_VertexSkeleton
%
% If you have questions or comments, please contact Sean Brennan at
% sbrennan@psu.edu
%
% Standalone since 2026-12-15: the library needs nothing but MATLAB. This
% demo sets up its own path and runs its own menu; it no longer follows the
% IVSG template's main demo and bootstrap (last followed: template release
% v1.5, main demo v1.6; the exceptions are in
% Documents/Claude/style_exceptions.md, VertexSkeleton W041, D053).
%
% The purpose of the code is to determine the paths that verticies follow
% if the edges of polytopes defined by the verticies are shrunk inward.

% REVISION HISTORY:
%
% Releases before the one in progress are one line each. The release in
% progress is written in full below. At release time, CUT its entry (not
% copy) into README.md, "Release notes", and leave one line here in its
% place.
%
% 2025_04_29 by Sean Brennan, sbrennan@psu.edu
% - First creation of the repo, from the Laps code and MapGen's polytope
%   % shrinking functions
%
% 2025_05_31 by Sean Brennan, sbrennan@psu.edu
% - GeometryClass updated for 3D vertex skeletons; all functions use
%   % polytope structures (2D, 3D, etc.)
%
% 2025_10_02 by Sean Brennan, sbrennan@psu.edu
% - Updated DebugTools, PathClass, PlotRoad; docstring fix in
%   % fcn_VSkel_polytopeFindMaxEdgeCut; 2nd output
%   % unit_vertex_projection_vectors in
%   % fcn_VSkel_polytopeFindUnitDirectionVectors
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Moved to the IVSG template v1.4 (release VSkel_2026_12_14; details in
%   % README.md, "Release notes")
%
% 2026_12_11b by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - 2DConvex file renamed; test-all script removed (release VSkel_2026_12_14)
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Holes, clean-up, Name=Value options, GIFs, weighted skeleton, pruning
%   % (release VSkel_2026_12_14)
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Six menu demos as panels with explanation files; release
%   % VSkel_2026_12_14
%
% 2026_12_14b by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Installer from DebugTools_2026_12_14: a fresh clone installs whatever
%   % its folder is called (release VSkel_2026_12_14b; details in
%   % README.md, "Release notes")
%
% 2026_12_14c by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demos 7 and 8, labels, bootstrap v1.5 (release VSkel_2026_12_15;
%   % details in README.md, "Release notes")
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Weighted gating, stored skeletons, menu demo 9, faster edge cut, four
%   % fixes (release VSkel_2026_12_16; details in README.md, "Release
%   % notes")
%
% 2026_12_15b by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Release in progress: a standalone library (VertexSkeleton W040, W041,
%   % D053). No other IVSG library is needed: PathClass and GeometryClass
%   % were dropped (Q121 B, W040), and every input check is done by the
%   % library's own fcn_VSkel_checkInput, declared in each function's
%   % arguments block, instead of DebugTools. This demo replaces the IVSG
%   % BOOTSTRAP block and the Installer folder with a short setup of its
%   % own (the path, the two flags, a release check) and its own menu.
%   % Labels of walls on one line keep their own numbers (B032). The
%   % library is 2D only: the 3D code is cut out and set aside in
%   % Archive3D/ for a future 3D repo (W043, D060). EnclosedSpheres
%   % solves its three-wall systems all at once (W038). Release
%   % VSkel_2026_12_16b (details in README.md, "Release notes").
%
% 2026_12_16 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Release in progress: the demos play in the Templates repo's navigator
%   % and the menu is a figure (VertexSkeleton W051, D063, D064). From
%   % release Templates_2026_12_16 (template v1.6), copied and renamed:
%   % fcn_VSkel_demoPanels (replacing this repo's own: drawn icons in a
%   % control strip, a progress bar to click along, a Close button and
%   % q/Escape, optional Marks, the speed kept between demos),
%   % fcn_VSkel_demoMenu (a menu figure instead of the Command Window menu
%   % and its fcn_INTERNAL_demoMenu) and fcn_VSkel_demoIcon. The demo titles
%   % lose their "1." numbers (the menu numbers them). Answers given in
%   % advance for tests are now in MATLABFLAG_VSKEL_DEMO_MENU_RESPONSES (was
%   % MATLABFLAG_VSKEL_MENU_RESPONSES; Q158 B). The setup runs again when
%   % the path set earlier in the session does not reach this copy's
%   % Functions folder, for example after a branch switch added files
%   % (B035).
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Release in progress, continued: fields of shapes (VertexSkeleton card
%   % #1, D065-D069): fcn_VSkel_fieldBuild, fcn_VSkel_fieldAtValue (one cut
%   % or one expansion for all; Contact 'overlap', 'merge',
%   % 'mergeSkeleton', 'stop'), fcn_VSkel_animateField, and
%   % fcn_VSkel_shapeAtExpansion (one shape grown from its seed, optionally
%   % from a skeleton pruned by depth, B036 fixed in it); menu demo 10
%   % (fields); five drawn test shapes in fcn_VSkel_loadTestShape; the
%   % research studies in Studies/ (Q172 A).
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Release in progress, continued: almost symmetric shapes (such as a
%   % turned L with rounded corners) no longer loop forever or give points
%   % outside the shape (B037), and the 2DConvex skeleton no longer stops at
%   % turned right angles (B038). Both found by MapGenClassLibrary
%   % (VertexSkeleton W058). New outputs: the true clearance
%   % (fcn_VSkel_pruneVertexSkeleton, B034) and the cut at which a shape is
%   % flat (both skeleton functions, Q178 A). One shared rule for how far a
%   % shape can grow outward (B036, Q176 A). Shapes grow through the open
%   % space around them (fcn_VSkel_openSpaceSkeleton, Q189 A), and
%   % fcn_VSkel_shapeFromPrunedSkeleton prunes whole branches (Q190 A).
%   % Demo 10 after Sean's reviews (T014, T014b). Release VSkel_2026_12_26 (details in README.md, "Release
%   % notes").
%
% 2026_12_26b by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Release VSkel_2026_12_26b (details in README.md, "Release notes"): the skeleton is much faster on detailed shapes
%   % (200 corners in 0.2 s instead of 16 s): fcn_VSkel_findCornerWallHits
%   % tests every corner against every wall at once, and each corner's next
%   % landing is kept between events (VertexSkeleton W054, Q206 B)
% - Release in progress, continued: the weighted skeleton takes shapes with
%   % holes (W042; menu demo 6, two new examples);
%   % fcn_VSkel_findHallwayRoute, a route for a round robot along the
%   % hallways of a skeleton, and menu demo 11, the main results of the
%   % potential-field study (W057, Q203 A); fcn_VSkel_shapeAtCutDirect, the
%   % shape at one cut without a skeleton (W055, Q197 B)
% - Release in progress, continued: rooms with three or more pillars that
%   % meet each other first no longer stop with an error (VertexSkeleton B043)
% - Release in progress, continued: almost symmetric shapes (B039, B045), the
%   % weighted skeleton on rooms with several pillars (B044), and its warning
%   % far from the origin (B042) fixed
% - Release in progress, continued: the skeleton checks its own area at every
%   % event, and where rounding spoiled it, finds it again with the corners
%   % moved a little (B046); the shape at one cut without a
%   % skeleton (W060) and the local-update study (W061) as menu demos
% - Release in progress, continued: menu demos 11 to 15 in a new order
%   % (Sean, D085): 11 scaling (new, W063), 12 locality (W061), 13 convex
%   % pieces (new, W064), 14 the direct cut (W060), 15 potential fields.
%   % New functions fcn_VSkel_decomposeToConvex, _skeletonOfPieces,
%   % _predictChange, _findFirstStep, _findInwardPaths, _wallHeights (W062).
%   % No dashed or dotted lines in the demos (L009)
%
% 2026_12_26c by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Release in progress: the to-do notes of 2025_10_02 are settled and
%   % removed, with the leftover comments they pointed to in
%   % fcn_VSkel_polytopeFindVertexSkeleton and
%   % fcn_VSkel_polytopeFillStructureFromVertices; no result changes
%   % (VertexSkeleton W067)
% - Release in progress, continued: a single shape grown outward is drawn and
%   % labelled right however far it grows (new fcn_VSkel_outwardSkeleton,
%   % W070), also where its outline touches itself (B047); a merged weighted
%   % wall is coloured by its merged weight (new field wallWeight, W071)
% - Release in progress, continued: the demo player and menu of Templates
%   % v1.10, with one slowdown fixed (B048); menu titles short enough for
%   % their row (W069)
% - Release in progress, continued: much faster skeletons of long shapes,
%   % such as maps of buildings: fcn_VSkel_movingCornersFromLoops (a compact
%   % list), fcn_VSkel_movingCornersAtCut (the outline at one cut) and
%   % fcn_VSkel_movingCornersToSkeleton (the usual skeleton) (W068, Q224)

% TO-DO:
%
% (none open; ideas for later are under "Someday" in
% Documents/Claude/work_queue.md)


%% Make sure we are running out of root directory
st = dbstack;
thisFile = which(st(1).file);
[filepath,~,~] = fileparts(thisFile);
cd(filepath);


%% Settings for this repo (EDIT HERE)

% Short name of this repo, as used in function names (fcn_VSkel_...) and
% in its environment flags (MATLABFLAG_VSKEL_...)
repoSettings.RepoShortName = 'VSkel';

% The MATLAB release this code is tested on. Users on another release are
% warned once, at setup.
repoSettings.ExpectedRelease = '2025b';

% Folders of this repo to add to the MATLAB path (with their subfolders)
repoSettings.ProjectFolders = {'Functions','Data','DemoScripts'};


%% Set up the workspace
% Puts this repo's folders on the path and sets the library's two flags,
% once per MATLAB session. Nothing is downloaded: the library needs only
% MATLAB. To set up again in the same session, clear
% flag_VSkel_Folders_Initialized first.
flagSetupNeeded = ~exist('flag_VSkel_Folders_Initialized','var') || 0==flag_VSkel_Folders_Initialized;
if ~flagSetupNeeded
	% The path set earlier in this session may miss files added since (a
	% branch switch, a new release), or point at another copy of this repo.
	% If MATLAB does not find this copy's demo menu, set up again (B035).
	rehash path
	if ~strcmpi(which('fcn_VSkel_demoMenu'), fullfile(filepath,'Functions','fcn_VSkel_demoMenu.m'))
		fprintf(1,'Setting up again: the path set earlier in this session does not reach this copy''s Functions folder.\n');
		flagSetupNeeded = true;
	end
end
if flagSetupNeeded
	fcn_INTERNAL_setupWorkspace(repoSettings);
	flag_VSkel_Folders_Initialized = 1;
else
	fprintf(1,'Skipping setup: it was done earlier in this session.\n');
end


%% Start of Demo Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _____ _             _            __   _____                          _____          _
%  / ____| |           | |          / _| |  __ \                        / ____|        | |
% | (___ | |_ __ _ _ __| |_    ___ | |_  | |  | | ___ _ __ ___   ___   | |     ___   __| | ___
%  \___ \| __/ _` | '__| __|  / _ \|  _| | |  | |/ _ \ '_ ` _ \ / _ \  | |    / _ \ / _` |/ _ \
%  ____) | || (_| | |  | |_  | (_) | |   | |__| |  __/ | | | | | (_) | | |___| (_) | (_| |  __/
% |_____/ \__\__,_|_|   \__|  \___/|_|   |_____/ \___|_| |_| |_|\___/   \_____\___/ \__,_|\___|
%
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Start%20of%20Demo%20Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

disp('Welcome to the demo code for the VSkel library!')

%% The demo menu
% A menu, in its own figure, of the demos in the DemoScripts folder
% (fcn_VSkel_demoMenu, in Functions; from the Templates repo, W051): click
% a demo, or type its number. Each says about how long it takes. Each demo
% is one script that plays its work as panels in one figure, named with
% the demo's number. The menu runs it in the base workspace, so its
% results are there afterward, then prints the one line that runs it
% outside the menu, so it can be copied. Enter runs the next demo not yet
% shown; "Play all" runs every demo not yet shown; "Start over" clears the
% "shown" marks; "Close" (or q) closes the menu. The menu remembers which
% demos were shown in Data/answersSoFar_VSkel_demo.mat (git-ignored). It
% needs a person, so it is skipped when MATLAB was started with -batch,
% unless a test gives it answers in advance (see below).

% EDIT HERE: false skips the menu (for example, to only set up the path)
flagShowDemoMenu = true;

% EDIT HERE: the demos, one row each: the script's name (in DemoScripts),
% its title, and about how long it takes. This is the only list of demos.
% Keep titles under about 50 characters: a longer one does not fit its row.
% Rows 1 to 6 are a course, in order; each has an explanation in
% Documents/Documentation_VSkel_DemoExplanation_<name>.md, <name> being
% the end of the script's name (VertexSkeleton W019). Each plays by itself
% and then waits, with buttons to step back and forward (W024).
demoList = {
	'script_demo_VSkel_convex',          'What the vertex skeleton is, on a convex shape', 'plays about 65 s';
	'script_demo_VSkel_nonconvex',       'Non-convex shapes: inward corners and splits', 'plays about 80 s';
	'script_demo_VSkel_holes',           'Shapes with holes: they grow and join the walls', 'plays about 75 s';
	'script_demo_VSkel_cleanup',         'Fixing poorly drawn outlines and holes', 'plays about 60 s';
	'script_demo_VSkel_walkway',         'Finding the walkway by pruning: three cases', 'plays about 40 s';
	'script_demo_VSkel_weighted',        'The weighted skeleton: walls at their own speeds', 'plays about 115 s';
	'script_demo_VSkel_timing',          'Timing: find the skeletons again, or reuse them?', 'plays about 60 s';
	'script_demo_VSkel_methods',         'Skeleton, polybuffer and eroded image compared', 'plays about 75 s';
	'script_demo_VSkel_labels',          'Labels: which corner is which as a shape moves', 'plays about 50 s';
	'script_demo_VSkel_fields',          'A field of shapes, shrunk or grown together', 'plays about 50 s';
	'script_demo_VSkel_scaling',         'How a skeleton''s time grows with its corners', 'plays about 40 s';
	'script_demo_VSkel_locality',        'A local change affects the skeleton only nearby', 'plays about 45 s';
	'script_demo_VSkel_convexPieces',    'The skeleton of a shape from its convex pieces', 'plays about 100 s';
	'script_demo_VSkel_directCut',       'The shape at one cut, with no skeleton', 'plays about 45 s';
	'script_demo_VSkel_potentialFields', 'A robot''s route: potential field or hallways?', 'plays about 50 s';
	};

if flagShowDemoMenu
	% Under matlab -batch no one can click, so the menu is skipped, unless
	% a test has given the answers in MATLABFLAG_VSKEL_DEMO_MENU_RESPONSES
	% (for example '3|q': run demo 3, then close; '' between two bars is
	% Enter). Answers given that way never read or write the memory file,
	% so a test leaves a person's marks as they were.
	menuResponses = getenv('MATLABFLAG_VSKEL_DEMO_MENU_RESPONSES');
	if batchStartupOptionUsed && isempty(menuResponses)
		fprintf(1,'The demo menu is skipped: MATLAB was started with -batch, so no one can answer it.\n');
	else
		if isempty(menuResponses)
			menuMemoryFile = fullfile(filepath, 'Data', 'answersSoFar_VSkel_demo.mat');
		else
			menuMemoryFile = '';
		end
		fcn_VSkel_demoMenu(demoList, MenuTitle=sprintf('%s demos', repoSettings.RepoShortName), ...
			MemoryFile=menuMemoryFile, Responses=menuResponses);
	end
end


%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|   \__,_|_| |_|\___|\__|_|\___/|_| |_|___/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% fcn_INTERNAL_setupWorkspace
function fcn_INTERNAL_setupWorkspace(repoSettings)
% Puts the repo's folders (and their subfolders) on the path, sets the
% library's two environment flags, and warns once if this MATLAB is not
% the release the code is tested on. Uses only MATLAB's own functions.

% This repo's folders on the path
fprintf(1,'Adding this repo''s folders to the path:\n');
for ith_folder = 1:length(repoSettings.ProjectFolders)
	thisFolder = fullfile(pwd, repoSettings.ProjectFolders{ith_folder});
	if isfolder(thisFolder)
		addpath(genpath(thisFolder));
		fprintf(1,'\t%s\n', repoSettings.ProjectFolders{ith_folder});
	end
end

% The library's flags: input checks that are not in an arguments block
% (those always run) are on, debug printing is off
upperName = upper(repoSettings.RepoShortName);
setenv(sprintf('MATLABFLAG_%s_FLAG_CHECK_INPUTS',upperName),'1');
setenv(sprintf('MATLABFLAG_%s_FLAG_DO_DEBUG',upperName),'0');

% Warn once if this is not the release the code is tested on
thisRelease = version('-release');
if ~strcmpi(thisRelease, repoSettings.ExpectedRelease)
	saved = warning("query","backtrace");
	warning("off","backtrace");
	if str2double(thisRelease(1:4)) < str2double(repoSettings.ExpectedRelease(1:4))
		warning(['Expected MATLAB release %s, but found the older release %s. ' ...
			'Older releases are more likely to give errors in this code.'], repoSettings.ExpectedRelease, thisRelease);
	else
		warning(['Expected MATLAB release %s, but found release %s. Other releases ' ...
			'have not been tested yet but should work; please report any problem.'], repoSettings.ExpectedRelease, thisRelease);
	end
	warning(saved);
	fcn_INTERNAL_waitForKey;
end
end % Ends fcn_INTERNAL_setupWorkspace

%% fcn_INTERNAL_waitForKey
function fcn_INTERNAL_waitForKey
% Waits for a key after a warning, so it can be read. Started with -batch,
% MATLAB has no one to press a key (and pause with no arguments stops with
% an error there), so it goes on at once.
if batchStartupOptionUsed
	return;
end
fprintf(1,'Press any key to continue.\n');
pause;
end % Ends fcn_INTERNAL_waitForKey
