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

% TO-DO:
%
% 2025_10_02 by Sean Brennan, sbrennan@psu.edu
% - (Done 2026-12-15, VertexSkeleton W033: fcn_VSkel_polytopeFindMaxEdgeCut
%   % now solves every edge at once, with the same results, and no
%   % longer calls the path library.) The slowest step is now
%   % fcn_VSkel_polytopeFindEnclosedSpheres (about 78% of the time on a
%   % 56-edge bush, profiled 2026-12-15), where MATLAB's rank is called
%   % tens of thousands of times (Q122, card W038)
% - There's a warning in fcn_VSkel_polytopeFindVertexSkeleton (look for
%   % error) that discourages the use of unit vector calculations, or that
%   % this needs to be fixed. Suspect this is for the 3D case. Need to
%   % check this!
% - See fcn_VSkel_polytopeFillStructureFromVertices. There's a call to
%   % fcn_INTERNAL_checkFaceContainsVertex that is not done.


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
if ~exist('flag_VSkel_Folders_Initialized','var') || 0==flag_VSkel_Folders_Initialized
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
% A menu, in the Command Window, of the demos in the DemoScripts folder:
% type an option's number and press Enter (Enter alone runs the next demo
% not yet shown). Each option says about how long it takes. Each demo is
% one script that shows its work in one figure, titled with the option's
% number. The menu runs it in the base workspace, so its results are there
% afterward, then prints the one line that runs it outside the menu, so it
% can be copied. q leaves the menu; s clears the "shown" marks. The menu
% remembers which demos were shown in Data/answersSoFar_VSkel_demo.mat
% (git-ignored). It needs a person at the keyboard, so it is skipped when
% MATLAB was started with -batch, unless a test gives it scripted answers
% in the environment variable MATLABFLAG_VSKEL_MENU_RESPONSES, separated
% by | (for example '1|q': run demo 1, then quit).

% EDIT HERE: false skips the menu (for example, to only set up the path)
flagShowDemoMenu = true;

% EDIT HERE: the demos, one row each: the script's name (in DemoScripts),
% its title, and about how long it takes. This is the only list of demos.
% Rows 1 to 6 are a course, in order; each has an explanation in
% Documents/Documentation_VSkel_DemoExplanation_<name>.md, <name> being
% the end of the script's name (VertexSkeleton W019). Each plays by itself
% and then waits, with buttons to step back and forward (W024).
demoList = {
	'script_demo_VSkel_convex',          '1. What the vertex skeleton is, on a convex shape', 'plays about 65 s';
	'script_demo_VSkel_nonconvex',       '2. Non-convex shapes: inward corners, splits and lines', 'plays about 80 s';
	'script_demo_VSkel_holes',           '3. Shapes with holes: holes grow, join the walls, split the shape', 'plays about 75 s';
	'script_demo_VSkel_cleanup',         '4. Fixing poorly drawn outlines and holes', 'plays about 60 s';
	'script_demo_VSkel_walkway',         '5. Finding the walkway by pruning the skeleton: three cases', 'plays about 40 s';
	'script_demo_VSkel_weighted',        '6. The weighted skeleton: walls that move in at different speeds', 'plays about 95 s';
	'script_demo_VSkel_timing',          '7. Timing: a robot probing bushes; find the skeletons again, or reuse them?', 'plays about 60 s';
	'script_demo_VSkel_methods',         '8. Skeleton, polybuffer or an eroded image: same shape? faster? the split?', 'plays about 75 s';
	'script_demo_VSkel_labels',          '9. Labels: which corner is which, the cut and expansion line, growing outward', 'plays about 50 s';
	};

if flagShowDemoMenu
	% Under matlab -batch no one can type, so the menu is skipped, unless a
	% test has listed the answers in MATLABFLAG_VSKEL_MENU_RESPONSES
	if batchStartupOptionUsed && isempty(getenv('MATLABFLAG_VSKEL_MENU_RESPONSES'))
		fprintf(1,'The demo menu is skipped: MATLAB was started with -batch, so no one can answer it.\n');
	else
		fcn_INTERNAL_demoMenu(demoList, fullfile(pwd,'Data','answersSoFar_VSkel_demo.mat'));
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

%% fcn_INTERNAL_demoMenu
function fcn_INTERNAL_demoMenu(demoList, answersFile)
% The demo menu: lists the demos with a mark on those already shown, reads
% one choice (typed, or the next scripted answer), and runs it in the base
% workspace. Enter alone runs the next demo not yet shown, or quits when
% all have been shown.
Ndemos = size(demoList,1);

% The "shown" marks, kept between sessions
shownMarks = false(Ndemos,1);
if isfile(answersFile)
	saved = load(answersFile,'shownMarks');
	if isfield(saved,'shownMarks') && numel(saved.shownMarks)==Ndemos
		shownMarks = saved.shownMarks(:);
	end
end

% Scripted answers, for tests (MATLABFLAG_VSKEL_MENU_RESPONSES='1|q')
scriptedAnswers = {};
responsesText = getenv('MATLABFLAG_VSKEL_MENU_RESPONSES');
if ~isempty(responsesText)
	scriptedAnswers = strtrim(strsplit(responsesText,'|'));
end

flagQuit = false;
while ~flagQuit
	% The menu
	fprintf(1,'\nDemos (* = shown):\n');
	for ith_demo = 1:Ndemos
		if shownMarks(ith_demo)
			markText = '*';
		else
			markText = ' ';
		end
		fprintf(1,' %s %s (%s)\n', markText, demoList{ith_demo,2}, demoList{ith_demo,3});
	end
	fprintf(1,'   s. Start over: clear the "shown" marks\n');
	fprintf(1,'   q. Quit the menu\n');
	nextDemo = find(~shownMarks,1);
	if isempty(nextDemo)
		defaultAnswer = 'q';
	else
		defaultAnswer = sprintf('%d',nextDemo);
	end

	% One answer
	if ~isempty(scriptedAnswers)
		answerText = scriptedAnswers{1};
		scriptedAnswers(1) = [];
		fprintf(1,'Choose (Enter for %s): %s\n', defaultAnswer, answerText);
	elseif batchStartupOptionUsed
		answerText = 'q'; % no one to type, and no scripted answers left
	else
		answerText = strtrim(input(sprintf('Choose (Enter for %s): ', defaultAnswer),'s'));
	end
	if isempty(answerText)
		answerText = defaultAnswer;
	end

	% Act on it
	demoNumber = str2double(answerText);
	if strcmpi(answerText,'q')
		flagQuit = true;
	elseif strcmpi(answerText,'s')
		shownMarks(:) = false;
		save(answersFile,'shownMarks');
	elseif ~isnan(demoNumber) && demoNumber==round(demoNumber) && demoNumber>=1 && demoNumber<=Ndemos
		% Tell the demo its option number (for its figure's title), run it
		% in the base workspace, mark it shown, and print the line that
		% runs it outside the menu
		assignin('base','demoMenuChoice',sprintf('%d',demoNumber));
		evalin('base',demoList{demoNumber,1});
		shownMarks(demoNumber) = true;
		save(answersFile,'shownMarks');
		fprintf(1,'\nThe previous demonstration can be run outside the menu via the following command:\n    %s\n\n', demoList{demoNumber,1});
		if isempty(scriptedAnswers) && ~batchStartupOptionUsed
			fprintf(1,'Press any key to return to the menu.\n');
			pause;
		end
	else
		fprintf(1,'"%s" is not an option: type a number from 1 to %d, s or q.\n', answerText, Ndemos);
	end
end
end % Ends fcn_INTERNAL_demoMenu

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
