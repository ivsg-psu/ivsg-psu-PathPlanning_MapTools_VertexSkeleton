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
% IVSG template: main demo v1.6 (2026-12-14)
% IVSG template release: v1.5 (2026-12-14)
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
% - IVSG template release v1.5: this file is main demo v1.6 (its layout
%   % outside the bootstrap block was already that of v1.6); every
%   % function is function v1.1, its plot giving its axes handle to every
%   % plotting call (W030, Q090 A)
%
% 2026_12_15b by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Release in progress, VSkel_2026_12_16 (details in README.md, "Release
%   % notes"): the weighted skeleton's gating (parallel walls merged by
%   % ParallelWeightRule, a third output skeletonInfo with Zone, a warning
%   % for nearly parallel walls; W017); the max edge cut solved for all
%   % edges at once, without PathClass (W033); fcn_VSkel_storeSkeleton and
%   % fcn_VSkel_shapeAtCut (W032); menu demo 9, labels (W034); four small
%   % faults fixed (B028-B031); the positional figure-number input is
%   % called figNumPositional (W036, Q108)

% TO-DO:
%
% 2025_10_02 by Sean Brennan, sbrennan@psu.edu
% - (Done 2026-12-15, VertexSkeleton W033: fcn_VSkel_polytopeFindMaxEdgeCut
%   % now solves every edge at once, with the same results, and no
%   % longer calls the path library.) The slowest step is now
%   % fcn_VSkel_polytopeFindEnclosedSpheres (about 78% of the time on a
%   % 56-edge bush, profiled 2026-12-15), where MATLAB's rank is called
%   % tens of thousands of times (Q122)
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
% Everything a repo changes is in this section. The bootstrap block at the
% end of this file reads these settings; it must not be edited.

% Short name of this repo, as used in function names (fcn_VSkel_...)
% and in its environment flags (MATLABFLAG_VSKEL_...). The bootstrap
% sets the two flags every function reads,
% MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS and
% MATLABFLAG_VSKEL_FLAG_DO_DEBUG, from this name. (They are spelled
% out here because fcn_DebugTools_testRepoForRelease looks for them as
% text.)
repoSettings.RepoShortName = 'VSkel';

% The MATLAB release this code is tested on. Users on another release are
% warned at install.
repoSettings.ExpectedRelease = '2025b';

% Folders of this repo to add to the MATLAB path
repoSettings.ProjectFolders = {'Functions','Data','DemoScripts'};

% Class repos only: set to true to create the Submissions and StudentWork
% folders. Folders go on the path only if listed in ProjectFolders above
% (for example 'Assignments' or 'Submissions')
repoSettings.FlagClassRepo = false;

% Dependencies: the GitHub repos this repo needs are listed in the file
% dependencies.json at the repo root, not here (see README.md,
% "Dependencies", for its format).


%% Settings for installed libraries (EDIT HERE)
% Uncomment a line only to override. The values shown are examples; the
% live defaults are set by the library named on each line.

% PlotRoad: the "center" of the ENU coordinate system for all plotting
% functions (here, the Test Track base station)
% setenv('MATLABFLAG_PLOTROAD_REFERENCE_LATITUDE','40.86368573');
% setenv('MATLABFLAG_PLOTROAD_REFERENCE_LONGITUDE','-77.83592832');
% setenv('MATLABFLAG_PLOTROAD_REFERENCE_ALTITUDE','344.189');

% PlotRoad: shifts in latitude and longitude that align MATLAB's geoplot
% images with true positions (the images are very slightly off at the
% Test Track)
% setenv('MATLABFLAG_PLOTROAD_ALIGNMATLABLLAPLOTTINGIMAGES_LAT','-0.0000008');
% setenv('MATLABFLAG_PLOTROAD_ALIGNMATLABLLAPLOTTINGIMAGES_LON','0.0000054');


%% START OF STANDARD INSTALLER CODE %%%%%%%%%
% Only the two flag names below carry the repo's short name.

%%% Clear paths and folders, if needed
if 1==1
	clear flag_VSkel_Folders_Initialized
end

if 1==0
	fcn_INTERNAL_clearUtilitiesFromPathAndFolders;
end

if 1==0
	% Resets all paths to factory default
	restoredefaultpath;
end


% Do we need to set up the work space?
if ~exist('flag_VSkel_Folders_Initialized','var') || 0==flag_VSkel_Folders_Initialized
	fcn_INTERNAL_setupWorkspace(repoSettings);
	flag_VSkel_Folders_Initialized = 1;
else
	fprintf(1,'Skipping installs as it appears this was completed previously in this session.\n');
end

%%%% END OF STANDARD INSTALLER CODE %%%%%%%%%


%% Check if repo is ready for release
% Slow: runs every test script in the repo. Use before a release only.
if 1==0
	figNum = 999999;
	repoShortName = ['_' repoSettings.RepoShortName '_'];
	fcn_DebugTools_testRepoForRelease(repoShortName, (figNum));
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
% type an option's number and press Enter. Each option says about how long
% it takes. Each demo is one script that shows its work in one figure,
% titled with the option's number (rules: the Templates repo,
% Documents/Documentation_Templates_DemoScripts.md). The menu runs it in
% the base workspace, so its results are there afterward, then prints the
% one line that runs it outside the menu, so it can be copied. q leaves the
% menu; s clears the "shown" marks. The menu remembers which demos were
% shown in Data/answersSoFar_VSkel_demo.mat (git-ignored). It needs a
% person at the keyboard, so it is skipped when MATLAB was started with
% -batch, unless a test gives it scripted answers (see below).

% EDIT HERE: false skips the menu (for example, to only install)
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
	% One menu entry per demo, then "s" and "q"
	demoMenu = struct('MenuChar', cell(1,size(demoList,1)));
	for ith_demo = 1:size(demoList,1)
		demoMenu(ith_demo).MenuChar = sprintf('%.0f', ith_demo);
		demoMenu(ith_demo).Text = sprintf('%s (%s)', demoList{ith_demo,2}, demoList{ith_demo,3});
		% Tells the demo its option number (for its figure's title), runs
		% it in the base workspace, marks it shown, then prints the one
		% line that runs it outside the menu and keeps it on screen until a
		% key is pressed. The menu passes this text through sprintf, so it
		% holds no % or \
		demoMenu(ith_demo).FunctionSubmission = sprintf(['assignin(''base'',''demoMenuChoice'',''%s''); ' ...
			'evalin(''base'',''%s''); answers{%.0f} = ''shown''; ' ...
			'disp('' ''); disp(''The previous demonstration can be run outside the menu via the following command:''); ' ...
			'disp(''    %s''); disp('' ''); disp(''Press any key to return to the menu.''); pause;'], ...
			demoMenu(ith_demo).MenuChar, demoList{ith_demo,1}, ith_demo, demoList{ith_demo,1});
	end
	demoMenu(end+1).MenuChar = 's';
	demoMenu(end).Text = 'Start over: clear the "shown" marks';
	demoMenu(end).FunctionSubmission = 'answers = cell(size(answers));';
	demoMenu(end+1).MenuChar = 'q';
	demoMenu(end).Text = 'Quit the menu';
	demoMenu(end).FunctionSubmission = 'flag_exitMain = 1;';
	[demoMenu.AnswerDefault] = deal(' ');
	[demoMenu.FunctionMore] = deal('');
	[demoMenu.isAllowableMenuOption] = deal(true);
	[demoMenu.AssignmentString] = deal('VSkel_demo');
	% No line submits anything, so "s" (start over) never asks "Do you
	% really want to submit this?"; Enter, once every demo has been shown,
	% picks "q" (these two fields need DebugTools 2026_12_07b or later;
	% the bootstrap installs the newest release)
	[demoMenu.IsSubmit] = deal(false);
	[demoMenu.IsDefaultWhenDone] = deal(false);
	demoMenu(end).IsDefaultWhenDone = true;

	% Under matlab -batch no one can type, so the menu is skipped, unless a
	% test has listed the answers in MATLABFLAG_DEBUGTOOLS_MENU_RESPONSES
	% (for example '1|q': run demo 1, then quit)
	if batchStartupOptionUsed && isempty(getenv('MATLABFLAG_DEBUGTOOLS_MENU_RESPONSES'))
		fprintf(1,'The demo menu is skipped: MATLAB was started with -batch, so no one can answer it.\n');
	else
		fcn_DebugTools_menuManageSelections(demoMenu);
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
%% IVSG BOOTSTRAP v1.5 (2026-12-14) BEGIN %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Copy this block verbatim from Errata_MATLAB_Templates. Do not edit it:
% everything a repo changes is in "Settings for this repo (EDIT HERE)" at
% the top of this file. A newer version of this block is copied over the
% whole block, from BEGIN to END.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% function fcn_INTERNAL_clearUtilitiesFromPathAndFolders
function fcn_INTERNAL_clearUtilitiesFromPathAndFolders
% Clear out the variables
clear global flag* FLAG*
clear flag*
clear path

% Clear out any path directories under Utilities. pathsep is ';' on
% Windows and ':' on Mac and Linux
path_dirs = regexp(path,pathsep,'split');
utilities_dir = fullfile(pwd,filesep,'Utilities');
for ith_dir = 1:length(path_dirs)
    utility_flag = strfind(path_dirs{ith_dir},utilities_dir);
    if ~isempty(utility_flag)
        rmpath(path_dirs{ith_dir});
    end
end

% Delete the Utilities folder, to be extra clean!
if  exist(utilities_dir,'dir')
    [status,message,message_ID] = rmdir(utilities_dir,'s');
    if 0==status
        error('Unable remove directory: %s \nReason message: %s \nand message_ID: %s\n',utilities_dir, message,message_ID);
    end
end

end % Ends fcn_INTERNAL_clearUtilitiesFromPathAndFolders

%% function fcn_INTERNAL_checkForPriorDebugInstall
function [flag_previousInstallFound, func_handle_autoInstallRepos] = fcn_INTERNAL_checkForPriorDebugInstall

% Initialize default outputs
flag_previousInstallFound = false;
func_handle_autoInstallRepos  = [];

% Look in the Utilities folder for installed DebugTools releases: folders
% only, named DebugTools_<date>, such as DebugTools_2026_12_05
utilitiesFolderSearch = fullfile(pwd,'Utilities');
if exist(utilitiesFolderSearch,'dir')
	listing = dir(fullfile(utilitiesFolderSearch,'DebugTools_*'));
	listing = listing([listing.isdir]);

	% Were any DebugTools installs found?
	if ~isempty(listing)
		% Pick the newest by the date in the folder name, not by
		% alphabetical order: an old DebugTools_v2023_01_18 sorts after
		% DebugTools_2026_12_05. A letter after the date (2026_12_04b)
		% counts as newer than the date alone.
		folderNames = {listing.name};
		sortKeys = cell(size(folderNames));
		for ith_name = 1:length(folderNames)
			dateParts = regexp(folderNames{ith_name}, '(\d{4})[_.](\d{2})[_.](\d{2})([a-z]?)', 'tokens', 'once');
			if isempty(dateParts)
				sortKeys{ith_name} = '';
			else
				sortKeys{ith_name} = cat(2, dateParts{:});
			end
		end
		[~, sortOrder] = sort(sortKeys);

		% Use the newest release that holds the installer. An old one (such
		% as a DebugTools_v2023_... folder left by the 2023 zip installer)
		% may not have it; if none has it, Installer/ is used instead.
		for ith_folder = flip(sortOrder)
			mostRecentDebugInstall = fullfile(utilitiesFolderSearch, folderNames{ith_folder}, 'Functions');
			if exist(fullfile(mostRecentDebugInstall,'fcn_DebugTools_autoInstallRepos.m'),'file')
				flag_previousInstallFound = true; % Mark flag that it was found

				currentFolder = pwd; % Save the current folder

				cd(mostRecentDebugInstall); % Move into the utilities folder

				% Create the function handle
				func_handle_autoInstallRepos = @fcn_DebugTools_autoInstallRepos;

				% Return to the root directory
				cd(currentFolder);
				break;
			end
		end
	end
end
end % Ends fcn_INTERNAL_checkForPriorDebugInstall


%% function fcn_INTERNAL_checkForAutoinstall
function [flag_previousInstallFound, func_handle_autoInstallRepos] = fcn_INTERNAL_checkForAutoinstall

flag_previousInstallFound = false;

% Navigate to the Utilities directory
autoinstallFolderSearch = fullfile(pwd,'Installer');
if exist(autoinstallFolderSearch,'dir')
	flag_previousInstallFound = true;% Set flag to indicate it was found
	currentFolder = pwd; % Save the current folder
	cd(autoinstallFolderSearch); % Move into the Installer folder
	func_handle_autoInstallRepos = @fcn_DebugTools_autoInstallRepos; % Create function handle
	cd(currentFolder); % Return to the root directory
end
end % fcn_INTERNAL_checkForAutoinstall

%% fcn_INTERNAL_setupWorkspace
function fcn_INTERNAL_setupWorkspace(repoSettings)

%% Check the repo's folder first
% Before the install, so that a folder the installer cannot work in gets a
% clear message, not an error from inside the installer
fcn_INTERNAL_checkWorkingPath(pwd);

%% Install dependencies
% The repos this repo needs are listed in dependencies.json at its root.
% Only direct dependencies are listed there: each library lists its own,
% and the installer installs those too. DebugTools is always installed
% first and is never listed.
[dependencyURLs, dependencySubfolders, dependencyNames] = fcn_INTERNAL_readDependencyList(fullfile(pwd,'dependencies.json'));
fprintf(1,'This %s repo needs (dependencies.json): %s\n', repoSettings.RepoShortName, ...
	strjoin([{'DebugTools'}, dependencyNames], ', '));

% Check if prior installs exist
[flag_previousDebugFound, func_handle_autoInstallReposDebug] = fcn_INTERNAL_checkForPriorDebugInstall;
[flag_previousAutoinstallFound, func_handle_autoInstallReposAutoinstall] = fcn_INTERNAL_checkForAutoinstall;

if ~flag_previousDebugFound && ~flag_previousAutoinstallFound
	error('Installers are missing. Irrecoverable error!');
else
	% Decide which autoInstaller to use, defaulting to the most recent
	% one
	if flag_previousDebugFound
		func_handle_autoInstallRepos = func_handle_autoInstallReposDebug;
	else
		func_handle_autoInstallRepos = func_handle_autoInstallReposAutoinstall;
	end
end

% Clear prior global variable flags
clear global FLAG_*

% Call the function to do the install. Offline (or near GitHub's hourly
% limit), the installer itself uses the newest installed release of each
% library, and stops with one error listing any that are missing.
func_handle_autoInstallRepos(dependencyURLs, dependencySubfolders, (0), (-1));

%% Class repos only: create the Submissions and StudentWork folders
% Done before the path is set, so that Submissions exists when it is added
if repoSettings.FlagClassRepo
	if ~exist(fullfile(pwd,'Submissions'),'dir')
		mkdir('Submissions');
	end
	if ~exist(fullfile(pwd,'StudentWork'),'dir')
		mkdir('StudentWork');
	end
end

% Add this repo's folders to the path. ProjectFolders is the only list of
% folders put on the path, including class folders such as Assignments
this_project_folders = repoSettings.ProjectFolders;
fprintf(1,'\tAdding this project folders to the path: \n');
for ith_folder = 1:length(this_project_folders)
	thisFolder = this_project_folders{ith_folder};
	fprintf(1,'\t\tAdding subfolder: %s\n',thisFolder);
end
fcn_DebugTools_addSubdirectoriesToPath(pwd,this_project_folders)

% Take off the path any folders that could hide this repo's functions
% (other repos' library copies, older releases, same-named functions).
% This session only: restarting MATLAB gives back the usual path. The
% check keeps this working with a DebugTools older than the function.
% Report="oneLine" has DebugTools say in one line what it took off. An
% offline computer may still have a DebugTools older than 2026_12_12,
% which stops with an error on Report before doing anything: then the call
% is made without it. Any other error simply happens again in that call.
if exist('fcn_DebugTools_cleanPath','file')
	try
		fcn_DebugTools_cleanPath(RepoRoot=pwd, Report="oneLine");
	catch
		fcn_DebugTools_cleanPath(RepoRoot=pwd);
	end
end


%% Set environment flags for input checking in this library
% These are values to set if we want to check inputs or do debugging
upperName = upper(repoSettings.RepoShortName);
setenv(sprintf('MATLABFLAG_%s_FLAG_CHECK_INPUTS',upperName),'1');
setenv(sprintf('MATLABFLAG_%s_FLAG_DO_DEBUG',upperName),'0');


%% Set up warnings
thisVersion = version('-release');
thisVersionYear = str2double(thisVersion(1:4));
expectedRelease = repoSettings.ExpectedRelease;
expectedYear = str2double(expectedRelease(1:4));

% Confirm that this is the expected release
if ~strcmpi(thisVersion,expectedRelease)

	% Save current backtrace state, turn it off, issue the warning, then restore
	saved = warning("query","backtrace");
	warning("off","backtrace");
	if thisVersionYear<expectedYear
		warning('Expected MATLAB release %s, but found older release %s instead.',expectedRelease,thisVersion);
		fcn_DebugTools_cprintf('*red','Many errors may be introduced by using an older MATLAB version.\n Users of out-of-date versions are far more likely to face additional challenges in running this code.\n');
	else
		warning('Expected MATLAB release %s, but found release %s instead.',expectedRelease,thisVersion);
		fcn_DebugTools_cprintf('*red','Other versions have not been tested yet but should work.\nPlease report any code discrepancies so that the code can remain up-to-date!\n');
	end
	warning(saved);
	fcn_INTERNAL_waitForKey;
end

end % Ends fcn_INTERNAL_setupWorkspace

%% fcn_INTERNAL_checkWorkingPath
function fcn_INTERNAL_checkWorkingPath(thisPath)
% Checks the folder the repo is in, before anything is installed, so the
% warning comes first even if something later fails. Uses only MATLAB's
% own functions, because DebugTools may not be installed yet.
% - A minus sign in the path (a plain "git clone" of a repo named
%   ivsg-psu-... gives one in the repo's own folder name) or a space may
%   cause errors in some functions: a warning, then a wait for a key.
%   (Installers older than DebugTools_2026_12_14 stop with "Invalid use of
%   operator." in a folder whose name has a minus sign.)
saved = warning("query","backtrace");
warning("off","backtrace");
if contains(thisPath,'-')
	warning(['A minus sign was found in the path: %s\n' ...
		'Minus signs in folder names can cause errors in some functions, and ' ...
		'installers older than DebugTools_2026_12_14 stop on them. Please ' ...
		'consider renaming the folder (for example, replace each - with _).'], thisPath);
	fcn_INTERNAL_waitForKey;
end
if contains(thisPath,' ')
	warning(['A space was found in the path: %s\n' ...
		'Spaces in folder names can cause errors in some functions. Please ' ...
		'consider moving the repo into a folder that has no spaces in its path.'], thisPath);
	fcn_INTERNAL_waitForKey;
end
warning(saved);
end % Ends fcn_INTERNAL_checkWorkingPath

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

%% fcn_INTERNAL_readDependencyList
function [dependencyURLs, dependencySubfolders, dependencyNames] = fcn_INTERNAL_readDependencyList(listFile)
% Reads dependencies.json, the list of the repos this repo needs. Uses
% only MATLAB's own jsondecode, because DebugTools may not be installed
% yet. The file holds a list, [] when there are none, such as:
%   [ {"Name": "PathClass",
%      "URL": "https://github.com/ivsg-psu/PathPlanning_PathTools_PathClassLibrary",
%      "Subfolders": ["Functions", "Data"]} ]
% A missing file counts as an empty list.
dependencyURLs = {};
dependencySubfolders = {};
dependencyNames = {};
if ~exist(listFile,'file')
	return;
end

dependencyList = jsondecode(fileread(listFile));

% jsondecode gives a struct array when every entry has the same fields,
% and a cell array of structs when they differ: make both a cell array
if isstruct(dependencyList)
	dependencyList = num2cell(dependencyList);
elseif ~iscell(dependencyList) && ~isempty(dependencyList)
	error('%s must hold a list of entries, [] when there are none.', listFile);
end

for ith_repo = 1:length(dependencyList)
	thisEntry = dependencyList{ith_repo};
	if ~isstruct(thisEntry) || ~all(isfield(thisEntry,{'Name','URL','Subfolders'}))
		error('Entry %d of %s needs the fields Name, URL and Subfolders.', ith_repo, listFile);
	end
	dependencyNames{ith_repo} = thisEntry.Name; %#ok<AGROW>
	dependencyURLs{ith_repo} = thisEntry.URL; %#ok<AGROW>
	% One subfolder decodes as text, several as a cell array: make both a
	% row cell array
	dependencySubfolders{ith_repo} = reshape(cellstr(thisEntry.Subfolders),1,[]); %#ok<AGROW>
end
end % Ends fcn_INTERNAL_readDependencyList

%% IVSG BOOTSTRAP v1.5 (2026-12-14) END %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

