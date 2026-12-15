% script_test_fcn_VSkel_checkInput.m
% tests fcn_VSkel_checkInput.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write (VertexSkeleton W041, D053)

% TO-DO:
%
% (none)


%% Set up the workspace
close all

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___/|___/  \____/|_|    \_____\___/ \__,_|\___|
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Demos%20Of%20Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1
%
% Each DEMO case is written to be copied: the call is on its own line,
% exactly as a person would type it, with a comment explaining each input.
% Anything only the test needs is marked "For automatic testing only".
% Checks that need captured output (evalc) or hidden setup go in the TEST
% cases below, never here.

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: Checking the corners of a shape
figNum = 10001;
titleString = sprintf('DEMO case: Checking the corners of a shape');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The corners of a square, one row per corner, columns x and y
vertices = [0 0; 2 0; 2 2; 0 2; 0 0];

% The call, exactly as you would type it (inside a function it goes in the
% arguments block, as: vertices {fcn_VSkel_checkInput(vertices,'2column_of_numbers')}):
%   vertices             - the value to check
%   '2column_of_numbers' - the form it must have: N x 2 real numbers, no NaN
fcn_VSkel_checkInput(vertices, '2column_of_numbers');

% For automatic testing only: a good input returns quietly, and a figure
% never opens (this function draws nothing)
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Check assertions for basic path operations and function testing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                              _   _
%      /\                     | | (_)
%     /  \   ___ ___  ___ _ __| |_ _  ___  _ __  ___
%    / /\ \ / __/ __|/ _ \ '__| __| |/ _ \| '_ \/ __|
%   / ____ \\__ \__ \  __/ |  | |_| | (_) | | | \__ \
%  /_/    \_\___/___/\___|_|   \__|_|\___/|_| |_|___/
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Assertions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST cases\n');

%% TEST case: Good inputs of every type return quietly
figNum = 20001;
titleString = sprintf('TEST case: Good inputs of every type return quietly');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

fcn_VSkel_checkInput([0; 0.5; 2], '1column_of_numbers');
fcn_VSkel_checkInput(3, '1column_of_numbers');                 % a single number is a 1 x 1 column
fcn_VSkel_checkInput([0 0; 1 0; 1 1], '2column_of_numbers');
fcn_VSkel_checkInput([0 0; 1 0], '2or3column_of_numbers');
fcn_VSkel_checkInput([0 0 0; 1 0 0], '2or3column_of_numbers');
fcn_VSkel_checkInput([0; 2.5], 'positive_1column_of_numbers'); % 0 counts as positive, as in DebugTools
fcn_VSkel_checkInput([0; 3], 'positive_1column_of_integers');
fcn_VSkel_checkInput(single([0 0; 1 1]), '2column_of_numbers'); % any numeric class
fcn_VSkel_checkInput(int32([0 0; 1 1]), '2column_of_numbers');
fcn_VSkel_checkInput([0 0; Inf 1], '2column_of_numbers');      % Inf is a number, as in DebugTools
onePolytope = struct('vertices',[0 0; 1 0; 0 1; 0 0],'xv',[],'yv',[],'distances',[],'mean',[],'area',[],'max_radius',[],'extra',1);
fcn_VSkel_checkInput(onePolytope, 'polytopes');               % extra fields are allowed
fcn_VSkel_checkInput([onePolytope onePolytope], 'polytopes'); % an array of them too

figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Each kind of bad input is refused with VSkel:badInput
figNum = 20002;
titleString = sprintf('TEST case: Each kind of bad input is refused with VSkel:badInput');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Each row: the value, its type, and words the message must hold
badCases = { ...
    [0 0 0; 1 1 1],          '2column_of_numbers',           'column'; ...
    [0; 1],                  '2column_of_numbers',           'column'; ...
    [0 1 2],                 '1column_of_numbers',           'column'; ...
    zeros(0,2),              '2column_of_numbers',           'at least one row'; ...
    [],                      '2column_of_numbers',           'column'; ...
    ['ab';'cd'],             '2column_of_numbers',           'real numbers'; ...
    true(2,2),               '2column_of_numbers',           'real numbers'; ...
    {[0 0]},                 '2column_of_numbers',           'real numbers'; ...
    "ab",                    '2column_of_numbers',           'real numbers'; ...
    [0 0; 1 1] + 1i,         '2column_of_numbers',           'complex'; ...
    [0 0; NaN NaN; 1 1],     '2column_of_numbers',           'row 2'; ...
    [0 0 0 0; 1 1 1 1],      '2or3column_of_numbers',        '2 or 3'; ...
    [1; -1],                 'positive_1column_of_numbers',  'negative'; ...
    [1; 2.5],                'positive_1column_of_integers', 'whole'; ...
    [1; -2],                 'positive_1column_of_integers', 'negative'; ...
    ones(2,2,2),             '2column_of_numbers',           'column'; ...
    [0 0; 1 1],              'polytopes',                    'structure'; ...
    struct('vertices',[]),   'polytopes',                    'xv'};
for ith_case = 1:size(badCases,1)
    flag_refused = false;
    try
        fcn_VSkel_checkInput(badCases{ith_case,1}, badCases{ith_case,2});
    catch ME
        flag_refused = strcmp(ME.identifier,'VSkel:badInput') && contains(ME.message, badCases{ith_case,3});
    end
    assert(flag_refused, 'Bad case %d was not refused with its message', ith_case);
end

figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The number of rows, by DebugTools' rule
figNum = 20003;
titleString = sprintf('TEST case: The number of rows, by DebugTools'' rule');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

fourRows = zeros(4,2);
fcn_VSkel_checkInput(fourRows, '2column_of_numbers', 4);       % exactly 4
fcn_VSkel_checkInput(fourRows, '2column_of_numbers', [3 4]);   % 3 or more
fcn_VSkel_checkInput(fourRows, '2column_of_numbers', [4 4]);   % exactly 4
fcn_VSkel_checkInput(fourRows, '2column_of_numbers', [5 4]);   % no more than 5
refusedRanges = {3, [5 6], [3 2], [3 3]};
for ith_range = 1:numel(refusedRanges)
    flag_refused = false;
    try
        fcn_VSkel_checkInput(fourRows, '2column_of_numbers', refusedRanges{ith_range});
    catch ME
        flag_refused = strcmp(ME.identifier,'VSkel:badInput') && contains(ME.message,'rows');
    end
    assert(flag_refused, 'Row range %d was not refused', ith_range);
end

figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: As a validator in an arguments block
figNum = 20004;
titleString = sprintf('TEST case: As a validator in an arguments block');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The same refusal, through a function that declares the check; MATLAB
% adds which argument it was
assert(fcn_INTERNAL_validatedCall([0 0; 1 1]) == 2);
flag_refused = false;
try
    fcn_INTERNAL_validatedCall([0 0 0; 1 1 1]);
catch ME
    flag_refused = strcmp(ME.identifier,'VSkel:badInput') && contains(ME.message,'column');
end
assert(flag_refused);

figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: An unknown type is its own error
figNum = 20005;
titleString = sprintf('TEST case: An unknown type is its own error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

flag_refused = false;
try
    fcn_VSkel_checkInput([0 0], '2column_of_strings');
catch ME
    flag_refused = strcmp(ME.identifier,'VSkel:checkInput:unknownType');
end
assert(flag_refused);

figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty figNum\n',figNum);
figure(figNum); close(figNum);

% This function has no FigNum: it never plots
fcn_VSkel_checkInput([0 0; 1 1], '2column_of_numbers');

figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% No fast mode either: the check always runs (D053), so its cost is
% measured below instead
fcn_VSkel_checkInput([0 0; 1 1], '2column_of_numbers', [1 2]);

figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of a declared check and no check
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 10000;
vertices = [0 0; 4 0; 4 1.5; 8 1.5; 8 0; 12 0; 12 4; 8 4; 8 2.5; 4 2.5; 4 4; 0 4; 0 0];

% A function whose arguments block checks the input
tic;
for ith_test = 1:Niterations
    fcn_INTERNAL_validatedCall(vertices);
end
checked_method = toc;

% The same function with no check
tic;
for ith_test = 1:Niterations
    fcn_INTERNAL_uncheckedCall(vertices);
end
unchecked_method = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

fprintf(1,'Average time per call (microseconds): with the check %.2f, without %.2f\n', ...
    checked_method*1E6/Niterations, unchecked_method*1E6/Niterations);


%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
% See: http://patorjk.com/software/taag/#p=display&v=0&f=Big&t=BUG%20cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

% close all;

%% BUG
% (none yet)

%% Fail conditions
if 1==0

    %% Fails because the corners have three columns
    fcn_VSkel_checkInput([0 0 0; 1 1 1], '2column_of_numbers');

    %% Fails because a cut is negative
    fcn_VSkel_checkInput([1; -1], 'positive_1column_of_numbers');

    %% Fails because the type is not in the list
    fcn_VSkel_checkInput([0 0], '2column_of_strings');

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

%% fcn_INTERNAL_validatedCall
function Nrows = fcn_INTERNAL_validatedCall(vertices)
% A stand-in for a library function that declares its check
arguments
    vertices {fcn_VSkel_checkInput(vertices,'2column_of_numbers')}
end
Nrows = size(vertices,1);
end % Ends fcn_INTERNAL_validatedCall

%% fcn_INTERNAL_uncheckedCall
function Nrows = fcn_INTERNAL_uncheckedCall(vertices)
% The same, with no check
arguments
    vertices
end
Nrows = size(vertices,1);
end % Ends fcn_INTERNAL_uncheckedCall
