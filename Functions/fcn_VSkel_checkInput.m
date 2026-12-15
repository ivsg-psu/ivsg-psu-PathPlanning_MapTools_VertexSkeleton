function fcn_VSkel_checkInput(inputValue, inputType, rowRange)
% fcn_VSkel_checkInput
% checks that one input has the form its function needs, and stops with an
% error that says what is wrong if it does not. It is written to be used
% as a validator inside a function's arguments block, so the check costs
% almost nothing (about 1 microsecond) and needs no other library:
%
%    arguments
%        vertices {fcn_VSkel_checkInput(vertices,'2column_of_numbers')}
%    end
%
% It replaces fcn_DebugTools_checkInputsToFunctions in this library
% (VertexSkeleton W041, D053), with the same type names and the same
% rules, so that VertexSkeleton needs nothing but MATLAB.
%
% FORMAT:
%
%    fcn_VSkel_checkInput( ...
%    inputValue, ...
%    inputType, ...
%    (rowRange))
%
% INPUTS:
%
%     inputValue: the value to check.
%
%     inputType: the form it must have, one of (EDIT HERE in the code: the
%     one list of types):
%        '1column_of_numbers'           N x 1 real numbers, no NaN
%        '2column_of_numbers'           N x 2 real numbers, no NaN
%        '2or3column_of_numbers'        N x 2 or N x 3 real numbers, no NaN
%        'positive_1column_of_numbers'  N x 1 real numbers, none below 0, no NaN
%        'positive_1column_of_integers' N x 1 whole numbers, none below 0
%        'polytopes'                    a structure (or array of them) with
%                                       the fields vertices, xv, yv,
%                                       distances, mean, area, max_radius
%     Every type but 'polytopes' needs at least one row.
%
%     (OPTIONAL INPUTS)
%
%     rowRange: how many rows are allowed, as in DebugTools: one number N
%     for exactly N rows; [A B] with B > A for A rows or more; with B < A
%     for no more than A rows; with B = A for exactly A rows.
%
% OUTPUTS:
%
%     (none: the function returns quietly when the input is right, and
%     stops with an error with the identifier 'VSkel:badInput' when it is
%     not; an unknown type is the error 'VSkel:checkInput:unknownType')
%
% DEPENDENCIES:
%
%     (none)
%
% EXAMPLES:
%
% See the script: script_test_fcn_VSkel_checkInput
% for a full test suite.
%
% This function was written on 2026_12_15 by Sean Brennan (drafted with
% Claude)
% Questions or comments? contact sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14), with the exception recorded in
% Documents/Claude/style_exceptions.md: no FigNum, debug flags or plotting,
% since it runs inside every arguments block and must cost almost nothing

%
% REVISION HISTORY:
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write (VertexSkeleton W041, D053): the six DebugTools types this
%   % library uses, with DebugTools' rules: NaN refused, empty refused,
%   % 'positive' meaning 0 or more, row counts as DebugTools gives them.
%   % One deliberate difference: complex numbers are refused (DebugTools
%   % let them through)

% TO-DO:
%
% (none)

% No arguments block: this function is itself called from arguments
% blocks, and every microsecond counts. nargin stands in for the optional
% input.
if nargin < 3
    rowRange = [];
end

switch inputType
    % EDIT HERE: the one list of input types. Each sets the allowed numbers
    % of columns, and whether values must be 0 or more, or whole numbers.
    case '1column_of_numbers'
        allowedColumns = 1; flagPositive = false; flagInteger = false;
    case '2column_of_numbers'
        allowedColumns = 2; flagPositive = false; flagInteger = false;
    case '2or3column_of_numbers'
        allowedColumns = [2 3]; flagPositive = false; flagInteger = false;
    case 'positive_1column_of_numbers'
        allowedColumns = 1; flagPositive = true; flagInteger = false;
    case 'positive_1column_of_integers'
        allowedColumns = 1; flagPositive = true; flagInteger = true;
    case 'polytopes'
        fcn_INTERNAL_checkPolytopes(inputValue);
        return
    otherwise
        error('VSkel:checkInput:unknownType', ...
            'The input type ''%s'' is not one fcn_VSkel_checkInput knows. Its list is the EDIT HERE block in the function.', char(inputType));
end

% Numbers, and real ones (a complex number is refused)
if ~isnumeric(inputValue) || ~isreal(inputValue)
    error('VSkel:badInput', 'The input must be real numbers (%s), but it is of class %s%s.', ...
        inputType, class(inputValue), fcn_INTERNAL_complexNote(inputValue));
end

% A matrix with the right number of columns, and at least one row
if ~ismatrix(inputValue) || ~any(size(inputValue,2)==allowedColumns)
    error('VSkel:badInput', 'The input must have %s column(s) (%s), but it is %s.', ...
        strjoin(string(allowedColumns),' or '), inputType, fcn_INTERNAL_sizeText(inputValue));
end
if size(inputValue,1) < 1
    error('VSkel:badInput', 'The input must have at least one row (%s), but it is empty.', inputType);
end

% No NaN
if any(isnan(inputValue),'all')
    firstNaNRow = find(any(isnan(inputValue),2),1);
    error('VSkel:badInput', 'The input must have no NaN values (%s), but row %d holds one.', inputType, firstNaNRow);
end

% 0 or more
if flagPositive && any(inputValue < 0,'all')
    error('VSkel:badInput', 'The input must be 0 or more (%s), but it holds a negative value.', inputType);
end

% Whole numbers
if flagInteger && any(round(inputValue) ~= inputValue,'all')
    error('VSkel:badInput', 'The input must be whole numbers (%s), but it holds a fraction.', inputType);
end

% The number of rows, when one is asked for
if ~isempty(rowRange)
    fcn_INTERNAL_checkRows(size(inputValue,1), rowRange, inputType);
end

end % Ends fcn_VSkel_checkInput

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

%% fcn_INTERNAL_checkRows
function fcn_INTERNAL_checkRows(Nrows, rowRange, inputType)
% The row rule of DebugTools: N exactly; [A B] with B > A, A or more; with
% B < A, no more than A; with B = A, exactly A
if isscalar(rowRange)
    if Nrows ~= rowRange
        error('VSkel:badInput', 'The input must have exactly %d rows (%s), but it has %d.', rowRange, inputType, Nrows);
    end
elseif rowRange(2) > rowRange(1)
    if Nrows < rowRange(1)
        error('VSkel:badInput', 'The input must have %d rows or more (%s), but it has %d.', rowRange(1), inputType, Nrows);
    end
elseif rowRange(2) < rowRange(1)
    if Nrows > rowRange(1)
        error('VSkel:badInput', 'The input must have no more than %d rows (%s), but it has %d.', rowRange(1), inputType, Nrows);
    end
else
    if Nrows ~= rowRange(1)
        error('VSkel:badInput', 'The input must have exactly %d rows (%s), but it has %d.', rowRange(1), inputType, Nrows);
    end
end
end % Ends fcn_INTERNAL_checkRows

%% fcn_INTERNAL_checkPolytopes
function fcn_INTERNAL_checkPolytopes(inputValue)
% A structure (or array of them) holding at least the fields of a filled
% polytope, as DebugTools' 'polytopes' type asks
requiredFields = {'vertices','xv','yv','distances','mean','area','max_radius'};
if ~isstruct(inputValue)
    error('VSkel:badInput', 'The input must be a polytope structure (polytopes), but it is of class %s.', class(inputValue));
end
missingFields = requiredFields(~isfield(inputValue, requiredFields));
if ~isempty(missingFields)
    error('VSkel:badInput', 'The input must be a polytope structure (polytopes), but it has no field(s): %s.', strjoin(missingFields, ', '));
end
end % Ends fcn_INTERNAL_checkPolytopes

%% fcn_INTERNAL_sizeText
function sizeText = fcn_INTERNAL_sizeText(inputValue)
% The size of a value as text, for example "13 x 3"
sizeText = strjoin(string(size(inputValue)), ' x ');
end % Ends fcn_INTERNAL_sizeText

%% fcn_INTERNAL_complexNote
function noteText = fcn_INTERNAL_complexNote(inputValue)
% Says "with complex values" when that is what is wrong
noteText = '';
if isnumeric(inputValue) && ~isreal(inputValue)
    noteText = ' with complex values';
end
end % Ends fcn_INTERNAL_complexNote
