function [edge_permutations, edge_not_in_vertex] = ...
    fcn_VSkel_findEdgePermutations(cell_array_edges_in_vertices, NE, figNumPositional, options)
%% fcn_VSkel_findEdgePermutations
% Given the edges engaged by each vertex, and the total number of edges to
% consider, finds all the permutations of edge numbers that need to be
% checked. Any repeated permutations are removed.
%
% The maximum number of permutations (rows) will be V*(NE-2) where V is the
% number of vertices, and NE is the number of edges. 2D (N x 2) only.
% 3D code: set aside in Archive3D/ for a future 3D repo (VertexSkeleton W043, D060).
%
% For example, consider a polytope with 20 vertices and 20 edges. Then vertex 1 of 20
% will "use" 2 edges to make that vertex - typically, these are in sequence
% (e.g. the vertex is between, for example, edge 4 and 5). This means for
% vertex 1, that 18 edges need to be tested against the 2 forming the
% vertex.
%
% Thus, edges 4 and 5 have to be tested against 1, 2, 3, 6, 7, ..., 20
%
% In this example, for all 2-edge combintations, there are 20*18 = 360
% permutations to test. This code calculates all permutations
%
% FORMAT:
%
% [edge_permutations, edge_not_in_vertex] = ...
%     fcn_VSkel_findEdgePermutations(cell_array_edges_in_vertices, NE, (FigNum=figNum))
%
% The older positional form (cell_array_edges_in_vertices, NE, fig_num)
% still works, for existing callers; it will be removed once no caller
% uses it. Giving the figure number both ways at once is an error.
%
% Old name -> new name of the optional inputs:
%     fig_num (positional; figNumPositional inside the code) -> FigNum
%
% INPUTS:
%
%     cell_array_edges_in_vertices: a {V-by-1} cell array where each cell
%     contains a vector of the edge IDs that each vertex contains. Each
%     vector may be a row or a column (2 IDs per vertex; 3 or more, as
%     in 3D, is refused with VSkel:only2D).
%
%     NE: an integer representing the total number of edges.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     FigNum: if given (not empty), the results are printed to the
%     command window; nothing is plotted. If set to -1, skips debugging,
%     and sets up code to maximize speed. The check of NE, declared in the
%     arguments block, always runs (about a microsecond). Default is
%     [] (nothing printed). (Old positional name: fig_num.)
%
% OUTPUTS:
%
%     edge_permutations: a matrix of all permutations that need to be
%     tested, one in each row, containing no repeats and sorted,
%     column-wise, so that smalled edge IDs appear first.
%
%     edge_not_in_vertex: for each permutation row, which edge is the one
%     NOT produced from the vertex edges
%
% DEPENDENCIES:
%
%     fcn_VSkel_checkInput
%
% % EXAMPLES:
% For additional examples, see: script_test_fcn_VSkel_findEdgePermutations
%
% This function was written on 2025_05_02 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% REVISION HISTORY:
% 2025_05_18 by Sean Brennan
% -- first written by S. Brennan
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- B010: the edge IDs in each cell may now be a row or a column. The
%    header said column, but the code worked only with rows (the form
%    fcn_VSkel_polytopeFindEnclosedSpheres passes), so a column input
%    failed at the line "mapping_prime_to_normal_matrix(:,1:2) = ...".
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - takes Name=Value options (FigNum last), as in the IVSG template; the
%   % older positional form still works (VertexSkeleton W006, D020)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - IVSG function template v1.1 line; this function has no plotting code,
%   % so nothing else changed (VertexSkeleton W030, Q090 A)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TO-DO lists the lines no test runs (coverage, VertexSkeleton W014); no code changed
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the old positional figure-number input is now called figNumPositional
%   % (it was fig_num), without the underscore the template asks to avoid;
%   % callers are unchanged (VertexSkeleton W036, Q108)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - inputs checked by fcn_VSkel_checkInput (in the arguments block where the
%   % input is required), not DebugTools; the library needs no other repo
%   % (VertexSkeleton W041, D053)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - 2D only: the 3D code is cut out (whole copies of the file as it was are
%   % in Archive3D/Functions/); 3-column input is refused (VertexSkeleton
%   % W043, D060)
% 2026_12_16 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - B033: one edge ID per vertex now gives only the error, with identifier
%   % VSkel:badInput; it used to print a warning first and switch the
%   % caller's warning backtrace on for the rest of the MATLAB session
%   % (VertexSkeleton W044)



% TO DO
% - Not run by any test (coverage 2026-12-15, W014): lines 158-160, 196-198, 423 (debug printing and debug figure); left as they are
% -- speed up by checking off which edges were checked previously, and not
% repeating the calculations again for these. For example, in a 4-sided 2D
% polytope, vertex 1 contains edges 41. If this hits edge 3, the result
% will be the same as vertex 4 which is edges 34 hitting edge 1. They all
% contain edges 134.

% Declare the inputs. NE is checked here, every call (about a
% microsecond): a positive whole number. The other input checks are in the
% gated section below, which can be skipped with FigNum=-1 or with the
% MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS environment variable.
arguments
    cell_array_edges_in_vertices
    NE {fcn_VSkel_checkInput(NE,'positive_1column_of_integers',1)}
    figNumPositional = []  % old positional form, kept for existing callers
    options.FigNum = []    % new Name=Value form: [] prints nothing, a number prints the results, -1 for fast mode
end

% Merge the two forms of the figure number: giving it both ways is an
% error; otherwise use the one that was given ([] if neither)
if ~isempty(figNumPositional) &&~isempty(options.FigNum)
    error('The figure number was given both as a positional input (fig_num) and as FigNum=...; give it only one way.');
end
if isempty(options.FigNum)
    figNum = figNumPositional;
else
    figNum = options.FigNum;
end

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figure number is given
% a value of -1, which is not a valid figure number.
flag_max_speed = 0;
if isequal(figNum,-1)
    flag_do_debug = 0; %     % Flag to plot the results for debugging
    flag_check_inputs = 0; % Flag to perform input checking
    flag_max_speed = 1;
else
    % Check to see if we are externally setting debug mode to be "on"
    flag_do_debug = 0; %     % Flag to plot the results for debugging
    flag_check_inputs = 1; % Flag to perform input checking
    MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS");
    MATLABFLAG_VSKEL_FLAG_DO_DEBUG = getenv("MATLABFLAG_VSKEL_FLAG_DO_DEBUG");
    if ~isempty(MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VSKEL_FLAG_DO_DEBUG)
        flag_do_debug = str2double(MATLABFLAG_VSKEL_FLAG_DO_DEBUG);
        flag_check_inputs  = str2double(MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS);
    end
end

% flag_do_debug = 1;

if flag_do_debug
    st = dbstack; %#ok<*UNRCH>
    fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
    debug_fig_num = 999978; %#ok<NASGU>
else
    debug_fig_num = []; %#ok<NASGU>
end

%% check input arguments?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                   _
%  |_   _|                 | |
%    | |  _ __  _ __  _   _| |_ ___
%    | | | '_ \| '_ \| | | | __/ __|
%   _| |_| | | | |_) | |_| | |_\__ \
%  |_____|_| |_| .__/ \__,_|\__|___/
%              | |
%              |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if 0==flag_max_speed
    if flag_check_inputs
        % The number of inputs and the option names are checked by the
        % arguments block above

        % Check the cell_array_edges_in_vertices input
        assert(iscell(cell_array_edges_in_vertices))

        % The NE input is checked by the arguments block above

    end
end

% Does user want to show the plots?
flag_do_plot = 0; % Default is no plotting
if ~isempty(figNum) && (0==flag_max_speed) % Only print results if NOT maximizing speed
    flag_do_plot = 1; % Set flag to do plotting (here: printing)
else
    if flag_do_debug % If in debug mode, do plotting but to an arbitrary figure number
        fig = figure;
        fig_for_debug = fig.Number; %#ok<NASGU>
        flag_do_plot = 1;
    end
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Given the edges engaged by each vertex, and the total number of edges to
% consider, finds all the permutations of edge numbers that need to be
% checked. Any repeated permutations are removed.
%
% The maximum number of permutations (rows) will be V*(NE-2) where V is the
% number of vertices, and NE is the number of edges
%
% For example, consider a polytope with 20 vertices and 20 edges. Then vertex 1 of 20
% will "use" 2 edges to make that vertex - typically, these are in sequence
% (e.g. the vertex is between, for example, edge 4 and 5). This means for
% vertex 1, that 18 edges need to be tested against the 2 forming the
% vertex.
%
% Thus, edges 4 and 5 have to be tested against 1, 2, 3, 6, 7, ..., 20
%
% In this example, for all 2-edge combintations, there are 20*18 = 360
% permutations to test. This code calculates all permutations.
% NOTE: In 2D, this is MUCH smaller than N choose (D+1), e.g. N
% edges with 3 constraining edges. For example 20-choose-3 = 1140.
% (20*19*18)/(2*3)
% In the case of large vertex polytopes, say 400 vertices, this difference
% is substantial. For 400 vertices, the permutations to test is 159,200
% permutations to test. 400 choose 3 is 10,586,800, which is roughly 100
% times larger. The reason that the vertex count is so much smaller than
% the N-choose-M solution is that each vertex only allows certain other
% edges to be included, not just any combinations. 
%
% To solve, we permute along edges in vertices, which are numbered by
% vertex. 
% In 2d:
%      vertex 1 may contain edges 1 and 2, vertex 2 may contain 2 and 3,
%      vetext 3 may contain 7 and 8, etc. So the vertex listings would be:
%      [1 2; 2 3; 7 8; etc.]
%      so the allowable vertices would be:
%      [1 2 (3 to E); (1) 2 3; 2 3 (4 to E); (1 to 6) 7 8; 7 8 (9 to E);
%      etc.
%      Many of the above contain repeats, so these should be removed.
%      Observe that for vertices that have 2 edges, the number of
%      permutations per vertex is simply (E-2). These allowable
%      permutations can be generated by mapping the edge numbers (say, 7
%      and 8) to 1' and 2'. Thus, permuting through:
%      [1' 2' (3' to E')] generates all possible combinations in
%      prime-space. A substitution can then be used to find the original
%      valued permutations. For example, consider a polytope with 6 edges.
%      Then, if:
%
%      prime_permutations = [1 2 3; 1 2 4; 1 2 5; 1 2 6];
%
%      And the mapping from primes to normal edges is given by the
%      following, which is examining permutations engaging edges 2 and 3:
%
%      mapping_prime_to_normal = [2 3 1 4 5 6];
%
%      Then the "normal" permutations would be given by:
%
%      mapping_prime_to_normal(prime_permutations);
%
%     The above command says, basically, every place where there is a 1 in
%     prime_permutations, substitute the mapping number.
%      
%      This results in:
%         2     3     1
%         2     3     4
%         2     3     5
%         2     3     6
%
%     Note that the permutation template and mapping numbers can be
%     repeated to allow all permutations to be done at once. To do this,
%     the permutation_template needs to be offset by the number of
%     verticies:
%
%     prime_permutations_with_offsets = ...
%         [...
%         [1 2 3; 1 2 4; 1 2 5; 1 2 6];  % <--FIrst 2 permuted with 3:N
%         [1 2 3; 1 2 4; 1 2 5; 1 2 6] + 6;   % Offset by N
%         [1 2 3; 1 2 4; 1 2 5; 1 2 6] + 12]; % Offset by 2N        
%
%      mapping_prime_to_normal = [2 3 1 4 5 6, 4 5 1 2 3 6, 5 6 1 2 3 4];
%
%      mapping_prime_to_normal(prime_permutations_with_offsets)
%
%      Gives:
%
%         2     3     1
%         2     3     4
%         2     3     5
%         2     3     6
%         4     5     1
%         4     5     2
%         4     5     3
%         4     5     6
%         5     6     1
%         5     6     2
%         5     6     3
%         5     6     4


% The edge IDs in each cell may be a row or a column. The code below needs
% rows (it stacks them into a V-by-2 matrix in 2D, and joins them side by
% side in 3D), so make every one a row (B010).
cell_array_edges_in_vertices = cellfun(@(edgeIDs) reshape(edgeIDs,1,[]), ...
    cell_array_edges_in_vertices, 'UniformOutput', false);

% Is this a 2D polytope? (2 edge IDs at each vertex.) Only 2D is coded.
dimension_of_points = length(cell_array_edges_in_vertices{1});
if dimension_of_points<=1
    % An error alone: no warning first, and the caller's warning settings
    % are left as they were (B033)
    error('VSkel:badInput', 'Expecting 2 edge IDs at each vertex (a 2D shape); found %.0f. Dimension 0 or 1 not coded yet.', dimension_of_points);
elseif dimension_of_points>=3
    error('VSkel:only2D', '%s works on 2D shapes only (N x 2 vertices). The 3D code is set aside in Archive3D/ for a future 3D repo.', mfilename);
end

Nvertices = length(cell_array_edges_in_vertices);

%%%%
% CREATE prime_permutations_with_offsets matrix:
% Initialize prime_permutations array. Note that this is simply the
% first array, shifted over/over/over
prime_permutations_template = [1*ones(Nvertices-2,1) 2*ones(Nvertices-2,1) (3:Nvertices)'];
prime_permutations_template_repeated = repmat(prime_permutations_template,Nvertices,1);

% This next part is tricky. The goal is to create a matrix of offsets,
% e.g. 0's for the first matrix, V's for the next matrix, 2V's for the
% next matrix. To do this, we create an offset sequence that is the
% same number of vertices.
offset_sequence = (0:Nvertices-1)';

% Now, we need this to have the same number of columns and rows as the
% prime_permutations_template_repeated. This means the offset sequence
% needs to be repeated (Nvertices - 2) times (e.g., the size of the
% prime_permutations_template);
Nrepeats = numel(prime_permutations_template);

% Now make the offsets into columns where every row is 0, 1, 2, etc.
% This requires a few transpose operations to work correctly
offsets_repeated = repmat(offset_sequence,1,Nrepeats);
offsets_shape_of_permulations = reshape(offsets_repeated',3,Nvertices*length(prime_permutations_template(:,1)))';
prime_permutations_with_offsets = offsets_shape_of_permulations*Nvertices + prime_permutations_template_repeated;

%%%%
% CREATE mapping_prime_to_normal matrix:
mapping_prime_to_normal_matrix = nan(Nvertices,NE);
edges_for_each_vertex = cell2mat(cell_array_edges_in_vertices);

% Fill in edges
mapping_prime_to_normal_matrix(:,1:2) = edges_for_each_vertex;

% Fill in remainders
all_edges = (1:NE);
for ith_vertex = 1:Nvertices
    mapping_prime_to_normal_matrix(ith_vertex,3:Nvertices) = setdiff(all_edges,edges_for_each_vertex(ith_vertex,:));
end
mapping_prime_to_normal = reshape(mapping_prime_to_normal_matrix',1,Nvertices*NE);

%%%%
% SOLVE the edge_permutations_unsorted
% This is done by taking the
% prime_permutations_with_offsets matrix, and substituting the
% mapping_prime_to_normal numbering
edge_permutations_unsorted = mapping_prime_to_normal(prime_permutations_with_offsets);

unsorted_edge_not_in_vertex = edge_permutations_unsorted(:,end);

% Sort by columns to make lowest indices first, then sort by entire rows
edge_permutations_sorted_columns = sort(edge_permutations_unsorted,2,"ascend");
[edge_permutations_sorted, index_rowSortOrdering] = sortrows(edge_permutations_sorted_columns,"ascend");

rowSorted_edge_not_in_vertex = unsorted_edge_not_in_vertex(index_rowSortOrdering,:);

[edge_permutations, IA] = unique(edge_permutations_sorted,'rows','legacy');
edge_not_in_vertex = rowSorted_edge_not_in_vertex(IA,:);

%% Plot results?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____       _
%  |  __ \     | |
%  | |  | | ___| |__  _   _  __ _
%  | |  | |/ _ \ '_ \| | | |/ _` |
%  | |__| |  __/ |_) | |_| | (_| |
%  |_____/ \___|_.__/ \__,_|\__, |
%                            __/ |
%                           |___/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if flag_do_plot
    
    fprintf(1,'\nRESULTS of findEdgePermutations:\n');
    fprintf(1,'Dimension of search: %.0d\n',dimension_of_points);
    fprintf(1,'Number of edges (input NE): %.0d\n',NE);
    fprintf(1,'Unsorted permutations:\n')
    disp(edge_permutations_unsorted);
    fprintf(1,'Sorted permutations:\n')
    disp(edge_permutations_sorted);
    fprintf(1,'Tagged as unique:\n');
    for ith_permutation = 1:length(edge_permutations_sorted(:,1))
        for jth_permutation = 1:length(edge_permutations_sorted(1,:))
            fprintf('%.0f\t', edge_permutations_sorted(ith_permutation,jth_permutation))
        end
        if any(ith_permutation==IA)
            fprintf(1,' <--- \n');
        else
            fprintf(1,'\n');
        end
    end
    fprintf(1,'Final permutations (%.0d of them, from %.0d before removing repeats):\n', length(edge_permutations(:,1)), length(edge_permutations_sorted(:,1)));
    disp(edge_permutations);

end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends INTERNAL_fcn_findUnitDirectionVectors
