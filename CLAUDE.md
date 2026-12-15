# VertexSkeleton   (project code VSKEL)
<!-- Kit v0.9 (DRAFT), roles per KIT-D029. Made from Claude_BrennanStarterKit profiles: core, matlab on 2026-12-11. Fill in every <...>; delete sections that don't apply. Keep under ~100 lines: this file loads in every session in this repo. -->

**Owner: Sean Brennan (sbrennan@psu.edu)**   <!-- The repo owner (KIT-D029): reviews and merges into main (in branch mode Claude makes its own claude/ branches, KIT-D053; in owner-commits mode the owner makes them), approves exceptions, deletions and copies between repos. Skills say "the repo owner" and mean this person. -->

**Session marker: 🩻 VertexSkeleton**   <!-- One icon per project, from the list in the kit README; no two projects share one (KIT-D022). Every message starts with it, then the time. A second session on this project at the same time adds its role: 🩻 VertexSkeleton·UI. -->

**This file and `Documents/Claude/` are this project's rules and record.** Nothing else holds project rules (no copies in a Claude app project, no stray how-we-work files). If another document disagrees with this one, say so to the user.

## Never open   <!-- KIT-D042. Files and folders Claude must never read, search, copy or check, even when asked indirectly. Each line here ALSO gets deny rules in .claude/settings.json, so Claude Code enforces it: "Read(/<path>)", "Edit(/<path>)" and "Bash(*<distinctive part of the name>*)" (a single leading / means "from the repo root"; use /<folder>/** for a whole folder). Never "//C:/...": with the colon it matches nothing (sandbox test 2026-12-07). The Read rule stops Claude's file tools and cat; only the Bash rule stops Windows type and Get-Content; the rule in the global CLAUDE.md covers everything else (scripts, MATLAB, wildcard names). Delete this section only if the repo has no such files. -->
- None in this repo (Sean, 2026-12-11, D004).

## Git
- **Git mode: branch mode**   <!-- "branch mode" (default: Claude commits and pushes only claude/… branches; the repo owner merges into main) or "owner commits" (opt-out: Claude never commits). The two modes differ in .claude/settings.json. To switch modes, the repo owner runs the kit's update_repo_kit.ps1 -GitMode branch (or owner): it changes this line and the settings together, keeping the repo's own rules. Details: skill git-workflow. -->
- File sizes: under 20 MB may be committed; over 20 MB goes to `LargeData/` (never committed) unless the repo owner approves an exception, recorded in `Documents/Claude/style_exceptions.md` (KIT-D030). (GitHub warns at 50 MB and refuses 100 MB.) `LargeData/` is backed up by the repo owner, by hand: <where>; Claude reminds them after major data changes and weekly.

## Purpose
A MATLAB library (`fcn_VSkel_*`) that finds the paths the vertices of a polytope follow as its edges are shrunk inward: the polytope's vertex skeleton. It is used by IVSG path-planning and map tools; the shrinking code came from the MapGen library in 2025. Readers: IVSG students and researchers. GitHub: `ivsg-psu/ivsg-psu-PathPlanning_MapTools_VertexSkeleton`.
Goal, in order (Sean, 2026-12-11): first show and complete vertex skeleton operations in 2D; only once 2D is very well done, extend to 3D and perhaps higher dimensions. The 3D work may move to a new repository.

## Start here
- State: `Documents/Claude/handoff.md`, `work_queue.md`, `decisions.md` (handoff and queue are printed at session start by the hook in `.claude/settings.json`).
- Paths on this computer (where this repo is, Claude's work folder `Project_VertexSkeleton`, GitHub Desktop's git, MATLAB version): `CLAUDE.local.md`, one per computer, not committed. If it is missing, ask the user and create it from the kit's template.
- Design and reference docs: `Documents/Documentation_VertexSkeleton_<topic>.md`.
- Using the Claude app instead of Claude Code: paste `Documents/Claude/claude_app_project_instructions.md` into the app project's instructions.

## Commands
- Demo: run `script_demo_VSkel.m` from the repo root. It follows the IVSG template (release v1.4, bootstrap v1.3; guide: `script_demo_Templates.m` in the Templates repo). The IVSG BOOTSTRAP block installs DebugTools and the libraries in `dependencies.json` into `Utilities/` (latest releases; needs internet), puts `Functions/`, `Data/`, `DemoScripts/` on the path, and sets the `MATLABFLAG_VSKEL_*` flags. It ends with a menu of the demos in `DemoScripts/` (skipped under `matlab -batch` unless `MATLABFLAG_DEBUGTOOLS_MENU_RESPONSES` scripts the answers, e.g. `'1|q'`).
- Full test suite: after the demo has set the path, run `Functions/script_test_all_functions.m` from the repo root. It runs every `Functions/script_test_fcn_VSkel_*.m` as a test suite and writes its log to `script_test_fcn_VSkel_all_stdout.txt` in the current folder.
- One test script: `runtests('script_test_fcn_VSkel_<name>')`, after the demo.
- Claude runs all of these only as described in skill `matlab-from-claude` (a `claudeRun_` script in `Project_VertexSkeleton\scratch`), never in Sean's own MATLAB.

## Layout (only what differs from the profile's standard)
- `Utilities/`: dependency libraries downloaded by the demo; git-ignored, never edited.
- `Documents/*.pptx`: slide decks describing the library.
- Root folder: the main demo and repo files only (the older `*_OLD.m` files and `vGraphAnimation.gif` were removed for release VSkel_2026_12_14, Sean, D031).
- `DemoScripts/`: demo scripts run from the main demo's menu. `Installer/`: the installer the bootstrap uses; it updates itself from DebugTools on each run (a changed copy is expected and committed). `LargeData/` (git-ignored) is created when the first large file needs it.

## Single sources ("one list in one place")
- Dependency libraries: `dependencies.json` at the repo root (direct dependencies only, never DebugTools).
- Demos: the `demoList` EDIT HERE block in `script_demo_VSkel.m`.
- Coding conventions (layout, calling convention, test-script layout): the Templates repo (`ivsg-psu/Errata_MATLAB_Templates`) and skill `matlab-ivsg-style`; this file does not repeat them.
- Known open problems in the code (TO-DO list): the `% TO-DO:` block in the header of `script_demo_VSkel.m`.

## Conventions for this repo
- Units: meters, kilograms, seconds by default (Sean, 2026-12-11, D004).
- A polytope is a structure (or structure array) whose `vertices` field is filled first; `fcn_VSkel_fillPolytopeFieldsFromVertices` computes the other fields. 2D vertices are N×2 and counter-clockwise (the fill function checks and fixes the order); the demo repeats the first vertex at the end (E: whether that is required is not yet checked).
- Calling convention: follow the template, not the current code. Required inputs in order, then optional inputs as Name=Value pairs, `FigNum` always last; `FigNum=-1` is fast mode (no input checks, debugging or plots). The functions here still use the older positional `fig_num` and are to be moved to the template's form (Sean, 2026-12-11, D004).
- Input checks and debug printing are switched by the environment flags `MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS` and `MATLABFLAG_VSKEL_FLAG_DO_DEBUG` ('1' or '0', set in the demo).

## Related repos
- Change requests to any repo go to the shared folder `%USERPROFILE%\Desktop\Claude\Requests\<that repo>\`, never into that repo (skill `change-requests`, KIT-D052).   <!-- kit line: update_repo_kit.ps1 keeps it current -->
- DebugTools: downloaded into `Utilities/` by the demo's bootstrap (latest release), for input checks and the installer; `dependencies.json` is empty. PathClass was dropped on 2026-12-15 (Q121 B; TEST 20011 of `script_test_fcn_VSkel_polytopeFindMaxEdgeCut.m` compares against it only when it is on the path), GeometryClass the same day (W040: its circle plot and plane normal are now internal functions). Whether DebugTools can go too, for a standalone repo: W041.
- MapGen: where the polytope-shrinking functions came from (2025-04-29); changes there are not copied here automatically.

## Glossary
- Polytope: a closed polygon (2D) or polyhedron (3D) stored as a structure; `vertices` is the main field.
- Vertex skeleton: the set of paths the vertices follow as all edges move inward at the same speed; vertices merge where paths meet.
- Cut distance (edge cut): how far each edge has been moved inward, measured perpendicular to the edge.
- `unit_normal_vectors`: inward unit vectors perpendicular to each edge.
- `unit_vertex_projection_vectors`: unit directions in which each vertex moves.
- `vector_direction_of_unit_cut`: how far, and in which direction, each vertex moves for a cut of 1.
- `flag_vertexIsNonConvex`: marks the vertices where the polytope is not convex.
- Depth index: which stage of the skeleton (between two merge events) a set of polytopes belongs to (E: inferred from the demo's comment "depths of 0 to <1").

## Gotchas
- `fcn_VSkel_polytopeFindVertexSkeleton` takes holes as clockwise loops in the cell array, and cleans its input first (`fcn_VSkel_polytopeCleanLoops`: repeated vertices and vertices on a straight wall removed, a clockwise outline turned, holes not inside cut away with a warning); each output piece is `Vertices` + `Faces` (W010, D015-D016, D021).
- Where two parallel walls meet, the code leaves a line segment that shrinks to its middle over further cut (the neck of the dumbbell, the strips beside the ring's hole), so a skeleton has more pieces than the area alone suggests.
- Test shapes for any new case: `fcn_VSkel_loadTestShape` (one EDIT HERE list; `'list'` gives the names).
- Checking the skeleton against MATLAB's `polybuffer` (mitered): one `polybuffer` call is not a wavefront (it offsets every wall at once, then merges), so on finely detailed outlines it can lose a sliver or a short-lived piece that the skeleton rightly keeps. Compare with `polybuffer` applied in small steps (20 or more), and scale the shape up (by 1000), since `polybuffer`'s own rounding is absolute (about 1e-7 at a size of 1). The skeleton itself scales exactly (W029, B025, B027; BUG case 90005).
- Known code problems are also in the demo's TO-DO block, above.
