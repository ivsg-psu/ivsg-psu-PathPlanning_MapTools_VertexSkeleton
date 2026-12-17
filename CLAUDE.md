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
Goal, in order (Sean, 2026-12-11): first show and complete vertex skeleton operations in 2D; only once 2D is very well done, extend to 3D and perhaps higher dimensions. The 3D work may move to a new repository. Since 2026-12-15 (D060) this repo is 2D only: "The goal of this code set is not to help 3D code, nor to expect help from 3D code"; the 3D code is set aside in `Archive3D/` for a new repo.

## Start here
- State: `Documents/Claude/handoff.md`, `work_queue.md`, `decisions.md` (handoff and queue are printed at session start by the hook in `.claude/settings.json`).
- Paths on this computer (where this repo is, Claude's work folder `Project_VertexSkeleton`, GitHub Desktop's git, MATLAB version): `CLAUDE.local.md`, one per computer, not committed. If it is missing, ask the user and create it from the kit's template.
- Design and reference docs: `Documents/Documentation_VertexSkeleton_<topic>.md`.
- Using the Claude app instead of Claude Code: paste `Documents/Claude/claude_app_project_instructions.md` into the app project's instructions.

## Commands
- Demo: run `script_demo_VSkel.m` from the repo root. Standalone since 2026-12-15 (W041, D053): no IVSG bootstrap, nothing downloaded; it puts `Functions/`, `Data/`, `DemoScripts/` on the path, sets the `MATLABFLAG_VSKEL_*` flags, and ends with a menu figure of the demos in `DemoScripts/` (`fcn_VSkel_demoMenu`, from the Templates repo, W051; skipped under `matlab -batch` unless `MATLABFLAG_VSKEL_DEMO_MENU_RESPONSES` gives the answers, e.g. `'1|q'`).
- Full test suite: after the demo has set the path, `runtests` on every `Functions/script_test_fcn_VSkel_*.m` (Claude's full check, with the demos and random shapes: `Project_VertexSkeleton\scratch\claudeRun_finalCheckW008.m`).
- One test script: `runtests('script_test_fcn_VSkel_<name>')`, after the demo.
- Claude runs all of these only as described in skill `matlab-from-claude` (a `claudeRun_` script in `Project_VertexSkeleton\scratch`), never in Sean's own MATLAB.

## Layout (only what differs from the profile's standard)
- `Utilities/`: no longer used (standalone since 2026-12-15); still git-ignored, so an old one left on a computer does no harm.
- `Documents/*.pptx`: slide decks describing the library.
- Root folder: the main demo and repo files only (the older `*_OLD.m` files and `vGraphAnimation.gif` were removed for release VSkel_2026_12_14, Sean, D031).
- `Archive3D/`: 3D code set aside for a future 3D repo (whole copies of the eight functions that held 3D code, with their test scripts, as of 2026-12-15); never on the path, never edited (D060). The library is 2D only: 3-column input stops with `VSkel:only2D` or `VSkel:badInput`.
- `Studies/`: research studies (`script_study_VSkel_*.m`) and their helpers, kept so results files can be rerun; never on the path (Q172 A, D069). Results go to the temporary folder `VSkel_Studies`, figures to `Images/`.
- `DemoScripts/`: demo scripts run from the main demo's menu. `LargeData/` (git-ignored) is created when the first large file needs it. (`Installer/` was removed with the IVSG bootstrap, W041.) `dependencies.json` stays at the root as an empty list `[]`, never deleted: another tool on Sean's computer looks for it to decide whether a repo needs a re-scan (Sean, 2026-12-15, D057).

## Single sources ("one list in one place")
- Input-check types: the EDIT HERE block of `Functions/fcn_VSkel_checkInput.m`.
- Demos: the `demoList` EDIT HERE block in `script_demo_VSkel.m`.
- Coding conventions (layout, calling convention, test-script layout): the Templates repo (`ivsg-psu/Errata_MATLAB_Templates`) and skill `matlab-ivsg-style`; this file does not repeat them. This repo's approved exceptions (inputs checked in the arguments block; no bootstrap; checkInput's short layout): `Documents/Claude/style_exceptions.md`.
- Known open problems in the code (TO-DO list): the `% TO-DO:` block in the header of `script_demo_VSkel.m`.

## Conventions for this repo
- In the chat, work is named by its card, never by its W number alone: "card #3 (faster EnclosedSpheres)", linked to the card's line in `Documents/Claude/work_queue.md`, with what it needs said in the message; every list of work items says "Card #N" first (Sean, 2026-12-15 11:23 and 11:24, L006).
- Units: meters, kilograms, seconds by default (Sean, 2026-12-11, D004).
- A polytope is a structure (or structure array) whose `vertices` field is filled first; `fcn_VSkel_fillPolytopeFieldsFromVertices` computes the other fields. 2D vertices are N×2 and counter-clockwise (the fill function checks and fixes the order); the demo repeats the first vertex at the end (E: whether that is required is not yet checked).
- Calling convention: follow the template, not the current code. Required inputs in order, then optional inputs as Name=Value pairs, `FigNum` always last; `FigNum=-1` is fast mode (no debugging or plots, and no checks outside the arguments block; checks declared in the arguments block always run, W041). The functions here still use the older positional `fig_num` and are to be moved to the template's form (Sean, 2026-12-11, D004).
- Inputs are checked by `fcn_VSkel_checkInput`: declared in the arguments block for required inputs (always runs), called in the body for the rest, where `MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS` can switch it off; debug printing by `MATLABFLAG_VSKEL_FLAG_DO_DEBUG` ('1' or '0', set in the demo).

## Related repos
- Change requests to any repo go to the shared folder `%USERPROFILE%\Desktop\Claude\Requests\<that repo>\`, never into that repo (skill `change-requests`, KIT-D052).   <!-- kit line: update_repo_kit.ps1 keeps it current -->
- None needed: standalone since 2026-12-15 (D053). DebugTools (input checks, the installer, the menu), PathClass (Q121 B; TEST 20011 of `script_test_fcn_VSkel_polytopeFindMaxEdgeCut.m` still compares against it when it happens to be on the path) and GeometryClass (W040) were dropped; their uses are now inside this library.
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
