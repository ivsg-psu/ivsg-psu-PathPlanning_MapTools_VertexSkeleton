# Design: moving VertexSkeleton to the IVSG template

*The survey and change list for W004 (the demo) and W003 (the rest of the migration). Skill `repo-migration`; rules from skill `matlab-ivsg-style` and the Templates repo (`ivsg-psu/Errata_MATLAB_Templates`, release v1.4, bootstrap v1.3).*

**Status:** BUILT 2026-12-11 11:07 (W004, on branch `claude/2026-12-11-VertexSkeleton-template-v1.4`): change list approved 11:00 (D005), code checks passed 11:04 (section 4), T001 passed (Sean, 11:07).

**Claude's changes to this file** (all 2026-12-11, details in the Change log): 10:56 survey and change list drafted; 10:57 Plan, Tests and Open questions sections added, Q006-Q008 posted; 11:00 answers recorded, questions moved to the Change log; 11:04 section 4 (results of the code checks) and T001 added; 11:07 T001's result recorded, this status updated; 11:13 section 5 (W003 survey) and Q009-Q011 added.

## Review now
- Nothing waiting. Section 6 is built (2026-12-13 11:57).

## 1. Survey (read-only, 2026-12-11)

| # | Found | Rule | Strength | Proposed action |
|---|---|---|---|---|
| S1 | Branch `main`; last commit `c2d544b`; kit files uncommitted | — | — | new branch `claude/2026-12-11-VertexSkeleton-template-v1.4` |
| S2 | Demo uses the 2023 zip installer (`fcn_INTERNAL_DebugTools_installDependencies`, pinned zip URLs); no `IVSG template release` line, no bootstrap block | migration | MUST 6 | CL1 |
| S3 | Short name `VSkel`; flags `MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS` / `_DO_DEBUG` already match | MUST 4 | MUST | keep `RepoShortName = 'VSkel'` |
| S4 | Demo lists 5 libraries. Code in `Functions/` calls only DebugTools, PathClass (`fcn_Path_findProjectionHitOntoPath`) and GeometryClass (`fcn_geometry_plotCircle`, `fcn_geometry_findPlaneNormal`). GetUserInputPath and PlotRoad are not called | §2 dependencies | — | CL2: list PathClass and GeometryClass only |
| S5 | No `Installer/`, no `DemoScripts/`, no `dependencies.json` | template v1.4 | MUST 6 | CL2, CL3, CL4 |
| S6 | `Releases/` holds two BreakDataIntoLaps code zips | MUST 8 (KIT-D024) | MUST | CL6: Sean removes them |
| S7 | `.gitignore` has `Utilities/`, `LargeData/`, `~$*`; lacks `Data/answersSoFar_*.mat` (the demo menu's memory) | MUST 9 | MUST (met) / needed by menu | CL5 |
| S8 | Every function has a test script; `script_test_all_functions.m` also in `Functions/` | MUST 2 | — | none in W004 |
| S9 | Functions use positional `fig_num`, not Name=Value | SHOULD 1 | SHOULD | out of scope for a migration: own W-item, both-form functions (KIT-D031) |
| S10 | `fcn_VSkel_plotPolytopes.m` line 398-403 calls `fcn_VSkel_haltonVoronoiTiling`, `fcn_polytope_editing_remove_edge_polytopes`, `fcn_VSkel_polytopeShrinkToRadius`: none exist in this repo or its listed libraries | — | — | observation for W003 (not touched by W004) |
| S11 | Root holds `*_OLD.m` files and stdout logs; root is not on the path | KIT-D025 | leave alone | none (Sean deletes the stdout file) |
| S12 | Old demo body: shrinks one polytope with a vertical wall and asserts the wall stays vertical within 5%; its own comment says the error was about 33% | — | — | CL4 (Q007) |

## 2. Change list (W004)

1. **CL1 `script_demo_VSkel.m`** (MUST 5, 6; SHOULD 3, 4, 7): rebuild on `script_demo_Templates.m`:
   1. header: VSkel's own introduction and purpose kept; `% IVSG template: main demo v1.4 (2026-12-06)` and `% IVSG template release: v1.4 (2026-12-06)`; past history to one line each, a full entry for this change ("drafted with Claude"); the TO-DO block kept as it is.
   2. "Make sure we are running out of root directory" section, as in the template.
   3. Settings for this repo (EDIT HERE): `RepoShortName = 'VSkel'`, `ExpectedRelease` (Q008), `ProjectFolders = {'Functions','Data','DemoScripts'}`, `FlagClassRepo = false`.
   4. Settings for installed libraries (EDIT HERE): the PlotRoad ENU and image-shift lines, commented out (PlotRoad is not a dependency; kept as the template keeps them).
   5. Standard installer code with `flag_VSkel_Folders_Initialized`; the release-check section.
   6. Demo code: welcome line, then the demo menu copied as it is, `demoList` holding the demo(s) of CL4, `AssignmentString = 'VSkel_demo'`.
   7. `IVSG BOOTSTRAP v1.3 (2026-12-06)` block pasted verbatim, then checked against the Templates copy (fingerprint, reference §3).
   8. Removed: the old installer functions, the pinned zip list, the placeholder `vertexSkeleton(...)` structure lines (dummy numbers, not used later).
2. **CL2 `dependencies.json`** (new, repo root): PathClass (`https://github.com/ivsg-psu/PathPlanning_PathTools_PathClassLibrary`, `["Functions"]`) and GeometryClass (`https://github.com/ivsg-psu/PathPlanning_GeomTools_GeomClassLibrary`, `["Functions","Data"]`). Never DebugTools. Note: the installer takes each library's latest release; their own needs come from their own `dependencies.json`, if they have one yet.
3. **CL3 `Installer/fcn_DebugTools_autoInstallRepos.m`** (new): verbatim copy of the Templates repo's copy (itself verbatim from DebugTools).
4. **CL4 the old demo body** (Q007): moved to `DemoScripts/script_demo_VSkel_shrinkFromEdges.m`, one row in `demoList`.
5. **CL5 `.gitignore`**: add `Data/answersSoFar_*.mat`.
6. **CL6 for Sean, not Claude** (Claude never deletes): remove `Releases/BreakDataIntoLaps_v2023_02_01.zip` and `Releases/BreakDataIntoLaps_v2023_02_08.zip` (code zips of another repo, MUST 8), in the commit Sean reviews.

Not in W004: README (W002), Name=Value conversion (S9, own W-item), S10.

## 3. How it is checked
- Bootstrap block: fingerprint against the Templates copy (CR removed), equal.
- `Installer/` file: byte-for-byte equal to the Templates copy.
- Demo: run hidden (`matlab -batch "claudeRun_..."`, skill `matlab-from-claude`). It runs from the repo root, since it `cd`s there and installs `Utilities/` there (git-ignored). Under `-batch` the menu is skipped; a second run with scripted answers (`MATLABFLAG_DEBUGTOOLS_MENU_RESPONSES = '1|q'`) runs the moved demo.
- Then Sean runs `script_demo_VSkel` himself and judges the menu and the demo.

## 4. Results of the code checks (2026-12-11, R2025b, hidden `matlab -batch`)
- Assembly (`Project_VertexSkeleton\scratch\claudeRun_assembleDemoW004.m`): bootstrap block equal to the Templates copy, SHA-256 `f78835fdff15e239d0141b9b074cb103656a6f6adac61da628fe8c71288d7c8f` both; installer equal byte for byte (113,326 bytes); demo 519 lines, all CRLF.
- Demo run (`claudeRun_runDemoW004.m`): **A** install from an empty `Utilities/`: PASS; installed DebugTools_2026_12_11, PathClass_v2026_06_01, GeometryClass_v2026_06_01; the four functions the code calls from them are on the path. **B** `script_demo_VSkel_shrinkFromEdges` run directly: PASS (its 5% wall check passes, so the "about 33%" comment is out of date). **C** the menu with scripted answers `1|q`: PASS; demo 1 ran, its run command was echoed, `q` quit; no memory file written.
- Found: on the first DebugTools download the installer warned "File not found or permission denied" at its `delete(zip_file_name)` (installer line 1346) and left the temporary zip `tp6dfde5f0_….zip` in the repo root. The install itself finished. The zip is untracked, not committed, and on `delete_ready.txt` for Sean. The installer belongs to DebugTools: a change request there if it happens again.
- The installer replaced `Installer/fcn_DebugTools_autoInstallRepos.m` with DebugTools_2026_12_11's copy, as it does on every run (expected; committed as is).

## 5. W003 survey (read-only, 2026-12-11 11:13; branch `claude/2026-12-11-VertexSkeleton-W003-migration`)

| # | Found | Rule | Strength | Proposed action |
|---|---|---|---|---|
| S13 | Baseline (R2025b, hidden run): **91 test cases pass, 125 fail**. Only 5 of 17 test scripts pass whole: fillPolytopeFieldsFromVertices, plotPolytopes, plotVertexSkeleton_2DConvex, polytopeCentroidAndArea, polytopeFindVertexAngles | MUST 2 (tests must run) | — | Q009 |
| S14 | Main cause, 73 failures: `fcn_VSkel_polytopeFindUnitDirectionVectors` now expects a polytope structure (`polytopeStructure.polyPatch.Vertices`, line 284) but its callers and tests pass plain vertices. Others: `fcn_VSkel_polytopeShrinkFromEdges` asks `fcn_VSkel_polytopeFindVertexSkeleton` for more outputs than it gives (11); `fcn_VSkel_plotPolytopeDetails` line 478 index (18); `fcn_VSkel_findEdgePermutations` line 436 size (8); `fcn_VSkel_plotVertexSkeleton` too many inputs (1); two tests use an undefined `unit_normal_vectors` | — | — | **predates the migration**: every failing frame is in VertexSkeleton's own code (the 2025 move to polytope structures; `main` commits marked "BROKEN:"), none in the libraries W004 changed |
| S15 | `script_test_fcn_VSkel_polytopeFindVertexSkeleton_2DConvex.m` calls `..._2DConvex`, but the function file is `fcn_VSkel_polytopeFindVertexSkeleton_2Dconvex.m` (case differs): 9 of S13's failures | MUST 1 | MUST | Q010 |
| S16 | Test scripts use the old layout ("Demonstration Examples", "Basic testing examples"); figure numbers 4-digit (0001, 1001, 2001, 7001, 9901) with repeats in one script (2002 twice, 2003 twice); no BUG or fail-condition sections | MUST 2 | MUST | restructure (after Q009) |
| S17 | `fcn_VSkel_polytopeShrinkFromEdges_fast.m` has no test script | MUST 2 | MUST | write one (after Q009) |
| S18 | No file has an `IVSG template:` version line | SHOULD 3 | SHOULD | add with each file's restructure |
| S19 | Flags all `MATLABFLAG_VSKEL_…`; no `set` on `gca`/`gcf`; no library copies in the repo; nothing over 20 MB (largest tracked: 3.9 MB pptx) | MUST 4, 7, 10, 11 | met | none |
| S20 | `Functions/script_test_all_functions.m`: not a function/test pair; writes its log to the current folder (the source of the root and `Data/` stdout files); the template's equivalent is the demo's "Check if repo is ready for release" (`fcn_DebugTools_testRepoForRelease`) | MUST 2 (Functions holds pairs) | MUST | Q011 |
| S21 | S10 corrected: the calls in `fcn_VSkel_plotPolytopes.m` lines 256-441 are inside a `%{ ... %}` block comment and never run; only its header EXAMPLES name a missing `fcn_VSkel_haltonVoronoiTiling` | — | — | fix the header example when the file is touched |
| S22 | README and `Images/` still BreakDataIntoLaps; `Data/README_DATA.md` is the empty template text; `Data/script_test_fcn_VSkel_all_stdout.txt` a test log | KIT-D050 | — | W002 |

## 6. W003 change list: the test scripts (drafted 2026-12-13 10:33; approved by sample, Q020 A and Q027, D013 and D019; BUILT 11:57)
**Result (2026-12-13 11:55):** all 18 test scripts (17 plus the new `_fast` one) on template v1.2; full suite 355 sections pass, 0 fail, 0 warnings; the demo runs; the 450 random shapes give no errors. No script lost a case or an `assert` against the last commit (asserts 1164 then, 1207 now, 43 of them in the new script). The sample was done by Claude (commit bba0152); the other 16, CL8 and CL9 by four helper agents working from one brief (`Project_VertexSkeleton\scratch\briefW003_testLayout.md`), each script run after its change, then checked together by Claude.

Since S13-S15: W008 fixed every failing case (241 pass / 0 fail, 2026-12-12), and Q010/Q011 were done in commit 9ea8993. Left: S16, S17, S18, S21. Model: the Templates repo's `Functions/script_test_fcn_Templates_calculatePathLength.m` (`% IVSG template: test script v1.2 (2026-12-12)`).

1. **CL7, every test script (17, 181 cases)** (MUST 2, SHOULD 3): the template's layout, the content of each case kept:
   1. header: file name, what it tests, `% IVSG template: test script v1.2 (2026-12-12)`, REVISION HISTORY kept with a new entry, a TO-DO block.
   2. sections in order: DEMO (figures 1XXXX), TEST (2XXXX), FAST (8XXXX), BUG (9XXXX), fail conditions inside `if 1==0`, Functions; each section shown even when empty.
   3. each case: `figNum`, `titleString`, the one-line print, `figHandle = figure(figNum); clf(figHandle);`; figure numbers unique in the script and in their range (today: 4 digits, some repeated).
   4. "Make sure plot opened up" looks in `figHandle`, not `gcf` (template v1.2: `gcf` can jump to another figure in hidden runs).
   5. DEMO cases show the call on its own line with each input explained; checks that need hidden setup move to TEST.
   6. the calls keep today's positional `fig_num` form: converting the calls is W006, function by function.
2. **CL8, new `script_test_fcn_VSkel_polytopeShrinkFromEdges_fast.m`** (S17, MUST 2): the same layout; cases from the shrink tests, called through `_fast`.
3. **CL9, `fcn_VSkel_plotPolytopes.m` header** (S21): its EXAMPLES name `fcn_VSkel_haltonVoronoiTiling`, which does not exist; the example uses a shape made in place instead.
4. **Checked by:** after each script, its own run (`runtests`, hidden); at the end, the full suite (no fails, no warnings) and the demo; a count of cases per script before and after, so that no case is lost.

## Plan
1. ~~Sean answers Q006 to Q008.~~ Done 11:00 (D005).
2. ~~Claude makes the branch, writes CL1 to CL5, checks them (section 3).~~ Done 11:04 (section 4). ~~Sean removes the CL6 zips.~~ Done 11:00.
3. ~~Sean runs the demo (T001).~~ Passed 11:07. Claude commits and pushes the branch; Sean merges.
4. W003: the rest of the migration (S10, README with W002); Name=Value conversion is W006; the demo rewrite is W007.

## Tests for the user
(none open: T001 passed 2026-12-11 11:07; see the Change log)

## Open questions
### Question list
(none)

## Change log
- 2026-12-11 10:56, Claude: survey and change list drafted (W004).
- 2026-12-11 11:00, Sean, by click (D005):
  - **(Claude to user)** Q006: approve change list CL1 to CL6? (A) Approve. (B) Changes. **Answer: A.**
  - **(Claude to user)** Q007: the old demo body (S12)? (A) Move it as it is into `DemoScripts/script_demo_VSkel_shrinkFromEdges.m`; rewriting it to the demo rules becomes its own W-item. (B) Rewrite now. (C) Drop it. **Answer: A** (the rewrite is W007).
  - **(Claude to user)** Q008: `ExpectedRelease`? (A) `'2025b'`. (B) Another. **Answer: A.**
  - **(User to Claude)** "Releases folder has been deleted. Releases for the code now handed by GitHub": CL6 done by Sean.
- 2026-12-11 11:04, Claude: CL1 to CL5 written on the branch and checked (section 4); T001 posted.
- 2026-12-11 11:07, Sean, T001 (run `script_demo_VSkel` in Sean's own MATLAB, from the repo root; judge the install messages and the menu, demo 1 runs, Enter then picks `q`; the demo's own presentation left to W007). Result: "T001 passed. Looks good."
- 2026-12-11 11:13, Claude: W003 survey (section 5): baseline test run, failure causes, Q009-Q011 posted. Sources: `Project_VertexSkeleton\scratch\surveyW003_results.txt`, `failReasonsW003.txt`.
- 2026-12-11 11:16, Sean, by click (D007):
  - **(Claude to user)** Q009: 125 of 216 test cases fail, predating the migration; what first? (A) fix the 2D failures first (new W-item), then restructure. (B) Restructure all now. (C) Restructure the 5 passing scripts now. **Answer: A** (W008).
  - **(Claude to user)** Q010: the S15 name mismatch? (A) rename the test script. (B) rename the function to `..._2DConvex` and every caller. (C) Leave it. **Answer: B.** Only the file name was `2Dconvex`; the function and its test already said `2DConvex`. Callers changed: `DemoScripts/script_demo_VSkel_shrinkFromEdges.m` (call and header), a TO-DO comment in `script_demo_VSkel.m`. Checked: the test script passes 11 of 11 (baseline 2 of 11); the moved demo passes.
  - **(Claude to user)** Q011: `Functions/script_test_all_functions.m`? (A) remove it. (B) move it to the root. (C) leave it. **Answer: A** (`git rm`).
