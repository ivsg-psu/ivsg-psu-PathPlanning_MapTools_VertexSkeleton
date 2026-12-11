# Work queue: VertexSkeleton   (updated 2026-12-11)
Next IDs: Q012 · S001 · W009 · D008 · T002 · B001 · L001 · R001
<!-- Kit v0.9. Read at session start by the startup hook (first ~120 lines), so keep the important parts near the top and the file under ~150 lines. Claude updates the ID ledger in the same edit that assigns an ID. -->

## Now
*What Claude is actively doing; at most two items, each with what "done" looks like.*

## Priorities
*W- and T-items, highest first, grouped High / Medium / Low / Someday. Open items only, redrawn after each finished item; a finished item moves to "Finished" below, newest first (`- [x] W031 Title (commit, date)`), never dropped. Format: `- [ ] W### (<tag>) Title — done when: … — links: Q/D/B IDs`, the tag saying who the item needs (Kit W072): **Blocked** (the item ends with why and on whom), **<User> heavy** (much interaction), **<User> light** (a few questions), **Unattended** (can run while the user is away); `<User>` is the user's first name (`Sean light`). Tags never reorder the list.*
### High
- [ ] W008 (Sean light) Fix the 2D test failures that predate the migration (125 of 216 cases fail at baseline; design file S13, S14), one cause at a time (skill `debugging`, B-items), starting with `fcn_VSkel_polytopeFindUnitDirectionVectors` expecting a polytope structure while callers pass plain vertices (73 failures); own branch, stacked on W003's — done when: every 2D test case passes, 3D failures listed for later (Sean: 2D first) — links: D007
- [ ] W003 (Sean heavy) Migrate VertexSkeleton toward the IVSG template (Templates repo, `C:\Users\snb10\Desktop\GitHubRepos\IVSG\Errata\MATLAB\Templates`; skill `repo-migration`): after W004, the test scripts' layout, `DemoScripts/`, the broken calls in `fcn_VSkel_plotPolytopes.m` (survey S10) — done when: survey and change list agreed with Sean, then migrated on a claude/ branch; may absorb W002 (the template says rewrite the README keeping its section headings) — links: D004, Sean's ASIDE 2026-12-11 10:45
### Medium
- [ ] W006 (Sean light) Convert the `fcn_VSkel_*` functions to the template's calling convention (Name=Value options, `FigNum` last), as both-form functions that still accept the old positional inputs, every caller listed first (skill `matlab-ivsg-style` SHOULD 1, KIT-D031; a migration must not do it on the side) — done when: each converted function's test script passes with both forms — links: D004, `Documents/Documentation_VertexSkeleton_templateMigration.md` S9
- [ ] W002 (Sean light) Correct README.md's content for VertexSkeleton (it describes BreakDataIntoLaps), keeping its layout and voice (KIT-D050); list the Laps files in Images/ and Releases/ for Sean to remove — done when: README describes the fcn_VSkel_* functions and Sean has the removal list — links: Q002, D003
### Low
- [ ] W007 (Sean light) Rewrite `DemoScripts/script_demo_VSkel_shrinkFromEdges.m` to the template's demo rules (one narrating figure, goal/steps/summary, at least 2 s per step; Templates `Documents/Documentation_Templates_DemoScripts.md` §3); its asserts move to the test script of `fcn_VSkel_polytopeShrinkFromEdges` — done when: Sean judges the demo from the menu — links: D005
### Someday
- [ ] W005 (Blocked) Extend the vertex skeleton to 3D and perhaps higher dimensions, possibly in a new repository — done when: Sean scopes it — links: D004. Blocked: 2D must be complete and very well done first (Sean).

## Waiting on the user
*Only what is still undecided or untested; answered items come off as soon as they are read. A BUG answer closes the test and the fix moves to Next or Bugs.*
### Questions
*Self-contained: files, items, options (recommended first), what each leads to.*

### Tests to run
*T-step ranges and the design file they are in.*

### Sean's own tasks
- Delete the root copy of `script_test_fcn_VSkel_all_stdout.txt` (D004).

## Blocked
- 

## Bugs (open)
*Full B-items are kept here until closed (skill debugging).*
- 

## Parked / Someday
- 

## Rules learned (to place into the kit)
*`L### (<who>, YYYY-MM-DD HH:MM) "<their words>" → proposed layer: global / skill / project`*
- 

## Done (last two weeks)
- [x] W004 Demo moved to the IVSG template v1.4 (bootstrap v1.3), dependencies.json, Installer/, DemoScripts/; T001 passed (branch `claude/2026-12-11-VertexSkeleton-template-v1.4`, 2026-12-11; D005)
- [x] W001 CLAUDE.md sections drafted and revised after Sean's review (uncommitted, 2026-12-11; D002, D004)
- 2026-12-11 Project set up from Claude_BrennanStarterKit (core, matlab).
