# Decisions: VertexSkeleton
<!-- Kit v0.9. Append-only: add entries at the bottom; never edit an old one. To change a decision, add a new entry that says "supersedes D###". Decisions in the words of the person who made them. -->

## Entry format

```
## D### · YYYY-MM-DD HH:MM ET · <who decided>
<What was decided.>  ← <Q-ID or S-ID it answers, if any>
Why: <reason>
Affects: <W-IDs, files, skills>
```

---

## D001 · 2026-12-11 · Sean Brennan (sbrennan@psu.edu)
Set up this repo from Claude_BrennanStarterKit with profiles core, matlab.
Why: uniform behavior across projects.
Affects: CLAUDE.md, .claude/, Documents/Claude/.

## D002 · 2026-12-11 10:43 ET · Sean Brennan
"A. Claude drafts": Claude drafts CLAUDE.md's blank sections (Purpose, Commands, Layout, Conventions, Glossary) from the code; Sean reviews the diff.  ← Q001
Why: recommended option, chosen by click.
Affects: W001, CLAUDE.md.

## D003 · 2026-12-11 10:43 ET · Sean Brennan
"A. Open a W-item": correct README.md's content for VertexSkeleton (it still describes BreakDataIntoLaps), keeping its layout and voice (KIT-D050); list the Laps files in Images/ and Releases/ for Sean to remove.  ← Q002
Why: recommended option, chosen by click.
Affects: W002, README.md, Images/, Releases/.

## D004 · 2026-12-11 10:51 ET · Sean Brennan
Review of Claude's CLAUDE.md draft (message of 10:50), in Sean's words where quoted:  ← Q003 (approved with changes), Q004, Q005
- Never open: "there is no items to add for the never open section for this repo."  (Q005: A)
- Git: "The Git mode is indeed branch mode, and it is limited to file sizes of 20 megabytes."
- Purpose: "generally correct". Add: "the goal of this library ... is to demonstrate first the capability of vertex skeleton operations in 2D and complete that. Once that is very well done, the plan is to extend this into 3D and perhaps even higher dimensions. That 3D work may itself extend into a new repository."
- Demo: "make sure to look at the template on how this demo is set up. Our first item is actually going to be to update this demo file. Once that is updated, it will automatically install the utilities folder."
- Root `script_test_fcn_VSkel_all_stdout.txt`: "we can delete the standard out.txt file. And Sean will do that."
- Units: "meters, kilograms, and seconds."  (Q004: B, extended)
- fig_num: "The function representation in terms of fig_num is not consistent anymore with the template. So see the template about these details."
- "the rest of this looks good."
Why: Sean's review of the draft.
Affects: CLAUDE.md, W001 (closed), W004 (new, first item), W003.

## D005 · 2026-12-11 11:00 ET · Sean Brennan
W004 template migration of the demo, by click: Q006 A, approve change list CL1–CL6; Q007 A, move the old demo body as it is into `DemoScripts/script_demo_VSkel_shrinkFromEdges.m`, rewriting it to the demo rules is its own W-item (W007); Q008 A, `ExpectedRelease = '2025b'`. Also (ASIDE, 11:00): "Releases folder has been deleted. Releases for the code now handed by GitHub" (CL6 done by Sean).  ← Q006, Q007, Q008
Why: recommended options.
Affects: W004, W007, `Documents/Documentation_VertexSkeleton_templateMigration.md`.

## D006 · 2026-12-11 11:10 ET · Sean Brennan
"Let's wait on the merge until we finish most of the work on the templates. Let's keep individual items on separate branches, and then we'll squash merge when we have a fairly complete and finished list."
So: each W-item gets its own `claude/` branch, stacked on the previous one while earlier ones are unmerged; MRG1 (W004) waits; one merge request is posted when the template work is fairly complete.
Why: Sean's choice.
Affects: W003 (branch `claude/2026-12-11-VertexSkeleton-W003-migration`, from W004's branch), W006, W007, W002.

## D007 · 2026-12-11 11:16 ET · Sean Brennan
By click: Q009 A, fix the 2D test failures first (new W008, skill `debugging`, one cause at a time), then W003 restructures the test scripts; Q010 B, rename the function to `fcn_VSkel_polytopeFindVertexSkeleton_2DConvex` (its file name; the code inside already uses 2DConvex) and every caller; Q011 A, remove `Functions/script_test_all_functions.m` (`git rm`) in W003's commit.  ← Q009, Q010, Q011
Why: Q009 and Q011 recommended options; Q010 Sean's choice over the recommended test-script rename.
Affects: W003, W008, `Documents/Documentation_VertexSkeleton_templateMigration.md` S13-S20.

## D008 · 2026-12-11 11:24 ET · Sean Brennan
By click: Q012 A, `fcn_VSkel_polytopeFindUnitDirectionVectors` becomes a both-form function: a vertex matrix input runs the 2D code of commit d183829 (N+1-row outputs, as the 2D chain expects); a polytope structure input runs the newer code. No caller changes.  ← Q012
Why: recommended option; fixes the 2D chain now (Sean: 2D first) and keeps the 3D path for later.
Affects: W008, B001.

## D009 · 2026-12-11 11:29 ET · Sean Brennan
By click: Q013 B, the 7 old nine-input calls to `fcn_VSkel_plotPolytopeDetails` (FindEnclosedSpheres, FindMaxEdgeCut, FindMinimumEnclosedSphere, MergeIntersectingVertices) are changed to its five-input form (flags moved into `plot_formatting`), and its vertex-matrix input path is fixed. One plotting function serves both.  ← Q013
Why: Sean's choice over the recommended both-form (Q013 A).
Affects: W008, B002.

## D010 · 2026-12-11 11:37 ET · Sean Brennan
By click: Q014 B, `fcn_VSkel_polytopeShrinkFromEdges` and `_fast` move to the non-convex skeleton (`[cut_distance, vertexSkeleton]` from `fcn_VSkel_polytopeFindVertexSkeleton`) and return several polytopes when a shape splits; their outputs change.  ← Q014
Why: Sean's choice over the recommended interim call to `..._2DConvex` (Q014 A).
Affects: W008, B008, `Documents/Documentation_VertexSkeleton_shrinkFromEdges.md`.

## D011 · 2026-12-11 11:42 ET · Sean Brennan
In Sean's words, Q015: "(A) but a flag input allows (B) behavior optionally"; Q016: "(A) with (B) behavior set by an optional input flag"; Q017: "A. Drop it".  ← Q015, Q016, Q017
Meaning, as Claude applies it: by default a piece the cut goes past, and a piece that is only a point or line segment, are left out of the output; one optional input `flag_keepCollapsed` (default 0) keeps both, at the point or segment they collapsed to. The old 2DConvex skeleton input is no longer accepted. (E: Claude read the two flags as one, since both keep collapsed pieces; to be split if Sean meant two.)
Affects: W008, B008, `Documents/Documentation_VertexSkeleton_shrinkFromEdges.md` section 3.

## D012 · 2026-12-11 12:38 ET · Sean Brennan
By click: Q018 A, "Face = edge in 2D". In `fcn_VSkel_plotPolytopeDetails`, the `faceVectorsToPlot` of a 2D structure are one per edge, anchored at edge midpoints (as the code and every library caller already do); the two test cases that gave one per polygon are fixed, and the function counts edges rather than vertices.  ← Q018
Why: Claude's recommendation; matches the code and the callers, which pass edge normals.
Affects: W008, B012.

## D013 · 2026-12-13 10:36 ET · Sean Brennan
"Q019 Yes": Claude writes a short design for 2D shapes with holes (W010) before the test-script migration (W003); nothing is coded yet. Also Q020 A (by click, 10:34): W003 restructures one small test script (polytopeCentroidAndArea) as a sample for Sean, then the other 16 the same way; the calls are converted later, in W006.  ← Q019, Q020
Why: Sean's choice; Q020 the recommended option.
Affects: W010, W003, `Documents/Documentation_VertexSkeleton_templateMigration.md` section 6.

## D014 · 2026-12-13 10:36 ET · Sean Brennan
Before W010: "can Claude create a simple visualizer that outputs an animated gif of an object shrinking? When the shrink process hits any change in the number of branches, please pause the gif slightly. When the shrink process hits any change that changes the number of objects, please pause significantly. ... Generally, an object animation should be about 10 seconds. Intermediate "levels" of the shrinking process can show up as very light "ghost" outlines that seek to show where the object used to be, as steps." After three example GIFs (10 s, pauses 0.6 s and 1.5 s, 1 s end hold), 10:49: "Timing is right".
Why: Sean's request.
Affects: W011 (new function `fcn_VSkel_animateVertexSkeleton`).

## D015 · 2026-12-13 11:00 ET · Sean Brennan
By click: Q021 A, holes are given to `fcn_VSkel_polytopeFindVertexSkeleton` in the cell array of closed loops, outer loops counter-clockwise and holes clockwise, grouped by where they lie; Q023 A, a counter-clockwise loop inside another is an error, and test case 5001 moves to the fail conditions, replaced by a ring. Q022 not yet answered: Sean asked for "a function call and example, with explanation that goes into deeper detail on the differences (a paragraph)".  ← Q021, Q023
Why: recommended options.
Affects: W010, `Documents/Documentation_VertexSkeleton_holes.md` section 6.

## D016 · 2026-12-13 11:10 ET · Sean Brennan
By click, after Sean's factors in his words: "Currently, there's no outside repos that use this code. But there soon will be. ... we have all the flexibility to define the arguments right now"; "we are wanting to extend this into 3D and perhaps even higher dimensions. That might shape the choice of the variable representations in this 2D case so that compatibility with higher dimensional representations is fairly obvious"; "if a hole is defined that cuts into a polytope representation but is not completely contained within the polytope ... We probably don't want to always fail out if this common issue occurs."
Q025 A: each piece of `vertexSkeleton` is stored as `Vertices` (one row per vertex), `Faces` (2D: one row per edge `[start end]`, inside on its left; 3D: one row per polygon) and `vector_direction_of_unit_cut` (one row per vertex); holes are just more faces. Replaces Q022 and Q024 (not answered).
Q026 A: a hole not wholly inside the shape is cleaned up with `polyshape` (shape = outer loops minus holes) and the code goes on, with a warning (identifier `VSkel:holeNotInside`) naming each loop changed.  ← Q025, Q026
Why: recommended options; the form carries over to 3D (D004).
Affects: W010, every reader of `vertexSkeleton`, `Documents/Documentation_VertexSkeleton_holes.md` sections 6.3 and 7.

## D017 · 2026-12-13 11:22 ET · Sean Brennan
Review of the W010 design, in Sean's words: (1) "another way that we can check if the methodology is correct is we can use an erosion tool. And treat the polytope essentially as an image ... it does give outside validation that the fundamentals of the technique are working ... should [we] add a testing item somewhere around section 4 against external tools that are similar, such as this?" (2) on `polyshape`: "Sean has had some pretty significant frustration with this tool because it is exceptionally slow compared to hand-coded equivalents. Perhaps we should add as a someday item to come back to this particular test to investigate ways of speeding up polytope cleanup operations". (3) "Sean likes the idea of creating a wide range of test cases and indeed a helper function to save and generate these might be useful. As well, this should be one of the first tasks". (4) "Overall, the plan looks good." (5) "we should update the repos README according to some of the explicit and inferred choices being made in this plan ... first present convex polytope shrinkage Then another section on non-convex polytope shrinkage, and then finally a section of polytope shrinkage with holes ... a section after that that talks about the cleanup process".
So: design section 5 (outside checks), W012 (Someday: faster clean-up than `polyshape`), plan step 2 (test-shape helper, first), W002 widened to the four README sections.
Affects: W010, W012, W002, `Documents/Documentation_VertexSkeleton_holes.md` sections 5, 7, 8.

## D018 · 2026-12-13 11:28 ET · Sean Brennan
On the test-shape helper: "be sure to include cases that cause challenging situations, for example: vertex collisions with each other, with edges, degenerate cases, etc. This requires some insight in terms of how the functions work. ... randomly generated shapes ... would not, for example, frequently generate vertex-to-vertex collisions when eroding non-convex objects. ... the test cases are used to validate the code, but in some particular circumstances, the test cases themselves are motivated by sections of code that would otherwise not be run."
So: the helper's named shapes are built on purpose, one or more per event the code handles (catalogue in the design, section 8 step 2), random shapes only add volume, and a code coverage report finds code no case reaches.
Affects: W010 (test-shape helper), every test script.

## D019 · 2026-12-13 11:30 ET · Sean Brennan
"Q027 - Yes, it looks right. Go on the others please." The sample `script_test_fcn_VSkel_polytopeCentroidAndArea.m` (commit bba0152) is the pattern for the other 16 test scripts.  ← Q027
Why: Sean's review of the sample.
Affects: W003, every `Functions/script_test_fcn_VSkel_*.m`.

## D020 · 2026-12-13 12:06 ET · Sean Brennan
Before sharing the repo with a newer student (Sean, 12:01: "Sean is trying to share this repo in more or less completely cleaned up form back to one of his team members. The member is a newer student who may have some struggles doing these cleanups himself. And so the goal here is to make sure that the repo is as tight as we can get it before that share."), by click:
- Q028 A: Claude builds the holes design (W010) now, before the share.
- Q029 A: the README (W002) is written now in four sections (convex, non-convex, holes, clean-up), holes and clean-up marked as planned until built; the Laps files in Images/ listed for Sean to remove.
- Q030 B: all `fcn_VSkel_*` functions move to Name=Value options (W006), old positional calls still working.
- Q031 A: the demo (W007) is rewritten to the template's demo rules, with the new animation function.
- Q032 A: all W009 small faults fixed now, each with a test case.
- Q033 A: W012 and W005 stay Someday items and are named in a short "Future work" section of the README.
- Q034 B: Claude pushes the newest branch now as a backup, again when the cleanup is done; the merge request comes at the end.
- Q035 A: order W009, W006, W010 (test-shape helper first), W007, W002 last; each item a commit, the full suite after each; hold at 95% weekly usage (L001).  ← Q028-Q035
Why: Sean's choices (Q030 B over the recommended A; the rest recommended or Sean's first option).
Affects: W002, W005, W006, W007, W009, W010, W012.

## D021 · 2026-12-13 13:05 ET · Sean Brennan
By click, on two findings of the new test shapes: Q036 A, the clean-up at the start of the skeleton removes vertices that lie on a straight wall (to within rounding), so a straight wall is one edge (no false events; a line with such a vertex finishes at the right cut). Q037 A, "the same cut" is decided with a tolerance of 1e-10 times the shape's size, not a fixed 1e-8 (B022, B023: tiny shapes keep their events; in a 10-unit shape, events closer than 1e-9 still merge, documented as expected).  ← Q036, Q037
Why: recommended options.
Affects: W010 (clean-up step), B021, B022, B023, `fcn_VSkel_polytopeFindVertexSkeleton`, `fcn_VSkel_polytopeMergeIntersectingVertices`, `fcn_VSkel_polytopeCleanLoops` (new).

## D022 · 2026-12-13 14:00 ET · Sean Brennan
By click, after the GIFs of the ring, an off-center hole, two holes, a cutaway and the three showcase shapes: T002 A, "Looks right" (the holes behave as expected). Q038 A: when the pauses would take more than 60% of the animation's length, all pauses are shortened by one factor, so busy shapes stay near 10 s.  ← T002, Q038
Why: Sean's judgement of the GIFs; Q038 the recommended option.
Affects: W010 (closed), `fcn_VSkel_animateVertexSkeleton`.

## D023 · 2026-12-13 15:01 ET · Sean Brennan
Weighted walls and pruning, in Sean's words: (14:57) "brainstorm for a simple situation such as a rectangle how to add a [weighting] term to each of the walls ... show the result where one of the walls ... is considered ... dangerous ... Is there a way to try this in a scratch area, so that existing functions are kept whole ... Sean likes the idea of calling this a weighted straight skeleton. If this works, it would become another section in the README, after ... 'Cleaning up the input' ... perform a literature survey of the vertex skeleton and weighted skeleton approaches ... as an entirely new section within the README ... per citation, summarize in a few sentences the main contribution ... Feel free to use the remaining compute power up to the 99% for today." (15:00) "develop a tool that prunes these branches [the dead-end branches of the warehouse skeleton] ... creates an intuitive corridor ... the walkway around this warehouse ... Can Claude try it out, and show the 'walkway' result". (15:01) "the weighted skeleton worked really well and very quickly. Can Claude now functionalize this into a standalone function? And as well, can Claude test this with non-convex examples?"
So: W015 weighted straight skeleton (prototype done; README sections 5 and Background added; now a standalone library function, tested on non-convex shapes); W016 skeleton pruning tool (walkway).
Affects: W015, W016, README.md.

## D024 · 2026-12-14 05:47 ET · Sean Brennan
Holes are drawn blue in the demos. Sean (5:45 AM, chat, on the walkway demo's first picture): "the pillars have a color too close to the walkway. Please plot the pillars either with same color as walls or in a distinctly different color (blue) so that the pillars are not mistaken at first glance as walkways." Then by click, Q039 A: the holes and clean-up demos too ("Blue there too": holes filled light blue with a blue outline, one colour for holes in every demo). In the clean-up demo the cleaned shape became green so the blue input holes stay apart from it (Claude's choice).  ← Q039
Why: red holes beside the orange skeleton read as more skeleton paths.
Affects: W019; `DemoScripts/script_demo_VSkel_walkway.m`, `script_demo_VSkel_holes.m`, `script_demo_VSkel_cleanup.m`.

## D025 · 2026-12-14 06:14 ET · Sean Brennan
No merge requests until the repo is fully release ready. Sean (chat): "please hold merge requests until the repo is fully release ready. We are close but the documentation we are working on should go out with this next merge and that is not yet done. Sean will let Claude know when the repo seems ready."
So: MRG2 (posted 2026-12-14 06:03 for `claude/2026-12-13-VertexSkeleton-W015-weighted`) is on hold, not waiting on Sean; work goes on as commits on the same branch; Claude posts the next merge request only when Sean says the repo seems ready.
Affects: MRG2, W019, W020, every later batch until Sean says so.

## D026 · 2026-12-14 06:46 ET · Sean Brennan
T004 feedback (06:41) and answers. By click: Q040 A, demo 7 (`script_demo_VSkel_shrinkFromEdges`) leaves the menu, and demo 1 gains a short step showing `fcn_VSkel_polytopeShrinkFromEdges` giving the shrunk shape as a structure. Q041 A, the back/forward arrows and the panel and step count (W024) are built here first as one shared function with its own test script, then offered to DebugTools/Templates by a change request once Sean likes it. Style (06:46, chat): "the intent of the light gray interior is to show the original enclosed space ... Sean likes Claude's use of blue shades and coloring to show the remaining object, and would like to keep this. The light grey suggestion is for showing the original object's enclosed space, to differentiate the original from background a bit better while shrinking occurs." With 06:41: white is kept for what is not the object, the outside and the holes; holes are not filled with colour (this replaces D024's blue fill for holes).  ← Q040, Q041
Why: filled holes read as material; the original area in light gray keeps the shape's footprint visible while it shrinks.
Affects: W021 (style, demo 3 first), W024, W019 demo 1 and the menu; supersedes the hole fill of D024.

## D027 · 2026-12-14 09:42 ET · Sean Brennan
T005 result on the demo 3 pilot: approved, with four refinements. Sean (chat): "the animation buttons and labeling at the bottom are amazingly useful. This is very well done overall."
1. Navigator: "add two small buttons on either side of the play button that are faster or slower. that the user can press to speed up or slow down the automatic animation progression speed."
2. Arrows: "make the arrow sizes larger when showing the loop directions. For example, in panel 2, step 1."
3. Collapsed pieces: "the shrunken lines and shrunken points, once the object has converged to lines and points, for example, panel 3, step 42, these are very small and not much bigger than the vertex skeleton lines ... when an object shrinks essentially 2 walls together down to a line segment, the line segment inherits a thickness of BOTH the wall lines, not one. Same with points - their side is inherited from the segments collapsing into points, e.g. the point size should be the same diameter as the walls that create the point."
4. Pauses: "The pauses on Panels 1 and 2 are a bit too long. Now that we have the "player" interface, we don't need to hold so much because the user can always go back or pause, as needed. We might change the pause durations throughout accordingly to be a bit less (maybe 2/3 or 1/2 their current values)."
So: Claude reads "very well done overall" as the go-ahead for plan step 3 (the other demos on the navigator, Q043 A), with these four in every demo. Shrinking-shape edges 3 pt, a line segment 6 pt (two walls), a point a 6 pt disc; pauses about 2/3 of before. The template's "at least 2 s per step" is relaxed for navigator demos, since the reader can pause or step back.
Affects: `fcn_VSkel_demoPanels`, every menu demo, W021, W024, T005.

## D028 · 2026-12-14 11:13 ET · Sean Brennan
T006 result: "the demos look very well done overall." One change, demo 5 panel 9 (case B, no holes): "it's a bit confusing to show the kept levels equal 2 right next to the walkway levels equal infinity ... the coloring of the kept levels 2 is very close to the walkway, and it looked like a bug ... Because panel 9, step 1 has no final walkway, I think it's better to actually put a big red text message on top of the entire figure that simply says there are no levels equal infinity walkways."
So: panel 9 draws the full skeleton only, with a large red message across the axes; the Levels=2 count stays in the narration as advice, not drawn. A panel whose answer is "nothing" says so in words, rather than drawing a near-answer in a colour close to the real one.
Affects: `DemoScripts/script_demo_VSkel_walkway.m`, its explanation file, T006.

## D029 · 2026-12-14 11:56 ET · Sean Brennan
Release scope. Sean (11:53): "This is a good stopping location for the demos ... The goal is to finish all items now that should go into the merge such that this merge will then become the release." Then Q044 A (clickable, 11:56): "Both next release": the plotting label options (W020) and the timing demo (W025) wait for the next release.
Why (Claude's advice, accepted): W020 has four open design choices and touches library functions and their tests just after a clean full check; W025 is new work, not a fix.
So: this release is the branch as it is plus the release clean-up (explanation files, README, records); W020 and W025 start after the release.
Affects: W020, W025, the next merge request (D025 still holds until Sean says the repo is release ready).

## D030 · 2026-12-14 12:00 ET · Sean Brennan
Release details, by click (12:00): Q045 (release name): typed "VSkel_2026_12_14" (no "v"; Claude had offered VSkel_v2026_12_14). Q046 A: remove demo 7's script `DemoScripts/script_demo_VSkel_shrinkFromEdges.m` (off the menu since Q040 A; `git rm` in a commit Sean reviews at the merge) and close its test T003. Q047 A: drop "(prototype)" from README section 5's title; its Status paragraph states the limits.
So: the release history entries 2026-12-11 to 2026-12-14 are cut from `script_demo_VSkel.m` into a README "Release notes" section under the release name, one line each left in the script; README "Major release versions" lists VSkel_2026_12_14 (Sean did not change the "alpha testing" wording, so it stays).
Affects: README, `script_demo_VSkel.m`, T003, the release request.

## D031 · 2026-12-14 12:05 ET · Sean Brennan
Old files out before the release, by click: Q048 (the BreakDataIntoLaps images and the two hand sketches in `Images/`): "Sean deleted all of these now" (13 files, committed by Claude as Sean's deletion). Q049: remove the root old files (`fcn_VSkel_polytopeFindUnitDirectionVectors_OLD.m`, `script_test_fcn_VSkel_polytopeFindUnitDirectionVectors.m_OLD.m`, `vGraphAnimation.gif`), by `git rm` in a commit Sean reviews at the merge.
Affects: `Images/`, the root folder, CLAUDE.md's Layout line.

## D032 · 2026-12-14 12:12 ET · Sean Brennan
The repo is release ready. Sean (chat, 12:12), to "Is the repo release ready, so I can post the merge request?": "Yes, post it". This ends the hold of D025.
So: MRG3 for `claude/2026-12-13-VertexSkeleton-W015-weighted` (replaces MRG2 of 06:03, which was on hold); after Sean merges, Claude posts the release request for VSkel_2026_12_14 with Markdown release notes (skill git-workflow section 3 step 8).
Affects: D025 (ended), the merge, release VSkel_2026_12_14.

## D033 · 2026-12-14 13:09 ET · Sean Brennan
Hotfix release. Sean (13:08): "Once you confirm that this is the fix, let's go ahead and clean up our release next." Q052 A (clickable, 13:09): the hotfix is named VSkel_2026_12_14b (a letter for a second release on one day, as DebugTools_2026_12_12b).
So: VSkel_2026_12_14 plus `Installer/` from DebugTools_2026_12_14 (fixes B024 fault H2) and the README install fixes, on branch `claude/2026-12-14-VertexSkeleton-nextRelease` (MRG4); after Sean's merge, the release request.
Affects: B024, W027, MRG4, release VSkel_2026_12_14b.

## D034 · 2026-12-14 14:11 ET · Sean Brennan
The bush photo, an exception to the kit's license rule (skill asset-downloads: new downloads CC0 or "Free Standard" only). Sean downloaded `SingleBush.jpg` (Sonny Baccam, Unsplash) with its attribution and a screenshot of the Unsplash License page. Claude checked the screenshot: free to download, copy, modify and distribute, commercial use included, no attribution required; not allowed: selling it without significant modification, or compiling Unsplash images into a competing service. Q060 A (clickable, about 14:10): "Keep it, own folder". So the three files are in `Images/SingleBush/` with a `LICENSE.txt` in the kit's form, committed.
Also Q061 A (about 14:09): "Bugs first": fix B025 and B026 before building the timing demo, so real traced outlines work.
Affects: `Images/SingleBush/`, W025, B025, B026.

## D035 · 2026-12-14 14:32 ET · Sean Brennan
A loop that crosses or touches itself. B026's cause (Claude, 2:12 PM): a simplified outline traced from a picture crossed itself; `fcn_VSkel_polytopeCleanLoops` did not check for that, and the skeleton stopped deep inside with "NaN or Inf". Q062 A (clickable, about 2:30 PM): "Repair, with a warning": the clean-up finds such a loop (two edges that are not neighbours cross, or come within its touch tolerance), warns 'VSkel:loopSelfIntersects' naming the loop and the edges, and cleans all the loops up with polyshape, which splits the loop into simple loops.
Affects: `fcn_VSkel_polytopeCleanLoops` (new step 0b), its test script (BUG case 90001), B026, W025.

## D036 · 2026-12-14 15:43 ET · Sean Brennan
Traced outlines are smoothed before the skeleton. Found (Claude, 2:42 PM; B025 correction): the vertex skeleton gives the MITERED offset, and a very sharp inward notch of a traced outline cuts a deep wedge into the shrunk shape (polybuffer with mitered corners does the same); a robot's real clearance is the ROUNDED offset. Q063 A (clickable, answered by 3:43 PM): "Smooth before skeleton": traced outlines are prepared first (close small notches in the image, then simplify) so no inward notch is sharper than a set angle; the mitered offset of the smoothed outline is then close to the rounded one; documented as a step for users.
Affects: W025 (the real-bush example and its explanation), the README (a note on mitered offsets), B025.

## D037 · 2026-12-14 16:01 ET · Sean Brennan
The bush profile, and B025's sliver set aside. Sean (3:57 PM): "go ahead with the B025 sliver, but within a constraint that this is expected to be a fast fix. If not, please stay focused on the task: to generate a profile of a bush that we can test against ... If this can be fixed easily with smoothing and/or creating a generally well-fitted external contour, let's do that and put the fix work into a separate W item, separate from the demo work." Claude: not a fast fix, so W029. Smoothing by closing (grow by r with round corners, shrink back by r, then simplify at 2 cm), shown on the photo for r = 5, 10, 15 cm (3:59 PM). Q064 A: r = 10 cm: 56 corners, skeleton 0.6 s, sharpest notch 117 degrees, the shape at 0.1-0.3 m matching polybuffer to 1e-8 m^2. Added as the test shape 'single bush' in `fcn_VSkel_loadTestShape`.
Affects: W025, W029, `fcn_VSkel_loadTestShape`.
Confirmed 13:11 (Sean, 13:10: "We already have one user out there that has pulled the previous version, so we almost certainly should rename to a different version"; Claude: VSkel_2026_12_14b is already a new release and tag, the first stays untouched; Q053 A: "Keep VSkel_2026_12_14b").

## D038 · 2026-12-14 19:47 ET · Sean Brennan
Demo 8 is rebuilt around four questions (T009, Sean 7:23 PM: "It seems the demo needs for focus on the key comparisons, and not get sidetracked in comparisons that do not relate to usage cases (most usage cases of interest are pre-mapped and thus pre-calculatable settings)"). The four: (1) which of the skeleton (S), polybuffer (P) and the eroded image (E) agree exactly, area as the measure; (2) S against P with no pre-computing; (3) S against P with pre-computing; (4) which finds the cut where a shape splits. Q067 A (clickable, answered by 7:46 PM): "Rebuild as outlined": each question on the floor plan and the single bush, 6 panels (goal; Q1 with E's error filled in colour; Q2 bars; Q3 per cut with a pay-back line; Q4 polybuffer's search against the skeleton's event; summary table); the design written first. Q068 B: "Both, plainly named": two skeleton lines in Q3, "closed outlines (same form as polybuffer)" and "corners plus edge list (enough for collision checks)". Measured first (7:24 PM, `scratch\claudeRun_compareW025.m`): per-call medians, since a loop mean gave 8x different numbers.
Affects: W025, `DemoScripts/script_demo_VSkel_methods.m`, its explanation file, B027 (found while measuring).

## D039 · 2026-12-14 23:23 ET (answers clicked between 9:39 PM and 11:22 PM) · Sean Brennan
Demo 8's skeleton answer is one stored form, and its summary is a picture. T009b (Sean, 9:37 PM): "the skeleton calculation can always be done offline if a map is given to a robot of upcoming obstacles ... So where's the plot of the skeleton result assuming a vertex skeleton is given a-priori? ... A key advantage of the vertex skeleton is that it offers a good speed of retrieval with minimal computation and minimal data storage"; "The last summary slide would be best told visually, not with text." Measured 9:38 PM (`scratch\claudeRun_aprioriW025.m`): with each depth's loops chained once and stored, the outline at a cut is one multiply-add, 1.3-1.4 us against polybuffer's 29-60 us (21-44x, 5 shapes), same areas. Q069 A "One form: pre-chained": (S) is the stored skeleton with pre-chained outlines, shown given a priori and found-then-reused; "corners plus edge list" and "chained each cut" leave the demo (supersedes Q068 B in D038). Q070 A "Build tiles now": panel 6 becomes tiles to Sean's spec (S/P same shape; S/E not, E dropped; no pre-computing; given a priori; first split as log bars with the split shape inset), titles from the measured numbers; `fcn_VSkel_demoPanels` clears extra tile axes between steps.
Affects: W025, `DemoScripts/script_demo_VSkel_methods.m`, `Functions/fcn_VSkel_demoPanels.m` and its test script, the methods explanation file.

## D040 · 2026-12-15 00:02 ET (answers clicked about 11:59 PM-12:01 AM) · Sean Brennan
Label options for the plotting tools (W020; design file `Documentation_VertexSkeleton_labelOptions.md`, section 3). Q071 A "Both, one shared helper": `fcn_VSkel_plotVertexSkeleton` and `fcn_VSkel_animateVertexSkeleton` get the same label option names, drawn by one new function `fcn_VSkel_plotLabels` with its own test script; `plotVertexSkeleton`'s always-on vertex numbers become an option, off by default. Q073 A "Flag or structure, one option": `VertexLabels` and `EdgeLabels` are each `false` (default), `true` (default style) or a structure (Form 'subscripted' or 'plain'; Side 'outside' or 'inside'; any MATLAB text property passed through; an unknown field is an error naming it). Q072 (the cut and expansion label) not decided: Sean, "See chat. Requires discussion and possible think session."
Affects: W020, the two plotting functions and their test scripts, the new `fcn_VSkel_plotLabels`.

## D041 · 2026-12-15 00:19 ET · Sean Brennan
The cut and expansion label, and cuts outside 0 to the last event (W020; Q072 and Q074 replaced by Q075). Sean, 00:09: a field of polytopes eroded by one cut gives some objects a negative e; a field grown from seed skeletons by one e gives each object its own cut; "we need to be careful about not over-constraining the definition such that future plotting goals cannot be achieved easily." Sean, 00:18: for negative c, the original corners move by c times their unit-cut vectors, "the vertex skeleton becomes rather generic and doesn't ever change direction ... And that has to be accepted without any other general rules"; no new W-item. Measured 00:18 (`scratch\claudeRun_negativeCutW020.m`): exact against polybuffer's outward mitered offset until the first outward event (convex: never; floor plan -1.39 m; bush -0.09 m), generic after. Q075 A "Adopt; warn past first event": e = ExpansionZeroCut - c (default: the object's last event); any cut accepted (past the last event: nothing drawn, or the leftover points and segments by option; below 0: the generic outward rule, with one warning past the first outward event); CutLabel 'none'/'cut'/'expansion'/'both', CutLabelFormat 'plain'/'worded'; the animator takes FrameCuts, any vector of cuts.
Affects: W020, `fcn_VSkel_plotVertexSkeleton`, `fcn_VSkel_animateVertexSkeleton`, `fcn_VSkel_plotLabels`.

## D042 · 2026-12-15 00:50 ET (answers between about 12:20 AM and 12:48 AM) · Sean Brennan
Label documentation and style (W020), chosen from four mock-up sheets (design file section 4). Q076 A: the options are documented in each function's help text, with one line per plotter in the README's Functions list; no new file. Q077 (Sean: "Let's mock up some ideas before committing the function spec. Functions work best if design work happens first.") and Q078 were replaced after the mock-ups; Sean, 00:31: "having the edge colors match between the font and the edges themselves is really useful". Q079 A "Matched, no box": vertex labels in the skeleton's orange, edge labels in the walls' black, normal weight, no box; on dark backgrounds the user sets BackgroundColor and EdgeColor in the style structure. Q081 A (replacing Q080 after sheet 4): Side moves edge labels only; vertex labels are always outside, since inside a vertex label falls on its own skeleton path.
Affects: W020, the label options of `fcn_VSkel_plotLabels` and the two plotters.

## D043 · 2026-12-15 01:03 ET (answers about 12:56 AM and 1:03 AM) · Sean Brennan
Label numbering (W020). Q083 A: `fcn_VSkel_plotVertexSkeleton` labels the original shape only. Sean, 01:01: "Sean's original thought was option C, to label only the original, outer "source" edges/vertices ... vertices that merge from many to one. The labeling on the one that is left is the minimum number of all the contributors. Similarly, for edges, the same rule holds. For example, if vertices 1, 3, and 7 merge, the resulting merged vertex is labeled V1. And if edges 5 and 7 merge, the resulting edge retains label 5." Q084 A (replacing Q082): the animation's option `LabelTracking` = `'original'` (default; labels on the original corners and walls, held still) or `'inherit'` (labels ride on the moving shape by Sean's minimum rule; at a split both new corners keep the label; edges keep their wall's number); no 'renumber'. Matching is by position at each event, in the plotter; the skeleton finder is unchanged.
Affects: W020, `fcn_VSkel_plotLabels`, `fcn_VSkel_animateVertexSkeleton`, `fcn_VSkel_plotVertexSkeleton`.

## D044 · 2026-12-15 01:46 ET (T010 review 1:40 AM; answers about 1:45 AM) · Sean Brennan
T010 changes (W020). Sean, 01:40: "The C equals and E equals boxes should not have boundaries on their text boxes ... the CE box location can sometimes overlap vertex and edge labels; this should never happen. Suggest that the CE box be centered below the diagram in the animation. Also suggests keeping a consistent number of decimal places ... and a consistent spacing in front of the number to allow a negative sign ... The words cut and expansion should not move at all"; more typical review examples (a 7-sided random convex shape and a non-convex one of about 7 sides), since the square rooms are "likely a worst case"; numbered figures in the design file; in the two-rooms figure the skeleton lines are "a little too thick and overpowering" and the event outlines confusing. "Colors and readability are overall very good." Q085 A: `plotVertexSkeleton` keeps the outline of each piece at each event, thin, dashed and light, with a legend entry. Q086 B: a `LabelShrink` option now: corner and edge labels get smaller as the shape shrinks, never below a minimum size, off by default.
Affects: W020, `fcn_VSkel_plotLabels`, `fcn_VSkel_animateVertexSkeleton`, `fcn_VSkel_plotVertexSkeleton`, the label design file.

## D045 · 2026-12-15 02:02 ET · Sean Brennan
T010b passed (W020): "T010b passed, use 7 point minimum. Indeed, the random shapes were much easier to evaluate. The inheritance of vertices is intuitive and seems to work well." `LabelShrink=true` now means a 7-point minimum (was 5).
Affects: W020, `fcn_VSkel_plotLabels`, the label design file (Figure 10).

## D046 · 2026-12-15 02:20 ET · Sean Brennan
The work queue's goals (Q088, answered in the chat). "Let's remove G4. The 2D work that remains is extensive, and other goals (5 more) will be added soon that are intensively 2D, once G1 to G3 are done. Sean senses we are close." G1's done-when reads "every (primary) open bug": "This gives some leeway as some known bugs not be critical path." G1-G3 are no longer drafts. W005 (3D) leaves the cards for a Someday line with no goal.
Affects: `Documents/Claude/work_queue.md` (Goals, card #8 removed, W005).

## D047 · 2026-12-15 02:53 ET (message 02:38; answers about 2:52 AM) · Sean Brennan
Overnight work, unattended where possible (cards #1 and #3 to #6). Sean, 02:38: card #3 first ("this affects DebugTools and Template, and their edits might loop back and affect card #4 here"); then card #1, checking whether the sliver shows up "with magnified versions of the original polytope ... If scaling adjusted vertex skeleton is different than original, this tells us there's a numerical conditioning issue involved. If VSkel passes this scaling test, but the polybuffer does not, that points to polybuffer being numerically ill conditioned"; "collect commits into one merge that will be done tomorrow in aggregate"; "stage work hereafter in format that allows Unattended mode to the extent possible, including continuing to cards #4 to #6". Q090 A: card #4 brings every file to template v1.5, the plot-handle changes included. Q091 A: card #5 is design only, keeping today's line-segment end speed, "with additional caveat that we wish to clearly delineate specific fail cases identified in the literature, and as well general rulesets wherein fail cases would never apply. The goal is to define clear boundaries between situations that are known to always work, known to always fail, and the uncertain middle area. The highest priority of these is the definition of known-to-always-work areas, so that gating can be set in the function usage that avoids violation situations that may not yet be clear or are known failures."
Affects: cards #1, #3, #4, #5, #6 (W029, W026, W030, W017, W014); branch `claude/2026-12-15-VertexSkeleton-next`.

## D048 · 2026-12-15 04:57 ET (clickable answers 4:41-4:57 AM) · Sean Brennan
Answers to the next run's questions (`Documents/Documentation_VertexSkeleton_nextRunQuestions.md`). Recommended (A) chosen: Q095 (build the weighted gating before the design review), Q096 (fix B028), Q097 (fix B029's warning), Q098 (keep the convex-only method, README says when to use it), Q099 (fix both plotting faults as B030, B031), Q100 (leave the switched-off debug plots), Q102 (two library functions for the stored skeleton), Q104 (menu demo 9), Q105 (leave label crowding), Q107 (W012 stays Someday), Q109 (README options section), Q111 (switch to a DebugTools navigator at its release), Q112 (change request to MapGen), Q113 (the proposed order), Q116 (stop new cards at 60% weekly).
Not the recommended answer, in Sean's words:
- Q101 (3D code): "Stage into a folder explicitly named for 3D work, ensuring that the functions that are callers and dependents are noted so that changes to function IO definitions are mirrored during fixes into the 3D work where possible, so that the 3D codes are not orphaned via edits to the 2D codes".
- Q103 (fields): "(B), but highly functionalized. For example, immediate next work will perform comparisons of expansions of Vskeletons using increasingly pruned (L1 pruned, then L2 pruned, etc.) versions of an original tree, to show how removal of the different branch levels, while expanding outward by the same distance as original object, creates a secondary low-fidelity version of the same object. In other words, we want to test Vgraph as a lossy feature-compression system ... This is one of the 5 immediate next research areas we want to investigate, for example (for now, you can add this as a Someday while we clean up last items in the to-do list; goal is NOT to make the to-do list longer but to get to very solid release point)".
- Q106 (speed): "(A) but check PathClass to see if vectorized version is already in there. If we have large speed improvements here, we can pass that feature set into PathClass for ingestion elsewhere. But Sean likes the idea of cutting dependencies if unneeded. PathClass is one of the next repos that, like this one, is to get a very deep review soon."
- Q108 (fig_num): "(A), but rename the variable to remove the underscore violation of the template recommendation, e.g. figNum. Even template and debugTools are migrating to this standard, FYI."
- Q110: B, review and update the explanation files of menu demos 1-6.
Unanswered (the session was restarted to clear Claude's context, Sean 04:57: "especially given the difficulty of the weighted edges work, seems like a restart might help Claude"): Q092-Q094 (weighted gating details), Q114 (release at the end of the run), Q115 (subagents), Q117 (mid-run questions). The next session asks them again.
Affects: cards W031-W035, W017, W012, W005; the next run's plan.

## D049 · 2026-12-15 05:01 ET · Sean Brennan
Effort by cognitive load (Q119 A, "Passes; Claude switches"). Sean, 05:00: "much of the staged work is more ho-hum. An option, as well, is to separate work out by anticipated cognitive loading, so that the right types of tasks are done with the right types of settings." The next run starts at medium; Claude switches the session to high for the weighted gating (W017) and the maximum edge cut rewrite (W033), then back to medium; mechanical subagent work runs at low effort, checked by tests and diff. Sean's answer gives Claude permission to change the session's effort itself for this.
Affects: the next run (handoff), subagent briefs.

## D050 · 2026-12-15 05:14 ET (clickable answers 5:09-5:14 AM) · Sean Brennan
The seven questions left open by D048, asked again at the new session's start: all Recommended (A).
- Q092 A: nearly parallel adjacent walls of different weights: warn under 1 degree, naming the walls.
- Q093 A: holes with positive weights get their own design next, after the gating.
- Q094 A: an output field `Zone` ('works' or 'uncertain') plus a warning the first time a run enters an uncertain case.
- Q114 A: the run ends with the merge request and release notes (VSkel_2026_12_16 or the next date); Sean merges and releases.
- Q115 A: subagents for large mechanical work, checked by tests and diff.
- Q117 A: a mid-run question takes the recommended option, is recorded for the morning, and the run goes on.
- Q120 A: the merged weight of two parallel walls is an option, default the average (Sean's inheritance idea, 05:05), with 'max' and 'min', and a warning naming the walls.
Affects: card #3 W017 (gating now buildable; T011 review stays open, per Q095 A), the run's end (release), subagent use.

## D051 · 2026-12-15 08:13 ET (clickable answers about 8:12 AM) · Sean Brennan
After the merge and release of VSkel_2026_12_16 (Sean, 08:10: "Merged and released VSkel_2026_12_16"), section J of the next-run questions:
- Q121 B (not the recommended A): drop PathClass from `dependencies.json` now, not after an outside install test. (W039; Claude checks it with a fresh install here.)
- Q122 A: a new card: replace the `rank` calls in `fcn_VSkel_polytopeFindEnclosedSpheres` with a direct 2x2 determinant test against a scaled tolerance, checked against today's results on every test shape. (W038)
- Q123 A: the 3D branches of the five 2D-path functions are pulled out into `fcn_VSkel3D_*` helpers in a 3D folder, called from the 2D functions, in a later run (card W036 task 1).
Affects: `dependencies.json`, README Dependencies, CLAUDE.md Related repos; new card W038; card W036.

## D052 · 2026-12-15 08:34 ET (clickable answer between 8:18 and 8:30 AM) · Sean Brennan
Q124 B (not the recommended A): fix B032 now. With `LabelTracking='inherit'`, an edge takes the number of a wall on its line only if that wall, moved to the event, also covers part of the edge; walls on one line but in different places keep their own numbers. Among walls that do cover it, the smallest number still wins (D043). If none covers it, the old rule (smallest on the line) stays as a fallback.
Affects: `fcn_VSkel_plotLabels` and its BUG case 90001; demo 9's explanation file (panel 4 note); B032.

## D053 · 2026-12-15 09:47 ET (clickable answers between 9:30 and 9:47 AM) · Sean Brennan
A standalone VertexSkeleton (Sean, 09:26: "The idea would be to turn this into a standalone repo."). GeometryClass removed first (W040, as asked). Then, by click:
- Q125, in Sean's words: "A, but faster if possible": input checks by MATLAB `arguments` validators (with this repo's own small validators for its messages), choosing the fastest form that still checks.
- Q126 B (not the recommended A): standalone includes the demo: its own path setup and menu instead of the IVSG bootstrap, leaving the IVSG template.
- Q127 C (not the recommended A): no change requests to Templates or DebugTools about the timing.
Affects: W041 (card #9), every library function's input checks, `script_demo_VSkel.m`, `Installer/`, the style rules MUST 3 and MUST 6 for this repo (exceptions to be recorded in `Documents/Claude/style_exceptions.md`).

## D054 · 2026-12-15 09:53 ET · Sean Brennan
"Please hold merge requests until end of work today."
So: MRG8 (posted 09:49) is on hold, not waiting on Sean; today's work goes on as commits on `claude/2026-12-15-VertexSkeleton-records`; one merge request at the end of the day's work.

## D055 · 2026-12-15 09:56 ET · Sean Brennan
Supersedes D054. "On second hand, let's go ahead and merge. And that way we have a rollback point if something goes really wrong."
So: MRG8 is merged now, before the standalone build (W041), as return point R001 (skill git-workflow section 5): its message opens with the RETURN POINT line, Claude copies the files the build will change to `Project_VertexSkeleton\backups\2026_12_15_R001_standalone\`, and Sean tags the merged commit `R001-standalone`. Q128 was passed over (not answered); the build follows its recommended answer A (the pilot function shown to Sean first).

## D056 · 2026-12-15 10:47 ET (clickable answer between 10:08 and 10:47 AM) · Sean Brennan
Q129 A, after the pilot (`fcn_VSkel_checkInput`, `fcn_VSkel_polytopeCentroidAndArea`): convert the other functions the same way, one at a time with each test script, then the demo (standalone plan steps 5-8); the third exception row (checkInput has no FigNum or debug block) is approved.

## D057 · 2026-12-15 11:03 ET · Sean Brennan
"Please add back the dependencies.json, even if empty, as it prevents the repo from being flagged for re-scan. There's another crawler agent on the PC that looks for that."
So: `dependencies.json` stays at the repo root as `[]`, never deleted (CLAUDE.md, Layout). Also in the same message: card #1 (W028, T007, B024) "was completed and passed last night, on another computer (the one that had the bug originally)."

## D058 · 2026-12-15 11:15 ET (clickable answers between 11:03 and 11:14 AM) · Sean Brennan
Card review (Sean, 11:02: "I want to close out soon with clear items"):
- Q130 A: card W017 closes as done for the gating and parallel walls; holes get a new Someday card (W042); T011 stays as a test.
- Q131 A: card W012 (clean-up without polyshape) closes, not done; Sean, 11:02: "fixing with speed-up work seems like poor use of time". Reopen only if a profile shows the clean-up matters.
- Q132: "Please post cards first, then we can reorder. Hard to understand decision without cards." The cards are posted in Claude's proposed order; the order waits on Sean.
- Card W026 (navigator to DebugTools) moved down (Sean, 11:02: "Card #2 is not 2nd priority now").

## D059 · 2026-12-15 11:21 ET (clickable answers between 11:17 and 11:21 AM) · Sean Brennan
- Q132 A: the cards keep the order posted at 11:15 (#1 W041, #2 W034, #3 W038, #4 W036, #5 W026, #6 W035, #7 W042).
- Q133, in Sean's words: "Hold until we finish up few more remaining items. Release is planned after that." So: no merge request for the standalone branch yet; the remaining items go on as commits on `claude/2026-12-15-VertexSkeleton-standalone`; then one merge request and the release.

## D060 · 2026-12-15 11:34 ET (message 11:29; clickable answers between 11:29 and 11:33 AM) · Sean Brennan
Second card review. Sean, 11:29: "The goal of this code set is not to help 3D code, nor to expect help from 3D code. Any 3D codes in this repo should be intentionally set aside with the intent to create a new repo later. So the terminology here as referring these as helper functions is very confusing to Sean." By click:
- Q134 B (not the recommended A): cut the 3D code out of the 2D functions now, before the release; the 2D functions refuse 3-column input. Supersedes Q123 A (helpers), D051.
- Q138 A: the cut code is kept in `Archive3D/` in this repo, never on the path: whole copies of today's files and their 3D tests, with a README.
- Q135 B (not the recommended A): card W038 (faster EnclosedSpheres) now, before the release, after the 3D cut.
- Q136, in Sean's words: "B, but as Someday item. (Sean's goal is to have his PhD student work on this, to practice working with an agent. This would be done after release)". Demo 9 itself: "Demo 9 is fine and does require a little bit of polish, but Sean doesn't want this to affect deployment" (T012 passed).
- Q137, in Sean's words: "A. But - please update the cards before any work. Sean uses an external viewer to track these, so unless the changes are written, Sean cannot see them." Order: #1 W041, #2 W043, #3 W038, #4 W034, #5 W026, #6 W035, #7 W042.
- Card W026: "out of our hands, and it will probably end up in templates as one of its work items here soon."

## D061 · 2026-12-15 12:41 ET · Sean Brennan
"Let's prep for shutdown so that the student's work doesn't cause merge conflicts with mine. Please let Sean know when handoff is ready."
So: every branch of Claude's is merged before the student starts (the last one, `claude/2026-12-15-VertexSkeleton-records2`, as MRG10); the student branches from that `main`; card #1 (demo 9 polish) names the only files the student's work touches; Claude starts no work in this repo while the student's branch is open, unless Sean says so.

## D062 · 2026-12-16 05:22 ET (messages 04:56-05:20; clickable answers 05:04 and 05:21) · Sean Brennan
Transfer test and the unattended queue for 2026-12-16. Sean, 04:56: "Let's resume in normal file writing as Claude needs ... Our goal is to queue up a list of unattended items to work on now while Sean rests." (GitHub showed no student branch open after `git fetch --prune`, so D061's hold does not block this work; card W034's files stay untouched.)
- Q139 (multi-select): A records tidy, B explain the test and demo warnings, D card W042 design draft, and in Sean's words: "Card 3 design, and if time permits, an implementation." Not chosen: C (speed on traced shapes) as an implementation task.
- Sean, 05:19, research items (new cards W045-W050, his words kept in each card): a review of the speed references found earlier ("Before we spend a lot of time quite possibly reinventing all of that past work ... This is medium to low priority because the repo currently works very well"); pruned skeletons expanded back to the original cut as lower-order shapes for distant objects, with pixel differences as a traced cutout (not a sign) moves away from a camera; locality of skeleton changes ("Can we a priori predict where the neighbors are?"); reflex-vertex lines as cuts into convex pieces, and gluing the convex skeletons; vertex skeletons with potential fields (literature, like Voronoi plus potential fields, "perhaps use the hallways"); the last surviving edge as the major axis of the object's own bounding box.
- Q140 A: Claude draws the complex outlines (horse, pedestrian, tree) as coordinate lists; nothing downloaded.
- Q141 A: literature by WebSearch snippets only (pre-approved) plus the README's references; papers needing a full read are listed for an attended session.
- Q142 A: order quick to deep: records tidy, warnings, last-edge bounding box, pruning study with the card W035 design (code if time), reflex-line decomposition, locality, card W042 design, potential-field literature, speed literature. The cards are ranked in this order.
- Affects: work_queue.md cards; branch `claude/2026-12-16-VertexSkeleton-research`. Draft goal G5 (draft) added for the research cards (G4 was the removed 3D goal; not reused); Q143 asks Sean to confirm it.

## D063 · 2026-12-16 22:03 ET (clickable answer 22:02) · Sean Brennan
Q156 A, "Yes, new card": this repo takes back Templates' v1.6 demo navigator and figure menu (release Templates_2026_12_16), copied and renamed `fcn_VSkel_*`, replacing `fcn_VSkel_demoPanels`'s current code and the Command Window menu of `script_demo_VSkel.m`. ← Q156. Affects: new card W051 (#3); demo 9's polish card moves to #4.

## D064 · 2026-12-16 22:06 ET (clickable answers 22:05) · Sean Brennan
Card W051's plan: Q157 A, the new navigator's test script is Templates' renamed, plus any case of this repo's old test script that Templates' lacks; Q158 B, the scripted-menu variable is renamed `MATLABFLAG_VSKEL_DEMO_MENU_RESPONSES`, as in Templates' main demo (CLAUDE.md and Claude's check script follow); Q159 A, Claude builds it now, unattended, and the on-screen look of the menu and demos becomes a T-step for Sean. ← Q157, Q158, Q159. Affects: card W051; `script_demo_VSkel.m`; CLAUDE.md's Commands line.

## D065 · 2026-12-16 23:37 ET (clickable answer between 11:27 and 11:37 PM) · Sean Brennan
Q147 A: the fields' two alignments are named `Alignment='cut'` (one cut for all) and `Alignment='expansion'` (one e for all), default 'cut'. ← Q147. Affects: card #1 (W035), `fcn_VSkel_fieldAtValue`.

## D066 · 2026-12-16 23:37 ET (clickable answer between 11:27 and 11:37 PM) · Sean Brennan
Q149, in Sean's words: "Allow all options with a flag input, and default is A". So members that grow into each other may overlap (A: the default, with an optional output of which members touch), merge into one shape with its skeleton found anew (B), or stop where they first touch (C), chosen by one Name=Value option. Q148 was not answered: "Not enough context in this question for Sean to answer. He needs more understanding than given. Images would help, especially if given in the chat interface." Claude's picture check (`Project_VertexSkeleton\scratch\claudeRun_cornersQ148.m`) found the question's premise wrong (with nothing pruned, the circle rebuild equals the full member), so Q148 is withdrawn and asked again, with the picture, as Q162. ← Q148, Q149. Affects: card #1 (W035), `fcn_VSkel_fieldAtValue`; the fields design's section 4.

## D067 · 2026-12-17 00:07 ET (message 00:07; Q163 clicked just before) · Sean Brennan
Pruning is not part of the field functions. Sean: "The comment about pruning was put into the wrong context. It was put within notes about the 'field' function, but was meant for a set of tests to perform (not function specifications), separately, on the individual VSkel polytope function AFTER an expansion function was built, to see how pruning affects similarity between the resulting objects." His meaning of pruning: "allowing expansion of a VSkel diagram, not using the original diagram, but using a diagram whose outermost branches have been trimmed by N levels"; expansion of the pruned tree matches the original up to the pruned levels, then "must predict vertex motion using projections of VST2's vertex unit vectors (in the negative direction)", and "VST2 is still a sharp-edged polytope". Pruning by significance and the circle rebuild (W046) were "not meant for the field level expansion". So Q162 (round corners of circle-rebuilt members) is withdrawn: it no longer applies. Q163 A: Claude may edit the fields design file (DONE EDITING). ← Q162, Q163. Affects: the fields design (section 4 and the `Representation`/`Tau` options to come out); a later test set on single-polytope expansion.

## D068 · 2026-12-17 00:09 ET (clickable answer between 12:07 and 12:09 AM) · Sean Brennan
Q164 A: pruning by N levels is by depth stage. Level N = every vertex path traced during depth N (between events N-1 and N); pruning N levels removes depths 1..N, so the pruned tree's outermost shape is the shape at `cut_distance(N+1)`, grown outward past it by moving its vertices backwards along their own unit-cut vectors (sharp corners). Not the dead-end graph rule of `fcn_VSkel_pruneVertexSkeleton`'s `Levels`. ← Q164. Affects: the later pruning test set on single-polytope expansion (card #1 follow-up).

## D069 · 2026-12-17 01:06 ET (clickable answers between 12:44 and 1:05 AM, before Sean left) · Sean Brennan
Card #1 (fields), the rest of its plan, and how it is merged. Sean, 00:43: "Let's merge by card, not by substeps in the card" (L007; MRG15 withdrawn, branch `claude/2026-12-17-VertexSkeleton-fields` stays open for the whole card).
- Q165 A: Claude finishes card #1 unattended (step 2 animateField, step 3 Contact options, step 4 single-shape expansion and the depth-pruning test set with a results file, step 5 a menu demo), one merge request at the end.
- Q166 C: both merge kinds, as options: 'merge' = the union of the touching members' outlines at each value (each still on its own skeleton); 'mergeSkeleton' = at first touch the union becomes a new shape with its own skeleton, and growth continues from it.
- Q167, in Sean's words: "Whole field stops growing" (Contact='stop': at the first touch anywhere, every member freezes at that value).
- Q168 A: a new function for one shape, `fcn_VSkel_shapeAtExpansion` (with `PruneLevels=N`, D068's rule).
- Q169 A: animateField's FieldLabels default 'none'.
- Q170: "A and C. Let's review these before you get started"; after the picture (`Project_VertexSkeleton\scratch\fieldShapesQ170.png`), Q173: all three kinds: test shapes (bush, showcase floor plan, L unequal widths, square), Claude's drawn shapes (pedestrian, horse, tree, cyclist, dog; they move into the repo), and simple shapes for exact checks.
- Q171 A: a new menu demo for fields; its look becomes a T-step.
- Q172 A: the study scripts move into a `Studies/` folder in the repo (not on the path).
- Q174 A: a member grown past its first outward event stops growing there (drawn at the event, one warning), in fieldAtValue and the animation.
- Q175 B: the demo and animation tests grow past the originals, e up to 1.3 times the largest final cut (with Q174 A, members cap at their own first outward event).
← Q165-Q175. Affects: card #1 (W035) steps 2-5; `fcn_VSkel_fieldAtValue` (Contact options, the cap); new `fcn_VSkel_animateField`, `fcn_VSkel_shapeAtExpansion`, a menu demo, `Studies/`.

## D070 · 2026-12-17 01:06 ET (clickable answers between 12:50 and 1:05 AM) · Sean Brennan
Older questions asked again with their own options:
- Q143: B (reword), with no wording given yet: G5 stays as drafted until Sean gives the words.
- Q144 C: quiet the head-on squeeze warning in the test scripts' DEMO cases; keep it printing in menu demo 6.
- Q145 A: a new output with the true clearance, min(cut, distance to the outline), and `fcn_VSkel_pruneVertexSkeleton`'s header corrected (B034).
- Q146: "Sean doesn't understand the question as the 'significance' in this form is unclear." Parked: the fields do not use it (D067); Claude adds a plain explanation with a picture to `Documents/Documentation_VertexSkeleton_research_pruning.md` before asking again.
- Q150 A: a scratch study clipping each convex piece also by the neighbours' moved walls.
- Q151 A: prototype the local update in a scratch study, with larger edits.
- Q154, in Sean's words: "A, but B must happen as well" (the warehouse potential-field study after B034 is fixed, and an attended read of the listed papers).
- Q155 B: the reflex-corner split and the event queue together, as one card.
← Q143-Q146, Q150, Q151, Q154, Q155. Affects: new cards #4-#9; B034; G5.

## D071 · 2026-12-26 (clickable answers between 12:18 and 12:22 AM) · Sean Brennan
On REQ_MapGenClassLibrary_W024:
- Q177 A: the endless loop and the turned right angles are the next card, ahead of the old cards #4-#9; the cause is fixed, not only stopped with an error.
- Q178 A: a shape that ends as a line segment keeps shrinking to the segment's middle, so the last depth of both skeleton functions stays as it is; the depth at which the shape goes flat becomes an output of its own, with the true clearance (W052).
← Q177, Q178. Affects: card #4 (W058), card #5 (W052), B037, B038.

## D073 · 2026-12-26 01:34 ET · Sean Brennan
*(D072 is skipped: menu demo 9's explanation already names a D072, Q185 and T015 that this file does not have.)*
In answer to Q186 (what goes into the next release), Q187 (is demo 9's polish finished) and Q176, in Sean's words: "Let's close these out, plus the quick ones, before next merge and then release."
- Card #3: "pass - the student's fix was good."
- Card #1, demo 10 (T014): the skeletons shown in every panel as very light gray lines, with darker outlines; the reason some shapes stop growing in panels 3 and 4 was "very confusing"; panel 6 must show the skeleton before and after the pruning, before Sean can pass or fail it.
- The quick ones, as listed in the question: the true clearance and the flat cut (W052), the quiet head-on warning (W053), and Q176 with its recommended answer, A (one shared rule). The large cards (weighted holes, the speed-up, the three studies) wait until after this release (Q186 A as Claude reads it).
← Q176, Q186, Q187, T014. Affects: W034, W035, W052, W053, B034, B036.

## D074 · 2026-12-26 (clickable answers shortly after 2:59 AM; Sean's review 2:55 AM) · Sean Brennan
After his second look at demo 10 (T014b: "Demo 10 needs work").
- **What pruning N levels means,** in Sean's words: "an N=1 prune should prune ALL branches of the vertex skeleton that go from a vertex to a junction." This replaces D068 (Q164 A, levels as stretches of cut), which Claude had offered and recorded.
- **Growing a shape,** in Sean's words: "this 'shrinkage' of the open space around the horse is EXACTLY the expansion of the horse itself into open space, as long as the 'surrounding box' boundary is very far from the horse itself."
- Q189 A: shapes in fields and demo 10 grow by the open-space skeleton, in this release; no shape stops. This replaces Q174 A (D069).
- Q190 A: the end of a pruned twig is closed by a flat wall, as far out as the walls beside the last junction are.
← Q188 (answered by the review), Q189, Q190. Affects: W035; `fcn_VSkel_openSpaceSkeleton`, `fcn_VSkel_shapeFromPrunedSkeleton`, the field functions, `fcn_VSkel_shapeAtExpansion` (`PruneDepths`), menu demo 10.

## D075 · 2026-12-26 03:42 ET · Sean Brennan
Demo 10's last panel, in Sean's words (03:38): "a visual summary of the main points made in the demo, not a text listing ... using subplots so show the 'proof' of the key points. Save the text for printing out to the MATLAB console after the demo is over, to point the user to where they can find the commands". Shown the picture (03:42): "I think the panel looks good, even the 'meet' one! Approve."
- T014c closed as passed (Claude's reading: the summary was the only point raised in the third look).
← Q191 (answered by the review), T014c. Affects: W035, menu demo 10.

## D076 · 2026-12-26 04:26 ET · Sean Brennan
In answer to Q192 (build weighted holes with each hole as its own growing loop, joined at first contact; Sean's idea of 04:01), in Sean's words: "Update section 6 and build it. Run both in the background as a separate process. In the foreground, please do Card #2, starting with a short plan. Do unattended parts of Cards #3, 4, and 5 in background processes."
- Q152 and Q153 go ahead on their recommended answers (A and A), which Claude had named in the message Sean answered; he did not click them.
← Q192. Affects: W042, W054, W055, W056, W057.

## D077 · 2026-12-26 04:35 ET · Sean Brennan
Q206 B: "All three steps" of the skeleton's speed-up (section 3a of `Documents/Documentation_VertexSkeleton_research_speed.md`): Claude had recommended steps 1 and 2 only.
← Q206. Affects: W054; `fcn_VSkel_findCornerWallHits`, `fcn_VSkel_polytopeFindEnclosedSpheres`, `fcn_VSkel_polytopeFindVertexSkeleton`, `fcn_VSkel_polytopeMergeIntersectingVertices`.

## D078 · 2026-12-26 05:26 ET · Sean Brennan
Q200 A, "After card #2" (given in card W056's session, recorded there in commit ff062b8): the local skeleton update is built into the library, as a growing region, after the speed-up (W054, which is now built).
← Q200. Affects: W056.

## D079 · 2026-12-26 05:20 ET · Sean Brennan
Q197 "A and B" (given in card W055's session, which reported it and recorded it in section 6.8 of the convex-pieces document, commit c94944e): the study's event finder checks the speed-up from outside, and "the shape at one cut, with no skeleton" becomes a library function, `fcn_VSkel_shapeAtCutDirect`. That session did both on its branch.
← Q197. Affects: W054, W055.

## D080 · 2026-12-26 05:25 ET · Sean Brennan
Q203 A (given in card W057's session, which reported it at 05:38): the route along the hallways for a round robot becomes a library function, `fcn_VSkel_findHallwayRoute`; and the study's results become menu demo 11. That session built both.
← Q203. Affects: W057.

## D081 · 2026-12-26 05:54 ET · Sean Brennan
"Yes, do both", to: combine the four card branches into one and fix B043 there. Claude copied the finished files from each branch's own folder, since `git merge` is not allowed to Claude here; the four branches stay as they are.
← Affects: W042, W055, W056, W057, B043.

## D082 · 2026-12-26 06:12 ET · Sean Brennan
"Yes, go on", to: fix the three remaining known bugs (B044, B039, B042, in that order) on the combined branch.
← Affects: B039, B042, B044, W042.

## D083 · 2026-12-26 11:38 ET · Sean Brennan
"Yes, fix B045", to: work on the rare leftover of B039 before the next release.
← Affects: B045 (closed), B046 (what is left).

## D084 · 2026-12-26 12:42 to 12:49 ET · Sean Brennan
- 12:42 and 12:46, B046: catch the bug where it shows, change the shape and redo the calculation; then "Build the retry". Sean proposed scaling up by 1,000; a test showed that it cured none of 44 rooms and that moving the corners by 1e-9 of the size cured all, and that is what was built.
- 12:47: "for sub-sessions that have working and approved demos into the menu system, let's close these out. For those that do not have demos yet, let's stage that work and get this done, namely the creation of demos so that their work is exposed clearly for users in the future."
- 12:49: the weighted walls with holes (T016) and the potential-field work (T017) "both pass and look good. So those cards (and sub-sessions) can close out."
← Affects: B046, W042, W057 (closed), W060, W061 (menu demos 12 and 13).

## D087 · 2026-12-26 20:34 and 20:41 ET · Sean Brennan
- 20:34: "Yes, study it", to: study combining the convex pieces' own skeletons (W065).
- 20:41: "Demos 11 to 14 all pass." Closes T018b, T019b, T020, T021b, and with them the sub-sessions convex-pieces and local-update (D084). The release that waited for them (Q208 B) can go ahead.
Affects: W060 to W066.

## D086 · 2026-12-26 18:49 and 18:53 ET · Sean Brennan
Menu demos 11 to 14: "Need work". What is asked for is in menu demo 13: "it would be good to show the vertex skeleton of the subsequent convex polytopes after the cuts are made", to show "how much of the original vertex skeleton matches", above all in panel 4, to compare the ways of cutting. The aim: "calculate vertex skeletons of non-convex objects by somehow combining the skeletons of the convex constituents. That work remains, but this demo might guide us to a solution." Nothing was said about demos 11, 12 and 14; their tests stay open. Affects T021 (now T021b), W064, W065.

## D085 · 2026-12-26 15:37 to about 15:42 ET · Sean Brennan
After looking at menu demos 12 and 13 (T018, T019: neither passes yet), a new order for the last demos, so that each prepares the next:
- 11 scaling (new): how the skeleton's time grows with corners and convexity, five panels: measured, predicted from the code, 5 to 10 random convex shapes against the prediction, convex against non-convex, summary.
- 12 locality: the old demo 13, with a long map of rooms and hallways ("Dungeons and Dragons"), and "whether we can *predict* the extent(s) of change of the skeleton, given the type and location of a geometric change".
- 13 convex pieces (new): inward corners give natural cuts; only the skeleton's first step is needed; several cuts are possible; a complicated shape; then whether time is saved.
- 14 the old demo 12 (the direct cut), which "requires a demo to exist beforehand that focuses primarily on the decomposition".
- 15 potential fields (the old 11), moved to the end by Claude, not asked for by Sean.
- All demos: "avoid dotted lines" (L009). In the locality demo: "the cut be red or reddish", "the modified branches of the skeleton be blue", and "in light grey, the original vertex skeleton alongside the changes".

Answers:
- Q207 A: simple shapes first, then the fix for the horse; "but let's code the fix within a function call also. Namely, we want a function that does this decomposition automatically for the user. If necessary, expose input options to the function to allow different cut / glue types that yield different convex obstacle representations (all would be valid) for the same non-convex input polytope. As well, this function might also benefit from a helper function that does the skeleton calculation ONLY on the first step, so that this process is fast."
- Q208 B: the next release waits for these demos; one merge holds everything.
- Q209 A: the map is generated from a seed and a number of rooms.
← Q207, Q208, Q209. Affects: W060, W061, W062, W063, W064.

## D088 · 2026-12-26 21:55 to about 21:59 ET · Sean Brennan
- 21:55: "Let's close out Card #1" (W067, the clean-up of stale notes, questions and pictures).
- Q216 A (by click): remove all 16 demo pictures that nothing shows. It replaced Q215, whose list held 13; Claude found 3 more in the check before removing them.
← Q215, Q216. Affects: W067; `Images/`.

## D089 · 2026-12-26 22:09 to about 22:18 ET · Sean Brennan
The next release, and the small open items.
- Q218, picked on the card before a chat message closed it: the outward growth fix, the small code fixes, the newer demo navigator. The long-map measurement was not picked there, but came in with Q220 A.
- Q220 A (by click): two sessions now (cards #1 and #2 together; card #4), and card #3's timing last, so that it runs alone.
- Q219 (when to release) was not answered; Claude goes by its recommendation, one release when the cards are done.
- T022: "let's test it on a hidden session here. It's highly unlikely to fail on another machine if it works on this one."
- T011: "Sean already read T011". Closed; no changes asked for.
- Q214 B: the student has no unpushed work; the names Q185, D072 and T015 come out of demo 9's explanation.
- Q213: "None, because the folder references are only for data collection by another agent to test how kit installs are working in different situations. There's no need for agents to see these results, and as well, we don't want agents changing behaviors because they have seen the results." So Claude reads neither `Metrics\` nor `Project_Kit\` nor `.claude\` (beyond what the kit itself allows).
← Q213, Q214, Q217, Q218, Q219, Q220, T011, T022. Affects: W068 to W071; `Documents/TransferErrors.md` (TE6).

## D090 · 2026-12-26 23:18 ET · Sean Brennan
Q221: "Yes, join them": the branches `claude/outward-growth-c99c0b` (cards #1 and #2) and `claude/demo-navigator-d00d06` (card #4) go into the records branch. Claude copied the finished files, as in D081, since `git merge` is not allowed to Claude here.
← Q221. Affects: W069, W070, W071.

## D091 · 2026-12-27 00:46 ET · Sean Brennan
Q222: "Build it now" (the faster skeleton for long maps, converted to the depth-by-depth form), followed at once by context on what it is for:
- "Some of the polytopes that Sean works with have very large numbers of vertices, 100,000+ in some cases."
- "A good example of this is a polytope definition of a tree or bush that a robot is encountering that includes, quite literally, the outlines of every leaf and twig. Of course, this resolution is almost NEVER needed for the robot, but it brings a very large question of deciding beforehand or even in the field how to compress this vertex representation very quickly into simplified forms that are useful to the robot. And generally useful means identifying how far inward an outline can be pressed such that the robot can squeeze through obstacles".
- "The ideas of the vertex skeleton are simple enough that they allow this data compression to reside, intrinsically, within the "branch depth" of the skeleton - and for natural objects such as trees/bushes - the location of the skeleton itself is, generally, a good estimate of the location of true branches."
- "the number of 600 as corners is, in Sean's view, still an "easy" problem, and to encourage us to "think big", including how to, for example, ONLY process regions of large polytope boundaries such that we are always ONLY doing local (not global) vertex skeleton calculations."
Claude measured before building (W072) and asks again, since the conversion cannot serve that size (Q223). Nothing is built yet.
← Q222. Affects: W068, W072, W056, Q146 (pruning), G5.

## D092 · 2026-12-27 00:53 to about 1:00 ET · Sean Brennan
- 00:53, why to build it now: "the context of the idea is fresh right now. And that won't be true again possibly for a long time."
- Q224 A (two layers, in this release), with this context: "Sean regularly works in warehouse robotics, and it is often true where there are situations where small changes are usually highly localized (doors closed, a pallet moved into a path somewhere, etc.) ... there will be many use cases where hundreds to a few thousand vertices are more than enough for real-world project cases."
- For later (W073): "tools that fix/prune the original polytope definition to reduce vertex counts, round sharp cuts, etc. We've already implicitly done this with the bushes, for example."
← Q223, Q224. Affects: W068 (built), W072, W073, W056 (local changes are the usual case in a warehouse).

## D093 · 2026-12-27 01:26 and 01:27 ET · Sean Brennan
- "T023 passes. 1. Yes, 2. Yes": the grown horse reads as the same horse, and it is clear why V₂ and V₈ sit in the middle of the long walls.
- "T024: looks right, and good placement": the new demo menu and player.
So nothing holds the release VSkel_2026_12_27.
← T023, T024. Affects: W068 to W071.
