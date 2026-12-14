# Handoff — 2026-12-14 10:13 ET
Was doing: W021-W024, the six menu demos rebuilt as panels (`fcn_VSkel_demoPanels`) in one style; state: BUILT, checked (full check 10:06-10:17: 603 pass / 0 fail / 0 warnings, every demo runs, 450 random shapes 0 errors), committed 3435c12 and pushed; waiting for Sean's look (T005b, T006).
Since the last handoff (05:59): W019 committed (3b05c80); T004 by Sean 06:41 gave W020-W025 (D025 no merge requests until release ready; D026 style); the navigator and the demo 3 pilot (75b35c5); T005 by Sean 09:42: approved with four refinements (D027: slower/faster buttons, large red loop arrows, collapsed lines and points as thick as the walls that made them, pauses about 2/3), built and pushed (6fe4126). Then plan step 3 of `Documents/Documentation_VertexSkeleton_demoPanels.md`: demos 1, 2, 4, 5, 6 rebuilt; demo 1 gained panel 9 (`fcn_VSkel_polytopeShrinkFromEdges`, Q040 A) and demo 7 left the menu (its script kept: removing a file is Sean's call); demo 5 has Sean's three labelled cases (W022) with two new test shapes in `fcn_VSkel_loadTestShape` ('warehouse with perimeter pillars', 'showcase floor plan with loop'); demo 6 has thick weight-coloured walls and the dashed gray all-weights-1 skeleton (W023); the six explanation files cite panels and steps, with 17 pictures in `Images/`.
Branch: `claude/2026-12-13-VertexSkeleton-W015-weighted` (holds W015-W024). NO merge request until Sean says the repo is release ready (D025).
Files touched (uncommitted): none (3435c12: the five demos, `fcn_VSkel_loadTestShape.m`, `script_demo_VSkel.m`, six explanation files, the demoPanels design, 17 pictures).
Running now: nothing.
Checked so far: all six demos in menu order in one MATLAB, 0 errors, 0 warnings (10:12, `scratch\demosW019.txt`); numbers match the first version (convex 9e-16 m; hand cuts within 6e-17 and 4e-16 m; weighted 3.75 m and 2.25 m lines); navigator test script 26 pass; Code Analyzer clean on every changed file.
Next step: Sean's T005b/T006; then W025 (timing demo), W020 (label options, Sean's words in `Documents/Documentation_VertexSkeleton_labelOptions.md`), and offering the navigator to DebugTools/Templates (Q041 A).
Open questions: none.
Waiting on the user: T005b (demo 3's four refinements), T006 (the five rebuilt demos), T003, Sean's word that the repo is release ready (D025), Sean's own task (the Laps images in Images/).
Usage rule L001 (Sean, 2026-12-13): hold all work when the weekly usage passes 95%. Weekly usage 5% at 10:06.
How to check the code again: `scratch\claudeRun_finalCheckW008.m` (all tests with warnings counted, every demo, 450 random shapes); `scratch\claudeRun_demosW019.m` (the menu demos in one MATLAB, with their narration and pictures; EDIT HERE `demoNames` and `snapshots` lists at its top); `scratch\claudeRun_copyImagesW019.m` (copies the cited pictures into `Images/`, skipping unchanged ones).
Gotchas found this session:
- Demos run in the shared base workspace: a structure one demo leaves (`shapeData`, `thisShape`) broke the next demo's field assignment. Each demo now starts its structures fresh (`x = struct();`), and the check runs all six in one MATLAB. A bare `tic` there resets the user's own timer: use `timerHandle = tic; toc(timerHandle)`.
- The first call of a function in a MATLAB session also loads it: demo 1 times a second call of the skeleton (0.31 s first call against 0.05-0.08 s).
- `fcn_VSkel_polytopeShrinkFromEdges` needs a polytope with every field filled: call `fcn_VSkel_fillPolytopeFieldsFromVertices` first.
- MATLAB file writes from a running `matlab -batch` appear only when the file is closed, so a log cannot be read part way.
- `exportgraphics` leaves out buttons (uicontrols) with a warning; text boxes (annotations) are kept, which is why the navigator writes its count there.
- A long multi-line axes title wider than the axes runs into the top tick label: the navigator uses full-width text boxes instead.
- Earlier ones (2026-12-13): Markdown links in the chat did not open for Sean (use the Files pane or SendUserFile); `cla` leaves lines with hidden handles (use `delete(allchild(ax))`); two hidden MATLAB runs of the same tests at once can collide on GIFs in tempdir.
Commit message ready: none pending (the last two were used for 3435c12 and the records commit after it).
Context not carried over: none
