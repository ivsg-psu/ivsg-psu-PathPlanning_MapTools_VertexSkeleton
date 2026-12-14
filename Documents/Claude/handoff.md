# Handoff — 2026-12-14 13:14 ET
Was doing: releases, done. VSkel_2026_12_14 (MRG3, merged as 8d2b582 #2) and hotfix VSkel_2026_12_14b (MRG4, merged as 21a5ed7 #3) are both released by Sean; tag VSkel_2026_12_14b checked on origin at 13:14. The day's work in them: W015-W019, W021-W024 (six menu demos as panels with `fcn_VSkel_demoPanels`, their explanation files, the weighted skeleton, pruning), the release clean-up (D029-D031), and the B024 install fix.
Branch now: `claude/2026-12-14-VertexSkeleton-W025-timing` (from origin/main 21a5ed7). Old branches deleted by Sean.
Files touched (uncommitted): `Documents/Claude/work_queue.md`, this file (records after the hotfix release).
Running now: nothing.
Next step: W025, the timing demo (Sean, 2026-12-14 06:49: show what pre-computing the skeleton buys, in wall time): write its design first in `Documents/Documentation_VertexSkeleton_timingDemo.md` (from the template), with Sean's words, a proposed shape (complex: the warehouse or a large random shape), what is timed (the skeleton once, then N cuts by reuse, against re-eroding by `polybuffer` or an image per cut), and the figure; questions to Sean as numbered clickable Qs. Then W020 (label options, Sean's words in `Documents/Documentation_VertexSkeleton_labelOptions.md`, four questions to answer first) and W026 (offer the navigator to DebugTools/Templates, Q041 A).
Open questions: none.
Waiting on the user: T007 (on the outside computer: the released fix, `script_demo_VSkel` run twice); Sean's go for the Templates session (W028, bootstrap v1.5: path checks before the install, and a found Utilities DebugTools used only if it holds the installer).
B024 (open): fault H2 (installer and a hyphen in the folder name) fixed by DebugTools_2026_12_14, taken into VSkel_2026_12_14b; tested here on a fresh hyphen-named copy, run twice. Left: fault H1 and the late path checks (Templates W028), and the live check on Sean's outside computer (T007).
Usage rule L001 (Sean, 2026-12-13): hold all work when the weekly usage passes 95%. Weekly usage 5% at 10:06.
How to check the code again: `scratch\claudeRun_finalCheckW008.m` (all tests with warnings counted, every demo, 450 random shapes); `scratch\claudeRun_demosW019.m` (the menu demos in one MATLAB, narration and pictures; EDIT HERE `demoNames` and `snapshots`); `scratch\claudeRun_copyImagesW019.m` (copies the cited pictures into `Images/`, skipping unchanged ones); `scratch\claudeRun_reproB024*.m` (install tests on copies of the repo: an old Utilities DebugTools; a hyphen-named folder; the patch test; the release test, run twice).
Gotchas found this session:
- A fresh clone lands in a folder named after the GitHub repo (`ivsg-psu-...`, with hyphens); this computer's folder has none, so install problems with such names never show here. Test install changes on a copy in a hyphen-named folder, with no Utilities, and run it twice (first install, then the installed DebugTools).
- The installer replaces its own `Installer/` copy from the installed DebugTools on each run, and the bootstrap prefers a Utilities DebugTools: a local patch to the installer cannot hold; the fix must come in a DebugTools release.
- Demos run in the shared base workspace: a structure one demo leaves (`shapeData`, `thisShape`) broke the next; each demo starts its structures fresh, and the check runs all six in menu order in one MATLAB. A bare `tic` there resets the user's own timer: use `timerHandle = tic; toc(timerHandle)`.
- The first call of a function in a MATLAB session also loads it: time a second call.
- `fcn_VSkel_polytopeShrinkFromEdges` needs a polytope with every field filled: call `fcn_VSkel_fillPolytopeFieldsFromVertices` first.
- `exportgraphics` leaves out buttons (uicontrols) with a warning; text boxes (annotations) are kept.
- Earlier: `cla` leaves lines with hidden handles (use `delete(allchild(ax))`); two hidden MATLAB runs of the same tests at once can collide on GIFs in tempdir; MATLAB file writes from `matlab -batch` appear only when the file is closed.
Commit message ready: none pending (the records above go into this branch's first commit).
Context not carried over: none
