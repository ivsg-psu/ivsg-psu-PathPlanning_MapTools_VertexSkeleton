# Handoff — 2026-12-15 02:28 ET
Was doing: release VSkel_2026_12_15, done. MRG5 merged as 6896adb (#4) and released by Sean; tag checked on origin at 02:28. In it: W025 (menu demos 7 and 8, timing), W020 (plot labels: `fcn_VSkel_plotLabels`, `fcn_VSkel_polytopeFirstOutwardCut`, the animation's FrameCuts and label options, `plotVertexSkeleton` labels), bootstrap v1.5 (W028), B026, and the work queue moved to cards (kit cards.md §4).
Branch now: `claude/2026-12-15-VertexSkeleton-next` (from origin/main 6896adb), holding only these records. The old branch was deleted by Sean at the merge.
Files touched (uncommitted): `Documents/Claude/work_queue.md` (card #2 can start; the release under Done), this file.
Running now: nothing.
Next step: card #1 in `Documents/Claude/work_queue.md` (W029, the sliver on finely detailed outlines; Unattended), or whatever Sean ranks first. The cards (Goals G1-G3, set by Sean, D046) are the list; card #2 waits only on Sean's T007.
Open questions: none.
Waiting on the user: T007 (outside computer: fresh clone of VSkel_2026_12_15, run `script_demo_VSkel` twice; closes B024 and card #2).
Usage rule L001 (Sean, 2026-12-13): hold all work when the weekly usage passes 95%.
Rule L002 (Sean, 2026-12-14 23:52): timing demos show a snapshot of this run; do not chase timing differences.
How to check the code again: `scratch\claudeRun_finalCheckW008.m` (all tests with warnings counted, every demo, 450 random shapes; last 646 pass, 2026-12-15 01:59); `scratch\claudeRun_demosW019.m` (menu demos hidden, narration and snapshots; EDIT HERE `demoNames`, `snapshots`); `scratch\claudeRun_copyImagesW019.m`; `scratch\claudeRun_labelPicturesW020.m` (the label figures 5-10 of the label design file); `scratch\claudeRun_testOneW020.m` (named test scripts, failures logged).
Gotchas found this session:
- Under runtests each `%%` section of a test script is its own test: setup between sections is not shared; use a helper function.
- A plot into axes without `hold on` resets the axes, Tag included (tiles the navigator should clear stayed).
- GIF colour maps: keep the background's exact colour in the map, or it is lumped with light line shades and comes out grey or tinted (fixed in the animator).
- The harness's title-sampling timer (claudeRun_demosW019) slows MATLAB-side timings; it samples once a second now.
- `lastwarn` records a warning even while it is switched off (tests rely on it).
- `fcn_VSkel_loadTestShape` returns a cell array: take `{1}` before counting corners.
Commit message ready: `C:\Users\snb10\Desktop\Claude\Project_VertexSkeleton\commits\VertexSkeleton\` (the next pending file, for these records).
Context not carried over: none
