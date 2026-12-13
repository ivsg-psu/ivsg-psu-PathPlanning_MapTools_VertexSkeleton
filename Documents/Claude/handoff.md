# Handoff — 2026-12-13
Was doing: the cleanup before Sean shares the repo with a newer student (D020). Done today in order: W011 animation function (10:55), W010 holes design (11:10, reviewed 11:22 and 11:28), W003 all test scripts on template v1.2 (11:57), W009 small faults and B019 (12:12), W006 Name=Value options for all 18 functions (12:38). Full suite 398 sections pass / 0 fail / 0 warnings; demo runs; 450 random shapes give no errors.
Still to do, in Sean's order (Q035 A): W010 holes build (test-shape helper first; design `Documents/Documentation_VertexSkeleton_holes.md` section 8), W007 demo rewrite with the animation, W002 README last (four sections plus Future work, D020). Found today, also in the cleanup: B020 (centroid of a clockwise shape), W013 (fast mode in three plotting functions).
Branches (D006, stacked; each from the one before): W004 template-v1.4 (pushed) → W003-migration → W008-fix2D → W011-animation → W003-testLayout (pushed 12:07) → W009-smallFaults → `claude/2026-12-13-VertexSkeleton-W006-nameValue` (current, pushed 12:39; holds everything). The merge request comes at the end of the cleanup (Q034 B).
Files touched (uncommitted): none.
Running now: nothing.
Usage rule L001 (Sean, 2026-12-13): hold all work when the weekly usage passes 95%; for today (12:39) the limit is 99%. It was 93% at 12:39, resetting about 11:00 PM 2026-12-13. Helper agents cost about 0.5 point each per batch today.
Next step: Sean's answer to Q036 (how to use the headroom before the reset); then the order above.
Open questions: Q036.
Waiting on the user: Q036; Sean deletes the root `script_test_fcn_VSkel_all_stdout.txt`.
How to check the code again: `Project_VertexSkeleton\scratch\claudeRun_finalCheckW008.m` runs all tests (warnings counted), the demo, and 450 random shapes; results in `finalCheckW008.txt` there. One script: `claudeRun_testOneW003.m` (name on its first line). Helper-agent briefs: `scratch\briefW003_testLayout.md`, `scratch\briefW006_nameValue.md`.
Gotchas found this session:
- Markdown links in the chat did not open for Sean; open files with the Files pane (show_pane), or send them with SendUserFile when the session is not open in a window.
- `runtests` clears the variables between test cases: each case must build its own shapes. It counts every `%%` section, banners too, so pass counts are higher than case counts.
- In a function with an `arguments` block, `nargin` counts only the positional inputs, not the Name=Value options (found by the W006 agents).
- Mitered `polybuffer` is not the right answer where a sharp tip hits a wall (TEST 20013, 20014 of the FindVertexSkeleton script).
- The installer updates DebugTools by itself on each run (2026_12_12b since 2026-12-12 05:49).
- Two hidden MATLAB runs of the same tests at once can collide on temporary files (GIFs in tempdir); Claude stopped its duplicate of Sean's release test for that reason (12:00).
Context not carried over: none
