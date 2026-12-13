# Handoff — 2026-12-13
Was doing: W003, moving the test scripts to test-script template v1.2: finished 2026-12-13 11:57. All 18 test scripts on v1.2 (17 restructured, `script_test_fcn_VSkel_polytopeShrinkFromEdges_fast.m` new), full suite 355 sections pass / 0 fail / 0 warnings, demo runs, 450 random shapes give no errors. Earlier today: W011 (animation function, 10:55) and the W010 holes design (11:10, reviewed 11:22 and 11:28; build waits for Sean's call).
Branches (D006: one per item, stacked; Sean squash-merges when the template work is fairly complete): W004 `claude/2026-12-11-VertexSkeleton-template-v1.4` (pushed); W003 `claude/2026-12-11-VertexSkeleton-W003-migration` (from W004's); W008 `claude/2026-12-11-VertexSkeleton-W008-fix2D` (from W003's; not pushed); W011 `claude/2026-12-13-VertexSkeleton-W011-animation` (from W008's; also the W010 design commit b5073a4; not pushed); W003 test layout `claude/2026-12-13-VertexSkeleton-W003-testLayout` (from W011's, current; also the W010 design review commits; not pushed).
Files touched (uncommitted): none after the W003 commit of 2026-12-13.
Running now: nothing.
Usage rule L001 (Sean, 2026-12-13): hold all work when the weekly usage passes 95% (check with the usage tool before and during large or parallel runs). Weekly usage was 91% at 11:56, resetting about 11:00 PM 2026-12-13.
Next step: Sean's call. Candidates: the W010 build (starts with the test-shape helper, design section 8 step 2); W006 (Name=Value calling convention, function by function); W002 (README in four sections); the merge of the stacked branches (D006).
Open questions: none.
Waiting on the user: Sean deletes the root `script_test_fcn_VSkel_all_stdout.txt`.
How to check the code again: `Project_VertexSkeleton\scratch\claudeRun_finalCheckW008.m` runs all tests (warnings counted), the demo, and 450 random shapes; results in `finalCheckW008.txt` there. One script: `claudeRun_testOneW003.m` (name on its first line).
Gotchas found this session:
- Markdown links in the chat did not open for Sean; open files with the Files pane instead (show_pane), or send them with SendUserFile when the session is not open in a window.
- `runtests` clears the variables between test cases: each case must build its own shapes.
- `polybuffer` with mitered corners is not the right answer where a sharp tip hits a wall (TEST 20013, 20014 of the FindVertexSkeleton script): it lets the tip go on through the wall.
- The installer updates DebugTools by itself on each run (2026_12_12b since 2026-12-12 05:49); rerun the tests when that happens in between.
- With the template layout, `runtests` counts every `%%` section (banners too), so pass counts are higher than case counts (355 sections for about 220 cases).
Context not carried over: none
