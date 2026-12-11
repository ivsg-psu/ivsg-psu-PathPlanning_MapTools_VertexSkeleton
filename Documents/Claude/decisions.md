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
