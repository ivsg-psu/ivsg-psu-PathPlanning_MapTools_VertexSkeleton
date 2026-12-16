# Work queue: VertexSkeleton
Next IDs: Q156 · S001 · W051 · D063 · T013 · B035 · L007 · R002
<!-- Kit v0.9. Read at session start by the startup hook. The priorities are cards (skill session-handoff, cards.md): what an agent must see at start goes above Item notes. Claude updates the ID ledger in the same edit that assigns an ID. -->

## Goals
- **G1 The 2D vertex skeleton is complete and very well done: it gives the right skeleton for any 2D shape an IVSG user brings (convex or not, with holes, traced from a picture), and agrees with MATLAB's polybuffer.** Done when: every (primary) open bug of the skeleton is closed with a BUG case, and random and traced test shapes agree with polybuffer's mitered offset.
- **G2 IVSG students and researchers can see, learn and use the skeleton: menu demos, plots, animations and the README explain it plainly.** Done when: every menu demo and plotting option is reviewed by Sean and documented.
- **G3 The library installs and runs on any IVSG computer, on the current IVSG template, and ships as GitHub releases.** Done when: a fresh clone on Sean's outside computer runs the demo twice (T007), and every file's template version line matches the Templates README.
- **G5 (draft) The skeleton's uses beyond offsetting are tested on complex 2D shapes: simpler shapes for distant objects, fast local updates, convex decomposition, path planning, object orientation.** Done when: each idea has a results file with evidence (holds, fails, or holds with limits) and Sean has picked which to build.
*(Sean, 2026-12-15 02:20, D046: no 3D goal for now; about five more 2D goals will follow once G1-G3 are done. G5 drafted by Claude 2026-12-16 for Sean's research items of 05:19, D062; Q143. Not G4: that number belonged to the removed 3D goal, and IDs are never reused.)*

## Names
- **Vertex skeleton**: the paths a shape's corners follow as all its walls move inward at the same speed (the library's main output).
- **Cut**: how far every wall has moved inward, in metres; an **event** is a cut where corners merge or the shape splits.
- **polybuffer (mitered)**: MATLAB's polygon offset with sharp corners (`JointType miter`), the outside check the skeleton is compared against.
- **B2 stand-in, B1/B3**: seeded outlines with edges of a few mm, made to imitate a hand tracing of a bush (bug B025).
- **Bootstrap block**: the `IVSG BOOTSTRAP` code at the top of `script_demo_VSkel.m`, copied word for word from the Templates repo; it installs the libraries.
- **Templates repo**: `ivsg-psu/Errata_MATLAB_Templates`, the source of every IVSG file layout and of the bootstrap block.
- **Outside computer**: a computer other than this one, where Sean tests a fresh clone (T007).
- **Demo navigator**: `fcn_VSkel_demoPanels`, the panel player with back, forward and speed buttons that every menu demo uses.
- **Change request**: a file in the shared folder `%USERPROFILE%\Desktop\Claude\Requests\<repo>\` asking another repo's session for a change.

## Priorities
*As of: 2026-12-16 05:22. The card number is the priority (L005). Cards #1-#9 are the unattended queue of 2026-12-16 in Sean's order (Q142 A, D062), on branch `claude/2026-12-16-VertexSkeleton-research`; #10 and #11 wait on others. Results of each study: one GitHub-ready file `Documents/Documentation_VertexSkeleton_research_<topic>.md`.*

### #1 The test and demo warnings are explained, and any that are faults are fixed
*The 2026-12-16 transfer check (Documents/TransferErrors.md) passed 733 of 733 tests but printed 20 warnings in 4 test scripts and 3 in the weighted demo, the same as on 12-15. Some tests check warnings on purpose; the rest are unknown.*
- **Status:** Now (done 2026-12-16 05:31; the card moves to Finished at the end of tonight's run)
- **Result:** three kinds. (1) The weighted skeleton's head-on squeeze warning (18 in tests, 3 in the weighted demo): designed (D050), not a fault; TEST and FAST cases now run it quietly, the 3 DEMO cases and the demo still print it, with a comment saying why. (2) plotPolytopes' "Invalid argument": TEST case 20008 checks it on purpose; now checked quietly (a switched-off warning still sets lastwarn, measured). (3) findEdgePermutations: a real fault, B033, fixed with BUG case 90002. Tests now print 3 warnings, all in DEMO cases (`scratch\testW044.txt`). Q144 asks whether the DEMO cases and the demo should stay loud.
- **Goal:** G1
- **What:** list every warning the tests and demos print, say for each whether a test expects it, and fix any that is a fault (with a BUG case).
- **Why:** a warning nobody expects hides real faults and teaches users to ignore warnings (Q139 B, D062).
- **How:** read `scratch\freshTransfer_output.txt`; trace each warning to its line; tests that check warnings keep them, others get fixed or silenced inside the test.
- **Then:** Sean sees the list in the handoff; fixes go in the next merge.
- **Next by:** Claude
- **Next:** trace the 20 test warnings in scratch\freshTransfer_output.txt
- **Sean's part:** Unattended: none.
- **Duration:** Claude 45 min
- **Can start:** now
- **As of:** 2026-12-16 05:22
- **ID:** W044

### #2 We know whether the last surviving skeleton edge gives an object's major axis
*Sean, 05:19: "the last surviving edge of the vertex skeleton has an orientation that gives a very good direction vector for the major axis of an axis-aligned bounding box ... one that aligns with the object's major and minor axes, not with the global world".*
- **Status:** Now (done 2026-12-16 05:37; moves to Finished at the end of tonight's run)
- **Result:** `Documents/Documentation_VertexSkeleton_research_lastEdge.md`. Holds for elongated shapes (aspect 1.5 and up: median 9°, 3 and up: 3.4°, 88% within 10°); fails for round ones, where the axis is ill-defined anyway; failure modes: parallel-sided legs outliving the body, multi-lobed shapes.
- **Goal:** G5
- **What:** compare the last edge's direction with the object's own axes (minimum-area bounding rectangle, and principal axes of the area) on many shapes; report the angle errors and where it fails.
- **Why:** if it holds, the skeleton gives an object's orientation for free.
- **How:** test shapes, Claude's drawn outlines (Q140 A) and random shapes; a results file with figures.
- **Then:** Sean reads the results; a function only if it holds.
- **Next by:** Claude
- **Next:** write the drawn outlines and the comparison script
- **Sean's part:** Unattended: reads the results later.
- **Duration:** Claude 1 h
- **Can start:** now
- **As of:** 2026-12-16 05:22
- **ID:** W045

### #3 We know how well pruned skeletons, expanded back, stand in for a shape seen from far away
*Sean, 05:19: pruning the skeleton one or more levels and expanding it to the original cut should give simpler shapes with fewer vertices, with artifacts from edge collisions in non-convex shapes. Use: distant objects in another project need far fewer vertices. Test with complex cutouts (a traced pedestrian, a horse), not symmetric signs, with pixel differences as the cutout moves away from a camera.*
- **Status:** Now (done 2026-12-16 05:45; moves to Finished at the end of tonight's run)
- **Result:** `Documents/Documentation_VertexSkeleton_research_pruning.md`. The full skeleton expanded back rebuilds the shape exactly (with radius min(cut, true distance)); levels are too coarse (level 2 already drops limbs); pruning by significance gives a smooth ladder of inner shapes, but `reducepoly` on the outline draws as well with as few or fewer corners. Found B034 (Q145); Q146 on adding the option.
- **Goal:** G5
- **What:** for each shape and pruning level: vertices kept, area and outline difference, and the pixel difference at a range of camera distances.
- **Why:** lower-order shapes chosen automatically could cut the computing for far objects.
- **How:** `fcn_VSkel_pruneVertexSkeleton` levels, expand by the original cut (the skeleton's paths run backwards), project mathematically and rasterize (no windows); results file.
- **Then:** card #4 (fields design) uses what is learned; Sean decides on a function.
- **Next by:** Claude
- **Next:** after card #2, build prune-then-expand in a scratch script
- **Sean's part:** Unattended: reads the results later.
- **Duration:** Claude 2 h
- **Can start:** now
- **As of:** 2026-12-16 05:22
- **ID:** W046

### #4 Fields of shapes have a design: one cut for all, or one expansion for all
*Sean's future scenarios (D041): a field eroded by one cut, where shapes vanish at different times; a field grown from seed skeletons by one expansion. Moved up 2026-12-16 (Q139: "Card 3 design, and if time permits, an implementation").*
- **Status:** Now (design done 2026-12-16 05:47; the build waits on Q147-Q149, or on Sean's go with the defaults; implementation only if time is left after card #9)
- **Result so far:** `Documents/Documentation_VertexSkeleton_fields.md`: the two alignments in numbers, full and pruned members (pruned grows by clearance, from card #3), three functions (fieldBuild, fieldAtValue, animateField), code tests, plan.
- **Goal:** G2
- **What:** a design file, `Documents/Documentation_VertexSkeleton_fields.md`: inputs, the two alignments, plotting and animating a field on `fcn_VSkel_plotLabels` and the animator; code if time permits, every default Claude picks marked for Sean's review. (Q103, D048: "(B), but highly functionalized"; includes expanding pruned skeletons, card #3.)
- **Why:** the plotting tools were shaped for this; a design fixes the interface before code.
- **How:** design template; Sean's words of D041; numbered questions for Sean.
- **Then:** Sean reviews; building (Claude).
- **Next by:** Claude
- **Next:** after card #3, draft the design file
- **Sean's part:** Heavy: research direction and design reviews.
- **Duration:** Claude 1 h for the design, Sean 20 min
- **Can start:** now
- **As of:** 2026-12-16 05:22
- **ID:** W035

### #5 We know whether reflex-vertex lines cut a non-convex shape into convex pieces whose skeletons glue together
*Sean, 05:19: the skeleton at a non-convex (reflex) corner often forms a line that looks like where one would cut the shape into convex pieces. If so: cut, skeletonize the convex pieces (faster), and find the rule that glues their skeletons into the whole one.*
- **Status:** Now (done 2026-12-16 05:52; moves to Finished at the end of tonight's run)
- **Result:** `Documents/Documentation_VertexSkeleton_research_convexPieces.md`. Holds: bisector cuts from every reflex corner gave only convex pieces on all 18 shapes (r+1 pieces); gluing exact on room-and-arm shapes when only real walls move (cut edges stay), 0-11% off on organic shapes; pieces' own skeletons glue badly (2-50%). One cut without a skeleton: 7-95 ms against 25-280 ms for the skeleton. Q150.
- **Goal:** G5
- **What:** test whether the reflex lines are convex-decomposition cuts on complex shapes; then try the cut-and-glue on simple cases and compare with the full skeleton.
- **Why:** skeleton cost grows fast with branching; convex pieces are simpler and faster.
- **How:** drawn outlines and test shapes; results file with figures; compare with the literature on straight-skeleton decomposition.
- **Then:** Sean reads the results.
- **Next by:** Claude
- **Next:** after card #4
- **Sean's part:** Unattended: reads the results later.
- **Duration:** Claude 2 h
- **Can start:** now
- **As of:** 2026-12-16 05:22
- **ID:** W047

### #6 We know whether the part of a skeleton a local edit changes can be predicted beforehand
*Sean, 05:19: small edits of a big outline change the skeleton only near the edit, plus neighbours. "Can we a priori predict where the neighbors are?" Use: update a tree's skeleton after one branch is pruned without recomputing all of it.*
- **Status:** Now (done 2026-12-16 05:56; moves to Finished at the end of tonight's run)
- **Result:** `Documents/Documentation_VertexSkeleton_research_locality.md`. Yes, from the skeleton before the edit: in 24 edits on 6 shapes, every change lay within ring 2 of the edited walls' faces (99.6% within ring 1); the only other points were the moved corner's new ground. A fast-update scheme proposed, tied to card #5's gluing. Q151.
- **Goal:** G5
- **What:** measure which skeleton parts change after local edits on complex shapes, and test candidate predictors (for example the region swept by the edited walls' faces).
- **Why:** a fast local update would make large changing maps cheap.
- **How:** edit outlines locally, compare skeletons face by face; results file.
- **Then:** Sean reads the results.
- **Next by:** Claude
- **Next:** after card #5
- **Sean's part:** Unattended: reads the results later.
- **Duration:** Claude 2 h
- **Can start:** now
- **As of:** 2026-12-16 05:22
- **ID:** W048

### #7 The weighted skeleton works on shapes with holes
*Split from W017 (Q130 A, 2026-12-15 11:14): holes are still refused (`VSkel:weightedHoles`). Design draft queued for tonight (Q139 D).*
- **Status:** Now (design drafted 2026-12-16 05:57; the build waits on Sean's review, T011, and Q152-Q153)
- **Result so far:** `Documents/Documentation_VertexSkeleton_weightedLimits.md` section 6: what the literature allows, the new join event (a corner reaching another loop's wall), walls in several pieces, output and zone, tests planned (weights 1 equal the library; a ring worked by hand; random weights; a split face).
- **Goal:** G1
- **What:** holes with positive weights, as their own design first (Q093 A), then built with tests; also an exact check of runs where walls merged.
- **Why:** without holes the weighted skeleton cannot be used on real maps.
- **How:** a design section in `Documents/Documentation_VertexSkeleton_weightedLimits.md`, reviewed by Sean before code.
- **Then:** Sean reviews; building (Claude).
- **Next by:** Claude
- **Next:** after card #6, draft the design section (no code)
- **Sean's part:** Medium: a design review, about 20 min; T011 still stands.
- **Duration:** Claude 1 h design, 2-3 h build
- **Can start:** now
- **As of:** 2026-12-16 05:22
- **ID:** W042

### #8 We know what the literature says about vertex skeletons with potential fields
*Sean, 05:19: like Voronoi diagrams combined with potential fields to escape local minima, perhaps using the skeleton's hallways.*
- **Status:** Now (done 2026-12-16 05:59; moves to Finished at the end of tonight's run)
- **Result:** `Documents/Documentation_VertexSkeleton_research_potentialFields.md`. Done before with Voronoi diagrams and medial axes (Hwang-Ahuja 1992, Latombe's NF2 from memory, Dolgov-Thrun Voronoi field, Voronoi uncertainty fields); no straight-skeleton use found. New here: the roof as an exactly polygonal field, weights, stored form, local updates. Reading list; Q154.
- **Goal:** G5
- **What:** a literature summary: has this been done, with what results, and what is new here.
- **Why:** avoid reinventing; find the open part.
- **How:** WebSearch snippets only (Q141 A); papers needing a full read are listed for an attended session.
- **Then:** Sean reads it.
- **Next by:** Claude
- **Next:** after card #7
- **Sean's part:** Unattended: reads the summary later.
- **Duration:** Claude 45 min
- **Can start:** now
- **As of:** 2026-12-16 05:22
- **ID:** W049

### #9 We know which speed-up methods the literature already has for the skeleton
*Sean, 05:19: "Before we spend a lot of time quite possibly reinventing all of that past work, Sean's suggestion is to review it and try to infer methodologies and ideas that we may be missing. This is medium to low priority because the repo currently works very well."*
- **Status:** Now (done 2026-12-16 06:01; moves to Finished at the end of tonight's run)
- **Result:** `Documents/Documentation_VertexSkeleton_research_speed.md`. The cube comes from recomputing every corner against every wall at every step; two standard fixes fit the code: split candidates only from reflex corners (the flags are already passed in, unused) and an event queue with local updates (to about n^2 log n). Faster codes (kinetic triangulation, motorcycle graphs) listed, not recommended now. Q155.
- **Goal:** G1
- **What:** review the references found earlier (README "Background and Literature") and new searches; list methods this code does not use, with expected gain.
- **Why:** traced outlines grow roughly with corners cubed; known methods may fix that.
- **How:** WebSearch snippets only (Q141 A); results file.
- **Then:** Sean picks any to build.
- **Next by:** Claude
- **Next:** after card #8
- **Sean's part:** Unattended: reads the summary later.
- **Duration:** Claude 45 min
- **Can start:** now
- **As of:** 2026-12-16 05:22
- **ID:** W050

### #10 Menu demo 9 gets its polish (a practice task for Sean's PhD student, after the release)
*Menu demo 9 (labels, the cut and expansion line, growing outward) is built and released; Sean, 11:29: "Demo 9 is fine and does require a little bit of polish, but Sean doesn't want this to affect deployment."*
- **Status:** Someday (the release is out: can start when Sean names the polish)
- **Goal:** G2
- **What:** the polish Sean names, on `DemoScripts/script_demo_VSkel_labels.m` and its explanation `Documents/Documentation_VSkel_DemoExplanation_labels.md`.
- **Why:** Sean (Q136): "Sean's goal is to have his PhD student work on this, to practice working with an agent. This would be done after release."
- **How:** the student works with an agent, on a branch of their own made from `main` after the records branch `claude/2026-12-15-VertexSkeleton-records2` is merged (so no branch of Claude's is open). To avoid merge conflicts (Sean, 2026-12-15 12:41, D061), the student's work touches only `DemoScripts/script_demo_VSkel_labels.m`, `Documents/Documentation_VSkel_DemoExplanation_labels.md`, `Images/VSkel_demo_labels_*.png` and this card; Claude starts no work in this repo while the student's branch is open, unless Sean says so. The explanation file's "Tests for the user" is the place for the review.
- **Then:** a later release.
- **Next by:** Sean (the list of what to polish; T012, the review of demo 9, is passed)
- **Next:** none until after the release.
- **Sean's part:** Light: name the polish items; the student does the work.
- **Duration:** unknown
- **Can start:** after the release
- **As of:** 2026-12-15 11:34
- **ID:** W034

### #11 Other IVSG repos are offered the demo navigator, through DebugTools or the Templates repo
*`fcn_VSkel_demoPanels` plays any demo as panels with back, forward and speed buttons; every menu demo here uses it. Sean (Q041 A) wants it here first, then offered to DebugTools. Moved down from #2 (Sean, 2026-12-15 11:02: "Card #2 is not 2nd priority now"). Sean, 11:29: "Card 5 is out of our hands, and it will probably end up in templates as one of its work items here soon."*
- **Status:** Blocked
- **Goal:** G2
- **What:** send a change request offering the navigator to DebugTools (or the Templates repo) for every IVSG repo's demos.
- **Why:** all IVSG demos could share one navigator instead of each repo writing its own. (This repo keeps its own copy either way, now that it is standalone, D053.)
- **How:** a change request (skill change-requests) with the function, its test script and how the demos use it; the receiver decides.
- **Then:** the receiving repo answers with a receipt.
- **Next by:** Templates
- **Next:** when Templates_2026_12_16 is released (receipt Done), consider taking its navigator here
- **Sean's part:** Unattended: none; he starts the DebugTools and Templates sessions when he wishes.
- **Duration:** Claude 30 min
- **Can start:** after the Templates release
- **Waits on:** Templates' Done receipt for REQ_VertexSkeleton_W026. Taken as Templates W034 (2026-12-16 00:19): Templates carries the navigator itself, with a Close button, q/Escape and a figure menu; built and approved by Sean, on a Templates branch (note of 05:02), release Templates_2026_12_16 planned. DebugTools: Taken as its W066 (2026-12-15 03:40); its role is to be deprecated per the Templates note.
- **As of:** 2026-12-16 05:22
- **ID:** W026

## Waiting on other repos
- W037 Waiting on MapGenClassLibrary: REQ_VertexSkeleton_W037 (sent 2026-12-15 05:51; card #10 task 5, Q112 A): a note in MapGen that VertexSkeleton is the maintained version of the shrinking code, and the polybuffer finding.

## Someday (no goal yet)
- W005 Extend the vertex skeleton to 3D and perhaps higher dimensions, possibly in a new repository. Not a card: its goal G4 was removed (Sean, 2026-12-15 02:20: "The 2D work that remains is extensive, and other goals (5 more) will be added soon that are intensively 2D, once G1 to G3 are done"). Old text under Item notes.

## Waiting on the user
*Only what is still undecided or untested; answered items come off as soon as they are read. A BUG answer closes the test and the fix moves to Next or Bugs.*
### Questions
*Self-contained: files, items, options (recommended first), what each leads to.*
- Q143 (2026-12-16 05:22, D062) Confirm the draft goal for tonight's research cards: "G5 The skeleton's uses beyond offsetting are tested on complex 2D shapes: simpler shapes for distant objects, fast local updates, convex decomposition, path planning, object orientation. Done when: each idea has a results file with evidence and Sean has picked which to build." (A) keep as written; (B) reword; (C) fold the cards into G1/G2 instead. Work goes on meanwhile.
- Q144 (2026-12-16 05:31, card W044) The weighted skeleton's head-on squeeze warning (two walls of different weights meeting head-on; the run is marked uncertain) still prints in three DEMO cases of the test scripts and three times in menu demo 6 (weighted). Should those stay? (A) keep them printing, with the new comments saying the warning is on purpose (a student sees what an uncertain run looks like); (B) quiet them too, the uncertainty still recorded in `skeletonInfo`; (C) quiet the test DEMO cases only, keep the menu demo's.
- Q145 (2026-12-16 05:45, card W046, B034) After two parallel walls meet, the library's cut keeps growing along the line segment left behind, so it is no longer the distance to the walls (a 4 x 1 rectangle ends at cut 2; its centre is 0.5 from the walls), yet `fcn_VSkel_pruneVertexSkeleton`'s header calls the cuts "the clearances". How to fix? (A) a new output with the true clearance, min(cut, distance to the outline), and the header corrected; (B) the header corrected only; (C) the skeleton stops the cut growing once parallel walls meet (affects every caller). Details: `Documents/Documentation_VertexSkeleton_research_pruning.md` section 3.
- Q146 (2026-12-16 05:45, card W046) Pruning by significance (an arc's length minus the rise of its radius, below a threshold) gives a smooth ladder of simpler shapes that stay inside the object, but it does not beat simplifying the outline with `reducepoly` for drawing. Put it into `fcn_VSkel_pruneVertexSkeleton`? (A) yes, as an option; (B) not now, keep it in the study; (C) only after the fields design (card W035) decides what fields need.
- Q147-Q149 (2026-12-16 05:47, card W035) are in `Documents/Documentation_VertexSkeleton_fields.md`, Open questions: Q147 the names of the two alignments ('cut', 'expansion') and the default; Q148 whether pruned members may have round corners while full ones are mitered; Q149 whether members that grow into each other overlap, merge or stop.
- Q150 (2026-12-16 05:52, card W047) Bisector cuts from the reflex corners always gave convex pieces, and gluing with "only real walls move" is exact on room-and-arm shapes, 0-11% off on organic ones. Follow up? (A) try clipping each piece also by the neighbours' moved walls that can reach it, as a scratch study; (B) build the single-cut offset as a library function now, documented as exact only for rooms and arms; (C) leave it. Details: `Documents/Documentation_VertexSkeleton_research_convexPieces.md`.
- Q151 (2026-12-16 05:56, card W048) Every skeleton change seen after a local edit lay within two rings of faces around the edited walls, known before the edit. Next? (A) prototype the local update (recompute only inside that region, glue, compare) in a scratch study, with larger edits; (B) first add wall indices (faces) to the library's own skeleton output; (C) leave it. Details: `Documents/Documentation_VertexSkeleton_research_locality.md`.
- Q152-Q153 (2026-12-16 05:57, card W042) are in `Documents/Documentation_VertexSkeleton_weightedLimits.md`, Open questions: Q152 how weights are given for a shape with holes (a cell array per loop, recommended); Q153 whether a run with holes and nothing else uncertain is 'works' (recommended) or 'uncertain'.
- Q154 (2026-12-16 05:59, card W049) Voronoi diagrams and medial axes have long been combined with potential fields (hybrids, skeleton-based navigation functions, Voronoi fields); no use of the straight skeleton was found. Next? (A) after B034 is fixed, a scratch study on the showcase warehouse: a field that stalls behind a concave obstacle, escaped by the hallway graph, weighted and unweighted; (B) first an attended read of the listed papers (Latombe's NF2 above all); (C) leave it. Details: `Documents/Documentation_VertexSkeleton_research_potentialFields.md`.
- Q155 (2026-12-16 06:01, card W050) The skeleton grows as corners cubed because every step tests every corner against every wall from scratch; the reflex-corner flags are passed to `fcn_VSkel_polytopeFindEnclosedSpheres` but unused. Build a speed-up? (A) split candidates only from reflex corners, as one small card, checked by the 165-skeleton snapshot, then decide on an event queue; (B) both together; (C) not now. Details: `Documents/Documentation_VertexSkeleton_research_speed.md`.

### Tests to run
*T-step ranges and the design file they are in.*
- T011 (2026-12-15 03:33, W017) Read sections 3-4 of `Documents/Documentation_VertexSkeleton_weightedLimits.md` (no MATLAB): are the zones (known to work, known to fail, uncertain) drawn where Sean wants them; anything missing? (Q092-Q094 answered A, D050; Claude builds the gating before this review, Q095 A.)



### Sean's own tasks
- (none)

## Bugs (open)
*Full B-items are kept here until closed (skill debugging).*
- B034 After two exactly parallel walls meet, the cut is no longer the distance to the walls, but `fcn_VSkel_pruneVertexSkeleton` calls the cuts at its edges' ends "the clearances"   (found 2026-12-16 05:40 by Claude, card W046). Repro: `scratch\claudeRun_clearanceW046.m` (log `clearanceW046.txt`): a 4 x 1 rectangle ends at cut 2.0, its centre 0.5 from the walls; the drawn dog has 43 nodes whose cut exceeds their true distance by over 1 mm (up to 0.15 m). Effect: expanding a skeleton by its cuts bulges out past the outline; walkway clearances read from these numbers are too large along line-segment stretches. Fix waits on Q145. (B024's closed record is below Item notes.)

## Item notes
*2026-12-16: this heading moved up so the start-up text stops here and shows every card whole. Below: B024's closed record, the rules learned, the older item notes, then "Closed bugs".*

### B024 (closed 2026-12-15; to join "Closed bugs")
- B024 `script_demo_VSkel` stops at the bootstrap on another computer: "Unrecognized function or variable 'fcn_DebugTools_autoInstallRepos'"   (reported 2026-12-14 12:34 by Sean, screenshot, release VSkel_2026_12_14)
  Symptom: `fcn_INTERNAL_setupWorkspace` line 402, `func_handle_autoInstallRepos(...)`, right after "This VSkel repo needs (dependencies.json): ...".
  Expected: the bootstrap installs DebugTools and the libraries, as it does here.
  Repro: `Project_VertexSkeleton\scratch\claudeRun_reproB024.m`: a copy of the repo without `Utilities/`, plus an empty `Utilities/DebugTools_v2023_01_18/Functions`; the copy's `script_demo_VSkel` stops at line 402, "Undefined function 'fcn_DebugTools_autoInstallRepos' for input arguments of type 'cell'" (2026-12-14 12:37; wording differs from Sean's screenshot, likely the MATLAB version or the old folder's contents).
  H1 CONFIRMED by the repro: any `Utilities/DebugTools_*` folder is preferred over `Installer/` (bootstrap `fcn_INTERNAL_setupWorkspace`, line 389) without checking that it holds the installer function; an old one (for example from the 2023 zip installer) does not. Ruled out by reading: `.gitignore` (Sean's guess): `Installer/fcn_DebugTools_autoInstallRepos.m` is tracked.
  Workaround: delete `Utilities/` and run again (Sean testing, 12:35).
  Q050 A (Sean, about 12:40): a Templates change request plus a README note, "but let's be sure this is the problem before sending this fix request in. Sean will send more info in the next message." Nothing sent yet.
  Sean 12:42: deleting `Utilities/` did NOT fix it; new error "Invalid use of operator." at `fcn_DebugTools_autoInstallRepos` line 459 (the `Installer/` copy).
  H2 CONFIRMED (12:43, `scratch\claudeRun_reproB024b.m`, log `reproB024b.txt`): the installer builds a global flag name from the repo's folder name, `FLAG_<FOLDER>_FOLDERS_INITIALIZED` (lines 445-459, again 1166-1169), and runs `eval('global ...')`. A plain `git clone` makes the folder `ivsg-psu-PathPlanning_MapTools_VertexSkeleton`; its hyphens make the name invalid (`isvarname` 0), so the copy in such a folder stops with exactly Sean's error. Here the folder is `VertexSkeleton`, so it never showed. Same code in the newest DebugTools installed here (DebugTools_2026_12_12b).
  So two faults: H2 (DebugTools installer, every fresh clone with the default folder name) is what stops Sean now; H1 (bootstrap prefers an old Utilities DebugTools) caused his first error.
  Workaround: rename the clone's folder to a name without hyphens (for example `VertexSkeleton`), or clone with `git clone <url> VertexSkeleton`.
  Q051 (Sean, about 12:45): agrees with the three fixes, but "wants to be sure the fix suggested ... fixes the problem before sending the change request ... We have a live test case now so let's use it until this use case is working with our fixes."
  Fix test 1 (12:46, `scratch\claudeRun_reproB024c.m`, log `reproB024c.txt`): a hyphen-named copy with its `Installer/` copy patched (`matlab.lang.makeValidName` on the flag name, 2 places). Run 1 (no Utilities): ran, libraries installed; the installer then copied DebugTools' own version over `Installer/`, so the patch was gone. Run 2: "Invalid use of operator." at line 459 of `Utilities/DebugTools_2026_12_12b`. So a patch in this repo cannot fix it; only a DebugTools release can.
  Found: the bootstrap already checks for minus signs in the path (`fcn_INTERNAL_setupWorkspace` lines 475-481: "Minus signs in file names and paths will cause evaluation errors in some of the functions ... re-install the code into a folder that has no minus signs"), but only AFTER the install call (line 402), so a fresh clone never reaches it.
  Proposed fixes: (this repo) README install step clones into `VertexSkeleton`, a folder without hyphens; (Templates) run the path checks BEFORE the install and stop with that message, and use a found Utilities DebugTools only if it holds the installer (H1); (DebugTools) a valid flag name. Live test T007 for Sean before any request.
  Sean 12:46: "the debug tool download is required. And so, yes, let's go ahead and get that fixed immediately." Sent 12:47: REQ_VertexSkeleton_W027 to DebugTools (W027), REQ_VertexSkeleton_W028 to Templates (W028), doorbells rung. README fix on branch `claude/2026-12-14-VertexSkeleton-nextRelease`: clone into `VertexSkeleton`, and a Troubleshooting note for both errors. B024 stays open until the DebugTools and Templates releases are tested on Sean's outside computer.
  13:08: fault H2 FIXED by DebugTools_2026_12_14 (W027 done): a fresh copy in a hyphen-named folder ran twice with no error (`scratch\claudeRun_reproB024d.m`, log `reproB024d.txt`); `Installer/` updated, going out as hotfix VSkel_2026_12_14b. Left: fault H1 and the late path checks (Templates W028); the live check on Sean's outside computer.
  Fix: belongs in the IVSG BOOTSTRAP block, which is copied verbatim from the Templates repo (skill matlab-ivsg-style MUST 6): use a found DebugTools folder only if it holds `fcn_DebugTools_autoInstallRepos.m`, else fall back to `Installer/`. Needs a change request to Templates (bootstrap v1.4), then this repo takes the new block.
  17:16: fault H1 and the late path checks FIXED by bootstrap v1.5 (Templates_2026_12_14), copied in on branch `claude/2026-12-14-VertexSkeleton-W025-timing` (W028): a hyphen-named copy with an old empty DebugTools_v2023 folder ran twice with no error (`scratch\reproW028.txt`).
  Status: closed 2026-12-15: T007 passed on the outside computer that had the bug (Sean, 11:02: "Card #1 was completed and passed last night, on another computer (the one that had the bug originally)"). Guard: the fresh-copy checks of W039-W041 (`scratch\claudeRun_fresh*.m`). Since W041 the demo installs nothing, so this fault cannot come back. (Left in this section for now; to move to "Closed bugs" with the next queue tidy.)

### Rules learned (to place into the kit)
*`L### (<who>, YYYY-MM-DD HH:MM) "<their words>" → proposed layer: global / skill / project`*
- L001 (Sean, 2026-12-13 11:34) "For the runs, please keep an eye out on the weekly usage. I think we'll be okay, but if the usage gets beyond 95%, please hold. This is the main repo doing work, but there's one other agent that's also active, but should be lightly so. They also have same instruction about holding at 95% for week quota" → proposed layer: global (check the weekly limit with the usage tool before and during large or parallel runs; hold at 95%). Changed by Sean 2026-12-13 12:39 for today: "Since this is the only item for Sean today, go ahead and put the hold limit at 99 percent instead of 95 percent, for the usage."
- L002 (Sean, 2026-12-14 23:52) "There's not really a need to refine the numbers so exactly ... it will also change significantly from computer to computer. As well, we've not made much effort to optimize the speed of the code, and so this is more of a snapshot of where we are now than it is a boast or even a good metric of what the algorithm can do. So if the effort being done here is to refine the exact numbers, let's pause that because there's much other work that needs to be done." → proposed layer: project (timing demos: measure once, print what the run measures, call it a snapshot; do not chase run-to-run or method-to-method differences in the numbers).
- L003 (Sean, 2026-12-15 02:54) "When Claude thinks that Sean's inputs are no longer likely needed for a long unattended run, please let Sean know." → proposed layer: global (before a long unattended run, ask the questions it needs, check that nothing will stop for a permission prompt, then tell the user plainly that they can leave).
- L005 (Sean, 2026-12-15 11:02) "card number to Sean implies priority, FYI, but not sure if this is rule or not at this point as the card system is new" → proposed layer: global (skill session-handoff, cards.md: cards are numbered in priority order, and renumbered when the order changes).
- L006 (Sean, 2026-12-15 11:23) "Can the W items instead refer to the cards? And any details in the cards? The purpose of the cards was to avoid Sean having to look up what W items meant... it's just too confusing." → applied now in this repo's chat: work is named by its card, "card #3 (EnclosedSpheres speed)", linked to the card, with what is needed said in the message; a W-ID appears only in brackets after the card, if at all; details go into the card, not only the chat. Proposed layer: global (the rule that W-IDs are links, Kit W077, conflicts: in the chat, cards replace W-IDs where a card exists).
- L004 (Sean, 2026-12-15 05:26, after a survey subagent stopped on a Bash permission prompt) "Please use MATLAB toolsets for text searches to avoid posting permission requests" → proposed layer: global (text searches that Claude's own Grep/Glob/Read cannot do are written as a `claudeRun_` MATLAB script, the pre-approved form; every subagent brief says: no Bash, only Grep, Glob, Read, and `claudeRun_` scripts run by the main session).

### Older item notes
- W035 card's What before its 2026-12-16 move to #4 (kept word for word): (Sean, Q103, D048: "(B), but highly functionalized"; one of his 5 next research areas: expanding increasingly pruned skeletons (L1, L2 ...) by the same distance as the original, to test the skeleton as a lossy feature-compression of a shape; "for now, you can add this as a Someday ... goal is NOT to make the to-do list longer but to get to very solid release point") a design file, `Documents/Documentation_VertexSkeleton_fields.md`: inputs, the two alignments, plotting and animating a field built on `fcn_VSkel_plotLabels` and the animator. No code. Why: the plotting tools were shaped for this (any cut, a shared ExpansionZeroCut).
- W042 card before its 2026-12-16 move to #7: holes refused at `fcn_VSkel_polytopeFindWeightedSkeleton` line 265; the design section lists known to work, known to fail, uncertain (as W017); "today only that they finish" for runs where walls merged.
*The old priority lines, kept unchanged but for `- [ ] ` (moved to cards 2026-12-15 02:11, skill session-handoff cards.md §4), and the old `## Now` note.*
- W029 (Unattended) B025's remaining sliver: on finely detailed outlines the skeleton's shape at some cuts keeps a small sliver that polybuffer (mitered) does not (B2 stand-in at 0.3 m: 0.0022 m^2 at (0.39, 0.59); the first difference over 1e-6 m^2 during depth 43/49/58 of B1/B2/B3). Find which is right and fix the skeleton if it is wrong. Kept apart from the demo work (Sean, 2026-12-14 3:57 PM: "This refinement of cracks/spikes may be a necessary fix, later, but it isn't the main goal right now") — done when: the cause is known, with a BUG case — links: B025, W025. Repros: `scratch\claudeRun_reproB025*.m`
- W028 (Sean light) Receipt Done (read 2026-12-14 4:04 PM): release Templates_2026_12_14, bootstrap v1.5 (path checks warn before the install; a Utilities DebugTools used only if it holds the installer). Left: copy the v1.5 block verbatim into `script_demo_VSkel.m` (needs the block's text: the Templates repo is not on this computer's approved list, so Sean gives its path for reading, or pastes it), test on a hyphen-named copy, then T007. Q065 A (2026-12-14, answered by 5:00 PM): read access approved; waiting on the path, which Sean adds to `CLAUDE.local.md`'s approved list (read only) or names in the chat. 17:13 Sean gave the path; 17:16 TAKEN: the v1.5 block copied verbatim (MATLAB script `scratch\claudeRun_bootstrapW028.m`: block equal to the source, nothing outside it changed) and tested on a hyphen-named copy with an old empty DebugTools_v2023 folder, run twice: no error, the minus-sign warning before the install, the old folder skipped (`scratch\reproW028.txt`). Left: T007 on the outside computer, after the next release. Was: Waiting on Templates: REQ_VertexSkeleton_W028 (sent 2026-12-14 12:47): bootstrap runs its space/minus-sign path checks before the install, and uses a found Utilities DebugTools only if it holds the installer (B024, faults H2 and H1) — done when: a template release with the new block, taken into this repo and tested on Sean's outside computer — links: B024, Q051. Blocked: on the Templates session. Taken as Templates W029 (12:48): both faults confirmed in bootstrap v1.4 (Templates_2026_12_12) too; fix planned as bootstrap v1.5. Templates is on hold for Sean since 2026-12-12 5:43 AM; starts when he says so.
- W026 (Sean light) Offer `fcn_VSkel_demoPanels` (the demo navigator) to DebugTools/Templates for every IVSG repo's demos, by change request (Q041 A: "here first, then DebugTools") — done when: the request is sent and answered — links: W024, D027
- W030 (Unattended) The rest of template v1.5 (Templates_2026_12_14): this repo's demo is still main demo v1.4 outside its bootstrap block (now v1.5, W028), and its functions and test scripts follow older versions: main demo v1.6, function v1.1 (plot handles given to every plotting call), test script v1.2 ("plot opened up" checked by the figure's handle, not gcf), then the release line set to v1.5 — done when: every file's version line matches the Templates README's table for v1.5, tests pass — links: W028, Templates README "Updating an existing repo"
- W017 (Sean light) Weighted skeleton, the rest: holes, and parallel walls of different weights that come to lie on one line (now errors `VSkel:weightedHoles`, `VSkel:weightedParallelWalls`); study cycles and crossings (Biedl et al. 2015); decide the line-segment end speed (now the capping wall's weight, which matches the library with weights 1; the prototype used weight/|cos|) — done when: those cases work or are documented as undefined, with tests — links: D023, W015
- W014 (Unattended) The outside checks of the holes design not yet built (design section 5 items 1-2: image erosion and round-corner `polybuffer`) and the code coverage report (section 8 step 2); the mitered `polybuffer` check already covers every helper shape — done when: TEST cases for both checks and one coverage report, with any unreached code given a case or noted as dead — links: D017, D018, W010
- W012 (Unattended) A faster clean-up of wrong polygon inputs than MATLAB's `polyshape` (Sean, D017: "exceptionally slow compared to hand-coded equivalents"): hand-coded union and subtraction for the W010 clean-up step (design section 7), behind the same internal function — done when: it gives the same results as `polyshape` on the test-shape helper's shapes and is measured faster — links: D016, D017, W010
- W005 (Blocked) Extend the vertex skeleton to 3D and perhaps higher dimensions, possibly in a new repository — done when: Sean scopes it — links: D004. Blocked: 2D must be complete and very well done first (Sean).
- Old `## Now` note (stale: W025 and W020 are finished): Next release (2026-12-14 13:14): branch `claude/2026-12-14-VertexSkeleton-W025-timing` from origin/main 21a5ed7. First W025 (timing demo, design first), then W020 (label options), W026 (demo panels to DebugTools). Releases so far: VSkel_2026_12_14 (8d2b582) and hotfix VSkel_2026_12_14b (21a5ed7, merged as #3 and released by Sean, tag checked 13:14).

## Closed bugs
*Closed B-items, moved here unchanged from "Bugs (open)" on 2026-12-15 02:22 (Sean, Q089), so the start-up text, which stops at Item notes, is not cut for length.*
- B033 `fcn_VSkel_findEdgePermutations` with one edge ID per vertex printed a warning before its error and switched the caller's warning backtrace on for the rest of the MATLAB session   (found 2026-12-16 05:27 by Claude, card W044, in the transfer check's output)
  Expected: the error alone, and the caller's warning settings unchanged.
  Repro: `fcn_VSkel_findEdgePermutations({1; 2}, 2, FigNum=[])` with `warning('off','backtrace')` first; afterwards the backtrace is on and lastwarn holds "Expecting a 2D point set. Dimension found: 1" (measured on the old code, `scratch\testW044.txt`).
  Fix (2026-12-16 05:29): one `error('VSkel:badInput', ...)` whose message keeps "Dimension 0 or 1 not coded yet", so TEST case 20012 is unchanged. Guard: BUG case 90002 (no warning, backtrace left off or on as it was); findEdgePermutations 21 of 21 pass. No new rule. Status: closed (fixed).
- B032 `fcn_VSkel_plotLabels` with `LabelTracking='inherit'`: two different walls that lie on one straight line get the same edge number   (found 2026-12-15 05:57 by Claude, in menu demo 9's snapshots, W034)
  Symptom: the two rooms after the neck closes (panel 4, step 6, cut 1.36 m; `scratch\W034_labels_panel4_step6.png`): both rooms' top walls show E₇ (the left room's was E₁₁), both bottoms E₁ (the right room's was E₅), and E₂ appears on two walls of the left room.
  Expected: each wall keeps its own number (E₁₁ on the left room's top, E₅ on the right room's bottom).
  Cause (guess, from the design file section 5: "an edge keeps the number of the wall it lies on, and the smallest if two walls come onto one line"): the match is by line only, so walls that share a line but not a place (both rooms' tops on y = 4) take the smallest number. Repro: the demo's panel 4, or `fcn_VSkel_plotLabels` on `'two rooms'` at cut 1.36 with `'inherit'`.
  Q124 B (D052): fix now. Cause confirmed by reading `fcn_INTERNAL_inheritNumbers`. Fix (2026-12-15, two steps): a wall on the edge's line counts only if, moved to the event, it covers part of the edge; first try counted walls that only touch the edge end to end, so the left room's two neck-side edges (from walls 2 and 10, meeting at the closed neck) both read E₂, seen in demo 9's new snapshot; the overlap must now be longer than the match tolerance. Fallback when no wall covers it: the old rule. Guard: BUG case 90001 of `script_test_fcn_VSkel_plotLabels.m` (the two rooms share no number, no room has a number twice, each edge lies beside its wall); it failed before each step of the fix and passes after; plotLabels 24, plotVertexSkeleton 17, animateVertexSkeleton 33, all pass; demo 9 rerun, panel 4 picture replaced. No new rule. Status: closed (fixed).
- B028 `fcn_VSkel_fillPolytopeFieldsFromVertices`: a polytope with a repeated corner always ends in an error   (found 2026-12-15 about 4:20 AM by a subagent, W014 coverage)
  Symptom: its "degenerate polytope" branch sets the vertices to NaN, then calls `fcn_VSkel_polytopeCentroidAndArea`, whose input check refuses NaN, so the branch never finishes.
  Expected: the degenerate polytope is filled (NaN fields) and returned, as the branch intends.
  Repro: TEST case 20005 of `script_test_fcn_VSkel_fillPolytopeFieldsFromVertices.m` (recorded the error mentioning NaN; it passed in the 04:28 full run).
  Cause: the branch's NaN vertices go to `fcn_VSkel_polytopeCentroidAndArea`, whose input check refuses NaN. Fix (2026-12-15 05:15): `fcn_VSkel_fillPolytopeFieldsFromVertices` sets mean and area to NaN for an all-NaN polytope instead of calling it. Guard: BUG case 90003 (a degenerate polytope then a good one), TEST 20005 now expects NaN fields; 18 of 18 pass (`scratch\testW031.txt`). No new rule. Status: closed (fixed, Q096 A).
- B029 `fcn_VSkel_polytopeFindVertexSkeleton_2DConvex` warns that its final cut "does not match" for a convex shape that ends in a line segment, though its cuts are right   (found 2026-12-15 about 4:20 AM by a subagent, W014 coverage)
  Cause (guess): it predicts the final cut from the first shape's largest edge cut. Repro: TEST case 20010 of its test script (a long hexagon, cuts [0; 1; 4-sqrt(2)] worked out by hand, with the warning).
  Cause confirmed: the first shape's largest edge cut is reached only if no wall vanishes first. Fix (2026-12-15 about 5:25 AM): new `fcn_INTERNAL_predictFinalCut` predicts r + L/2 (largest inscribed circle, by trying every three walls; plus half the segment of centres between two opposite walls); the warning's two numbers were also swapped. First try failed (the centre found sat at one end of the segment, touching slanted walls too); fixed by looking for any two opposite walls among those touched. Guard: BUG case 90001 (hexagon, wide rectangle, trapezoid, triangle: none warns; the rectangle's last cut 3 by hand), TEST 20010 now expects no warning; every case passes, and the rectangle cases 20003/20004 no longer warn either. No new rule. Status: closed (fixed, Q097 A).
- B030 `fcn_VSkel_plotPolytopeDetails`: `fcn_INTERNAL_plotND` called `plot3` with x and y only   (found 2026-12-15 about 4:30 AM by a subagent, W030; Q099 A)
  Repro (2026-12-15 05:21, `scratch\claudeRun_reproB030B031.m`, log `reproB030B031.txt`): the line cannot be reached today. 3D vertices stop first at the function's own `error('Need to fix this.')`; a 3D structure (a cube) with the non-convex marker on stops in `fcn_VSkel_polytopeFindUnitDirectionVectors` ("Edge found in 3D that has no matching reverse traversal").
  Fix: z values added, by reading (one line). Guard: none possible until a 3D call reaches it; the function's TO DO says so, for the 3D folder work (W036). Q117 A applied: default taken, recorded here. Status: closed (fixed by reading, not tested).
- B031 `fcn_VSkel_polytopeFillStructureFromVertices`: face colours came from `lines` with no input, so they depended on the current figure   (found 2026-12-15 about 4:30 AM by a subagent, W030; Q099 A)
  Repro (05:21, same log): no figure is opened in R2025b, but with a current figure whose colour map has 5 rows `lines` gives 5 colours. Fix: `lines(256)` (what `lines` gives with no figure open, so colours are unchanged then). Guard: BUG case 90002 (a current 2-colour figure; three polytopes must get the first three colours of `lines`); 24 of 24 pass (05:23). Not run against the old code. Status: closed (fixed).
- B027 'random bush' seed 4 (48 corners, shortest edge about 14 cm, not a finely detailed outline): the skeleton's shape differs from polybuffer's (mitered) by up to 2.08e-3 m^2 over 50 cuts; and seed 3's first split comes at 0.426766 m by the skeleton but 0.429701 m by polybuffer's NumRegions (2.9 mm apart; other shapes agree to 1e-7 m)   (found 2026-12-14 7:24 PM by Claude, T009 measurements)
  Expected: areas within about 1e-7 m^2, split cuts within 1e-6 m, as for seeds 1-2 and the single bush.
  Repro: `Project_VertexSkeleton\scratch\claudeRun_compareW025.m` (log `compareW025.txt`).
  Note: seed 4 is one of demo 7's field bushes. Not yet known which side is wrong; may share a cause with W029. Status: open, not started (Sean, 3:57 PM: demo work first).
  Cause (2026-12-15 02:56, `scratch\claudeRun_stepsB027.m`, `claudeRun_splitB027.m`): the same as B025: the skeleton is right. Seed 4: polybuffer in 20 small steps agrees with the skeleton to 8.8e-10 m^2 (one step: 2.1e-3). Seed 3: a tiny piece (3.8e-6 m^2) pinches off at 0.426766 m and is gone 0.23 mm later; polybuffer in 400 steps of about 1 mm sees it too (2.78e-6 m^2 at 0.4268 m); one step misses it, so its first split came later. Guard: BUG case 90005 in `script_test_fcn_VSkel_polytopeFindVertexSkeleton.m` (passes, 40 of 40). Status: **closed 2026-12-15 02:59** (not a skeleton bug).
- B025 Finely detailed outlines (edges of a few mm, like a hand tracing of a bush): small area differences against polybuffer at some cuts (first reported as slits and spikes; those turned out correct, see CORRECTION)   (found 2026-12-14 13:46 by Claude, W025 Q057 comparison sheet)
  Symptom: three seeded "traced-bush stand-ins" (90 corners, shortest edges 4.7-9.2 mm, first events at cuts of 2-11 mm): at a cut of 0.2 m the shrunk outline has long zero-width cracks or spikes into the shape (picture `Project_VertexSkeleton\scratch\bushSheetW025.png`, tiles B1-B3); the area against polybuffer (mitered) is off by 9.2e-5 m^2 (B1, cut 0.2), 0.0022 m^2 (B2, cut 0.3); at other cuts it matches to about 1e-8.
  Expected: the shape at any cut matches polybuffer's, with no slits (as it does for the lobed bushes, 48 corners, shortest edge about 14 cm: within 7e-8 m^2 at cuts 0.05-0.3).
  Repro: `Project_VertexSkeleton\scratch\claudeRun_checkBushB.m` (log `checkBushB.txt`; the B outlines saved in `bushB_outlines.mat`).
  H1 (guess): many events within a few mm of each other near cut 0 (tiny edges vanishing), merged or ordered wrongly, leaving a degenerate edge pair (a slit) in a piece. H2: the tolerance (1e-10 times the shape size) is fine, but two events closer than it are taken as one.
  Not explained yet: for B1 the outline has a deep V at cut 0.2 m, yet its area matches polybuffer's to 9e-5 m^2 (guess: wrong loops cancel in the area sum).
  CORRECTION (2026-12-14 2:42 PM): the cracks, spikes and deep V are NOT a bug. Drawn against polybuffer (mitered) at B2's 0.3 m cut (`scratch\claudeRun_reproB025d.m`, picture `reproB025d.png`), the two outlines lie on top of each other, cracks included: a very sharp inward notch of a traced outline moves inward fast (1/sin of half its angle) and cuts a deep wedge; that is what a mitered offset is. Claude's 1:46 PM claim ("impossible for a blob") was wrong, and so was the sheet's caption "a library bug (B025)".
  H1 RULED OUT (about 2:40 PM, `claudeRun_reproB025b.m`): no edge collapses before its depth ends (no missed edge event). H2 RULED OUT (about 2:41 PM, `claudeRun_reproB025c.m`): no piece's outline crosses itself at the end of any depth (no missed split). H3 RULED OUT: polybuffer's MiterLimit (50, 1000, 1e6) changes nothing.
  What is left: small local differences. B2 at 0.3 m: one sliver of 0.0022 m^2 at (0.39, 0.59) kept by the skeleton but not by polybuffer; the rest under 2e-7 m^2. The first difference above 1e-6 m^2 appears during depth 43 (B1), 49 (B2), 58 (B3), right after the area matched. Not yet known which of the two is right there.
  Status: open (narrowed to the sliver); the shape is otherwise right. Moved to its own work item W029 (Sean, 3:57 PM: a fast fix or set aside; it is not fast).
  Cause (2026-12-15 02:56, W029; Sean's scaling test, D047): the skeleton is right. Scaled by 0.01, 100 and 1000, the skeleton's cuts and areas scale exactly (to 1e-14), while polybuffer's own rounding is about 1e-7 at scale 1 and 3e-5 at 0.01 (`scratch\claudeRun_scaleW029.m`, `scaleW029.txt`). The sliver's difference (B2 at 0.3 m: 2.17e-3) does not change with scale, so it is not numerics. Polybuffer applied in small steps agrees with the skeleton to about 1e-10 (B1 from 2 steps, B2 from 10; `claudeRun_stepsW029.m`, `stepsW029.txt`): the skeleton's offset is a wavefront (a then b equals a + b), while one polybuffer call offsets every wall at once and merges the overlaps, losing a region that survives only step by step. Guard: BUG case 90005 in `script_test_fcn_VSkel_polytopeFindVertexSkeleton.m`. Status: **closed 2026-12-15 02:59** (not a skeleton bug).
- B026 The skeleton stops with "Input matrix must not contain NaN or Inf values" (in `rank`) on the outline traced from `Images/SingleBush/SingleBush.jpg`   (found 2026-12-14 about 1:52 PM by Claude, W025)
  Symptom: the bush traced by colour (2.5 x 1.7 m), simplified with `reducepoly` to 111, 210 and 344 corners: all three error. The traced outline itself looks right (picture `Project_VertexSkeleton\scratch\traceBushW025.png`).
  Expected: a skeleton, or a clean-up warning or error naming what is wrong with the input.
  Repro: `Project_VertexSkeleton\scratch\claudeRun_traceBushW025.m` (log `traceBushW025.txt`).
  H1 CONFIRMED (2026-12-14 2:12 PM, `scratch\claudeRun_reproB026.m`, log `reproB026.txt`, outline saved in `reproB026_outline.mat`): the 111-corner outline crosses itself (edge 80 meets edges 82 and 83); polyshape repairs it into 3 regions with its warning. `fcn_VSkel_polytopeCleanLoops` has no check for a loop that crosses itself, so the skeleton stops deep inside, at `fcn_VSkel_polytopeFindEnclosedSpheres` line 358 (`rank`). H2 RULED OUT: shortest edge 5.7 cm, no corner turning less than 1.4 degrees.
  Fix (Q062 A, D035): `fcn_VSkel_polytopeCleanLoops` step 0b finds a loop that crosses or touches itself, cleans the loops up with polyshape, and warns 'VSkel:loopSelfIntersects' (issued after polyshape's work: `lastwarn` records polyshape's own warnings even while they are off, which the new test caught). Guard: BUG case 90001 in its test script (a bow tie repaired with the warning; the 1 mm spike kept; the skeleton runs on the bow tie): 19 pass, 0 warnings (2:36 PM). The traced bush now runs at all three tolerances (`traceBushW025.txt`, 2:37 PM).
  Found on the way: the traced outlines' skeletons take 5.5 s (111 corners), 28 s (210), 95 s (344), about corners cubed; and their shapes at a cut differ from polybuffer by 1e-3 to 3.5e-2 m^2 (B025).
  Status: **closed 2026-12-14 3:43 PM**: full check 604 pass / 0 fail / 0 warnings, every demo runs, 450 random shapes 0 errors (`scratch\finalCheckW008.txt`).
- B001 `fcn_VSkel_polytopeFindUnitDirectionVectors` takes a polytope structure; its 2D callers pass a vertex matrix   (reported 2026-12-11 11:20 by Claude, W008 baseline)
  Symptom: "Dot indexing is not supported for variables of this type" at `fcn_INTERNAL_findFacesForEachVertex` line 284 (`polytopeStructure.polyPatch.Vertices`); 73 failing test cases.
  Expected: the 2D skeleton chain (`fcn_VSkel_polytopeFindVertexSkeleton` line 224, then FindMaxEdgeCut, FindEnclosedSpheres, FindMinimumEnclosedSphere, MergeIntersectingVertices) runs on a closed N+1-row vertex matrix, as it did at commit d183829 (2025-05-16, "FEAT: non-convex 2D polytopes now working").
  Repro: `runtests('script_test_fcn_VSkel_polytopeFindMaxEdgeCut')`, case 1: `fcn_VSkel_polytopeFindUnitDirectionVectors([5 4; 6 0; 10 0; 10 7; 8 8; 10 9; 10 10; 0 10; 0 0; 4 0; 5 4],-1)`.
  H1 (confirmed by reading): after d183829, commits 3a3feba to b998ff8 (all but the last marked "BROKEN:") moved the function to a structure input (`polyPatch`, `subPolyPatch`) for 3D work. Its outputs changed shape too (one row per unique vertex, not N+1), so changing only the callers' input would not be enough. Its own test passes 9 of 27. The 2D-only version is kept as the root file `fcn_VSkel_polytopeFindUnitDirectionVectors_OLD.m` (differs from d183829's in 192 lines; not yet compared in detail).
  Status: **closed 2026-12-11 11:27.** Cause: H1. Fix (D008): `Functions/fcn_VSkel_polytopeFindUnitDirectionVectors.m` is both-form; a vertex matrix runs d183829's 2D code (`fcn_INTERNAL_findUnitDirectionVectors2D`, with its own small plot). Guard: BUG cases 90001 and 90002 in `script_test_fcn_VSkel_polytopeFindUnitDirectionVectors.m` (pass). Measured: the line-284 error is gone from all 17 test scripts; totals 106 pass / 110 fail (were 100 / 116). No new rule needed.

- B002 2D functions call `fcn_VSkel_plotPolytopeDetails` in its old nine-input form   (reported 2026-12-11 11:28 by Claude, W008)
  Symptom: "Too many input arguments" at `fcn_VSkel_plotPolytopeDetails` line 151 (`narginchk(1,5)`); 33 failing test cases.
  Expected: plots from FindEnclosedSpheres (lines 476, 597), FindMaxEdgeCut (221, a 7-input call; 283), FindMinimumEnclosedSphere (276) and MergeIntersectingVertices (354, 377) draw, as at d183829.
  Repro: `runtests('script_test_fcn_VSkel_polytopeFindEnclosedSpheres')`, any case with a figure number.
  H1 (confirmed by reading): from 3a3feba (2025-05-28) the function takes (polytope or vertices, faceVectorsToPlot, vertexVectorsToPlot, plot_formatting, fig_num); the 2D callers were not changed. Also its matrix input is broken: line 269 reads `polytopeStructure.polyPatch` when no structure was given.
  Fix (D009, Q013 B): the 7 calls use the five-input form, flags in `plot_formatting` (FindEnclosedSpheres, FindMaxEdgeCut, FindMinimumEnclosedSphere, MergeIntersectingVertices, whose `vertexLabelsColor` field became `vertexLabels_Color`); the vertex-matrix path of `fcn_VSkel_plotPolytopeDetails` skips structure-only lines and uses edge midpoints. Guard: BUG case 90001 in its test script. Status: **closed 2026-12-11 11:35** (full run: 193 pass / 29 fail; the line-151 error gone).
- B003 `fcn_VSkel_plotPolytopeDetails` asks `fcn_VSkel_polytopeFindUnitDirectionVectors` for 3 outputs; it has 4   (reported 2026-12-11 11:28 by Claude, W008)
  Symptom: "Index in position 1 is invalid" at line 478 (non-convex markers); 18 failing test cases.
  Expected: non-convex vertices marked.
  Cause: b998ff8 (2026-03-08) added `unit_vertex_projection_vectors` as the second output; line 315 kept three outputs, so the cut vectors were read as the non-convex flags.
  Fix: line 315 asks for all four outputs. Status: **closed 2026-12-11 11:35** (full run: 193 pass / 29 fail; this cause gone).
- B004 `fcn_VSkel_polytopeFindEnclosedSpheres` line 287 passes `fig_num`, which exists only when plotting   (reported 2026-12-11 11:30 by Claude, W008)
  Symptom: "Unrecognized function or variable 'fig_num'"; 32 failing test cases.
  Expected: the call to `fcn_VSkel_findEdgePermutations` runs without a figure.
  Fix: passes `debug_fig_num`, as the call at line 332 does. Status: **closed 2026-12-11 11:35** (full run: 193 pass / 29 fail; this cause gone).
- B005 `fcn_VSkel_plotPolytopeDetails` errors when the figure already has axes   (reported 2026-12-11 11:33 by Claude, W008; found once B002 let the 2D plots run)
  Symptom: "Unrecognized property TileArrangement for class matlab.graphics.axis.Axes" at line 368; 39 failing test cases.
  Cause: the rescale check asks the figure's child for `TileArrangement`, which only a tiled layout has.
  Fix: asks only a single child that has that property. Guard: BUG case 90002 in its test script. Status: **closed 2026-12-11 11:35** (full run: 193 pass / 29 fail; this cause gone).
- B006 `fcn_VSkel_plotPolytopeDetails` vertex-matrix path passes `'.-'` as `LineStyle`   (reported 2026-12-11 11:33 by Claude, W008)
  Symptom: "'.-' is not a valid value" at `fcn_INTERNAL_plotND` line 567; 18 failing test cases.
  Fix: the style is split into `LineStyle` and `Marker` (`fcn_INTERNAL_splitLineSpec`). Guard: BUG case 90001. Status: **closed 2026-12-11 11:35** (full run: 193 pass / 29 fail; this cause gone).

- B007 `fcn_VSkel_polytopeFindVertexSkeleton` has debug mode forced on, and its debug plot uses an unset `fig_num`   (reported 2026-12-11 11:36 by Claude, W008)
  Symptom: "Unrecognized function or variable 'fig_num'" at line 371; 2 failing test cases. Every call also ran in debug mode (prints, debug figures).
  Cause: line 115 `flag_do_debug = 1;` was left on (commented out in every other function); the debug branch stores its figure as `fig_for_debug`, but the plot uses `fig_num`.
  Fix: line 115 commented out; the debug branch sets `fig_num`. Status: **closed 2026-12-11 11:37** (FindVertexSkeleton's test script 26 of 26; totals 195 pass / 27 fail).
- B008 `fcn_VSkel_polytopeShrinkFromEdges` (and `_fast`) expect the old outputs of `fcn_VSkel_polytopeFindVertexSkeleton`   (reported 2026-12-11 11:36 by Claude, W008)
  Symptom: "Too many output arguments" at lines 227/230; 11 failing test cases.
  Cause: ShrinkFromEdges asks for `[new_vertices, new_projection_vectors, cut_distance]`, the outputs the convex-only function (now `..._2DConvex`) still gives; `fcn_VSkel_polytopeFindVertexSkeleton` was rewritten in 2025 for non-convex shapes and returns `[cut_distance, vertexSkeleton]`, a structure that can hold several polytopes per depth.
  Fix (D010, D011): both functions use `[cut_distance, vertexSkeleton]`, return `[shrunk_polytopes, cut_distance, vertexSkeleton]` (several polytopes when a shape splits), new `flag_keepCollapsed`; the calculation lives in `_fast`; fill gets `is_nonconvex = 1`. Design: `Documents/Documentation_VertexSkeleton_shrinkFromEdges.md`.
  Guard: BUG cases 90001-90004 in `script_test_fcn_VSkel_polytopeShrinkFromEdges.m`.
  Status: **closed 2026-12-11 11:51** (shrink test script 18 of 18; demo runs; full suite 211 pass / 16 fail, no script worse).
- B009 `fcn_VSkel_polytopeFindVertexSkeleton` errors on a two-room "dumbbell"   (reported 2026-12-11 11:47 by Claude, found while probing for B008)
  Symptom: "Too many vertices encountered in constructing polytope" (`fcn_VSkel_polytopeMergeIntersectingVertices`, `fcn_INTERNAL_extractSequence` line 657, after its warning that the sequence loops).
  Expected: the shape splits into two pieces at cut 0.5 (the neck runs from y = 1.5 to 2.5, so it is 1 m wide) and each shrinks to a point.
  Repro: `fcn_VSkel_polytopeFindVertexSkeleton([0 0; 4 0; 4 1.5; 8 1.5; 8 0; 12 0; 12 4; 8 4; 8 2.5; 4 2.5; 4 4; 0 4; 0 0], -1)`; script `Project_VertexSkeleton\scratch\claudeRun_probeSkeletonB008.m`.
  Cause: three faults in `fcn_VSkel_polytopeMergeIntersectingVertices`, all when a shape splits in several places at one cut: its "already done" list marked the wrong vertices, its walk around the boundary could loop forever, and several points landing on one edge were not put in order. A fourth, found with an off-center neck and a comb: two vertices landing on one spot of a straight wall were not merged, which gave NaN directions.
  Fix: the boundary is listed once as point IDs and cut apart wherever a point is visited twice. Expected result corrected: the neck also stays, as a line segment, until cut 3 (the library's own rule for parallel edges).
  Guard: BUG cases 90001 and 90002 in `script_test_fcn_VSkel_polytopeFindVertexSkeleton.m` (15 shapes, area at every depth against MATLAB's `polybuffer`), 90001 in the merge function's script. Cases 4004 and 4005 differ from `polybuffer` by up to 0.57 on purpose: a sharp tip hits a wall there, and `polybuffer` lets it go on through; away from the tips they agree to 1.4e-7.
  Status: **closed 2026-12-12 05:51** (full suite 241 pass / 0 fail).
- B010 `fcn_VSkel_findEdgePermutations` fails when each vertex's edge IDs are given as a column   (reported 2026-12-11 12:04 by Claude, W008)
  Symptom: "Unable to perform assignment because the size of the left side is 30-by-2 and the size of the right side is 60-by-1" at line 436; 8 test cases.
  Expected: the documented input form (header: "each cell contains a column vector") works.
  Repro: `c = {[3;1];[1;2];[2;3]}; fcn_VSkel_findEdgePermutations(c, 3, -1)`; the 2D cases of `script_test_fcn_VSkel_findEdgePermutations.m`.
  Cause: the code needs rows (`cell2mat` at line 433 must give V-by-2; the 3D branch at line 506 joins side by side). The real caller, `fcn_VSkel_polytopeFindEnclosedSpheres` line 280, passes rows, so only the documented column form fails.
  Fix: accept rows or columns (each cell made a row first), header corrected. Guard: BUG case 90001 in its test script. Status: **closed 2026-12-11 12:06** (its test script 19 of 19; full suite 222 pass / 7 fail).
- B011 Test case 7001 of `script_test_fcn_VSkel_findEdgePermutations.m` uses `unit_normal_vectors` without calculating it   (reported 2026-12-11 12:04 by Claude, W008)
  Symptom: "Unrecognized function or variable 'unit_normal_vectors'" at line 228.
  Cause: the case is a copy of code from `fcn_VSkel_polytopeFindEnclosedSpheres`, which wraps five variables in cells; the test never made them.
  Fix: the case calculates the normals with `fcn_VSkel_polytopeFindUnitDirectionVectors(vertices, -1)` and wraps only what it uses. Guard: the case itself. Status: **closed 2026-12-11 12:06** (case 7001 passes).
- B012 `fcn_VSkel_plotPolytopeDetails` quiver size mismatch for 2D structures   (reported 2026-12-11 12:38 by Claude, W008)
  Symptom: "The size of X must match the size of U" (quiver line 61, from `fcn_INTERNAL_quiverND` via line 504); test cases 1 and 3 of `script_test_fcn_VSkel_plotPolytopeDetails.m`.
  Cause (measured, `Project_VertexSkeleton\scratch\structureSizesB012.txt`): for a 2D structure the function anchors face vectors at edge midpoints, but (1) the two test cases gave one vector per polygon (2) instead of one per edge (6), and (2) the function sized the midpoints by the vertex count, which is wrong when polygons share vertices (case 3: 6 edges, 4 vertices).
  Fix (D012, Q018 A): the function counts the edges; the header says a 2D face is an edge; the two cases give one vector per edge. Guard: BUG case 90003.
  Status: **closed 2026-12-11 12:40** (plotPolytopeDetails test script 11 of 12, the one left is the line-483 bug; full suite 225 pass / 5 fail).
  Found on the way: two failures inside `fcn_INTERNAL_findFacesForEachVertex`, now B014 (line 405) and B016 (line 483, the one-point case). Polygons that share vertices failed at the same line 483 for another reason: B015.
- B013 `fcn_VSkel_polytopeFindVertexSkeleton` adds leftover polytopes a second time   (found 2026-12-12 by Claude, with B009)
  Cause: when a line segment shrinks to a point, the structure of an earlier split was reused, its other pieces included. Fix: start from an empty structure. Guard: BUG case 90001 in its test script. Status: **closed 2026-12-12 05:51**.
- B014 Several 2D polygons in a cell array fail in `fcn_VSkel_polytopeFindUnitDirectionVectors` (line 405) and give wrong rows in `fcn_VSkel_polytopeFindEnclosedSpheres`   (found 2026-12-11, W008)
  Cause: the first function lost its cell input in 3a3feba (2025-05-28); the second read the later polygons' vectors one row off and tested each vertex only against its own polygon. Fix: the cell form is back; each vertex is tested against the edges of all polygons, numbered on from one polygon to the next. Guard: BUG case 90003 (directions); case 2001 of the EnclosedSpheres script, with hand-worked radii. Status: **closed 2026-12-12 05:51**.
- B015 2D structures whose polygons share vertices fail   (found 2026-12-11, W008)
  Cause: one edge into and out of each vertex was assumed. Fix: one pair, and one direction, per polygon; the directions come as a cell array when vertices are shared, as in 3D; `fcn_VSkel_plotPolytopeDetails` draws them. Guard: BUG case 90004 in both functions' scripts. Status: **closed 2026-12-12 05:51**.
- B016 A polygon that repeats its first vertex keeps the repeat as an extra vertex, so one point cannot be plotted   (found 2026-12-11, W008)
  Cause: `fcn_VSkel_polytopeFillStructureFromVertices` copied the first polygon's vertices with repeats. Fix: repeats removed. Guard: its BUG case 90001; plotPolytopeDetails case 1002. Status: **closed 2026-12-12 05:51**.
- B017 A vertex on a straight wall has no direction, for a 2D structure   (found 2026-12-12, W008)
  Fix: it moves along the wall's normal. Guard: BUG case 90005 in the UnitDirectionVectors script. Status: **closed 2026-12-12 05:51**.
- B018 Two test cases did not match the functions they test: plotVertexSkeleton case 1001 (inputs from before 2025-05-15) and FillStructure case 2005 (checked normal vectors the function does not give)   (found 2026-12-11, W008)
  Fix: the cases were corrected; 2005 now checks hand-counted sizes. The functions did not change. Status: **closed 2026-12-12 05:51**.

- B019 `fcn_VSkel_fillPolytopeFieldsFromVertices` fills `xv`, `yv`, `distances`, `mean` and `area` from the input's vertices even after turning a clockwise shape counter-clockwise   (found 2026-12-13 12:08 by Claude, reading for W009)
  Symptom: for a clockwise square, `vertices` is turned but `xv`/`yv` keep the clockwise order. Fix: those fields use the turned vertices. Guard: BUG case 90002 in its test script. Status: **closed 2026-12-13 12:12**.

- B020 `fcn_VSkel_polytopeCentroidAndArea` gives a wrong centroid for a clockwise shape   (found 2026-12-13 by the W006 agent)
  Symptom: when the signed area is below 0 it returns the mean of the corners, which is right only for symmetric shapes (the TEST case's square passes by luck); with a figure number it errors on unset `Cx`, `Cy`. Expected: the same centroid in either direction. Repro: a clockwise four-sided shape, `flipud([0 0; 4 0; 4 2; 0 6; 0 0])`: area 16, centroid (5/3, 13/6); the old code gave (2, 2). (Corrected 12:48: the triangle first given here cannot show the fault, since a triangle's centroid is the mean of its corners.) Fix: the centroid divides by the signed area, so direction no longer matters; the plot draws the Centroid output. Guard: BUG cases 90001, 90002 in its test script. Status: **closed 2026-12-13 12:48** (job C of W010 part 1).

- B021 `fcn_VSkel_polytopeFindVertexSkeleton` errors on a repeated vertex (an edge of length 0) and on a clockwise outer loop   (found 2026-12-13 13:03 by the test-shape helper, TEST 20007 of `script_test_fcn_VSkel_loadTestShape.m`)
  Symptom: "Input matrix must not contain NaN or Inf values" inside `rank`. Shapes: `repeated vertex`, `clockwise input` in `fcn_VSkel_loadTestShape`. Fix (D021): the clean-up drops repeated vertices and turns a clockwise outline with warning `VSkel:loopClockwise`. Guard: BUG case 90003 in the skeleton's test script. Status: **closed 2026-12-13 13:42**.
- B022 The skeleton's tolerances do not scale with the shape   (found 2026-12-13 13:03, same test)
  Symptom: `small coordinates, scaled` (the two rooms scaled by 1e-6) loses its last event at 3e-6; a fixed tolerance does not shrink with the shape. Fix (D021, Q037 A): tolerances are 1e-10 times the shape size. Guard: BUG case 90004. Status: **closed 2026-12-13 13:42**.
- B023 Two events 1e-9 apart come back as one   (found 2026-12-13 13:03, same test)
  Symptom: `two rooms, 1e-9 apart` gives one event at 2 instead of 2 and 2+1e-9. Decision (D021, Q037 A): expected for a 10-unit shape (tolerance about 1.2e-9); the helper's expected cuts now say so. Guard: BUG case 90004. Status: **closed 2026-12-13 13:42** (as intended behaviour).

## Finished cards
*Cards moved here when finished (skill session-handoff, cards.md), shortened to their outcome.*
- **W041 The library needs nothing but MATLAB** (G3). No IVSG library needed: GeometryClass's uses made internal (W040), every DebugTools input check replaced by `fcn_VSkel_checkInput` (in the arguments block for required inputs; about 0.2 against 28 µs a call), the demo's own path setup and menu instead of the IVSG bootstrap, `Installer/` removed, `dependencies.json` kept as `[]` (D053-D057). Released in VSkel_2026_12_16b (5844282).
- **W043 The 3D code is set aside for a future 3D repo** (G1). Whole copies of the eight functions that held 3D code, and their test scripts, in `Archive3D/` (never on the path); the 3D branches cut out of the live functions; 3-column input refused (D060). 165 skeletons identical before and after. Released in VSkel_2026_12_16b.
- **W038 EnclosedSpheres stops calling rank** (G1). All three-wall systems solved at once by Cramer's rule; 165 skeletons identical; the 65 test-shape skeletons 1.12 s to 0.76 s (a snapshot). Released in VSkel_2026_12_16b.
- **W036 The release clean-up answered on 2026-12-15** (G3). Tasks (2)-(5) done and released in VSkel_2026_12_16: the figNumPositional rename, the README's "Plotting and animation options", the demo explanations reviewed, the change request to MapGen. Task (1), staging the 3D code, is replaced by card W043 (cut out and set aside; Q134 B, D060); its "helpers" plan (Q123 A) is dropped.
- **W028 A fresh clone installs and runs the demo on Sean's outside computer** (G3). Bootstrap v1.5 released in VSkel_2026_12_15; T007 passed on the outside computer, the one that had the bug (Sean, 2026-12-15 11:02: "Card #1 was completed and passed last night, on another computer (the one that had the bug originally)"). B024 closed. (Since W041 the demo no longer installs anything.)
- **W017 The weighted skeleton says plainly where it is defined** (G1). Gating built 2026-12-15 (D050): parallel walls of different weights merged by `ParallelWeightRule`, `skeletonInfo` with `Zone`, warnings for nearly parallel walls and unequal head-on squeezes; released in VSkel_2026_12_16. Closed by Sean (Q130 A, 11:14); holes moved to card W042; T011 (the design and code review) still stands.
- **W012 The input clean-up runs without polyshape** (G1). Closed, not done (Q131 A, 11:14): the clean-up only fixes poorly entered shapes and runs once per skeleton call, never in the event loop; never timed. Reopen only if a profile shows it is a large share of a skeleton call.
- **W031 The four small faults found overnight are fixed, each with a BUG case** (G1). B028, B029, B031 fixed with BUG cases; B030 fixed by reading only (no 3D call reaches it). Fixed 2026-12-15 05:15-05:23; released in VSkel_2026_12_16 (9b97833, MRG7). Full B-items under "Closed bugs".
- **W032 The stored skeleton of demo 8 is a library function pair** (G1). `fcn_VSkel_storeSkeleton` and `fcn_VSkel_shapeAtCut`, written by a subagent and checked by Claude: 16 of 16 and 21 of 21 tests pass; demo 8 calls them; README lists them. Not done: the polybuffer-in-steps test of the card's How (an area check against the skeleton stands in). Released in VSkel_2026_12_16.
- **W033 The slowest step, the maximum edge cut, is vectorized** (G1). `fcn_VSkel_polytopeFindMaxEdgeCut` solves all edges at once in closed form, with PathClass's own test and tolerances; same results on all 58 test shapes; TEST 20011 compares with the PathClass call on 55 shapes. Snapshot (L002): edge cut 0.026 s to 0.003 s, all skeletons 2.07 s to 1.87 s. Not done: random shapes. Found: the slowest step is now EnclosedSpheres (Q122); dropping PathClass waits on Q121. Released in VSkel_2026_12_16.

## Done (last two weeks)
- [x] Transfer test of the repo to the organization account, 2026-12-16 04:29-04:50 (Sean's request): `Documents/TransferErrors.md`, 10 findings (TE1-TE10) in the kit setup; the fresh-copy MATLAB check on the new clone is identical to 12-15 (733 pass, 0 fail, all demos, 450 random shapes).
- [x] MRG10, the records branch `claude/2026-12-15-VertexSkeleton-records2`, merged as 3a65497 (#9) by Sean, 2026-12-15 about 12:43 PM.
- [x] Standalone, 2D-only release merged as 5844282 (#8, MRG9) and released as VSkel_2026_12_16b by Sean, 2026-12-15 about 12:34 PM (tag checked 12:35; the merged files are identical to branch commit e75689f): W041, W043, W038.
- [x] MRG8 merged as 234570b (#7), return point R001 tagged `VSkel_2026_12_15_R001_standalone`, 2026-12-15 about 10:00 AM.
- [x] W040 GeometryClass dropped (Sean, 2026-12-15 09:26): `fcn_geometry_plotCircle` replaced by an internal `fcn_INTERNAL_plotCircle` in EnclosedSpheres and MinimumEnclosedSphere, `fcn_geometry_findPlaneNormal` by an internal copy in UnitDirectionVectors' 3D branch (not reachable, not tested); `dependencies.json` is `[]`. Fresh copy with no `Utilities/`: only DebugTools installed, 732 of 732 pass (`scratch\claudeRun_freshNoGeometryW040.m`, `freshNoGeometryW040.txt`, 09:30).
- [x] W039 PathClass dropped from `dependencies.json` (Q121 B, D051), 2026-12-15 08:18: a fresh copy with no `Utilities/` installed DebugTools_2026_12_14 and GeometryClass_v2026_06_01 only, PathClass not on the path, and every test script passed, 732 of 732 (`scratch\claudeRun_freshNoPathClassW039.m`, `freshNoPathClassW039.txt`). README Dependencies and CLAUDE.md updated. Left: the outside computer (T007) will also show it.
- [x] Unattended run #2 merged as 9b97833 (#6, MRG7) and released as VSkel_2026_12_16 by Sean, 2026-12-15 about 8:10 AM (tag checked 08:11): W031, W032, W033 finished; W017 gating, W034 demo 9 and W036 tasks 2-5 in it.
- [x] Overnight run merged as 489b5c8 (#5) by Sean, 2026-12-15 4:39 AM (MRG6): W014, W029, W030 done; W017 design; B025, B027 closed. (The items below that say "on branch claude/2026-12-15-VertexSkeleton-next" are in it.)
- [x] W014 Outside checks and code coverage, finished 2026-12-15 04:31: TEST 20023 (erosion by a disk: round polybuffer equals the skeleton on convex shapes, and is larger by exactly c^2*(tan(b) - b) per inward corner before the first event) and 20024 (an eroded image of pixels); the coverage report (MATLAB's CodeCoveragePlugin): every unreached line range of the 28 functions either got a TEST case (38 new cases) or is noted in that function's TO-DO as debug printing, a switched-off debug plot, a 3D path or unreachable; coverage now 71-100% (the lowest are the old convex-only method and the 3D direction code). Suite 687 pass, 0 fail (`scratch\testW014.txt`). Found: B028, B029. The test that failed only under coverage was a warning test that needs warnings on; fixed in the test. On branch `claude/2026-12-15-VertexSkeleton-next`.
- [x] W030 Every file on IVSG template v1.5, finished 2026-12-15 03:32 (Q090 A): main demo v1.6 and release line v1.5 (the demo's layout outside the bootstrap was already v1.6; its released history entry moved to the README's release notes); all 28 functions function v1.1, the 12 that plot now giving their axes handle to every plotting call (5 deliberate gca/gcf lines left where a function draws into "the current figure" when none is given); test scripts already v1.2. Full suite 647 pass, 0 fail (`scratch\testW030.txt`). Found, not fixed: `fcn_INTERNAL_plotND` in plotPolytopeDetails calls plot3 with x and y only (3D would error); `lines` with no argument in polytopeFillStructureFromVertices reads the current figure's colormap. On branch `claude/2026-12-15-VertexSkeleton-next`.
- [x] W029 The sliver on finely detailed outlines explained, finished 2026-12-15 02:59: not a skeleton bug. Sean's scaling test (D047) showed the skeleton exact at any scale and polybuffer with its own rounding; polybuffer applied in small steps agrees with the skeleton, so one polybuffer call (all walls offset at once, then merged) is what loses the sliver. Closes B025 and B027 (the same cause). Guard: BUG case 90005 in the skeleton's test script. On branch `claude/2026-12-15-VertexSkeleton-next`.
- [x] Release VSkel_2026_12_15 (MRG5, merged as 6896adb #4; released by Sean, tag checked 2026-12-15 02:28): W025 timing demos 7-8, W020 plot labels, bootstrap v1.5 (W028), B026, the work queue as cards
- [x] W020 Label options for the plotting tools, finished 2026-12-15 2:01 AM (T010b passed: "The inheritance of vertices is intuitive and seems to work well"; D040-D045). New `fcn_VSkel_plotLabels` (corner, edge and c/e labels; LabelTracking 'original' or 'inherit' by Sean's minimum rule; LabelShrink, 7 pt minimum) and `fcn_VSkel_polytopeFirstOutwardCut`; the animation's FrameCuts (negative cuts grow the shape), ShowLeftovers and labels; `plotVertexSkeleton` labels, thinner paths, dashed event outlines, legend. Design and Figures 1-10: `Documents/Documentation_VertexSkeleton_labelOptions.md`. On branch `claude/2026-12-14-VertexSkeleton-W025-timing` (13eed9c and the next commit).
- [x] W025 Timing demos, finished 2026-12-14 11:57 PM (T008 passed for demo 7, T009c for demo 8; D034-D039, L002): menu demo 7, `script_demo_VSkel_timing.m` (a robot probing a field of bushes mapped beforehand: reusing their skeletons against finding them again), and menu demo 8, `script_demo_VSkel_methods.m` (four questions for the skeleton, polybuffer and an eroded image: same shape, faster with and without pre-computing, the first split; the skeleton stored with its loops chained once per stretch; a tiled summary). Designs: `Documents/Documentation_VertexSkeleton_timingDemo.md`; explanations `Documentation_VSkel_DemoExplanation_timing.md` and `..._methods.md`. Commits 00f192a, 4dd656f, 9aa25f3, f5164d6 on branch `claude/2026-12-14-VertexSkeleton-W025-timing`. B027 found while measuring (open).
- [x] T008 Demo 7 (timing) reviewed by Sean, 2026-12-14 5:41 PM: "The demo of the timing test looked really good" (he first wrote T007 by mistake and corrected it at 5:42 PM: "T007 was not done, and that's simply because we haven't released yet")
- [x] Hotfix release VSkel_2026_12_14b: `Installer/` from DebugTools_2026_12_14, README install steps and Troubleshooting (MRG4, merged as 21a5ed7 #3; released by Sean, tag checked 2026-12-14 13:14; D033)
- [x] Release VSkel_2026_12_14 (MRG3, merged as 8d2b582 #2; released by Sean, 2026-12-14; D032)
- [x] W027 DebugTools request REQ_VertexSkeleton_W027: Done as release DebugTools_2026_12_14 (13:06). Checked here: the receipt's Check line (`fcn_DebugTools_autoInstallRepos.m` line 470, makeValidName) is in this repo's `Installer/` after a run took the release; a fresh copy in a hyphen-named folder, no Utilities, ran twice with no error (13:08, `scratch\reproB024d.txt`). Taken into hotfix VSkel_2026_12_14b (2026-12-14)
- [x] Sean's task: the 13 BreakDataIntoLaps images (and the two hand sketches) deleted from `Images/` by Sean; the root `*_OLD.m` files and `vGraphAnimation.gif` removed by Claude at Sean's word (Q048, Q049, D031; 2026-12-14)
- [x] T003 closed without a run: its demo, `script_demo_VSkel_shrinkFromEdges`, was removed for the release (Q046 A, D030; 2026-12-14)
- [x] W021, W022, W023, W024 The six menu demos as panels in one style (`fcn_VSkel_demoPanels`: back/forward, slower/faster, panel and step count; original area light gray, shape at a cut blue, holes and outside white; collapsed pieces as thick as their walls); walkway's three labelled cases with two new test shapes; weighted demo's thick walls and gray comparison skeleton; demo 7 off the menu (Q040 A); explanation files cite panels and steps. T004 (06:41), T005 (09:42, D027), T005b/T006 (11:13, D028) by Sean; full check 603 pass / 0 fail / 0 warnings (commits 75b35c5, 6fe4126, 3435c12, and the D028 fix; 2026-12-14)
- [x] W019 Six new menu demos with explanation files (3b05c80, 2026-12-14; T004 by Sean 06:41)
- [x] W015 Weighted straight skeleton: prototype (rectangle with a dangerous wall), then `fcn_VSkel_polytopeFindWeightedSkeleton` for one loop, convex or not; weights 1 equal the library on all 41 single-loop test shapes; random weights pass the exact checks (edges on moved lines, dA/dt); README sections "5. The weighted straight skeleton" and "Background and Literature" (17 checked references). Full suite 568 pass / 0 fail / 0 warnings (branch `claude/2026-12-13-VertexSkeleton-W015-weighted`, 2026-12-13 15:30; D023); rest is W017
- [x] Sean's task: the root copy of `script_test_fcn_VSkel_all_stdout.txt` deleted by Sean (seen 2026-12-14 05:25 in git status; its removal goes into the W019 commit)
- [x] W018 Weight colors: `wallIndex` per face in the weighted skeleton; animator options `Weights`, `WeightColors` ('blues', 'greenred'); edges in their wall's color, paths in the average of their walls' colors; examples in the README section 5 (Sean, 17:20 and 17:52; 2026-12-13 17:52; full suite 577 pass)
- [x] W016 `fcn_VSkel_pruneVertexSkeleton`: dead-end branches removed, the warehouse walkway shown to Sean (2026-12-13 15:12; D023)
- [x] W002 README rewritten for VertexSkeleton in the IVSG layout: about, installation, directories, dependencies, "How the shrinking works" in four sections (convex, non-convex, holes, clean-up) each with an animated GIF made by the library (`Images/VSkel_*.gif`), the functions by group, usage with a worked example (run as written: it works), Future work (D017, D020); the Laps images listed for Sean to remove (2026-12-13 14:15)
- [x] W007 Demo `script_demo_VSkel_shrinkFromEdges` rewritten to the template's demo rules: one narrating figure, goal, setup, steps, summary, 2.5 s per step, nothing printed; the showcase floor plan and the ring (a hole); its old checks were already in the shrink test script (2026-12-13 14:08; T003 for Sean to judge)
- [x] W010 Vertex skeletons of 2D shapes with holes: output `Vertices`+`Faces` with converters, the test-shape helper (58 shapes), holes joined and split in the merge, pieces with holes in the skeleton, the clean-up `fcn_VSkel_polytopeCleanLoops` (D015, D016, D021), holes drawn and kept by readers; B021-B023 fixed. Full suite 511 sections pass / 0 fail / 0 warnings (branch `claude/2026-12-13-VertexSkeleton-W010-holes`, 2026-12-13 13:42); outside checks left as W014
- [x] W013 Fast mode in the three plotting functions plots into the current figure; plotPolytopes returns its figure for an axes handle (2026-12-13 13:00, commit 8111fa2)
- [x] W006 All 18 `fcn_VSkel_*` functions take Name=Value options (`FigNum` last) and still accept the old positional calls; each test script checks both forms give the same results and that an input given both ways is an error; fast-mode cost at most 1.83x on the smallest function (microseconds), about equal elsewhere. Full suite 398 sections pass / 0 fail / 0 warnings, demo runs (branch `claude/2026-12-13-VertexSkeleton-W006-nameValue`, 2026-12-13 12:38; D020)
- [x] W009 Small faults fixed, each with a BUG case: no printing unless debugging (FindEnclosedSpheres, fillPolytopeFields); unit-length projection vectors for structures; 2D arrows take their formatting and every structure vertex gets a ghostline (plotPolytopeDetails); also B019. Full suite 358 sections pass / 0 fail / 0 warnings (branch `claude/2026-12-13-VertexSkeleton-W009-smallFaults`, 2026-12-13 12:12; D020)
- [x] W003 Migration toward the IVSG template finished: all 18 test scripts on test-script template v1.2 (17 restructured, `_fast` new), the `plotPolytopes` header example fixed; full suite 355 sections pass / 0 fail / 0 warnings, demo runs; the README stays W002 (branch `claude/2026-12-13-VertexSkeleton-W003-testLayout`, 2026-12-13 11:57; D013, D019; migration design section 6)
- [x] W011 New function `fcn_VSkel_animateVertexSkeleton` (animated GIF of a 2D shape shrinking: about 10 s, 0.6 s pause where the number of branches changes, 1.5 s where the number of pieces changes, ghost outlines), in the template's form (Name=Value options); its test script 18 of 18; full suite 259 pass / 0 fail (branch `claude/2026-12-13-VertexSkeleton-W011-animation`, 2026-12-13 10:55; D014)
- [x] W008 Test failures that predate the migration fixed: 241 pass / 0 fail, no warnings (baseline 91 / 125); B001-B018 closed. No 3D test fails either; the unfinished 3D case 3009 in `script_test_fcn_VSkel_polytopeFindUnitDirectionVectors.m` has been commented out since 2025-10-02 (branch `claude/2026-12-11-VertexSkeleton-W008-fix2D`, 2026-12-12; D007)
- [x] W004 Demo moved to the IVSG template v1.4 (bootstrap v1.3), dependencies.json, Installer/, DemoScripts/; T001 passed (branch `claude/2026-12-11-VertexSkeleton-template-v1.4`, 2026-12-11; D005)
- [x] W001 CLAUDE.md sections drafted and revised after Sean's review (uncommitted, 2026-12-11; D002, D004)
- 2026-12-11 Project set up from Claude_BrennanStarterKit (core, matlab).
