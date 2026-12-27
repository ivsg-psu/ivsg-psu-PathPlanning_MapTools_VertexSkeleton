# Design: a standalone VertexSkeleton (no other IVSG library needed)

*Can this library run with nothing but MATLAB? Sean, 2026-12-15 09:26: "Let's replace the plot circle function from geometry with a local helper ... The idea is to try to eliminate the geometry library dependence. Also, MATLAB has a decent input checking system now that can verify input arguments. Can we investigate using that instead of debug tools for input verification? The idea would be to turn this into a standalone repo." (W040, W041)*

**Status:** DONE. Built as section 6 plans and released in VSkel_2026_12_16b (2026-12-15; W040, W041). One difference from the plan: `dependencies.json` was kept, as an empty list (D057).

## Review now
- Nothing.

## 1. What it is for
After W040 the repo needs one IVSG library, DebugTools (`dependencies.json` is empty since W040). This file finds what DebugTools is still used for, whether MATLAB's own `arguments` validation can replace its input checks, and what else a standalone repo would need.

## 2. GeometryClass removed (built, W040)
- `fcn_geometry_plotCircle` (3 calls, plots only, in `fcn_VSkel_polytopeFindEnclosedSpheres` and `fcn_VSkel_polytopeFindMinimumEnclosedSphere`) is replaced by an internal `fcn_INTERNAL_plotCircle(axesHandle, center, radius, colour)` in each file. It draws the circle into the axes it is given (the library function took a figure number and drew into its current axes, and also set grid, axis labels and `hold`, which these plots already had).
- `fcn_geometry_findPlaneNormal` (1 call, the 3D branch of `fcn_VSkel_polytopeFindUnitDirectionVectors`, which no input reaches today) is replaced by an internal `fcn_INTERNAL_findPlaneNormal` with the same arithmetic, copied from GeometryClass v2026_06_01. Not testable until a 3D call reaches it (as for B030).
- `dependencies.json` is now `[]`. Check: a fresh copy with no `Utilities/` installs DebugTools only and runs every test script (`scratch\claudeRun_freshNoGeometryW040.m`, result in the Change log).

## 3. What DebugTools is used for today
Found by searching every `fcn_VSkel_*` function, test script and demo for `fcn_DebugTools_` (2026-12-15 09:28).

| Where | DebugTools functions | Kind of use |
|---|---|---|
| 26 library functions | `fcn_DebugTools_checkInputsToFunctions` (about 50 calls; types `1column_of_numbers`, `2column_of_numbers` with row limits, `2or3column_of_numbers`, `positive_1column_of_numbers`, `positive_1column_of_integers`, `polytopes`) | input checks, only when checks are on (not with `FigNum=-1`, nor with `MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS` '0') |
| `fcn_VSkel_polytopeFindEnclosedSpheres` | `fcn_DebugTools_debugPrintTableToNCharacters` | debug printing, switched off in code |
| Test scripts | none | no test checks DebugTools' wording or error identifiers |
| `script_demo_VSkel.m` (the IVSG BOOTSTRAP block, copied word for word from the Templates repo) | `autoInstallRepos`, `addSubdirectoriesToPath`, `cleanPath`, `cprintf`, `menuManageSelections`, `testRepoForRelease` | installing, the path, the demo menu, the release test |
| `Installer/` | DebugTools' installer, copied from DebugTools | the bootstrap's first install |

So the library functions need DebugTools only for input checks. The demo needs it for much more.

## 4. MATLAB's arguments validation against DebugTools' checks (measured)
`scratch\claudeRun_argsTimingW041.m`, log `argsTimingW041.txt`: one function with two inputs (12 x 2 vertices, 4 cuts), called 20,000 times; MATLAB R2025b on this computer; a snapshot, not a target (L002).

| Way of checking | Time per call | Error for a 3-column input |
|---|---|---|
| A. bare `arguments` block, no checks (today's fast mode) | 1.12 µs | (none) |
| B. `arguments` block with validators: `vertices (:,2) double {mustBeNumeric, mustBeFinite}` | 1.55 µs | `MATLAB:validation:IncompatibleSize`: "Invalid argument at position 1. Value must be a matrix with 2 columns." |
| C. bare block + `fcn_DebugTools_checkInputsToFunctions` (today, checks on) | 61.10 µs | `MyFunction:fileNotFound` (a wrong identifier): "The vertices input must have exactly 2 columns." |
| D. bare block + a hand-written `if` check | 1.07 µs | `VSkel:badInput`: our own words |

What this shows:
1. Validators add about 0.4 µs a call; DebugTools' check adds about 60 µs, some 40 times more. The IVSG template keeps the `arguments` block bare, so that checks can be switched off for speed. That reason does not hold for validators, at least at this size.
2. Validators cannot be switched off: `FigNum=-1` and the CHECK_INPUTS flag would no longer skip them. At 0.4 µs this matters little, but it changes what fast mode means.
3. Validators' messages name the input by position, not by name, and give MATLAB's own identifiers. Custom validators (`mustBeTwoColumns(x)` in this repo) would give our own words and identifiers.
4. Every DebugTools type used here can be written as validators: size `(:,2)`, `(:,1)`; `mustBeNumeric`, `mustBePositive`, `mustBeInteger`; row limits and "2 or 3 columns" and "polytopes" as small custom validator functions.
5. Not tested (assumptions): how validators treat a row given where `(:,1)` is declared (MATLAB may refuse it, where DebugTools did too); class `double` in the declaration converts `single` and `logical` inputs silently, so the declarations should leave out the class where that matters; the cost with large inputs.

**The weakest point of switching:** the IVSG template's function layout (MUST 3 of the style rules) asks for a bare `arguments` block and gated checks. Validators here would break that rule for this repo, unless the repo owner records an exception (KIT-D030) or the Templates repo changes the rule for everyone. The measurement above is the evidence a Templates change would need.

## 5. What a standalone repo would take
1. **Library functions:** replace the about 50 DebugTools checks with validators (or hand-written checks), and the one debug print with `fprintf`. Every function's test script is rerun; no test depends on DebugTools' wording (section 3).
2. **The demo:** the IVSG BOOTSTRAP block and `Installer/` are DebugTools. Without them, the demo would set its own path (`addpath` of `Functions/`, `Data/`, `DemoScripts/`) and run its own small menu. But the bootstrap is copied word for word from the Templates repo (MUST 6), so this leaves the IVSG template: a recorded exception, or a "standalone" variant of the bootstrap made in the Templates repo.
3. **A middle way:** the library functions standalone (step 1), the demo still IVSG (bootstrap installs DebugTools for the demo only). Then someone can copy `Functions/` into any MATLAB project and it runs, while the repo keeps the IVSG demo and release tooling.

## 6. Plan (the build, W041)
Decided (D053): validators, the fastest form that still checks (Q125 "A, but faster if possible"); the demo leaves the IVSG bootstrap too (Q126 B); no change requests (Q127 C).

1. ~~W040: GeometryClass out (section 2).~~ 2026-12-15 09:28; verified 09:30 (Change log).
2. **Exceptions written down first.** One line each in `Documents/Claude/style_exceptions.md` (KIT-D030), approved by Sean as repo owner: MUST 3 (bare `arguments` block and gated checks) and MUST 6 (bootstrap block copied word for word, and `Installer/` from DebugTools) do not apply to this repo. Note: the kit's list of things never excepted includes "no edits inside the bootstrap block"; this plan does not edit the block, it takes it out whole, so the repo no longer claims to be on the IVSG template (its "IVSG template release" line says so).
3. **Fastest checking form, measured.** Variants timed as in section 4: size declarations only (`(:,2)`); size plus built-in `mustBe...`; a custom validator function of this repo (`fcn_VSkel_mustBe...`); with and without a class (`double`). The fastest that still refuses every bad input the DebugTools check refused wins. Snapshot only (L002).
4. **One pilot function**, `fcn_VSkel_polytopeCentroidAndArea` (small, 17 tests): its DebugTools checks become validators; `FigNum=-1` then skips only plots and debug printing; its test script passes, with its error cases checking the new error identifiers. Shown to Sean before the rest.
5. **The other 25 functions**, one at a time, each test script after each. Both-form functions (old positional inputs) keep working. The CHECK_INPUTS flag stays only where a check is costly and is not a validator (for example the counter-clockwise check); elsewhere it goes. `fcn_DebugTools_debugPrintTableToNCharacters` becomes plain `fprintf`.
6. **The demo.** `script_demo_VSkel.m` gets its own short setup instead of the bootstrap: add `Functions/`, `Data/`, `DemoScripts/` to the path, set the `MATLABFLAG_VSKEL_*` flags, and a small menu of its own (the `demoList` EDIT HERE block stays the one list; the menu is skipped under `matlab -batch` unless scripted answers are given, as today). `Installer/` and `dependencies.json` are removed (`git rm`, in the merge Sean reviews); `.gitignore` keeps `Utilities/`, harmless.
7. **Words.** README (install: clone and run, no internet needed; Dependencies: none, MATLAB release named), CLAUDE.md (Commands, Layout, Related repos), the demo's header.
8. **Full check with nothing but MATLAB:** a fresh copy, DebugTools not on the path; every test script, every menu demo, the random shapes; then the merge request and a release.

**Progress 2026-12-15 10:07 (Claude):**
- Step 2 done: `Documents/Claude/style_exceptions.md` (commit 5e95a0e).
- Step 3 done (`scratch\claudeRun_validatorVariantsW041.m`, log `validatorVariantsW041.txt`, 10:04): every validator form cost within 0.1 µs of no check (0.88-1.01 µs a call), DebugTools 28 µs. So speed does not choose between them; what they refuse does. DebugTools also refuses NaN, an empty 0 x 2 and `[]`, which no built-in form does. Chosen: one function of this repo, `fcn_VSkel_checkInput(value, type, rowRange)`, used as the validator (`vertices {fcn_VSkel_checkInput(vertices,'2column_of_numbers')}`), with DebugTools' six type names and rules (NaN and empty refused, 'positive' meaning 0 or more, DebugTools' row rule), and one deliberate difference: complex numbers are refused. Its own messages, identifier `VSkel:badInput`. Measured inside its test script: 0.22 µs a call with the check, 0.06 µs without.
- Step 4 done: the pilot `fcn_VSkel_polytopeCentroidAndArea` checks its vertices in the arguments block; the CHECK_INPUTS flag is no longer read there (only DO_DEBUG); new TEST 20005 (five bad inputs refused with `VSkel:badInput`, with and without fast mode). Tests: checkInput 19 of 19, CentroidAndArea 18 of 18, its one caller fillPolytopeFieldsFromVertices 18 of 18.
- Sean's look at the pilot: Q129 A, convert the rest the same way (D056, 10:47). Steps 5-8 followed.

What is lost: DebugTools' release test (`fcn_DebugTools_testRepoForRelease`; this repo's own full-check script stands in), the shared IVSG menu and path cleaning, and automatic updates of the bootstrap from the Templates repo.

## Tests for the user
(none yet; the new demo menu gets one at step 6)

## Open questions

### Question list

- (none open)

## Change log
- 2026-12-15 09:29, Claude: first write, from Sean's request of 09:26 (W040 built, W041 investigated).
- 2026-12-15 09:30: W040's fresh-install check: a copy with no `Utilities/` installed only DebugTools_2026_12_14; PathClass and GeometryClass not on the path; 732 of 732 tests pass (`scratch\freshNoGeometryW040.txt`).
- 2026-12-15 between 9:30 and 9:47 AM: Q125-Q127 answered by Sean by click (D053). As asked:
  - **Q125.** How should the library functions check their inputs? (A) *Recommended:* MATLAB `arguments` validators, with small custom validators in this repo for our own messages; always on, about 0.4 µs a call (section 4); fast mode then skips only plots and debug printing. Needs a recorded exception to the template's bare `arguments` block (MUST 3) until the Templates repo decides. (B) hand-written `if` checks, gated as today by `FigNum=-1` and the CHECK_INPUTS flag: same speed, stays inside the template. (C) keep DebugTools' checks. **Answer:** "A, but faster if possible".
  - **Q126.** How far should "standalone" go? (A) *Recommended:* the library functions need nothing but MATLAB; the demo keeps the IVSG bootstrap (DebugTools installed for the demo and its menu only). (B) all of it, demo included: an own path setup and menu instead of the bootstrap, leaving the IVSG template (a recorded exception). (C) stop at W040: DebugTools stays for the checks. **Answer: B**.
  - **Q127.** Send the timing finding (validators about 40 times faster than DebugTools' checks; DebugTools' wrong error identifier `MyFunction:fileNotFound`) as change requests to the Templates repo and DebugTools? (A) *Recommended:* yes, both, with the timing script. (B) only DebugTools (the identifier). (C) no. **Answer: C**.
- 2026-12-15 09:47, Claude: section 6, the build plan (Q128).
- 2026-12-26 22:00, Claude (card #1, W067): the file still read as a design waiting for Q128; its status is now DONE. As asked:
  - **Q128.** Agree the build plan of section 6? (A) *Recommended:* yes, as written, with the pilot (step 4) shown to Sean before steps 5-8. (B) yes, without stopping at the pilot. (C) change it (say how). **Answer:** none; Sean passed it over, and the build followed A (D055). The pilot was shown and accepted (Q129 A, D056).

## Sources
- MATLAB documentation: function argument validation (`arguments` blocks, size and class declarations, validation functions `mustBe...`).
- `Errata_MATLAB_Templates` function template v1.1 (the bare `arguments` block and its comment "it has no class, size, or validator checks, so it adds little time to each call").
