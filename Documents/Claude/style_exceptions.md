# Style exceptions (approved by the repo owner; see matlab-ivsg-style §5)

| Rule | Path | Reason | Approved by | Date |
|---|---|---|---|---|
| MUST 3 function layout (bare `arguments` block, gated input checks) | Functions/ | a standalone repo (D053, Q125 A "but faster if possible"): inputs are checked by MATLAB `arguments` validators in the block, always on, instead of DebugTools' gated checks; measured 1.55 µs a call against DebugTools' 61 µs (`Documents/Documentation_VertexSkeleton_standalone.md` section 4). The CHECK_INPUTS flag gates only checks that are not validators. | Sean Brennan | 2026-12-15 |
| MUST 6 bootstrap block verbatim (and `Installer/` from DebugTools) | script_demo_VSkel.m | a standalone repo (D053, Q126 B): the demo sets its own path and runs its own menu; the IVSG BOOTSTRAP block and `Installer/` are removed whole, not edited, so the repo no longer follows the IVSG template release | Sean Brennan | 2026-12-15 |
| MUST 3 function layout (FigNum, debug flags, plotting section) | Functions/fcn_VSkel_checkInput.m | the input check every arguments block calls (W041): it must cost almost nothing, so it has no FigNum, no environment-flag reads and no plotting; it never plots. Proposed by Claude with the pilot, 2026-12-15; to be confirmed by Sean at the pilot review (Q129) | (pending: Sean Brennan) | 2026-12-15 |
