# Transfer test: VertexSkeleton after the move from a personal account to an organizational account

Written by Claude on 2026-12-16 at 4:31 AM (clock read just before writing), for Sean Brennan.
Scope: the kit's rules (global `CLAUDE.md`, repo `CLAUDE.md`, `CLAUDE.local.md`), the records in `Documents/Claude/`, the user-level and repo-level settings and hooks, and the twelve kit skills. The library itself was tested afterwards in a separate MATLAB (section 4, passed, 4:50 AM). Nothing in the repo besides this file was changed.

Findings are labelled TE1, TE2, … so they can be named from the chat without colliding with the work queue's IDs.

## 1. What the checkout and account look like now

| Fact | Value | How checked |
|---|---|---|
| Remote | `https://github.com/ivsg-psu/ivsg-psu-PathPlanning_MapTools_VertexSkeleton.git` (organization `ivsg-psu`) | read `.git/config` |
| Branches | only `main` and `origin/main`; no local `claude/…` branches | `git log --all`; `.git/refs` holds only `packed-refs` |
| Looks like | a fresh clone (the handoff says local branches of merged work were left in the old checkout; none are here) | the two lines above (E: inferred) |
| Git author on recent commits | "Intelligent Vehicles and Systems Group (Prof. Sean Brennan)" `67085752+ivsg-psu@users.noreply.github.com` (commits made by GitHub merges) | `git log` |
| Organization policy on the Claude account | `~/.claude/policy-limits.json` is present (an organization policy file); `remote-settings.json` is empty `{}` | read both files |
| Kit version | 0.9 on this computer, 0.9 expected by the repo | start-up hook output |

## 2. What works (verified)

- Kit version check: matches (start-up hook printed "Kit v0.9 (matches this repo)").
- All twelve kit skills are installed in `~/.claude/skills/` with their `.kit_installed` markers, and all twelve appear in this session's skill list. `session-handoff/cards.md`, `matlab-ivsg-style/reference.md` and `repo-migration/reference.md` are present.
- User-level hooks fire: start-up card, start-up text (`kit_session_start.sh`), and the requests list (`kit_list_requests.ps1`; it listed the Templates receipt and the MapGen request).
- The shared requests folder `C:\Users\snb10\Desktop\Claude\Requests` is a working directory of the session and is readable.
- The permission log works: this session's one prompt was written once, as line 100 of `Documents/Claude/permission_requests.tsv` (no duplicate line, although both the repo and the user settings register a PermissionRequest hook).
- Git-ignored files the kit needs came across: `CLAUDE.local.md`, `.claude/settings.local.json`, `Documents/Claude/permission_requests.tsv`.
- Claude's work folder `C:\Users\snb10\Desktop\Claude\Project_VertexSkeleton` is intact: `delete_ready.txt`, `commits\VertexSkeleton\` (newest file `COMMITTED_…2026_12_15_1242…`, none pending), and the four check scripts the handoff names.
- Read-only git commands (`git status`, `git log`) run without prompts.

## 3. Problems found

### TE1 The repo still carries its own pre-v0.9 start-up and message-time hooks (high)
- What: `.claude/settings.json` in the repo still has its own SessionStart hook (prints all of `handoff.md` and 120 lines of `work_queue.md`) and its own UserPromptSubmit hook. Kit v0.9 moved both into the user-level hooks `kit_session_start.sh` and `kit_message_time.sh`; the header of `kit_message_time.sh` says `update_repo_kit.ps1` takes the repo copy out.
- Effect seen this session: the handoff was printed twice, and the repo hook's output (14.9 KB) went over Claude Code's 10,000-character limit and was saved to a file under `~/.claude/projects/…/tool-results/`, which Claude is denied from reading (TE3). Claude saw only its first 2 KB.
- Effect on time stamps: `kit_message_time.sh` stays silent when the repo copy exists, so the user's send time comes from the repo hook's Git Bash `date`, the command the global rules warn has given UTC (it gave the right local time this session, 4:29 AM).
- Fix (Sean): run the kit's `update_repo_kit.ps1` on this repo (dry run first with `-WhatIf`), then check that the two repo hooks are gone. Claude cannot edit `.claude/settings.json` (denied by design).

### TE2 `settings_explained.json` is missing from the user-level settings folder (medium)
- What: the global rules say every pre-approved rule is explained in `settings_explained.json` beside `C:\Users\snb10\.claude\settings.json`. No such file exists there.
- How checked: Glob for `settings_explained*` in `C:\Users\snb10\.claude`: no match.
- Fix: reinstall it from the kit (E: it was not carried over, or the kit installer did not copy it on this account).

### TE3 Claude's auto-memory and saved hook output sit in a folder Claude is denied (medium)
- What: the user settings set `autoMemoryEnabled: true`, and Claude Code keeps memory in `C:\Users\snb10\.claude\projects\<this repo>\memory\`. The same settings deny `Read(~/.claude/projects/**)` (to keep Claude out of other sessions' transcripts).
- Effect: reading `MEMORY.md` was refused this session, so memory can be written but never read back; the saved start-up output of TE1 is also unreadable.
- Fix options for Sean: (a) narrow the deny to the transcript files only and allow `~/.claude/projects/*/memory/**`; or (b) turn auto-memory off, since the kit keeps its record in `Documents/Claude/`. Either way the change is Sean's (permission files are not Claude's to edit).

### TE4 The organization's policy turns off features some kit text assumes (medium; not tested)
- What: `C:\Users\snb10\.claude\policy-limits.json` sets `allowed: false` for remote control, computer use, connector file uploads, connector file downloads, MCP events and product feedback.
- Possible effect (E: not tested): the skill `device-bridge-files` (Claude app, sending files to and from this computer) may stop working if the bridge counts as a connector upload or download; any kit step that relies on Remote Control or cloud sessions reporting back will not work.
- Check: one small device-bridge test from the Claude app on the organization account.

### TE5 The Claude app project must be re-created on the organization account (to check)
- What: `Documents/Claude/claude_app_project_instructions.md` is meant to be pasted into a Claude app project. Projects belong to the account, so a project made on the personal account is not on the organization account (E: inferred, not checked from here).
- Fix: create the "VertexSkeleton" project on the organization account and paste the instructions, replacing `<REPO PATH>` with `C:\Users\snb10\Desktop\GitHubRepos\IVSG\PathPlanning\MapTools\VertexSkeleton`.

### TE6 The folders the rules send Claude to are not on the approved list (medium): SETTLED
- **Settled** (Sean, 2026-12-26, Q213, D089): none of them is added. They collect data for another agent, and other agents should not see the results or change their behaviour because of them.
- What: `CLAUDE.local.md` approves only the repo, the work folder, the requests folder and two read-only repos. The rules also send Claude to:
  - `C:\Users\snb10\.claude\` (`settings.json`, `settings_explained.json`, hooks, skills; settings allow `Read(~/.claude/skills/**)` only);
  - `C:\Users\snb10\Desktop\Claude\Metrics\` (the hooks write there; settings allow reading it);
  - `C:\Users\snb10\Desktop\Claude\Project_Kit\` (`session_markers.json`, `add_kit_to_repo.ps1`, `update_repo_kit.ps1`).
- Effect: this check itself needed a listing of `C:\Users\snb10\.claude\`, which caused a permission prompt and is a folder-access slip (TE10).
- Fix: Sean decides which of these to add to the approved list in `CLAUDE.local.md` (read-only would do for all three).

### TE7 Placeholders never filled in (low)
- `CLAUDE.local.md`: the MATLAB line still reads `<version, e.g. R2025b>; installed at <path>`, and the related-repos line still reads `<related repos named in CLAUDE.md, each with its full path>`.
- `CLAUDE.md` (Git section): "`LargeData/` is backed up by the repo owner, by hand: `<where>`".

### TE8 The handoff is out of date (low; records, not the transfer): RESOLVED
- **Resolved** (noted by Claude, 2026-12-26 22:00): the handoff has been rewritten at each session's end since, and lists none of the items below. They describe 2026-12-16.
- MRG10 is done: `main` (3a65497, "Claude/2026 12 15 vertex skeleton records2 (#9)") holds the records branch, but `handoff.md` and its "Waiting on the user" still list MRG10.
- "Local branches of merged work remain in this checkout" is no longer true in this clone.
- The Templates receipt for REQ_VertexSkeleton_W026 has arrived (status Taken); the handoff still lists it as awaited.
- Not changed by Claude: D061 says Claude starts no work in this repo while the student's branch is open, so the records wait for Sean's word.

### TE9 Git identity on this computer is the organization account (to confirm)
- What: the session's environment details give the git user as "Intelligent Vehicles and Systems Group (Prof. Sean Brennan)" (source: the session's start-up context; Claude did not run `git config`, which the rules deny).
- Effect: any commit Claude makes on a `claude/` branch here would be authored as the organization account. That may be intended; it changes who appears as author on GitHub.

### TE10 Folder-access slip during this check (reported, per the rules)
- At about 4:30 AM Claude listed all of `C:\Users\snb10\.claude\` (one Glob; it showed file-history file names and the name of the credentials file), and read `policy-limits.json` and `remote-settings.json` there. The credentials file was not opened. The folder is not on the approved list (TE6). Recorded in the folder-access log of `CLAUDE.local.md`.

## 4. The library after the transfer: MATLAB check (passed)

Run 2026-12-16 from 4:37 to 4:50 AM, Sean's go-ahead at 4:36 AM, in a separate MATLAB (R2025b Update 7) started with:
`matlab -batch "claudeRun_freshTransfer" -noFigureWindows -sd "C:\Users\snb10\Desktop\Claude\Project_VertexSkeleton\scratch"`.
The script `C:\Users\snb10\Desktop\Claude\Project_VertexSkeleton\scratch\claudeRun_freshTransfer.m` is the W041 full check unchanged except for the copy folder and the output file names. It copies this checkout (without `.git`, `Utilities`, `LargeData`) to a new folder and lets the copy's own demo set everything up, so only MATLAB is on the path. Summary: `scratch\freshTransfer.txt`; full output: `scratch\freshTransfer_output.txt`.

| Part | Result 2026-12-16 (this clone) | Result 2026-12-15 12:14 (old checkout, `freshStandaloneW041.txt`) |
|---|---|---|
| Main demo, menu scripted `9\|q` | ran, 54 s; demo 9 ran; quit worked | same |
| Other libraries on the path | none (DebugTools, PathClass, GeometryClass all 0; original repo 0) | same |
| Test scripts (31) | 733 pass, 0 fail, 20 warnings | 733 pass, 0 fail, 20 warnings |
| Menu demos (9) | all ran; 3 warnings, all in `script_demo_VSkel_weighted.m` | same |
| Random shapes vs `polybuffer`, fast mode | 450 shapes, 0 errors, 0 wrong areas (worst 3e-07) | same |

The library behaves exactly as before the transfer: every line of the summary matches the 12-15 run apart from the dates, the copy folder and the MATLAB version line, which is new in this run. The 20 test warnings and 3 demo warnings were already there on 12-15. They are not new, and this check does not explain them.

## 5. Not checked

- Pushing a `claude/` branch to the organization remote (would show whether the organization's GitHub rules accept Claude's pushes).
- The Claude app side (TE4, TE5).
- `C:\Users\snb10\Desktop\Claude\Metrics\` and `Project_Kit\` (outside the approved folders).
