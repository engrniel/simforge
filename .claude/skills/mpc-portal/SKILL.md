---
name: mpc-portal
description: >
  Build, maintain, and DEPLOY the Student Grade Portal — a Google Apps Script web app
  (MVC multi-file clasp project /Users/niel/grade-portal) over the MPC class-record Google Sheet.
  Use this skill whenever the user asks to work on, change, fix, add a feature to, version,
  or DEPLOY/ship/publish the grade portal / student portal / LMS, or says "/mpc-portal",
  "deploy the portal", "ship the grade portal", "push the portal". On a deploy request:
  bump the version, add a changelog entry, then run the clasp deploy script which pushes the
  code and redeploys the web app in place (URLs stay the same). Run deploy steps end-to-end.
---

# Grade Portal 🎓🟧

**MVC multi-file Google Apps Script clasp project** at **`/Users/niel/grade-portal`**, bound to the
MPC class-record sheet **`[Master v1.0.0]: MPC_Class Record`**, id
`1yJxI9ss8UrYRvqBKQf8GWmBEuK1yTz4eMoU0gvlIRd4`, bound script id
`1SuA2Y61k3O17RtmQ7WT_ASZ_pQbsmJqS8OEm1H0EAVdY_HQx5tve6xBd`. Owner/teacher:
Engr. John Reniel S. Dimaala — **`dimaala.jrs@mpc.edu.ph`** (the script, the Sheet and the
deployment all live on the mpc.edu.ph account since the Sep 10 2026 migration; `jdimaala@nrdev.ph`
no longer has any role and is gone from `TEACHER_EMAILS`). Orange-on-black theme.

**LIVE URL** (student portal; teacher console = same URL + `?view=teacher`):
`https://script.google.com/macros/s/AKfycbykfFtSRhUkcsdrTfD7PgrkMqTSaIiy9aCYxiRpgD_pJZlNB7BsdEfpfCnNDUKs1a3EVQ/exec`
The PRE-migration deployment (`AKfycbw3LfYf…`, nrdev-owned, bound to the old Sheet
`1TNuiNc7-…`) is a different app on a different spreadsheet — its data does NOT sync. Retire it. See the project
memory `project_student_grade_portal.md` for the full architecture (login, grades, insights,
what-if, LMS, native quizzes, teacher console, prefix→subject map, performance notes).

## File layout (MVC — Apps Script is flat; layers split by file)
Edit the file that owns the concern. Apps Script has ONE global namespace, so moving a function
between files never breaks callers; keep each function in its layer.
- **`Config.gs`** — constants: IDs, base64 logos, `APP_VERSION`, `CHANGELOG`, theme, teacher creds,
  `MATH_SYMBOLS`, subject prefixes, LMS keywords, backup settings.
- **`Util.gs`** — pure helpers, doc-lock, cache-bust, formatting (`norm_`, `gradeMap_`, `round2_`…).
- **Model** — data access: `Model_Supabase.gs` (REST), `Model_Gradebook.gs` (students/subjects/grades/
  groups/ranking incl. `computeGrades_`/`termRating_`), `Model_LMS.gs`, `Model_Quiz.gs`.
- **`Auth.gs`** — teacher/student verification, sessions, OTP gating.
- **Controller** — `Controller.gs` (`doGet` router, triggers `onOpen`/`onEdit`, menus, admin ops,
  backups, and the **view render fns** `renderStudent_`/`renderTeacher_`), `Controller_Student.gs`
  (client-callable student endpoints), `Controller_Teacher.gs` (teacher-console endpoints).
- **Views** — **`Student.html`** and **`Teacher.html`** hold the real HTML/CSS/JS. Server values are
  injected by `renderStudent_`/`renderTeacher_` in `Controller.gs`, which read the file via
  `HtmlService.createHtmlOutputFromFile` and `.split('@@GP_X@@').join(value)`. **Placeholder tokens:**
  `@@GP_LOGO_MPC@@`, `@@GP_LOGO_COE@@` (raw, inside `src="…"`) and the quoted/JSON ones
  `"@@GP_TVIEW@@"`, `"@@GP_APPV@@"`, `"@@GP_CHANGELOG@@"`, `"@@GP_MSYM@@"` (student) /
  `"@@GP_TSELF@@"`, `"@@GP_TSTU@@"`, `"@@GP_CHANGELOG@@"` (teacher). If you add a new server value to
  a view, add a placeholder in the `.html` AND a matching `.split().join()` in the render fn.

> The pre-MVC monolith is archived at `grade-portal/backups/StudentPortalWebApp.monolith-ARCHIVED.gs`
> — reference only; do NOT edit it or copy it back.

## Native Android app — Teacher Console (`~/mpc-teacher`, v5.9.0 API)
A **native** Kotlin + Compose app laid out like Hermes (MainViewModel + repository + models +
`ui/<feature>`), NOT a WebView. It cannot use `google.script.run`, so it posts JSON to
**`doPost`** in **`Controller_Api.gs`**: `{"fn":"teacherX","args":[token,…]}` →
`{"ok":true,"data":…}` / `{"ok":false,"error":…}`. Apps Script answers with a 302 to a
googleusercontent echo URL; the client follows it with a GET (that is the platform).

- **`apiTable_()` is an ALLOWLIST**, built inside a function (a top-level table would capture
  later-file functions as undefined). Every entry must run `requireTeacher_` except the sign-in
  calls (`teacherSendOtp`, `teacherVerifyOtp`, `reportClientError`). hunt.js **R73** fails on an
  unguarded entry, on any name outside the table (`newSession_`, `constructor`, `__proto__`…),
  and if a retired (nrdev) deployment serves data instead of `movedTo`.
- **A new console feature the app should have = add its endpoint to `apiTable_()`** and a
  typed call in `TeacherRepository.kt`. Renaming or reshaping a `teacher*` return value breaks
  the app's Gson models (`data/model/Models.kt`) — check them.
- `doPost` is on the unauthenticated-by-design allowlists in `smoke.js` and `bugs.js` ST2.
- Non-auth failures inside an API call go to the Error log as `api:<fn>` (INC-011).
- **Live-stats fix shipped with it (R74):** `liveStats_` read `rosterFor_(subject).length` —
  an object, so `expected`/`inProgress` were NaN (null on the wire) for every unsplit exam and
  the web tiles showed no "of N" and a blank "in progress". Now counts named, enrolled students.
- App dev never touches the live Sheet: `node ~/mpc-teacher/tools/mock-portal.js` runs the REAL
  `.gs` on hunt.js's in-memory services behind HTTP (prints the OTP). Release: portal deploy
  FIRST, then `~/mpc-teacher/release.sh upload` → Drive › APKs (`1BokGRElp8JTLVoHWG_yy5w1htnX4LqKI`,
  My Drive of jdimaala@nrdev.ph — rclone needs `--drive-team-drive ""`).

## Student login & PIN recovery (one path, v5.6.2)
There is **one** way a student gets a login, and it mints its own PIN — the old three-step
workflow (Generate → maybe Regenerate → Email) silently sent nothing when run out of order,
because a student with no PIN was *skipped* by the button meant to give them one.

- **Students → Student PIN → Release PINs** — `teacherEmailPins(code, subject, mode)`.
  Calls `regenPins_(subject, mode)` FIRST, re-reads the tab, then mails. `mode:'new'` = students
  with no password (safe); `mode:'all'` = everyone **and clears every password**, because a PIN
  does not log in a student who has one, so the email would otherwise be a lie.
- **Send a PIN to one student** / **Reset a student password** — both are
  `teacherSendPin(code, subject, examNo, true)`: clear password → `issuePin_` → lift the login
  lockout → email. The PIN is returned to the browser ONLY when there is no email on file.
- `doGenPins` / `doRegenPins` **no longer exist** in the console; `bugs.js` **SM14** fails if
  either name comes back. The spreadsheet menu keeps `generatePinsMenu` for a cold start.

## Student self-service recovery (v5.8.0) — the code is NOT the sheet's PIN
**Forgot your password?** on the login card is a second, anonymous path, and it is built to be
inert until the student proves the email is theirs. `forgotPassword(examNo)` → 6-digit code into
the **script cache** (`srec_<examno>`, 30 min) → `pinEmail_({selfServe:true})` →
`resetPasswordWithCode(examNo, code, newPassword)` writes the password and signs them in.

**It writes NOTHING on the way out.** The sheet's PIN column is untouched and the password is
NOT cleared — the student's current password keeps working until the code comes back. That is
the whole point: the endpoint is reachable anonymously and examinee numbers are a public
sequence (the same fact behind `lockoutsPaused_`), so a reset that cleared the password up front
would let anyone who can count sign any student out of their own account, on repeat, mid-exam.
**Never "simplify" this into a call to `issuePin_`** — that is the teacher's path, and it clears
the password because a teacher has the student in front of them.

- Throttles: `recsend|` 1 per 2 min · `rechour|` 4/hr per student · `recall` 60/hr portal-wide
  (the Gmail quota is shared with the teacher OTP) · `recfail|` voids the code on the 5th guess.
- A **resend inside the window re-sends the live code**, never a new one — the `teacherSendOtp`
  lesson: minting on resend voids the exact code the student is reading.
- `studentEmail_(st)` (Model_Roster.gs) reads the address off **any** tab the student is on.
  `matches[0]` alone reports "no email on file" for a two-subject student whose address was
  typed on the other tab.
- `pinEmail_` now has **three** shapes: first-login, teacher-reset, and `selfServe`. The
  self-serve body must not say a password was cleared — nothing was (the R71 lesson).
- Both endpoints are on the unauthenticated-by-design allowlists in `smoke.js` AND `bugs.js`
  **ST2**, for the same reason `login`/`setPassword` are. hunt.js **R72** pins the whole flow;
  R70's stray-`MailApp` sweep now covers `Controller_Student.gs` too.

## Per-student exam override (v5.7.0)
`teacherExamOverride(code, subject, quiz, examNo, opts)` is the one call for
"this student, this paper, their own terms". `teacherGrantRetake` is the two-knob
version and delegates to it (with its own `requireTeacher_`, because a guard
inherited from a callee is a guard that can be lost — smoke/ST2 enforce this).

`opts`: `openAt`, `closeAt` (datetime-local strings → `safeTs_`), `minutes`,
`warnings`, `attempts`, `proctor` (`''` | `'on'` | `'off'`), `set` (A–E), `resume`,
`note`. **Every field is optional and blank means "leave the exam's own setting
alone"** — that is what makes the form safe for one change at a time.

- Stored on the grant row (`LMS_QuizGrants`, columns appended not reordered;
  `quizGrantsSheet_` backfills an old sheet).
- `applyGrantMeta_(meta, grant)` overlays it and returns a **copy** — the meta
  comes from a 60s cache shared by every student on that exam, so mutating it in
  place would hand one student's window to the class.
- Read BEFORE the window gates in both `getQuiz` and `acceptExam`; if only one of
  them applied it, a student with their own window is refused at the door by the
  paper they can open.
- `proctor:'off'` ⇒ `proctorRules:{}` and `maxExits:0` — not armed, so nothing is
  warned about, recorded or charged. Only an explicit `'off'` disarms.
- `set` is written through `setStudentQuizSet_` into **LMS_QuizSets**, one row
  upserted. Never `saveQuizSets_` — that replaces the whole class's list and a
  stale builder tab would drop everyone missing from it.
- UI: **Exams → Exam Editor → Retake** (`openOv`, for a student who never sat it)
  and **Student Responses → retake** (`openRtk`, for one who did).

Pinned by hunt.js **R56**/**R58**.

## 0 is a VALUE, not "unset" — the settings where that bites
Several exam settings use 0 to mean *unlimited / no limit / leave it alone*, and the same 0
is the strictest possible value of the comparison that reads it. Getting this wrong ended a
paper on its first exit (INC-018). Current, audited state:

| setting | 0 means | guarded by |
|---|---|---|
| `maxExits` | no limit | `autoSubmitDue_()` / `exitBudget_()` — **the only readers** |
| `maxAttempts` | unlimited | both comparisons sit behind `maxAttempts > 1` |
| `maxOffline` | no limit | `NET.limit > 0 &&` on the client |
| `duration` | untimed | `meta.duration > 0` / `runFor > 0` |
| grant `minutes` | the exam's full duration | `if (g.minutes > 0)` |
| grant `warnings` | leave the exam's own | `if (g.warnings > 0)` |

Rules: **never encode "disabled" as a boundary value of the thing it disables** — use a flag
(`meta.proctorOff`) and resolve it in exactly one function. **Never write `if (x)` for a
numeric setting where 0 is meaningful** — `if (d.maxExits) QMAX = …` silently kept the
browser's default of 3 for a paper with no limit. On the client, `QMAX` opens at `Infinity`
and only ever changes through `qmaxOf_()`; hunt.js **R64** fails on any other assignment.

## Proctoring: what is charged, and what is forgiven
The exit ladder is `every` × `points` × `steps` (default 5 exits = 1 mark, 3 deductions),
and the paper hands itself in at `maxExits` — which is why `maxExits` must be **the ladder's
end** (15), not the legacy `EXAM_MAX_EXITS_` cliff of 3. An exam saved with `maxExits: 3`
deliberately keeps the old cliff and earns no deductions (hunt.js **R42**).

**Only two helpers may decide anything about the budget**: `exitBudget_(meta)` (what to show,
0 = nothing armed) and `autoSubmitDue_(meta, used)` (should the paper end). Reading
`meta.maxExits` directly is how two endpoints came to disagree (INC-018).

**The fullscreen bounce.** The portal runs in a sandboxed iframe, so a `requestFullscreen()`
the browser grants and then drops raises a `fullscreenchange` with no element — identical, to
the handler, to a student alt-tabbing away. An exit within `FS_BOUNCE_MS` (1500 ms) of
entering is forgiven, logged to `LMS_LiveLogs` with how long it held, and **capped at
`FS_BOUNCE_MAX` (3) per sitting** so a device dropping fullscreen on a loop cannot become an
unproctored paper. Pinned by hunt.js **R68**, which drives the real handler over a fake clock.

Note `proctor.fsExits` is sent by the client on submit and read by nothing — do not add to it
and expect it to appear anywhere.

## Incident sweep
`teacherIncidentSweep(code, fromIso, toIso)` — Error log page → *Incident sweep*. Read-only
(hunt.js **R66** asserts zero writes): it matches responses submitted inside a window against
`LMS_QuizGrants` and flags any that carry the signature of INC-018. Reach for this pattern
whenever a fault was live in production — answer "did it cost anyone anything?" from the
record instead of reasoning about it.

## ⚠️ studentMeta_ — the ONLY way to read a paper's settings
`Controller_Student.gs` must never call `getQuizMeta_` directly. A teacher can override the
window, clock, violation budget and proctoring per student, and a **half-applied override is
worse than none**: the paper opens on the granted window and submit refuses on the exam's
own close time, so a student sits an hour and loses it (INC-014, then INC-016).

`studentMeta_(subject, quiz, examNo)` = `applyGrantMeta_(getQuizMeta_(…), liveGrant_(…))`.
All nine per-student endpoints route through it; `bugs.js` **ST4** fails the build on any
direct read. `applyGrantMeta_` returns a **copy** — the meta is a 60s cache entry shared by
everyone sitting that exam.

Two exceptions, both deliberate and commented: `retakeClockLeft_` wants the EXAM's duration
(reading the previous grant would compound each resume), and the teacher-side endpoints have
no student to resolve against.

Resolve each overridable value **once**, in `applyGrantMeta_` — `maxExits` was resolved in
two places that disagreed about a disarmed proctor.

## Exam sets: questions per set
One set is what the gradebook column is **marked out of on row 2** of the class
record, not the paper divided by the number of sets. `teacherColumnMaxes(code,
subject)` returns `header(lower) → max`; `teacherListQuizzes` also carries
`colMax` per exam. `qbSplitPlan_` prefers a typed number, then the column max,
then an even divide (for a column with no max on record). Dividing evenly is how
299 tagged questions became 61·61·61·61·60 and every set disagreed with its own
column. Pinned by hunt.js **R57**.

## Retakes
A retake is a row action on **Exams → Student Responses** (`openRtk` → `teacherGrantRetake`),
not a panel buried in the per-attempt modal. `minutes` is **three-valued** and the blank is the
useful one:

| value | meaning |
|---|---|
| `''` | resume — hand back only the time the first sitting did not use |
| `0` | the exam's full duration, fresh |
| `n` | exactly `n` minutes |

`retakeClockLeft_()` (Model_Quiz.gs) resolves the blank at GRANT time from the `Seconds` on the
response row, so `LMS_QuizGrants` stores a real number a teacher can read back. It returns `null`
for an untimed paper or a clock already spent, and the grant then falls back to the full duration.
`warnings` on the same call is the retake's own violation budget (0 = leave the exam's setting
alone). Pinned by hunt.js **R54**/**R55** — note R55 asserts the client sends the RAW strings:
`parseInt('')` is `0`, which silently means "full duration", the exact opposite of the ask.

## Teacher console pages (the four maps that must agree)
A console page exists in **four** places at once: `T_TABS`, `T_RAIL`, `T_PAGE` and `tTab`'s
`MENU`/`PANELS` — plus a `tb-<key>` button and a `p-<key>` panel. Miss one and the page silently
falls back into the Subjects rail or opens blank; `dash.js` **D3** fails the build if they disagree.

Pages under **Subjects**: `subj` All Subjects · `tins` Insights · `curve` Curving & Simulation ·
`class` Class · `heat` Heatmap. **Students**: `students`. **Exams**: `exam`, `editor`, `resp`,
`live`. **Content**: `activity`, `announce`. **Admin**: `log`, `adstu`, `adsub`, `adcol`, `adsch`,
`addat`, `adsys`, `errs`.

`ov` (Overview) was **removed in v5.6.0** — it was a second table of the same students, and the only
thing it knew that the roster did not was the term ratings. `teacherDirectory` now returns MT / FT /
semestral / equivalent / tier / missing alongside the login state, out of the gradebook it was
already holding, so the Students roster is the overview and the sheet is read once instead of twice.
`loadOverview()` survives as an alias for `loadRoster()` so the six post-write callers still work.

## `mpc` — the test runner (terminal)

```bash
mpc -test      # everything: 5 gates + speed profile + 250-student load sim  (~15s)
mpc -quick     # gates + one load scenario — before a commit
mpc -gates     # the six deploy gates only: qa, smoke, edge, bugs, dash, hunt
mpc -load      # 250-student capacity simulation, sets A–E, 16 scenarios
mpc -perf      # per-feature cold/warm speed profile
mpc -version   # local APP_VERSION vs the live deployment
```

Source `~/.local/bin/mpc`; portal path overridable with `MPC_PORTAL_DIR`. Read-only — every
harness drives the real `.gs` sources against in-memory Google services, so it never touches the
sheet, the deployment or a student record. Exit code is 0 only when every suite passed (safe in a
pre-commit hook); a missing checkout or an unrunnable harness FAILS rather than reporting a clean
sweep. Progress goes to stderr, a `suite|result|seconds` summary to stdout.

**Deliberately NOT in the command registry, `~/.cisco-cli.zsh`, the Terminal-Commands repo or
Confluence** — those are the work/BizTech distribution, and MPC is a teaching side-project
(standing exclusion, /command-creator, 2026-08-17).

`hunt.js` (added v4.19.1) is the sixth gate: an in-memory Sheets mock with a tiny formula evaluator
that drives Model_Roster / Model_Scheme / Model_Curve / Model_Admin / Util and the student exam path
(lockout, attempt caps, retake idempotency, release gate, quiz rename). Its `== Regressions ==`
section pins every bug fixed in the 2026-09-12 sweep — add a `R<n>` case there for any new fix.

**The authoritative correctness gate after ANY edit is the QA harness** — it concatenates every
`.gs` and evaluates it, parse-checks the browser JS inside `Student.html`/`Teacher.html`, verifies
the render placeholder substitution resolves, and tests the grade math:
```bash
node /Users/niel/grade-portal/qa.js   # must print "RESULT: N passed, 0 failed"
```
`deploy.sh` runs this gate automatically and aborts on failure.

## ⚠️ INCIDENT INTELLIGENCE — read before editing redirects/auth/deploy
See **`INCIDENTS.md`** in this skill folder for past production incidents and their prevention
rules. Most important so far:
- **Never build a top-level redirect/URL from `window.location` inside the HtmlService sandbox** —
  it resolves to the `googleusercontent.com/userCodeAppPanel` content URL, not the web-app URL,
  and navigating to it shows a blank page. Get the real URL from the server via
  `ScriptApp.getService().getUrl()`. (INC-001)
- Any one-time/single-use token flow must have a non-blank fallback; keep a `window.onerror`
  on-screen catcher so failures are never a silent blank screen.
- **A log with one writer is not a log.** The Error log held nothing for its whole life because
  `logError_`'s only caller was `reportClientError`, whose only caller was the TEACHER console —
  the student page reported nothing at all. Before trusting any telemetry surface, grep for its
  callers and check they sit on the path you care about. (INC-011)

## HOW THIS SKILL RUNS — an interactive build→confirm→deploy loop
Do NOT deploy on invocation. Follow this loop every time:

### A. Ask what to do
On invocation, ask the user: **"What bugs should I fix or features would you like to add?"**
Wait for their answer. (If they invoked it with the work already described, use that.)

### B. Implement the changes
Make the requested edits in the right layer file(s) under `/Users/niel/grade-portal` (see the
file layout above — server logic in the `Model_*`/`Controller*`/`Auth`/`Util` `.gs` files, UI in
`Student.html`/`Teacher.html`, constants in `Config.gs`) end-to-end. After editing, run the QA
harness and make sure it passes (it parse-checks server + browser JS and tests the grade math):
```bash
node /Users/niel/grade-portal/qa.js
```
Fix anything it flags before continuing. Briefly summarize what you changed.

### C. Ask to deploy
Ask: **"Ready to deploy?"**
- If **yes** → run the DEPLOY steps below, report the result. Done.
- If **no** → go back to step A: ask again what bugs/features they want, implement, and
  ask to deploy again. Keep looping until they say yes (or end the session).

## DEPLOY STEPS (only after the user confirms "yes" in step C)

0. **QA gate** — run `node /Users/niel/grade-portal/qa.js`; do NOT deploy unless it passes.
1. **Bump the version** — in `Config.gs`, read `var APP_VERSION = 'vX.Y.Z'` and bump: patch
   (`+0.0.1`) for fixes, minor (`+0.1.0`) for features, major for overhauls. Edit it.
2. **Add a changelog entry** — prepend to the top of the `CHANGELOG` array (in `Config.gs`):
   bumped version, a `Week of <Month D, YYYY>` date (today), 1–4 short notes. Newest-first.
3. **Push + redeploy to BOTH domains:**
   ```bash
   /Users/niel/grade-portal/deploy.sh "vX.Y.Z - short summary"
   ```
   Runs all six gates ONCE (aborting before it touches either domain), then for each target:
   swaps `~/.clasprc.json` to that owner's saved credentials, repoints `.clasp.json` at that
   script id, `clasp push -f`, `clasp redeploy` every versioned deployment, and finally
   **verifies the live `/exec` page against what that target is meant to serve** — a cache-busted,
   retried, fixed-string check, because a green `clasp push` is not a deploy (INC-009). `mpc` must
   show the new `APP_VERSION`; a non-canonical target (nrdev) must show the **"has moved"** page
   instead, since since v5.1.0 it no longer renders the portal and therefore carries no version
   string at all. Both
   `~/.clasprc.json` and `.clasp.json` are restored by an EXIT trap. Failures are collected and
   the script exits non-zero; it never prints `Done` over a broken leg. Add a target to do one
   domain only: `deploy.sh "…" mpc` or `deploy.sh "…" nrdev`.
4. **Confirm** the run ends in `Done: vX.Y.Z on both domains`. Anything else means at least one
   domain is stale — read the `INCOMPLETE — problems:` line.

## ONE-TIME SETUP (only if `/Users/niel/grade-portal/.clasp.json` is missing)
`clasp` (v3) is already installed. The user must do these once (interactive / their account):
1. **Enable the Apps Script API:** open https://script.google.com/home/usersettings → turn on
   "Google Apps Script API".
2. **Log in:** `clasp login` (opens a browser; the user authorizes).
3. **Get the Script ID:** in the Apps Script editor → ⚙ Project Settings → copy "Script ID".
4. **Clone into the deploy folder:**
   ```bash
   cd /Users/niel/grade-portal && clasp clone <SCRIPT_ID>
   ```
   (Use the EXISTING bound script's ID — do NOT create a new one, or `getActiveSpreadsheet()`
   breaks. Cloning pulls the real manifest so scopes stay intact.)
5. After clone, run a normal deploy (steps above). The first `clasp deployments` reveals the
   deployment ID that `redeploy` will keep updating. Log in as `dimaala.jrs@mpc.edu.ph` — no
   other account may deploy this script (see Notes).

If setup isn't done, `deploy.sh` prints the exact commands and exits — relay them to the user.

## Notes
- **MPC IS THE ONLY SOURCE OF TRUTH (v5.1.0).** The class record is the mpc.edu.ph
  spreadsheet and nothing else. `CANONICAL_DOMAIN` / `CANONICAL_URL` in `Config.gs` name it,
  and `doGet` serves a **"this has moved"** page instead of a login form on any deployment whose
  deploying owner is NOT that domain (`isCanonicalDeployment_()`, which **fails OPEN** — an owner
  it cannot read is treated as canonical, so a blank `Session` can never black-hole the live
  portal). The nrdev deployment is therefore a REDIRECT SHELL, never a record: it still receives
  the same code from `deploy.sh` (that is what keeps the moved page current), but it can no longer
  take a login. Never re-enable it as a second live portal; never let a student's data reach it.
  The login card also carries a build tag (`v5.1.0 · mpc.edu.ph`) so one screenshot of a failed
  sign-in identifies which portal the student is on.
- **TWO deployments, one per domain** — code stays identical; only MPC serves students:

  | target | Sheet | script id | owner |
  |---|---|---|---|
  | `mpc` | `[Master v1.0.0]` `1yJxI9ss…` | `1SuA2Y61…` | `dimaala.jrs@mpc.edu.ph` |
  | `nrdev` | `[Master v0.0.3]` `1TNuiNc7…` | `13dgAgSR…` | `jdimaala@nrdev.ph` |

  `deploy.sh` keeps their CODE identical. **Their DATA is NOT shared** — two separate
  spreadsheets, so a grade entered on one never appears on the other. Never describe them as
  two links to the same class record.
- **Each domain needs ITS OWN clasp credentials** (`~/.clasprc.mpc.backup.json`,
  `~/.clasprc.nrdev.backup.json`) because only an account in the owner's domain may deploy
  (INC-009). `deploy.sh` swaps them per target. An expired one shows `invalid_rapt` and needs a
  browser `clasp login` + `gauth_clasp_save <target>` — no file swap fixes it.
- **BOTH owners must stay in `TEACHER_EMAILS`.** Each web app runs as its own deploying owner, and
  `requireOwner_()` gates the spreadsheet menu on `Session` email ∈ `TEACHER_EMAILS`; drop one and
  that domain loses its menu. MPC stays FIRST so all mail goes to the school address.
- **ONE deployment per domain, fully public.** `appsscript.json` is `executeAs: USER_DEPLOYING` +
  `access: ANYONE_ANONYMOUS` — anyone on the internet opens the student portal with **no Google
  sign-in**. The teacher console is the SAME URL with `?view=teacher`, gated by passcode + emailed
  OTP (`requireTeacher_`). Do **not** switch the deployment to "Anyone with a Google account" to
  make the `TEACHER_EMAILS` sign-in work on the web — that puts a sign-in wall in front of every
  student. Because the web visitor is anonymous, `Session.getActiveUser()` is blank, so
  `TEACHER_EMAILS` / `requireOwner_()` only ever fire from the spreadsheet menu or the editor.
- **Deploys REQUIRE an `mpc.edu.ph` account.** Google only lets an account in the *owner's* domain
  deploy a script. `clasp push` works from any editor account, but `clasp redeploy` fails with
  "Only users in the same domain as the script owner may deploy this script" — which silently
  leaves `/exec` on the old version while HEAD is current. Use `gauth mpc` (or `clasp login` as
  `dimaala.jrs@mpc.edu.ph`, then `gauth_clasp_save mpc`).
- Teacher identity in the test harnesses is derived from `S.TEACHER_EMAILS[0]`, never a literal —
  keep it that way so an account change can't turn every authz test red.
- **A brand-new script must be AUTHORIZED before its web app serves anything.** A deployment whose
  scopes the deploying user has never granted returns **HTTP 403 with a Drive "you need access"
  page** — not a script error, and nothing about the deployment config is wrong. Fix: open the
  bound editor as the owner, Run any function, click through consent. See INC-010.
- **Onboarding fills pre-seeded slots (v4.4.0).** A class-record tab is normally set up with
  numbered rows that already carry a PIN and the per-row grade formulas (MT/FT/Final Grade). A row
  whose examinee number is present but whose NAME is blank is an EMPTY SLOT: `addStudents_` writes
  the student into it (preserving formulas by reading `getFormulas()` and writing each formula back
  into its own cell) rather than refusing it as a duplicate. Genuinely new numbers are appended and
  then get the formula columns `copyTo`'d down from the last numbered row — `copyTo`, never a
  formula string, so relative references retarget. A number already held by a NAMED student is
  still refused. Result carries `filled` / `appended` counts.
- **Empty slots are junk data, not scaffolding (v4.4.1).** A row with an examinee number and no
  student still gets counted: `rosterFor_` includes any row that has a number, and the per-row
  formulas compute `Final Grade 50 / Grade 5.00` on empty data — so each leftover slot is a
  phantom FAILING student in the headcount, class average and failure rate. Clear them with
  **Grade Portal menu → Remove empty slots** (`removeEmptySlots_`, console endpoint
  `teacherRemoveEmptySlots`). It deletes a row only when it has no name, no mark in any
  COMPONENT column (summary columns are formulas and are never blank) and no password.
- **Google Classroom is the only source of student EMAIL addresses (v4.5.0).** Classroom's web UI
  never renders them — not on People, not in the gradebook (checked: the DOM holds only the
  teacher's own address) — so scraping is a dead end. `Model_Classroom.gs` calls the Classroom REST
  API with `ScriptApp.getOAuthToken()`; the manifest scopes authorise it, and
  `classroom.profile.emails` is the one that makes `emailAddress` appear. Without that scope the
  API still returns **200 with the field silently absent**, so `importClassroom_` refuses outright
  rather than importing blank emails. Menu: **Import roster from Google Classroom**.
  `nameKey_` matches a Classroom name to a class-record name by folding accents and dropping
  middle initials/suffixes, then comparing the SORTED word set — students type their names every
  possible way ("Arias John Mark" vs "Arias, John Mark", "MANLOLOYO NIÑO JAN L.").
  `freeExamNos_` hands out empty slots before fresh serials, so the pre-made formula rows get used.
- The Teacher Console needs NO `TEACHER_CODE` to get in: `teacherSendOtp` emails an OTP to
  `TEACHER_EMAILS[0]` with no passcode required. `TEACHER_CODE` only enables the hidden
  email+passcode shortcut on the student login, so a fresh copy is usable before rotating it.
- I cannot run `clasp login` (browser) or know the Script ID — those are the user's one-time steps.
- After deploy, a deployment may take a few seconds to propagate on `/exec`.
