# Grade Portal — Incident Intelligence 🚨

Hard-won lessons from real production fixes (collated from the CHANGELOG + live debugging).
**Read before editing redirects, auth flows, column detection, caching, concurrency, or deploys.**
Each entry: symptom → root cause → fix → prevention rule. Newest first.

---

## INC-010 — A 403 "you need access" page that was really an unauthorized script (Sep 10 2026)
**Symptom.** The freshly migrated, MPC-owned deployment returned **HTTP 403** on both the student
and teacher URLs, serving a 17,036-byte Google **Drive** page reading *"Access Denied / Drive /
You need access. Open the document directly to find out if you can request access."* Nothing
pointed at Apps Script, and the deployment config was verified correct via the API
(`access: ANYONE_ANONYMOUS`, `executeAs: USER_DEPLOYING`).

**Root cause.** The web app runs as the deploying user, and `dimaala.jrs@mpc.edu.ph` had never
granted the new script project its 10 OAuth scopes. Google refuses to execute an unauthorized
script and renders the refusal as a **Drive document** access-denied page. A newly copied Sheet's
bound script is a NEW project with a NEW id — the original's authorization does not carry over.

**The misdiagnosis, and how it was caught.** The obvious-looking cause was container sharing: the
OLD Sheet had `{"type":"anyone","role":"reader"}` (Anyone with the link) while the copy was
`shared: false`. That story fit the Drive-flavoured error perfectly and would have led to telling
the user to publish a spreadsheet holding every grade, student email, PIN and password hash.
It was **wrong**. A control test settled it: a trivial bound script created on the SAME private
Sheet, `ANYONE_ANONYMOUS`, **no oauthScopes**, served anonymously at **200**. Re-deploying that
same script with the Grade Portal's exact 10 scopes and no authorization returned **403 at
17,036 bytes — byte-identical to the real failure**. Container sharing was a red herring; the
scope grant was the whole story.

**Fix.** Open the bound editor signed in as the owner, Run any function, and click through the
consent popup (`Advanced → Go to Grade System (unsafe) → Allow`). The user's first attempt did not
take — the auth popup is easy to miss or block, and with three Google accounts in play it is easy
to authorize the wrong one. `Execution completed` in the log is the proof it landed; both URLs
went to 200 immediately after, with no redeploy needed.

**PREVENTION RULES.** 🔒 On any NEW Apps Script copy, authorization is a required step, not an
optional one — a 403 before first consent is expected, so authorize BEFORE concluding anything is
misconfigured. 🔒 A Drive-branded error from a `/exec` URL is about the SCRIPT's authorization,
not the container's sharing. 🔒 Before recommending an action that widens access to student data,
isolate the variable with a throwaway control script — one 2-minute test prevented publishing the
whole class record. 🔒 Compare error-page BYTE SIZE across a control and the real failure; identical
sizes prove identical causes. 🔒 `projects.create` via the Script API leaves a project that clasp's
`drive.file` grant cannot delete — the user must remove it by hand, so create test projects
sparingly, and never bound to a live container (it adds a "Select a project to open" chooser).

---

## INC-009 — `clasp push` succeeded, `/exec` stayed on the old version (Sep 9 2026)
**Symptom.** A deploy looked clean — `clasp push` reported every file written — but the live
`/exec` URL kept serving the previous build. HEAD in the editor was current; the web app was not.

**Root cause.** The script and the class-record Sheet are owned on **`mpc.edu.ph`**, and Google
only lets an account in the **owner's domain** deploy a script. `j.renieldimaala@gmail.com` is an
editor, which is enough for `clasp push` (a file write) but not for `clasp redeploy` (a deploy).
The redeploy failed with *"Only users in the same domain as the script owner may deploy this
script"* — and because `deploy.sh` swallows a per-deployment failure (`|| echo "(skipped $id)"`),
the run still ended in `Done:`. Push and deploy are two different permissions, and only one of
them was held.

**Fix.** Deploy only with `dimaala.jrs@mpc.edu.ph`: `gauth mpc`, or `clasp login` as that account
followed by `gauth_clasp_save mpc`. The migration also removed `jdimaala@nrdev.ph` from
`TEACHER_EMAILS`, so the MPC account is now the single owner identity everywhere.

**Related.** All three saved clasp credential files went dead at once with
`invalid_grant / reauth related error (invalid_rapt)` — a Workspace reauth policy expiring the
refresh tokens, not a corrupted file. No `gauth_clasp` swap fixes that; only a fresh browser
`clasp login` does.

**PREVENTION RULES.** 🔒 A green `clasp push` is NOT a deploy — always confirm the live version
(`curl` the `/exec` URL and grep for `APP_VERSION`) rather than trusting `deploy.sh`'s exit code.
🔒 Deploy a Workspace-owned script only from an account in the owner's domain; editor access is
not deploy access. 🔒 Never hardcode the teacher address in a test harness — derive it from
`S.TEACHER_EMAILS[0]`, or an account migration turns every authz test red at once (it turned 28
smoke/edge tests red here).

---

## INC-008 — Exam-burst simulation: the dedup check ran a TextFinder INSIDE the lock (v3.1.3, Sep 5 2026)
**Found by** `grade-portal/sim.js` — a discrete-event simulator that drives the REAL `.gs` code through
latency-charged Sheets mocks, the 30-simultaneous-execution cap (Apps Script REJECTS, never queues) and
the real lock queue, with Student.html's retry loops modeled verbatim. Two prior static scans (INC-005,
INC-007) missed this; only running the burst surfaced it.

**Symptom (worst case: 250 students, 100 items, all start together, all auto-submit at time-up).**
`76 of 250 submissions LOST` — students saw "Submission failed after several tries".

**Root cause.** `quizTaken_`'s cache only ever held a POSITIVE entry (written by `cacheTaken_` AFTER a
submit). Before a student's first submission there is nothing cached, so every check fell through to
`createTextFinder().findAll()` — **including the copy inside `withDocLock_`**. That put ~0.4 s of
full-sheet search on the ONE global lock per submission: 250 x ~660 ms ≈ 165 s of pure serialized queue,
against a client retry budget of only ~55 s (10 tries, `min(7000, 800*attempt)+rand(2500)`). Compounding
it: a "Too many simultaneous invocations" rejection returns INSTANTLY, so a short backoff burns all 10
attempts in seconds — a retry storm, not a wait.

**Fix.** `cacheNotTaken_()` writes a `{__none:1}` sentinel when `getQuiz` has just PROVED the student
has not taken it; `quizTaken_` returns null on that sentinel. Both checks become cache hits and
TextFinder leaves the exam path entirely (346 -> 0 per exam; avg lock hold 661 ms -> 177 ms). Client
retry budget widened to 18 tries / `min(15000,1200*a)+rand(6000)`, exam-load to 14 tries, time-up jitter
45 s -> 90 s, and `GRACE_MS` 120 s -> 360 s so a submission queued before the deadline is never rejected
as late. Result: 250/250 in all three scenarios, and 250/250 still at **3x** modeled latency.

**PREVENTION RULES.** 🔒 A cache that only stores HITS does nothing for the first-time path — cache the
negative result too when something has proved it. 🔒 Never leave a sheet SEARCH (TextFinder, full scan)
inside `withDocLock_`; the lock is global and serializes the whole class. 🔒 Size a client retry budget
against the *drain time*, not the error count — instant rejections burn short backoffs uselessly; widen
the jitter to decorrelate the herd. 🔒 A deadline grace must cover jitter + full retry budget. 🔒 Static
review does not find queueing bugs — re-run `node sim.js` after any change to the exam path.


---

## INC-007 — Cache stampede: one quiz submit forced a full 6-tab re-read for everyone (v3.1.1, Sep 5 2026)
**Symptom (found by a second load scan, before it hit prod).** After the v3.1.0 lock fixes, the exam
path was still self-throttling under a class-wide burst.

**Root cause.** `bustGbCache_(name)` also called `bustSubjectPrefixCache_()`. Every quiz submit writes
a gradebook cell → busts `subj_prefixes_v1` → the NEXT student's `findStudent_` gets a prefix-map miss
→ `subjectPrefixMap_()` rebuilds via `getGradebookSheets_(false)` = a full read of **all six** gradebook
tabs. 250 submits therefore amplified into ~1500 full-tab reads competing for the account's 30 execution
slots. The prefix map is derived from examinee NUMBERS, which no in-app write ever changes — the bust
was never needed. Also found: `getLMS` did 2 uncached full-tab reads per call (`takenMapFor_`,
`solutionMapFor_`) and is called again right after every quiz closes; `teacherLiveLog` polled the WHOLE
`LMS_LiveLogs` tab every 5 s while it grew ~1000 rows per exam; `readGbValues_`/`quizRowsCached_`
cached only when the JSON was `< 95000` chars — a 250×25 roster is ~78 KB (78 % of the cap) and ~300
students crosses it, at which point the cache **silently switches off** and every login and every
`verifyStudent_` full-reads the sheet; and the new login lockout could be weaponised (sequential
examinee numbers) or strand a student who fumbles a password after a mid-exam refresh.

**Fix.** `bustGbCache_` no longer touches the prefix map (explicit `bustSubjectPrefixCache_()` in
`onEdit` + the two name-import fns instead); the exam submit path skips the roster bust entirely
(score shows in the result modal, Grades tab catches up within the 150 s TTL or via Refresh);
`takenMapFor_`/`solutionMapFor_` cached 60 s per student, busted for the submitter by `cacheTaken_`;
`teacherLiveLog` tail-reads the last 1200 rows; new `cachePutBig_`/`cacheGetBig_` in Util.gs chunk any
value across keys (a missing chunk = clean miss, never partial data) and back both the roster and
quiz-row caches; `teacherPauseLockouts(code, minutes)` gives the teacher an exam-window switch.

**PREVENTION RULES.** 🔒 Never invalidate a SHARED cache from a PER-STUDENT write path — check what
the bust cascades into (`bustGbCache_` → prefix map → all-tab scan). 🔒 A cache with a size threshold
is a silent cliff; chunk it or it will switch itself off exactly when the class gets big. 🔒 Anything
the teacher console polls during an exam competes with students for the same 30 execution slots —
tail-read, never full-read. 🔒 Any lockout needs an operator override before it meets an exam.


---

## INC-006 — Security scope before the 250-seat exam (v3.1.0, Sep 5 2026)
**Findings (18).** Both deployments share one script, so EVERY public function is callable from the
anonymous student URL — the teacher deployment's access setting protects nothing. Found: 11 menu
helpers public and unguarded (`resetPassword`, `enableBackups`, `authorize`, …); 9 student reads
keyed on examinee number only (sequential numbers → whole-class grade dump); no rate limit anywhere
(4-digit PINs); static `TEACHER_CODE` in source accepted as a full credential (OTP optional);
formula injection on every sheet write; unescaped Google-Form answers in the Answer Key tool;
`</script>` breakout via `?exam=`/`?bt=`; PDF upload trusting the client mime; ALLOWALL framing;
plaintext passwords; substring subject matching; session-property growth.

**Fix.** `requireOwner_()` (Session email ∈ TEACHER_EMAILS) on all menu helpers; `verifyStudent_` on
all student reads; `rateLimit_` (login 8/15 min, OTP send 1/min, OTP guesses 5, live-log 1/2 s);
passcode moved to Script Properties (`teacherCode_`, `rotateTeacherPasscode`) and removed from
`requireTeacher_`; `teacherAutoGate` no longer mints a session; salted SHA-256 passwords with lazy
upgrade on login (`pwdMatches_`/`upgradePwd_`); `cellSafe_` on every append; `jsSafe_` in `doGet`;
`%PDF-` magic check; XFrame DEFAULT; exact `lmsMatch_`; expired-session sweep; essay cap server-side.

**PREVENTION RULES.** 🔒 A public (no-underscore) function IS an anonymous API — `smoke.js` fails
the build if any public function lacks `requireTeacher_`/`verifyStudent_`/`requireOwner_` (auth
flows allowlisted). 🔒 Never key a student read on the examinee number alone. 🔒 Never write a
client string to a cell without `cellSafe_`; never render one without `esc()`. 🔒 Secrets live in
Script Properties, never in Config.gs. 🔒 After deploy: run `rotateTeacherPasscode()` once.

---

## INC-005 — 250-seat load scope: one global lock + 30 execution slots (v3.1.0, Sep 5 2026)
**Symptom (predicted by scope, not yet seen in prod).** With a full class starting or auto-submitting
at once: "too many simultaneous invocations" on `getQuiz` (no retry → error instead of the quiz), and
"Submission failed after several tries" at time-up.

**Root cause.** Every write — including each live proctoring event from `logExamEvent` — went through
`withDocLock_` (one `LockService.getScriptLock()` for the whole spreadsheet) with a 20 s wait. Each
waiter holds one of the account's **30 simultaneous execution slots** (everything runs as the teacher),
so 250 lock waiters starved other students' calls. At time-up, 250 submits with 0–8 s jitter queued on
a 1–2 s locked write path (4–8 min) while the client retry loop only covered ~90 s. Also found:
`submitQuiz` never checked close time or duration (browser timer was the only enforcement), answers
lived only in the `QANS` object (refresh = lost exam), and the pre-lock "already taken" check THREW
instead of returning the recorded score, so a retry after a lost ack showed an error for a saved submit.

**Fix (v3.1.0).** `appendLMSFast_` (plain atomic `appendRow`, no lock) for LMS_LiveLogs and the
attempt marker; lock now covers only dedup + essay batch (~0.3 s); attempt marker cached
(`qtaken_<gen>|…`, 30 min, generation bumped by `onEdit` on LMS_QuizResponses) with a TextFinder
fallback; `getQuizMeta_` cached 60 s; server-side clock (`qstart_…` in cache) → `getQuiz` resumes the
same timer on reload and `submitQuiz` rejects past deadline + 2 min grace; client autosaves `QANS` to
localStorage and restores on load; `getQuiz` retries with backoff; time-up jitter widened to 0–45 s.
`smoke.js` (mocked Sheets/Cache/Lock end-to-end exam path) added to the `deploy.sh` gate.

**PREVENTION RULES.** 🔒 Never take `withDocLock_` for a plain append — `appendRow` is atomic; the lock
is only for read-modify-write and `getLastRow()+setValues`. 🔒 Any error a student may hit during a
burst must either match the client's transient regex (so it retries) or be a real, final message —
never a "failure" for a submission that actually landed. 🔒 Deadlines are enforced on the server; the
browser timer is UX only. 🔒 Before a class-wide exam: run sections in waves ≤60 with 10-min offsets,
freeze roster edits, and dry-run once with the real class.

---

## INC: FormApp features stalled — Forms scope missing from the explicit manifest
**Symptom.** "Import from Google Form" (and the Answer Key tool) spun forever ("Reading the
form…") with no success/failure — the `google.script.run` call never returned.

**Root cause.** `appsscript.json` lists `oauthScopes` **explicitly**, which DISABLES Apps Script's
automatic scope detection. `FormApp.openByUrl/openById` needs `auth/forms`, which was not in the
list — so the call had no permission and stalled instead of erroring cleanly.

**Fix.** Added `https://www.googleapis.com/auth/forms` to `oauthScopes`. `deploy.sh` pushes
`appsscript.json` too (clasp push sends both files), so the redeploy carried it.

**PREVENTION RULE.** 🔒 When `oauthScopes` is an explicit list, EVERY Google service you call needs
its scope listed by hand — there is no auto-add. Adding a service (FormApp/CalendarApp/etc.) means
editing the manifest. **After adding a scope, the owner MUST re-authorize** (Apps Script editor →
run any function, e.g. `authorize()` → accept the new consent) because the web app runs as
`USER_DEPLOYING`; `clasp` does not grant runtime scopes.

---

## DATA PERSISTENCE — teacher-console data survives every deploy (by design)
All teacher-entered data — quizzes (`LMS_Quizzes`/`LMS_QuizMeta`), announcements, lessons,
activities, grades, quiz responses, PDF-solution records (`LMS_QuizSolutions`) — lives in the
**bound Google Spreadsheet**, NOT in the code. `deploy.sh` only pushes `Code.js` + `appsscript.json`;
it never touches the spreadsheet, so this data carries across all versions automatically. OTP teacher
**sessions** are kept in `PropertiesService` (durable) + cache. If a teacher reports "my data was
lost on the new version," it was a **save FAILURE** (auth/session/scope), not a version wipe — check
the save path, don't assume the store was cleared.

---

## INC-001 — Blank/white page after "log in as teacher" from the student portal (v2.14.1–2.14.3, Jun 15 2026)

**Symptom.** Teacher enters email + passcode on the *student* login → blank/white page. URL bar shows
`…googleusercontent.com/userCodeAppPanel?view=teacher&bt=…`. The **direct** `…/exec?view=teacher`
link always worked; only the student-portal path broke. No error visible (dead URL → no script runs).

**Root cause.** The client redirect built its target from `window.location.href`:
```js
var base = window.location.href.split("?")[0];   // BUG
```
Inside an Apps Script HtmlService web app the page runs in the sandbox iframe, so
`window.location.href` is the **`googleusercontent.com/userCodeAppPanel`** *internal* URL, NOT the
real `script.google.com/macros/s/<id>/exec` URL. Navigating the top window to that sandbox URL is a
dead end → blank.

**Fix.** Server returns its real URL; client redirects there:
```js
var execUrl=''; try{ execUrl = ScriptApp.getService().getUrl(); }catch(e){}
return { status:'teacher', btParam:'?view=teacher&bt='+bt, execUrl: execUrl };
// client: var base = d.execUrl || window.location.href.split("?")[0];
```
Defense in depth: v2.14.1 `window.onerror` on-screen catcher; v2.14.2 bypass path always falls back
to the passcode gate (never blank) if the one-time token is consumed/expired.

**PREVENTION RULE.** 🔒 Never build a top-level redirect/URL from `window.location` inside the
HtmlService sandbox — it's the `userCodeAppPanel` content URL, not the web-app URL. Get the canonical
URL from the server via `ScriptApp.getService().getUrl()`. Every single-use-token flow needs a
non-blank fallback, and keep the `window.onerror` catcher so failures are never a silent blank.

---

## INC-002 — OTP overwritten between student-portal login and direct console (v2.13.1–2.13.3, Jun 14 2026)

**Symptom.** Teacher 2FA login was flaky — the OTP entered didn't match / got invalidated when the
hidden student-portal login and the direct Teacher Console were both in play.

**Root cause.** Both entry paths wrote to the **same single OTP cache key**, so one path overwrote
the other's OTP.

**Fix.** Teacher Console reuses the existing cached OTP instead of overwriting it; direct access
generates a fresh OTP and shows it on screen. (Later superseded by the bypass-token flow → see INC-001.)

**PREVENTION RULE.** 🔒 When two flows share a cache/state key (`CacheService`, Script Properties),
namespace per-flow or check-before-overwrite. One global key for a multi-entry-point secret = collision.

---

## INC-003 — Name/Section blank when header is "Examinee Name" (v2.10.4, Jun 13 2026)

**Symptom.** Student Name and Section showed blank for sheets whose identity column header contained
the word "Name" (e.g. `Examinee Name`).

**Root cause.** `findCol_` keyword matching for the name/section columns **collided with the identity
(Examinee) column** — the substring "name" matched "Examinee Name".

**Fix.** Resolve the Examinee/identity column first and exclude it before keyword-matching Name/Section.

**PREVENTION RULE.** 🔒 `findCol_`/`matchAny_` are substring/keyword matchers — they over-match. When
two logical columns can share a keyword, resolve the more-specific one first and exclude its index,
or use `exactCol_`. Always test column detection against headers like "Examinee Name", "Name", "Section".

---

## INC-004 — Race condition on first-time password set (v2.10.3, Jun 13 2026)

**Symptom.** First-time password creation could race (double-submit / concurrent writes) and behave
inconsistently.

**Root cause.** `setPassword` wrote to the sheet without a lock.

**Fix.** Wrap `setPassword` in `LockService.getScriptLock()`.

**PREVENTION RULE.** 🔒 Any function that READS-then-WRITES a sheet cell (passwords, quiz one-attempt
checks, grade writes) must hold a script lock. `submitQuiz` and `setPassword` already do — match that
pattern for any new write path.

---

## INC-005 — Blank UI instead of a message on server error (v2.10.3, Jun 13 2026)

**Symptom.** The What-If target planner rendered **blank** when the server call errored.

**Root cause.** The success-only render path left the UI empty on failure (no `withFailureHandler`
fallback / no default content).

**Fix.** Show the planner UI (with defaults) instead of blank when the server errors.

**PREVENTION RULE.** 🔒 Every `google.script.run` call needs a `withFailureHandler` that renders a
visible state (message or fallback) — never leave a region blank on error. Blank screens hide bugs
(see INC-001). This is exactly why the teacher console now ships a `window.onerror` catcher.

---

## INC-006 — LMS cache skipped for large classes (v2.10.3, Jun 13 2026)

**Symptom.** Large classes didn't benefit from caching — LMS content kept re-reading sheets.

**Root cause.** The cached payload for a whole subject exceeded `CacheService`'s per-key limit
(~100 KB), so the put silently failed and the cache was effectively skipped.

**Fix.** Cache LMS content **per-section** (smaller payloads) instead of per-subject.

**PREVENTION RULE.** 🔒 `CacheService` has a ~100 KB per-key limit and fails silently when exceeded.
For anything that scales with roster size, segment the cache key (per-section/per-page) and don't
assume a `.put()` succeeded.

---

## INC-011 — The Error log logged nothing, for its whole life (v4.x–v5.5.1, found Sep 13 2026)

**Symptom.** Students reported being stuck — could not log in, a submit that did nothing — and the
console's **Error log** page was empty. Not "nothing recent": empty. It had never held a single
student entry.

**Root cause.** Two halves, both silent.

1. `logError_` had exactly ONE caller in the whole project: `reportClientError`. And
   `reportClientError` had exactly one caller: **`Teacher.html`**. `Student.html` never called it —
   no `window.onerror`, no `unhandledrejection`, and its 19 `withFailureHandler`s each drew their
   own error into their own bit of UI and dropped it. So the only page that could report was the
   one the teacher was already sitting in front of.
2. No server code called `logError_` either. A student endpoint that threw sent its message to one
   browser and kept no record anywhere.

The page therefore looked healthy while telling you nothing, which is worse than not having it: an
empty log reads as "no errors".

**Fix (v5.6.0).**
- `Student.html` reports `window.onerror`, `unhandledrejection`, and **every failed server call** —
  the failure handlers are wrapped by `srepw_(where, fn)` so the report happens and then the
  original handler runs exactly as before. Capped at 20 reports per page load.
- 18 student endpoints are wrapped by `wrapForErrorLog_` at the bottom of `Controller_Student.gs`:
  the throw is written down, then **re-thrown unchanged**, so the student sees the same message.
- The Error log page loads on open, shows the recorded Device, and splits entries into students'
  browsers vs the server vs the console.

**PREVENTION RULE.** 🔒 **A log with one writer is not a log.** Before trusting any telemetry
surface, grep for its callers and check they are on the path you care about — here, one `grep -c
reportClientError Student.html` returning `0` would have found it in a second. Corollary: the
deliberately-silent handler (the draft autosave) is the ONE that stays unreported, because a
best-effort call that fails on every network blip will spend the whole report budget and hide the
real failures behind it.

**Watch for.** The `Student.html` reporters and the `STUDENT_LOGGED_` list are pinned by hunt.js
`R49`, which fails if the student page stops reporting or a server endpoint stops being wrapped.

---

## INC-012 — A popover placed by measuring itself opened off screen (v5.6.2, Sep 13 2026)

**Symptom.** The roster's `⋯` row-action menu opened past the right edge of the window,
half of it unreachable.

**Root cause.** The placement measured `m.offsetWidth` the instant after the menu was shown
and subtracted it from the button's right edge. Three things were wrong with that:

1. the element had `min-width` but no `width`, so its box depended on a shrink-to-fit
   calculation done at its *static* position — inside a `<td>` in a table with
   `overflow-x:auto`, i.e. far to the right and often mid-scroll;
2. it was `display:block` for only one frame before being positioned, so the static
   position was renderable; and
3. nothing clamped the result to the window, so any wrong measurement went straight out
   the side.

**Fix (v5.6.3).** Fixed `width` in CSS (nothing to measure), moved to `<body>` while open
(no ancestor's overflow, stacking context or containing block can touch it), positioned
**before** it is shown, and clamped on both axes. The geometry is a pure function,
`rsMenuPos_(rect, vw, vh, w, h)`.

**PREVENTION RULE.** 🔒 **Never position a popover from a measurement of itself taken
before layout.** Give it a known size, place it before showing it, clamp it to the
viewport, and keep the arithmetic in a pure function so it can be TESTED. A floating
element is also always safer parented to `<body>`: `position:fixed` is not viewport-relative
if any ancestor has `transform`, `filter`, `backdrop-filter`, `perspective`, `will-change`
or `contain`, and this console uses `backdrop-filter` in several places.

**Watch for.** `bugs.js` **SM19** runs `rsMenuPos_` over seven window sizes × a button in
every corner and edge (200+ cases) and fails if any result leaves the window; it also fails
if the CSS width, the `<body>` reparent, or the place-before-show order is undone.

---

## INC-013 — Every status message written into an invisible box (v5.7.0, Sep 13 2026)

**Symptom.** Granting a retake appeared to do nothing: no confirmation, no error.

**Root cause.** `.status` is `display:none`; `.status.ok` / `.status.err` turn it on
**with a class**. Four forms cleared their status with `el.style.display = 'none'`, and an
inline style outranks a class rule — so from the moment a form was opened, every later
message was written into a permanently hidden div. The grant in question was actually
*refused* (close time before open time); the reason was reported into nothing, which is
indistinguishable from success.

**Fix (v5.7.1).** `st()` clears the inline value (`el.style.display = ''`) so no caller can
reintroduce it, plus `stClear_(id)` as the safe way to clear one. Messages scroll into view,
sit above the buttons rather than below them, and a failure raises a toast too.

**PREVENTION RULE.** 🔒 **Never mix an inline `style.display` with a class that controls
visibility** — the inline value always wins, and the failure is silent in the worst
direction (an error that looks like success). Reveal and hide through the same mechanism.
Pinned by `bugs.js` **SM21**, which fails on any `getElementById("…St").style.display="none"`.

---

## INC-014 — A per-student exam window that never reached the student's card (v5.7.0, Sep 13 2026)

**Symptom.** A retake granted on a closed exam left the student's Activities card still
reading "CLOSED · closed Sep 13, 1:00 PM". They could not open the paper.

**Root cause.** `applyGrantMeta_` was applied in `getQuiz` and `acceptExam` — the paths that
serve the paper. But `getQuizzesFor_`, which builds the Activities list, computed
`m.status` straight from the exam catalog's `openTs`/`closeTs`. **The card is where a
student is told an exam is closed, and a card that says CLOSED is never tapped**, so the
override was a door nobody could find.

**Fix (v5.7.1).** `grantMapFor_(subject, examNo)` — every live grant for one student in a
single read, cached 60s — and `getQuizzesFor_` overlays window, duration, warning budget,
proctor state and attempts-used from it, so what the card promises is what the paper serves.
Deliberately NOT `liveGrant_` per card: that is keyed per quiz and would read the grants tab
once per card per student on a cold cache.

**PREVENTION RULE.** 🔒 **A gate has as many faces as there are places that tell the user
about it.** When you override a rule, find every surface that reports that rule — the list
and the detail, the card and the paper — not just the one that enforces it. Pinned by
hunt.js **R59**, which asserts the card and the grant agree on the close instant and that
the read cost of the list did not blow up.

---

## INC-015 — A per-subject list that did not follow the subject picker (v5.7.0, Sep 13 2026)

**Symptom.** Granting a retake failed with *No questions are saved for "Diagnostic Exam
(CO2)"* — an exam that plainly exists, with 300 questions on it.

**Root cause.** `onSubjChange()` reloaded the exam list under `if (on("tb-exam"))` — the
**Exam Builder** tab. The **Exam Editor** (`tb-editor`) is a different tab rendering the
*same* list and was never named, so changing the subject in the header left the previous
subject's papers on screen. Retake then sent the new subject with the old subject's exam
name, and the server correctly reported that no such exam exists there.

Compounding it, the form read `subj()` when the button was clicked while the exam name came
from the list — two sources that disagree for as long as a reload is in flight.

**Fix (v5.7.2).**
- `onSubjChange` refreshes every per-subject list by name (`tb-editor` and `tb-resp` added)
  and closes any open retake modal, which is the same staleness by another route.
- `qbLoadList` stamps `QB_LIST_SUBJ` with the subject it was *built for*, and `openOv` pins
  that — the exam name and the subject now come from the same place.
- The error names where the exam actually lives (`quizSubjectsNamed_`) and what to do
  about it, instead of reading like data loss.

**PREVENTION RULE.** 🔒 **Anything keyed to the subject picker must be refreshed by
`onSubjChange` BY NAME, and two tabs sharing one list need two entries.** More generally:
when a control acts on an item from a list, take *every* key for that action from the list
that produced the item — never half from the list and half from a picker read later.
Pinned by `bugs.js` **SM22**, which enumerates the tabs and fails if one loses its reload.

---

## INC-016 — A granted student sat a whole paper and lost it at submit (v5.7.1, Sep 14 2026)

**Symptom.** A student granted a retake on a closed exam could see the card, accept, and
answer all 60 questions — then submit failed with *"This exam closed on Sep 13, 2026 ·
1:00 PM. Submissions are no longer accepted."* An hour of work, gone.

**Root cause.** `applyGrantMeta_` had been added to `getQuiz`, `acceptExam` and
`getQuizzesFor_` — one surface at a time, as each was reported. `submitQuiz` still read
`getQuizMeta_` directly and gated on the **exam's** close time. Nine per-student endpoints
read the meta; only two applied the override.

**A half-applied override is worse than none.** No override = refused at the door, nothing
lost. Half = the student is invited in, spends the time, and is refused at the end.

**Fix (v5.7.3).** `studentMeta_(subject, quiz, examNo)` is now the ONLY way
`Controller_Student.gs` may ask for a paper's settings; all nine sites route through it.
The same sweep found `maxExits` resolved in two places that disagreed (`getQuiz` zeroed it
for a disarmed proctor, `examExitsUsed` returned the exam's limit) — `applyGrantMeta_` now
zeroes it once so every reader agrees; and `Extra` (attempts granted) was written by the
form and read by nothing, so "3 attempts" granted one.

**PREVENTION RULE.** 🔒 **When a value can be overridden per user, there must be exactly ONE
function that resolves it, and a build gate that forbids reading the raw value on any
per-user path.** Fixing the reported surface and waiting for the next report is not a fix —
it is a queue. `bugs.js` **ST4** fails the build on any `getQuizMeta_(` in
`Controller_Student.gs`, and checks that `applyGrantMeta_` still copies rather than mutates
the shared cache entry. End-to-end coverage is hunt.js **R60** (open → accept → serve →
draft → submit, all under a granted window, while the exam stays shut for everyone else).

---

## INC-017 — A clock longer than the window it ran in (v5.7.0, Sep 14 2026)

**Symptom.** A 60-minute duration could be set inside a five-minute override window.

**Root cause.** `getQuiz` caps the served clock at the close instant (correctly — that is the
INC-009-era deadline fix), so the paper served 5 minutes while the console had confirmed 60.
Nothing refused the mismatch at the point it was typed.

**Fix (v5.7.3).** The server refuses a duration longer than its window (bounded from the open
time, or from *now* when only a close time is given), and a duration of `0` now reports when
the window will trim the exam's own clock. The form shows the window length as the dates are
set, caps the input's `max`, and refuses in the same words before the round trip.

**PREVENTION RULE.** 🔒 **If a downstream stage silently clamps a value, the form that
accepts it must refuse what will be clamped.** A confirmation that states a number the system
will not honour is worse than an error. Pinned by hunt.js **R61**.

---

## INC-018 — "Auto-proctor off" made the FIRST exit end the paper (v5.7.3, Sep 14 2026)

**Symptom.** Start exam → fullscreen → browser drops out of fullscreen → **auto-submitted
immediately**, with no warnings spent.

**Root cause.** v5.7.3 expressed "auto-proctor disabled" as `maxExits = 0`. The auto-submit
test is `used >= maxExits`, so `0` makes the first exit hand the paper in. `getQuizMetaRaw_`
guarantees `maxExits > 0` (`if (meta.maxExits <= 0) meta.maxExits = EXAM_MAX_EXITS_`) for
exactly this reason — the override broke that invariant. **The student whose proctoring had
been *disabled* was the one most likely to lose their paper.**

Second half, latent since the setting was added: `Student.html` had
`if (d.maxExits) QMAX = d.maxExits;` — a **truthiness** test, whose own comment read
*"0 = no limit"*. Zero, the one value the comment was about, fell through and left `QMAX` on
its default of 3, so a paper with no limit was policed on a three-exit cliff.

**Fix (v5.7.4).** Off is a FLAG (`meta.proctorOff`), never a zeroed number. Two helpers own
the question — `exitBudget_(meta)` (what to show) and `autoSubmitDue_(meta, used)` (should it
end) — and a disarmed proctor records no exit at all, server-side, rather than trusting the
browser not to send one. `QMAX` opens on `Infinity` and is only ever set through `qmaxOf_()`,
where 0/blank/negative all mean *no limit*.

**PREVENTION RULE.** 🔒 **Never encode "disabled" as a boundary value of the thing it
disables.** `0` was already the identity for "unlimited" in one layer and the strictest
possible limit in another. Use a separate flag, and resolve it in exactly one function.
**And never write `if (x)` for a numeric setting where 0 is meaningful** — hunt.js **R64**
fails on any `if (…max…) QMAX =` and on any `QMAX =` not going through `qmaxOf_`.

---

## INC-019 — A granted retake left the class record holding the old mark (Sep 14 2026)

**Symptom.** Found by an acceptance run, not in production. A student re-sits under a grant
and scores higher; `LMS_QuizResponses` shows the new mark, the gradebook column still holds
the old one — and the column is what the student is graded on.

**Root cause.** In `submitQuizWrites_`, the column write was guarded by
`meta.allowRetake || cell is empty`, while the response-row write two lines below already
used `meta.allowRetake || grant`. Two writes, one decision, two conditions.

**Fix.** Both use `meta.allowRetake || grant || cell is empty`. A one-shot quiz with no grant
still never clobbers a mark that is already there.

**PREVENTION RULE.** 🔒 **When one action writes to two places, the permission to write must
be computed once and shared.** Pinned by hunt.js **R65**, which checks both records after a
granted re-sit AND that the no-clobber rule still holds without one.

---

## INC-020 — The retake deleted the work it was meant to give back (found Sep 14 2026)

**Symptom.** Found while advising on recovery after INC-016, before it cost anyone anything.

A submit that fails writes no mark and no response row, so the browser's autosaved draft
(`saveDraft`, every 90s, TTL = exam duration + 2h) is the **only server-side copy** of the
work. `teacherExamOverride` calls `clearExamStart_` to reset the sitting — clock, exits,
acceptance, served set — and `clearExamStart_` also calls `clearDraft_`.

That is correct after a paper is handed **in** ("the paper is in; the draft has nothing left
to rescue") and catastrophic **before** one: the retake meant to give a student their work
back was the very thing that destroyed it. And "give back what they already answered"
restores from the recorded response row, which after a failed submit does not exist — so the
grant deleted the real copy and handed back nothing.

**Fix (v5.7.6).** `teacherExamOverride` captures the draft before the reset and re-seeds it
after (`saveQuizGrantDraft_`, TTL re-based on the granted clock). `resume: false` — "start
from a blank paper" — still clears it, because that is what that option is for. Plus
`teacherRecoverDraft(code, subject, quiz, examNo)`: read-only, renders the draft question by
question against the student's own set, and exports it.

**PREVENTION RULE.** 🔒 **A cleanup routine written for the success path must be re-read
before it is reused on a failure path.** `clearExamStart_`'s own comment said why clearing the
draft was safe — *after a submit*. The grant reused it in the one situation where that
reasoning was inverted. Pinned by hunt.js **R67**.

---

## INC-021 — The retake the student could not start (v5.7.x, Sep 14 2026)

**Symptom.** Teacher grants a retake, gets the green confirmation, and the student's card
still reads **SUBMITTED** with no way in.

**Root cause.** `getQuizzesFor_` applied the grant to the card's *settings* — window, clock,
proctor state, attempts used — but the button is drawn by a different flag:

```js
if (x.status!=="upcoming" && x.status!=="closed" && (!x.taken || x.allowRetake))
```

`taken` stays true (the previous mark IS on record until the new paper is handed in) and
`allowRetake` is the **exam's** property, not this student's. So the control was withheld
from exactly the student the grant was for. Fixed by adding `|| x.granted`.

Found alongside it, same root: the browser wiped the student's local draft on every load for
any paper with `taken` — correct for a finished paper, and on a **granted** one it deleted
the work the retake existed to give back. The server had made the identical mistake a version
earlier (INC-020, `clearExamStart_`); this was the same bug on the other side of the wire.

**PREVENTION RULE.** 🔒 **An override must reach a surface's STATE, not just its settings.**
Applying it to every field that *describes* a paper, while missing the one that decides
whether the student can act, produces a screen that is correct in every detail and unusable.
When you override a gate, ask what the user must be able to *do*, and find the flag that
governs that — not the flags that describe the situation. Pinned by hunt.js **R69**, which
extracts both client rules out of the page and evaluates them, so the test cannot drift from
the code it is checking.

---

## Cross-cutting deployment & access notes (not single incidents, but bite repeatedly)

- **Deploy in place only.** Use `deploy.sh` → `clasp redeploy <id>` so the student/teacher URLs never
  change. A fresh `clasp deploy` mints a NEW URL. Changing a deployment's *access level* also forces a
  new URL/deployment (learned on the sibling exam portal).
- **"Execute as: Me"** on both deployments. "Execute as: user accessing" breaks student sheet access.
- **Student URL = Access "Anyone"** (anonymous, no Google login). This avoids the Workspace
  multi-account / `/a/macros/<domain>/` routing blanks that plague login-required Apps Script URLs.
- **After ANY edit**, run the brace/paren balance check AND `node /Users/niel/grade-portal/qa.js`
  (parses both HTML blobs + tests grade math). Never deploy on a failing QA gate.
