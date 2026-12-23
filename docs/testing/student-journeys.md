# Student journey checks

Run from the Studio checkout with the Studio Python environment active on Linux.
The runner also needs bubblewrap (`bwrap` with private network support), curl,
Node.js, `playwright-core` on Node's module path and Chrome or Chromium.
Use `CHROME_BIN` to specify another installed Chromium executable.
If Playwright is installed outside the checkout, set `NODE_PATH` to its
parent `node_modules` directory.

```bash
bash tests/journeys/run.sh
```

Use `--browser-only` for a quick repeat of the interactive checks. To exercise
[Workshop sign-in and migration](workshop-identity.md), use `--workshop` followed
by the absolute path of the Workshop release. The full
command runs the Python acceptance tests before opening the browser. It
requires no existing Studio process. Both parts run with a read-only checkout,
a disposable home and private loopback. The runner starts Studio at
`http://127.0.0.2:8503/` and an API in that network. An existing preview on the
host keeps its own port, users and data. Do not start the fixture directly.

The browser signs in as a project member, another student outside the project
and an administrator. The application handles authentication, validation,
persistence and navigation. The API fixture replaces worker dispatch with a
completed sample job. No scientific engines, lab scheduler or physical peers
are needed. The Python tests exercise peer storage, permissions, transfers and
offline behavior in isolation.

| Journey | Browser or Python coverage |
| --- | --- |
| First calculation | Sign in, review inputs, submit, follow the receipt and reopen the completed job in My Results. |
| Structure preparation | Compare two saved versions in the browser. Dataset tests verify separate prepared copies and the exact file retained on reuse. |
| Compound collection | Carry two selected compounds to the canvas. Pipeline tests check independent batch sizes and inherited settings. |
| Prediction | Save just one of two example models, verify the record in Data Browser and follow its link back. |
| Pipeline | Block an incomplete draft, inspect a failed job and reopen its tool. Monitor and recovery tests cover parent and child status and retry scope. |
| Molecular dynamics | Check study, segment and replica selection, analysis without a trajectory and missing file handling in MD and EnsembleScope tests. |
| Reuse | Save a private shortlist, sign in again, open a follow-up calculation and save a private dataset with a return link. |
| Collaboration | Compare personal, project and lab visibility across the three accounts. Check Compact and Full independently of permissions. |
| Multiple workstations | Check continuation, private shortlist sync, access changes, unavailable peers and mismatched files in the result and cluster tests. |

## Reading the timings

The browser prints navigation times including Streamlit reruns and test
settling time. Compare repeated runs on the same machine. To see the median
time for an unsuccessful lookup across 5,000 synthetic jobs, run
`pytest -s tests/test_result_link_performance.py` in an isolated test
environment. The regression check rejects expansion of full job records.
It avoids a fixed time limit that would penalize slower machines.

## First-time student observation

Use a fresh student account and synthetic examples in a separate teaching
preview. The automated browser closes its own temporary environment. Have a
volunteer work without a walkthrough. Ask them to think aloud.

1. Find the shared course collection and explain who can see it.
2. Choose a saved version, continue to a calculation and find its result.
3. Identify why a draft cannot run and where to correct a failed calculation.
4. Save one model for the project, keep a private selection and reopen both.
5. Explain where to look for an analysis if its original workstation is offline.

Record time to the first independent success, wrong turns, requests for help
and any mistaken assumptions about sharing. Record no credentials or private
content. Treat a mistaken sharing choice or a blocked first calculation as a
priority issue. Keep these observations separate from automated pass counts.
