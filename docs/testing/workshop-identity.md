# Studio with Workshop identity

Use the paired Workshop release and its `lab/IDENTITY.md` procedure. The settings below apply only after the account database has been migrated. They leave the scientific database, run directories, project ownership, assignments, presets and workstation restrictions in Studio.

## Isolated rehearsal

From the Studio Python environment, supply an absolute Workshop checkout or release path.

```bash
bash tests/journeys/run.sh --workshop "$WORKSHOP_SOURCE"
```

The runner uses the browser dependencies listed in [Student journey checks](student-journeys.md). It starts in an isolated network with a fresh home, creates three Studio installations in temporary storage and uses one Workshop authority. It checks read-only migration, rejects an inconsistent launch grant, verifies user IDs, first sign-in, project grants, pairing, revocation and reconnection. It also runs the browser checks on 8503 with the new provider. The three peers use simulated transport and the browser run uses a simulated compute worker. No live credentials are needed.

## Release procedure

1. Use a maintenance window coordinated with Workshop. Pause account and project changes, peer synchronization and old sign-in services. Compare the three directories and project memberships first. Preserve the old databases and peer journals as private data. Use the same authority on every workstation.
2. On the Workshop host, run the Workshop preflight and migration. Start its private identity service and both dedicated peer connections as described in Workshop's `lab/IDENTITY.md`. Each workstation uses the same relative socket path under its own private runtime directory. The SSH connections run independently of job and UI tunnels. No identity database goes to the peers.
3. Use the [Studio service override](studio-workshop.conf) on each workstation for `studio-api.service`, `studio-ui.service`, `studio-agent.service` and `studio-scheduler-worker@.service` (both jobs and controllers). Workshop supplies the override for its Studio browser. Do not set this globally for previews. In a shell running the new Studio release as its service account, export the same socket variable for the CLI and check all three workstations before preparing any destination.

```bash
export LAB_WORKSHOP_IDENTITY_SOCKET="$XDG_RUNTIME_DIR/lab-workshop-identity/studio.sock"
python -B -m mn_molecular_design_studio.workshop_identity --probe
python -B -m mn_molecular_design_studio.workshop_identity \
  --check-from "$STUDIO_HOME/database/user_access.sqlite3"
```

The probe prints only counts and works after installation too. The preflight checks the source integrity and compares IDs, usernames, roles, disabled and password-change flags against Workshop. It requires Launch for every active source account and verifies local project memberships in memory. An existing destination blocks the preflight. Compare the project grants across hosts separately because Studio owns them.

After every check passes, run the following command on each workstation under the same settings.

```bash
python -B -m mn_molecular_design_studio.workshop_identity \
  --prepare-from "$STUDIO_HOME/database/user_access.sqlite3"
```

The installer repeats the checks. It stages the public account directory and every project membership in a new `workshop_projects.sqlite3` beside the old file, verifies the grants and refuses to replace an existing file. The projection contains no passwords or sessions. The original source stays unchanged. Stop and reconcile mismatches before proceeding.

4. Verify all processes see their intended configuration. Sign in through Workshop, then check Studio's project list and account ID. Verify Launch, catalog-only access, project membership, student tools, workstation access and a disabled user. Check that the signed-in Workshop portal remains usable when Studio is unavailable. Re-enable replication only when all peers have switched. Check that new users and project grants reach each workstation. A configured Studio instance denies access when the identity service is unavailable, including for previously cached worker sessions.
5. Users sign in again after migration. Persistent Codex sessions from the authority remain paired. Other clients can pair again from Account. Account creation, password resets and suspension are now in Workshop → Lab access. Studio → Settings → People & permissions controls project, tool and compute rights.

Before allowing writes, a failed cutover can be reversed by restoring the prior releases and configuration together. Do not fall back to the old stores after new changes without reconciling credentials, revocations and project grants. Leaving the socket variable unset selects standalone Studio, so deploy the service settings and releases as a single coordinated change.
