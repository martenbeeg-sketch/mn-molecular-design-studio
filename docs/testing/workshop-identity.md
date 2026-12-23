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
2. On the Workshop host, run the Workshop preflight and migration. Start its private identity service. Use the socket `$XDG_RUNTIME_DIR/lab-workshop-identity/studio.sock`. On each remote workstation, arrange a private Unix socket forward through the existing authenticated SSH connection to that same socket. Use a directory owned by the Studio service account with mode 0700 on each end. Do not expose a TCP port or copy the identity database to peers.
3. In the environment of **each Studio service** set `LAB_WORKSHOP_IDENTITY_SOCKET` to that workstation's absolute socket path. Include the API, direct UI, Workshop Studio bridge, agent, CLI and scheduler workers. Workshop's own directory readers use its private database setting. Studio does not need the database path. Before starting Studio, prepare the project database on each host with the same socket environment.

```bash
python -B -m mn_molecular_design_studio.workshop_identity \
  --prepare-from "$STUDIO_HOME/database/user_access.sqlite3"
```

This checks IDs, usernames, role, disabled and password-change flags against Workshop. It stages the public account directory and every project membership in a new `workshop_projects.sqlite3` beside the old file, verifies the grants and refuses to replace an existing file. The projection contains no passwords or sessions. The original source stays unchanged. Stop and reconcile mismatches before proceeding.

4. Verify all processes see their intended configuration. Sign in through Workshop, then check Studio's project list and account ID. Verify Launch, catalog-only access, project membership, student tools, workstation access and a disabled user. Check that the signed-in Workshop portal remains usable when Studio is unavailable. Re-enable replication only when all peers have switched. Check that new users and project grants reach each workstation. A configured Studio instance denies access when the identity service is unavailable, including for previously cached worker sessions.
5. Users sign in again after migration. Persistent Codex sessions from the authority remain paired. Other clients can pair again from Account. Account creation, password resets and suspension are now in Workshop → Lab access. Studio → Settings → People & permissions controls project, tool and compute rights.

Before allowing writes, a failed cutover can be reversed by restoring the prior releases and configuration together. Do not fall back to the old stores after new changes without reconciling credentials, revocations and project grants. Leaving the socket variable unset selects standalone Studio, so deploy the service settings and releases as a single coordinated change.
