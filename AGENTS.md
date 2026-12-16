# Molecular Design Studio

## Lab Workshop development rules

Use the existing [Pipeline Next checkout](/home/user/.codex/worktrees/pipeline-next/mn-molecular-design-studio) for all development. Read its `AGENTS.md` before editing. The [original Studio checkout](/home/user/programs/git-projects/mn-molecular-design-studio) stays on `main`. Leave both folders in place. The preview can share resources with the lab service, so verify data isolation before testing.

For development tasks, follow these defaults unless the user explicitly directs otherwise. For questions and read-only reviews, leave files and Git history untouched.

1. **Use the existing `dev` branch.** Before editing, run `git status --short --branch` and `git worktree list`. Work in the checkout that owns `dev`. Keep `main` stable. Do not switch someone else's checkout or create branches, worktrees, app copies or backup folders.
2. **Preserve ongoing work.** Inspect staged and unstaged changes. Leave unrelated edits and untracked files intact. Never reset, clean, stash or overwrite another person's work. If edits overlap, isolate your own changes or ask about the conflict.
3. **Protect running apps.** Check whether a live process reads or reloads the files you plan to edit or build. Use isolated tests, fixtures and temporary build output. Preserve lab sign-in and per-user access rights. Get explicit approval before affecting a live service, restarting it, changing ports or access settings, or modifying live data.
4. **Commit finished work locally.** Run the relevant checks and review the diff. Commit only this task's completed, tested changes to `dev` without waiting for a separate commit request. Stage specific files or hunks. Exclude secrets, private data and runtime files. Report the commit, checks and any remaining issues. If checks fail or cannot run, leave unfinished work uncommitted and explain the blocker.
5. **Keep releases separate.** Get explicit approval before merging into `main`, moving stable tags, pushing, publishing or deploying.
