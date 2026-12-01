---
name: Concurrent Jujutsu changes
desciption: Work on problems and features concurrently with the developer and other agents
---

## Definitions

| Text              | Meaning
| ----------------- | ---
| jj                | Jujutsu version control system
| repo              | current jj repository
| <repository-root> | Root of repo (a filepath)

This table is not exhaustive.

## Purpose

This skill aims to implement a copy-on-write principle: "When read-only, data can be safely read by multiple readers. But writing concurrently is unsafe."

- Only for jj-managed repositories.
  If the current directory is not a jj repository, don't use this skill.
- Must be called once right before introducing any change to repo either directly via edits or indirectly via shell and other means. Right before and no earlier than necessary. For example, separate workspace

## Prerequisites

Use other Jujutsu skills or MCPs in combination with this skill if they are available.

These checks and sub-tasks must be done before the main workflow.

- Deterministic script: `preflight.rs` (run with `rust-script`). It verifies the repo is a jj repo colocated with Git, confirms `.agents/workspaces/` is git-ignored (exits nonzero with an actionable message otherwise), and creates the directory if missing.
  - Supports `--dry-run` to report without mutating.
  - Stop on nonzero exit and follow its message (e.g. add `.agents/workspaces/` to `.gitignore` in a separate commit first).

## Workflow

1. Run the deterministic script `create-workspace.rs <meaningful-task-specific-name>` (via `rust-script`) to create the new jj workspace.
   - Validates the workspace name is a single path component.
   - Supports `--dry-run`.
   - Prints `WORKSPACE_PATH=...` plus the manual steps to follow.
2. Use your harness's command (like "/cd") for Opencode to change the working directory of the current agentic session to the newly created workspace (`WORKSPACE_PATH`).
  0. if you don't have such capability, stop to prompt me to go there manually
  1. If you can do that, do and proceed to the next workflow step
3. Make sure the new task workspace brances out of the latest non-empty change of the default workspace
4. Once you're in the task workspace and it is up-to-date, start a new change with `jj new` or stay on the top change if it's empty. Decsribe the indended change via `jj describe` or equivalent
5. Once you describen the new intended change, you can now start editing files according to your task