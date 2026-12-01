---
name: deterministic-skills
description: Replace textual skill steps, invariants, and requirements with deterministic programmatic scripts. Language-agnostic; defaults to shell scripts unless specified.
---

# Deterministic Skills

Turn prose instructions in a skill into deterministic, testable scripts.

## When to use

- A skill step is deterministic and repeatable (checks, file ops, VCS commands).
- You want edge cases covered and tested.
- Non-deterministic parts (human judgment, free-form text, directory changes owned by the agent) stay as prose between scripts.

## Process

1. Identify deterministic steps, invariants, and requirements in the target skill.
2. Split them into small scripts, one per well-defined step. Keep non-deterministic steps as prose between scripts.
3. Default language: shell (sh/bash). If the user specifies another language, use it.
4. Add `--dry-run` to every script that mutates state, so it can be tested safely.
5. Handle edge cases explicitly: invalid args, missing tools/repos, already-existing paths, non-ignored dirs, etc. Exit nonzero with actionable messages.
6. Place scripts next to the skill file (`.agents/skills/<skill>/`).
7. Test each script with `--dry-run` and (where safe) real runs.
8. Update the skill's SKILL.md to reference the scripts and the remaining prose steps.

## Conventions

- Scripts must be executable and self-contained.
- Print machine-readable key lines (e.g. `KEY=value`) plus human hints.
- Never perform non-deterministic actions like changing the session working directory; leave those to the agent.
- Fail fast; don't partially mutate state.
