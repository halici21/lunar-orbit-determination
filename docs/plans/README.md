# Plans

Work plans live here, in two folders:

- `active/`: plans with open work packages. Update the plan as work packages close.
- `archive/`: finished, superseded or abandoned plans. They are history, not current instructions.

## Rules

1. Put a new work plan in `active/`.
2. When every work package of a plan is closed or dropped, move the plan to `archive/` with
   `git mv`. Do not delete a plan.
3. Add one line at the top of an archived plan: the date and why it was archived.
4. When you move a plan, add or update its entry in the
   [path manifest](../development/path-migration.json), fix the links that point to it, and run
   `python tools/check_repository.py`.

Predeclarations (`studies/phase17/configs/*_predeclaration.*`, the
[paired benchmark plan](../research/paired-benchmark-plan.md)), decision records (`docs/adr/`) and the
public [roadmap](../roadmap.md) are not work plans and stay where they are: tests, scripts and
frozen records read them at their current paths.

## Active

| Plan | Scope |
|---|---|
| [V&V programme](active/vv-program.md) | Phases F0-F8 and their work packages (Turkish) |

## Archive

| Plan | Archived | Why |
|---|---|---|
| [Performance optimization plan](archive/performance-optimization-plan.md) | 2026-12-14 | Already marked historical; task status belongs to the original plan |
| [PyQt5 desktop app brief](archive/pyqt5-desktop-app-brief.md) | 2026-12-14 | First desktop iteration; replaced by the [desktop result workflow](../../desktop_app/RESULT_WORKFLOW.md) |
