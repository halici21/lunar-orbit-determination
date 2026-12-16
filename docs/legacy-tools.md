# Earlier interfaces and documents

The maintained desktop entry point is [desktop_app/main.py](../desktop_app/main.py).
Windows users can use [launch_lunar_od.cmd](../launch_lunar_od.cmd).
The current workflow is documented in [RESULT_WORKFLOW.md](../desktop_app/RESULT_WORKFLOW.md).

| File or directory | Status |
| --- | --- |
| [legacy/lunar_od_app.py](../legacy/lunar_od_app.py) | Earlier Tkinter desktop tool; not the current recorded-run workspace |
| [legacy/ui_server.py](../legacy/ui_server.py) and [legacy/ui/](../legacy/ui/index.html) | Earlier local HTTP/HTML tool; not the current PyQt5 workflow or a hosted site |
| docs/development/records/desktop/UI_README.md | Historical interface proposal |
| [docs/plans/archive/pyqt5-desktop-app-brief.md](plans/archive/pyqt5-desktop-app-brief.md) | Earlier desktop implementation brief (archived plan) |
| docs/development/records/desktop/PYQT5_DESKTOP_APP_README.md | Earlier desktop implementation brief, despite the README filename |
| [docs/plans/archive/performance-optimization-plan.md](plans/archive/performance-optimization-plan.md) and docs/development/records/repository/PROJECT_CONTEXT.md | Development planning/context; check dates and qualification reports before relying on status claims |
| archive/ | Preserved worktree snapshots and conflict evidence, not executable production modules |

Earlier tools are grouped under `legacy/`; [the migration guide](../legacy/README.md)
lists their new commands. The maintained Windows setup/launch commands are
unchanged. Targeted regressions check legacy HTTP resources and checkout-local
paths; these tools do not have the current artifact/session contract.

Historical documents can mention old branch names, python_port paths, test
counts, models and planned features. Current installation guidance is in the root
README and Windows quickstart. Scientific authority belongs to the relevant
qualified model/report, not an old UI brief.

Historical branches remain reachable through the branch-history/2026-10-10/
tags. [The consolidation audit](development/records/repository/branch_consolidation_2026-10-10/README.md)
records merge decisions and pending-work preservation.
