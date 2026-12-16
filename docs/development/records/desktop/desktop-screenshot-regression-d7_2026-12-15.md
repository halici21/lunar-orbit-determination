# Screenshot regression of every page (D7)

- Date: 2026-12-15
- Request: the owner said "D7'ye başla" (start D7). Scope from
  [desktop-design-brief.md](../../desktop-design-brief.md) §10.
- Base: `0750e18` (head of PR #205, D6)
- Receipt: [desktop-screenshot-regression-d7-receipt_2026-12-15.json](desktop-screenshot-regression-d7-receipt_2026-12-15.json)
- No byte-preserved file changed. No run, record or estimator number changed.

## What changed

| Area | Change |
|---|---|
| Captures | [`docs/images/pages`](../../../images/README.md): 63 pictures, and `captures.json` with the hash of each picture and of each font file. 10 locations at 1440 × 900 and 1024 × 700 on 2 palettes (40), and each whole page and each tab of Çözüm, Karşılaştır and Arşiv at 1440 × 1800 on the dark palette (23) |
| Tool | `tools/capture_desktop_pages.py` renders the real `MainWindow` offscreen. `--check` compares and writes the new and a difference picture to `outputs/desktop_pages`; `--update` replaces the captures. `tools/page_captures.py` has the plan and the comparison, without Qt. |
| Test | `tests/test_desktop_page_captures.py` renders all pages and compares each pixel. `tests/test_page_captures.py` checks the plan, the committed files and the comparison without Qt. |
| Documents | README, documentation site, desktop tutorial, Windows guide and `RESULT_WORKFLOW.md` use the current page names, buttons and pictures. |

## Why two renders are the same pixels

The content is fixed: the tutorial pair (seeds 41000 and 41001) and the LRO record, copied
to a temporary workspace with one file time; one recorded environment report in place of
the startup check; empty settings in a temporary file; the en-US number format;
matplotlib's own defaults; UTC; motion off; a text cursor that does not blink. A picture
counts when no page reads a file and two grabs 0.15 s apart are equal. Koşu and both Görünürlük views show their state
before a calculation, because their results need SPICE kernels.

The comparison has no tolerance. It is valid only with the recorded font files, because
another font version moves pixels without a change of the application. The render sees only
copies of these 9 files. With other versions of them the pixel test skips and names them;
with `--reference-platform` it fails. In every environment the test renders each page and
checks that no scroll area cuts off its content at the side.

## Defects that the captures showed

| Finding | Fix |
|---|---|
| The orbit preview of Yörünge tasarımı rotated although motion was off. | Its rotation starts only with motion on. The checkbox still starts it. |
| Çözüm (file line and "Köken" line) and Arşiv showed full paths with the user's folder names. | The paths are relative to the workspace folder; the tooltip keeps the full path. |
| The time axis of Çözüm › Tutarlılık showed 0.5 h as "500" with the label "T+ (sa) (x0.001)". Every plot with a unit in its label could do this. | The plots keep the unit of their label. |
| In a window higher than the page, the open drawer of Koşu took half of the free height and its button stood in the middle. | The page gets the free height. |
| At 1024 px the scroll arrows of the Çözüm tabs covered a tab name. | The arrows have the background of the tab bar. |
| Messages, a tooltip and buttons named pages that D2 renamed (Analiz, Sonuçlar, Çalıştır). | They name Çözüm and Koşu. |

## Walkthrough video

The video of 2026-10 showed the interface before D1 and the user's folder. On the owner's
request `docs/media/desktop` holds a new one: 60 s, 12 frames per second, 10 steps from the
Örnek menu to Arşiv, recorded from the clean commit named in `recording.json`.

- The recorder uses an empty workspace and settings in a file. It stops when a visible label,
  field, log or button holds the name of the user's folder. With the earlier Karşılaştır it did stop.
- Three more places showed the folder and are changed in the application: the job line, the
  command and the log of Koşu use paths relative to the workspace (the tooltips keep the full
  ones, with the interpreter), the log names the result file instead of printing the result JSON,
  and Karşılaştır folds the chosen files while they load. A load that fails or is cancelled
  opens them again.
- A template search for `\Users\` in the 88 different frames of the video gives at most 0.60; the
  old video gives 1.00.

The two runs of the video differ from the tutorial pair in `docs/media/desktop/data` (median
position error of seed 41000: 49.02 m, before 48.94 m; largest difference of one update 0.35 m, and 0.41 m for seed 41001).
The pair is a record of commit `2fa57e5`, which reproduces it byte for byte. `git bisect` names
`a2c8315` (WP4.4a, EST-12) as the first commit with other numbers: before it, the SR-UKF added an
absolute 1e-12 to each variance, which is 1 % of the variance of the 10 µrad angles of this
tutorial. The mean NIS is 0.7 % higher without it. The video has its own runs in `docs/media/desktop/walkthrough_data`. The pair stays, because tests and page captures
read it.

## Checks that the regression can fail

Each change was made alone, checked and taken back. The tab arrow, İstasyonlar button and
exception rows were measured on the first version (40 captures), the others on `fa5ea1d`:

| Change | Result |
|---|---|
| none, three times | 63 of 63 unchanged, exit 0 |
| a user `matplotlibrc` with another font size and line width | 63 of 63 unchanged |
| the tab arrow style removed | Çözüm at 1024 × 700 changed (159 px) |
| one character of a button on İstasyonlar | İstasyonlar changed (739 px) |
| a button of Çözüm › Genel görünüm renamed | that tab changed (1945 px) |
| a word of the motion text of Ayarlar changed | the whole-page capture changed (1274 px) |
| a button below the first screen of Arşiv renamed | the whole-page capture changed (1801 px) |
| a label 2000 px wide on Senaryo | all three page tests fail, also the two that run on any font |
| İstasyonlar raises an exception on import | the render stops, exit 1 |

## Independent review

A single-agent review of the first version (`131b800`) found six important and six minor
defects. All are fixed in `fa5ea1d`.

| Finding | Fix |
|---|---|
| Important: two tests of the orbit preview still expected a rotation with motion off. | `test_ground_track_layout.py` switches the rotation on first, as three other tests do. The assertions are the same. |
| Important: the captures held only the first screen and the first tab. Three changed pages gave "40 of 40 unchanged". | Whole-page and per-tab captures. They showed four of the defects above. |
| Important: İstasyonlar read the user's registry settings, so a custom station could get into a public picture. The committed pictures had none. | Every `QSettings` of the render uses a temporary file; a test reads its path in a new process. |
| Important: ◐, ✓ and ▸ came from fonts that were not recorded. | The render sees only the recorded files. |
| Important: the number format of the Windows region changed the pictures. | The render sets en-US. |
| Important: with other fonts almost nothing was tested, also not a part that is cut off. | The check measures every scroll area, not only the page. The documents state what the hosted runners do not test. |
| Minor: `matplotlibrc`; package versions were recorded but not shown. | Defaults are set; a failure names changed packages. |
| Minor: stale names in a tooltip and in four documents. | Corrected. |
| Minor: full path in Arşiv; no tooltip after a failed first load. | Both use the same function. |

## Not done

- The pixel comparison runs on the owner's machine with the `desktop` tier. On a machine
  with other versions of the font files it skips. A Windows font update needs `--update`.
- The comparison does not see dialogs, folded sections, table rows below the visible part,
  the right-hand tabs of Çözüm, and the light palette below the first screen.
- Ayarlar and the path fields of Karşılaştır still show full paths; there the path itself
  is the information.
- The pictures add 6.8 MB to the repository. A change of the shell changes all 63.
- Twelve captures of D2, D3, D4 and M1 in `docs/images` showed the user's Windows folder.
  On the owner's request a flat bar covers `C:\Users\<name>` in them; every other pixel is
  the same. Their receipts hold the new hashes, and the original ones under
  `captures_redacted`. The public git history still has the original files.
- At 1024 × 700 Karşılaştır and Arşiv scroll sideways by 112 px (minimum width 960 px, as
  before). The test holds this set of pages.
- Ayarlar and Senaryo show two vertical scroll bars, as before.
