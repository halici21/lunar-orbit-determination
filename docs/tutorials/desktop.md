# Desktop walkthrough and data-free tutorial

The Windows portable download includes its own CPython runtime and dependencies.
Extract the **whole** ZIP into a writable directory, then double-click
`LunarOD.cmd`. A separate Python installation or pip command is not required.
Keep the `app` and `runtime` folders beside the launcher.

Get the named `windows-x64-portable.zip` asset from
[GitHub Releases](https://github.com/halici21/lunar-orbit-determination/releases).
The wheel is the scientific library; the source ZIP uses the documented setup
commands. The portable build is an unsigned alpha ZIP, not an installer.
The last published build, `v0.1.0-alpha.5`, is older than the pages shown here. Use a source
checkout of `main` to see the same pages.

## First calculation without external data

A [one-minute recording](../media/desktop/desktop-walkthrough.mp4) shows these steps in the
real application, with Turkish captions.

1. Open **Örnek → Verisiz sentetik eğitimi başlat**.
2. Follow the real calculation in **Koşu**; it runs in a cancellable child process.
3. **Çözüm** opens after the completion record is written. Inspect position
   and velocity differences, normalized NIS, individual records and source details.
4. To compare the two generated runs, open **Karşılaştır** and select
   `tutorial_seed_41000_ukf_updates.csv` and `tutorial_seed_41001_ukf_updates.csv`
   from that run's output directory. The measurement/initial-error seed differs;
   this is a descriptive comparison of two realizations, not an estimator ranking.
   Set **İncelenen değişken** to **Gürültü seed'i**. The checklist then marks the noise
   seed as the declared variable and the start error, which has its own seed, as
   another difference.

Results live under `app/results/tutorial/` in a portable download, or
`results/tutorial/` in a source checkout. The monitor and result source inspector
show the exact directory. Preserve that directory before replacing an application
version. Cancelling a tutorial does not publish a successful completion record.

The tutorial computes real square-root UKF updates for two seeded synthetic
arcs. Each contains 124 range/azimuth/elevation observations and 31 truth states.
Its force model is lunar point mass, its stations and identity frame transform
are synthetic, and it retains all scheduled observations. Explicit prior, zero
process noise, seeds and input/output identities are saved with the artifacts.
It is a Level-0 educational example. The environment page may correctly report
missing kernels while this independent tutorial remains runnable.

## Explore a stored run

In a source checkout, open **Örnek → Kayıtlı sentetik eğitimi aç** to load the
committed seed 41000 result. In **Çözüm → Hata ve kovaryans**, choose a metric with
**Gösterge**. Click the plot to reveal the selected update and its station, or
use the arrow keys to step between records. The time slider,
record table and orbit marker follow the selection. **Oynat** steps through
the visible source records. The orbit marker identifies the closest stored
state and labels it when its epoch differs from the selected update.

![Trust summary, error chart and the selected record of the synthetic tutorial](../images/pages/console-1440x900-workspace.png)

Use **Bu epoku karşılaştır…** and choose `tutorial_seed_41001_ukf_updates.csv`
to carry the selected record and time window to the comparison page. The
existing exact epoch, arc and station matching rules apply. The differences
shown are B − A for the recorded quantities.

![The two tutorial runs on Karşılaştır with the noise seed as the declared variable](../images/pages/comparison-1440x900-workspace.png)

[All pages](../images/README.md) are captured at two window sizes and on both palettes.

Open the **Yörünge** tab for the recorded orbit. For optional interactive 3D, install
VisPy into the desktop environment with `python -m pip install vispy`. Select
**3B · VisPy** to rotate the recorded orbit, zoom, and toggle the path and
sample points independently. The native Qt projection remains available when
the installation or graphics driver cannot provide an OpenGL context.

## SPICE-backed scientific scenarios

For ordinary scenarios, choose and verify your own kernel directory in
**Ayarlar**. The portable download does not redistribute SPICE kernels, large
gravity fields or historical private campaign inputs. Follow the
[Windows data setup](../windows-quickstart.md) and
[support matrix](../validation/support-matrix.md).

`Verify.cmd` independently checks the bundled files/imports, real QProcess
execution, cancellation, tutorial calculation and desktop shutdown. It records
results under the portable application's `qualification/` directory.
`LunarOD.cmd --check` runs the same checks without a final pause. Generated
interpreter caches are runtime state; immutable files are checked before and
after normal application execution.
