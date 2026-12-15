# Security policy

## Supported versions

| Version | Security fixes |
|---|---|
| `main` | Yes |
| Latest application pre-release | In the next pre-release; use `main` until then |
| Older pre-releases | No |

## Report a vulnerability

Do not describe the vulnerability in a public issue or pull request.

1. Open the [Security tab](https://github.com/halici21/lunar-orbit-determination/security) and
   select **Report a vulnerability**.
2. If that button is not available, open an
   [issue](https://github.com/halici21/lunar-orbit-determination/issues/new) that only asks for a
   private contact. Give no details there.
3. In the private report, give the commit or release, the steps, the effect and a small example
   file if you have one. Remove personal paths and credentials.

This is a research project without a support contract. It gives no guaranteed response time.

## What to report

- Code execution, or a file written outside the chosen folder, caused by an input file: a
  scenario, a recorded result, a tracking file, an orbit file or a SPICE kernel.
- A release asset that does not match its published SHA-256 sums.
- A download script that accepts a file with a wrong checksum.
- A credential or private data in the repository or in a release.

A wrong scientific result is not a security problem. Use the
[scientific inconsistency form](https://github.com/halici21/lunar-orbit-determination/issues/new?template=scientific.yml).

## What the software opens

The library and the desktop read and write local files and open no network port. Three scripts in
`tools/` download files and check their SHA-256: `fetch_kernels.py`, `fetch_gravity.py` and
`build_windows_portable.py`.

The old interface `legacy/ui_server.py` is kept for reference. It starts a web server without
authentication, and other computers on the network can reach it. Run it only on a network that you
trust.
