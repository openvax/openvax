# Contributing to OpenVax

`openvax/openvax` owns the zero-dependency `openvax` CLI front door, the static CLI guide and package atlas (`site/`), and the shared purity-evidence v1 JSON schema/examples (`docs/schemas/`, `docs/examples/`). Individual scientific libraries (`pyensembl`, `varcode`, `isovar`, `mhctools`, `topiary`, `vaxrank`, `magnetar`, etc.) are developed and released from their own repositories.

## Local setup and checks

Use Python 3.11 or later in a repository-local virtual environment:

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -e ".[dev]"
./lint.sh
./test.sh
python3 scripts/check_site.py
node --check site/atlas/app.js
```

Keep `openvax` zero-dependency (Python standard library only in `[project].dependencies`). Optional tools (`vaxrank`, `mhcflurry`, `magnetar`) remain optional extras.

## Branches, versions, and pull requests

1. Branch off `main` (`git checkout -b <feature-branch>`); never commit directly to `main`.
2. Bump `__version__` in [openvax/version.py](openvax/version.py) in every PR.
3. Add or update plain top-level `def test_*():` pytest functions in [tests/test_openvax_cli.py](tests/test_openvax_cli.py) covering behavioral changes and bug fixes.
4. Ensure `./lint.sh`, `./test.sh`, `python3 scripts/check_site.py`, and GitHub Actions (`Checks` across Python 3.11–3.14 and `CLI documentation`) are green before merging.

## Licensing

Contributions are licensed under Apache License 2.0 (see [LICENSE](LICENSE)). Never commit patient PHI, vendor credentials, or large sequencing fixtures.
