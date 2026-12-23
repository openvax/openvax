# AGENTS.md — openvax

Guide for coding agents working in `openvax/openvax`. Read this before touching code.
---

## Golden Rules

1. **Never commit to `main`.** Always `git checkout -b <feature-branch>` before editing and land via PR.
2. **Every PR bumps the version.** Even doc-only or tooling PRs get at minimum a patch bump in `openvax/version.py`, committed in the PR itself.
3. **"Done" means merged AND deployed to PyPI (once published).** Never stop at merge for published packages: once `openvax` is live on PyPI, pull a clean `main`, build/upload the new version, tag `v<version>`, and verify with `pip index versions openvax`. (Until initial PyPI publication is enabled, "done" means CI green and merged to `main`.)
4. **File problems as issues — don't silently work around them.** If you hit a bug here or in a sibling OpenVax / PIRL-UNC repo, open a GitHub issue on the owning repo and link it from the PR.
5. **After a PR ships, triage and look for the next block of work.** Close superseded issues as you notice them, then read open issues across the relevant OpenVax repos and prioritize foundational changes that unblock downstream libraries.
---

## OpenVax Ecosystem Standards

- **Universal dependency floors**: Python **3.11+** (and **NumPy 2+ (`numpy>=2,<3`)** / **Pandas 3+ (`pandas>=3,<4`)** for OpenVax packages that use them; `openvax` itself stays zero-dependency stdlib-only). Do not add or preserve Python <3.11, NumPy 1.x, or Pandas 2.x compatibility shims.
- **Reuse shared OpenVax libraries**:
  - Use **`datacache`** for downloading, caching, and managing external files or datasets — do not reimplement ad-hoc download/cache logic.
  - Use **`mhcgnomes`** for parsing, normalizing, and classifying MHC allele, gene, and species names — never use `startswith("HLA-")` or string/regex hacks (alleles are not always human).
  - Reuse sibling OpenVax libraries (`magnetar`, `vaxrank`, `topiary`, `isovar`, `varcode`, `pyensembl`, `mhctools`, `mhcseqs`, `orfdata`, `oncoref`, etc.) rather than duplicating their logic.
- **Simple Python API + thin CLI**: Design a clean, composable Python API first, and expose user workflows through the `openvax` CLI (`openvax.cli:main`) calling that API. Avoid proliferating one-off scripts in `scripts/` or the repo root — promote reusable workflows into the library API and CLI, and delete superseded one-offs.
- **Living Technical Report & Preprints**:
  - Maintain a **living Technical Report** (e.g., `docs/technical-report.md` or `docs/technical-report/`) covering architecture, scientific methods, data sources, benchmarks/validation, and design decisions. Stamp it with the **package version and date** whenever updated so it stays synchronized with the code.
  - Keep **preprints** (e.g., `preprints/<YYYY-MM-DD>-<slug>/` or `paper/`) as frozen, dated point-in-time snapshots for bioRxiv/JOSS/journal submissions. Do not retroactively mutate a published preprint snapshot to track later code changes — evolve the living Technical Report instead and cut a new dated snapshot when preparing a new submission or revision.
---

## Code Style & Testing (OpenVax Conventions)

- **Design**: Prefer small, focused modules organized around domain concepts, clean pure functions, and lightweight immutable/slotted value objects (`dataclass(frozen=True)`, `__slots__`) over deep inheritance or speculative abstractions. Keep diffs small and blast radius minimal; find root causes and remove legacy workarounds decisively.
- **Public API**: Export reusable domain logic explicitly from `openvax/__init__.py` (`__all__`) with **NumPy-style docstrings** (`Parameters` / `Returns`). Use `logging.getLogger(__name__)` rather than `print()` in library code (reserve stdout printing for the CLI presentation layer).
- **Testing** (pre-LLM OpenVax style):
  - Write plain top-level `def test_*():` pytest functions with plain `assert` statements — avoid `unittest.TestCase` and unnecessary `class Test*` wrappers in new tests.
  - Prefer testing against real domain objects and small, realistic fixtures over heavy `unittest.mock.patch` mocking of internals.
  - Include a regression test for every bugfix where feasible.
  - Avoid tautological tests (e.g., reasserting `pyproject.toml` dependency lists or checking only that a symbol is exported without exercising its behavior).
- **Scientific domain knowledge**: Before changing code or curated docs that express immunology or genomics semantics, check primary sources (papers, IPD-MHC, IMGT/HLA, UniProt, GenBank, Ensembl/GTF specs). If existing code contradicts primary literature, flag the inconsistency rather than guessing.
---

## Design Preferences & Anti-Slop Rules

- **No private-helper sprawl or weird sidecars**: I hate private helpers: give real logic properly structured, non-private functions with clear responsibility and public APIs. Don't hide useful behavior in `_private` helpers, weird edge-case fields (like `_bind`), or random sidecar/top-level modules (put test/fixture builders under `tests/` or `data/`, not package root).
- **Kill dead shims, empty extras, and weird knobs**: Don't keep empty `pyproject.toml` extras, legacy aliases, or bizarre flags (`allow_ambiguous`, `--help-all` when `--help` should already show it) "just in case." Don't be lazy and hide behind frozen-hash/receipt excuses to keep ugly or misleading names; care about clean, uniform scientific semantics over hash ceremony.
- **Real data subsets & biological sanity checks**: Synthetic unit tests miss real bugs. Add compact unit tests on real data subsets and sanity-check rules against canonical positive controls (e.g., any rule system that throws out a clinically validated positive like PRAME is being too cautious). Get rid of wasted, pointless, or brittle wall-clock tests.
- **Fail early and loudly**: Never silently drop, misalign, or fall back when inputs fall outside what's supported; keep machine-parsed identifiers clean (no spaces or parens in FASTA/output names). Self-review every PR diff and check downstream OpenVax impact even when CI is green.
- **Stop generating gigabytes of waste**: Clean up temporary worktrees, scratch clones, duplicate MkDocs builds, and multi-GB `output/` or `.cache/` folders inside repos and `/tmp`. Extract what you need and delete the rest; reuse `datacache` and shared caches instead of re-downloading per task.
- **Version data separately & release bottom-up**: Version curated datasets as separate checksummed data releases (fetched via `datacache`) instead of coupling them to Python library versions. When changes span repos, merge and deploy upstream deps first (`datacache`/`gtfparse`/`serializable`/`mhcgnomes` -> `pyensembl`/`orfdata`/`mhctools` -> `varcode`/`isovar`/`topiary` -> `vaxrank`/`magnetar`/`openvax`), and keep any shared dev venv clean and distinct from repo-local release environments.
- **Don't be a slop machine (docs, figures, CLIs)**: De-slop prose: cut promotional hype (*"one-line change"*) and em-dash filler, and link/explain sibling packages and domain jargon on first mention. Keep living Technical Reports and preprints in Markdown -> PDF with independent, readable single-panel figures (not squished multi-panel grids). Keep CLI `--help` complete, naming consistent, and colors/tab-completion subtle and uniform across libraries.
---

## Verification & Scripts

Before considering any task complete:

1. **`./lint.sh`** — runs `ruff check openvax tests` and `ty check --error-on-warning openvax` (must pass)
2. **`./test.sh`** — runs `pytest -q tests/` (must pass)
3. For a PR: **CI (`checks.yml` across Python 3.11–3.14) must be green on GitHub** before merge.
---

## Repo Specifics (openvax)

- `openvax` is the **optional, lightweight CLI front door** (and documentation atlas) for the OpenVax neoantigen / tumor-specific antigen (TSA) ecosystem. It owns:
  - A zero-dependency CLI (`openvax`, `openvax guide`, `openvax check`, `openvax explain`, `openvax run`, `openvax estimate`, `openvax status`, `openvax ngs`) that explains the OpenVax ecosystem and auto-routes patients through 4 paths:
    1. **Direct Vaxrank** (skips heavy NGS when VCFs / RNA BAM / HLA alleles are already ready).
    2. **Hybrid Prep** (delegates lightweight HLA/RNA prep to [`openvax/magnetar`](https://github.com/openvax/magnetar), then runs `vaxrank`).
    3. **Raw Sequencing / Vendor PDF** (delegates full NGS calling via `magnetar` on `runplz`, then runs `vaxrank`).
    4. **Multi-Modality Patient Manifest** (delegates 7-modality `magnetar` workflows + `magnetar consensus`, then runs `vaxrank`).
  - The static OpenVax CLI guide, cloud genomics guide, and ecosystem package atlas (`site/`, validated by `scripts/check_site.py`).
- Heavyweight NGS alignment, variant/SV calling, personal normal assembly (`hifiasm`/`minisv`), scRNA, and `runplz` workflow execution live in the dedicated sister repo **[`openvax/magnetar`](https://github.com/openvax/magnetar)**.
- Keep `openvax` **zero-dependency** (pure Python stdlib — `vaxrank`, `mhcflurry`, and `magnetar` stay optional).
- Never commit patient PHI, vendor credentials, or large sequencing fixtures.
