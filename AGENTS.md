# AGENTS.md — openvax

Guide for coding agents working in `openvax/openvax`.

## Scope

`openvax` is the **lightweight, friendly CLI front door** (and documentation atlas) for the OpenVax neoantigen / tumor-specific antigen (TSA) ecosystem. It owns:

- A zero-dependency, colorful CLI (`openvax`, `openvax guide`, `openvax check`, `openvax explain`, `openvax run`, `openvax ngs`) that explains the OpenVax ecosystem and auto-routes patients through 4 clear paths:
  1. **Direct Vaxrank** (skips heavy NGS completely when VCFs / RNA BAM / HLA alleles are already ready).
  2. **Hybrid Prep** (delegates lightweight HLA/RNA prep to [`openvax/magnetar`](https://github.com/openvax/magnetar), then runs `vaxrank`).
  3. **Raw Sequencing / Vendor PDF** (delegates full NGS calling via `magnetar` on `runplz`, then runs `vaxrank`).
  4. **Multi-Modality Patient Manifest** (delegates 7-modality `magnetar workflow` + `magnetar consensus`, then runs `vaxrank`).
- The static OpenVax ecosystem atlas (`site/`) and cross-package release helpers (`scripts/`, `releases/`).

Heavyweight NGS alignment, variant/SV calling, personal normal assembly (`hifiasm`/`minisv`), scRNA, and `runplz` workflow execution live in the dedicated sister repo **[`openvax/magnetar`](https://github.com/openvax/magnetar)**.

## Rules

1. Never commit directly to `main`; always branch and land via PR.
2. Keep `openvax` **zero-dependency** (pure Python stdlib — `vaxrank`, `mhcflurry`, and `magnetar` stay optional).
3. Run `./lint.sh` (`ruff check` + `ty check --error-on-warning`) and `./test.sh` (`pytest`) before opening a PR.
4. Never commit patient PHI, vendor credentials, or large sequencing fixtures.
