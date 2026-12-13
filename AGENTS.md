# AGENTS.md — openvax2

Guide for coding agents working in `openvax2`.

## Scope

`openvax2` is the modern OpenVax upstream input-preparation pipeline feeding `vaxrank` (not a monorepo). It owns:

- Flexible local and cloud I/O (`local`, `s3://`, `gs://`, `https://`, SRA) across BAM, CRAM, FASTQ, VCF, and clinical vendor delivery manifests/PDFs (BostonGene, Tempus, etc.).
- Modern CPU-first curated tools (`minibwa`, `bwa-mem2`, `minimap2`, `mutect2`, `strelka2`, `bcftools-germline`, `manta`, `delly`, `sniffles2`, `star`, `arriba`, `lilac`, `mhc-baf`, `t1k`, `piscem` + `piscem-infer`, `oarfish`, `kallisto`, `salmon`).
- Remote execution via `runplz` (`colab`, `brev`, `gcp`, `aws`, `modal`, `ssh`) or `local`, with direct cloud output sync (`s3://`, `gs://`) and canonical `vaxrank` input assembly.

## Rules

1. Never commit directly to `main`; always branch and land via PR.
2. Keep `openvax2`'s core Python dependencies minimal (stdlib-first; external bioinformatics tools, `runplz`, `pypdf`, cloud SDKs, and `vaxrank` stay optional).
3. Run `./lint.sh` (`ruff check` + `ty check --error-on-warning`) and `./test.sh` (`pytest`) before opening a PR.
4. Never commit patient PHI, vendor credentials, or large sequencing fixtures.
