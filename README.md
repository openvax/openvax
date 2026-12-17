[![Checks](https://github.com/openvax/openvax/actions/workflows/checks.yml/badge.svg)](https://github.com/openvax/openvax/actions/workflows/checks.yml)
[![License: Apache 2.0](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)

# OpenVax2

**OpenVax2** is the modern OpenVax upstream input-preparation pipeline feeding [Vaxrank](https://github.com/openvax/vaxrank) (successor to the older Snakemake/Docker [neoantigen-vaccine-pipeline](https://github.com/openvax/neoantigen-vaccine-pipeline)).

It handles raw sequencing inputs across local and cloud storage (`local`, `s3://`, `gs://`, `https://`, SRA, and vendor delivery PDFs/manifests from providers like BostonGene or Tempus), runs modern CPU-first tools locally or remotely via `runplz` (Colab, Brev, GCP, AWS, Modal, SSH), syncs outputs straight to local or cloud destinations (`s3://`, `gs://`), and assembles ready-to-run `vaxrank` flags.

## Modern toolset (CPU-only by default, zero heavy core dependencies)

| Stage | Default | Opt-in alternatives | Vaxrank input |
|---|---|---|---|
| **Short-read DNA alignment** | [`minibwa`](https://github.com/lh3/minibwa) (Heng Li) | `bwa-mem2` | Indexed tumor/normal BAM |
| **Long-read DNA alignment** | [`minimap2`](https://github.com/lh3/minimap2) | — | Indexed long-read BAM |
| **BAM & CRAM slicing** | `samtools view -T <ref>` | Remote `.bai` / `.crai` slicing | Sliced MHC/APM BAM |
| **Somatic SNVs & indels** | `mutect2` (GATK) | `strelka2` | `--vcf` |
| **Matched germline** | `bcftools-germline` | — | `--germline-vcf` (Isovar cis-phasing) |
| **Somatic structural variants** | `manta` (short-read) / `severus` (long-read) | `delly`, `savana`, `nanomonsv`, `sniffles2` | Repeatable `--vcf` & Arriba `-d` |
| **Purity / CN / clonality** | — | `purple` (AMBER+COBALT+PURPLE, wires CN into LILAC & emits `purity_evidence.json`), `sequenza` (cross-species CN), `facets`, `savana` (long-read) | `--clonality-input`, `--cn-segments`, `--purity-evidence` |
| **Chimeric RNA & fusions** | `star` (2-pass `--chimSegmentMin 12`) + `arriba` (DNA SV `-d` wired) | `star-fusion` | `--bam` (Isovar + SV-RNA), `--fusions` |
| **MHC typing, DNA LOH & BAF** | Hartwig `lilac` v2.0.1 + `mhc-baf` (`chr6p` + `B2M`) | `t1k-dna`, `lohhla` | `--mhc-alleles-file`, `--mhc-allele-status` |
| **MHC RNA ASE & APM** | `t1k-rna` (patient-allele-filtered + `TAP1`/`TAP2`) | `arcashla` | Merged into `--mhc-allele-status` |
| **Bulk linear TPM** | [`piscem`](https://github.com/COMBINE-lab/piscem) + `piscem-infer` (short-read) / [`oarfish`](https://github.com/COMBINE-lab/oarfish) (long-read) | `kallisto`, `salmon` | `--gene-expression` |
| **Bulk RNA context & purity** | — | `trufflepig` (included in `openvax-clinical` preset) | Merged into `--purity-evidence` |

## Quick start

```bash
pip install -e .

# List curated tools, presets, and environment readiness (see docs/pipeline.md)
openvax2 tools
openvax2 presets
openvax2 doctor --preset openvax --backend local

# Extract & classify S3/GCS bucket paths from a clinical vendor PDF (e.g. BostonGene / Tempus)
openvax2 intake clinical_delivery.pdf

# Plan & render a remote Colab/Brev CPU pipeline directly from a PDF manifest, syncing outputs to S3
openvax2 run \
  --intake clinical_delivery.pdf \
  --preset openvax \
  --backend brev \
  --output s3://my-bucket/patients/BG010720 \
  --dry-run

# Lightweight remote-sliceable MHC + RNA prep (slices HTTP/S3/GCS BAM/CRAM without full WGS download)
openvax2 run \
  --sample COLO829 --genome-build GRCh37 \
  --tumor-dna-bam http://.../COLO829T.bam \
  --normal-dna-bam http://.../COLO829R.bam \
  --rna-sra-url SRR8615617 \
  --preset mhc-rna --backend colab \
  --output gs://my-bucket/colo829 --dry-run

# Assemble completed tool outputs into ready-to-run Vaxrank flags (or run Vaxrank directly with --run-vaxrank)
openvax2 assemble ./openvax2_out --sample COLO829
openvax2 assemble ./openvax2_out --sample COLO829 --run-vaxrank --vaxrank-output-dir ./vaxrank_out --vaxrank-arg=--mhc-predictor --vaxrank-arg=mhcflurry

# Inspect or resolve a shared DNA/RNA tumor purity evidence record (docs/purity-evidence.md)
openvax2 purity inspect docs/examples/purity_evidence/conflicting_assays.v1.json
openvax2 purity select docs/examples/purity_evidence/rna_only.v1.json --allow-rna-proxy --vaf 0.20 --json
```

## Development

```bash
./lint.sh
./test.sh
```
