# OpenVax

[![Checks](https://github.com/openvax/openvax/actions/workflows/checks.yml/badge.svg)](https://github.com/openvax/openvax/actions/workflows/checks.yml)
[![Python 3.11–3.14](https://img.shields.io/badge/python-3.11%20%7C%203.12%20%7C%203.13%20%7C%203.14-blue)](https://github.com/openvax/openvax/blob/main/pyproject.toml)
[![Ruff](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json)](https://github.com/astral-sh/ruff)
[![Checked with ty](https://img.shields.io/badge/type--checked-ty-261230)](https://github.com/astral-sh/ty)
[![Zero core dependencies](https://img.shields.io/badge/core%20deps-stdlib%20only-brightgreen)](https://github.com/openvax/openvax/blob/main/pyproject.toml)
[![License: Apache-2.0](https://img.shields.io/badge/license-Apache--2.0-blue.svg)](https://github.com/openvax/openvax/blob/main/LICENSE)

**Lightweight, friendly CLI front door** to the [OpenVax](https://github.com/openvax) neoantigen & tumor-specific antigen (TSA) prediction ecosystem.

```
  magnetar (optional heavy NGS on runplz) ──▶ varcode + isovar + mhcflurry ──▶ vaxrank (ranked TSA peptides)
  ▲ Skip completely if you already have VCFs + RNA BAM + HLA alleles!
```

`openvax` stays **zero-dependency** and tiny:
- **Already have somatic VCF(s) + tumor RNA BAM + HLA alleles?** `openvax run` skips heavy NGS completely and launches **[`vaxrank`](https://github.com/openvax/vaxrank)** directly.
- **Starting from raw DNA/RNA FASTQs, BAM/CRAM/uBAMs, vendor PDFs (BostonGene/Tempus), or a 7-modality YAML manifest?** `openvax run` delegates heavy NGS preparation cleanly to our sister repo **[`openvax/magnetar`](https://github.com/openvax/magnetar)** (running on [`runplz`](https://github.com/pirl-unc/runplz) across [Slurm](https://slurm.schedmd.com/) HPC with [Apptainer](https://apptainer.org/)/Singularity, [GCP](https://cloud.google.com/compute), [Modal](https://modal.com/), [NVIDIA Brev](https://brev.nvidia.com/), [AWS](https://aws.amazon.com/ec2/), [Google Colab](https://colab.research.google.com/), SSH, or locally), then hands assembled outputs straight to **`vaxrank`**.

## Quick Start

```bash
# 1. Print the colorful visual guide to OpenVax & all 4 paths
openvax

# 2. See which ecosystem tools and paths are ready locally
openvax check

# 3. Preview what your inputs will do (no execution)
openvax explain --vcf somatic.vcf.gz --rna-bam tumor.rna.bam --mhc-alleles HLA-A*02:01,HLA-B*07:02 -o ./out

# 4. Path 1 — Direct Vaxrank (skips heavy NGS completely!)
openvax run \
  --vcf somatic.vcf.gz \
  --rna-bam tumor.rna.bam \
  --mhc-alleles HLA-A*02:01,HLA-B*07:02 \
  -o ./vaxrank_out

# 5. Path 2 — Hybrid prep (reuses existing VCFs; delegates MHC/RNA prep to magnetar -> vaxrank)
openvax run \
  --vcf somatic.vcf.gz \
  --tumor-dna-bam s3://bucket/tumor.cram \
  --rna-fastq-1 tumor_rna_R1.fq.gz \
  -o ./hybrid_out

# 6. Path 3 — Raw sequencing or vendor PDF (delegates heavy NGS to magnetar on runplz -> vaxrank)
openvax run --intake delivery.pdf --backend slurm --gpu -o gs://bucket/patient1

# 7. Path 4 — 7-modality PatientManifest (multi-container magnetar workflow + consensus -> vaxrank)
openvax run --manifest patient.yaml --backend slurm --gpu --reconcile-vcfs -o ./patient1_out

# 8. Pass any heavy NGS command straight to magnetar
openvax ngs preflight --manifest patient.yaml --resolve-out patient.resolved.yaml
openvax ngs consensus --somatic ILMN_WES=wes.vcf.gz --somatic PB_WGS=pb.vcf.gz -o ./cons_out
```

## Ecosystem Split & Tool Links

| Repository | Role |
|---|---|
| **[`openvax/openvax`](https://github.com/openvax/openvax)** (`openvax` CLI) | Ultra-lightweight front door, path guide, environment checker, and direct `vaxrank` / `magnetar` router |
| **[`openvax/magnetar`](https://github.com/openvax/magnetar)** (`magnetar` CLI) | Heavyweight 7-modality cancer NGS pipeline running on [`runplz`](https://github.com/pirl-unc/runplz) — see the full **[Magnetar tool & paper reference](https://github.com/openvax/magnetar/blob/main/docs/tools.md)** (`Parabricks`, `bwa-mem2`, `minibwa`, `minimap2`, `DeepSomatic`, `ClairS`, `Mutect2`, `Severus`, `hifiasm`+`minisv`, `Manta`, `PURPLE`/`LILAC`, `T1K`, `STAR`+`Arriba`, `piscem`, `simpleaf`, `oarfish`, `pbfusion`, `longcallR`, `modkit`, `TRUST4`) |
| **[`openvax/vaxrank`](https://github.com/openvax/vaxrank)** | Neoantigen & tumor-specific antigen vaccine peptide ranking |
| **[`openvax/topiary`](https://github.com/openvax/topiary)** | Epitope prediction & unified target-ORF scoring |
| **[`openvax/isovar`](https://github.com/openvax/isovar)** | RNA-supported mutant peptide assembly & phasing |
| **[`openvax/varcode`](https://github.com/openvax/varcode)** / **[`openvax/pyensembl`](https://github.com/openvax/pyensembl)** | Genomic variant effect prediction & reference genome annotations |
| **[`openvax/mhctools`](https://github.com/openvax/mhctools)** / **[`openvax/mhcflurry`](https://github.com/openvax/mhcflurry)** / **[`openvax/mhcgnomes`](https://github.com/openvax/mhcgnomes)** | MHC Class I/II binding/presentation prediction & allele normalization |
| **[`pirl-unc/runplz`](https://github.com/pirl-unc/runplz)** | Multi-cloud / HPC Python job orchestration (`Slurm`, `GCP`, `Modal`, `Brev`, `Colab`, `AWS`, `SSH`, `local`) |
| **[`pirl-unc/pirlygenes`](https://github.com/pirl-unc/pirlygenes)** / **[`pirl-unc/trufflepig`](https://github.com/pirl-unc/trufflepig)** / **[`pirl-unc/tcrsift`](https://github.com/pirl-unc/tcrsift)** | Curated cancer/TME/immune-escape/parenchyma gene panels, bulk RNA deconvolution & tumor context, and TIL TCR prioritization |

## Documentation & Quality

- Local docs: [Pipeline overview](docs/pipeline.md) · [Purity evidence schema](docs/purity-evidence.md) · [Architecture & design](docs/design.md) · [Package inventory](docs/inventory.md)
- Magnetar docs: [Architecture](https://github.com/openvax/magnetar/blob/main/docs/index.md) · [Tools & Papers](https://github.com/openvax/magnetar/blob/main/docs/tools.md) · [YAML Manifests & Preflight](https://github.com/openvax/magnetar/blob/main/docs/manifests.md) · [DSL & `runplz 5.0`](https://github.com/openvax/magnetar/blob/main/docs/dsl.md) · [CRAM & uBAM](https://github.com/openvax/magnetar/blob/main/docs/cram-and-ubam.md) · [Holistic QC (`sleuth`)](https://github.com/openvax/magnetar/blob/main/docs/sleuth.md)
- CI checks ([`.github/workflows/checks.yml`](.github/workflows/checks.yml)) run `ruff check`, `ty check --error-on-warning`, and `pytest` across Python 3.11–3.14 on every push and PR:
  ```bash
  ./lint.sh   # ruff check openvax tests  +  ty check --error-on-warning openvax
  ./test.sh   # pytest unit suite
  ```

## License

Apache License 2.0.
