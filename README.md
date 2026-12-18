# OpenVax

[![CI](https://github.com/openvax/openvax/actions/workflows/checks.yml/badge.svg?branch=main)](https://github.com/openvax/openvax/actions/workflows/checks.yml)
[![Docs](https://img.shields.io/badge/docs-CLI_guide-blue)](docs/index.md)
[![Zero core dependencies](https://img.shields.io/badge/core%20deps-stdlib%20only-brightgreen)](https://github.com/openvax/openvax/blob/main/pyproject.toml)
[![License: Apache-2.0](https://img.shields.io/badge/license-Apache--2.0-blue.svg)](https://github.com/openvax/openvax/blob/main/LICENSE)

The optional `openvax` CLI combines [Magnetar](https://github.com/openvax/magnetar)
for preparing sequencing data with [Vaxrank](https://github.com/openvax/vaxrank)
for ranking vaccine candidates. You can use either tool on its own.

If you have variants, aligned RNA reads and HLA alleles, start with Vaxrank.
If you have sequencing reads, start with Magnetar. Install the CLI if you
want one command that chooses a route from your inputs. Its core uses only
the Python standard library.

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

# 7. Build a manifest plan. Add --submit-workflow to execute it and run Vaxrank.
openvax run --manifest patient.yaml --backend slurm --gpu --run-name baseline -o ./plans

# 8. Pass any heavy NGS command straight to magnetar
openvax ngs preflight --manifest patient.yaml --resolve-out patient.resolved.yaml
openvax ngs consensus --somatic ILMN_WES=wes.vcf.gz --somatic PB_WGS=pb.vcf.gz -o ./cons_out
```

## Ecosystem Split & Tool Links

| Repository | Role |
|---|---|
| **[`openvax/openvax`](https://github.com/openvax/openvax)** (`openvax` CLI) | Optional CLI combining Magnetar and Vaxrank |
| **[`openvax/magnetar`](https://github.com/openvax/magnetar)** (`magnetar` CLI) | Heavyweight 7-modality cancer NGS pipeline running on [`runplz`](https://github.com/pirl-unc/runplz) — see the full **[Magnetar tool & paper reference](https://github.com/openvax/magnetar/blob/main/docs/tools.md)** (`Parabricks`, `bwa-mem2`, `minibwa`, `minimap2`, `DeepSomatic`, `ClairS`, `Mutect2`, `Severus`, `hifiasm`+`minisv`, `Manta`, `PURPLE`/`LILAC`, `T1K`, `STAR`+`Arriba`, `piscem`, `simpleaf`, `oarfish`, `pbfusion`, `longcallR`, `modkit`, `TRUST4`) |
| **[`openvax/vaxrank`](https://github.com/openvax/vaxrank)** | Neoantigen & tumor-specific antigen vaccine peptide ranking |
| **[`openvax/topiary`](https://github.com/openvax/topiary)** | Epitope prediction & unified target-ORF scoring |
| **[`openvax/isovar`](https://github.com/openvax/isovar)** | RNA-supported mutant peptide assembly & phasing |
| **[`openvax/varcode`](https://github.com/openvax/varcode)** / **[`openvax/pyensembl`](https://github.com/openvax/pyensembl)** | Genomic variant effect prediction & reference genome annotations |
| **[`openvax/mhctools`](https://github.com/openvax/mhctools)** / **[`openvax/mhcflurry`](https://github.com/openvax/mhcflurry)** / **[`openvax/mhcgnomes`](https://github.com/openvax/mhcgnomes)** | MHC Class I/II binding/presentation prediction & allele normalization |
| **[`pirl-unc/runplz`](https://github.com/pirl-unc/runplz)** | Multi-cloud / HPC Python job orchestration (`Slurm`, `GCP`, `Modal`, `Brev`, `Colab`, `AWS`, `SSH`, `local`) |
| **[`pirl-unc/pirlygenes`](https://github.com/pirl-unc/pirlygenes)** / **[`pirl-unc/trufflepig`](https://github.com/pirl-unc/trufflepig)** / **[`pirl-unc/tcrsift`](https://github.com/pirl-unc/tcrsift)** | Curated cancer/TME/immune-escape/parenchyma gene panels, bulk RNA deconvolution & tumor context, and TIL TCR prioritization |

## Documentation & Quality

- [CLI guide and installation](docs/index.md) · [Purity evidence schema](docs/purity-evidence.md) · [Architecture & design](docs/design.md) · [Package inventory](docs/inventory.md)
- Magnetar docs: [Architecture](https://github.com/openvax/magnetar/blob/main/docs/index.md) · [Tools & Papers](https://github.com/openvax/magnetar/blob/main/docs/tools.md) · [YAML Manifests & Preflight](https://github.com/openvax/magnetar/blob/main/docs/manifests.md) · [DSL & `runplz 5.0`](https://github.com/openvax/magnetar/blob/main/docs/dsl.md) · [CRAM & uBAM](https://github.com/openvax/magnetar/blob/main/docs/cram-and-ubam.md) · [Holistic QC (`sleuth`)](https://github.com/openvax/magnetar/blob/main/docs/sleuth.md)
- [CI](.github/workflows/checks.yml) runs Ruff, ty and pytest across Python 3.11–3.14 on pull requests and pushes to `main`. To run the same checks locally, use
  ```bash
  ./lint.sh   # ruff check openvax tests  +  ty check --error-on-warning openvax
  ./test.sh   # pytest unit suite
  ```

## License

Apache License 2.0.
