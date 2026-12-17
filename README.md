# OpenVax

**Lightweight, friendly CLI front door** to the [OpenVax](https://github.com/openvax) neoantigen & tumor-specific antigen (TSA) prediction ecosystem.

```
  magnetar (optional heavy NGS on runplz) ──▶ varcode + isovar + mhcflurry ──▶ vaxrank (ranked TSA peptides)
  ▲ Skip completely if you already have VCFs + RNA BAM + HLA alleles!
```

`openvax` stays **zero-dependency** and tiny:
- **Already have somatic VCF(s) + tumor RNA BAM + HLA alleles?** `openvax run` skips heavy NGS completely and launches **`vaxrank`** directly.
- **Starting from raw DNA/RNA FASTQs, BAM/CRAMs, vendor PDFs (BostonGene/Tempus), or a 7-modality manifest?** `openvax run` delegates heavy NGS preparation cleanly to our sister repo **[`openvax/magnetar`](https://github.com/openvax/magnetar)** (running on `runplz` across UNC Slurm HPC, Modal, GCP, Colab, or locally), then hands assembled outputs straight to **`vaxrank`**.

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
openvax run --manifest patient.manifest.json --backend slurm --gpu --reconcile-vcfs -o ./patient1_out

# 8. Pass any heavy NGS command straight to magnetar
openvax ngs consensus --somatic ILMN_WES=wes.vcf.gz --somatic PB_WGS=pb.vcf.gz -o ./cons_out
```

## Ecosystem Split

| Repository | Role |
|---|---|
| **[`openvax/openvax`](https://github.com/openvax/openvax)** (`openvax` CLI) | Ultra-lightweight front door, path guide, environment checker, and direct `vaxrank` / `magnetar` router |
| **[`openvax/magnetar`](https://github.com/openvax/magnetar)** (`magnetar` CLI) | Heavyweight multi-modal NGS pipeline (ILMN WES/WGS, ONT, PacBio HiFi, bulk & scRNA, Heng Li `hifiasm`+`minisv`, `DeepSomatic`/`ClairS`/`Severus`, cross-modality consensus) running on `runplz` |
| **[`openvax/vaxrank`](https://github.com/openvax/vaxrank)** | Neoantigen & tumor-specific antigen vaccine peptide ranking |
| **[`openvax/varcode`](https://github.com/openvax/varcode)** / **[`openvax/isovar`](https://github.com/openvax/isovar)** | Variant protein effects & RNA-supported mutant peptide phasing |
| **[`openvax/mhctools`](https://github.com/openvax/mhctools)** / **[`openvax/mhcflurry`](https://github.com/openvax/mhcflurry)** | MHC Class I/II binding & presentation prediction |

## License

Apache License 2.0.
