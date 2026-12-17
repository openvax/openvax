# OpenVax2 Full Pipeline Guide

`openvax2` prepares raw DNA and RNA sequencing inputs across local or cloud storage (`local`,
`s3://`, `gs://`, `https://`, SRA, and clinical vendor PDFs/manifests), runs CPU-first upstream
bioinformatics stages locally or remotely via `runplz`, merges multi-assay outputs (including
shared specimen/aliquot tumor purity evidence), and hands off directly to **Vaxrank v3.131+**.

## Presets

| Preset | Peak RAM | Stages | Typical use |
| --- | --- | --- | --- |
| `auto` | 12–36 GB | Infers `openvax` / `openvax-longread` from raw DNA FASTQs, or `mhc-rna` for remote BAM/CRAM URIs | Default safe starting point |
| `mhc-rna` | ~12 GB | `lilac`, `mhc-baf`, `t1k-rna`, `piscem` | Fast remote-sliceable MHC + RNA prep without full WGS download |
| `rna-quant` | ~36 GB | `star`, `arriba`, `t1k-rna`, `piscem` | RNA-only alignment, fusions, MHC RNA ASE, and linear gene TPM |
| `openvax` | ~36 GB | `minibwa`, `mutect2`, `bcftools-germline`, `manta`, `lilac`, `mhc-baf`, `star`, `arriba`, `t1k-rna`, `piscem` | Full modern short-read upstream pipeline |
| `openvax-clinical` | ~36 GB | `openvax` + `purple` (AMBER + COBALT + PURPLE) + `trufflepig` | Clinical short-read workflow with DNA + RNA tumor purity evidence and PURPLE CN feeding LILAC |
| `openvax-longread` | ~24 GB | `minimap2`, `bcftools-germline`, `severus`, `lilac`, `mhc-baf`, `t1k-rna`, `oarfish` | ONT/PacBio long-read breakpoint-graph somatic SVs + coverage-aware RNA TPM |

Additional opt-in tools via `--tools`: `bwa-mem2`, `strelka2`, `delly`, `savana` (paired long-read
somatic SV + absolute CN/purity), `nanomonsv` (paired long-read somatic SV + LINE-1/viral
insertions), `sniffles2` (fast long-read SV / tumor-only mosaic), `sequenza` (cross-species
allele-specific CN segments -> `vaxrank --cn-segments`), `facets` (when `--snp-panel-vcf` is
supplied), `t1k-dna`, `lohhla`, `star-fusion`, `arcashla`, `kallisto`, `salmon`.

## Environment Readiness (`openvax2 doctor`)

Check local binaries, optional Python packages (`runplz`, `vaxrank`, `trufflepig`, `pypdf`,
`pysam`), and cloud CLIs before launching a run:

```bash
openvax2 doctor --preset openvax --backend local
openvax2 doctor --preset openvax-clinical --backend brev --json
```

## End-to-End Examples

### 1. Clinical Vendor PDF -> Remote Brev CPU Run -> S3 Sync

```bash
openvax2 run \
  --intake clinical_delivery.pdf \
  --preset openvax-clinical \
  --cancer-type LUAD \
  --backend brev \
  --output s3://my-bucket/patients/BG010720
```

### 2. Local Resumable Run Straight Through Vaxrank

Completed stages recorded in `openvax2_manifest.json` are skipped automatically on re-run unless
`--force` is passed. Add `--fail-fast` to halt on the first stage error and `--run-vaxrank` to
invoke Vaxrank automatically on the assembled inputs:

```bash
openvax2 run \
  --sample PATIENT_01 \
  --tumor-dna-bam tumor.cram --normal-dna-bam normal.cram \
  --rna-fastq-1 rna_R1.fq.gz --rna-fastq-2 rna_R2.fq.gz \
  --reference-fasta GRCh38.fa \
  --preset openvax-clinical \
  --backend local \
  --output ./patient_01_out \
  --run-vaxrank \
  --vaxrank-output-dir ./patient_01_vaxrank \
  --vaxrank-arg=--mhc-predictor --vaxrank-arg=mhcflurry
```

### 3. Hybrid Runs (Pre-Existing VCFs / CN Segments + Fresh MHC/RNA Prep)

Any `--existing-*` inputs (`--existing-vcf`, `--existing-sv-vcf`, `--existing-germline-vcf`,
`--existing-rna-bam`, `--existing-fusions`, `--existing-gene-expression`,
`--existing-clonality-input`, `--existing-cn-segments`, `--existing-purity-evidence`,
`--existing-mhc-alleles`, `--existing-mhc-status`) skip their corresponding upstream stages AND
are carried forward automatically into `vaxrank_inputs.json` and `recommended_vaxrank_flags`.

## Scientific & Clinical Safeguards

- **Mutect2 orientation bias filtering:** Automatically collects `--f1r2-tar-gz` and runs
  `LearnReadOrientationModel` -> `FilterMutectCalls --ob-priors` to filter FFPE deamination/OxoG
  artifacts.
- **Arriba artifact blacklists & DNA SV `-d` wiring:** Automatically passes Arriba's bundled
  build-matched blacklist (`-b`), known fusions (`-k`/`-t`), and protein domains (`-p`) for human
  (`GRCh37`/`GRCh38`) and mouse (`GRCm38`/`GRCm39`) builds, decodes CRAM inputs to BAM
  automatically, and wires upstream DNA somatic SV VCFs (Manta, DELLY, Severus, SAVANA, nanomonsv,
  Sniffles2, or `--existing-sv-vcf`) directly into Arriba `-d` to rescue DNA-supported fusions and
  suppress chimeric artifacts.
- **Long-read somatic SV calling:** `openvax-longread` defaults to **Severus** (breakpoint-graph
  somatic SV calling with automatic human VNTR BED filtering), with **SAVANA** (joint somatic SV +
  CN/purity), **nanomonsv** (somatic SV + LINE-1/viral insertions), and **Sniffles2** (fast /
  tumor-only mosaic) available via `--tools`.
- **PURPLE headless execution & LILAC handoff:** Passes `-ref_genome` to AMBER/COBALT for CRAM
  support, `-ref_genome_version 37|38` and `-no_charts` to PURPLE, and feeds
  `*.purple.cnv.gene.tsv` directly into LILAC.
- **Multi-assay purity evidence (`openvax2.purity_evidence.v1`):** When both DNA purity (PURPLE)
  and RNA purity (Trufflepig `*-purity-evidence.json`) are present, `openvax2 assemble` merges
  them into a single `purity_evidence.json` with conflict detection (never averaging across
  assays) and emits `--purity-evidence` directly to Vaxrank v3.131+. See
  [docs/purity-evidence.md](purity-evidence.md).
