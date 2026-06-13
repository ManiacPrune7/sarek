# DeepVariant joint genotyping at population scale on GCP Batch

This document describes the design behind the region-sharded DeepVariant joint genotyping path in
nf-core/sarek (`--tools deepvariant --joint_genotype`) and the GCP Batch prototype configuration for
running it on a ~1000-sample whole-genome cohort.

## Why region sharding is correct

**Joint genotyping in GLnexus is per-locus, so sharding over disjoint genomic regions with the full
cohort present in every shard produces an exact result, not an approximation.** Each site is
genotyped from all samples' evidence at that site, independently of any region boundary, so splitting
the genome into non-overlapping regions and genotyping the whole cohort within each region yields the
same calls as a single whole-genome run — provided every shard sees every sample.

This is verified, not assumed: the subworkflow nf-test runs the same small cohort both single-shot and
sharded (with the shard boundary deliberately placed inside a variant-dense region), and each scenario
asserts the **same cohort genotype matrix** (`POS:GT:GT` for every site), so the sharded run produces
exactly the single-shot calls with no boundary records dropped, duplicated, or shifted.

## Problem size

| Quantity        | Scale                                                          |
| --------------- | -------------------------------------------------------------- |
| Samples         | ~1000 germline WGS                                             |
| Input CRAM      | ~20–30 GB / sample                                             |
| Per-sample gVCF | ~5 GB / sample                                                 |
| Platform        | GCP Batch + GCS (input, output, scratch), spot/preemptible VMs |

A single GLnexus task over 1000 whole-genome gVCFs would have to localize the entire cohort at once
(I/O, disk, RAM, wall-clock) and a single preemption would lose the whole run. Sharding bounds each
task and shrinks the preemption blast radius.

## Architecture

```
per sample:   DeepVariant  (per genomic interval)            -> raw per-interval gVCFs
                                   |
per shard:    group full cohort by interval  (sorted by sample)
                                   |
              GLnexus  (--bed = shard region, --config DeepVariant{WGS,WES})   -> one BCF per shard
                                   |
              bcftools view  (BCF -> bgzipped, tabix-indexed VCF)   [per shard]
                                   |
gather:       bcftools concat  (all shards)  ->  bcftools sort  ->  one cohort VCF + index
                                   |
              VEP  (annotate the whole cohort VCF)             -> final multi-sample annotated VCF
```

- **1:1 shard coupling.** The DeepVariant per-sample scatter interval is reused as the GLnexus shard;
  one knob (`--joint_genotype_shard_target_bp`) sets both. This is a deliberate simplification:
  DeepVariant prefers a finer scatter and GLnexus prefers fewer/larger shards, and ~50 Mbp is a
  workable middle ground for both.
- **Per-shard `--bed`.** Each GLnexus task is restricted to its own non-overlapping region, so the
  concatenated shards tile the genome exactly once (no boundary overlaps).
- **Stable sample order.** Within every shard the gVCFs are sorted by `meta.sample`, so all shards
  emit identical sample columns — a hard requirement of `bcftools concat`.
- **Why `bcftools view` before concat.** The nf-core `bcftools/concat` module auto-indexes its inputs
  with `tabix`, which fails on a raw BCF, so each shard BCF is first converted to a bgzipped,
  indexed VCF.
- **Order-independent gather.** `bcftools concat` accepts the shards in any order (it does not error
  on non-genomic order, it just produces an unsorted file) and the final `bcftools sort` canonicalizes
  coordinate order, so the cohort VCF is deterministic regardless of shard concatenation order. This is
  guarded by a test that feeds the shards in reverse-genomic (non-lexicographic) order.

## Cost and reliability on GCP Batch

The `gcp_batch_joint` profile (`conf/cloud/gcp_batch_joint_genotyping.config`) targets cheap, resilient
execution:

- **Spot VMs** (`google.batch.spot = true`) with batch-level preemption retries
  (`google.batch.maxSpotAttempts = 5`, `google.batch.autoRetryExitCodes = [50001]`) and Nextflow-level
  `errorStrategy = 'retry'` for other transient failures — the two layers are complementary (Batch
  handles spot preemption, Nextflow handles other retryable errors).
- **Bounded fan-out** (`maxForks = 16` on GLnexus) so a few-hundred-shard genome does not overwhelm
  GCS/Fusion.
- **`-resume`** plus small, independent shards means a lost shard is cheap to recompute.
- **Fusion + Wave + GCS** for streaming file access and on-the-fly containers; `resourceLabels` for
  cost attribution.

## Tuning knobs

| Knob                               | Effect                                                                                                                                                         |
| ---------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--joint_genotype_shard_target_bp` | Shard size. Smaller = more/smaller tasks (better parallelism, smaller blast radius); larger = fewer/larger tasks. GCP profile default 50 Mbp (~60 WGS shards). |
| GLnexus `memory`                   | Main scaling lever for a 1000-sample shard; start high (128 GB) and tune after a pilot.                                                                        |
| GLnexus `maxForks`                 | Caps concurrent GLnexus tasks to protect GCS/Fusion throughput.                                                                                                |

## Known limitations

- **No cloud execution was performed** (cost); the config is rendered and reviewed locally only.
  Real RAM and shard-size values should be tuned against a production pilot.
- **VEP is the remaining bottleneck.** The cohort VCF is annotated by a single VEP process. For a
  full-scale cohort this should be split by region and gathered (future work); it is not implemented
  here.

## Rendering and running

The config is rendered (not executed) locally. Note that `nextflow config` does not accept `--param`
overrides, so `gcp_project` renders as `null`; the wiring `google.project = params.gcp_project` is
still visible:

```bash
NXF_VER=25.10.2 nextflow config -profile gcp_batch_joint -flat
```

A real run supplies the project/location and GCS paths (a GCS work dir is required — a bare
`gs://<bucket>` is not enough):

```bash
nextflow run . \
  -profile gcp_batch_joint \
  -work-dir gs://<bucket>/work/sarek-joint \
  --outdir gs://<bucket>/results/sarek-joint \
  --gcp_project <project> \
  --gcp_location europe-west4 \
  --input gs://<bucket>/inputs/samplesheet.csv \
  --step variant_calling \
  --tools deepvariant \
  --joint_genotype \
  --genome GATK.GRCh38
```

The final deliverable is one multi-sample, VEP-annotated cohort VCF under
`results/.../annotation/deepvariant/joint_variant_calling/` (the raw joint VCF is under
`results/.../variant_calling/deepvariant/joint_variant_calling/`).
