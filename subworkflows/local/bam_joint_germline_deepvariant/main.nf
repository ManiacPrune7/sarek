//
// JOINT GERMLINE CALLING for DeepVariant (region-sharded)
//
// Group the per-sample DeepVariant gVCFs by genomic shard, run GLnexus on the full cohort for
// each shard (restricted to the shard's own --bed), then concatenate and sort the per-shard
// outputs into one bgzipped, indexed multi-sample cohort VCF.
//
// Joint genotyping is per-locus, so sharding over disjoint regions with the full cohort in every
// shard is exact (not approximate). gVCFs are sorted by sample within each shard so the sample
// column order is identical across shards (required by bcftools concat). With --no_intervals the
// whole cohort is a single shard (no --bed), i.e. the single-shot behaviour.
//
// For all modules here:
// A when clause condition is defined in the conf/modules.config to determine if the module should be run

include { GLNEXUS                                    } from '../../../modules/nf-core/glnexus/main'
include { BCFTOOLS_VIEW   as GLNEXUS_BCFTOOLS_VIEW   } from '../../../modules/nf-core/bcftools/view/main'
include { BCFTOOLS_CONCAT as GLNEXUS_BCFTOOLS_CONCAT } from '../../../modules/nf-core/bcftools/concat/main'
include { BCFTOOLS_SORT   as GLNEXUS_BCFTOOLS_SORT   } from '../../../modules/nf-core/bcftools/sort/main'

workflow BAM_JOINT_GERMLINE_DEEPVARIANT {
    take:
    gvcf_intervals // channel: [mandatory] [ meta, gvcf, interval_bed ] one entry per sample per shard

    main:
    versions = Channel.empty()

    // Group the whole cohort per shard (by interval_name). Sort gVCFs by sample so every shard
    // emits its sample columns in the same order. The trailing bed is identical within a shard.
    shards = gvcf_intervals
        .map { meta, gvcf, bed -> [ meta.interval_name, meta.sample, gvcf, bed ] }
        .groupTuple()
        .map { interval_name, samples, gvcfs, beds ->
            if (samples.size() < 2) {
                error("Joint genotyping requires at least 2 DeepVariant gVCFs per shard, but shard '${interval_name}' has ${samples.size()}")
            }
            // All samples of a shard must carry the same interval bed; otherwise GLnexus would
            // silently use beds[0] and emit a region-inconsistent result.
            if (beds*.toString().unique().size() != 1) {
                error("Inconsistent interval bed within shard '${interval_name}': all samples of a shard must share the same bed")
            }
            def sorted_gvcfs = [samples, gvcfs].transpose().sort { a, b -> a[0] <=> b[0] }.collect { it[1] }
            [ [ id:'joint_variant_calling', interval_name:interval_name ], sorted_gvcfs, beds[0] ]
        }

    // Split into the two aligned GLnexus inputs. The trailing [] is the optional GLnexus
    // custom_config (the DeepVariant model is selected via ext.args).
    ch_glnexus = shards.multiMap { meta, gvcfs, bed ->
        gvcfs: [ meta, gvcfs, [] ]
        bed:   [ [ id:meta.interval_name ], bed ]
    }

    // One GLnexus task per shard: full cohort, restricted to the shard's --bed -> one BCF per shard
    GLNEXUS(ch_glnexus.gvcfs, ch_glnexus.bed)

    // bcftools concat auto-indexes its inputs with tabix, which fails on a raw BCF, so first
    // convert each shard BCF to a bgzipped, tabix-indexed VCF. bcftools view takes [meta, vcf, index].
    GLNEXUS_BCFTOOLS_VIEW(
        GLNEXUS.out.bcf.map { meta, bcf -> [ meta, bcf, [] ] },
        [],
        [],
        [],
    )

    // Concatenate all shard VCFs into one cohort VCF, then sort + index. bcftools concat accepts the
    // shards in any order (it does not error on non-genomic order, it just produces an unsorted file),
    // and the final bcftools sort canonicalises the coordinate order, so the result is independent of
    // the order the shards happen to be concatenated in. The non-lexicographic-order subworkflow test
    // guards this (final positions must come out sorted).
    concat_input = GLNEXUS_BCFTOOLS_VIEW.out.vcf
        .join(GLNEXUS_BCFTOOLS_VIEW.out.tbi, failOnMismatch: true)
        .map { _meta, vcf, tbi -> [ [ id:'joint_variant_calling' ], vcf, tbi ] }
        .groupTuple()

    GLNEXUS_BCFTOOLS_CONCAT(concat_input)
    GLNEXUS_BCFTOOLS_SORT(GLNEXUS_BCFTOOLS_CONCAT.out.vcf)

    // Rework meta for variantscalled.csv and downstream annotation tools
    genotype_vcf = GLNEXUS_BCFTOOLS_SORT.out.vcf.map { _meta, vcf ->
        [ [ id:'joint_variant_calling', patient:'all_samples', variantcaller:'deepvariant' ], vcf ]
    }
    genotype_index = GLNEXUS_BCFTOOLS_SORT.out.tbi.map { _meta, tbi ->
        [ [ id:'joint_variant_calling', patient:'all_samples', variantcaller:'deepvariant' ], tbi ]
    }

    // GLnexus emits its version through the global "versions" topic channel
    versions = versions.mix(GLNEXUS_BCFTOOLS_VIEW.out.versions)
    versions = versions.mix(GLNEXUS_BCFTOOLS_CONCAT.out.versions)
    versions = versions.mix(GLNEXUS_BCFTOOLS_SORT.out.versions)

    emit:
    genotype_index // channel: [ val(meta), tbi ]
    genotype_vcf   // channel: [ val(meta), vcf ]

    versions       // channel: [ versions.yml ]
}
