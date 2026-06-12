//
// DEEPVARIANT germline calling
//
// For all modules here:
// A when clause condition is defined in the conf/modules.config to determine if the module should be run

include { DEEPVARIANT_RUNDEEPVARIANT                } from '../../../modules/nf-core/deepvariant/rundeepvariant/main'
include { GATK4_MERGEVCFS as MERGE_DEEPVARIANT_GVCF } from '../../../modules/nf-core/gatk4/mergevcfs/main'
include { GATK4_MERGEVCFS as MERGE_DEEPVARIANT_VCF  } from '../../../modules/nf-core/gatk4/mergevcfs/main'

// Deepvariant: https://github.com/google/deepvariant/issues/510
workflow BAM_VARIANT_CALLING_DEEPVARIANT {
    take:
    cram          // channel: [mandatory] [ meta, cram, crai ]
    dict          // channel: [optional]  [ meta, dict ]
    fasta         // channel: [mandatory] [ fasta ]
    fasta_fai     // channel: [mandatory] [ fasta_fai ]
    intervals     // channel: [mandatory] [ intervals, num_intervals ] or [ [], 0 ] if no intervals

    main:
    versions = Channel.empty()

    // Combine cram and intervals for spread and gather strategy
    cram_intervals = cram.combine(intervals)
        // Move num_intervals to meta map; add interval_name so raw interval gVCFs can be grouped per shard for joint genotyping
        .map{ meta, cram, crai, intervals, num_intervals -> [ meta + [ num_intervals:num_intervals, interval_name: intervals ? intervals.baseName : 'no_intervals' ], cram, crai, intervals ]}

    DEEPVARIANT_RUNDEEPVARIANT(cram_intervals, fasta, fasta_fai, [ [ id:'null' ], [] ], [ [ id:'null' ], [] ])

    // Raw per-interval gVCFs (before the per-sample merge) paired with their interval bed,
    // for region-sharded joint genotyping. Meta keeps sample/interval_name/num_intervals.
    // This is an additional internal output only; gvcf/vcf/tbi below are unchanged.
    gvcf_intervals = DEEPVARIANT_RUNDEEPVARIANT.out.gvcf
        .join(cram_intervals, failOnMismatch: true)
        .map{ meta, gvcf, _cram, _crai, intervals -> [ meta + [ variantcaller:'deepvariant' ], gvcf, intervals ] }

    // Figuring out if there is one or more vcf(s) from the same sample
    // Drop interval_name (only needed for gvcf_intervals above) so the per-sample merge grouping is unchanged
    vcf_out = DEEPVARIANT_RUNDEEPVARIANT.out.vcf.map{ meta, vcf -> [ meta - meta.subMap('interval_name'), vcf ] }.branch{
        // Use meta.num_intervals to asses number of intervals
        intervals:    it[0].num_intervals > 1
        no_intervals: it[0].num_intervals <= 1
    }

    // Figuring out if there is one or more gvcf(s) from the same sample
    gvcf_out = DEEPVARIANT_RUNDEEPVARIANT.out.gvcf.map{ meta, gvcf -> [ meta - meta.subMap('interval_name'), gvcf ] }.branch{
        // Use meta.num_intervals to asses number of intervals
        intervals:    it[0].num_intervals > 1
        no_intervals: it[0].num_intervals <= 1
    }

    // Only when using intervals
    gvcf_to_merge = gvcf_out.intervals.map{ meta, vcf -> [ groupKey(meta, meta.num_intervals), vcf ]}.groupTuple()
    vcf_to_merge = vcf_out.intervals.map{ meta, vcf -> [ groupKey(meta, meta.num_intervals), vcf ]}.groupTuple()

    MERGE_DEEPVARIANT_GVCF(gvcf_to_merge, dict)
    MERGE_DEEPVARIANT_VCF(vcf_to_merge, dict)

    // Figuring out if there is one or more tbi(s) from the same sample
    tbi_out = DEEPVARIANT_RUNDEEPVARIANT.out.vcf_index.map{ meta, tbi -> [ meta - meta.subMap('interval_name'), tbi ] }.branch{
        // Use meta.num_intervals to asses number of intervals
        intervals:    it[0].num_intervals > 1
        no_intervals: it[0].num_intervals <= 1
    }

    // Mix intervals and no_intervals channels together
    gvcf = Channel.empty().mix(MERGE_DEEPVARIANT_GVCF.out.vcf, gvcf_out.no_intervals)
        // add variantcaller to meta map and remove no longer necessary field: num_intervals
        .map{ meta, vcf -> [ meta - meta.subMap('num_intervals') + [ variantcaller:'deepvariant' ], vcf ] }

    // Mix intervals and no_intervals channels together
    vcf = Channel.empty().mix(MERGE_DEEPVARIANT_VCF.out.vcf, vcf_out.no_intervals)
        // add variantcaller to meta map and remove no longer necessary field: num_intervals
        .map{ meta, vcf -> [ meta - meta.subMap('num_intervals') + [ variantcaller:'deepvariant' ], vcf ] }

    tbi = Channel.empty().mix(MERGE_DEEPVARIANT_VCF.out.tbi, tbi_out.no_intervals)
        // add variantcaller to meta map and remove no longer necessary field: num_intervals
        .map{ meta, tbi -> [ meta - meta.subMap('num_intervals') + [ variantcaller:'deepvariant' ], tbi ] }

    versions = versions.mix(DEEPVARIANT_RUNDEEPVARIANT.out.versions)
    versions = versions.mix(MERGE_DEEPVARIANT_GVCF.out.versions)
    versions = versions.mix(MERGE_DEEPVARIANT_VCF.out.versions)

    emit:
    gvcf
    vcf
    tbi
    versions
    gvcf_intervals // raw per-interval gVCFs (+ interval bed) for region-sharded joint genotyping; appended last to keep positional emit indices stable
}
