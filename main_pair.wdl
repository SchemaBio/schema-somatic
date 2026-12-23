version 1.2

import "subworkflow/sub_bam.wdl" as SUBBAM
import "subworkflow/sub_snv.wdl" as SUBSNV

workflow PairCancer {
    input {
        String prefix
        File read_1
        File read_2
        String? umi_struct_1
        String? umi_struct_2
        String normal
        File normal_1
        File normal_2
        String? normal_umi_struct_1
        String? normal_umi_struct_2
        String umi_strategy = "adjacency"
        Int umi_edits = 1
        String fasta
        String assembly
        Directory ref_dir
        Directory cache_dir
        Directory schema_bundle
        String clinvar_version = "20260415"
        File? bed
        File? germline_resource_vcf
        File? germline_resource_index
        File? pon_vcf
        File? pon_index
        File? hotspot_vcf
        File? hotspot_index
        File filter_script = "scripts/filter_somatic_vcf.py"
        Int max_reads_per_alignment_start = 0
        Int? threads
        File runtime_config = "conf/runtime.16C.json"
    }

    String ref_fasta_name = basename(fasta)

    call SUBBAM.SubBam as SubBamTumor {
        prefix = prefix,
        read_1 = read_1,
        read_2 = read_2,
        umi_struct_1 = umi_struct_1,
        umi_struct_2 = umi_struct_2,
        umi_strategy = umi_strategy,
        umi_edits = umi_edits,
        fasta = ref_fasta_name,
        ref_dir = ref_dir,
        threads = threads,
        runtime_config = runtime_config
    }

    call SUBBAM.SubBam as SubBamNormal {
        prefix = normal,
        read_1 = normal_1,
        read_2 = normal_2,
        umi_struct_1 = normal_umi_struct_1,
        umi_struct_2 = normal_umi_struct_2,
        umi_strategy = umi_strategy,
        umi_edits = umi_edits,
        fasta = ref_fasta_name,
        ref_dir = ref_dir,
        threads = threads,
        runtime_config = runtime_config
    }

    call SUBSNV.SubSNV as SubSNV {
        prefix = prefix,
        tumor_bam = SubBamTumor.bam,
        tumor_bai = SubBamTumor.bai,
        normal_bam = SubBamNormal.bam,
        normal_bai = SubBamNormal.bai,
        bed = bed,
        fasta = ref_fasta_name,
        assembly = assembly,
        ref_dir = ref_dir,
        cache_dir = cache_dir,
        schema_bundle = schema_bundle,
        clinvar_version = clinvar_version,
        germline_resource_vcf = germline_resource_vcf,
        germline_resource_index = germline_resource_index,
        pon_vcf = pon_vcf,
        pon_index = pon_index,
        hotspot_vcf = hotspot_vcf,
        hotspot_index = hotspot_index,
        filter_script = filter_script,
        max_reads_per_alignment_start = max_reads_per_alignment_start,
        runtime_config = runtime_config
    }

    output {
        File tumor_bam = SubBamTumor.bam
        File tumor_bai = SubBamTumor.bai
        File tumor_fastq_report = SubBamTumor.fastq_report
        File tumor_stats = SubBamTumor.stats
        File normal_bam = SubBamNormal.bam
        File normal_bai = SubBamNormal.bai
        File normal_fastq_report = SubBamNormal.fastq_report
        File normal_stats = SubBamNormal.stats
        File unfiltered_vcf = SubSNV.unfiltered_vcf
        File unfiltered_vcf_idx = SubSNV.unfiltered_vcf_idx
        File snv_stats = SubSNV.stats
        File filtered_vcf = SubSNV.filtered_vcf
        File filtered_vcf_idx = SubSNV.filtered_vcf_idx
        File filter_summary = SubSNV.filter_summary
        File annotated_vcf = SubSNV.annotated_vcf
    }
}
