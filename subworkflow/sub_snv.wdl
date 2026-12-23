version 1.2

import "../tasks/types.wdl"
import "../tasks/propose_variants.wdl" as PROPOSE
import "../tasks/whatshap.wdl" as WHATSHAP
import "../tasks/somatic.wdl" as SOMATIC
import "../tasks/vep.wdl" as VEP

workflow SubSNV {
    input {
        String prefix
        File tumor_bam
        File tumor_bai
        File? normal_bam
        File? normal_bai
        File? bed
        String fasta
        String assembly
        Directory ref_dir
        Directory cache_dir
        Directory schema_bundle
        String clinvar_version = "20260415"
        File? germline_resource_vcf
        File? germline_resource_index
        File? pon_vcf
        File? pon_index
        File? hotspot_vcf
        File? hotspot_index
        File filter_script
        Int max_reads_per_alignment_start = 0
        File runtime_config
    }

    Map[String, TaskRuntime] runtime_map = read_json(runtime_config)
    String ref_fasta_name = basename(fasta)
    Boolean is_paired = defined(normal_bam) || defined(normal_bai)
    Boolean has_germline_resource = defined(germline_resource_vcf) || defined(germline_resource_index)

    TaskRuntime filter_rt = if contains_key(runtime_map, "FilterSomaticVcf") then runtime_map["FilterSomaticVcf"] else runtime_map["somatic"]

    if (is_paired) {
        call PROPOSE.ProposeVariantsPair as ProposePair {
            prefix = prefix,
            tumor_bam = tumor_bam,
            tumor_bai = tumor_bai,
            normal_bam = select_first([normal_bam]),
            normal_bai = select_first([normal_bai]),
            bed = bed,
            fasta = ref_fasta_name,
            ref_dir = ref_dir,
            germline_resource_vcf = germline_resource_vcf,
            germline_resource_index = germline_resource_index,
            pon_vcf = pon_vcf,
            pon_index = pon_index,
            hotspot_vcf = hotspot_vcf,
            hotspot_index = hotspot_index,
            max_reads_per_alignment_start = max_reads_per_alignment_start,
            runtime_cfg = runtime_map["ProposeVariants"]
        }
    }

    if (!is_paired) {
        # 单样本模式不使用 PoN
        call PROPOSE.ProposeVariantsSingle as ProposeSingle {
            prefix = prefix,
            tumor_bam = tumor_bam,
            tumor_bai = tumor_bai,
            bed = bed,
            fasta = ref_fasta_name,
            ref_dir = ref_dir,
            germline_resource_vcf = germline_resource_vcf,
            germline_resource_index = germline_resource_index,
            hotspot_vcf = hotspot_vcf,
            hotspot_index = hotspot_index,
            max_reads_per_alignment_start = max_reads_per_alignment_start,
            runtime_cfg = runtime_map["ProposeVariants"]
        }
    }

    File raw_vcf = select_first([ProposePair.unfiltered_vcf, ProposeSingle.unfiltered_vcf])
    File raw_vcf_idx = select_first([ProposePair.unfiltered_vcf_idx, ProposeSingle.unfiltered_vcf_idx])
    File propose_stats = select_first([ProposePair.stats, ProposeSingle.stats])

    # 参考 schema-germline：按染色体拆分并散射运行 Whatshap 定相
    call SOMATIC.SplitVcf as SplitVcfHap {
        vcf = raw_vcf,
        vcf_tbi = raw_vcf_idx,
        runtime_cfg = runtime_map["SplitVcf"]
    }

    scatter (i in range(length(SplitVcfHap.split_vcfs))) {
        call WHATSHAP.Whatshap as Whatshap {
            prefix = "~{prefix}.part~{i}",
            bam = tumor_bam,
            bai = tumor_bai,
            vcf = SplitVcfHap.split_vcfs[i],
            vcf_tbi = SplitVcfHap.split_vcf_tbis[i],
            fasta = ref_fasta_name,
            ref_dir = ref_dir,
            runtime_cfg = runtime_map["Whatshap"]
        }
    }

    String phase_vcf_prefix = "~{prefix}.phase"
    call SOMATIC.UniversalMergeVcfs as MergePhasedVcfs {
        prefix = phase_vcf_prefix,
        vcfs = Whatshap.out_vcf,
        runtime_cfg = runtime_map["UniversalMergeVcfs"]
    }

    # 自定义 Python 脚本打 FILTER 标签（单样本无 panel_of_normals；无 germline resource 无 germline）
    call SOMATIC.FilterSomaticVcf as FilterSomaticVcf {
        prefix = prefix,
        vcf = MergePhasedVcfs.merged_vcf,
        filter_script = filter_script,
        is_paired = is_paired,
        has_germline_resource = has_germline_resource,
        runtime_cfg = filter_rt
    }

    # 参考 schema-germline：体细胞变异量相对较少，使用单任务 --fork 避免重复加载注释库
    call VEP.VEP as AnnotateVep {
        prefix = prefix,
        vcf = FilterSomaticVcf.filtered_vcf,
        cache_dir = cache_dir,
        schema_bundle = schema_bundle,
        assembly = assembly,
        fasta = ref_fasta_name,
        clinvar_version = clinvar_version,
        ref_dir = ref_dir,
        runtime_cfg = runtime_map["VEP"]
    }

    output {
        File unfiltered_vcf = raw_vcf
        File unfiltered_vcf_idx = raw_vcf_idx
        File stats = propose_stats
        File filtered_vcf = FilterSomaticVcf.filtered_vcf
        File filtered_vcf_idx = FilterSomaticVcf.filtered_vcf_idx
        File filter_summary = FilterSomaticVcf.filter_summary
        File annotated_vcf = AnnotateVep.out_vcf
    }
}
