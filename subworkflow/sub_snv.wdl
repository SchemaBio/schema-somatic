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
        File hotspot_script
        Boolean use_hg19_snv_resources = true
        Boolean relaxed_snv_candidates = true
        Int max_reads_per_alignment_start = 0
        File runtime_config
    }

    Map[String, TaskRuntime] runtime_map = read_json(runtime_config)
    String ref_fasta_name = basename(fasta)
    Boolean is_paired = defined(normal_bam) || defined(normal_bai)
    # 显式输入优先。只传 VCF 或只传索引仍由调用任务报错，不能混搭默认文件。
    Boolean use_bundle = assembly == "GRCh37" && use_hg19_snv_resources
    String gnomad_name = "hg19_gnomad.v4.1.filtered.vcf.gz"
    Boolean bundle_gnomad = use_bundle && !defined(germline_resource_vcf) && !defined(germline_resource_index)
    # patch2 直接读取原库中的 AF_joint，不逐样本转换 gnomAD。
    File? gnomad_input = if bundle_gnomad then join_paths(schema_bundle, gnomad_name) else germline_resource_vcf
    File? gnomad_index_input = if bundle_gnomad then join_paths(schema_bundle, "~{gnomad_name}.tbi") else germline_resource_index

    String hotspot_name = "hg19_mskcc_hotspot.v2.vcf.gz"
    Boolean bundle_hotspot = use_bundle && !defined(hotspot_vcf) && !defined(hotspot_index)
    Boolean raw_hotspot = if defined(hotspot_vcf) && defined(hotspot_index)
        then basename(select_first([hotspot_vcf])) == hotspot_name else false
    if (bundle_hotspot || raw_hotspot) {
        File source_vcf = if bundle_hotspot then join_paths(schema_bundle, hotspot_name) else select_first([hotspot_vcf])
        File source_index = if bundle_hotspot then join_paths(schema_bundle, "~{hotspot_name}.tbi") else select_first([hotspot_index])
        call PROPOSE.PrepareMskccHotspots as PrepareHotspots {
            vcf = source_vcf,
            vcf_index = source_index,
            hotspot_script = hotspot_script,
            bed = bed,
            ref_dir = ref_dir,
            fasta = ref_fasta_name,
            runtime_cfg = runtime_map["somatic"]
        }
    }
    File? hotspot_input = if defined(PrepareHotspots.prepared) then PrepareHotspots.prepared else hotspot_vcf
    File? hotspot_index_input = if defined(PrepareHotspots.prepared_index) then PrepareHotspots.prepared_index else hotspot_index
    Boolean has_germline_resource = defined(gnomad_input)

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
            germline_resource_vcf = gnomad_input,
            germline_resource_index = gnomad_index_input,
            pon_vcf = pon_vcf,
            pon_index = pon_index,
            hotspot_vcf = hotspot_input,
            hotspot_index = hotspot_index_input,
            max_reads_per_alignment_start = max_reads_per_alignment_start,
            relaxed_snv_candidates = relaxed_snv_candidates,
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
            germline_resource_vcf = gnomad_input,
            germline_resource_index = gnomad_index_input,
            hotspot_vcf = hotspot_input,
            hotspot_index = hotspot_index_input,
            max_reads_per_alignment_start = max_reads_per_alignment_start,
            relaxed_snv_candidates = relaxed_snv_candidates,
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
        hotspot_vcf = hotspot_input,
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
