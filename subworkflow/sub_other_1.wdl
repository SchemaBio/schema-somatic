version 1.2

import "../tasks/types.wdl"
import "../tasks/chemotherapy.wdl" as CHEMO
import "../tasks/msisensor.wdl" as MSI
import "../tasks/somatic.wdl" as SOMATIC

# SubOther1：肿瘤常规拓展质控与伴随分析模块（已接入主流程）
# 包含：
#   1. MSI 检测（MSIsensor-pro：Pair 模式 msi / Tumor-Only 模式 pro）
#   2. 化疗药物基因组位点分型（Pair 模式仅跑 normal；Tumor-Only 模式跑 tumor 并标待胚系确认）
#   3. 配对样本一致性检测（仅 Pair 模式运行，同时为污染评估提供胚系 BAF 位点补充）
#   4. 交叉污染评估（基于 SNV 模块 VCF 的 BAF 计算）
workflow SubOther1 {
    input {
        String prefix
        File tumor_bam
        File tumor_bai
        File? normal_bam
        File? normal_bai
        String? normal_prefix
        File? bed
        File snv_vcf
        String fasta
        String assembly
        Directory ref_dir
        Directory? schema_bundle
        File? msi_list
        File? msi_baseline
        File chemo_script
        File chemo_catalog
        File concordance_script
        File contamination_script
        File runtime_config
    }

    Map[String, TaskRuntime] runtime_map = read_json(runtime_config)
    String ref_fasta_name = basename(fasta)
    Boolean is_paired = defined(normal_bam) && defined(normal_bai)
    String resolved_normal_prefix = select_first([normal_prefix, "~{prefix}.normal"])

    TaskRuntime msi_rt = if contains_key(runtime_map, "MsisensorPro") then runtime_map["MsisensorPro"] else runtime_map["somatic"]
    TaskRuntime chemo_rt = if contains_key(runtime_map, "ChemotherapySites") then runtime_map["ChemotherapySites"] else runtime_map["somatic"]
    TaskRuntime conc_rt = if contains_key(runtime_map, "PairConcordance") then runtime_map["PairConcordance"] else runtime_map["somatic"]
    TaskRuntime contam_rt = if contains_key(runtime_map, "EstimateContamination") then runtime_map["EstimateContamination"] else runtime_map["somatic"]

    call MSI.MsisensorPro as MsisensorPro {
        prefix = prefix,
        tumor_bam = tumor_bam,
        tumor_bai = tumor_bai,
        normal_bam = normal_bam,
        normal_bai = normal_bai,
        bed = bed,
        fasta = ref_fasta_name,
        assembly = assembly,
        ref_dir = ref_dir,
        schema_bundle = schema_bundle,
        msi_list = msi_list,
        msi_baseline = msi_baseline,
        runtime_cfg = msi_rt
    }

    call CHEMO.ChemotherapySites as ChemotherapySites {
        prefix = if is_paired then resolved_normal_prefix else prefix,
        role = if is_paired then "normal" else "tumor",
        bam = if is_paired then select_first([normal_bam]) else tumor_bam,
        bai = if is_paired then select_first([normal_bai]) else tumor_bai,
        fasta = ref_fasta_name,
        assembly = assembly,
        ref_dir = ref_dir,
        script = chemo_script,
        catalog = chemo_catalog,
        runtime_cfg = chemo_rt
    }

    if (is_paired) {
        call SOMATIC.PairConcordance as PairConcordance {
            prefix = prefix,
            normal_prefix = resolved_normal_prefix,
            tumor_bam = tumor_bam,
            tumor_bai = tumor_bai,
            normal_bam = select_first([normal_bam]),
            normal_bai = select_first([normal_bai]),
            bed = bed,
            snv_vcf = snv_vcf,
            fasta = ref_fasta_name,
            ref_dir = ref_dir,
            concordance_script = concordance_script,
            runtime_cfg = conc_rt
        }
    }

    call SOMATIC.EstimateContamination as EstimateContamination {
        prefix = prefix,
        vcf = snv_vcf,
        supplement_sites_tsv = PairConcordance.sites_tsv,
        contamination_script = contamination_script,
        runtime_cfg = contam_rt
    }

    output {
        File msi_summary = MsisensorPro.msi_summary
        File msi_report = MsisensorPro.msi_report
        File msi_unstable = MsisensorPro.msi_unstable
        File chemotherapy_report = ChemotherapySites.report
        File? pair_concordance = PairConcordance.report
        File? pair_concordance_sites = PairConcordance.sites_tsv
        File contamination_report = EstimateContamination.report
        File contamination_sites = EstimateContamination.sites_tsv
    }
}
