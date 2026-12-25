version 1.2

import "../tasks/types.wdl"
import "../tasks/somatic.wdl" as SOMATIC
import "../tasks/optitype_rs.wdl" as OPTITYPE
import "../tasks/lymphgen_rs.wdl" as LYMPHGEN

# SubOther2：高级肿瘤分子分型与基因组不稳定性模块（独立子流程，暂不接入 main_pair / main_tumor_only 主流程）
# 包含：
#   1. HLA-A/B/C 分型（pzweuj/OptiTypeRs；可选传入 optitype_db + FASTQ 时启用）
#   2. 染色体臂水平扩增/缺失（1p..22q）
#   3. 片段级 LOH / cnLOH 检测
#   4. HRD 基因组不稳定性评分（GIS = HRD-LOH + LST + TAI）
#   5. DLBCL 分子分型（pzweuj/LymphgenRS，自动汇总 SNV + SV(BCL2/BCL6/MYC) + 基因 CNV + 臂水平 CNV）
workflow SubOther2 {
    input {
        String prefix
        File cnv_cnr
        File cnv_cns
        String assembly = "GRCh37"
        Directory? schema_bundle
        File? pair_concordance_sites
        File? snv_filtered_vcf
        File? snv_annotated_vcf
        File? sv_report
        File? gene_cnv_tsv
        File? target_bed
        # HLA 分型可选输入（不提供 optitype_db 或 FASTQ 时自动跳过）
        File? hla_read_1
        File? hla_read_2
        Directory? optitype_db
        String hla_seq_type = "dna"
        # DLBCL 分型开关（默认开启，当提供 snv_annotated_vcf 时自动运行）
        Boolean enable_dlbcl_subtyping = true
        File loh_arm_hrd_script = "scripts/analyze_loh_arm_hrd.py"
        File lymphgen_builder_script = "scripts/build_lymphgen_input.py"
        File runtime_config
    }

    Map[String, TaskRuntime] runtime_map = read_json(runtime_config)
    TaskRuntime somatic_rt = runtime_map["somatic"]
    TaskRuntime optitype_rt = if contains_key(runtime_map, "OptiTypeRs") then runtime_map["OptiTypeRs"] else somatic_rt
    TaskRuntime lymphgen_rt = if contains_key(runtime_map, "LymphgenRS") then runtime_map["LymphgenRS"] else somatic_rt

    # 1. 染色体臂水平 CNV + 片段级 LOH/cnLOH + HRD GIS
    call SOMATIC.AnalyzeLohArmHrd as AnalyzeLohArmHrd {
        prefix = prefix,
        cnr = cnv_cnr,
        cns = cnv_cns,
        assembly = assembly,
        schema_bundle = schema_bundle,
        pair_concordance_tsv = pair_concordance_sites,
        snv_vcf = snv_filtered_vcf,
        analyzer_script = loh_arm_hrd_script,
        runtime_cfg = somatic_rt
    }

    # 2. HLA-A/B/C 分型（pzweuj/OptiTypeRs）
    if (defined(hla_read_1) && defined(optitype_db)) {
        call OPTITYPE.OptiTypeRs as OptiTypeRs {
            prefix = prefix,
            read_1 = select_first([hla_read_1]),
            read_2 = hla_read_2,
            optitype_db = select_first([optitype_db]),
            seq_type = hla_seq_type,
            runtime_cfg = optitype_rt
        }
    }

    # 3. DLBCL 分子分型（pzweuj/LymphgenRS，自动串联臂水平 CNV + SNV + SV + 基因 CNV）
    if (enable_dlbcl_subtyping && defined(snv_annotated_vcf)) {
        call SOMATIC.BuildLymphgenInput as BuildLymphgenInput {
            prefix = prefix,
            snv_annotated_vcf = select_first([snv_annotated_vcf]),
            sv_report = sv_report,
            gene_cnv_tsv = gene_cnv_tsv,
            arm_cnv_tsv = AnalyzeLohArmHrd.arm_cnv_tsv,
            target_bed = target_bed,
            builder_script = lymphgen_builder_script,
            runtime_cfg = somatic_rt
        }

        call LYMPHGEN.LymphgenRS as LymphgenRS {
            prefix = prefix,
            input_json = BuildLymphgenInput.lymphgen_input_json,
            runtime_cfg = lymphgen_rt
        }
    }

    output {
        File arm_cnv_tsv = AnalyzeLohArmHrd.arm_cnv_tsv
        File arm_cnv_json = AnalyzeLohArmHrd.arm_cnv_json
        File loh_tsv = AnalyzeLohArmHrd.loh_tsv
        File loh_json = AnalyzeLohArmHrd.loh_json
        File hrd_json = AnalyzeLohArmHrd.hrd_json
        File? hla_json = OptiTypeRs.hla_json
        File? lymphgen_input_json = BuildLymphgenInput.lymphgen_input_json
        File? lymphgen_json = LymphgenRS.report_json
        File? lymphgen_tsv = LymphgenRS.report_tsv
    }
}
