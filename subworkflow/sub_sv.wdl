version 1.2

import "../tasks/types.wdl"
import "../tasks/loligo.wdl" as LOLIGO
import "../tasks/somatic.wdl" as SOMATIC
import "../tasks/vep.wdl" as VEP

workflow SubSV {
    input {
        String prefix
        File tumor_bam
        File tumor_bai
        File? normal_bam
        File? normal_bai
        String? normal_prefix
        File? bed
        String fasta
        String assembly
        Directory ref_dir
        Directory cache_dir
        Directory? schema_bundle
        File? pon_vcf
        File filter_script
        File report_script
        File? igh_regions_json
        String filter_mode = "auto"
        String pe_mode = "hybrid"
        Boolean no_single_breakends = true
        Boolean symbolic_sv = false
        String memory_limit = "4G"
        Int max_sv_size = 50000000
        Boolean refseq_only = true
        File runtime_config
    }

    Map[String, TaskRuntime] runtime_map = read_json(runtime_config)
    String ref_fasta_name = basename(fasta)
    Boolean is_paired = defined(normal_bam) || defined(normal_bai)
    String resolved_normal_prefix = select_first([normal_prefix, "~{prefix}.normal"])

    TaskRuntime filter_rt = if contains_key(runtime_map, "FilterLoligoVcf") then runtime_map["FilterLoligoVcf"] else runtime_map["somatic"]
    TaskRuntime vep_rt = if contains_key(runtime_map, "VepSV") then runtime_map["VepSV"] else runtime_map["VEP"]

    call LOLIGO.LoligoCall as LoligoTumor {
        prefix = prefix,
        bam = tumor_bam,
        bai = tumor_bai,
        fasta = ref_fasta_name,
        ref_dir = ref_dir,
        bed = bed,
        pe_mode = pe_mode,
        no_single_breakends = no_single_breakends,
        symbolic_sv = symbolic_sv,
        memory_limit = memory_limit,
        runtime_cfg = runtime_map["Loligo"]
    }

    if (is_paired) {
        call LOLIGO.LoligoCall as LoligoNormal {
            prefix = resolved_normal_prefix,
            bam = select_first([normal_bam]),
            bai = select_first([normal_bai]),
            fasta = ref_fasta_name,
            ref_dir = ref_dir,
            bed = bed,
            pe_mode = pe_mode,
            no_single_breakends = no_single_breakends,
            symbolic_sv = symbolic_sv,
            memory_limit = memory_limit,
            runtime_cfg = runtime_map["Loligo"]
        }
    }

    call SOMATIC.FilterLoligoVcf as FilterLoligoVcf {
        prefix = prefix,
        tumor_vcf = LoligoTumor.vcf,
        normal_vcf = LoligoNormal.vcf,
        pon_vcf = pon_vcf,
        filter_script = filter_script,
        filter_mode = filter_mode,
        keep_single_breakends = !no_single_breakends,
        runtime_cfg = filter_rt
    }

    # 仅将 PASS 事件传入 VepSV 加速注释；完整软过滤 VCF 仍保留在 filtered_sv_vcf 供复核
    call VEP.VepSV as AnnotateSvVep {
        prefix = prefix,
        vcf = FilterLoligoVcf.pass_vcf,
        cache_dir = cache_dir,
        schema_bundle = schema_bundle,
        assembly = assembly,
        fasta = ref_fasta_name,
        ref_dir = ref_dir,
        max_sv_size = max_sv_size,
        refseq_only = refseq_only,
        runtime_cfg = vep_rt
    }

    call SOMATIC.FormatSvReport as FormatSvReport {
        prefix = prefix,
        vcf = AnnotateSvVep.out_vcf,
        report_script = report_script,
        igh_regions_json = igh_regions_json,
        schema_bundle = schema_bundle,
        assembly = assembly,
        runtime_cfg = runtime_map["somatic"]
    }

    output {
        File raw_sv_vcf = LoligoTumor.vcf
        File? normal_sv_vcf = LoligoNormal.vcf
        File filtered_sv_vcf = FilterLoligoVcf.filtered_vcf
        File filtered_sv_vcf_idx = FilterLoligoVcf.filtered_vcf_idx
        File pass_sv_vcf = FilterLoligoVcf.pass_vcf
        File pass_sv_vcf_idx = FilterLoligoVcf.pass_vcf_idx
        File sv_filter_summary = FilterLoligoVcf.filter_summary
        File annotated_sv_vcf = AnnotateSvVep.out_vcf
        File sv_report = FormatSvReport.sv_report
    }
}
