version 1.2

import "tasks/types.wdl"
import "tasks/somatic.wdl" as SOMATIC
import "tasks/chemotherapy.wdl" as CHEMO
import "tasks/msisensor.wdl" as MSI
import "subworkflow/sub_bam.wdl" as SUBBAM
import "subworkflow/sub_qc.wdl" as SUBQC
import "subworkflow/sub_snv.wdl" as SUBSNV
import "subworkflow/sub_sv.wdl" as SUBSV
import "subworkflow/sub_cnv.wdl" as SUBCNV

# 参考 schema-germline/single.wdl：统一封装核心产物路径与状态，避免主流程平铺大量中间文件。
struct PairPipelineSummary {
    String prefix
    String normal
    String status
    String pipeline
    String version
    File tumor_bam
    File tumor_bai
    File normal_bam
    File normal_bai
    File? bed
    File? tumor_qc
    File? normal_qc
    File? tumor_fingerprint
    File? normal_fingerprint
    File pair_concordance
    File contamination_report
    File msi_report
    File snv_vcf
    File snv_vcf_idx
    File snv_annotated
    File sv_vcf
    File sv_vcf_idx
    File sv_annotated
    File sv_report
    File cnv_raw
    File cnv_segment
    File cnv_bin
    File chemotherapy_report
}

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
        String fasta
        String assembly
        Directory ref_dir
        Directory cache_dir
        Directory schema_bundle
        File? bed
        Boolean use_hg19_snv_resources = true
        File? germline_resource_vcf
        File? germline_resource_index
        File? pon_vcf
        File? pon_index
        File? hotspot_vcf
        File? hotspot_index
        File? sv_pon_vcf
        File? msi_list
        File runtime_config = "conf/runtime.16C.json"
    }

    Map[String, TaskRuntime] runtime_map = read_json(runtime_config)
    String ref_fasta_name = basename(fasta)
    File fix_bed_script = "scripts/process_bed.py"
    File snv_filter_script = "scripts/filter_somatic_vcf.py"
    File hotspot_script = "scripts/prepare_mskcc_hotspots.py"
    File sv_filter_script = "scripts/filter_loligo_vcf.py"
    File sv_report_script = "scripts/format_sv_report.py"
    File igh_regions_json = "data/igh_regions.json"
    File chemo_script = "scripts/chemotherapy_sites.py"
    File chemo_catalog = "data/chemotherapy_sites.tsv"
    File fingerprint_script = "scripts/sample_fingerprint.py"
    File pengelly_snp_file = "data/pengelly_snp.txt"
    File concordance_script = "scripts/pair_concordance.py"
    File contamination_script = "scripts/estimate_contamination.py"

    if (defined(bed)) {
        call SOMATIC.FixBed as FixBed {
            bed = select_first([bed]),
            fix_bed_script = fix_bed_script,
            runtime_cfg = if contains_key(runtime_map, "FixBed") then runtime_map["FixBed"] else runtime_map["somatic"]
        }
    }
    File? active_bed = FixBed.fixed_bed

    call SUBBAM.SubBam as SubBamTumor {
        prefix = prefix,
        read_1 = read_1,
        read_2 = read_2,
        umi_struct_1 = umi_struct_1,
        umi_struct_2 = umi_struct_2,
        fasta = ref_fasta_name,
        ref_dir = ref_dir,
        runtime_config = runtime_config
    }

    call SUBBAM.SubBam as SubBamNormal {
        prefix = normal,
        read_1 = normal_1,
        read_2 = normal_2,
        umi_struct_1 = normal_umi_struct_1,
        umi_struct_2 = normal_umi_struct_2,
        fasta = ref_fasta_name,
        ref_dir = ref_dir,
        runtime_config = runtime_config
    }

    if (defined(active_bed)) {
        call SUBQC.SubQC as SubQCTumor {
            prefix = prefix,
            bam = SubBamTumor.bam,
            bai = SubBamTumor.bai,
            bed = select_first([active_bed]),
            json_report = SubBamTumor.fastq_report,
            markdup_stats = SubBamTumor.stats,
            assembly = assembly,
            fasta = ref_fasta_name,
            ref_dir = ref_dir,
            fingerprint_script = fingerprint_script,
            pengelly_snp_file = pengelly_snp_file,
            runtime_config = runtime_config
        }

        call SUBQC.SubQC as SubQCNormal {
            prefix = normal,
            bam = SubBamNormal.bam,
            bai = SubBamNormal.bai,
            bed = select_first([active_bed]),
            json_report = SubBamNormal.fastq_report,
            markdup_stats = SubBamNormal.stats,
            assembly = assembly,
            fasta = ref_fasta_name,
            ref_dir = ref_dir,
            fingerprint_script = fingerprint_script,
            pengelly_snp_file = pengelly_snp_file,
            runtime_config = runtime_config
        }
    }

    call SUBSNV.SubSNV as SubSNV {
        prefix = prefix,
        tumor_bam = SubBamTumor.bam,
        tumor_bai = SubBamTumor.bai,
        normal_bam = SubBamNormal.bam,
        normal_bai = SubBamNormal.bai,
        bed = active_bed,
        fasta = ref_fasta_name,
        assembly = assembly,
        ref_dir = ref_dir,
        cache_dir = cache_dir,
        schema_bundle = schema_bundle,
        germline_resource_vcf = germline_resource_vcf,
        germline_resource_index = germline_resource_index,
        pon_vcf = pon_vcf,
        pon_index = pon_index,
        hotspot_vcf = hotspot_vcf,
        hotspot_index = hotspot_index,
        filter_script = snv_filter_script,
        hotspot_script = hotspot_script,
        use_hg19_snv_resources = use_hg19_snv_resources,
        runtime_config = runtime_config
    }

    call SUBSV.SubSV as SubSV {
        prefix = prefix,
        tumor_bam = SubBamTumor.bam,
        tumor_bai = SubBamTumor.bai,
        normal_bam = SubBamNormal.bam,
        normal_bai = SubBamNormal.bai,
        normal_prefix = normal,
        bed = active_bed,
        fasta = ref_fasta_name,
        assembly = assembly,
        ref_dir = ref_dir,
        cache_dir = cache_dir,
        schema_bundle = schema_bundle,
        pon_vcf = sv_pon_vcf,
        filter_script = sv_filter_script,
        report_script = sv_report_script,
        igh_regions_json = igh_regions_json,
        runtime_config = runtime_config
    }

    call SUBCNV.SubCNV as SubCNV {
        prefix = prefix,
        tumor_bam = SubBamTumor.bam,
        tumor_bai = SubBamTumor.bai,
        normal_bam = SubBamNormal.bam,
        normal_bai = SubBamNormal.bai,
        normal_prefix = normal,
        bed = active_bed,
        schema_bundle = schema_bundle,
        fasta = ref_fasta_name,
        assembly = assembly,
        ref_dir = ref_dir,
        runtime_config = runtime_config
    }

    call CHEMO.ChemotherapySites as ChemotherapySites {
        prefix = normal,
        role = "normal",
        bam = SubBamNormal.bam,
        bai = SubBamNormal.bai,
        fasta = ref_fasta_name,
        assembly = assembly,
        ref_dir = ref_dir,
        script = chemo_script,
        catalog = chemo_catalog,
        runtime_cfg = runtime_map["somatic"]
    }

    call MSI.MsisensorPro as MsisensorPro {
        prefix = prefix,
        tumor_bam = SubBamTumor.bam,
        tumor_bai = SubBamTumor.bai,
        normal_bam = SubBamNormal.bam,
        normal_bai = SubBamNormal.bai,
        bed = active_bed,
        fasta = ref_fasta_name,
        assembly = assembly,
        ref_dir = ref_dir,
        schema_bundle = schema_bundle,
        msi_list = msi_list,
        runtime_cfg = if contains_key(runtime_map, "MsisensorPro") then runtime_map["MsisensorPro"] else runtime_map["somatic"]
    }

    call SOMATIC.PairConcordance as PairConcordance {
        prefix = prefix,
        normal_prefix = normal,
        tumor_bam = SubBamTumor.bam,
        tumor_bai = SubBamTumor.bai,
        normal_bam = SubBamNormal.bam,
        normal_bai = SubBamNormal.bai,
        bed = active_bed,
        snv_vcf = SubSNV.filtered_vcf,
        fasta = ref_fasta_name,
        ref_dir = ref_dir,
        concordance_script = concordance_script,
        runtime_cfg = runtime_map["somatic"]
    }

    call SOMATIC.EstimateContamination as EstimateContamination {
        prefix = prefix,
        vcf = SubSNV.filtered_vcf,
        supplement_sites_tsv = PairConcordance.sites_tsv,
        contamination_script = contamination_script,
        runtime_cfg = runtime_map["somatic"]
    }

    output {
        File summary = write_json(
            PairPipelineSummary {
                prefix: prefix,
                normal: normal,
                status: "Success",
                pipeline: "Cancer_Pair",
                version: "v0.0.1",
                tumor_bam: SubBamTumor.bam,
                tumor_bai: SubBamTumor.bai,
                normal_bam: SubBamNormal.bam,
                normal_bai: SubBamNormal.bai,
                bed: active_bed,
                tumor_qc: SubQCTumor.qc_report,
                normal_qc: SubQCNormal.qc_report,
                tumor_fingerprint: SubQCTumor.fingerprint_json,
                normal_fingerprint: SubQCNormal.fingerprint_json,
                pair_concordance: PairConcordance.report,
                contamination_report: EstimateContamination.report,
                msi_report: MsisensorPro.msi_report,
                snv_vcf: SubSNV.filtered_vcf,
                snv_vcf_idx: SubSNV.filtered_vcf_idx,
                snv_annotated: SubSNV.annotated_vcf,
                sv_vcf: SubSV.filtered_sv_vcf,
                sv_vcf_idx: SubSV.filtered_sv_vcf_idx,
                sv_annotated: SubSV.annotated_sv_vcf,
                sv_report: SubSV.sv_report,
                cnv_raw: SubCNV.cnv_ratios,
                cnv_segment: SubCNV.cnv_segment_anno,
                cnv_bin: SubCNV.cnv_bin_anno,
                chemotherapy_report: ChemotherapySites.report
            }
        )
    }
}
