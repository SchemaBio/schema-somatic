version 1.2

import "../tasks/types.wdl"
import "../tasks/samtools.wdl" as SAMTOOLS
import "../tasks/xamdst.wdl" as XAMDST
import "../tasks/somatic.wdl" as SOMATIC
import "../tasks/gatk.wdl" as GATK

workflow SubQC {
    input {
        String prefix
        File bam
        File bai
        File bed
        File json_report
        File markdup_stats
        Int sry_sex_cutoff = 30
        String assembly
        String fasta
        Directory ref_dir
        File fingerprint_script
        File pengelly_snp_file
        File runtime_config
    }

    Map[String, TaskRuntime] runtime_map = read_json(runtime_config)
    String ref_fasta_name = basename(fasta)

    TaskRuntime qc_report_rt = if contains_key(runtime_map, "QCReport") then runtime_map["QCReport"] else runtime_map["somatic"]
    TaskRuntime fingerprint_rt = if contains_key(runtime_map, "FingerPrint") then runtime_map["FingerPrint"] else runtime_map["somatic"]

    call SAMTOOLS.SamtoolsSexCheck as SamtoolsSexCheck {
        prefix = prefix,
        bam = bam,
        bai = bai,
        assembly = assembly,
        runtime_cfg = runtime_map["SamtoolsSexCheck"]
    }

    call XAMDST.Xamdst as Xamdst {
        prefix = prefix,
        bam = bam,
        bai = bai,
        bed = bed,
        runtime_cfg = runtime_map["Xamdst"]
    }

    call GATK.CollectQCMetrics as CollectQCMetrics {
        prefix = prefix,
        bam = bam,
        bai = bai,
        bed = bed,
        fasta = ref_fasta_name,
        ref_dir = ref_dir,
        runtime_cfg = runtime_map["CollectQCMetrics"]
    }

    call SOMATIC.FingerPrint as FingerPrint {
        prefix = prefix,
        bam = bam,
        bai = bai,
        fasta = ref_fasta_name,
        assembly = assembly,
        ref_dir = ref_dir,
        fingerprint_script = fingerprint_script,
        snp_file = pengelly_snp_file,
        runtime_cfg = fingerprint_rt
    }

    call SOMATIC.QCReport as QCReport {
        prefix = prefix,
        fastp_stats = json_report,
        xamdst_json = Xamdst.xamdst_report,
        gatk_metric = CollectQCMetrics.summary,
        hs_metric = CollectQCMetrics.hs_metric,
        sry_result = SamtoolsSexCheck.SRY_count,
        sry_cutoff = sry_sex_cutoff,
        stats = markdup_stats,
        fingerprint_result = FingerPrint.fingerprint_json,
        runtime_cfg = qc_report_rt
    }

    output {
        File qc_report = QCReport.qc_report
        File xamdst_report = Xamdst.xamdst_report
        File fingerprint_json = FingerPrint.fingerprint_json
    }
}
