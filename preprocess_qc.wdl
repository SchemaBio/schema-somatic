version 1.2

import "tasks/types.wdl"
import "tasks/samtools.wdl" as SAMTOOLS
import "tasks/xamdst.wdl" as XAMDST
import "tasks/somatic.wdl" as SOMATIC
import "tasks/gatk.wdl" as GATK

workflow PreQC {
    input {
        String prefix
        File bam
        File bai
        File bed
        File json_report
        File markdup_stats
        Int sry_sex_cutoff
        Int? threads
        String assembly
        String fasta
        Directory ref_dir
        File runtime_config = "conf/runtime.16C.json"
    }

    Map[String, TaskRuntime] runtime_map = read_json(runtime_config)
    String ref_fasta_name = basename(fasta)

    TaskRuntime xamdst_rt = if defined(threads) then TaskRuntime {
        container: runtime_map["Xamdst"].container,
        cpu: select_first([threads]),
        memory: runtime_map["Xamdst"].memory
    } else runtime_map["Xamdst"]

    TaskRuntime qc_report_rt = if contains_key(runtime_map, "QCReport") then runtime_map["QCReport"] else runtime_map["somatic"]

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
        runtime_cfg = xamdst_rt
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

    call SOMATIC.QCReport as QCReport {
        prefix = prefix,
        fastp_stats = json_report,
        xamdst_json = Xamdst.xamdst_report,
        gatk_metric = CollectQCMetrics.summary,
        hs_metric = CollectQCMetrics.hs_metric,
        sry_result = SamtoolsSexCheck.SRY_count,
        sry_cutoff = sry_sex_cutoff,
        stats = markdup_stats,
        runtime_cfg = qc_report_rt
    }

    output {
        File qc_report = QCReport.qc_report
        File xamdst_report = Xamdst.xamdst_report
    }
}
