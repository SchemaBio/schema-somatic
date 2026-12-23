version 1.2

import "tasks/types.wdl"
import "tasks/fastp.wdl" as FASTP
import "tasks/bwamem.wdl" as BWAMEM
import "tasks/fastdup.wdl" as FASTDUP
import "tasks/fgumi.wdl" as FGUMI

workflow PreBam {
    input {
        String prefix
        File read_1
        File read_2
        String? umi_struct_1
        String? umi_struct_2
        String umi_strategy = "adjacency"
        Int umi_edits = 1
        String fasta
        Directory ref_dir
        Int? threads
        File runtime_config = "conf/runtime.16C.json"
    }

    Map[String, TaskRuntime] runtime_map = read_json(runtime_config)
    String ref_fasta_name = basename(fasta)
    Boolean has_umi = defined(umi_struct_1) || defined(umi_struct_2)

    TaskRuntime fastp_rt = if defined(threads) then TaskRuntime {
        container: runtime_map["Fastp"].container,
        cpu: select_first([threads]),
        memory: runtime_map["Fastp"].memory
    } else runtime_map["Fastp"]

    TaskRuntime bwa_rt = if defined(threads) then TaskRuntime {
        container: runtime_map["BwaAlign"].container,
        cpu: select_first([threads]),
        memory: runtime_map["BwaAlign"].memory
    } else runtime_map["BwaAlign"]

    TaskRuntime fastdup_rt = if defined(threads) then TaskRuntime {
        container: runtime_map["FastDup"].container,
        cpu: select_first([threads]),
        memory: runtime_map["FastDup"].memory
    } else runtime_map["FastDup"]

    TaskRuntime fgumi_extract_rt = if defined(threads) then TaskRuntime {
        container: runtime_map["FgumiExtract"].container,
        cpu: select_first([threads]),
        memory: runtime_map["FgumiExtract"].memory
    } else runtime_map["FgumiExtract"]

    TaskRuntime fgumi_fastq_rt = if defined(threads) then TaskRuntime {
        container: runtime_map["FgumiFastq"].container,
        cpu: select_first([threads]),
        memory: runtime_map["FgumiFastq"].memory
    } else runtime_map["FgumiFastq"]

    TaskRuntime fgumi_zipper_dedup_rt = if defined(threads) then TaskRuntime {
        container: runtime_map["FgumiZipperDedup"].container,
        cpu: select_first([threads]),
        memory: runtime_map["FgumiZipperDedup"].memory
    } else runtime_map["FgumiZipperDedup"]

    call FASTP.Fastp as Fastp {
        prefix = prefix,
        read_1 = read_1,
        read_2 = read_2,
        runtime_cfg = fastp_rt
    }

    if (has_umi) {
        call FGUMI.Extract as ExtractUmi {
            prefix = prefix,
            read_1 = Fastp.clean_read_1,
            read_2 = Fastp.clean_read_2,
            read_structure_1 = select_first([umi_struct_1, "+T"]),
            read_structure_2 = select_first([umi_struct_2, "+T"]),
            runtime_cfg = fgumi_extract_rt
        }

        call FGUMI.Fastq as FgumiFastq {
            prefix = prefix,
            bam = ExtractUmi.unmapped_bam,
            runtime_cfg = fgumi_fastq_rt
        }

        call BWAMEM.BwaAlign as AlignUmi {
            prefix = prefix,
            read_1 = FgumiFastq.fastq_1,
            read_2 = FgumiFastq.fastq_2,
            ref_dir = ref_dir,
            ref_fasta_name = ref_fasta_name,
            preserve_order = true,
            runtime_cfg = bwa_rt
        }

        call FGUMI.ZipperDedup as ZipperDedup {
            prefix = prefix,
            unmapped_bam = ExtractUmi.unmapped_bam,
            aligned_bam = AlignUmi.out_bam,
            ref_fasta_name = ref_fasta_name,
            ref_dir = ref_dir,
            umi_strategy = umi_strategy,
            umi_edits = umi_edits,
            runtime_cfg = fgumi_zipper_dedup_rt
        }
    }

    if (!has_umi) {
        call BWAMEM.BwaAlign as BwaAlign {
            prefix = prefix,
            read_1 = Fastp.clean_read_1,
            read_2 = Fastp.clean_read_2,
            ref_dir = ref_dir,
            ref_fasta_name = ref_fasta_name,
            runtime_cfg = bwa_rt
        }

        call FASTDUP.FastDup as Markdup {
            prefix = prefix,
            bam = BwaAlign.out_bam,
            bai = select_first([BwaAlign.out_bai]),
            runtime_cfg = fastdup_rt
        }
    }

    output {
        File template_read_1 = select_first([FgumiFastq.fastq_1, Fastp.clean_read_1])
        File template_read_2 = select_first([FgumiFastq.fastq_2, Fastp.clean_read_2])
        File fastq_report = Fastp.json_report
        File bam = select_first([ZipperDedup.markdup_bam, Markdup.markdup_bam])
        File bai = select_first([ZipperDedup.markdup_bai, Markdup.markdup_bai])
        File stats = select_first([ZipperDedup.dedup_metrics, Markdup.fastdup_stats])
    }
}
