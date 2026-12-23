version 1.2

import "../tasks/types.wdl"
import "../tasks/fastp.wdl" as FASTP
import "../tasks/bwamem.wdl" as BWAMEM
import "../tasks/fastdup.wdl" as FASTDUP
import "../tasks/fgumi.wdl" as FGUMI

workflow SubBam {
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
        File runtime_config
    }

    Map[String, TaskRuntime] runtime_map = read_json(runtime_config)
    String ref_fasta_name = basename(fasta)
    Boolean has_umi = defined(umi_struct_1) || defined(umi_struct_2)

    call FASTP.Fastp as Fastp {
        prefix = prefix,
        read_1 = read_1,
        read_2 = read_2,
        runtime_cfg = runtime_map["Fastp"]
    }

    if (has_umi) {
        call FGUMI.Extract as ExtractUmi {
            prefix = prefix,
            read_1 = Fastp.clean_read_1,
            read_2 = Fastp.clean_read_2,
            read_structure_1 = select_first([umi_struct_1, "+T"]),
            read_structure_2 = select_first([umi_struct_2, "+T"]),
            runtime_cfg = runtime_map["FgumiExtract"]
        }

        call FGUMI.Fastq as FgumiFastq {
            prefix = prefix,
            bam = ExtractUmi.unmapped_bam,
            runtime_cfg = runtime_map["FgumiFastq"]
        }

        call BWAMEM.BwaAlign as AlignUmi {
            prefix = prefix,
            read_1 = FgumiFastq.fastq_1,
            read_2 = FgumiFastq.fastq_2,
            ref_dir = ref_dir,
            ref_fasta_name = ref_fasta_name,
            preserve_order = true,
            runtime_cfg = runtime_map["BwaAlign"]
        }

        call FGUMI.ZipperDedup as ZipperDedup {
            prefix = prefix,
            unmapped_bam = ExtractUmi.unmapped_bam,
            aligned_bam = AlignUmi.out_bam,
            ref_fasta_name = ref_fasta_name,
            ref_dir = ref_dir,
            umi_strategy = umi_strategy,
            umi_edits = umi_edits,
            runtime_cfg = runtime_map["FgumiZipperDedup"]
        }
    }

    if (!has_umi) {
        call BWAMEM.BwaAlign as BwaAlign {
            prefix = prefix,
            read_1 = Fastp.clean_read_1,
            read_2 = Fastp.clean_read_2,
            ref_dir = ref_dir,
            ref_fasta_name = ref_fasta_name,
            runtime_cfg = runtime_map["BwaAlign"]
        }

        call FASTDUP.FastDup as Markdup {
            prefix = prefix,
            bam = BwaAlign.out_bam,
            bai = select_first([BwaAlign.out_bai]),
            runtime_cfg = runtime_map["FastDup"]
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
