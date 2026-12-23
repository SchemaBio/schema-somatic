version 1.2

import "subworkflow/sub_bam.wdl" as SUBBAM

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
        String umi_strategy = "adjacency"
        Int umi_edits = 1
        String fasta
        Directory ref_dir
        Int? threads
        File runtime_config = "conf/runtime.16C.json"
    }

    String ref_fasta_name = basename(fasta)

    call SUBBAM.SubBam as SubBamTumor {
        prefix = prefix,
        read_1 = read_1,
        read_2 = read_2,
        umi_struct_1 = umi_struct_1,
        umi_struct_2 = umi_struct_2,
        umi_strategy = umi_strategy,
        umi_edits = umi_edits,
        fasta = ref_fasta_name,
        ref_dir = ref_dir,
        threads = threads,
        runtime_config = runtime_config
    }

    call SUBBAM.SubBam as SubBamNormal {
        prefix = normal,
        read_1 = normal_1,
        read_2 = normal_2,
        umi_struct_1 = normal_umi_struct_1,
        umi_struct_2 = normal_umi_struct_2,
        umi_strategy = umi_strategy,
        umi_edits = umi_edits,
        fasta = ref_fasta_name,
        ref_dir = ref_dir,
        threads = threads,
        runtime_config = runtime_config
    }

    output {
        File tumor_bam = SubBamTumor.bam
        File tumor_bai = SubBamTumor.bai
        File tumor_fastq_report = SubBamTumor.fastq_report
        File tumor_stats = SubBamTumor.stats
        File normal_bam = SubBamNormal.bam
        File normal_bai = SubBamNormal.bai
        File normal_fastq_report = SubBamNormal.fastq_report
        File normal_stats = SubBamNormal.stats
    }
}
