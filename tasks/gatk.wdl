version 1.2

import "types.wdl"

# Xamdst有Insertsize统计，不再用GATK的
task CollectQCMetrics {
    input {
        String prefix
        File bam
        File bai
        File bed
        String fasta
        Directory ref_dir
        TaskRuntime runtime_cfg
    }

    String ref_fasta = join_paths(ref_dir, fasta)

    command <<<
        set -euo pipefail
        ln -s "~{bam}" input.bam
        ln -s "~{bai}" input.bam.bai

        gatk CollectAlignmentSummaryMetrics \
            -I input.bam \
            -R "~{ref_fasta}" \
            -O "~{prefix}.metrics.txt"

        gatk BedToIntervalList \
            -I "~{bed}" \
            -O "~{prefix}.interval_list" \
            -SD "~{ref_fasta}"

        gatk CollectHsMetrics \
            -BI "~{prefix}.interval_list" \
            -TI "~{prefix}.interval_list" \
            -I input.bam \
            -O "~{prefix}.hs.txt"
    >>>

    output {
        File summary = "~{prefix}.metrics.txt"
        File hs_metric = "~{prefix}.hs.txt"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}
