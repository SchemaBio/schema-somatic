version 1.2

import "types.wdl"

task FastDup {
    input {
        String prefix
        File bam
        File bai
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail

        fastdup \
            --input "~{bam}" \
            --output "~{prefix}.markdup.bam" \
            --metrics "~{prefix}.fastdup.metrics.txt" \
            --compression-level 1 \
            --num-threads ~{runtime_cfg.cpu} \
            --create-index
    >>>

    output {
        File markdup_bam = "~{prefix}.markdup.bam"
        File markdup_bai = "~{prefix}.markdup.bam.bai"
        File fastdup_stats = "~{prefix}.fastdup.metrics.txt"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}
