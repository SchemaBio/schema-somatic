version 1.2

import "types.wdl"

task Fastp {
    input {
        String prefix
        File read_1
        File read_2
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail

        fastp \
            -i "~{read_1}" \
            -I "~{read_2}" \
            -o "~{prefix}_R1.clean.fq.gz" \
            -O "~{prefix}_R2.clean.fq.gz" \
            -w ~{runtime_cfg.cpu} \
            -j "~{prefix}.fastp_stats.json" \
            -h "~{prefix}.fastp_stats.html" \
            --detect_adapter_for_pe
    >>>

    output {
        File clean_read_1 = "~{prefix}_R1.clean.fq.gz"
        File clean_read_2 = "~{prefix}_R2.clean.fq.gz"
        File json_report = "~{prefix}.fastp_stats.json"
        File html_report = "~{prefix}.fastp_stats.html"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}
