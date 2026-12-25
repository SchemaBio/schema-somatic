version 1.2

import "types.wdl"

task Xamdst {
    input {
        String prefix
        File bam
        File bai
        File bed
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail
        ln -s "~{bam}" input.bam
        ln -s "~{bai}" input.bam.bai
        xamdst -p "~{bed}" -o result --threads ~{runtime_cfg.cpu} --cutoffdepth 200,500,1000,3000,10000 input.bam
        cp result/coverage.report.json "~{prefix}.xamdst.report.json"
    >>>

    output {
        File xamdst_report = "~{prefix}.xamdst.report.json"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}
