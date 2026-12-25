version 1.2

import "types.wdl"

# pzweuj/LymphgenRS (NCI LymphGen 2.0) DLBCL 分子分型任务（自包含单二进制，内置 574 例 NCI 参考队列）
task LymphgenRS {
    input {
        String prefix
        File input_json
        String algo_version = "2.0"
        String panel_mode = "json"
        String cgh_class = "auto"
        Boolean skip_compare = false
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail

        args=(
            predict
            "~{input_json}"
            --algo-version "~{algo_version}"
            --panel "~{panel_mode}"
            --cgh-class "~{cgh_class}"
        )
        if [ "~{if skip_compare then "true" else "false"}" = "true" ]; then
            args+=(--no-compare)
        fi

        lymphgen-rs "${args[@]}" --format json -o "~{prefix}.lymphgen.json"
        lymphgen-rs "${args[@]}" --format tsv -o "~{prefix}.lymphgen.tsv"
    >>>

    output {
        File report_json = "~{prefix}.lymphgen.json"
        File report_tsv = "~{prefix}.lymphgen.tsv"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}
