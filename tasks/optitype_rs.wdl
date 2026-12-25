version 1.2

import "types.wdl"

# pzweuj/OptiTypeRs HLA-A/B/C 两位数分型任务（Rust 内置比对 + HiGHS 静态求解器）
task OptiTypeRs {
    input {
        String prefix
        File read_1
        File? read_2
        Directory optitype_db
        String seq_type = "dna"
        Int enumerate = 1
        Boolean details = true
        Float unpaired_weight = 0.0
        Boolean use_discordant = false
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail

        args=(
            run
            --db "~{optitype_db}"
            -o optitype_out
            --threads ~{runtime_cfg.cpu}
            --enumerate ~{enumerate}
            --unpaired-weight ~{unpaired_weight}
        )

        if [ "~{seq_type}" = "rna" ]; then
            args+=(--rna)
        else
            args+=(--dna)
        fi

        r2="~{select_first([read_2, ""])}"
        if [ -n "$r2" ]; then
            args+=(-i "~{read_1}" "$r2")
        else
            args+=(-i "~{read_1}")
        fi

        if [ "~{if details then "true" else "false"}" = "true" ]; then
            args+=(--details)
        fi
        if [ "~{if use_discordant then "true" else "false"}" = "true" ]; then
            args+=(--use-discordant)
        fi

        optitype-rs "${args[@]}"
        cp optitype_out/result.json "~{prefix}.hla.json"
    >>>

    output {
        File hla_json = "~{prefix}.hla.json"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}
