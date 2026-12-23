version 1.2

import "types.wdl"

# 参考 schema-germline/tasks/cnvanno.wdl，使用 ClinGen HI/TS 规则注释 CNV 区间。
# 增强：输入仅含表头（0 条异常 CNV）时直接输出空结果表，避免流程报错中断。
task CNVAnno {
    input {
        String prefix
        File cnv_bed
        String assembly
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail
        python - "~{cnv_bed}" "~{prefix}.cnvanno.txt" "~{assembly}" <<'PY'
        import os
        from pathlib import Path
        import subprocess
        import sys
        import tempfile


        def table(path):
            lines = Path(path).read_text(encoding="utf-8").splitlines()
            if not lines:
                raise ValueError("empty CNV table")
            header = lines[0].split("\t")
            rows = [line.split("\t") for line in lines[1:] if line.strip()]
            if len(header) < 4:
                raise ValueError("CNV table must contain at least 4 columns")
            if any(len(row) != len(header) for row in rows):
                raise ValueError("CNV table column count mismatch")
            return header, rows


        def main():
            source, output, assembly = sys.argv[1:]
            header, original = table(source)
            destination = Path(output)
            destination.parent.mkdir(parents=True, exist_ok=True)
            if not original:
                print(f"[INFO] No CNV records in {source}; writing header-only output.", file=sys.stderr)
                destination.write_text("\t".join(header) + "\n", encoding="utf-8")
                return

            aliases = {
                "DEL": "Deletion", "DELETION": "Deletion", "LOSS": "Deletion",
                "DUP": "Amplification", "DUPLICATION": "Amplification",
                "AMPLIFICATION": "Amplification", "GAIN": "Amplification",
                "NORMAL": "Normal",
            }
            normalized = []
            for number, row in enumerate(original, start=2):
                start, end = int(row[1]), int(row[2])
                if start < 0 or end <= start:
                    raise ValueError("invalid CNV interval on line " + str(number))
                status = aliases.get(row[3].strip().upper())
                if status is None:
                    raise ValueError("unsupported CNV type on line " + str(number))
                normalized.append(row[:3] + [status] + row[4:])

            with tempfile.TemporaryDirectory(dir=destination.parent) as temporary:
                temporary = Path(temporary)
                prepared, annotated = temporary / "input.bed", temporary / "annotated.tsv"
                prepared.write_text("\n".join("\t".join(row) for row in [header] + normalized) + "\n", encoding="utf-8")
                result = subprocess.run([
                    sys.executable, "/app/CNVAnno/cnvanno.py", str(prepared),
                    "-d", "/app/CNVAnno/data", "-g", assembly, "-f", "tsv", "-o", str(annotated),
                ])
                if result.returncode:
                    raise SystemExit(result.returncode)
                annotated_header, rows = table(annotated)
                if len(rows) != len(original) or len(annotated_header) <= len(header):
                    raise ValueError("CNVAnno changed the record count or omitted annotation columns")
                for number, row in enumerate(rows):
                    if row[:len(header)] != normalized[number]:
                        raise ValueError("CNVAnno changed the input record order or original columns")
                    row[:len(header)] = original[number]
                merged_header = header + annotated_header[len(header):]
                restored = temporary / "restored.tsv"
                restored.write_text("\n".join("\t".join(row) for row in [merged_header] + rows) + "\n", encoding="utf-8")
                os.replace(restored, destination)


        try:
            main()
        except (ValueError, OSError) as error:
            raise SystemExit("CNV annotation contract error: " + str(error))
        PY
    >>>

    output {
        File cnv_anno_result = "~{prefix}.cnvanno.txt"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}
