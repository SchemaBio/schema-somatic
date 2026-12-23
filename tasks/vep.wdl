version 1.2

import "types.wdl"

# 参考 schema-germline/tasks/vep.wdl，统一使用 ClinVar/cytoBand/GnomAD/Pangolin/EVOScore2/AlphaMissense 及内置插件。
task VEP {
    input {
        String prefix
        File vcf
        Directory cache_dir
        Directory schema_bundle
        String assembly
        String fasta
        String clinvar_version = "20260415"
        Directory ref_dir
        TaskRuntime runtime_cfg
    }

    Map[String, String] assembly_map = {
        "GRCh38": "hg38",
        "GRCh37": "hg19"
    }
    String? resolved_db_prefix = if contains_key(assembly_map, assembly) then assembly_map[assembly] else None
    String db_prefix = select_first([resolved_db_prefix, "unknown"])
    String ref_fasta = join_paths(ref_dir, fasta)
    String clinvar_vcf = join_paths(schema_bundle, "~{db_prefix}_clinvar_~{clinvar_version}.vcf.gz")
    String cytoband_bed = join_paths(schema_bundle, "~{db_prefix}_cytoBand.bed.gz")
    String gnomad_vcf = join_paths(schema_bundle, "~{db_prefix}_gnomad.v4.1.filtered.vcf.gz")
    String pangolin_vcf = join_paths(schema_bundle, "~{db_prefix}_pangolin.vcf.gz")
    String evoscore_vcf = join_paths(schema_bundle, "~{db_prefix}_EVOScore2.vcf.gz")
    String alphamissense_vcf = join_paths(schema_bundle, "~{db_prefix}_AlphaMissense.v3.vcf.gz")

    command <<<
        set -euo pipefail

        if [ "~{db_prefix}" = "unknown" ]; then
            echo "Unsupported assembly: ~{assembly}" >&2
            exit 1
        fi

        cache_str="Uploaded_variation,Location,REF_ALLELE,Allele,Consequence,IMPACT,DOMAINS,Feature,DISTANCE,EXON,INTRON,SYMBOL,STRAND,HGNC_ID,HGVSc,HGVSp,HGVSg,MAX_AF,Protein_position,Amino_acids,Codons,PUBMED,Existing_variation"
        custom_str="cytoBand,ClinVar_CLNSIG,ClinVar_CLNREVSTAT,ClinVar_CLNDN,ClinVar_CLNSTAR"
        gnomad_str="GnomAD_AC_joint,GnomAD_AN_joint,GnomAD_AF_joint,GnomAD_AF_joint_eas,GnomAD_nhomalt_joint_XX,GnomAD_nhomalt_joint_XY"
        pangolin_str="Pangolin_gain_score,Pangolin_loss_score"
        evo_str="EVOScore2_EVOScore"
        am_str="AlphaMissense_AM,AlphaMissense_AMC"
        self_plugin_str="FlankingSequence,MissenseZscore"

        vep \
            --offline --cache \
            --dir_cache "~{cache_dir}" --merged \
            --dir_plugins /opt/vep/.vep/Plugins \
            --force_overwrite --fork ~{runtime_cfg.cpu} \
            -i "~{vcf}" -o "~{prefix}.vep.vcf" \
            --format vcf --vcf \
            --buffer_size 50000 \
            --fa "~{ref_fasta}" \
            --shift_3prime 1 --assembly "~{assembly}" --no_escape --check_existing -exclude_predicted --uploaded_allele --show_ref_allele --numbers --domains \
            --total_length --hgvs --hgvsg --symbol --ccds --uniprot --max_af --pubmed \
            --transcript_filter "stable_id match N[MR]_" \
            --custom "file=~{clinvar_vcf},short_name=ClinVar,format=vcf,type=exact,coords=0,fields=CLNSIG%CLNDN%CLNREVSTAT%CLNSTAR" \
            --custom "file=~{cytoband_bed},short_name=cytoBand,format=bed,type=overlap,coords=0" \
            --custom "file=~{gnomad_vcf},short_name=GnomAD,format=vcf,type=exact,coords=0,fields=AC_joint%AN_joint%AF_joint%AF_joint_eas%nhomalt_joint_XX%nhomalt_joint_XY" \
            --custom "file=~{pangolin_vcf},short_name=Pangolin,format=vcf,type=exact,coords=0,fields=gain_score%loss_score" \
            --custom "file=~{evoscore_vcf},short_name=EVOScore2,format=vcf,type=exact,coords=0,fields=EVOScore" \
            --custom "file=~{alphamissense_vcf},short_name=AlphaMissense,format=vcf,type=exact,coords=0,fields=AM%AMC" \
            --plugin FlankingSequence,10 \
            --plugin MissenseZscoreTranscript,/opt/vep/.vep/Plugins/missenseByTranscript.hg38.v4.1.bed \
            --fields "${cache_str},${custom_str},${gnomad_str},${pangolin_str},${evo_str},${am_str},${self_plugin_str}"
    >>>

    output {
        File out_vcf = "~{prefix}.vep.vcf"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}
