process EMU_ABUNDANCE {
    tag { "${meta.id}" }
    label 'process_medium'
    publishDir { "${params.outdir}/16S/04_emu/per_sample" }, mode: 'copy'

    conda 'bioconda::emu=3.5.1'
    container 'quay.io/biocontainers/emu:3.5.1--hdfd78af_0'

    input:
    tuple val(meta), path(reads)
    path emu_db

    output:
    tuple val(meta), path("${meta.id}*.tsv"), emit: abundance

    script:
    // 원본 emu.sh 옵션 그대로 유지 (--type map-ont, --keep-counts, --min-abundance).
    // 원본은 DB 경로를 EMU_DATABASE_DIR 환경변수로 export 했는데, Nextflow에서는
    // --db 로 명시적으로 넘기는 편이 어떤 DB를 썼는지 추적하기 쉬워서 그렇게 바꿨습니다.
    """
    set -euo pipefail
    emu abundance \\
        ${reads} \\
        --db ${emu_db} \\
        --type map-ont \\
        --threads ${task.cpus} \\
        --keep-counts \\
        --min-abundance ${params.emu_min_abundance} \\
        --output-dir . \\
        --output-basename ${meta.id}
    """
}
