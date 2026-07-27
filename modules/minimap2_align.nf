process MINIMAP2_ALIGN {
    tag { "${meta.id}" }
    label 'process_medium'
    publishDir { "${params.outdir}/ITS/05_minimap2" }, mode: 'copy'

    conda 'bioconda::minimap2=2.28'
    container 'quay.io/biocontainers/minimap2:2.28--he4a0461_0'

    input:
    tuple val(meta), path(reads)
    path index

    output:
    tuple val(meta), path("${meta.id}.paf"), emit: paf

    script:
    // --secondary=no 는 원본 설정 유지. best-hit 배정을 하므로 secondary는 불필요합니다.
    """
    set -euo pipefail
    minimap2 -t ${task.cpus} \\
        -x ${params.minimap2_preset} \\
        --secondary=no \\
        ${index} \\
        ${reads} \\
        > ${meta.id}.paf
    """
}
