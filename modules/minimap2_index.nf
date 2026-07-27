process MINIMAP2_INDEX {
    tag { 'unite_index' }
    label 'process_high'
    publishDir { "${params.outdir}/ITS/ref_cache" }, mode: 'copy'

    conda 'bioconda::minimap2=2.28'
    container 'quay.io/biocontainers/minimap2:2.28--he4a0461_0'

    input:
    path unite_fasta

    output:
    path "unite.mmi", emit: index

    script:
    // 원본은 index가 이미 있으면 스킵하는 로직을 직접 짜뒀는데, Nextflow에서는
    // -resume 캐싱이 같은 역할을 해주므로 그 분기가 필요 없어졌습니다.
    """
    set -euo pipefail
    minimap2 -t ${task.cpus} -x ${params.minimap2_preset} -d unite.mmi ${unite_fasta}
    """
}
