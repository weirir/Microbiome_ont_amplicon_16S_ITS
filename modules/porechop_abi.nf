process PORECHOP_ABI {
    tag { "${meta.id}" }
    label 'process_medium'
    publishDir { "${params.outdir}/${meta.amplicon}/02_porechop/${meta.id}" }, mode: 'copy'

    conda 'bioconda::porechop_abi=0.5.0'
    container 'quay.io/biocontainers/porechop_abi:0.5.0--py39hc16433a_3'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("porechop_${meta.id}.fastq.gz"), emit: trimmed
    path "${meta.id}_porechop.log",                         emit: log

    script:
    // 원본 스크립트들이 porechop(구버전)과 porechop_abi(ITS v2)를 섞어 쓰고 있었는데,
    // porechop 본체는 수년째 업데이트가 없고 ITS 파이프라인에서 이미 porechop_abi로
    // 넘어가셨기에 양쪽 모두 porechop_abi로 통일했습니다.
    // --ab_initio: 어댑터 DB에 없는 어댑터도 read에서 직접 추론 (원본 ITS 설정 유지)
    def ab_initio = params.porechop_ab_initio ? '--ab_initio' : ''
    """
    set -euo pipefail
    porechop_abi -i ${reads} \\
        -o porechop_${meta.id}.fastq.gz \\
        --threads ${task.cpus} \\
        ${ab_initio} \\
        > ${meta.id}_porechop.log 2>&1
    """
}
