process NANOPLOT {
    tag { "${meta.id}/${stage}" }
    label 'process_low'
    publishDir { "${params.outdir}/${meta.amplicon}/01_qc/nanoplot_${stage}/${meta.id}" }, mode: 'copy'

    // WGS 파이프라인에서 겪었던 것과 동일한 문제를 미리 막기 위한 버전 고정입니다.
    // NanoPlot 1.42.0은 구버전 kaleido API(kaleido.scopes)를 쓰고, plotly 6.0의
    // narwhals 재작성과도 호환되지 않습니다. 고정 안 하면 conda가 최신을 골라서 깨집니다.
    conda 'bioconda::nanoplot=1.42.0 conda-forge::python=3.10 conda-forge::python-kaleido=0.2.1 conda-forge::plotly=5.24.1'
    container 'quay.io/biocontainers/nanoplot:1.42.0--pyhdfd78af_0'

    input:
    tuple val(meta), path(reads), val(stage)

    output:
    tuple val(meta), path("*"), emit: report
    path "*NanoStats.txt",      emit: stats, optional: true

    script:
    // stage = 'raw' 또는 'filtered'. 필터링 전후를 모두 찍어서 필터가 실제로
    // 무엇을 걸러냈는지 비교할 수 있게 했습니다 (원본 스크립트는 raw만 찍었음).
    """
    set -euo pipefail
    NanoPlot --fastq ${reads} -o . -t ${task.cpus} --prefix ${meta.id}_${stage}_
    """
}
