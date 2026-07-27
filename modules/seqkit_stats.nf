process SEQKIT_STATS {
    tag { "${amplicon}/${stage}" }
    label 'process_low'
    publishDir { "${params.outdir}/${amplicon}/01_qc/read_stats" }, mode: 'copy'

    conda 'bioconda::seqkit=2.8.2'
    container 'quay.io/biocontainers/seqkit:2.8.2--h9ee0642_0'

    input:
    tuple val(amplicon), val(stage), path(reads, stageAs: "reads/*")

    output:
    path "${amplicon}_${stage}_read_stats.tsv", emit: stats

    script:
    // 신규 추가: 단계별(raw/porechop/filtlong) read 수와 길이 분포를 한 장의 표로 정리.
    // 원본 파이프라인은 로그를 grep해서 요약했는데, 샘플이 늘면 추적이 어려워집니다.
    """
    set -euo pipefail
    seqkit stats -a -T --threads ${task.cpus} reads/* > ${amplicon}_${stage}_read_stats.tsv
    """
}
