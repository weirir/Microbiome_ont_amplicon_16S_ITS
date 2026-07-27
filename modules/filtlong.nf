process FILTLONG {
    tag { "${meta.id}/${meta.amplicon}" }
    label 'process_low'
    publishDir { "${params.outdir}/${meta.amplicon}/03_filtlong/${meta.id}" }, mode: 'copy'

    conda 'bioconda::filtlong=0.2.1'
    container 'quay.io/biocontainers/filtlong:0.2.1--h9a82719_0'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("PF_${meta.id}.fastq.gz"), emit: filtered
    path "${meta.id}_filtlong.log",                   emit: log

    script:
    // amplicon마다 기대 길이가 달라서 파라미터가 다릅니다 (원본 filtlong_16S.sh /
    // filtlong_ITS.sh 값을 그대로 params로 옮겨왔습니다).
    //   16S full-length : 1200-1900 bp
    //   ITS             : 300-1200 bp
    // meta.amplicon에 따라 자동 선택되므로 스크립트를 두 벌 유지할 필요가 없습니다.
    def min_len = meta.amplicon == '16S' ? params.filtlong_16s_min_length : params.filtlong_its_min_length
    def max_len = meta.amplicon == '16S' ? params.filtlong_16s_max_length : params.filtlong_its_max_length
    def min_q   = meta.amplicon == '16S' ? params.filtlong_16s_min_mean_q : params.filtlong_its_min_mean_q
    """
    set -euo pipefail
    filtlong \\
        --min_length ${min_len} \\
        --max_length ${max_len} \\
        --min_mean_q ${min_q} \\
        ${reads} 2> ${meta.id}_filtlong.log | gzip > PF_${meta.id}.fastq.gz

    # 원본 스크립트는 필터 통과 read가 0개여도 그냥 넘어가서, 한참 뒤 단계에서야
    # 빈 결과로 문제가 드러났습니다. 여기서 바로 잡습니다.
    n_reads=\$(zcat PF_${meta.id}.fastq.gz | awk 'END{print NR/4}')
    echo "Reads_after_Filtlong: \${n_reads}" >> ${meta.id}_filtlong.log
    if [ "\${n_reads%.*}" -eq 0 ]; then
        echo "ERROR: ${meta.id} - filtlong 통과 read가 0개입니다 (길이/품질 조건을 확인하세요)." >&2
        exit 1
    fi
    """
}
