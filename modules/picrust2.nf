process PICRUST2 {
    tag { 'picrust2' }
    label 'process_high'
    publishDir { "${params.outdir}/16S/10_picrust2" }, mode: 'copy'

    conda 'bioconda::picrust2=2.5.3'
    container 'quay.io/biocontainers/picrust2:2.5.3--pyhdfd78af_0'

    input:
    path otu_table
    path rep_seqs

    output:
    path "picrust2_out/**", emit: results

    script:
    // 신규 추가 단계입니다. 원본에는 emu_to_picrust2.py로 입력 파일을 만드는 데까지만
    // 있고 ("Now you can run picrust2_pipeline.py!"), 정작 PICRUSt2 실행은
    // 파이프라인 밖에서 수동으로 하셨던 것으로 보입니다. 그 마지막 연결고리를 넣었습니다.
    """
    set -euo pipefail
    picrust2_pipeline.py \\
        -s ${rep_seqs} \\
        -i ${otu_table} \\
        -o picrust2_out \\
        -p ${task.cpus} \\
        --stratified \\
        --verbose
    """
}
