process EMU_COMBINE {
    tag { 'emu_combine' }
    label 'process_low'
    publishDir { "${params.outdir}/16S/04_emu" }, mode: 'copy'

    conda 'bioconda::emu=3.5.1'
    container 'quay.io/biocontainers/emu:3.5.1--hdfd78af_0'

    input:
    path abundance_files, stageAs: "emu_results/*"

    output:
    path "emu-combined-${params.emu_combine_rank}-counts.tsv", emit: combined

    script:
    """
    set -euo pipefail
    emu combine-outputs emu_results ${params.emu_combine_rank} --counts
    # emu가 emu_results/ 안에 결과를 만들므로 밖으로 꺼냅니다.
    mv emu_results/emu-combined-${params.emu_combine_rank}-counts.tsv .
    """
}
