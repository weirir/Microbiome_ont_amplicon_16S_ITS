process VIZ_16S {
    tag { "16S/${script_name}" }
    label 'process_low'
    publishDir { "${params.outdir}/16S/09_figures" }, mode: 'copy'

    conda "${projectDir}/assets/env_r_viz.yml"

    input:
    tuple val(script_name), path(r_script)
    path emu_raw
    path emu_renamed

    output:
    path "figures/**", emit: figures, optional: true
    path "*.log",      emit: log

    script:
    // 원본 R 스크립트는 bin/R/ 아래에 손대지 않고 그대로 두고, 실행 직전에
    // 경로 정의 라인만 치환한 사본을 만들어 돌립니다 (bin/patch_r_paths.py).
    // 01~04는 renamed 테이블만 쓰고, 05/06은 raw + renamed 둘 다 씁니다.
    """
    set -euo pipefail
    mkdir -p figures

    python3 ${projectDir}/bin/patch_r_paths.py \\
        --script ${r_script} \\
        --output patched_${script_name}.R \\
        --set EMU_PATH=./${emu_renamed} \\
        --set EMU_RENAMED=./${emu_renamed} \\
        --set EMU_RAW=./${emu_raw} \\
        --set OUTPUT_DIR=./figures \\
        | tee ${script_name}_patch.log

    Rscript patched_${script_name}.R > ${script_name}_run.log 2>&1
    """
}
