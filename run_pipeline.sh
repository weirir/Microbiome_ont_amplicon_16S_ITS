#!/usr/bin/env bash
# 붙여넣기 중 줄바꿈/백슬래시가 깨지는 문제를 피하기 위해 명령을 파일로 만들어뒀습니다.
# 아래 경로 변수만 실제 값으로 고친 뒤 ./run_pipeline.sh 로 실행하세요.
set -euo pipefail

# ── 필수 ───────────────────────────────────────────────────────────
SAMPLESHEET="assets/samplesheet.csv"

# ── 16S 분기 (EMU). 비워두면 16S 단계를 통째로 건너뜁니다 ──────────
EMU_DB="/path/to/emu_database"

# ── ITS 분기 (minimap2 + UNITE). 비워두면 ITS 단계를 건너뜁니다 ────
UNITE_FASTA="/path/to/sh_general_release_dynamic.fasta"

# ── 선택: PICRUSt2 기능 예측 ───────────────────────────────────────
# 쓰려면 RUN_PICRUST2=true 로 바꾸고 EMU_FASTA_DB 경로를 채우세요.
RUN_PICRUST2=false
EMU_FASTA_DB="/path/to/emu_database/species_taxid.fasta"

OUTDIR="results"

ARGS=(
    run main.nf
    --samplesheet "${SAMPLESHEET}"
    --outdir "${OUTDIR}"
    -profile conda
    -resume
)

[ -n "${EMU_DB}" ]      && ARGS+=(--emu_db "${EMU_DB}")
[ -n "${UNITE_FASTA}" ] && ARGS+=(--unite_fasta "${UNITE_FASTA}")

if [ "${RUN_PICRUST2}" = "true" ]; then
    ARGS+=(--run_picrust2 --emu_fasta_db "${EMU_FASTA_DB}")
fi

nextflow "${ARGS[@]}"
