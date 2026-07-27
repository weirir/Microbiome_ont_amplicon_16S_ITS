#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * microbiome-ont-amplicon
 *
 * ONT MinION full-length amplicon 마이크로바이옴 파이프라인 (16S + ITS 동시 처리).
 *
 *   samplesheet.csv (sample_id, group, amplicon, fastq, exclude)
 *          |
 *   [NANOPLOT raw] -> [PORECHOP_ABI] -> [FILTLONG] -> [NANOPLOT filtered]
 *          |                                              (+ SEQKIT_STATS 단계별 요약)
 *          +------------------ 16S ------------------+------------- ITS -------------+
 *          |                                         |                               |
 *   [EMU_ABUNDANCE] (샘플별)                  [UNITE_TAXONOMY_MAP] [MINIMAP2_INDEX]  |
 *          |                                         |                               |
 *   [EMU_COMBINE]                             [MINIMAP2_ALIGN] (샘플별)              |
 *          |                                         |                               |
 *          |                                  [ASSIGN_TAXONOMY] (샘플별)             |
 *          |                                         |                               |
 *          |                                  [COMBINE_ITS_TABLE]                    |
 *          |                                         |                               |
 *   [RENAME_SAMPLES] <---- samplesheet ----> [RENAME_SAMPLES]                        |
 *          |                                         |                               |
 *   [VIZ_16S x6]                              [VIZ_ITS x6]                           |
 *          |                                         |                               |
 *          +------------> [VIZ_CROSS_KINGDOM] <------+                               |
 *          |                                                                          |
 *   [EMU_TO_PICRUST2] -> [PICRUST2]   (--run_picrust2 지정 시에만)
 *
 * 실행:
 *   nextflow run main.nf \
 *       --samplesheet assets/samplesheet.csv \
 *       --emu_db /path/to/emu_database \
 *       --unite_fasta /path/to/sh_general_release_dynamic.fasta \
 *       -profile conda -resume
 */

include { NANOPLOT as NANOPLOT_RAW      } from './modules/nanoplot'
include { NANOPLOT as NANOPLOT_FILTERED  } from './modules/nanoplot'
include { PORECHOP_ABI                     } from './modules/porechop_abi'
include { FILTLONG                          } from './modules/filtlong'
include { SEQKIT_STATS                       } from './modules/seqkit_stats'
include { EMU_ABUNDANCE                       } from './modules/emu_abundance'
include { EMU_COMBINE                          } from './modules/emu_combine'
include { UNITE_TAXONOMY_MAP                    } from './modules/unite_taxonomy_map'
include { MINIMAP2_INDEX                         } from './modules/minimap2_index'
include { MINIMAP2_ALIGN                          } from './modules/minimap2_align'
include { ASSIGN_TAXONOMY                          } from './modules/assign_taxonomy'
include { COMBINE_ITS_TABLE                         } from './modules/combine_its_table'
include { RENAME_SAMPLES as RENAME_16S               } from './modules/rename_samples'
include { RENAME_SAMPLES as RENAME_ITS                } from './modules/rename_samples'
include { VIZ_16S                                      } from './modules/viz_16s'
include { VIZ_ITS                                       } from './modules/viz_its'
include { VIZ_CROSS_KINGDOM                              } from './modules/viz_cross_kingdom'
include { EMU_TO_PICRUST2                                 } from './modules/emu_to_picrust2'
include { PICRUST2                                         } from './modules/picrust2'

// ---------------------------------------------------------------------------
// 파라미터 검증: 몇 시간짜리 job을 돌린 뒤에야 DB 경로가 틀렸다는 걸 알게 되는
// 상황을 막기 위해 실행 시작 시점에 바로 확인합니다.
// ---------------------------------------------------------------------------
def validateParams() {
    def errors = []
    if (!params.samplesheet) {
        errors << "--samplesheet <path> 가 필요합니다."
    }
    if (params.run_picrust2 && !params.emu_fasta_db) {
        errors << "--run_picrust2 를 쓰려면 --emu_fasta_db <path/species_taxid.fasta> 도 필요합니다."
    }
    if (errors) {
        error "파라미터 오류:\n" + errors.collect { "  - ${it}" }.join('\n')
    }
}

workflow {
    validateParams()

    // ---- samplesheet 로드 ----
    // exclude=true인 샘플도 여기서는 일단 읽어들여 QC/분류까지는 수행합니다.
    // 실제 제외는 RENAME_SAMPLES 단계에서 일어납니다 (제외 사유를 read count 등으로
    // 판단하는 경우가 많아서, 제외 샘플의 QC 결과도 남겨두는 편이 유용합니다).
    ch_input = Channel
        .fromPath(params.samplesheet, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            def sid = (row.sample_id ?: '').trim()
            def grp = (row.group ?: '').trim()
            def amp = (row.amplicon ?: '').trim()
            if (!sid) error "samplesheet: sample_id가 비어있는 행이 있습니다: ${row}"
            if (!grp) error "samplesheet: sample_id '${sid}'의 group이 비어있습니다."
            if (!(amp in ['16S', 'ITS'])) {
                error "samplesheet: sample_id '${sid}'의 amplicon은 '16S' 또는 'ITS'여야 합니다 (현재: '${amp}')."
            }
            def meta = [id: sid, group: grp, amplicon: amp]
            tuple(meta, file(row.fastq, checkIfExists: true))
        }

    // ---- 공통 QC / 전처리 ----
    NANOPLOT_RAW(ch_input.map { meta, reads -> tuple(meta, reads, 'raw') })
    PORECHOP_ABI(ch_input)
    FILTLONG(PORECHOP_ABI.out.trimmed)
    NANOPLOT_FILTERED(FILTLONG.out.filtered.map { meta, reads -> tuple(meta, reads, 'filtered') })

    // 단계별 read 통계 요약 (amplicon x stage 단위로 모아서 표 1장씩)
    ch_stats_input = ch_input.map           { meta, r -> tuple(meta.amplicon, 'raw',      r) }
        .mix(PORECHOP_ABI.out.trimmed.map   { meta, r -> tuple(meta.amplicon, 'porechop', r) })
        .mix(FILTLONG.out.filtered.map      { meta, r -> tuple(meta.amplicon, 'filtlong', r) })
        .groupTuple(by: [0, 1])
    SEQKIT_STATS(ch_stats_input)

    // ---- amplicon별 분기 ----
    ch_branched = FILTLONG.out.filtered.branch {
        s16: it[0].amplicon == '16S'
        its: it[0].amplicon == 'ITS'
    }

    ch_samplesheet = Channel.fromPath(params.samplesheet, checkIfExists: true).collect()

    // =========================== 16S: EMU ===============================
    ch_emu_renamed = Channel.empty()
    ch_emu_raw     = Channel.empty()

    if (params.emu_db) {
        ch_emu_db = Channel.fromPath(params.emu_db, checkIfExists: true).collect()
        EMU_ABUNDANCE(ch_branched.s16, ch_emu_db)

        // EMU는 샘플당 여러 tsv를 내는데, combine에는 전부 넘겨야 합니다.
        EMU_COMBINE(EMU_ABUNDANCE.out.abundance.map { meta, files -> files }.flatten().collect())

        RENAME_16S(EMU_COMBINE.out.combined.map { t -> tuple('16S', t) }, ch_samplesheet)

        ch_emu_raw     = EMU_COMBINE.out.combined
        ch_emu_renamed = RENAME_16S.out.renamed.map { amp, t -> t }

        // ---- 16S 시각화 (R 스크립트 6종) ----
        ch_r16 = Channel
            .fromPath("${projectDir}/bin/R/16S_0*.R", checkIfExists: true)
            .map { f -> tuple(f.baseName, f) }
        VIZ_16S(ch_r16, ch_emu_raw.collect(), ch_emu_renamed.collect())

        // ---- 기능 예측 (선택) ----
        if (params.run_picrust2) {
            ch_emu_fasta = Channel.fromPath(params.emu_fasta_db, checkIfExists: true).collect()
            EMU_TO_PICRUST2(ch_emu_renamed.collect(), ch_emu_fasta)
            PICRUST2(EMU_TO_PICRUST2.out.otu_table, EMU_TO_PICRUST2.out.rep_seqs)
        }
    } else {
        log.warn "--emu_db 가 지정되지 않아 16S(EMU) 분기를 건너뜁니다."
    }

    // =========================== ITS: minimap2 + UNITE ===============================
    ch_its_renamed = Channel.empty()

    if (params.unite_fasta) {
        ch_unite = Channel.fromPath(params.unite_fasta, checkIfExists: true).collect()

        UNITE_TAXONOMY_MAP(ch_unite)
        MINIMAP2_INDEX(ch_unite)

        MINIMAP2_ALIGN(ch_branched.its, MINIMAP2_INDEX.out.index.collect())
        ASSIGN_TAXONOMY(MINIMAP2_ALIGN.out.paf, UNITE_TAXONOMY_MAP.out.tax_map.collect())

        COMBINE_ITS_TABLE(ASSIGN_TAXONOMY.out.taxonomy.map { meta, t -> t }.collect())

        RENAME_ITS(COMBINE_ITS_TABLE.out.table.map { t -> tuple('ITS', t) }, ch_samplesheet)
        ch_its_renamed = RENAME_ITS.out.renamed.map { amp, t -> t }

        // ---- ITS 시각화 (R 스크립트 6종) ----
        ch_rits = Channel
            .fromPath("${projectDir}/bin/R/ITS_0*.R", checkIfExists: true)
            .map { f -> tuple(f.baseName, f) }
        VIZ_ITS(ch_rits, ch_its_renamed.collect())
    } else {
        log.warn "--unite_fasta 가 지정되지 않아 ITS(minimap2) 분기를 건너뜁니다."
    }

    // =========================== cross-kingdom (16S + ITS 둘 다 필요) ===============================
    if (params.emu_db && params.unite_fasta && params.run_cross_kingdom) {
        ch_ck_script = Channel.fromPath(
            "${projectDir}/bin/R/cross_kingdom_network_procrustes_plot_*.R",
            checkIfExists: true
        ).collect()
        VIZ_CROSS_KINGDOM(
            ch_ck_script,
            ch_emu_raw.collect(),
            ch_emu_renamed.collect(),
            ch_its_renamed.collect()
        )
    }
}
