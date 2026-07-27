# Microbiome_ont_amplicon_16S_ITS

ONT MinION **full-length amplicon 마이크로바이옴 파이프라인** (16S + ITS 동시 처리).

16S는 EMU로, ITS는 minimap2+UNITE로 분류한 뒤, 두 결과를 같은 샘플명 체계로 맞춰
각각의 시각화와 cross-kingdom(세균-진균) 상관/Procrustes 분석까지 이어집니다.

```
samplesheet.csv (sample_id, group, amplicon, fastq, exclude)
        |
 [NANOPLOT raw] → [PORECHOP_ABI] → [FILTLONG] → [NANOPLOT filtered]
        |                                    (+ SEQKIT_STATS 단계별 read 통계)
        +─────── 16S ────────+──────── ITS ────────+
        |                    |                     |
  [EMU_ABUNDANCE]     [UNITE_TAXONOMY_MAP]  [MINIMAP2_INDEX]
        |                    |                     |
  [EMU_COMBINE]        [MINIMAP2_ALIGN] → [ASSIGN_TAXONOMY] → [COMBINE_ITS_TABLE]
        |                    |
  [RENAME_SAMPLES] ←─ samplesheet ─→ [RENAME_SAMPLES]
        |                    |
   [VIZ_16S ×6]         [VIZ_ITS ×6]
        |                    |
        +──→ [VIZ_CROSS_KINGDOM] ←──+
        |
 [EMU_TO_PICRUST2] → [PICRUST2]   (--run_picrust2 지정 시에만)
```

## 처음 실행 전

```bash
chmod +x setup.sh run_pipeline.sh
./setup.sh
```

Java(17+)/Nextflow 설치 여부를 확인하고, 없으면 설치합니다. 분석 도구(EMU, minimap2,
Porechop_ABI, R 패키지 등)는 `-profile conda`로 실행할 때 Nextflow가 자동으로 설치합니다.

## 실행

`run_pipeline.sh` 상단의 경로 변수를 확인/수정한 뒤:

```bash
./run_pipeline.sh
```

또는 직접:

```bash
nextflow run main.nf \
    --samplesheet assets/samplesheet.csv \
    --emu_db /path/to/emu_database \
    --unite_fasta /path/to/sh_general_release_dynamic.fasta \
    -profile conda -resume
```

`--emu_db`를 생략하면 16S 분기를, `--unite_fasta`를 생략하면 ITS 분기를 건너뜁니다.
PICRUSt2는 `--run_picrust2 --emu_fasta_db /path/to/species_taxid.fasta`로 켤 수 있습니다.

## samplesheet.csv

```csv
sample_id,group,amplicon,fastq,exclude
Normal_16S_PF_barcode01,Normal,16S,/data/16S/barcode01.fastq,
Diseased_16S_PF_barcode09,Diseased,16S,/data/16S/barcode09.fastq,true
Normal_ITS_PF_barcode01,Normal,ITS,/data/ITS/barcode01.fastq,
```

- `sample_id`: 16S/ITS에서 같은 개체는 같은 순서로 정렬되도록 일관된 규칙을 쓰세요
  (cross-kingdom 분석에서 짝을 맞추는 기준이 됩니다).
- `group`: 표준 샘플명(`Normal_B1..`)의 접두어가 됩니다.
- `amplicon`: `16S` 또는 `ITS`.
- `exclude`: `true`면 최종 abundance 테이블/시각화에서 제외됩니다.
