#!/usr/bin/env python3
"""
emu_to_picrust2.py

EMU combined table -> PICRUSt2 입력 2종 (OTU table + representative sequences FASTA).

■ 원본(emu_to_picrust2_v2.py)에서 바꾼 점
원본은 84행짜리 PAIR_MAP과 EXCL_PAIRS / FORCE_DIS_16S 집합을 스크립트 안에
하드코딩해서, 그 안에서 직접 샘플명을 Normal_B*/Diseased_B*로 바꾸고 6쌍을
제외했습니다. 이 파이프라인에서는 그 rename/제외 작업을 앞 단계(rename_samples.py,
samplesheet 기반)에서 이미 끝내므로, 여기서는 **이미 renamed된 테이블을 그대로
입력받아** 서열 추출과 포맷 변환만 담당합니다.

  - PAIR_MAP / EXCL_PAIRS / FORCE_DIS_16S 하드코딩 제거
    -> 샘플 구성이 바뀌어도 이 스크립트는 수정할 필요가 없습니다.
  - 샘플명 표준화/정렬은 rename_samples.py가 이미 수행 (Normal_B* -> Diseased_B* 순)
  - 서열 매칭 로직(EMU species_taxid.fasta에서 종명으로 서열 찾기)은 원본 유지

■ 원본 로직 중 유지한 것
  - EMU FASTA 헤더에서 '_'를 공백으로 바꿔 종명과 부분 문자열 매칭
  - 매칭된 첫 서열 1개만 대표 서열로 채택
  - OTU_ID = 종명의 공백을 '_'로 치환
  - 동일 OTU_ID 중복 시 합산
"""

import argparse
import sys

import pandas as pd
from Bio import SeqIO

EMU_TAX_COLS = {"species", "genus", "family", "order", "class", "phylum",
                "superkingdom", "tax_id", "lineage", "subspecies",
                "species subgroup", "species group"}


def main():
    parser = argparse.ArgumentParser(
        description="EMU combined table -> PICRUSt2 OTU table + rep seqs FASTA"
    )
    parser.add_argument("--emu_table", required=True,
                        help="EMU combined counts TSV (rename_samples.py를 거친 것 권장)")
    parser.add_argument("--emu_fasta_db", required=True,
                        help="EMU DB의 species_taxid.fasta")
    parser.add_argument("--out_otu_table", required=True, help="출력 OTU table TSV")
    parser.add_argument("--out_fasta", required=True, help="출력 대표 서열 FASTA")
    args = parser.parse_args()

    print(f"1. EMU combined table 읽는 중:\n   {args.emu_table}")
    df = pd.read_csv(args.emu_table, sep="\t")

    if "species" not in df.columns:
        sys.exit(
            "ERROR: EMU 테이블에 'species' 컬럼이 없습니다. "
            "emu combine-outputs를 species 수준으로 실행했는지 확인하세요."
        )

    target_species = set(df["species"].dropna().tolist())
    print(f"   -> 고유 species {len(target_species)}개")

    print(f"\n2. EMU FASTA DB에서 서열 찾는 중:\n   {args.emu_fasta_db}")
    extracted_records = []
    found_species = set()
    fasta_taxid_map = {}

    for record in SeqIO.parse(args.emu_fasta_db, "fasta"):
        header_text = record.description.replace("_", " ")
        for sp in target_species:
            if sp not in found_species and sp in header_text:
                otu_id = sp.replace(" ", "_")
                fasta_taxid_map[sp] = otu_id
                record.id = otu_id
                record.description = ""
                extracted_records.append(record)
                found_species.add(sp)
                break

    print(f"   -> 매칭된 서열 {len(extracted_records)}개")
    if not extracted_records:
        sys.exit("ERROR: 매칭된 서열이 하나도 없습니다. EMU DB FASTA 경로를 확인하세요.")

    print("\n3. PICRUSt2용 OTU table 생성 중...")
    df_filtered = df[df["species"].isin(found_species)].copy()
    df_filtered["OTU_ID"] = df_filtered["species"].map(fasta_taxid_map)

    # 샘플 컬럼 = taxonomy 컬럼과 OTU_ID를 제외한 나머지 전부.
    # (원본은 'barcode' 문자열 포함 여부나 rename_16s 키로 골랐는데, 앞 단계에서
    #  이미 필요한 샘플만 남겨두므로 여기서는 taxonomy 컬럼만 빼면 됩니다.)
    sample_cols = [c for c in df_filtered.columns
                   if c not in EMU_TAX_COLS and c != "OTU_ID"]

    if not sample_cols:
        sys.exit("ERROR: 샘플 컬럼을 찾지 못했습니다.")
    print(f"   샘플 수: {len(sample_cols)}")

    picrust_df = df_filtered[["OTU_ID"] + sample_cols].copy()
    picrust_df = picrust_df.fillna(0)
    picrust_df = picrust_df.groupby("OTU_ID", as_index=False).sum(numeric_only=True)

    picrust_df.to_csv(args.out_otu_table, sep="\t", index=False)
    SeqIO.write(extracted_records, args.out_fasta, "fasta")

    print("\n[완료]")
    print(f"- OTU table: {args.out_otu_table} (행 {len(picrust_df)}개)")
    print(f"- FASTA:     {args.out_fasta} (서열 {len(extracted_records)}개)")


if __name__ == "__main__":
    main()
