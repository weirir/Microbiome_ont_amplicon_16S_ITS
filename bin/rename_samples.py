#!/usr/bin/env python3
"""
rename_samples.py

abundance 테이블의 샘플 컬럼명을 samplesheet 기준 표준명(Normal_B1.. / Diseased_B1..)으로
바꾸고, exclude로 표시된 샘플 컬럼을 제거합니다.

■ 왜 이 스크립트가 필요한가
R 시각화 스크립트 13개는 전부 샘플 컬럼명이 'Normal_' / 'Diseased_' 로 시작한다고
가정하고 그룹을 나눕니다 (`grepl("^Normal_", sample)`).
그런데 원본 분석에서 이 이름을 만들던 rename_samples_v3.py 는 전달받지 못했고,
emu_to_picrust2_v2.py 안에 84행짜리 PAIR_MAP이 하드코딩된 사본만 남아 있었습니다.

하드코딩된 매핑은 (1) 샘플이 바뀌면 스크립트를 고쳐야 하고 (2) 16S/ITS/PICRUSt2가
각자 사본을 들고 있어 서로 어긋날 수 있습니다. 그래서 매핑의 근거를 samplesheet
한 곳으로 옮겼습니다. samplesheet의 group / exclude 컬럼만 고치면 모든 하위 단계
(16S, ITS, cross-kingdom, PICRUSt2)의 이름이 한 번에 같이 바뀝니다.

■ 이름 규칙 (원본 emu_to_picrust2_v2.py 로직과 동일하게 재현)
  - exclude=true 인 샘플은 먼저 제거
  - 그룹별로 원본 sample_id 사전순 정렬
  - 순서대로 Normal_B1, Normal_B2, ... / Diseased_B1, Diseased_B2, ...
  - 출력 컬럼 순서: Normal_B* 먼저, 그다음 Diseased_B* (둘 다 번호 오름차순)

■ 입출력
  입력  : abundance TSV (첫 컬럼 = taxon 또는 EMU taxonomy 컬럼들, 나머지 = 샘플)
  출력  : 같은 형식이되 샘플 컬럼만 renamed/필터링된 TSV
  부산물: 매핑 내역 TSV (원본명 -> 표준명), 재현성 확인용
"""

import argparse
import csv
import sys

# EMU combined table은 앞쪽에 taxonomy 컬럼들이 붙어있습니다. 이 컬럼들은
# 샘플이 아니므로 이름을 바꾸지 않고 그대로 통과시킵니다.
EMU_TAX_COLS = ["species", "genus", "family", "order", "class", "phylum", "superkingdom",
                "tax_id", "lineage", "subspecies", "species subgroup", "species group"]


def read_samplesheet(path, amplicon):
    """samplesheet.csv -> [(sample_id, group)] (해당 amplicon, exclude 제외)"""
    rows = []
    seen = set()
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        required = {"sample_id", "group", "amplicon"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            sys.exit(f"ERROR: samplesheet에 필수 컬럼이 없습니다: {sorted(missing)}")

        for row in reader:
            if (row.get("amplicon") or "").strip() != amplicon:
                continue
            sample_id = (row.get("sample_id") or "").strip()
            group = (row.get("group") or "").strip()
            exclude = (row.get("exclude") or "").strip().lower()

            if not sample_id:
                continue
            if exclude in ("true", "yes", "1", "y"):
                continue
            if not group:
                sys.exit(f"ERROR: sample_id '{sample_id}'에 group이 비어있습니다.")
            if sample_id in seen:
                sys.exit(f"ERROR: samplesheet에 sample_id가 중복됩니다: {sample_id}")
            seen.add(sample_id)
            rows.append((sample_id, group))

    if not rows:
        sys.exit(f"ERROR: samplesheet에서 amplicon='{amplicon}'인 (제외되지 않은) 샘플을 찾지 못했습니다.")
    return rows


def build_rename_map(rows, group_order):
    """[(sample_id, group)] -> ({원본명: 표준명}, [표준명 출력순서])"""
    rename = {}
    ordered_new = []

    groups_present = sorted({g for _, g in rows})
    # group_order에 명시된 그룹을 먼저, 나머지는 사전순으로 뒤에 붙임
    ordering = [g for g in group_order if g in groups_present]
    ordering += [g for g in groups_present if g not in ordering]

    for group in ordering:
        members = sorted([s for s, g in rows if g == group])
        for idx, sample_id in enumerate(members, 1):
            new_name = f"{group}_B{idx}"
            rename[sample_id] = new_name
            ordered_new.append(new_name)

    return rename, ordered_new


def main():
    parser = argparse.ArgumentParser(
        description="abundance 테이블의 샘플 컬럼을 samplesheet 기준으로 rename/필터링"
    )
    parser.add_argument("--table", required=True, help="입력 abundance TSV")
    parser.add_argument("--samplesheet", required=True, help="samplesheet.csv")
    parser.add_argument("--amplicon", required=True, help="처리할 amplicon (예: 16S 또는 ITS)")
    parser.add_argument("--output", required=True, help="출력 TSV")
    parser.add_argument("--mapping_out", help="매핑 내역 TSV 출력 경로 (선택)")
    parser.add_argument("--group_order", default="Normal,Diseased",
                        help="출력 컬럼 그룹 순서 (쉼표 구분, 기본: Normal,Diseased)")
    args = parser.parse_args()

    group_order = [g.strip() for g in args.group_order.split(",") if g.strip()]
    rows = read_samplesheet(args.samplesheet, args.amplicon)
    rename, ordered_new = build_rename_map(rows, group_order)

    with open(args.table) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        data_lines = fh.readlines()

    tax_cols = [c for c in header if c in EMU_TAX_COLS]
    # EMU 테이블이 아니면 첫 컬럼이 taxon 이름 컬럼입니다.
    if not tax_cols:
        tax_cols = [header[0]]

    table_samples = [c for c in header if c not in tax_cols]

    matched = [c for c in table_samples if c in rename]
    unmatched_in_table = [c for c in table_samples if c not in rename]
    missing_from_table = [s for s in rename if s not in table_samples]

    print(f"amplicon:                {args.amplicon}")
    print(f"테이블 샘플 컬럼 수:      {len(table_samples)}")
    print(f"samplesheet 유효 샘플 수: {len(rename)}")
    print(f"매칭된 샘플 수:           {len(matched)}")

    if unmatched_in_table:
        print(f"[정보] samplesheet에 없거나 exclude된 컬럼 {len(unmatched_in_table)}개는 제거됩니다:")
        for c in unmatched_in_table[:10]:
            print(f"   - {c}")
        if len(unmatched_in_table) > 10:
            print(f"   ... 외 {len(unmatched_in_table) - 10}개")

    if missing_from_table:
        print(f"[경고] samplesheet에는 있으나 테이블에 없는 샘플 {len(missing_from_table)}개:")
        for s in sorted(missing_from_table)[:10]:
            print(f"   - {s}")
        if len(missing_from_table) > 10:
            print(f"   ... 외 {len(missing_from_table) - 10}개")

    if not matched:
        sys.exit(
            "ERROR: 매칭된 샘플이 하나도 없습니다.\n"
            "  samplesheet의 sample_id가 abundance 테이블의 컬럼명과 정확히 같아야 합니다.\n"
            f"  테이블 컬럼 예시: {table_samples[:5]}\n"
            f"  samplesheet 예시: {sorted(rename)[:5]}"
        )

    # 출력 컬럼 순서 = 표준명 순서(Normal_B1.. -> Diseased_B1..) 중 실제 매칭된 것만
    inv = {rename[s]: s for s in matched}
    out_new_names = [n for n in ordered_new if n in inv]
    out_orig_names = [inv[n] for n in out_new_names]

    orig_index = {c: i for i, c in enumerate(header)}
    tax_idx = [orig_index[c] for c in tax_cols]
    samp_idx = [orig_index[c] for c in out_orig_names]

    with open(args.output, "w") as out:
        out.write("\t".join(tax_cols + out_new_names) + "\n")
        for line in data_lines:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < len(header):
                parts += [""] * (len(header) - len(parts))
            vals = [parts[i] for i in tax_idx] + [parts[i] or "0" for i in samp_idx]
            out.write("\t".join(vals) + "\n")

    if args.mapping_out:
        with open(args.mapping_out, "w") as mf:
            mf.write("original_sample\tstandard_name\tgroup\n")
            group_of = dict(rows)
            for new_name in out_new_names:
                orig = inv[new_name]
                mf.write(f"{orig}\t{new_name}\t{group_of[orig]}\n")
        print(f"매핑 내역: {args.mapping_out}")

    n_by_group = {}
    for n in out_new_names:
        g = n.rsplit("_B", 1)[0]
        n_by_group[g] = n_by_group.get(g, 0) + 1
    print("최종 그룹별 샘플 수: " + ", ".join(f"{g}={c}" for g, c in sorted(n_by_group.items())))
    print(f"출력: {args.output}")


if __name__ == "__main__":
    main()
