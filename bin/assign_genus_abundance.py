#!/usr/bin/env python3
"""
assign_genus_abundance.py

minimap2 PAF + UNITE taxonomy map -> 샘플별 taxon 카운트 TSV.

원래 ITS 파이프라인(run_ITS_minimap2_pipeline_v2.sh)이 $PY_ASSIGN 으로 호출하던
스크립트인데 실물이 전달되지 않아 새로 작성했습니다.

배정 규칙 (long-read amplicon에서 통용되는 best-hit 방식):
  1. min_aln_len / min_mapq 로 alignment 필터링
  2. read별로 alignment score가 가장 높은 hit 1개만 채택
     - 우선순위: DP alignment score(AS tag) > matching bases > alignment block length
     - 동점이면 target 이름 사전순으로 결정 (실행마다 결과가 바뀌지 않도록)
  3. 채택된 hit의 taxonomy를 지정 level(기본 genus)로 집계
  4. taxonomy map에 없는 target은 'Unassigned'로 집계

PAF 포맷 (탭 구분, 0-based index):
   0 query name        1 query len     2 q start      3 q end     4 strand
   5 target name       6 target len    7 t start      8 t end
   9 residue matches  10 aln block len 11 mapping quality   12+ optional tags

출력 TSV (헤더 2컬럼):
  <level>\t<sample명>
  Aspergillus\t123
  ...
"""

import argparse
import sys
from collections import defaultdict

VALID_LEVELS = ["kingdom", "phylum", "class", "order", "family", "genus", "species"]

UNASSIGNED = "Unassigned"


def load_tax_map(path, level):
    """taxonomy map TSV -> {seq_id: taxon_at_level}"""
    mapping = {}
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        if header[0] != "seq_id":
            sys.exit(
                f"ERROR: taxonomy map의 첫 컬럼이 'seq_id'가 아닙니다: {header[0]}. "
                "build_unite_taxonomy_map.py로 생성한 파일인지 확인하세요."
            )
        try:
            level_idx = header.index(level)
        except ValueError:
            sys.exit(
                f"ERROR: taxonomy map에 '{level}' 컬럼이 없습니다. "
                f"사용 가능한 컬럼: {', '.join(header[1:])}"
            )

        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= level_idx:
                continue
            mapping[parts[0]] = parts[level_idx] or UNASSIGNED

    if not mapping:
        sys.exit(f"ERROR: taxonomy map이 비어있습니다: {path}")
    return mapping


def parse_as_tag(fields):
    """PAF optional tag에서 AS:i:<score> 를 찾아 반환. 없으면 None."""
    for tag in fields[12:]:
        if tag.startswith("AS:i:"):
            try:
                return int(tag[5:])
            except ValueError:
                return None
    return None


def main():
    parser = argparse.ArgumentParser(
        description="minimap2 PAF -> 샘플별 taxon abundance TSV (read별 best-hit 방식)"
    )
    parser.add_argument("--paf", required=True, help="minimap2 PAF 파일")
    parser.add_argument("--tax_map", required=True, help="build_unite_taxonomy_map.py 출력 TSV")
    parser.add_argument("--sample", required=True, help="샘플명 (출력 헤더의 컬럼명이 됨)")
    parser.add_argument("--output", required=True, help="출력 TSV 경로")
    parser.add_argument("--level", default="genus", choices=VALID_LEVELS,
                        help="집계할 분류 수준 (기본: genus)")
    parser.add_argument("--min_aln_len", type=int, default=200,
                        help="최소 alignment block 길이 (기본: 200)")
    parser.add_argument("--min_mapq", type=int, default=0,
                        help="최소 mapping quality (기본: 0)")
    parser.add_argument("--min_identity", type=float, default=0.0,
                        help="최소 identity 비율 = residue matches / aln block len (0~1, 기본: 0 = 미적용)")
    args = parser.parse_args()

    tax_map = load_tax_map(args.tax_map, args.level)

    # read별 최고 점수 hit 추적: query -> (score_tuple, target)
    best = {}

    n_lines = 0
    n_malformed = 0
    n_filtered_len = 0
    n_filtered_mapq = 0
    n_filtered_ident = 0

    with open(args.paf) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            n_lines += 1
            fields = line.split("\t")
            if len(fields) < 12:
                n_malformed += 1
                continue

            query = fields[0]
            target = fields[5]
            try:
                matches = int(fields[9])
                aln_len = int(fields[10])
                mapq = int(fields[11])
            except ValueError:
                n_malformed += 1
                continue

            if aln_len < args.min_aln_len:
                n_filtered_len += 1
                continue
            if mapq < args.min_mapq:
                n_filtered_mapq += 1
                continue
            if args.min_identity > 0:
                identity = matches / aln_len if aln_len else 0.0
                if identity < args.min_identity:
                    n_filtered_ident += 1
                    continue

            as_score = parse_as_tag(fields)
            # 정렬 우선순위. target 이름은 동점 시 결정론적 선택을 위해 뒤집어 비교
            # (튜플 비교에서 큰 쪽이 이기므로, 사전순 앞선 이름이 이기도록 음수화 대신
            #  아래 비교에서 별도 처리)
            score = (
                as_score if as_score is not None else -1,
                matches,
                aln_len,
            )

            prev = best.get(query)
            if prev is None:
                best[query] = (score, target)
            else:
                prev_score, prev_target = prev
                if score > prev_score:
                    best[query] = (score, target)
                elif score == prev_score and target < prev_target:
                    # 완전 동점이면 이름 사전순으로 고정 -> 재현성 확보
                    best[query] = (score, target)

    counts = defaultdict(int)
    n_unassigned_target = 0
    for _query, (_score, target) in best.items():
        taxon = tax_map.get(target)
        if taxon is None:
            taxon = UNASSIGNED
            n_unassigned_target += 1
        counts[taxon] += 1

    with open(args.output, "w") as out:
        out.write(f"{args.level}\t{args.sample}\n")
        for taxon in sorted(counts):
            out.write(f"{taxon}\t{counts[taxon]}\n")

    total_assigned = sum(counts.values())
    print(f"샘플:                 {args.sample}")
    print(f"PAF 라인 수:          {n_lines}")
    print(f"  형식 오류로 스킵:    {n_malformed}")
    print(f"  aln_len 미달 스킵:   {n_filtered_len}")
    print(f"  mapq 미달 스킵:      {n_filtered_mapq}")
    print(f"  identity 미달 스킵:  {n_filtered_ident}")
    print(f"best-hit read 수:     {len(best)}")
    print(f"  taxonomy map 미매칭: {n_unassigned_target}")
    print(f"집계된 {args.level} 수:  {len(counts)}")
    print(f"총 배정 read 수:      {total_assigned}")
    print(f"출력: {args.output}")


if __name__ == "__main__":
    main()
