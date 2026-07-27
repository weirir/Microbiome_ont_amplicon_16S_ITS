#!/usr/bin/env python3
"""
combine_taxonomy_tables.py

샘플별 taxonomy 카운트 TSV 여러 개 -> 하나의 taxon x sample abundance 행렬.

원래 run_ITS_minimap2_pipeline_v2.sh 의 STAGE 5에 python heredoc으로 인라인되어
있던 로직을, 재사용/테스트가 가능하도록 별도 스크립트로 분리했습니다.
로직 자체는 원본과 동일합니다 (모든 샘플의 taxon을 합집합으로 모으고, 없는 값은 0).
"""

import argparse
import os
import sys


def main():
    parser = argparse.ArgumentParser(
        description="샘플별 taxonomy TSV들을 하나의 abundance 행렬로 통합"
    )
    parser.add_argument("--inputs", nargs="+", required=True,
                        help="샘플별 taxonomy TSV 파일들")
    parser.add_argument("--output", required=True, help="출력 TSV 경로")
    parser.add_argument("--level", default="genus",
                        help="분류 수준 (출력 첫 컬럼 이름, 기본: genus)")
    args = parser.parse_args()

    files = sorted(args.inputs)
    if not files:
        sys.exit("ERROR: 입력 파일이 없습니다.")

    sample_data = {}
    all_taxa = set()

    for path in files:
        base = os.path.basename(path)
        # <sample>_<level>.tsv -> <sample>
        sample = base
        for suffix in (f"_{args.level}.tsv", ".tsv"):
            if sample.endswith(suffix):
                sample = sample[: -len(suffix)]
                break

        counts = {}
        with open(path) as fh:
            fh.readline()  # 헤더 스킵
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 2:
                    continue
                taxon, cnt = parts[0], parts[1]
                try:
                    cnt = int(cnt)
                except ValueError:
                    continue
                counts[taxon] = cnt
                all_taxa.add(taxon)

        if sample in sample_data:
            sys.exit(f"ERROR: 샘플명이 중복됩니다: {sample}")
        sample_data[sample] = counts

    samples = sorted(sample_data)
    taxa = sorted(all_taxa)

    with open(args.output, "w") as out:
        out.write(args.level + "\t" + "\t".join(samples) + "\n")
        for taxon in taxa:
            row = [taxon] + [str(sample_data[s].get(taxon, 0)) for s in samples]
            out.write("\t".join(row) + "\n")

    print(f"샘플 수: {len(samples)}")
    print(f"{args.level} 수: {len(taxa)}")
    print(f"출력:    {args.output}")

    if not taxa:
        sys.exit("ERROR: 통합 결과에 taxon이 하나도 없습니다.")


if __name__ == "__main__":
    main()
