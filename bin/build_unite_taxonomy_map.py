#!/usr/bin/env python3
"""
build_unite_taxonomy_map.py

UNITE general release FASTA의 헤더를 파싱해서 taxonomy lookup 테이블(TSV)을 만듭니다.

원래 ITS 파이프라인(run_ITS_minimap2_pipeline_v2.sh)이 $PY_BUILD_MAP 으로 호출하던
스크립트인데 실물이 전달되지 않아, UNITE 공식 헤더 규격에 맞춰 새로 작성했습니다.

UNITE 'sh_general_release_dynamic_*.fasta' 헤더 형식:
  >Symbiotaphrina_buchneri|DQ248313|SH1641879.08FU|reps|k__Fungi;p__Ascomycota;c__Xylonomycetes;o__Symbiotaphrinales;f__Symbiotaphrinaceae;g__Symbiotaphrina;s__Symbiotaphrina_buchneri

  필드1: 종명
  필드2: INSDC accession
  필드3: SH accession
  필드4: reps / refs
  필드5: k__;p__;c__;o__;f__;g__;s__ 세미콜론 구분 lineage

중요: minimap2 PAF의 6번째 컬럼(target name)은 헤더에서 첫 공백 전까지입니다.
UNITE 헤더에는 공백이 없으므로 '헤더 전체 문자열'이 그대로 target name이 됩니다.
따라서 이 맵의 key는 반드시 헤더 전체(파이프 포함)여야 assign_genus_abundance.py가
PAF와 조인할 수 있습니다.

출력 TSV 컬럼:
  seq_id  kingdom  phylum  class  order  family  genus  species
"""

import argparse
import gzip
import sys

RANK_PREFIXES = [
    ("kingdom", "k__"),
    ("phylum", "p__"),
    ("class", "c__"),
    ("order", "o__"),
    ("family", "f__"),
    ("genus", "g__"),
    ("species", "s__"),
]

RANKS = [name for name, _ in RANK_PREFIXES]

# UNITE에서 '미동정'을 나타내는 표기들. 이런 값은 Unassigned로 정규화합니다.
UNKNOWN_TOKENS = {
    "",
    "unidentified",
    "unknown",
    "incertae_sedis",
    "incertae sedis",
    "unclassified",
    "uncultured",
}


def open_maybe_gzip(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def parse_lineage(lineage_field):
    """'k__Fungi;p__Ascomycota;...' -> {'kingdom': 'Fungi', 'phylum': 'Ascomycota', ...}"""
    found = {}
    for token in lineage_field.split(";"):
        token = token.strip()
        for rank, prefix in RANK_PREFIXES:
            if token.startswith(prefix):
                value = token[len(prefix):].strip()
                if value.lower() in UNKNOWN_TOKENS:
                    value = "Unassigned"
                found[rank] = value
                break
    return found


def parse_header(header):
    """
    헤더 한 줄(> 제외)을 파싱해서 (seq_id, {rank: value}) 반환.
    파싱 실패 시 (seq_id, None).
    """
    seq_id = header.split()[0] if header.split() else header

    parts = header.split("|")
    lineage_field = None
    # 보통 5번째 필드지만, 릴리스에 따라 필드 수가 다를 수 있으므로
    # 'k__'를 포함한 필드를 찾는 방식이 더 안전합니다.
    for part in parts:
        if "k__" in part:
            lineage_field = part
            break

    if lineage_field is None:
        return seq_id, None

    ranks = parse_lineage(lineage_field)
    if not ranks:
        return seq_id, None

    # 빠진 rank는 Unassigned로 채웁니다.
    for rank in RANKS:
        ranks.setdefault(rank, "Unassigned")

    return seq_id, ranks


def main():
    parser = argparse.ArgumentParser(
        description="UNITE FASTA 헤더 -> taxonomy lookup TSV"
    )
    parser.add_argument("--fasta", required=True, help="UNITE general release FASTA (.fasta 또는 .fasta.gz)")
    parser.add_argument("--output", required=True, help="출력 TSV 경로")
    args = parser.parse_args()

    n_total = 0
    n_parsed = 0
    n_failed = 0
    failed_examples = []

    try:
        fh_in = open_maybe_gzip(args.fasta)
    except OSError as exc:
        sys.exit(f"ERROR: FASTA를 열 수 없습니다: {args.fasta} ({exc})")

    with fh_in, open(args.output, "w") as out:
        out.write("seq_id\t" + "\t".join(RANKS) + "\n")

        for line in fh_in:
            if not line.startswith(">"):
                continue
            n_total += 1
            header = line[1:].rstrip("\n").rstrip("\r")

            seq_id, ranks = parse_header(header)
            if ranks is None:
                n_failed += 1
                if len(failed_examples) < 5:
                    failed_examples.append(header[:120])
                continue

            out.write(seq_id + "\t" + "\t".join(ranks[r] for r in RANKS) + "\n")
            n_parsed += 1

    print(f"총 헤더 수:     {n_total}")
    print(f"파싱 성공:      {n_parsed}")
    print(f"파싱 실패:      {n_failed}")
    if failed_examples:
        print("파싱 실패 예시:")
        for ex in failed_examples:
            print(f"  {ex}")

    if n_parsed == 0:
        sys.exit(
            "ERROR: 파싱된 헤더가 하나도 없습니다. "
            "UNITE general release FASTA가 맞는지 확인하세요 "
            "(헤더에 'k__' lineage가 포함되어 있어야 합니다)."
        )

    print(f"출력 완료: {args.output}")


if __name__ == "__main__":
    main()
