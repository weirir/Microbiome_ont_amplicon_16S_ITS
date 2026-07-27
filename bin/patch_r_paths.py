#!/usr/bin/env python3
"""
patch_r_paths.py

R 시각화 스크립트 상단의 하드코딩된 절대 경로 정의만 교체합니다.
분석 로직(그림 그리는 부분)은 한 줄도 건드리지 않습니다.

■ 왜 이렇게 하는가
전달받은 R 스크립트 13개는 전부 상단에
    BASE       <- "/media/cbnu/.../Pig_microbiome"
    EMU_PATH   <- file.path(BASE, "sample_rename_output/...")
    OUTPUT_DIR <- file.path(BASE, "...")
형태로 경로가 박혀 있습니다. Nextflow는 각 process를 격리된 work 디렉토리에서
실행하고 입력 파일을 그 안에 staging하므로, 이 절대 경로들을 그대로 두면 동작하지
않습니다.

R 스크립트를 아예 인자 받도록 고쳐 쓸 수도 있지만, 그러면 원본이 훼손되어
"원래 쓰던 스크립트 그대로"라는 목적에서 멀어지고, 13개를 각각 손봐야 해서
실수 여지도 커집니다. 그래서 원본은 bin/R/ 아래 그대로 두고, 실행 직전에
경로 정의 라인만 기계적으로 치환한 사본을 work 디렉토리에 만드는 방식을 택했습니다.
어떤 줄이 어떻게 바뀌었는지 stdout에 남기므로 추적도 됩니다.

치환 대상 변수: BASE, EMU_PATH, EMU_RAW, EMU_RENAMED, TABLE_PATH, ITS_PATH,
                OUTPUT_DIR, REPORT_DIR, BASE_DIR
"""

import argparse
import re
import sys

PATCHABLE = [
    "BASE", "BASE_DIR",
    "EMU_PATH", "EMU_RAW", "EMU_RENAMED",
    "TABLE_PATH", "ITS_PATH",
    "OUTPUT_DIR", "REPORT_DIR",
]


def main():
    parser = argparse.ArgumentParser(
        description="R 스크립트 상단의 경로 정의 라인을 치환"
    )
    parser.add_argument("--script", required=True, help="원본 R 스크립트")
    parser.add_argument("--output", required=True, help="치환된 사본 저장 경로")
    parser.add_argument("--set", action="append", default=[], metavar="VAR=VALUE",
                        help="치환할 변수 (여러 번 지정 가능). 예: --set EMU_PATH=./emu.tsv")
    args = parser.parse_args()

    overrides = {}
    for item in args.set:
        if "=" not in item:
            sys.exit(f"ERROR: --set 형식은 VAR=VALUE 입니다: {item}")
        key, value = item.split("=", 1)
        key = key.strip()
        if key not in PATCHABLE:
            sys.exit(
                f"ERROR: 알 수 없는 변수 '{key}'. 치환 가능: {', '.join(PATCHABLE)}"
            )
        overrides[key] = value.strip()

    if not overrides:
        sys.exit("ERROR: --set으로 치환할 변수를 하나 이상 지정해야 합니다.")

    with open(args.script) as fh:
        lines = fh.readlines()

    patched = {k: False for k in overrides}
    out_lines = []

    for line in lines:
        replaced = False
        for var, value in overrides.items():
            # 'VAR <- ...' 형태의 할당문만 대상. 주석(#)으로 시작하는 줄은 제외.
            pattern = rf"^(\s*){re.escape(var)}(\s*)<-\s*.*$"
            if re.match(pattern, line) and not line.lstrip().startswith("#"):
                indent = re.match(r"^(\s*)", line).group(1)
                out_lines.append(f'{indent}{var} <- "{value}"\n')
                print(f"  [치환] {var} <- \"{value}\"   (원본: {line.strip()[:80]})")
                patched[var] = True
                replaced = True
                break
        if not replaced:
            out_lines.append(line)

    missing = [k for k, v in patched.items() if not v]
    if missing:
        print(f"  [정보] 이 스크립트에 없어서 치환하지 않은 변수: {', '.join(missing)}")

    with open(args.output, "w") as out:
        out.writelines(out_lines)

    print(f"  치환본 저장: {args.output}")


if __name__ == "__main__":
    main()
