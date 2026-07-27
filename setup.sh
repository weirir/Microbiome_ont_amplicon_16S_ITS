#!/usr/bin/env bash
# Nextflow 실행에 필요한 것들이 설치되어 있는지 확인하고, 없으면 설치합니다.
# (파이프라인 자체의 도구 - bakta/trimmomatic/flye 등 - 는 여기서 설치하지 않습니다.
#  그건 -profile conda 로 nextflow run 할 때 process 단위로 Nextflow가 알아서
#  각자 격리된 conda 환경에 자동으로 설치합니다. 이 스크립트는 그 앞 단계,
#  즉 Nextflow 자체를 실행하기 위한 최소 요건만 다룹니다.)
set -euo pipefail

echo "=========================================="
echo "1. Java 확인 (Nextflow는 Java 17 이상 필요)"
echo "=========================================="
if command -v java >/dev/null 2>&1; then
    java -version
    JAVA_MAJOR=$(java -version 2>&1 | head -1 | grep -oP '"\K[0-9]+' || echo 0)
    if [ "$JAVA_MAJOR" -lt 17 ]; then
        echo ""
        echo "⚠ Java 17 이상이 필요합니다 (현재 감지된 버전: ${JAVA_MAJOR})."
        echo "  설치 방법 (택 1):"
        echo "  - apt:    sudo apt-get update && sudo apt-get install -y openjdk-17-jdk"
        echo "  - SDKMAN: curl -s \"https://get.sdkman.io\" | bash && sdk install java 17.0.10-tem"
        exit 1
    fi
    echo "✓ Java 버전 확인 완료 (${JAVA_MAJOR})"
else
    echo "✗ Java가 설치되어 있지 않습니다."
    echo "  설치: sudo apt-get update && sudo apt-get install -y openjdk-17-jdk"
    exit 1
fi

echo ""
echo "=========================================="
echo "2. Nextflow 확인/설치"
echo "=========================================="
if command -v nextflow >/dev/null 2>&1; then
    echo "✓ Nextflow가 이미 설치되어 있습니다:"
    nextflow -version
else
    echo "Nextflow가 없습니다. 공식 self-install 방식으로 설치합니다 (conda install 은"
    echo "버전이 오래되거나 Java 호환성 문제가 생길 수 있어 공식 문서에서도 권장하지 않습니다)."
    curl -s https://get.nextflow.io | bash
    chmod +x nextflow
    mkdir -p "${HOME}/.local/bin"
    mv nextflow "${HOME}/.local/bin/"
    if ! grep -q '.local/bin' "${HOME}/.bashrc" 2>/dev/null; then
        echo 'export PATH="$HOME/.local/bin:$PATH"' >> "${HOME}/.bashrc"
    fi
    export PATH="${HOME}/.local/bin:${PATH}"
    echo ""
    echo "✓ 설치 완료: ${HOME}/.local/bin/nextflow"
    echo "  새 터미널을 열거나 'source ~/.bashrc' 를 실행한 뒤 사용하세요."
    nextflow -version
fi

echo ""
echo "=========================================="
echo "3. Conda / Mamba 확인 (-profile conda 용)"
echo "=========================================="
if command -v conda >/dev/null 2>&1; then
    echo "✓ conda 발견: $(conda --version)"
else
    echo "✗ conda가 없습니다. -profile conda 를 쓰려면 miniconda/miniforge 설치가 필요합니다:"
    echo "  https://docs.conda.io/en/latest/miniconda.html"
fi

if command -v mamba >/dev/null 2>&1; then
    echo "✓ mamba 발견: $(mamba --version | head -1)"
    echo "  -> nextflow.config 에서 conda.useMamba = true 로 바꾸면 환경 생성이 더 빨라집니다."
else
    echo "ℹ mamba는 없습니다 (선택 사항). 없어도 동작하지만 conda 환경 생성이 느립니다."
    echo "  설치하려면: conda install -n base -c conda-forge mamba"
fi

echo ""
echo "=========================================="
echo "확인/설치 완료. 각 process가 쓰는 도구(bakta, trimmomatic, flye 등)는"
echo "따로 설치하지 않아도 됩니다 -- nextflow run ... -profile conda 로 처음"
echo "실행할 때 Nextflow가 각 process에 정의된 conda 환경을 자동으로 만듭니다"
echo "(처음 한 번은 시간이 걸리고, 이후엔 캐시를 재사용합니다)."
echo "=========================================="
