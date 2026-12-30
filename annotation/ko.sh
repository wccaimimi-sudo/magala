#!/usr/bin/env bash

DB="/data/zsz/tool/kofamscan/db"
PROTDIR="/data/wanglab/wcc/gamaa/3.magprodigal/proteins"
WORKDIR="/data/wanglab/wcc/gamaa/kegg"

mkdir -p "${WORKDIR}/kofam_results"
cd "${WORKDIR}" || exit 1

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate kofamscan

shopt -s nullglob

failed=0
skipped=0
completed=0

for faa in "${PROTDIR}"/*.faa; do
    sample=$(basename "$faa" .faa)
    out="kofam_results/${sample}.kofam.txt"

    # 已有非空结果则跳过
    if [[ -s "$out" ]]; then
        echo "[SKIP] ${sample}"
        skipped=$((skipped + 1))
        continue
    fi

    echo "[KofamScan] ${sample}"
    tmp_out="${out}.part"

    if exec_annotation \
        -p "${DB}/profiles/" \
        -k "${DB}/ko_list" \
        -E 1e-5 \
        --cpu 128 \
        -o "$tmp_out" \
        "$faa"; then

        mv "$tmp_out" "$out"
        completed=$((completed + 1))
    else
        echo "[ERROR] ${sample}" >&2
        rm -f "$tmp_out"
        failed=$((failed + 1))
    fi
done

echo
echo "=== KofamScan 统计 ==="
echo "新完成: ${completed}"
echo "已跳过: ${skipped}"
echo "失败:   ${failed}"

echo
echo "=== KO 数量 ==="
result_count=0
for f in kofam_results/*.kofam.txt; do
    [[ -s "$f" ]] || continue

    sample=$(basename "$f" .kofam.txt)
    count=$(grep -vc '^\*' "$f")
    echo "${sample}: ${count} KOs"
    result_count=$((result_count + 1))
done

echo "=== 当前结果文件: ${result_count} 个 ==="

# 有样本失败时返回非零状态
if [[ "$failed" -gt 0 ]]; then
    exit 1
fi
