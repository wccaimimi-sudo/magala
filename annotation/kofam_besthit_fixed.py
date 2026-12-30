#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
KofamScan 注释 -> best-hit KO counts 矩阵（阈值修正版）

与旧版 kofam_besthit.py 的唯一区别 —— 阈值筛选方向：

  旧版：if line.startswith("#") or line.startswith("*"): continue
        `*` 行 = score >= KO 专属阈值的「达标」命中（唯一可靠的那批），
        被当成噪声丢掉了；留下的是全部不达标的候选。
        选择方向正好反了。

KofamScan detail 格式（`*` 紧贴基因名，也可能作为独立一列，下面都兼容）：
  *gene_name   KO      thrshld  score  E-value  KO definition   <- 达标
   gene_name   KO      thrshld  score  E-value  KO definition   <- 不达标

  判据是 HMM bit score vs KO 专属阈值，不是 E-value。
  一个基因常有多条候选，通常只有 1 条达标。

正确做法：只保留 `*` 行，再在同一基因内取 score 最高者。

输入：kofam_results/*.kofam.txt
输出：KO_matrix_fixed.csv（KO × 样本 counts，值 = 命中该 KO 的基因数）
      ko_list_all_fixed.txt
"""
import glob, os, sys
from collections import Counter

KOFAM_DIR  = "kofam_results"
OUT_MATRIX = "KO_matrix_fixed.csv"
OUT_LIST   = "ko_list_all_fixed.txt"

samples = {}
stats = dict(rows=0, star=0, kept=0, genes_with_sig=0, genes_only_weak=0)

for f in sorted(glob.glob(os.path.join(KOFAM_DIR, "*.kofam.txt"))):
    sample = os.path.basename(f).replace(".kofam.txt", "")
    best = {}          # gene -> (score, ko)  只来自达标行
    weak = set()       # 只有不达标命中的基因
    first_lines = []

    for line in open(f, encoding='utf-8', errors='ignore'):
        if line.startswith("#"):
            continue
        parts = line.split()
        if not parts:
            continue

        sig = line.startswith("*")
        if parts[0] == "*":              # `*` 作为独立一列的情况
            sig = True
            parts = parts[1:]
            if not parts:
                continue

        gene = parts[0].lstrip("*")
        if len(parts) < 2 or not parts[1].startswith("K"):
            continue

        stats["rows"] += 1
        if len(first_lines) < 3:
            first_lines.append(line.rstrip('\n'))

        if not sig:
            weak.add(gene)
            continue                      # ← 旧版在这里把达标的丢了，正好相反

        stats["star"] += 1
        ko = parts[1]
        try:
            score = float(parts[3])
        except (ValueError, IndexError):
            score = 0.0
        if gene not in best or score > best[gene][0]:
            best[gene] = (score, ko)

    stats["kept"] += len(best)
    stats["genes_with_sig"] += len(best)
    stats["genes_only_weak"] += len(weak - set(best))

    kos = Counter(ko for _, ko in best.values())
    samples[sample] = kos

all_kos = sorted(set().union(*samples.values()) if samples else set())

with open(OUT_MATRIX, "w", encoding='utf-8') as out:
    out.write("KO\t" + "\t".join(sorted(samples)) + "\n")
    for ko in all_kos:
        out.write(ko + "\t" + "\t".join(str(samples[s].get(ko, 0)) for s in sorted(samples)) + "\n")

with open(OUT_LIST, "w", encoding='utf-8') as out:
    for s in sorted(samples):
        out.write(f">{s}\n")
        out.write(" ".join(sorted(samples[s])) + "\n")

print(f"总数据行 {stats['rows']}，其中达标(`*`)行 {stats['star']}")
print(f"得到 KO 的基因数 {stats['kept']}；只有不达标候选、被弃的基因数 {stats['genes_only_weak']}")
print(f"✅ {OUT_MATRIX}: {len(samples)} 样本 × {len(all_kos)} KO（达标 best-hit counts）")
print(f"✅ {OUT_LIST}")
if stats['star'] == 0:
    print("!! 一行 `*` 都没有 —— 检查 kofamscan 是否用了 --cutoff 之外的参数，或文件被过滤过", file=sys.stderr)
