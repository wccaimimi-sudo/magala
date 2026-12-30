MAGS="/data/wanglab/wcc/wccdata/5.magala/6.magala/1481mag/"

mkdir -p ./proteins

# Prodigal 批量并行预测
ls ${MAGS}/*.fa | parallel -j 20 \
    "sample=\$(basename {} .fa)
     prodigal -i {} -a proteins/\${sample}.faa -d proteins/\${sample}.cds.fna -o proteins/\${sample}.gff -p meta -q"

echo "=== 预测完成: $(ls proteins/*.faa | wc -l) 个 MAG ==="
