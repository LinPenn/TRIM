#!/bin/bash
# 查看某个体系的进度：./status.sh 1BE9
set -u
NAME="$1"
if [ -z "$NAME" ]; then echo "用法: ./status.sh 1BE9"; exit 1; fi
BASE="$(cd "$(dirname "$0")" && pwd)"
OUT="$BASE/out/"$NAME"_out"
echo "== 体系 $NAME =="
if [ ! -d "$OUT" ]; then echo "输出目录不存在: $OUT"; exit 1; fi

echo "-- 阶段标记 --"
for st in design predict model; do
    if [ -s "$OUT/.stages/"$st".done" ]; then echo "  $st: 完成"; else echo "  $st: 未完成"; fi
done

echo "-- tmol 建模 --"
if [ -f "$OUT/tmol/wt/rep.pdb" ]; then WT=有; else WT=无; fi
TOTAL=$(($(wc -l < "$OUT/predict/model_queue.csv") - 1))
DONE=$(ls "$OUT"/tmol/mt/*/rep.pdb 2>/dev/null | wc -l)
echo "  WT 代表构象: $WT ；突变体 $DONE / $TOTAL 完成"

RUN=$(pgrep -f "tools/tmol_model.py --pdb $BASE/pdb/"$NAME".pdb" | head -1)
if [ -n "$RUN" ]; then
    echo "  进程: pid $RUN，已运行 $(ps -o etime= -p "$RUN" | tr -d ' ')"
    CUR=$(grep '突变 + relax' "$BASE/"$NAME".log" "$BASE/"$NAME"_rerun.log" 2>/dev/null | tail -1 | sed 's/.*\] //')
    echo "  当前: $CUR"
else
    echo "  进程: 未在运行"
fi

echo "-- 最近完成 --"
cat "$BASE/"$NAME".log" "$BASE/"$NAME"_rerun.log" 2>/dev/null | grep "完成：" | tail -3 | sed 's/^/  /'
echo "-- tmol 细节 --"
python3 "$BASE/tools/model.py" progress --out "$OUT" 2>/dev/null | sed "s/^/  /"
echo "-- 结果 --"
ls "$OUT/result" 2>/dev/null | tr '\n' ' '; echo
