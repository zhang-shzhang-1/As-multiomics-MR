#!/bin/bash
CPG=$1
LO=$2
HI=$3
DIR=$4
CHR=$5
OUT=$6

printf "CpG\tVpos\tVID\tBeta\tSE\tPval\n" > "$OUT"
ls ${DIR}/cis.chr${CHR}.* | xargs -n 1 -P 12 -I {} bash -c '
  LC_ALL=C awk -F"\t" -v cpg="'"$CPG"'" -v lo="'"$LO"'" -v hi="'"$HI"'" \
    "\$3==cpg && \$5+0>=lo && \$5+0<=hi {print \$3\"\t\"\$5\"\t\"\$6\"\t\"\$7\"\t\"\$8\"\t\"\$9}" "{}"
' >> "$OUT"
