#!/bin/bash
# GIANT Randall 2013 sex-stratified stage-1 GWAS (HapMap2), 5 traits x 2 sexes. Page returns 500 but files are served.
#$ -N ext_dlgiant
#$ -q staging
#$ -l h_rt=02:00:00
#$ -o /path/to/work/logs/
#$ -j y
O=/path/to/work/data_open_sexstrat/giant2013
mkdir -p $O
B=https://giant-consortium.web.broadinstitute.org/images
P=GIANT_Randall2013PlosGenet_stage1_publicrelease_HapMapCeuFreq
for x in 3/30:BMI_MEN 8/8d:BMI_WOMEN 5/5c:HEIGHT_MEN f/fe:HEIGHT_WOMEN f/f8:WEIGHT_MEN c/cc:WEIGHT_WOMEN \
         3/33:WC_MEN e/e7:WC_WOMEN a/a9:HIP_MEN 9/99:HIP_WOMEN; do
  d=${x%%:*}; t=${x#*:}
  wget -c -nv -O $O/${P}_${t}_N.txt "$B/$d/${P}_${t}_N.txt" || wget -c -nv -O $O/${P}_${t}_N.txt "http://web.archive.org/web/20261012172047id_/$B/$d/${P}_${t}_N.txt"
done
wc -l $O/*.txt
