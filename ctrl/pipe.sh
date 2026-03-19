#!/bin/bash

#----
# Setup environment
#----

MAIN=/exports/igmm/eddie/wilson-lab/data/processing/viking2/genotypes
mkdir -p ${MAIN}/p01_qc_genotypes

export LC_ALL="en_GB.UTF-8" # Set locale to GB for printing thousands separator in awk

# Get 28 Feb 2026 plink
mkdir -p ${MAIN}/scripts/utility/
wget 'https://s3.amazonaws.com/plink2-assets/plink2_linux_avx2_20260228.zip' -O ${MAIN}/scripts/utility/plink2_linux_avx2_20260228.zip
unzip ${MAIN}/scripts/utility/plink2_linux_avx2_20260228.zip -d ${MAIN}/scripts/utility/ && rm -f ${MAIN}/scripts/utility/intel-simplified-software-license.txt ${MAIN}/scripts/utility/vcf_subset ${MAIN}/scripts/utility/plink2_linux_avx2_20260228.zip
alias plink2=`readlink -f ${MAIN}/scripts/utility/plink2`


#----
# Gather data
#----

mkdir -p ${MAIN}/p01_qc_genotypes/q01_raw_data
cd ${MAIN}/p01_qc_genotypes/q01_raw_data


# WES pVCF
ln -s /exports/igmm/eddie/qtl-viking-genetic-data/orcades/whole_exome/regeneron/v2024/raw_data/data/pVCF/exome_by_chrom/*.vcf.gz ./

# GxS pVCF
ln -s /exports/igmm/eddie/qtl-viking-genetic-data/orcades/whole_exome/regeneron/v2024/raw_data/data/pVCF/GxS_by_chrom/*.vcf.gz ./

# Update tabix indices
n_files=`ls *.vcf.gz | wc -l`
qsub -N tabix -l h_vmem=1G -l h_rt=00:15:00 -t 1-${n_files} -j y -o log_tabix.\$TASK_ID_log -cwd -V <<"EOF"
    files=($(ls *.vcf.gz))
    file=${files[$(($SGE_TASK_ID-1))]}
    tabix -f $file && echo "Indexed ${file}" || echo "Failed to index ${file}"
EOF

# Once finished check logs for any failures
cat log_tabix.*_log | grep "Failed to index" || (echo "All files indexed successfully" && rm log_tabix.*_log)

#----
# List samples
#----

mkdir -p ${MAIN}/p01_qc_genotypes/q02_samples
cd ${MAIN}/p01_qc_genotypes/q02_samples

module load igmm/apps/bcftools/1.20
bcftools query -l ../q01_raw_data/EDINBURGH_Freeze_Four_OQFE.chr21.vcf.gz > st01_01_wes_samples.txt
bcftools query -l ../q01_raw_data/EDINBURGH_Freeze_Four_OQFE.GxS.chr21.vcf.gz > st01_01_gxs_samples.txt

# Clean up sample names
for technology in wes gxs
do
sed 's/-DUP//g; s/-A//g; s/-B//g; s/-C//g; s/EDINBURGH_//g' st01_01_${technology}_samples.txt > st01_02_${technology}_samples_cleaned.txt

# Create conversion file
awk -v OFS="\t" 'NR == FNR {sample[FNR]=$0; next} {print sample[FNR], $1}' st01_01_${technology}_samples.txt st01_02_${technology}_samples_cleaned.txt > st01_03_${technology}_sample_conversion.txt

# Check for duplicate names
sort st01_02_${technology}_samples_cleaned.txt | uniq -d > st01_03_${technology}_samples_duplicates.txt

if [ -s st01_03_${technology}_samples_duplicates.txt ]; then
    echo "Duplicate sample names found in ${technology} samples:"
    cat st01_03_${technology}_samples_duplicates.txt
else
    echo "No duplicate sample names found in ${technology} samples." && rm st01_03_${technology}_samples_duplicates.txt
fi
done

# Check for overlap between WES and GxS samples
awk '{samples[FILENAME]++} NR==FNR {a[$0]; next} $0 in a {overlap++} END{printf "Number of overlapping samples: %d (%d%% of WES samples, %d%% of GxS samples)\n", overlap, (overlap/samples[ARGV[1]])*100, (overlap/samples[ARGV[2]])*100}' \
st01_02_wes_samples_cleaned.txt st01_02_gxs_samples_cleaned.txt

# Create sample file containing shared NORN samples only
grep -F "NORN" st01_02_wes_samples_cleaned.txt > st01_04_viking2_samples.tsv


#~~~~~~
# Quality control of SNPs
#~~~~~~

mkdir -p ${MAIN}/p01_qc_genotypes/q03_snp_qc
cd ${MAIN}/p01_qc_genotypes/q03_snp_qc

# alias plink=/exports/igmm/software/pkg/el7/apps/plink/1.90b4/plink
module load igmm/apps/bcftools/1.20

# Convert VCF to plink
#---------------------

for technology in wes gxs
do

truncate -s 0 st03_01_files_${technology}.txt

qsub -N convert_${technology}  \
-l h_vmem=4G \
-l h_rt=00:30:00 \
-t 1-24 \
-j y -o log_convert_${technology}.\$TASK_ID.log \
-cwd -V -v technology=${technology} <<"EOF"
set -e 

trap 'echo -e "\n\n-- FAIL --"; exit 1' ERR

# Clear log file in case of re-run
truncate -s 0 $SGE_STDOUT_PATH

# Set chromosome variable, converting 23 to X and 24 to Y
i=`echo $SGE_TASK_ID | awk '$1 <= 22 {i=$1} $1 == 23 {i="X"} $1 == 24 {i="Y"} END{print i}'`

# Print technology and chromosome for logging
echo -e "TECHNOLOGY: $technology"
echo -e "CHR: $i"

# Set file variable based on technology
if [[ ${technology} == "wes" ]]; then
    file=../q01_raw_data/EDINBURGH_Freeze_Four_OQFE.chr${i}.vcf.gz
else
    file=../q01_raw_data/EDINBURGH_Freeze_Four_OQFE.GxS.chr${i}.vcf.gz
fi

if [[ -f $file ]]; then

# Clean up sample names in VCF
bcftools reheader --samples ../q02_samples/st01_03_${technology}_sample_conversion.txt $file > st03_01_raw_${technology}_chr_${i}.tmp.vcf.gz

# Convert to PLINK format, keeping only shared NORN samples
plink2 \
--keep ../q02_samples/st01_04_viking2_samples.tsv \
--make-pgen \
--out st03_01_raw_${technology}_chr_${i} \
--vcf st03_01_raw_${technology}_chr_${i}.tmp.vcf.gz \
--vcf-half-call reference

# Remove temporary files
rm -f st03_01_raw_${technology}_chr_${i}.tmp.vcf.gz 

# Add completed file to list
echo st03_01_raw_${technology}_chr_${i} >> st03_01_files_${technology}.txt
else
echo "File ${file} not found, skipping chromosome ${i} for ${technology}."
fi

echo -e "\n\n-- SUCCESS --"
EOF

done

# Check logs for any errors
grep -F "FAIL" log_convert_.*.log || (echo "All conversions completed successfully" && rm log_convert_*.log)


# Merge chromosomes
#------------------

for technology in wes gxs
do
plink2 --pmerge-list st03_01_files_${technology}.txt --out st03_01_raw_${technology} && rm st03_01_raw_${technology}_chr* st03_01_files_${technology}.txt
plink2 --pfile st03_01_raw_${technology} --make-pgen --split-par hg38 --out st03_01_raw_${technology}.tmp 
rename ".tmp" "" st03_01_raw_${technology}.tmp*
done


# Add individuals' sequenced sex into fam file
#---------------------------------------------

for technology in wes gxs
do
R --quiet --no-save --args ${technology} <<"Rcode"
for(package in c("data.table","readxl")) library(package, character.only = TRUE)
psam <- fread(paste0("st03_01_raw_",commandArgs(T)[1],".psam"))
info <- data.table(read_xlsx("/exports/igmm/eddie/wilson-lab/data/raw_data/viking2/phenotypes/regeneron/13719sex.xlsx"))
discordant <- info[`Gender Concordance`==FALSE, `Sample Name`]
if(length(discordant) > 0) warning("The following samples have discordant sex information and will be set to NA: ", paste(discordant, collapse=", "))
info <- info[,.(`#IID` = gsub("EDINBURGH_|-DUP|-A|-B|-C","",`Sample Name`), SEX = fcase(`Gender Concordance`==FALSE, NA_integer_, `Gender Concordance`==TRUE, c(Male = 1L, Female = 2L)[`Sequenced Gender`], default = NA_integer_))]
psam[,SEX := info[,setNames(SEX, `#IID`)][`#IID`]]
fwrite(psam, paste0("st03_01_raw_",commandArgs(T)[1],".psam"), sep="\t", na="NA", quote=FALSE, col.names=TRUE)
Rcode
done

# Add individuals' nuclear family information into fam file
#----------------------------------------------------------

for technology in wes gxs
do
R --quiet --no-save --args ${technology} <<"Rcode"
library(data.table)
psam <- fread(paste0("st03_01_raw_",commandArgs(T)[1],".psam"))
info <- fread("/exports/igmm/eddie/qtl-viking-genetic-data/orcades/whole_exome/regeneron/v2024/raw_data/data/pVCF/EDINBURGH_Freeze_Four_OQFE.nuclear_families.updated.fam", header = FALSE, select = 1:4, col.names = c("FID","IID","PAT","MAT"))
for(col in names(info)) set(x=info, j = col, value = gsub("EDINBURGH_|-DUP|-A|-B|-C","",info[[col]]))
maps <- setNames(lapply(names(info), function(col) setNames(info[[col]], info$IID)), names(info))
for(col in c("FID","PAT","MAT")) {
    if(!col %in% names(psam)) psam[, (col) := "0"]
    set(x=psam, j = col, value = ifelse(!is.na(maps[[col]][psam$`#IID`]), maps[[col]][psam$`#IID`], psam[[col]]))
}
psam <- psam[, .(`#FID` = FID, IID = `#IID`, PAT, MAT, SEX)]
fwrite(psam, paste0("st03_01_raw_",commandArgs(T)[1],".psam"), sep="\t", na="NA", quote=FALSE, col.names=TRUE)
Rcode
done


# Apply QC filters
#-----------------

# https://docs.google.com/document/d/16ethjgi4MzlQeO0KAW_yDYyUHdB9kKbtfuGW4XYVKQg/edit?tab=t.0#bookmark=id.3d1fds8nbh71

# Define WES vs GxS concordance filter parameters
snp_concordance_rate=0.98
sample_concordance_rate=0.98

# Define standard Ricopili filters
snp_base_call_rate=0.95
sample_call_rate=0.98
sample_fhet_filter=0.2
sample_sex_check=true
snp_call_rate=0.98
snp_missing_difference=0.02
snp_hwe_filter=1e-6
snp_maf_filter=1e-6

# Calculate discordance
#----------------------

plink2 --pfile st03_01_raw_wes --pgen-diff st03_01_raw_gxs dosage --out st03_02_raw_discordance
n_snps_intersect=`grep -hv "#" st03_01_raw_wes.pvar st03_01_raw_gxs.pvar  | awk '{data[$3]++} data[$3] == 2' | wc -l`
n_samples_intersect=`grep -v "#" st03_01_raw_wes.psam st03_01_raw_gxs.psam |  awk '{data[$2]++} data[$2] == 2' | wc -l`

# Convert to proportions
awk -v OFS="\t" \
-v snpf=st03_02_raw_discordance.pvar -v samplef=st03_02_raw_discordance.psam \
-v n_snps_intersect=$n_snps_intersect -v n_samples_intersect=$n_samples_intersect \
'NR==1 {next} {snp[$1]++; sample[$3]++} END{ 
for(s in snp) {print s, snp[s], snp[s]/n_samples_intersect | "sort -k3rg,3 >>" snpf}
for(id in sample) {print id, sample[id], sample[id]/n_snps_intersect | "sort -k3rg,3 >>" samplef}
}' \
st03_02_raw_discordance.pdiff

# Set all SNP genotypes that are discordant for a sample to missing in WES and GxS datasets using zero-cluster
for technology in wes gxs
do
awk -v OFS="\t" 'NR == 1 {print "ID","CLUSTER"; next}{print $1, $3}' st03_02_raw_discordance.pdiff > st03_02_raw_discordance.zero
awk -v OFS="\t" 'NR == 1 {print "FID", "IID", "CLUSTER"; next} {print $1, $2, $2}' st03_01_raw_${technology}.psam > st03_01_raw_${technology}.clst

plink2 \
  --pfile st03_01_raw_${technology} \
  --pheno st03_01_raw_${technology}.clst \
  --pheno-name CLUSTER \
  --zero-cluster st03_02_raw_discordance.zero CLUSTER \
  --make-pgen \
  --out st03_02_raw_${technology}_discordance_filtered

# Remove temporary cluster variable from psam file
cut -f1-5 st03_02_raw_${technology}_discordance_filtered.psam > ${technology}.tmp && mv ${technology}.tmp st03_02_raw_${technology}_discordance_filtered.psam

# Check this was done correctly using pgen-diff
plink2 \
    --pfile st03_01_raw_${technology} \
    --pgen-diff st03_02_raw_${technology}_discordance_filtered include-missing \
    --out st03_02_raw_${technology}_discordance_check

snps_to_remove=`wc -l < st03_02_raw_discordance.zero`
snps_removed=`wc -l < st03_02_raw_${technology}_discordance_check.pdiff`

if [[ $snps_to_remove -ne $snps_removed ]]; then
    echo "Error: Number of discordant SNPs to remove (${snps_to_remove}) does not match number of SNPs removed (${snps_removed}) for ${technology} dataset"
    exit 1
else
    echo "Successfully set ${snps_removed} discordant SNP genotypes to missing in ${technology} dataset."
    rm st03_01_raw_${technology}.clst st03_02_raw_${technology}_discordance_check.pdiff st03_02_raw_discordance.zero
fi

done


# Calculate stats and output filters
#-----------------------------------

for technology in wes gxs
do
echo -e "\n\n ===== ${technology} ===== \n"

file=st03_02_raw_${technology}_discordance_filtered # Will use these .bed .bim .fam files as input to QC
outfile=st03_03_standard_qc_${technology} # Will print .bed .bim .fam passing QC to this file
qc_report_samples=st03_03_raw_${technology}_samples_excluded.txt # Will print samples failing QC to this file
qc_report_snps=st03_03_raw_${technology}_snps_excluded.txt # Will print SNPs failing QC to this file

echo -e "iid reason value thresh" > $qc_report_samples
echo -e "rsid reason value thresh" > $qc_report_snps

# Flag SNPs with high discordance between WES and GxS
awk -v qc_report=$qc_report_snps -v thresh=$snp_concordance_rate -v f=$outfile.concordance.pvar -v keep=0 -v discard=0 \
'NR ==1 {next} NR == FNR {if(1-$NF < thresh){print $1,"snp_concordance_rate",1-$NF,thresh >> qc_report; DSNP[$1]++; discard++}; next}
(NF == 1 || !($3 in DSNP)) {print $0 > f; keep++} END{printf "There are %\047d SNPs discordant in %.0f%% or more samples (%.1f%% out of total)\n", discard, (1-thresh)*100, (discard/(keep+discard)*100)}' \
st03_02_raw_discordance.pvar ${file}.pvar

# Flag samples with high discordance between WES and GxS
awk -v qc_report=$qc_report_samples -v thresh=$sample_concordance_rate -v f=$outfile.concordance.psam -v keep=0 -v discard=0 \
'NR ==1 {next} NR == FNR {if(1-$NF < thresh){print $1,"sample_concordance_rate",1-$NF,thresh >> qc_report; DSAMPLE[$1]++; discard++}; next}
(NF == 1 || !($2 in DSAMPLE)) {print $0 > f; keep++} END{printf "There are %\047d samples discordant for %.0f%% or more WES x GxS measured SNPs (%.1f%% out of total)\n", discard, (1-thresh)*100, (discard/(keep+discard)*100)}' \
st03_02_raw_discordance.psam ${file}.psam

# Calculate SNP call rate first
plink2 --pfile $file --missing variant-only zs --out ${file}_stats &> log_${technology}_plink2.log

awk -v qc_report=$qc_report_snps -v thresh=$snp_base_call_rate -v f=$outfile.lmiss.pvar -v keep=0 -v discard=0 \
'NR ==1 {next} NR == FNR {if(1-$NF >= thresh){SNP[$2]++; keep++} else {print $2,"snp_call_rate",1-$NF,thresh >> qc_report; discard++}; next} 
(NF == 1 || SNP[$3] > 0) {print $0 > f} END{printf "There are %\047d SNPs missing in %.0f%% or more samples (%.1f%% out of total)\n", discard, (1-thresh)*100, (discard/(keep+discard)*100)}' \
<(zstdcat ${file}_stats.vmiss.zst) ${file}.pvar

# Remove SNPs with poor call rates
plink2 --pfile $file --extract ${outfile}.lmiss.pvar --make-pgen --out ${file}_callrate_filtered &>> log_${technology}_plink2.log

# Calculate HWE, MAF, FHET stats only for SNPs passing call rate filter
plink2 --pfile ${file}_callrate_filtered --missing sample-only zs --hardy zs --freq zs --het zs --out ${file}_stats &>> log_${technology}_plink2.log

# Sample call rate
awk -v qc_report=$qc_report_samples -v thresh=$sample_call_rate -v f=$outfile.imiss.psam -v keep=0 -v discard=0 \
'NR ==1 {next} NR == FNR {if(1-$NF >= thresh) {IID[$2]++; keep++} else {print $2,"sample_call_rate",1-$NF,thresh >> qc_report; discard++}; next} 
IID[$2] > 0 {print $0 > f} END{printf "There are %\047d samples missing in %.0f%% or more SNPs (%.1f%% out of total)\n", discard, (1-thresh)*100, (discard/(keep+discard)*100)}' \
<(zstdcat ${file}_stats.smiss.zst) ${file}.psam

# Sample heterozygosity filter
awk -v qc_report=$qc_report_samples -v thresh=$sample_fhet_filter -v f=$outfile.het.psam -v keep=0 -v discard=0 \
'NR ==1 {next} NR == FNR {if($NF > -thresh && $NF < thresh) {IID[$2]++; keep++} else {print $2,"sample_fhet",$NF,thresh >> qc_report; discard++}; next}
IID[$2] > 0 {print $0 > f} END{printf "There are %\047d samples failing heterozygosity filter (%.1f%% out of total)\n", discard, (discard/(keep+discard)*100)}' \
<(zstdcat ${file}_stats.het.zst) ${file}.psam

# SNP Hardy-Weinberg Equilibrium filter (autosomes)
awk -v qc_report=$qc_report_snps -v thresh=$snp_hwe_filter -v f=$outfile.hwe.pvar -v keep=0 -v discard=0 \
'NR ==1 {next} NR == FNR {if($9 >= thresh){SNP[$2]++; keep++} else {print $2,"snp_hwe_filter",$9,thresh >> qc_report; discard++}; next} 
(NF == 1 || SNP[$3] > 0) {print $0 > f} END{printf "There are %\047d autosomal SNPs failing HWE filter (%.1f%% out of total autosomal SNPs)\n", discard, (discard/(keep+discard)*100)}' \
<(zstdcat ${file}_stats.hardy.zst) ${file}.pvar

# SNP Hardy-Weinberg Equilibrium filter (sex chromosomes)
awk -v qc_report=$qc_report_snps -v thresh=$snp_hwe_filter -v f=$outfile.hwe.pvar -v keep=0 -v discard=0 \
'NR ==1 {next} NR == FNR {if($9 >= thresh){SNP[$2]++; keep++} else {print $2,"snp_hwe_filter",$9,thresh >> qc_report; discard++}; next} 
SNP[$3] > 0 {print $0 >> f} END{printf "There are %\047d X chromosome SNPs failing HWE filter (%.1f%% out of total X chromosome SNPs)\n", discard, (discard/(keep+discard)*100)}' \
<(zstdcat ${file}_stats.hardy.x.zst) ${file}.pvar

# SNP MAF filter
awk -v qc_report=$qc_report_snps -v thresh=$snp_maf_filter -v f=$outfile.maf.pvar -v keep=0 -v discard=0 \
'NR == FNR {if($5 >= thresh){SNP[$2]++; keep++} else {print $2,"snp_maf_filter",$5,thresh >> qc_report; discard++}; next} 
(NF == 1 || SNP[$3] > 0) {print $0 > f} END{printf "There are %\047d SNPs failing MAF filter (%.1f%% out of total)\n", discard, (discard/(keep+discard)*100)}' \
<(zstdcat ${file}_stats.afreq.zst) ${file}.pvar

# Perform filtering
awk '{data[$0]++} END{for (i in data) if(data[i] == ARGC-1) {print i}}' ${outfile}.concordance.pvar ${outfile}.hwe.pvar ${outfile}.maf.pvar > ${outfile}.pvar # Combine SNP filters
awk '{data[$0]++} END{for (i in data) if(data[i] == ARGC-1) {print i}}' ${outfile}.concordance.psam ${outfile}.imiss.psam ${outfile}.het.psam   > ${outfile}.psam # Combine sample filters
plink2 --pfile ${file}_callrate_filtered --extract ${outfile}.pvar --keep ${outfile}.psam --make-pgen --out ${file}_snpsample_filtered &>> log_${technology}_plink2.log
    
# Y chromosome sex check
if [[ `cut -f1 ${file}_snpsample_filtered.pvar | grep -wE "24|Y" | wc -l` -gt 0 ]] && [[ "${sample_sex_check}" == "true" ]]; then    
    plink2 --pfile ${file}_snpsample_filtered --maf 0.05 --extract ${outfile}.pvar --check-sex max-female-ycount=5 min-male-ycount=15 --out ${file}_stats &>> log_${technology}_plink2.log
    
    awk -v qc_report=$qc_report_samples -v f=$outfile.psam -v keep=0 -v discard=0 \
    'NR ==1 {next} NR == FNR {if($5 == "OK" || $4 == "NA"){IID[$2]++; keep++} else {print $2,"y_snp_count",$6,"5f/15m" >> qc_report; discard++}; next} 
    IID[$2] > 0 {print $0 > f} END{printf "There are %d samples failing Y chromosome sex check (%.1f%% out of total)\n", discard, (discard/(keep+discard)*100)}' \
    ${file}_stats.sexcheck ${file}.psam
fi
    
# X chromosome sex check
if [[ `cut -f1 ${file}_snpsample_filtered.pvar | grep -wE "23|X" | wc -l` -gt 0 ]] && [[ "${sample_sex_check}" == "true" ]]; then    
    # requires accurate MAF estimates: use UKBB
    ukbb=/exports/igmm/eddie/wilson-lab/data/base_data/ukbb_19655/genotypes/10k_unrelated_white_british_reference/ukbb_chrX_10000_random_unrelated_white_british
    plink2 --bfile $ukbb --freq --out ${file}_stats.ukbb &>> log_${technology}_plink2.log

    # Perform check
    plink2 --pfile ${file}_snpsample_filtered --maf 0.05 --extract ${outfile}.pvar --read-freq ${file}_stats.ukbb.afreq --check-sex max-female-xf=0.1 min-male-xf=0.9 --out ${file}_stats &>> log_${technology}_plink2.log
    awk -v qc_report=$qc_report_samples -v f=${outfile}.sexcheck.psam -v keep=0 -v discard=0 \
    'NR ==1 {next} NR == FNR {if($5 == "OK" || $4 == "NA"){IID[$2]++; keep++} else {print $2,"x_mismatch_f",$5,"0.1f/0.9m" >> qc_report; discard++}; next} 
    IID[$2] > 0 {print $0 > f} END{printf "There are %d samples failing X chromosome sex check (%.1f%% out of total)\n", discard, (discard/(keep+discard)*100)}' \
    ${file}_stats.sexcheck ${file}.psam
    rm ${file}_stats.ukbb*
fi
rm ${file}_stats*

# Combine sample filters, including the sex check
awk '{data[$0]++} END{for (i in data) if(data[i] == ARGC-1) {print i}}' ${outfile}.concordance.psam ${outfile}.imiss.psam ${outfile}.het.psam ${outfile}.sexcheck.psam > ${outfile}.psam 

# Perform filtering
plink2 --pfile $file --keep ${outfile}.psam --extract ${outfile}.pvar --make-pgen --out ${outfile} &>> log_${technology}_plink2.log
done


# Summarise QC so far
Rscript ../../scripts/a03_02_standard_qc_summary.R |& tee log_standard_qc_summary.log


#----
# Concatenate QC'd data in VCF for imputation
#----

awk 'NR == FNR {SAMPLE[$0]++; next} $0 in SAMPLE' st03_03_standard_qc_wes.psam st03_03_standard_qc_gxs.psam > st03_04_viking2_samples.txt 

for technology in wes gxs
do

plink2 \
--pfile st03_03_standard_qc_${technology} \
--keep st03_04_viking2_samples.txt \
--export vcf bgz \
--out st03_03_standard_qc_${technology}

tabix -f st03_03_standard_qc_${technology}.vcf.gz
done

module load igmm/apps/bcftools/1.20
bcftools concat -Oz -o st03_04_viking2.vcf.gz st03_03_standard_qc_wes.vcf.gz st03_03_standard_qc_gxs.vcf.gz

# Convert to bed for downstream analyses
plink2 \
--vcf st03_04_viking2.vcf.gz \
--make-bed \
--out st03_04_viking2



##################################
######## WIP 2026-03-04 ##########
##################################



#~~~
#~~~~~~
# Step 3: Principal component analysis
#~~~~~~
#~~~

# https://sites.google.com/a/broadinstitute.org/ricopili/pca

#----
# Get highly robust list of SNPs
#----

# Get list of ambiguous AT CG SNPs, MHC, and chromosome 8 inversion
awk -v OFS="\t" 'BEGIN{AT["A"]++; AT["T"]++; CG["C"]++; CG["G"]++}
$1 == 6 && $4 >= 25000000 && $4 <= 35000000 {print $2,"MHC"; next}
$1 == 8 && $4 >= 7000000 && $4 <= 13000000 {print $2,"CHR8INV"; next}
($5 in AT) && ($6 in AT) {print $2, "AT"; next}
($5 in CG) && ($6 in CG) {print $2, "CG"; next}' \
st03_03_coronagenes_intersect.bim > st03_06_pca_sample.exclude

# Exclude the above and perform initial LD pruning
plink \
--bfile st03_03_coronagenes_intersect \
--maf 0.05 \
--hwe 1e-3 \
--geno 0.02 \
--exclude st03_06_pca_sample.exclude \
--indep-pairwise 200 100 0.2 \
--out st03_06_pca_sample

# Second round of LD pruning
plink \
--bfile st03_03_coronagenes_intersect \
--extract st03_06_pca_sample.prune.in \
--indep-pairwise 200 100 0.2 \
--out st03_06_pca_sample

# Create PLINK files with the robust, pruned SNP list
plink \
--bfile st03_03_coronagenes_intersect \
--extract st03_06_pca_sample.prune.in \
--make-bed \
--out st03_06_pca_sample

#----
# Calculation of Sample Relatedness
#----

# https://www.cog-genomics.org/plink/2.0/distance

# For the purposes of PCA calculation, remove one of each close relatives/duplicates

# Get list of close relatives/duplicates
plink2 \
--bfile st03_06_pca_sample \
--make-king-table 'counts' cols=fid,id,nsnp,hethet,ibs0,ibs1,kinship \
--king-table-filter 0.177 \
--king-cutoff 0.177 \
--out st03_07_pca_sample

# Make PLINK file containing unique individuals
plink \
--bfile st03_03_coronagenes_intersect \
--extract st03_06_pca_sample.prune.in \
--remove st03_07_pca_sample.king.cutoff.out.id \
--make-bed \
--out st03_07_pca_indep_sample

#----
# Perform 1000G PCA outlier exclusion
#----

# Using David Clark's script
echo \
'cohort=coronagenes

# plink bfile of cohort to calculate anchored PCs for
cohort_bfile=st03_07_pca_indep_sample

# reference bfile to provide the anchor
reference_bfile=/exports/igmm/eddie/wilson-lab/data/reference_data/1000genomes/phase3/plink/1000genomes_chr@

# name to give the merged output
output_root=st03_08_${cohort}_1000genomes_merged

# Name of the file which defines populations of the 1000genomes samples
strPopulationsFile=/exports/igmm/eddie/wilson-lab/data/reference_data/1000genomes/meta_data/1000genomes_populations.tsv

# Name to use in graphs for the cohort being plotted
localPopulation=${cohort}

# Comma separated list of the populations to use as anchors
reference_populations=CHB,YRI,JPT,GIH

tolerance=0.11' > st03_08_plot_pca_outliers_parameter_file.txt
plot_pca_outliers.R st03_08_plot_pca_outliers_parameter_file.txt && awk 'BEGINFILE{printf "\n\n\n=====\n%s\n=========\n\n",FILENAME} 1' logfile* > st03_08_plot_pca_outliers_merge.log && rm logfile*
rename coronagenes_pca_outliers st03_08_pca_outliers coronagenes_pca_outliers*
rm st03_08_coronagenes_1000genomes_merge*

# Check with self-reported ancestry
R --quiet --no-save <<"Rcode"
library(data.table)
library(readxl)
make_names <- function(x) {ifelse(x == "NULL", NA, gsub("[_]+$","",gsub("__","_",tolower(gsub(".","_",make.names(x),fixed=TRUE)))))}
anc <- data.table(read_xlsx("../data/d001_jan_2021_CG_data_DTC.xlsx"))
anc <- anc[,.(FID=Participant_id,self_ancestry=Self_reported_ancestry,other_ancestry=Other_ancestry_specify,nationality=Nationality, fath_born=make_names(ifelse(Parents_born_same_country==1,Nationality,Father_country)), moth_born=make_names(ifelse(Parents_born_same_country==1,Nationality,Mother_country)))]
outlier <- fread("st03_08_pca_outliers.txt", col.names=c("FID","IID"))
answ <- cbind(outlier, anc[match(outlier$FID,FID),-1])
fwrite(answ, "st03_08_pca_outliers_ancestry.tsv", sep="\t", quote=TRUE , na="NA")
Rcode

# Report how many outlier individuals in each array
cut -f1 st03_08_pca_outliers.txt | awk -v a=all 'NR == FNR {iid[$1]++; next} iid[$1] > 0 {n++} END{print a,n,FNR,n/FNR}' - st03_03_coronagenes_intersect.fam
for array in array1 array2
do
cut -f1 st03_08_pca_outliers.txt | awk -v a=$array 'NR == FNR {iid[$1]++; next} iid[$1] > 0 {n++} END{print a,n,FNR,n/FNR}' - st03_02_standard_qc_${array}.fam
done


#~~~
#~~~~~~
# Step 4: Create cleaned VCF files for imputation
#~~~~~~
#~~~

for array in array1 array2
do
for i in {1..22}
do
echo -e "\n\n" ${array} ${i}
plink \
--bfile st03_02_standard_qc_${array} \
--chr ${i} \
--exclude st03_05_array_company_snps.tsv \
--keep  <(awk 'NR == FNR {outlier_fid[$1]++; next} outlier_fid[$1]==0' st03_08_pca_outliers.txt st03_02_standard_qc_${array}.fam) \
--recode vcf-iid bgz \
--threads `nproc` \
--out st03_10_coronagenes_qcd_${array}_chr_${i} && rm st03_10_coronagenes_qcd_${array}_chr_${i}.log
done
done

