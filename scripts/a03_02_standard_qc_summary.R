#!/usr/bin/env Rscript

#----
# Setup environment
#----

options(width=200)
options(digits=6)
library(data.table)

#----
# START
#----

for (technology in c("wes","gxs")) {

writeLines(paste0("\n============ ",technology, " ============"))

# Load data
samples <- fread(paste0("st03_03_raw_",technology,"_samples_excluded.txt"))
n_samples <- fread(paste0("st03_01_raw_",technology,".psam"))[,.N]
snps <- fread(paste0("st03_03_raw_",technology,"_snps_excluded.txt"))
n_snps <- fread(paste0("st03_01_raw_",technology,".pvar"))[,.N]

# Summarise QC
sample_dat <- samples[,.(reason=paste0(unique(reason),collapse=",")),by=c("iid")]
sample_qc_dat <- sample_dat[!duplicated(iid),.(N=format(.N,big.mark=","), proportion=.N/n_samples),by=c("reason")]

writeLines("\nSamples removed:")
print(data.frame(sample_qc_dat),row.names=FALSE)

snp_dat <- snps[,.(reason=paste0(unique(reason),collapse=",")),by=c("rsid")]
snp_qc_dat <- snp_dat[,.(N=format(.N,big.mark=","), proportion=.N/n_snps),by=c("reason")]
snp_qc_dat <- rbind(snp_qc_dat, snp_dat[!duplicated("rsid"),.(reason="TOTAL", N=format(.N,big.mark=","),proportion=.N/n_snps)])

writeLines("\nSNPs removed:")
print(data.frame(snp_qc_dat),row.names=FALSE)

}