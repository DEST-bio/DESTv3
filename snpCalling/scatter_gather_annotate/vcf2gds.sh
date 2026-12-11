#!/usr/bin/env bash
#
#SBATCH -J vcf2gds # A single job name for the array
#SBATCH --ntasks-per-node=10 # one core
#SBATCH -N 1 # on one node
#SBATCH -t 48:00:00  ### 48 hours
#SBATCH --mem 24G
#SBATCH -o /scratch/aob2x/dest/slurmOutput/vcf2gds.%A_%a.out # Standard output
#SBATCH -e /scratch/aob2x/dest/slurmOutput/vcf2gds.%A_%a.err # Standard error
#SBATCH -p standard
#SBATCH --account berglandlab_standard

### sbatch ~/DESTv3/snpCalling/scatter_gather_annotate/vcf2gds.sh /path/to/file.vcf.gz
###   -> writes /path/to/file.gds
### sacct -j 50241880
### cat /scratch/aob2x/dest/slurmOutput/vcf2gds.22867938

VCF=${1:?usage: sbatch vcf2gds.sh /path/to/file.vcf.gz}
RSCRIPT=${RSCRIPT:-~/DESTv3/snpCalling/scatter_gather_annotate/vcf2gds.R}

module load gcc/14.2.0 openmpi/5.0.7 R/4.6.0

Rscript --vanilla "$RSCRIPT" "$VCF"
