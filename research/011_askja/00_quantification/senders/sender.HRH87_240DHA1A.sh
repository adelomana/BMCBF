#!/bin/bash
    
#SBATCH --job-name=HRH87_240DHA1A
#SBATCH --partition=mimir
#SBATCH --nodes=1            
#SBATCH --ntasks-per-node=8
#SBATCH --hint=nomultithread  
#SBATCH --output=messages/messages.HRH87_240DHA1A.out.txt   
#SBATCH --error=messages/messages.HRH87_240DHA1A.err.txt 

date
pwd

#
# 1. Create a temporary directory with a unique identifier associated with your jobid
# 
scratchlocation=/scratch/users
if [ ! -d $scratchlocation/$USER ]; then
mkdir -p $scratchlocation/$USER
fi
tdir=$(mktemp -d $scratchlocation/$USER/$SLURM_JOB_ID-XXXX)
echo "the scratch dir is:"
echo $tdir

#
# 2. copy files into scratch
#
echo ""
echo "about to copy files into scratch"
date
cp -rf /hpcdata/Mimir/shared/snaevar/Hildur/F24A430000789_CANfgyzR/soapnuke/clean/HRH87_240DHA1A $tdir/.
date

#
# 3. call fastp
#
echo ""
echo "about to call fastp"
cd $tdir/HRH87_240DHA1A
ls
date
time /users/home/adrian/software/fastp/fastp -i /hpcdata/Mimir/shared/snaevar/Hildur/F24A430000789_CANfgyzR/soapnuke/clean/HRH87_240DHA1A/HRH87_240DHA1A_1.fq.gz -I /hpcdata/Mimir/shared/snaevar/Hildur/F24A430000789_CANfgyzR/soapnuke/clean/HRH87_240DHA1A/HRH87_240DHA1A_2.fq.gz -o HRH87_240DHA1A_part1.clean.R1.fq.gz -O HRH87_240DHA1A_part1.clean.R2.fq.gz --thread 16 --detect_adapter_for_pe --trim_poly_g --trim_poly_x --cut_tail --cut_window_size 4 --cut_mean_quality 20 --length_required 36 -h HRH87_240DHA1A_part1.fastp.html -j HRH87_240DHA1A_part1.fastp.json
date

# call kallisto
time /users/home/adrian/software/kallisto/kallisto quant -i /users/home/adrian/software/kallisto/dog/index.idx -o kallisto_output_HRH87_240DHA1A_reverse -t 16 -b 100 --rf-stranded --verbose HRH87_240DHA1A_part1.clean.R1.fq.gz HRH87_240DHA1A_part1.clean.R2.fq.gz
time /users/home/adrian/software/kallisto/kallisto quant -i /users/home/adrian/software/kallisto/dog/index.idx -o kallisto_output_HRH87_240DHA1A_forward -t 16 -b 100 --fr-stranded --verbose HRH87_240DHA1A_part1.clean.R1.fq.gz HRH87_240DHA1A_part1.clean.R2.fq.gz
time /users/home/adrian/software/kallisto/kallisto quant -i /users/home/adrian/software/kallisto/dog/index.idx -o kallisto_output_HRH87_240DHA1A_unstranded -t 16 -b 100 --verbose HRH87_240DHA1A_part1.clean.R1.fq.gz HRH87_240DHA1A_part1.clean.R2.fq.gz

#
# 4. copy results back to my folders
#
echo ""
echo "about to copy results out of scratch to my dirs"
ls
date
mkdir /hpcdata/Mimir/adrian/research/011/results/HRH87_240DHA1A_processed
cp -rf kallisto_output_* /hpcdata/Mimir/adrian/research/011/results/HRH87_240DHA1A_processed/.
cp *fastp.html /hpcdata/Mimir/adrian/research/011/results/HRH87_240DHA1A_processed/.
date

#
# 5. clean scratch
#
echo ""
echo "about to remove scratch dir"
rm -rf $tdir
echo "all done."
date

    