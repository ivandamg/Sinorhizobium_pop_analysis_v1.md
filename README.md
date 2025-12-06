# Sinorhizobium_pop_analysis_v1.md






# fastp
for FILE in $(ls *1.fastq.gz); do echo $FILE; sbatch --partition=pshort_el8 --job-name=$(echo $FILE | cut -d'_' -f1)fastp --time=0-02:00:00 --mem-per-cpu=24G --ntasks=1 --cpus-per-task=1 --output=$(echo $FILE | cut -d'_' -f1)_fastp.out --error=$(echo $FILE | cut -d'_' -f1)_fastp.error --mail-type=END,FAIL --wrap " cd /data/projects/p495_SinorhizobiumMeliloti/100_Riley2022/00_RawData ; module load FastQC; module load fastp/0.23.4-GCC-10.3.0; fastp --in1 $FILE --in2 $(echo $FILE | cut -d'_' -f1)_2.fastq.gz --out1 ../02_TrimmedData/$(echo $FILE | cut -d'_' -f1)_1_trimmed.fastq.gz --out2 ../02_TrimmedData/$(echo $FILE | cut -d'_' -f1)_2_trimmed.fastq.gz -h ../02_TrimmedData/$(echo $FILE | cut -d',' -f1)_fastp.html --thread 4; fastqc -t 4 ../02_TrimmedData/$(echo $FILE | cut -d'_' -f1)_1_trimmed.fastq.gz; fastqc -t 4 ../02_TrimmedData/$(echo $FILE | cut -d'_' -f1)_2_trimmed.fastq.gz"; sleep  1; done



# Map BWA-MEM2

for FILE in $(ls *_1_trimmed.fastq.gz); do echo $FILE; sbatch --partition=pshort_el8 --job-name=$(echo $FILE | cut -d'_' -f1)_bwamem2 --time=0-02:00:00 --mem-per-cpu=24G --ntasks=1 --cpus-per-task=1 --output=$(echo $FILE | cut -d'_' -f1)_bwamem2.out --error=$(echo $FILE | cut -d'_' -f1)_bwamem2.error --mail-type=END,FAIL --wrap " module load SAMtools/1.13-GCC-10.3.0; module load BWA-MEM2/2.2.1-GCC-10.3.0; cd /data/projects/p495_SinorhizobiumMeliloti/100_Riley2022/02_TrimmedData ;bwa-mem2 mem /data/projects/p495_SinorhizobiumMeliloti/100_Riley2022/00_RawData/GCF_037023865.1_ASM3702386v1_genomic.fna $FILE $(echo $FILE | cut -d'_' -f1)_2_trimmed.fastq.gz > $(echo $FILE | cut -d'_' -f1).sam; samtools view -bS $(echo $FILE | cut -d'_' -f1).sam > $(echo $FILE | cut -d'_' -f1).bam; rm $(echo $FILE | cut -d'_' -f1).sam ";done


# Evaluate coverage
for FILE in $(ls *.bam); do echo $FILE; sbatch --partition=pshort_el8 --job-name=$(echo $FILE | cut -d'.' -f1) --time=0-02:00:00 --mem-per-cpu=64G --ntasks=8 --cpus-per-task=1 --output=$(echo $FILE | cut -d'.' -f1)_pandepth.out --error=$(echo $FILE | cut -d'.' -f1)_pandepth.error --mail-type=END,FAIL --wrap "cd /data/projects/p495_SinorhizobiumMeliloti/100_Riley2022/02_TrimmedData; /data/users/imateusgonzalez/SOFTS/PanDepth-2.26-Linux-x86_64/pandepth -i $FILE -o $(echo $FILE | cut -d'.' -f1)" ; done




# a. Fix bam files with picard AddOrReplaceReadGroups Picard tools

       for FILE in $(ls *.bam); do echo $FILE; sbatch --partition=pshort_el8 --job-name=$(echo $FILE | cut -d'.' -f1)picard --time=0-02:00:00 --mem-per-cpu=64G --ntasks=8 --cpus-per-task=1 --output=$(echo $FILE | cut -d'.' -f1)_picard.out --error=$(echo $FILE | cut -d'.' -f1)_picard.error --mail-type=END,FAIL --wrap "cd /data/projects/p495_SinorhizobiumMeliloti/100_Riley2022/02_TrimmedData; module load picard/2.25.5-Java-13; java -jar $EBROOTPICARD/picard.jar AddOrReplaceReadGroups I=$FILE O=$(echo $FILE | cut -d'.' -f1)_Fixed.bam RGID=4 RGLB=lib1 RGPL=illumina RGPU=unit1 RGSM=20"   ; sleep 1; done



# samotools sort

for FILE in $(ls *Fixed.bam); do echo $FILE; sbatch --partition=pshort_el8 --job-name=$(echo $FILE | cut -d'_' -f1)SAM--time=0-02:00:00 --mem-per-cpu=64G --ntasks=8 --cpus-per-task=1 --output=$(echo $FILE | cut -d'_' -f1)_SAM.out --error=$(echo $FILE | cut -d'_' -f1)_SAM.error --mail-type=END,FAIL --wrap "cd /data/projects/p495_SinorhizobiumMeliloti/100_Riley2022/02_TrimmedData; module load SAMtools/1.13-GCC-10.3.0; samtools sort $FILE -o $(echo $FILE | cut -d'.' -f1)_Sorted.bam"   ; done

# samtools index

for FILE in $(ls *Fixed_Sorted.bam); do echo $FILE; sbatch --partition=pshort_el8 --job-name=$(echo $FILE | cut -d'_' -f1)SAM--time=0-02:00:00 --mem-per-cpu=64G --ntasks=8 --cpus-per-task=1 --output=$(echo $FILE | cut -d'_' -f1)_SAM.out --error=$(echo $FILE | cut -d'_' -f1)_SAM.error --mail-type=END,FAIL --wrap "cd /data/projects/p495_SinorhizobiumMeliloti/100_Riley2022/02_TrimmedData; module load SAMtools/1.13-GCC-10.3.0; samtools index $FILE "   ; done


# Call snp with freebayes DO NOT WORK
b. Variant calling freebayes

        for FILE in $(ls *_Fixed.bam); do echo $FILE; sbatch --partition=pibu_el8 --job-name=$(echo $FILE | cut -d'_' -f1)_FB --time=0-03:00:00 --mem-per-cpu=512G --ntasks=1 --cpus-per-task=1 --output=$(echo $FILE | cut -d'_' -f1)_FB.out --error=$(echo $FILE | cut -d'_' -f1)_FB.error --mail-type=END,FAIL --wrap "module load freebayes/1.3.8-foss-2021a-R-4.1.0; cd /data/projects/p495_SinorhizobiumMeliloti/100_Riley2022/02_TrimmedData;  freebayes -f /data/projects/p495_SinorhizobiumMeliloti/100_Riley2022/00_RawData/GCF_037023865.1_ASM3702386v1_genomic.fna -C 10 $FILE > $(echo $FILE | cut -d'_' -f1)_FreeBayes.vcf"   ; done

c. filter variant calling

       for FILE in $(ls *_FreeBayes.vcf); do echo $FILE; sbatch --partition=pshort_el8 --job-name=$(echo $FILE | cut -d'_' -f1)_FB --time=0-02:00:00 --mem-per-cpu=64G --ntasks=8 --cpus-per-task=1 --output=$(echo $FILE | cut -d'_' -f1)_FB.out --error=$(echo $FILE | cut -d'_' -f1)_FB.error --mail-type=END,FAIL --wrap "module load VCFtools; cd /data/projects/p495_SinorhizobiumMeliloti/100_Riley2022/02_TrimmedData;  vcftools --vcf $FILE --minQ 20 --recode --recode-INFO-all --out $(echo $FILE | cut -d'_' -f1)_FreeBayes_q20.vcf"   ; sleep 1; done


# gatk variant caller

for FILE in $(ls *_Fixed_Sorted.bam); do echo $FILE; sbatch --partition=pshort_el8 --job-name=$(echo $FILE | cut -d'_' -f1)SAM--time=0-02:00:00 --mem-per-cpu=64G --ntasks=8 --cpus-per-task=1 --output=$(echo $FILE | cut -d'_' -f1)_SAM.out --error=$(echo $FILE | cut -d'_' -f1)_SAM.error --mail-type=END,FAIL --wrap "cd /data/projects/p495_SinorhizobiumMeliloti/100_Riley2022/02_TrimmedData; module load GATK/4.2.6.1-GCCcore-10.3.0-Java-11; gatk HaplotypeCaller -R /data/projects/p495_SinorhizobiumMeliloti/100_Riley2022/00_RawData/GCF_037023865.1_ASM3702386v1_genomic.fna -I $FILE -O $(echo $FILE | cut -d'_' -f1).g.vcf.gz --ploidy 1 -ERC GVCF" ; done

gatk HaplotypeCaller -R /data/projects/p495_SinorhizobiumMeliloti/100_Riley2022/00_RawData/GCF_037023865.1_ASM3702386v1_genomic.fna -I MAG101_Fixed_Sorted.bam -O MAG101.g.vcf.gz --ploidy 1 -ERC GVCF


gatk VariantFiltration -R /data/projects/p495_SinorhizobiumMeliloti/100_Riley2022/00_RawData/GCF_037023865.1_ASM3702386v1_genomic.fna -V MAG101.g.vcf.gz -O MAG101_filtered.vcf.gz --filter-expression "QD < 2.0 || FS > 60.0 || MQ < 40.0 || MQRankSum < -12.5 || ReadPosRankSum < -8.0"  --filter-name "StandardFilter"


gatk GenotypeGVCFs -R /data/projects/p495_SinorhizobiumMeliloti/100_Riley2022/00_RawData/GCF_037023865.1_ASM3702386v1_genomic.fna -V sample_A.g.vcf.gz -V sample_B.g.vcf.gz -O multi_sample_joint_variants.vcf.gz




QD (Quality by Depth)	< 2.0	Normalised variant quality score (Phred score) divided by the depth of coverage.	Variants in high coverage areas that still have a low quality score are suspicious. A value below 2.0 is a common threshold for artifacts.
FS (Fisher Strand)	> 60.0	Measures the bias in the forward vs. reverse strands supporting the variant.	High values indicate strong strand bias (e.g., all variant reads come from only one strand), a strong sign of a technical artifact.
MQ (Mapping Quality)	< 40.0	Average mapping quality of all reads supporting the variant.	Low mapping quality suggests the reads might be mapped incorrectly, often in repetitive regions, leading to false variant calls.
MQRankSum	< -12.5	Measures if the mapping qualities of reads supporting the reference allele are different from those supporting the variant allele.	A large negative value means variant reads have significantly lower MQ than reference reads, suggesting mapping issues.
ReadPosRankSum	< -8.0	Measures if the variant tends to occur toward one end of the sequence reads (e.g., always near the start/end).	Variants clustered at the ends of reads are usually artifacts caused by sequencing errors near the read termination points.
