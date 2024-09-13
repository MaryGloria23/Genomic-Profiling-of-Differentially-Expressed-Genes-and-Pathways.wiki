The preliminary workflow is as follows:

### Step 1: Download samples from SRA using `fasterq-dump`
```
samples=$(cat $1)
mkdir -p reads

# for loop
for sample in $samples
do
        echo "Downloading $sample"
        fasterq-dump $sample -O reads
done
```
### Step 2: Perform Quality Checks using `FastQC`
```
mkdir -p fastqcs
samples=$(cat $1)

for i in $samples
do
       if [ -e reads/${i}.fastq ];
       then
               echo "Perfoming fastqc for $i"
               fastqc reads/${i}.fastq  --outdir fastqcs
       else
               echo "No corresponding $i file"
       fi
done

```
### Step 3: Aggregate to generate a statistical report using `MultiQC`
```
multiqc fastqcs -o  fastqcs

```
### Step 4: Trimming low quality reads using `trim-galore` 
```
mkdir -p trimmed

for i in `cat ids.txt`
do                                                                                                                                                                               
     trim_galore -j 8 reads/${i}.fastq -q 20 --length 20 --fastqc -o trimmed
done
```
### Step 5: Quality Check the trimmed Reads with `Multiqc`
```
multiqc trimmed -o trimmed
```

### Step 6: Read mapping: Classical alignment using `hisat2`
```
mkdir -p hisat
mkdir -p reference

# Download the human reference genome
wget -c ftp://ftp.ensembl.org/pub/release-100/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz -O reference/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz

gunzip  reference/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz

# Download the human annotation file
wget -c ftp://ftp.ensembl.org/pub/release-100/gtf/homo_sapiens/Homo_sapiens.GRCh38.100.gtf.gz -O reference/Homo_sapiens.GRCh38.100.gtf.gz

gunzip  reference/Homo_sapiens.GRCh38.100.gtf.gz


#HISAT2 indexing to build the reference genome index
hisat2-build -p 16  reference/Homo_sapiens.GRCh38.dna.primary_assembly.fa reference/Homo_sapiens.GRCh38v3_hisat2.idx

#HISAT2 Alignment
for i in $samples
do
        hisat2 -p 16 -x reference/Homo_sapiens.GRCh38v3_hisat2.idx -U  lungtrimmed/${i}_trimmed.fq.gz | samtools view -Shb > hisat/${i}.bam
        samtools sort hisat/${i}.bam > hisat/${i}_sorted.bam
        samtools index hisat/${i}_sorted.bam
done
```
### Step 7: Quantifying Aligned reads using the Subread package's script `featureCounts`
```
mkdir -p Featurecounts_hisat2

# Set the number of threads
threads=8

# Set the annotation file path
annotation_file="reference/Homo_sapiens.GRCh38.100.gtf"

# Set the output file path
output_file="Featurecounts_hisat2/breasthisat2_counts.txt"

# Set the directory containing the sorted BAM files
bam_dir="hisat"

# Find all sorted BAM files in the directory
bam_files=$(find "$bam_dir" -name "*_sorted.bam")

# Run featureCounts
featureCounts -T "$threads" -a "$annotation_file" -o "$output_file" $bam_files
```
This analysis was done for each cancer including lung cancers, Leukemia and the skin cancers.
