# Lab notebook: caller-agnostic post-filtering

Written automatically by the workflow scripts. Manual notes added with nb_note
appear as "note:" lines; edit freely, but keep the automatic records.
Each section records what was run, with which versions and on which files.

## Manual records (fill in by hand)

- Reference FASTA (name, source URL, download date):
- GIAB benchmark VCF/BED per sample (exact file names, version, URL, download date):
- GIAB stratifications (version, files used):
- Machine (CPU cores, RAM) used for calling and for the analyses:
- Deviations from the workflow, failures and reruns (what and why):
- note: Referência GRCh38 no_alt analysis set descarregada do NCBI a 19/10/2026
- note: Referência: GCA_000001405.15_GRCh38_no_alt_analysis_set (NCBI), 195 sequências, descarregada a 19/10/2026; SDF criado com rtg format (SDF-ID 1c0d530e-544b-41d5-9291-7f3de3387628)
- note: Benchmarks GIAB NISTv4.2.1 GRCh38 (chr1-22) descarregados a 19/10/2026 de ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release: HG001 e HG005 *_benchmark.bed; HG002 *_benchmark_noinconsistent.bed (BED recomendado pelo GIAB para HG002)
- note: Reads 148 pb. Cobertura chr20 original ≈275× (HG001), ≈280× (HG002), ≈190× (HG005). Frações de subamostragem 0.16/0.16/0.24 para ~45× nas três amostras

## run_sample.sh — HG001, chr20

- date: 2026-10-19 21:17:32 WEST
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- sample: HG001
- region: chr20
- subsampling fraction / seed: 0.16 / 42
- threads: 6
- callers: bcftools freebayes
- remote file: `https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/NA12878/NIST_NA12878_HG001_HiSeq_300x/NHGRI_Illumina300X_novoalign_bams/HG001.GRCh38_full_plus_hs38d1_analysis_set_minus_alts.300x.bam`
- file: `/home/ceaul/postfilter/data/ref/GRCh38.fa`  size: 3.0G  md5: `a6da8681616c05eb542f1d91606a7b2f`  modified: 2014-01-11
- file: `/home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz`  size: 121M  md5: `ec61d76ad725d808e3a9e1c8acec402a`  modified: 2021-09-20
- file: `/home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.bed`  size: 15M  md5: `e1ea90c830f981d29a46043eb618e7bf`  modified: 2021-09-20

Tool versions:

```
python: Python 3.11.17
capf: capf 2.0.0.dev0
numpy: 2.4.6
pandas: 3.0.6
scipy: 1.17.1
sklearn: 1.9.1
lightgbm: 4.7.0
pysam: 0.24.1
matplotlib: 3.11.2
samtools: samtools 1.24 Using htslib 1.24 
bcftools/htslib: bcftools 1.24 Using htslib 1.24 
gatk: The Genome Analysis Toolkit (GATK) v4.6.2.0
freebayes: version:  v1.3.10
octopus: octopus version 0.7.4
rtg: Product: RTG Tools 3.13
conda env: capf
```
- exact environment: `results/environment.capf.lock.yml`

### 1. Regional, downsampled BAM

```bash
samtools view -@ 6 -b -s 42.16 -o results/HG001/chr20/bam/HG001.chr20.bam https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/NA12878/NIST_NA12878_HG001_HiSeq_300x/NHGRI_Illumina300X_novoalign_bams/HG001.GRCh38_full_plus_hs38d1_analysis_set_minus_alts.300x.bam chr20
```
- finished: 2026-10-19 21:22:26, duration 4 min 35 s, exit status 0

```bash
samtools index results/HG001/chr20/bam/HG001.chr20.bam
```
- finished: 2026-10-19 21:22:39, duration 0 min 13 s, exit status 0
- mapped reads in chr20: 19290813
- file: `results/HG001/chr20/bam/HG001.chr20.bam`  size: 1.9G  md5: `5492165272166849c9860b45ef67d5c0`  modified: 2026-10-19

### 2. Variant calling (raw, unfiltered)

```bash
bcftools mpileup -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -r 'chr20' -a AD,ADF,ADR,DP,SP --threads 6 -Ou 'results/HG001/chr20/bam/HG001.chr20.bam' | bcftools call -mv -Oz -o 'results/HG001/chr20/calls/bcftools.vcf.gz'
```
- finished: 2026-10-19 21:32:35, duration 9 min 53 s, exit status 0
- bcftools raw records: 123068

```bash
freebayes -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -r 'chr20' 'results/HG001/chr20/bam/HG001.chr20.bam' | bgzip -c > 'results/HG001/chr20/calls/freebayes.vcf.gz'
```
- finished: 2026-10-19 21:48:59, duration 16 min 23 s, exit status 0
- freebayes raw records: 426728

### 3. Normalisation

```bash
bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s 'results/HG001/chr20/calls/bcftools.vcf.gz' -Ou | bcftools sort -Oz -o 'results/HG001/chr20/norm/bcftools.vcf.gz'
```
- finished: 2026-10-19 21:49:03, duration 0 min 1 s, exit status 0

```bash
tabix -f -p vcf results/HG001/chr20/norm/bcftools.vcf.gz
```
- finished: 2026-10-19 21:49:04, duration 0 min 1 s, exit status 0
- bcftools normalised records: 124595

```bash
bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s 'results/HG001/chr20/calls/freebayes.vcf.gz' -Ou | bcftools sort -Oz -o 'results/HG001/chr20/norm/freebayes.vcf.gz'
```
- finished: 2026-10-19 21:49:14, duration 0 min 10 s, exit status 0

```bash
tabix -f -p vcf results/HG001/chr20/norm/freebayes.vcf.gz
```
- finished: 2026-10-19 21:49:14, duration 0 min 0 s, exit status 0
- freebayes normalised records: 456484

### 4. Labelling with vcfeval
- benchmark bases in chr20: 56000154

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG001/chr20/norm/bcftools.vcf.gz -e results/HG001/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 6 -o results/HG001/chr20/vcfeval/bcftools.genotype
```
- finished: 2026-10-19 21:50:05, duration 0 min 48 s, exit status 0

vcfeval summary, bcftools, genotype match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
     None              78327          78688       1320        822     0.9835       0.9896     0.9865
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG001/chr20/norm/bcftools.vcf.gz -e results/HG001/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 6 --squash-ploidy -o results/HG001/chr20/vcfeval/bcftools.allele
```
- finished: 2026-10-19 21:50:49, duration 0 min 44 s, exit status 0

vcfeval summary, bcftools, allele match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
     None              78757          78763       1245        392     0.9844       0.9950     0.9897
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG001/chr20/norm/freebayes.vcf.gz -e results/HG001/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 6 -o results/HG001/chr20/vcfeval/freebayes.genotype
```
- finished: 2026-10-19 21:51:43, duration 0 min 54 s, exit status 0

vcfeval summary, freebayes, genotype match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
     None              78161          77092       2648        988     0.9668       0.9875     0.9770
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG001/chr20/norm/freebayes.vcf.gz -e results/HG001/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 6 --squash-ploidy -o results/HG001/chr20/vcfeval/freebayes.allele
```
- finished: 2026-10-19 21:52:36, duration 0 min 53 s, exit status 0

vcfeval summary, freebayes, allele match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
     None              78831          77241       2499        318     0.9687       0.9960     0.9821
```

### 5. Feature tables

```bash
capf build-table --calls results/HG001/chr20/vcfeval/bcftools.genotype/calls.vcf.gz --baseline results/HG001/chr20/vcfeval/bcftools.genotype/baseline.vcf.gz --caller bcftools --sample-name HG001 --reference /home/ceaul/postfilter/data/ref/GRCh38.fa --bam results/HG001/chr20/bam/HG001.chr20.bam --out results/HG001/chr20/tables/bcftools.tsv.gz
```
- finished: 2026-10-19 22:07:00, duration 14 min 24 s, exit status 0
- bcftools labelled records (TP+FP): 79576

```bash
capf build-table --calls results/HG001/chr20/vcfeval/freebayes.genotype/calls.vcf.gz --baseline results/HG001/chr20/vcfeval/freebayes.genotype/baseline.vcf.gz --caller freebayes --sample-name HG001 --reference /home/ceaul/postfilter/data/ref/GRCh38.fa --bam results/HG001/chr20/bam/HG001.chr20.bam --out results/HG001/chr20/tables/freebayes.tsv.gz
```
- note: VCFs de genoma completo NA12878 (Isaac, hg38, ~50x) recuperados do Google Drive a 19/10/2026: outputallgenomegatk (GATK), outputallgenome (FreeBayes), alloutputoctupus (Octopus), allvariantssamtools (SAMtools)
- file: `/home/ceaul/postfilter/data/wgs/allvariantssamtools.vcf.gz`  size: 174M  md5: `f35e3e8c60bae18fe58a95a394c7c666`  modified: 2026-10-19
- file: `/home/ceaul/postfilter/data/wgs/outputallgenome.vcf.gz`  size: 1.1G  md5: `b1a01398e70c0a98bd441942ee70bb80`  modified: 2026-08-19
- file: `/home/ceaul/postfilter/data/wgs/outputallgenomegatk.vcf.gz`  size: 179M  md5: `0149a653f0d811f78aa1860bc36741c5`  modified: 2026-08-19
- file: `/home/ceaul/postfilter/data/wgs/alloutputoctupus.vcf.gz`  size: 93M  md5: `21b55249a6779799cd1d0d2bc45e0079`  modified: 2026-08-19
- finished: 2026-10-19 22:21:22, duration 14 min 21 s, exit status 0
- freebayes labelled records (TP+FP): 79247
- note: run_sample.sh finished for HG001

## run_sample.sh — HG001, chr20

- date: 2026-10-20 10:03:43 WEST
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- sample: HG001
- region: chr20
- subsampling fraction / seed: 0.16 / 42
- threads: 6
- callers: gatk freebayes bcftools octopus
- remote file: `https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/NA12878/NIST_NA12878_HG001_HiSeq_300x/NHGRI_Illumina300X_novoalign_bams/HG001.GRCh38_full_plus_hs38d1_analysis_set_minus_alts.300x.bam`
- file: `/home/ceaul/postfilter/data/ref/GRCh38.fa`  size: 3.0G  md5: `a6da8681616c05eb542f1d91606a7b2f`  modified: 2014-01-11
- file: `/home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz`  size: 121M  md5: `ec61d76ad725d808e3a9e1c8acec402a`  modified: 2021-09-20
- file: `/home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.bed`  size: 15M  md5: `e1ea90c830f981d29a46043eb618e7bf`  modified: 2021-09-20

Tool versions:

```
python: Python 3.11.17
capf: capf 2.0.0.dev0
numpy: 2.4.6
pandas: 3.0.6
scipy: 1.17.1
sklearn: 1.9.1
lightgbm: 4.7.0
pysam: 0.24.1
matplotlib: 3.11.2
samtools: samtools 1.24 Using htslib 1.24 
bcftools/htslib: bcftools 1.24 Using htslib 1.24 
gatk: The Genome Analysis Toolkit (GATK) v4.6.2.0
freebayes: version:  v1.3.10
octopus: octopus version 0.7.4
rtg: Product: RTG Tools 3.13
conda env: capf
```
- exact environment: `results/environment.capf.lock.yml`

### 1. Regional, downsampled BAM
- note: BAM already present, not regenerated
- mapped reads in chr20: 19290813
- file: `results/HG001/chr20/bam/HG001.chr20.bam`  size: 1.9G  md5: `5492165272166849c9860b45ef67d5c0`  modified: 2026-10-19

### 2. Variant calling (raw, unfiltered)

```bash
gatk --java-options -Xmx8g HaplotypeCaller -R /home/ceaul/postfilter/data/ref/GRCh38.fa -I results/HG001/chr20/bam/HG001.chr20.bam -L chr20 -A StrandBiasBySample --native-pair-hmm-threads 6 -O results/HG001/chr20/calls/gatk.vcf.gz
```
- finished: 2026-10-20 10:04:10, duration 0 min 3 s, exit status 3

## run_sample.sh — HG001, chr20

- date: 2026-10-20 10:51:56 WEST
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- sample: HG001
- region: chr20
- subsampling fraction / seed: 0.16 / 42
- threads: 6
- callers: gatk freebayes bcftools octopus
- remote file: `https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/NA12878/NIST_NA12878_HG001_HiSeq_300x/NHGRI_Illumina300X_novoalign_bams/HG001.GRCh38_full_plus_hs38d1_analysis_set_minus_alts.300x.bam`
- file: `/home/ceaul/postfilter/data/ref/GRCh38.fa`  size: 3.0G  md5: `a6da8681616c05eb542f1d91606a7b2f`  modified: 2014-01-11
- file: `/home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz`  size: 121M  md5: `ec61d76ad725d808e3a9e1c8acec402a`  modified: 2021-09-20
- file: `/home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.bed`  size: 15M  md5: `e1ea90c830f981d29a46043eb618e7bf`  modified: 2021-09-20

Tool versions:

```
python: Python 3.11.17
capf: capf 2.0.0.dev0
numpy: 2.4.6
pandas: 3.0.6
scipy: 1.17.1
sklearn: 1.9.1
lightgbm: 4.7.0
pysam: 0.24.1
matplotlib: 3.11.2
samtools: samtools 1.24 Using htslib 1.24 
bcftools/htslib: bcftools 1.24 Using htslib 1.24 
gatk: The Genome Analysis Toolkit (GATK) v4.6.2.0
freebayes: version:  v1.3.10
octopus: octopus version 0.7.4
rtg: Product: RTG Tools 3.13
conda env: capf
```
- exact environment: `results/environment.capf.lock.yml`

### 1. Regional, downsampled BAM
- note: BAM already present, not regenerated
- note: BAM has no read group with SM; adding @RG ID:HG001 SM:HG001 (reads unchanged)

```bash
samtools addreplacerg -@ 6 -m overwrite_all -r ID:HG001 -r SM:HG001 -r PL:ILLUMINA -r LB:HG001 -o results/HG001/chr20/bam/HG001.chr20.bam.rg.bam results/HG001/chr20/bam/HG001.chr20.bam
```
- finished: 2026-10-20 10:52:54, duration 0 min 37 s, exit status 0

```bash
samtools index results/HG001/chr20/bam/HG001.chr20.bam
```
- finished: 2026-10-20 10:53:09, duration 0 min 15 s, exit status 0
- mapped reads in chr20: 19290813
- file: `results/HG001/chr20/bam/HG001.chr20.bam`  size: 1.9G  md5: `83c9132f505d109ede3abe0a71662125`  modified: 2026-10-20

### 2. Variant calling (raw, unfiltered)

```bash
gatk --java-options -Xmx8g HaplotypeCaller -R /home/ceaul/postfilter/data/ref/GRCh38.fa -I results/HG001/chr20/bam/HG001.chr20.bam -L chr20 -A StrandBiasBySample --native-pair-hmm-threads 6 -O results/HG001/chr20/calls/gatk.vcf.gz
```
- finished: 2026-10-20 11:20:57, duration 27 min 44 s, exit status 0
- gatk raw records: 127432
- note: freebayes calls already present, not regenerated
- freebayes raw records: 426728
- note: bcftools calls already present, not regenerated
- bcftools raw records: 123068

```bash
conda run --no-capture-output -n octopus octopus -R /home/ceaul/postfilter/data/ref/GRCh38.fa -I results/HG001/chr20/bam/HG001.chr20.bam -T chr20 --threads 6 -o results/HG001/chr20/calls/octopus.vcf.gz
```
- finished: 2026-10-20 13:45:56, duration 144 min 55 s, exit status 0
- octopus raw records: 123301

### 3. Normalisation

```bash
bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s 'results/HG001/chr20/calls/gatk.vcf.gz' -Ou | bcftools sort -Oz -o 'results/HG001/chr20/norm/gatk.vcf.gz'
```
- finished: 2026-10-20 13:45:58, duration 0 min 2 s, exit status 0

```bash
tabix -f -p vcf results/HG001/chr20/norm/gatk.vcf.gz
```
- finished: 2026-10-20 13:45:58, duration 0 min 0 s, exit status 0
- gatk normalised records: 129205

```bash
bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s 'results/HG001/chr20/calls/freebayes.vcf.gz' -Ou | bcftools sort -Oz -o 'results/HG001/chr20/norm/freebayes.vcf.gz'
```
- finished: 2026-10-20 13:46:07, duration 0 min 9 s, exit status 0

```bash
tabix -f -p vcf results/HG001/chr20/norm/freebayes.vcf.gz
```
- finished: 2026-10-20 13:46:08, duration 0 min 1 s, exit status 0
- freebayes normalised records: 456484

```bash
bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s 'results/HG001/chr20/calls/bcftools.vcf.gz' -Ou | bcftools sort -Oz -o 'results/HG001/chr20/norm/bcftools.vcf.gz'
```
- finished: 2026-10-20 13:46:13, duration 0 min 2 s, exit status 0

```bash
tabix -f -p vcf results/HG001/chr20/norm/bcftools.vcf.gz
```
- finished: 2026-10-20 13:46:13, duration 0 min 0 s, exit status 0
- bcftools normalised records: 124595

```bash
bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s 'results/HG001/chr20/calls/octopus.vcf.gz' -Ou | bcftools sort -Oz -o 'results/HG001/chr20/norm/octopus.vcf.gz'
```
- finished: 2026-10-20 13:46:14, duration 0 min 1 s, exit status 0

```bash
tabix -f -p vcf results/HG001/chr20/norm/octopus.vcf.gz
```
- finished: 2026-10-20 13:46:14, duration 0 min 0 s, exit status 0
- octopus normalised records: 125904

### 4. Labelling with vcfeval
- benchmark bases in chr20: 56000154

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG001/chr20/norm/gatk.vcf.gz -e results/HG001/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 6 -o results/HG001/chr20/vcfeval/gatk.genotype
```
- finished: 2026-10-20 13:47:01, duration 0 min 47 s, exit status 0

vcfeval summary, gatk, genotype match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
    3.000              78552          78909       1072        597     0.9866       0.9925     0.9895
     None              78555          78912       1079        594     0.9865       0.9925     0.9895
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG001/chr20/norm/gatk.vcf.gz -e results/HG001/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 6 --squash-ploidy -o results/HG001/chr20/vcfeval/gatk.allele
```
- finished: 2026-10-20 13:47:46, duration 0 min 45 s, exit status 0

vcfeval summary, gatk, allele match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
    0.000              78797          78796       1195        352     0.9851       0.9956     0.9903
     None              78797          78796       1195        352     0.9851       0.9956     0.9903
```
- note: vcfeval freebayes (genotype) already present, not rerun
- note: vcfeval freebayes (allele) already present, not rerun
- note: vcfeval bcftools (genotype) already present, not rerun
- note: vcfeval bcftools (allele) already present, not rerun

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG001/chr20/norm/octopus.vcf.gz -e results/HG001/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 6 -o results/HG001/chr20/vcfeval/octopus.genotype
```
- finished: 2026-10-20 13:48:30, duration 0 min 44 s, exit status 0

vcfeval summary, octopus, genotype match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
   25.000              78490          78985        798        659     0.9900       0.9917     0.9908
     None              78615          79123       1144        534     0.9857       0.9933     0.9895
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG001/chr20/norm/octopus.vcf.gz -e results/HG001/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 6 --squash-ploidy -o results/HG001/chr20/vcfeval/octopus.allele
```
- finished: 2026-10-20 13:49:14, duration 0 min 44 s, exit status 0

vcfeval summary, octopus, allele match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
   25.000              78706          78835        948        443     0.9881       0.9944     0.9913
     None              78847          78982       1285        302     0.9840       0.9962     0.9901
```

### 5. Feature tables

```bash
capf build-table --calls results/HG001/chr20/vcfeval/gatk.genotype/calls.vcf.gz --baseline results/HG001/chr20/vcfeval/gatk.genotype/baseline.vcf.gz --caller gatk --sample-name HG001 --reference /home/ceaul/postfilter/data/ref/GRCh38.fa --bam results/HG001/chr20/bam/HG001.chr20.bam --out results/HG001/chr20/tables/gatk.tsv.gz
```
- finished: 2026-10-20 14:01:56, duration 12 min 42 s, exit status 0
- gatk labelled records (TP+FP): 79991

```bash
capf build-table --calls results/HG001/chr20/vcfeval/freebayes.genotype/calls.vcf.gz --baseline results/HG001/chr20/vcfeval/freebayes.genotype/baseline.vcf.gz --caller freebayes --sample-name HG001 --reference /home/ceaul/postfilter/data/ref/GRCh38.fa --bam results/HG001/chr20/bam/HG001.chr20.bam --out results/HG001/chr20/tables/freebayes.tsv.gz
```
- finished: 2026-10-20 14:15:10, duration 13 min 14 s, exit status 0
- freebayes labelled records (TP+FP): 79740

```bash
capf build-table --calls results/HG001/chr20/vcfeval/bcftools.genotype/calls.vcf.gz --baseline results/HG001/chr20/vcfeval/bcftools.genotype/baseline.vcf.gz --caller bcftools --sample-name HG001 --reference /home/ceaul/postfilter/data/ref/GRCh38.fa --bam results/HG001/chr20/bam/HG001.chr20.bam --out results/HG001/chr20/tables/bcftools.tsv.gz
```
- finished: 2026-10-20 14:28:07, duration 12 min 56 s, exit status 0
- bcftools labelled records (TP+FP): 80008

```bash
capf build-table --calls results/HG001/chr20/vcfeval/octopus.genotype/calls.vcf.gz --baseline results/HG001/chr20/vcfeval/octopus.genotype/baseline.vcf.gz --caller octopus --sample-name HG001 --reference /home/ceaul/postfilter/data/ref/GRCh38.fa --bam results/HG001/chr20/bam/HG001.chr20.bam --out results/HG001/chr20/tables/octopus.tsv.gz
```
- finished: 2026-10-20 14:39:45, duration 11 min 38 s, exit status 0
- octopus labelled records (TP+FP): 80267
- note: run_sample.sh finished for HG001

## Verificação rápida HG001 chr20 (LR, LGB; native vs agnostic)

- date: 2026-10-20 16:38:55 WEST
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf

```bash
capf evaluate --tables results/HG001/chr20/tables/gatk.tsv.gz results/HG001/chr20/tables/freebayes.tsv.gz results/HG001/chr20/tables/bcftools.tsv.gz results/HG001/chr20/tables/octopus.tsv.gz --missed results/HG001/chr20/tables/gatk.missed_by_caller.json results/HG001/chr20/tables/freebayes.missed_by_caller.json results/HG001/chr20/tables/bcftools.missed_by_caller.json results/HG001/chr20/tables/octopus.missed_by_caller.json --config config/quick.yaml --out results/quick_HG001_chr20
```
- finished: 2026-10-20 16:48:19, duration 9 min 24 s, exit status 0

## Avaliação completa HG001 chr20 (default.yaml)

- date: 2026-10-20 16:50:27 WEST
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf

```bash
capf audit-tags results/HG001/chr20/tables/gatk.feature_sources.tsv results/HG001/chr20/tables/freebayes.feature_sources.tsv results/HG001/chr20/tables/bcftools.feature_sources.tsv results/HG001/chr20/tables/octopus.feature_sources.tsv --out results/analysis_HG001_chr20/availability.tsv
```
- finished: 2026-10-20 16:50:29, duration 0 min 2 s, exit status 0

```bash
capf evaluate --tables results/HG001/chr20/tables/gatk.tsv.gz results/HG001/chr20/tables/freebayes.tsv.gz results/HG001/chr20/tables/bcftools.tsv.gz results/HG001/chr20/tables/octopus.tsv.gz --missed results/HG001/chr20/tables/gatk.missed_by_caller.json results/HG001/chr20/tables/freebayes.missed_by_caller.json results/HG001/chr20/tables/bcftools.missed_by_caller.json results/HG001/chr20/tables/octopus.missed_by_caller.json --config config/default.yaml --out results/analysis_HG001_chr20/eval
```
- finished: 2026-10-20 23:51:00, duration 420 min 31 s, exit status 0

```bash
capf transfer --tables results/HG001/chr20/tables/gatk.tsv.gz results/HG001/chr20/tables/freebayes.tsv.gz results/HG001/chr20/tables/bcftools.tsv.gz results/HG001/chr20/tables/octopus.tsv.gz --test-chroms 20:32000001- --feature-sets harmonized agnostic_vcf agnostic --config config/default.yaml --out results/analysis_HG001_chr20/transfer
```
- finished: 2026-10-21 00:44:30, duration 53 min 30 s, exit status 0

```bash
capf figures --eval results/analysis_HG001_chr20/eval --transfer results/analysis_HG001_chr20/transfer --sources results/HG001/chr20/tables/bcftools.feature_sources.tsv results/HG001/chr20/tables/freebayes.feature_sources.tsv results/HG001/chr20/tables/gatk.feature_sources.tsv results/HG001/chr20/tables/octopus.feature_sources.tsv --out results/analysis_HG001_chr20/figures
```
- finished: 2026-10-21 00:44:40, duration 0 min 10 s, exit status 0

## Atualização do código para a 2.ª ronda

- date: 2026-12-04 11:06:47 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf

```bash
unzip -o /home/ceaul/Downloads/capf_v2_rascunho.zip -d /home/ceaul/postfilter
```
- finished: 2026-12-04 11:06:47, duration 0 min 0 s, exit status 9

## Atualização do código para a 2.ª ronda

- date: 2026-12-04 11:07:52 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: cf18f60
- note: capf_v2_rascunho.zip instalado a 04/12/2026 (annotate-strat, conjuntos evidence/rank, limiares SNP/indel, contrastes pré-especificados, run_all.sh); pytest: 35 passed
- commit do código: cf18f60
- commit do código: cf18f60

```bash
wget -q -P /home/ceaul/postfilter/data/strat https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/GRCh38@all/Mappability/GRCh38_lowmappabilityall.bed.gz https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/GRCh38@all/SegmentalDuplications/GRCh38_segdups.bed.gz https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/GRCh38@all/LowComplexity/GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5.bed.gz https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/GRCh38@all/LowComplexity/GRCh38_AllTandemRepeats.bed.gz
```
- finished: 2026-12-04 11:12:04, duration 0 min 6 s, exit status 0
- note: Estratificações GIAB v3.6 GRCh38 descarregadas a 04/12/2026: lowmappabilityall, segdups, AllHomopolymers_ge7bp_imperfectge11bp_slop5, AllTandemRepeats
- file: `/home/ceaul/postfilter/data/strat/GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5.bed.gz`  size: 24M  md5: `e4ff8193cf3a1f87b3f75b11d1bfc6d7`  modified: 2025-04-24
- file: `/home/ceaul/postfilter/data/strat/GRCh38_AllTandemRepeats.bed.gz`  size: 8.9M  md5: `d27d2b4e43e46a724da4934333cf0367`  modified: 2025-04-24
- file: `/home/ceaul/postfilter/data/strat/GRCh38_lowmappabilityall.bed.gz`  size: 4.3M  md5: `8a78766bb99abf1d25a5b307d49a0324`  modified: 2025-04-24
- file: `/home/ceaul/postfilter/data/strat/GRCh38_segdups.bed.gz`  size: 64K  md5: `72ec3f7db18ef9318c64b1df271703fe`  modified: 2025-04-24
- commit do código: 9786fc2

```bash
wget -q -P /home/ceaul/postfilter/data/strat https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/GRCh38@all/Mappability/GRCh38_lowmappabilityall.bed.gz https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/GRCh38@all/SegmentalDuplications/GRCh38_segdups.bed.gz https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/GRCh38@all/LowComplexity/GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5.bed.gz https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/GRCh38@all/LowComplexity/GRCh38_AllTandemRepeats.bed.gz
```
- finished: 2026-12-04 11:13:21, duration 0 min 6 s, exit status 0
- note: Estratificações GIAB v3.6 GRCh38 descarregadas a 04/12/2026: lowmappabilityall, segdups, AllHomopolymers_ge7bp_imperfectge11bp_slop5, AllTandemRepeats
- file: `/home/ceaul/postfilter/data/strat/GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5.bed.gz`  size: 24M  md5: `e4ff8193cf3a1f87b3f75b11d1bfc6d7`  modified: 2025-04-24
- file: `/home/ceaul/postfilter/data/strat/GRCh38_AllTandemRepeats.bed.gz`  size: 8.9M  md5: `d27d2b4e43e46a724da4934333cf0367`  modified: 2025-04-24
- file: `/home/ceaul/postfilter/data/strat/GRCh38_lowmappabilityall.bed.gz`  size: 4.3M  md5: `8a78766bb99abf1d25a5b307d49a0324`  modified: 2025-04-24
- file: `/home/ceaul/postfilter/data/strat/GRCh38_segdups.bed.gz`  size: 64K  md5: `72ec3f7db18ef9318c64b1df271703fe`  modified: 2025-04-24

## run_all.sh (call)

- date: 2026-12-04 11:14:39 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: 9786fc2

Tool versions:

```
python: Python 3.11.17
capf: capf 2.0.0.dev0
numpy: 2.4.6
pandas: 3.0.6
scipy: 1.17.1
sklearn: 1.9.1
lightgbm: 4.7.0
pysam: 0.24.1
matplotlib: 3.11.2
samtools: samtools 1.24 Using htslib 1.24 
bcftools/htslib: bcftools 1.24 Using htslib 1.24 
gatk: The Genome Analysis Toolkit (GATK) v4.6.2.0
freebayes: version:  v1.3.10
octopus: not found
rtg: Product: RTG Tools 3.13
conda env: capf
```
- exact environment: `results/environment.capf.lock.yml`

### Stage: call

## run_sample.sh — HG002, chr20

- date: 2026-12-04 11:14:53 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: 9786fc2
- sample: HG002
- region: chr20
- subsampling fraction / seed: 0.16 / 42
- threads: 6
- callers: gatk freebayes bcftools octopus
- remote file: `https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/NIST_HiSeq_HG002_Homogeneity-10953946/NHGRI_Illumina300X_AJtrio_novoalign_bams/HG002.GRCh38.300x.bam`
- file: `/home/ceaul/postfilter/data/ref/GRCh38.fa`  size: 3.0G  md5: `a6da8681616c05eb542f1d91606a7b2f`  modified: 2014-01-11
- file: `/home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz`  size: 150M  md5: `dc750b3807d4af1f7ffec852e9c2f771`  modified: 2020-12-07
- file: `/home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed`  size: 11M  md5: `97265e922a97c69a0391cf3f92a89b8b`  modified: 2020-12-04

Tool versions:

```
python: Python 3.11.17
capf: capf 2.0.0.dev0
numpy: 2.4.6
pandas: 3.0.6
scipy: 1.17.1
sklearn: 1.9.1
lightgbm: 4.7.0
pysam: 0.24.1
matplotlib: 3.11.2
samtools: samtools 1.24 Using htslib 1.24 
bcftools/htslib: bcftools 1.24 Using htslib 1.24 
gatk: The Genome Analysis Toolkit (GATK) v4.6.2.0
freebayes: version:  v1.3.10
octopus: octopus version 0.7.4
rtg: Product: RTG Tools 3.13
conda env: capf
```
- exact environment: `results/environment.capf.lock.yml`

### 1. Regional, downsampled BAM

```bash
samtools view -@ 6 -b -s 42.16 -o results/HG002/chr20/bam/HG002.chr20.bam https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/NIST_HiSeq_HG002_Homogeneity-10953946/NHGRI_Illumina300X_AJtrio_novoalign_bams/HG002.GRCh38.300x.bam chr20
```
- finished: 2026-12-04 11:22:49, duration 7 min 23 s, exit status 0

```bash
samtools index results/HG002/chr20/bam/HG002.chr20.bam
```
- finished: 2026-12-04 11:23:03, duration 0 min 14 s, exit status 0
- note: BAM has no read group with SM; adding @RG ID:HG002 SM:HG002 (reads unchanged)

```bash
samtools addreplacerg -@ 6 -m overwrite_all -r ID:HG002 -r SM:HG002 -r PL:ILLUMINA -r LB:HG002 -o results/HG002/chr20/bam/HG002.chr20.bam.rg.bam results/HG002/chr20/bam/HG002.chr20.bam
```
- finished: 2026-12-04 11:23:58, duration 0 min 55 s, exit status 0

```bash
samtools index results/HG002/chr20/bam/HG002.chr20.bam
```
- finished: 2026-12-04 11:24:12, duration 0 min 14 s, exit status 0
- mapped reads in chr20: 19693099
- file: `results/HG002/chr20/bam/HG002.chr20.bam`  size: 1.9G  md5: `50d6bb97f0711d69046505f144a688b1`  modified: 2026-12-04

### 2. Variant calling (raw, unfiltered)

```bash
gatk --java-options -Xmx8g HaplotypeCaller -R /home/ceaul/postfilter/data/ref/GRCh38.fa -I results/HG002/chr20/bam/HG002.chr20.bam -L chr20 -A StrandBiasBySample --native-pair-hmm-threads 6 -O results/HG002/chr20/calls/gatk.vcf.gz
```
- finished: 2026-12-04 12:02:37, duration 38 min 20 s, exit status 0
- gatk raw records: 128899

```bash
freebayes -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -r 'chr20' 'results/HG002/chr20/bam/HG002.chr20.bam' | bgzip -c > 'results/HG002/chr20/calls/freebayes.vcf.gz'
```
- finished: 2026-12-04 12:23:07, duration 20 min 29 s, exit status 0
- freebayes raw records: 421970

```bash
bcftools mpileup -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -r 'chr20' -a AD,ADF,ADR,DP,SP --threads 6 -Ou 'results/HG002/chr20/bam/HG002.chr20.bam' | bcftools call -mv -Oz -o 'results/HG002/chr20/calls/bcftools.vcf.gz'
```
- finished: 2026-12-04 12:34:04, duration 10 min 53 s, exit status 0
- bcftools raw records: 124328

```bash
conda run --no-capture-output -n octopus octopus -R /home/ceaul/postfilter/data/ref/GRCh38.fa -I results/HG002/chr20/bam/HG002.chr20.bam -T chr20 --threads 6 -o results/HG002/chr20/calls/octopus.vcf.gz
```
- finished: 2026-12-04 15:59:10, duration 205 min 6 s, exit status 0
- octopus raw records: 124942

### 3. Normalisation

```bash
bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s 'results/HG002/chr20/calls/gatk.vcf.gz' -Ou | bcftools sort -Oz -o 'results/HG002/chr20/norm/gatk.vcf.gz'
```
- finished: 2026-12-04 15:59:12, duration 0 min 1 s, exit status 0

```bash
tabix -f -p vcf results/HG002/chr20/norm/gatk.vcf.gz
```
- finished: 2026-12-04 15:59:12, duration 0 min 0 s, exit status 0
- gatk normalised records: 130802

```bash
bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s 'results/HG002/chr20/calls/freebayes.vcf.gz' -Ou | bcftools sort -Oz -o 'results/HG002/chr20/norm/freebayes.vcf.gz'
```
- finished: 2026-12-04 15:59:23, duration 0 min 10 s, exit status 0

```bash
tabix -f -p vcf results/HG002/chr20/norm/freebayes.vcf.gz
```
- finished: 2026-12-04 15:59:24, duration 0 min 1 s, exit status 0
- freebayes normalised records: 451562

```bash
bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s 'results/HG002/chr20/calls/bcftools.vcf.gz' -Ou | bcftools sort -Oz -o 'results/HG002/chr20/norm/bcftools.vcf.gz'
```
- finished: 2026-12-04 15:59:29, duration 0 min 2 s, exit status 0

```bash
tabix -f -p vcf results/HG002/chr20/norm/bcftools.vcf.gz
```
- finished: 2026-12-04 15:59:29, duration 0 min 0 s, exit status 0
- bcftools normalised records: 125956

```bash
bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s 'results/HG002/chr20/calls/octopus.vcf.gz' -Ou | bcftools sort -Oz -o 'results/HG002/chr20/norm/octopus.vcf.gz'
```
- finished: 2026-12-04 15:59:30, duration 0 min 1 s, exit status 0

```bash
tabix -f -p vcf results/HG002/chr20/norm/octopus.vcf.gz
```
- finished: 2026-12-04 15:59:30, duration 0 min 0 s, exit status 0
- octopus normalised records: 127789

### 4. Labelling with vcfeval
- benchmark bases in chr20: 56916239

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG002/chr20/norm/gatk.vcf.gz -e results/HG002/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 6 -o results/HG002/chr20/vcfeval/gatk.genotype
```
- finished: 2026-12-04 16:00:53, duration 1 min 22 s, exit status 0

vcfeval summary, gatk, genotype match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
    3.000              81877          82357       1110        712     0.9867       0.9914     0.9890
     None              81880          82360       1118        709     0.9866       0.9914     0.9890
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG002/chr20/norm/gatk.vcf.gz -e results/HG002/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 6 --squash-ploidy -o results/HG002/chr20/vcfeval/gatk.allele
```
- finished: 2026-12-04 16:02:13, duration 1 min 20 s, exit status 0

vcfeval summary, gatk, allele match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
    0.000              82186          82186       1292        403     0.9845       0.9951     0.9898
     None              82186          82186       1292        403     0.9845       0.9951     0.9898
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG002/chr20/norm/freebayes.vcf.gz -e results/HG002/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 6 -o results/HG002/chr20/vcfeval/freebayes.genotype
```
- finished: 2026-12-04 16:03:42, duration 1 min 29 s, exit status 0

vcfeval summary, freebayes, genotype match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
     None              81364          80387       3115       1225     0.9627       0.9852     0.9738
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG002/chr20/norm/freebayes.vcf.gz -e results/HG002/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 6 --squash-ploidy -o results/HG002/chr20/vcfeval/freebayes.allele
```
- finished: 2026-12-04 16:05:12, duration 1 min 30 s, exit status 0

vcfeval summary, freebayes, allele match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
     None              82228          80573       2928        361     0.9649       0.9956     0.9800
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG002/chr20/norm/bcftools.vcf.gz -e results/HG002/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 6 -o results/HG002/chr20/vcfeval/bcftools.genotype
```
- finished: 2026-12-04 16:06:33, duration 1 min 21 s, exit status 0

vcfeval summary, bcftools, genotype match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
     None              81508          81991       1535       1081     0.9816       0.9869     0.9843
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG002/chr20/norm/bcftools.vcf.gz -e results/HG002/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 6 --squash-ploidy -o results/HG002/chr20/vcfeval/bcftools.allele
```
- finished: 2026-12-04 16:07:55, duration 1 min 22 s, exit status 0

vcfeval summary, bcftools, allele match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
     None              82104          82115       1411        485     0.9831       0.9941     0.9886
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG002/chr20/norm/octopus.vcf.gz -e results/HG002/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 6 -o results/HG002/chr20/vcfeval/octopus.genotype
```
- finished: 2026-12-04 16:09:14, duration 1 min 19 s, exit status 0

vcfeval summary, octopus, genotype match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
   21.000              81857          82542        890        732     0.9893       0.9911     0.9902
     None              81968          82667       1227        621     0.9854       0.9925     0.9889
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG002/chr20/norm/octopus.vcf.gz -e results/HG002/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 6 --squash-ploidy -o results/HG002/chr20/vcfeval/octopus.allele
```
- finished: 2026-12-04 16:10:34, duration 1 min 20 s, exit status 0

vcfeval summary, octopus, allele match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
   21.000              82117          82298       1134        472     0.9864       0.9943     0.9903
     None              82253          82441       1453        336     0.9827       0.9959     0.9893
```

### 5. Feature tables

```bash
capf build-table --calls results/HG002/chr20/vcfeval/gatk.genotype/calls.vcf.gz --baseline results/HG002/chr20/vcfeval/gatk.genotype/baseline.vcf.gz --caller gatk --sample-name HG002 --reference /home/ceaul/postfilter/data/ref/GRCh38.fa --bam results/HG002/chr20/bam/HG002.chr20.bam --out results/HG002/chr20/tables/gatk.tsv.gz
```
- finished: 2026-12-04 16:25:55, duration 15 min 21 s, exit status 0
- gatk labelled records (TP+FP): 83478

```bash
capf build-table --calls results/HG002/chr20/vcfeval/freebayes.genotype/calls.vcf.gz --baseline results/HG002/chr20/vcfeval/freebayes.genotype/baseline.vcf.gz --caller freebayes --sample-name HG002 --reference /home/ceaul/postfilter/data/ref/GRCh38.fa --bam results/HG002/chr20/bam/HG002.chr20.bam --out results/HG002/chr20/tables/freebayes.tsv.gz
```
- finished: 2026-12-04 16:41:20, duration 15 min 24 s, exit status 0
- freebayes labelled records (TP+FP): 83502

```bash
capf build-table --calls results/HG002/chr20/vcfeval/bcftools.genotype/calls.vcf.gz --baseline results/HG002/chr20/vcfeval/bcftools.genotype/baseline.vcf.gz --caller bcftools --sample-name HG002 --reference /home/ceaul/postfilter/data/ref/GRCh38.fa --bam results/HG002/chr20/bam/HG002.chr20.bam --out results/HG002/chr20/tables/bcftools.tsv.gz
```
- finished: 2026-12-04 16:56:57, duration 15 min 36 s, exit status 0
- bcftools labelled records (TP+FP): 83526

```bash
capf build-table --calls results/HG002/chr20/vcfeval/octopus.genotype/calls.vcf.gz --baseline results/HG002/chr20/vcfeval/octopus.genotype/baseline.vcf.gz --caller octopus --sample-name HG002 --reference /home/ceaul/postfilter/data/ref/GRCh38.fa --bam results/HG002/chr20/bam/HG002.chr20.bam --out results/HG002/chr20/tables/octopus.tsv.gz
```
- finished: 2026-12-04 17:10:59, duration 14 min 2 s, exit status 0
- octopus labelled records (TP+FP): 83894
- note: run_sample.sh finished for HG002

## run_sample.sh — HG005, chr20

- date: 2026-12-04 17:10:59 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: 9786fc2
- sample: HG005
- region: chr20
- subsampling fraction / seed: 0.24 / 42
- threads: 6
- callers: gatk freebayes bcftools octopus
- remote file: `https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/ChineseTrio/HG005_NA24631_son/HG005_NA24631_son_HiSeq_300x/NHGRI_Illumina300X_Chinesetrio_novoalign_bams/HG005.GRCh38_full_plus_hs38d1_analysis_set_minus_alts.300x.bam`
- file: `/home/ceaul/postfilter/data/ref/GRCh38.fa`  size: 3.0G  md5: `a6da8681616c05eb542f1d91606a7b2f`  modified: 2014-01-11
- file: `/home/ceaul/postfilter/data/giab/HG005_GRCh38_1_22_v4.2.1_benchmark.vcf.gz`  size: 133M  md5: `35fe853b7e8d979daa91033ed6863e98`  modified: 2021-09-20
- file: `/home/ceaul/postfilter/data/giab/HG005_GRCh38_1_22_v4.2.1_benchmark.bed`  size: 18M  md5: `f06ec2339592168a75ad4236b87cb2a3`  modified: 2021-09-20

Tool versions:

```
python: Python 3.11.17
capf: capf 2.0.0.dev0
numpy: 2.4.6
pandas: 3.0.6
scipy: 1.17.1
sklearn: 1.9.1
lightgbm: 4.7.0
pysam: 0.24.1
matplotlib: 3.11.2
samtools: samtools 1.24 Using htslib 1.24 
bcftools/htslib: bcftools 1.24 Using htslib 1.24 
gatk: The Genome Analysis Toolkit (GATK) v4.6.2.0
freebayes: version:  v1.3.10
octopus: octopus version 0.7.4
rtg: Product: RTG Tools 3.13
conda env: capf
```
- exact environment: `results/environment.capf.lock.yml`

### 1. Regional, downsampled BAM

```bash
samtools view -@ 6 -b -s 42.24 -o results/HG005/chr20/bam/HG005.chr20.bam https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/ChineseTrio/HG005_NA24631_son/HG005_NA24631_son_HiSeq_300x/NHGRI_Illumina300X_Chinesetrio_novoalign_bams/HG005.GRCh38_full_plus_hs38d1_analysis_set_minus_alts.300x.bam chr20
```
- finished: 2026-12-04 17:20:15, duration 8 min 55 s, exit status 0

```bash
samtools index results/HG005/chr20/bam/HG005.chr20.bam
```
- finished: 2026-12-04 17:20:37, duration 0 min 22 s, exit status 0
- note: BAM has no read group with SM; adding @RG ID:HG005 SM:HG005 (reads unchanged)

```bash
samtools addreplacerg -@ 6 -m overwrite_all -r ID:HG005 -r SM:HG005 -r PL:ILLUMINA -r LB:HG005 -o results/HG005/chr20/bam/HG005.chr20.bam.rg.bam results/HG005/chr20/bam/HG005.chr20.bam
```
- finished: 2026-12-04 17:21:50, duration 1 min 13 s, exit status 0

```bash
samtools index results/HG005/chr20/bam/HG005.chr20.bam
```
- finished: 2026-12-04 17:22:13, duration 0 min 22 s, exit status 0
- mapped reads in chr20: 19786825
- file: `results/HG005/chr20/bam/HG005.chr20.bam`  size: 3.1G  md5: `6010f3db590b1cce982cd198061866b2`  modified: 2026-12-04

### 2. Variant calling (raw, unfiltered)

```bash
gatk --java-options -Xmx8g HaplotypeCaller -R /home/ceaul/postfilter/data/ref/GRCh38.fa -I results/HG005/chr20/bam/HG005.chr20.bam -L chr20 -A StrandBiasBySample --native-pair-hmm-threads 6 -O results/HG005/chr20/calls/gatk.vcf.gz
```
- finished: 2026-12-04 18:37:11, duration 74 min 52 s, exit status 0
- gatk raw records: 126471

```bash
freebayes -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -r 'chr20' 'results/HG005/chr20/bam/HG005.chr20.bam' | bgzip -c > 'results/HG005/chr20/calls/freebayes.vcf.gz'
```
- finished: 2026-12-04 19:17:55, duration 40 min 43 s, exit status 0
- freebayes raw records: 547879

```bash
bcftools mpileup -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -r 'chr20' -a AD,ADF,ADR,DP,SP --threads 6 -Ou 'results/HG005/chr20/bam/HG005.chr20.bam' | bcftools call -mv -Oz -o 'results/HG005/chr20/calls/bcftools.vcf.gz'
```
- finished: 2026-12-04 19:39:06, duration 21 min 8 s, exit status 0
- bcftools raw records: 123114

```bash
conda run --no-capture-output -n octopus octopus -R /home/ceaul/postfilter/data/ref/GRCh38.fa -I results/HG005/chr20/bam/HG005.chr20.bam -T chr20 --threads 6 -o results/HG005/chr20/calls/octopus.vcf.gz
```
- finished: 2026-12-05 01:55:19, duration 376 min 12 s, exit status 0
- octopus raw records: 122594

### 3. Normalisation

```bash
bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s 'results/HG005/chr20/calls/gatk.vcf.gz' -Ou | bcftools sort -Oz -o 'results/HG005/chr20/norm/gatk.vcf.gz'
```
- finished: 2026-12-05 01:55:21, duration 0 min 2 s, exit status 0

```bash
tabix -f -p vcf results/HG005/chr20/norm/gatk.vcf.gz
```
- finished: 2026-12-05 01:55:21, duration 0 min 0 s, exit status 0
- gatk normalised records: 128201

```bash
bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s 'results/HG005/chr20/calls/freebayes.vcf.gz' -Ou | bcftools sort -Oz -o 'results/HG005/chr20/norm/freebayes.vcf.gz'
```
- finished: 2026-12-05 01:55:36, duration 0 min 14 s, exit status 0

```bash
tabix -f -p vcf results/HG005/chr20/norm/freebayes.vcf.gz
```
- finished: 2026-12-05 01:55:37, duration 0 min 1 s, exit status 0
- freebayes normalised records: 581500

```bash
bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s 'results/HG005/chr20/calls/bcftools.vcf.gz' -Ou | bcftools sort -Oz -o 'results/HG005/chr20/norm/bcftools.vcf.gz'
```
- finished: 2026-12-05 01:55:43, duration 0 min 2 s, exit status 0

```bash
tabix -f -p vcf results/HG005/chr20/norm/bcftools.vcf.gz
```
- finished: 2026-12-05 01:55:43, duration 0 min 0 s, exit status 0
- bcftools normalised records: 124531

```bash
bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s 'results/HG005/chr20/calls/octopus.vcf.gz' -Ou | bcftools sort -Oz -o 'results/HG005/chr20/norm/octopus.vcf.gz'
```
- finished: 2026-12-05 01:55:45, duration 0 min 1 s, exit status 0

```bash
tabix -f -p vcf results/HG005/chr20/norm/octopus.vcf.gz
```
- finished: 2026-12-05 01:55:45, duration 0 min 0 s, exit status 0
- octopus normalised records: 125330

### 4. Labelling with vcfeval
- benchmark bases in chr20: 55750950

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG005_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG005/chr20/norm/gatk.vcf.gz -e results/HG005/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 6 -o results/HG005/chr20/vcfeval/gatk.genotype
```
- finished: 2026-12-05 01:56:53, duration 1 min 8 s, exit status 0

vcfeval summary, gatk, genotype match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
    6.000              76694          76964        999        330     0.9872       0.9957     0.9914
     None              76695          76965       1004        329     0.9871       0.9957     0.9914
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG005_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG005/chr20/norm/gatk.vcf.gz -e results/HG005/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 6 --squash-ploidy -o results/HG005/chr20/vcfeval/gatk.allele
```
- finished: 2026-12-05 01:58:07, duration 1 min 14 s, exit status 0

vcfeval summary, gatk, allele match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
    3.000              76889          76889       1080        135     0.9861       0.9982     0.9922
     None              76889          76889       1080        135     0.9861       0.9982     0.9922
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG005_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG005/chr20/norm/freebayes.vcf.gz -e results/HG005/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 6 -o results/HG005/chr20/vcfeval/freebayes.genotype
```
- finished: 2026-12-05 01:59:34, duration 1 min 27 s, exit status 0

vcfeval summary, freebayes, genotype match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
     None              76356          75358       2316        668     0.9702       0.9913     0.9806
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG005_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG005/chr20/norm/freebayes.vcf.gz -e results/HG005/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 6 --squash-ploidy -o results/HG005/chr20/vcfeval/freebayes.allele
```
- finished: 2026-12-05 02:00:40, duration 1 min 6 s, exit status 0

vcfeval summary, freebayes, allele match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
     None              76907          75436       2238        117     0.9712       0.9985     0.9846
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG005_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG005/chr20/norm/bcftools.vcf.gz -e results/HG005/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 6 -o results/HG005/chr20/vcfeval/bcftools.genotype
```
- finished: 2026-12-05 02:01:37, duration 0 min 57 s, exit status 0

vcfeval summary, bcftools, genotype match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
     None              76529          76800       1004        495     0.9871       0.9936     0.9903
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG005_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG005/chr20/norm/bcftools.vcf.gz -e results/HG005/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 6 --squash-ploidy -o results/HG005/chr20/vcfeval/bcftools.allele
```
- finished: 2026-12-05 02:02:30, duration 0 min 53 s, exit status 0

vcfeval summary, bcftools, allele match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
     None              76805          76810        994        219     0.9872       0.9972     0.9922
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG005_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG005/chr20/norm/octopus.vcf.gz -e results/HG005/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 6 -o results/HG005/chr20/vcfeval/octopus.genotype
```
- finished: 2026-12-05 02:03:23, duration 0 min 53 s, exit status 0

vcfeval summary, octopus, genotype match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
    2.000              76704          77098        824        320     0.9894       0.9958     0.9926
     None              76707          77101        855        317     0.9890       0.9959     0.9924
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG005_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG005/chr20/norm/octopus.vcf.gz -e results/HG005/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 6 --squash-ploidy -o results/HG005/chr20/vcfeval/octopus.allele
```
- finished: 2026-12-05 02:04:16, duration 0 min 53 s, exit status 0

vcfeval summary, octopus, allele match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
    2.000              76893          77000        922        131     0.9882       0.9983     0.9932
     None              76898          77005        951        126     0.9878       0.9984     0.9931
```

### 5. Feature tables

```bash
capf build-table --calls results/HG005/chr20/vcfeval/gatk.genotype/calls.vcf.gz --baseline results/HG005/chr20/vcfeval/gatk.genotype/baseline.vcf.gz --caller gatk --sample-name HG005 --reference /home/ceaul/postfilter/data/ref/GRCh38.fa --bam results/HG005/chr20/bam/HG005.chr20.bam --out results/HG005/chr20/tables/gatk.tsv.gz
```
- finished: 2026-12-05 02:20:03, duration 15 min 47 s, exit status 0
- gatk labelled records (TP+FP): 77969

```bash
capf build-table --calls results/HG005/chr20/vcfeval/freebayes.genotype/calls.vcf.gz --baseline results/HG005/chr20/vcfeval/freebayes.genotype/baseline.vcf.gz --caller freebayes --sample-name HG005 --reference /home/ceaul/postfilter/data/ref/GRCh38.fa --bam results/HG005/chr20/bam/HG005.chr20.bam --out results/HG005/chr20/tables/freebayes.tsv.gz
```
- finished: 2026-12-05 02:36:35, duration 16 min 32 s, exit status 0
- freebayes labelled records (TP+FP): 77674

```bash
capf build-table --calls results/HG005/chr20/vcfeval/bcftools.genotype/calls.vcf.gz --baseline results/HG005/chr20/vcfeval/bcftools.genotype/baseline.vcf.gz --caller bcftools --sample-name HG005 --reference /home/ceaul/postfilter/data/ref/GRCh38.fa --bam results/HG005/chr20/bam/HG005.chr20.bam --out results/HG005/chr20/tables/bcftools.tsv.gz
```
- finished: 2026-12-05 02:52:14, duration 15 min 39 s, exit status 0
- bcftools labelled records (TP+FP): 77804

```bash
capf build-table --calls results/HG005/chr20/vcfeval/octopus.genotype/calls.vcf.gz --baseline results/HG005/chr20/vcfeval/octopus.genotype/baseline.vcf.gz --caller octopus --sample-name HG005 --reference /home/ceaul/postfilter/data/ref/GRCh38.fa --bam results/HG005/chr20/bam/HG005.chr20.bam --out results/HG005/chr20/tables/octopus.tsv.gz
```
- finished: 2026-12-05 03:06:42, duration 14 min 28 s, exit status 0
- octopus labelled records (TP+FP): 77956
- note: run_sample.sh finished for HG005
- note: stage call finished
- note: run_all.sh finished; failed stages: none

## run_all.sh (strat r2 external wgs)

- date: 2026-12-05 03:13:22 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: 9786fc2

Tool versions:

```
python: Python 3.11.17
capf: capf 2.0.0.dev0
numpy: 2.4.6
pandas: 3.0.6
scipy: 1.17.1
sklearn: 1.9.1
lightgbm: 4.7.0
pysam: 0.24.1
matplotlib: 3.11.2
samtools: samtools 1.24 Using htslib 1.24 
bcftools/htslib: bcftools 1.24 Using htslib 1.24 
gatk: The Genome Analysis Toolkit (GATK) v4.6.2.0
freebayes: version:  v1.3.10
octopus: not found
rtg: Product: RTG Tools 3.13
conda env: capf
```
- exact environment: `results/environment.capf.lock.yml`

### Stage: strat

```bash
capf annotate-strat --tables results/HG001/chr20/tables/gatk.tsv.gz results/HG001/chr20/tables/freebayes.tsv.gz results/HG001/chr20/tables/bcftools.tsv.gz results/HG001/chr20/tables/octopus.tsv.gz --strat LOWMAP=/home/ceaul/postfilter/data/strat/GRCh38_lowmappabilityall.bed.gz --strat SEGDUP=/home/ceaul/postfilter/data/strat/GRCh38_segdups.bed.gz --strat HOMOPOL=/home/ceaul/postfilter/data/strat/GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5.bed.gz --strat TANDEM=/home/ceaul/postfilter/data/strat/GRCh38_AllTandemRepeats.bed.gz
```
- finished: 2026-12-05 03:15:07, duration 1 min 35 s, exit status 0
- note: stage strat finished

### Stage: r2

```bash
capf evaluate --tables results/HG001/chr20/tables/gatk.tsv.gz results/HG001/chr20/tables/freebayes.tsv.gz results/HG001/chr20/tables/bcftools.tsv.gz results/HG001/chr20/tables/octopus.tsv.gz --missed results/HG001/chr20/tables/gatk.missed_by_caller.json results/HG001/chr20/tables/freebayes.missed_by_caller.json results/HG001/chr20/tables/bcftools.missed_by_caller.json results/HG001/chr20/tables/octopus.missed_by_caller.json --config config/default.yaml --out results/analysis_HG001_chr20_r2/eval
```
- finished: 2026-12-05 09:59:41, duration 404 min 34 s, exit status 0

```bash
capf transfer --tables results/HG001/chr20/tables/gatk.tsv.gz results/HG001/chr20/tables/freebayes.tsv.gz results/HG001/chr20/tables/bcftools.tsv.gz results/HG001/chr20/tables/octopus.tsv.gz --test-chroms 20:32000001- --feature-sets harmonized evidence_vcf agnostic_vcf agnostic_vcf_rank evidence agnostic agnostic_rank --config config/default.yaml --out results/analysis_HG001_chr20_r2/transfer
```
- finished: 2026-12-05 10:09:14, duration 9 min 33 s, exit status 0

```bash
capf figures --eval results/analysis_HG001_chr20_r2/eval --transfer results/analysis_HG001_chr20_r2/transfer --sources results/HG001/chr20/tables/bcftools.feature_sources.tsv results/HG001/chr20/tables/freebayes.feature_sources.tsv results/HG001/chr20/tables/gatk.feature_sources.tsv results/HG001/chr20/tables/octopus.feature_sources.tsv --out results/analysis_HG001_chr20_r2/figures
```
- finished: 2026-12-05 10:09:26, duration 0 min 12 s, exit status 0
- note: stage r2 finished

### Stage: external

```bash
capf external --train results/HG001/chr20/tables/gatk.tsv.gz results/HG001/chr20/tables/freebayes.tsv.gz results/HG001/chr20/tables/bcftools.tsv.gz results/HG001/chr20/tables/octopus.tsv.gz --test results/HG002/chr20/tables/gatk.tsv.gz results/HG002/chr20/tables/freebayes.tsv.gz results/HG002/chr20/tables/bcftools.tsv.gz results/HG002/chr20/tables/octopus.tsv.gz --feature-sets native agnostic_vcf agnostic_vcf_rank agnostic agnostic_rank --config config/default.yaml --out results/analysis_external_HG002
```
- finished: 2026-12-05 10:41:12, duration 31 min 46 s, exit status 0

```bash
capf figures --external results/analysis_external_HG002 --out results/analysis_external_HG002/figures
```
- finished: 2026-12-05 10:41:15, duration 0 min 3 s, exit status 0

```bash
capf external --train results/HG001/chr20/tables/gatk.tsv.gz results/HG001/chr20/tables/freebayes.tsv.gz results/HG001/chr20/tables/bcftools.tsv.gz results/HG001/chr20/tables/octopus.tsv.gz --test results/HG005/chr20/tables/gatk.tsv.gz results/HG005/chr20/tables/freebayes.tsv.gz results/HG005/chr20/tables/bcftools.tsv.gz results/HG005/chr20/tables/octopus.tsv.gz --feature-sets native agnostic_vcf agnostic_vcf_rank agnostic agnostic_rank --config config/default.yaml --out results/analysis_external_HG005
```
- finished: 2026-12-05 11:12:48, duration 31 min 33 s, exit status 0

```bash
capf figures --external results/analysis_external_HG005 --out results/analysis_external_HG005/figures
```
- finished: 2026-12-05 11:12:51, duration 0 min 3 s, exit status 0
- note: stage external finished

### Stage: wgs

## run_wgs.sh — NA12878 whole genome (norm label tables analysis)

- date: 2026-12-05 11:12:51 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: 9786fc2
- callers: gatk freebayes bcftools octopus
- threads: 6
- file: `/home/ceaul/postfilter/data/wgs/outputallgenomegatk.vcf.gz`  size: 179M  md5: `0149a653f0d811f78aa1860bc36741c5`  modified: 2026-08-19
- file: `/home/ceaul/postfilter/data/wgs/outputallgenome.vcf.gz`  size: 1.1G  md5: `b1a01398e70c0a98bd441942ee70bb80`  modified: 2026-08-19
- file: `/home/ceaul/postfilter/data/wgs/allvariantssamtools.vcf.gz`  size: 174M  md5: `f35e3e8c60bae18fe58a95a394c7c666`  modified: 2026-10-19
- file: `/home/ceaul/postfilter/data/wgs/alloutputoctupus.vcf.gz`  size: 93M  md5: `21b55249a6779799cd1d0d2bc45e0079`  modified: 2026-08-19
- file: `/home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz`  size: 121M  md5: `ec61d76ad725d808e3a9e1c8acec402a`  modified: 2021-09-20
- file: `/home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.bed`  size: 15M  md5: `e1ea90c830f981d29a46043eb618e7bf`  modified: 2021-09-20
- file: `/home/ceaul/postfilter/data/ref/GRCh38.fa`  size: 3.0G  md5: `a6da8681616c05eb542f1d91606a7b2f`  modified: 2014-01-11

Tool versions:

```
python: Python 3.11.17
capf: capf 2.0.0.dev0
numpy: 2.4.6
pandas: 3.0.6
scipy: 1.17.1
sklearn: 1.9.1
lightgbm: 4.7.0
pysam: 0.24.1
matplotlib: 3.11.2
samtools: samtools 1.24 Using htslib 1.24 
bcftools/htslib: bcftools 1.24 Using htslib 1.24 
gatk: The Genome Analysis Toolkit (GATK) v4.6.2.0
freebayes: version:  v1.3.10
octopus: not found
rtg: Product: RTG Tools 3.13
conda env: capf
```
- exact environment: `results/environment.capf.lock.yml`

### WGS 1. Normalisation

```bash
bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s --threads 6 '/home/ceaul/postfilter/data/wgs/NA12878.wgs.gatk.vcf.gz' -Ou | bcftools sort -m 4G -T 'results/WGS/norm/tmp_gatk' -Oz -o 'results/WGS/norm/gatk.vcf.gz'
```
- finished: 2026-12-05 11:14:01, duration 0 min 45 s, exit status 0

```bash
tabix -f -p vcf results/WGS/norm/gatk.vcf.gz
```
- finished: 2026-12-05 11:14:05, duration 0 min 4 s, exit status 0
- gatk normalised records: 4998731

```bash
bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s --threads 6 '/home/ceaul/postfilter/data/wgs/NA12878.wgs.freebayes.vcf.gz' -Ou | bcftools sort -m 4G -T 'results/WGS/norm/tmp_freebayes' -Oz -o 'results/WGS/norm/freebayes.vcf.gz'
```
- finished: 2026-12-05 11:15:58, duration 1 min 53 s, exit status 255
- note: stage wgs FAILED (see results/logs/run_all.log); dependent stages skipped
- note: run_all.sh finished; failed stages: wgs

## run_all.sh (wgs)

- date: 2026-12-05 14:58:38 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: 2d50265

Tool versions:

```
python: Python 3.11.17
capf: capf 2.0.0.dev0
numpy: 2.4.6
pandas: 3.0.6
scipy: 1.17.1
sklearn: 1.9.1
lightgbm: 4.7.0
pysam: 0.24.1
matplotlib: 3.11.2
samtools: samtools 1.24 Using htslib 1.24 
bcftools/htslib: bcftools 1.24 Using htslib 1.24 
gatk: The Genome Analysis Toolkit (GATK) v4.6.2.0
freebayes: version:  v1.3.10
octopus: not found
rtg: Product: RTG Tools 3.13
conda env: capf
```
- exact environment: `results/environment.capf.lock.yml`

### Stage: wgs

## run_wgs.sh — NA12878 whole genome (norm label tables analysis)

- date: 2026-12-05 14:58:46 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: 2d50265
- callers: gatk freebayes bcftools octopus
- threads: 6
- file: `/home/ceaul/postfilter/data/wgs/outputallgenomegatk.vcf.gz`  size: 179M  md5: `0149a653f0d811f78aa1860bc36741c5`  modified: 2026-08-19
- file: `/home/ceaul/postfilter/data/wgs/outputallgenome.vcf.gz`  size: 1.1G  md5: `b1a01398e70c0a98bd441942ee70bb80`  modified: 2026-08-19
- file: `/home/ceaul/postfilter/data/wgs/allvariantssamtools.vcf.gz`  size: 174M  md5: `f35e3e8c60bae18fe58a95a394c7c666`  modified: 2026-10-19
- file: `/home/ceaul/postfilter/data/wgs/alloutputoctupus.vcf.gz`  size: 93M  md5: `21b55249a6779799cd1d0d2bc45e0079`  modified: 2026-08-19
- file: `/home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz`  size: 121M  md5: `ec61d76ad725d808e3a9e1c8acec402a`  modified: 2021-09-20
- file: `/home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.bed`  size: 15M  md5: `e1ea90c830f981d29a46043eb618e7bf`  modified: 2021-09-20
- file: `/home/ceaul/postfilter/data/ref/GRCh38.fa`  size: 3.0G  md5: `a6da8681616c05eb542f1d91606a7b2f`  modified: 2014-01-11

Tool versions:

```
python: Python 3.11.17
capf: capf 2.0.0.dev0
numpy: 2.4.6
pandas: 3.0.6
scipy: 1.17.1
sklearn: 1.9.1
lightgbm: 4.7.0
pysam: 0.24.1
matplotlib: 3.11.2
samtools: samtools 1.24 Using htslib 1.24 
bcftools/htslib: bcftools 1.24 Using htslib 1.24 
gatk: The Genome Analysis Toolkit (GATK) v4.6.2.0
freebayes: version:  v1.3.10
octopus: not found
rtg: Product: RTG Tools 3.13
conda env: capf
```
- exact environment: `results/environment.capf.lock.yml`

### WGS 1. Normalisation
- note: gatk already normalised

```bash
set -o pipefail; bcftools view -t 'chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr20,chr21,chr22' '/home/ceaul/postfilter/data/wgs/NA12878.wgs.freebayes.vcf.gz' -Ou | bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s --threads 6 -Ou | bcftools sort -m 4G -T 'results/WGS/norm/tmp_freebayes' -Oz -o 'results/WGS/norm/freebayes.vcf.gz'
```
- finished: 2026-12-05 15:02:51, duration 3 min 46 s, exit status 0

```bash
tabix -f -p vcf results/WGS/norm/freebayes.vcf.gz
```
- finished: 2026-12-05 15:03:09, duration 0 min 18 s, exit status 0
- freebayes normalised records: 12576396

```bash
set -o pipefail; bcftools view -t 'chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr20,chr21,chr22' '/home/ceaul/postfilter/data/wgs/NA12878.wgs.bcftools.vcf.gz' -Ou | bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s --threads 6 -Ou | bcftools sort -m 4G -T 'results/WGS/norm/tmp_bcftools' -Oz -o 'results/WGS/norm/bcftools.vcf.gz'
```
- finished: 2026-12-05 15:03:50, duration 0 min 41 s, exit status 0

```bash
tabix -f -p vcf results/WGS/norm/bcftools.vcf.gz
```
- finished: 2026-12-05 15:03:54, duration 0 min 4 s, exit status 0
- bcftools normalised records: 4743330

```bash
set -o pipefail; bcftools view -t 'chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr20,chr21,chr22' '/home/ceaul/postfilter/data/wgs/NA12878.wgs.octopus.vcf.gz' -Ou | bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s --threads 6 -Ou | bcftools sort -m 4G -T 'results/WGS/norm/tmp_octopus' -Oz -o 'results/WGS/norm/octopus.vcf.gz'
```
- finished: 2026-12-05 15:04:19, duration 0 min 25 s, exit status 0

```bash
tabix -f -p vcf results/WGS/norm/octopus.vcf.gz
```
- finished: 2026-12-05 15:04:21, duration 0 min 2 s, exit status 0
- octopus normalised records: 4993142

### WGS 2. Labelling with vcfeval

```bash
rtg RTG_MEM=8g vcfeval -b /home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/WGS/norm/gatk.vcf.gz -e /home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 6 -o results/WGS/vcfeval/gatk.genotype
```
- finished: 2026-12-05 15:06:39, duration 2 min 18 s, exit status 0

vcfeval summary, gatk, whole genome (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
    3.000            3665798        3681629      67772      56213     0.9819       0.9849     0.9834
     None            3666161        3681992      68391      55850     0.9818       0.9850     0.9834
```

```bash
rtg RTG_MEM=8g vcfeval -b /home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/WGS/norm/freebayes.vcf.gz -e /home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 6 -o results/WGS/vcfeval/freebayes.genotype
```
- finished: 2026-12-05 15:11:53, duration 5 min 14 s, exit status 0

vcfeval summary, freebayes, whole genome (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
     None            3633886        3584884     136485      88125     0.9633       0.9763     0.9698
```

```bash
rtg RTG_MEM=8g vcfeval -b /home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/WGS/norm/bcftools.vcf.gz -e /home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 6 -o results/WGS/vcfeval/bcftools.genotype
```
- finished: 2026-12-05 15:13:35, duration 1 min 42 s, exit status 0

vcfeval summary, bcftools, whole genome (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
     None            3654076        3671429      65832      67935     0.9824       0.9817     0.9821
```

```bash
rtg RTG_MEM=8g vcfeval -b /home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/WGS/norm/octopus.vcf.gz -e /home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 6 -o results/WGS/vcfeval/octopus.genotype
```
- finished: 2026-12-05 15:15:17, duration 1 min 42 s, exit status 0

vcfeval summary, octopus, whole genome (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
    6.000            3673094        3698339      57095      48917     0.9848       0.9869     0.9858
     None            3677297        3702729      71746      44714     0.9810       0.9880     0.9845
```

### WGS 3. Feature tables (one per caller and chromosome)
- table jobs: 88 (run 2 at a time; commands in results/WGS/logs/table_jobs.txt)

```bash
xargs -P 2 -I{} bash -c '{}' < 'results/WGS/logs/table_jobs.txt'
```
- note: Bootstrap e contrastes recalculados com p por aproximação normal (EP bootstrap); mesmas réplicas (seed 123), ICs inalterados
- note: stats.py: p-valores por aproximação normal ao EP bootstrap (P_EMP mantido); stats_v2 recalculado com as mesmas réplicas (seed 123)
- finished: 2026-12-05 17:41:18, duration 146 min 1 s, exit status 0
- gatk labelled records (TP+FP), chr1-22: 3750383
- freebayes labelled records (TP+FP), chr1-22: 3721369
- bcftools labelled records (TP+FP), chr1-22: 3737261
- octopus labelled records (TP+FP), chr1-22: 3774475

### WGS 4. Analysis

Configuration used:

```yaml
# Genome-wide configuration (NA12878 whole-genome call sets, VCF-only
# features). Lighter than default.yaml so that it runs on a single 8-core,
# 15 GB machine: the tuned LightGBM and the random forest are left out (both
# are evaluated at chr20 scale), and models are trained on a stratified
# subsample of the training chromosomes. Every call on the held-out
# chromosomes is scored.
random_state: 42

models:
  enabled: [GM, LR, LGB]
  mixture: {n_components: 5, max_iter: 500}
  LR: {max_iter: 2000}
  LGB: {n_estimators: 300, learning_rate: 0.05, num_leaves: 63, min_child_samples: 50}

evaluation:
  split: holdout
  test_chroms: ["20", "21", "22"]   # train on chr1-19, test on chr20-22
  max_train_rows: 1500000           # stratified subsample of chr1-19 calls
  inner_splits: 3                   # inner CV (by chromosome) for thresholds
  threshold_source: inner_cv
  threshold_by: VARTYPE
  sensitivities: [0.90, 0.99, 0.999]
  audit_sensitivity: 0.99
  feature_sets: [native, harmonized, context, evidence_vcf, agnostic_vcf, agnostic_vcf_rank]
  n_boot: 200
  bootstrap_block_bp: 1000000
  seed: 123
  contrasts:
    - [agnostic_vcf/LGB, native/LGB]
    - [agnostic_vcf_rank/LGB, native/LGB]
    - [agnostic_vcf/LGB, harmonized/LGB]
    - [agnostic_vcf_rank/LGB, agnostic_vcf/LGB]
    - [evidence_vcf/LGB, agnostic_vcf/LGB]
    - [agnostic_vcf/LGB, agnostic_vcf/LR]
    - [agnostic_vcf/LGB, agnostic_vcf/GM]
    - [agnostic_vcf/LGB, baseline/QUAL]
```

```bash
capf audit-tags results/WGS/tables/gatk.chr10.feature_sources.tsv results/WGS/tables/gatk.chr11.feature_sources.tsv results/WGS/tables/gatk.chr12.feature_sources.tsv results/WGS/tables/gatk.chr13.feature_sources.tsv results/WGS/tables/gatk.chr14.feature_sources.tsv results/WGS/tables/gatk.chr15.feature_sources.tsv results/WGS/tables/gatk.chr16.feature_sources.tsv results/WGS/tables/gatk.chr17.feature_sources.tsv results/WGS/tables/gatk.chr18.feature_sources.tsv results/WGS/tables/gatk.chr19.feature_sources.tsv results/WGS/tables/gatk.chr1.feature_sources.tsv results/WGS/tables/gatk.chr20.feature_sources.tsv results/WGS/tables/gatk.chr21.feature_sources.tsv results/WGS/tables/gatk.chr22.feature_sources.tsv results/WGS/tables/gatk.chr2.feature_sources.tsv results/WGS/tables/gatk.chr3.feature_sources.tsv results/WGS/tables/gatk.chr4.feature_sources.tsv results/WGS/tables/gatk.chr5.feature_sources.tsv results/WGS/tables/gatk.chr6.feature_sources.tsv results/WGS/tables/gatk.chr7.feature_sources.tsv results/WGS/tables/gatk.chr8.feature_sources.tsv results/WGS/tables/gatk.chr9.feature_sources.tsv results/WGS/tables/freebayes.chr10.feature_sources.tsv results/WGS/tables/freebayes.chr11.feature_sources.tsv results/WGS/tables/freebayes.chr12.feature_sources.tsv results/WGS/tables/freebayes.chr13.feature_sources.tsv results/WGS/tables/freebayes.chr14.feature_sources.tsv results/WGS/tables/freebayes.chr15.feature_sources.tsv results/WGS/tables/freebayes.chr16.feature_sources.tsv results/WGS/tables/freebayes.chr17.feature_sources.tsv results/WGS/tables/freebayes.chr18.feature_sources.tsv results/WGS/tables/freebayes.chr19.feature_sources.tsv results/WGS/tables/freebayes.chr1.feature_sources.tsv results/WGS/tables/freebayes.chr20.feature_sources.tsv results/WGS/tables/freebayes.chr21.feature_sources.tsv results/WGS/tables/freebayes.chr22.feature_sources.tsv results/WGS/tables/freebayes.chr2.feature_sources.tsv results/WGS/tables/freebayes.chr3.feature_sources.tsv results/WGS/tables/freebayes.chr4.feature_sources.tsv results/WGS/tables/freebayes.chr5.feature_sources.tsv results/WGS/tables/freebayes.chr6.feature_sources.tsv results/WGS/tables/freebayes.chr7.feature_sources.tsv results/WGS/tables/freebayes.chr8.feature_sources.tsv results/WGS/tables/freebayes.chr9.feature_sources.tsv results/WGS/tables/bcftools.chr10.feature_sources.tsv results/WGS/tables/bcftools.chr11.feature_sources.tsv results/WGS/tables/bcftools.chr12.feature_sources.tsv results/WGS/tables/bcftools.chr13.feature_sources.tsv results/WGS/tables/bcftools.chr14.feature_sources.tsv results/WGS/tables/bcftools.chr15.feature_sources.tsv results/WGS/tables/bcftools.chr16.feature_sources.tsv results/WGS/tables/bcftools.chr17.feature_sources.tsv results/WGS/tables/bcftools.chr18.feature_sources.tsv results/WGS/tables/bcftools.chr19.feature_sources.tsv results/WGS/tables/bcftools.chr1.feature_sources.tsv results/WGS/tables/bcftools.chr20.feature_sources.tsv results/WGS/tables/bcftools.chr21.feature_sources.tsv results/WGS/tables/bcftools.chr22.feature_sources.tsv results/WGS/tables/bcftools.chr2.feature_sources.tsv results/WGS/tables/bcftools.chr3.feature_sources.tsv results/WGS/tables/bcftools.chr4.feature_sources.tsv results/WGS/tables/bcftools.chr5.feature_sources.tsv results/WGS/tables/bcftools.chr6.feature_sources.tsv results/WGS/tables/bcftools.chr7.feature_sources.tsv results/WGS/tables/bcftools.chr8.feature_sources.tsv results/WGS/tables/bcftools.chr9.feature_sources.tsv results/WGS/tables/octopus.chr10.feature_sources.tsv results/WGS/tables/octopus.chr11.feature_sources.tsv results/WGS/tables/octopus.chr12.feature_sources.tsv results/WGS/tables/octopus.chr13.feature_sources.tsv results/WGS/tables/octopus.chr14.feature_sources.tsv results/WGS/tables/octopus.chr15.feature_sources.tsv results/WGS/tables/octopus.chr16.feature_sources.tsv results/WGS/tables/octopus.chr17.feature_sources.tsv results/WGS/tables/octopus.chr18.feature_sources.tsv results/WGS/tables/octopus.chr19.feature_sources.tsv results/WGS/tables/octopus.chr1.feature_sources.tsv results/WGS/tables/octopus.chr20.feature_sources.tsv results/WGS/tables/octopus.chr21.feature_sources.tsv results/WGS/tables/octopus.chr22.feature_sources.tsv results/WGS/tables/octopus.chr2.feature_sources.tsv results/WGS/tables/octopus.chr3.feature_sources.tsv results/WGS/tables/octopus.chr4.feature_sources.tsv results/WGS/tables/octopus.chr5.feature_sources.tsv results/WGS/tables/octopus.chr6.feature_sources.tsv results/WGS/tables/octopus.chr7.feature_sources.tsv results/WGS/tables/octopus.chr8.feature_sources.tsv results/WGS/tables/octopus.chr9.feature_sources.tsv --out results/WGS/analysis/availability.tsv
```
- finished: 2026-12-05 17:41:55, duration 0 min 2 s, exit status 0

```bash
capf evaluate --tables 'results/WGS/tables/gatk.chr*.tsv.gz' 'results/WGS/tables/freebayes.chr*.tsv.gz' 'results/WGS/tables/bcftools.chr*.tsv.gz' 'results/WGS/tables/octopus.chr*.tsv.gz' --missed 'results/WGS/tables/gatk.chr*.missed_by_caller.json' 'results/WGS/tables/freebayes.chr*.missed_by_caller.json' 'results/WGS/tables/bcftools.chr*.missed_by_caller.json' 'results/WGS/tables/octopus.chr*.missed_by_caller.json' --config config/wgs.yaml --out results/WGS/analysis/eval
```
- finished: 2026-12-05 20:14:13, duration 152 min 18 s, exit status 0

```bash
capf transfer --tables 'results/WGS/tables/gatk.chr*.tsv.gz' 'results/WGS/tables/freebayes.chr*.tsv.gz' 'results/WGS/tables/bcftools.chr*.tsv.gz' 'results/WGS/tables/octopus.chr*.tsv.gz' --config config/wgs.yaml --out results/WGS/analysis/transfer --feature-sets harmonized evidence_vcf agnostic_vcf agnostic_vcf_rank
```

## Fecho: genoma completo, contrastes, simulação

- date: 2026-12-06 14:28:59 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: b770725
- commit do código: b770725
- note: capf transfer da WGS morreu por falta de memória a resumir 43 M predições; resumo refeito com capf transfer-metrics a partir do ficheiro guardado

```bash
capf transfer-metrics --predictions results/WGS/analysis/transfer/transfer_predictions.tsv.gz --out results/WGS/analysis/transfer/transfer_metrics.tsv
```
- finished: 2026-12-06 14:31:41, duration 2 min 42 s, exit status 0

```bash
capf contrasts --eval results/WGS/analysis/eval --config config/wgs.yaml
```
- finished: 2026-12-06 14:31:43, duration 0 min 2 s, exit status 0

```bash
capf contrasts --eval results/analysis_HG001_chr20_r2/eval --config config/default.yaml
```
- finished: 2026-12-06 14:31:45, duration 0 min 2 s, exit status 0

```bash
capf figures --eval results/WGS/analysis/eval --transfer results/WGS/analysis/transfer --sources results/WGS/tables/bcftools.chr10.feature_sources.tsv results/WGS/tables/bcftools.chr11.feature_sources.tsv results/WGS/tables/bcftools.chr12.feature_sources.tsv results/WGS/tables/bcftools.chr13.feature_sources.tsv results/WGS/tables/bcftools.chr14.feature_sources.tsv results/WGS/tables/bcftools.chr15.feature_sources.tsv results/WGS/tables/bcftools.chr16.feature_sources.tsv results/WGS/tables/bcftools.chr17.feature_sources.tsv results/WGS/tables/bcftools.chr18.feature_sources.tsv results/WGS/tables/bcftools.chr19.feature_sources.tsv results/WGS/tables/bcftools.chr1.feature_sources.tsv results/WGS/tables/bcftools.chr20.feature_sources.tsv results/WGS/tables/bcftools.chr21.feature_sources.tsv results/WGS/tables/bcftools.chr22.feature_sources.tsv results/WGS/tables/bcftools.chr2.feature_sources.tsv results/WGS/tables/bcftools.chr3.feature_sources.tsv results/WGS/tables/bcftools.chr4.feature_sources.tsv results/WGS/tables/bcftools.chr5.feature_sources.tsv results/WGS/tables/bcftools.chr6.feature_sources.tsv results/WGS/tables/bcftools.chr7.feature_sources.tsv results/WGS/tables/bcftools.chr8.feature_sources.tsv results/WGS/tables/bcftools.chr9.feature_sources.tsv results/WGS/tables/freebayes.chr10.feature_sources.tsv results/WGS/tables/freebayes.chr11.feature_sources.tsv results/WGS/tables/freebayes.chr12.feature_sources.tsv results/WGS/tables/freebayes.chr13.feature_sources.tsv results/WGS/tables/freebayes.chr14.feature_sources.tsv results/WGS/tables/freebayes.chr15.feature_sources.tsv results/WGS/tables/freebayes.chr16.feature_sources.tsv results/WGS/tables/freebayes.chr17.feature_sources.tsv results/WGS/tables/freebayes.chr18.feature_sources.tsv results/WGS/tables/freebayes.chr19.feature_sources.tsv results/WGS/tables/freebayes.chr1.feature_sources.tsv results/WGS/tables/freebayes.chr20.feature_sources.tsv results/WGS/tables/freebayes.chr21.feature_sources.tsv results/WGS/tables/freebayes.chr22.feature_sources.tsv results/WGS/tables/freebayes.chr2.feature_sources.tsv results/WGS/tables/freebayes.chr3.feature_sources.tsv results/WGS/tables/freebayes.chr4.feature_sources.tsv results/WGS/tables/freebayes.chr5.feature_sources.tsv results/WGS/tables/freebayes.chr6.feature_sources.tsv results/WGS/tables/freebayes.chr7.feature_sources.tsv results/WGS/tables/freebayes.chr8.feature_sources.tsv results/WGS/tables/freebayes.chr9.feature_sources.tsv results/WGS/tables/gatk.chr10.feature_sources.tsv results/WGS/tables/gatk.chr11.feature_sources.tsv results/WGS/tables/gatk.chr12.feature_sources.tsv results/WGS/tables/gatk.chr13.feature_sources.tsv results/WGS/tables/gatk.chr14.feature_sources.tsv results/WGS/tables/gatk.chr15.feature_sources.tsv results/WGS/tables/gatk.chr16.feature_sources.tsv results/WGS/tables/gatk.chr17.feature_sources.tsv results/WGS/tables/gatk.chr18.feature_sources.tsv results/WGS/tables/gatk.chr19.feature_sources.tsv results/WGS/tables/gatk.chr1.feature_sources.tsv results/WGS/tables/gatk.chr20.feature_sources.tsv results/WGS/tables/gatk.chr21.feature_sources.tsv results/WGS/tables/gatk.chr22.feature_sources.tsv results/WGS/tables/gatk.chr2.feature_sources.tsv results/WGS/tables/gatk.chr3.feature_sources.tsv results/WGS/tables/gatk.chr4.feature_sources.tsv results/WGS/tables/gatk.chr5.feature_sources.tsv results/WGS/tables/gatk.chr6.feature_sources.tsv results/WGS/tables/gatk.chr7.feature_sources.tsv results/WGS/tables/gatk.chr8.feature_sources.tsv results/WGS/tables/gatk.chr9.feature_sources.tsv results/WGS/tables/octopus.chr10.feature_sources.tsv results/WGS/tables/octopus.chr11.feature_sources.tsv results/WGS/tables/octopus.chr12.feature_sources.tsv results/WGS/tables/octopus.chr13.feature_sources.tsv results/WGS/tables/octopus.chr14.feature_sources.tsv results/WGS/tables/octopus.chr15.feature_sources.tsv results/WGS/tables/octopus.chr16.feature_sources.tsv results/WGS/tables/octopus.chr17.feature_sources.tsv results/WGS/tables/octopus.chr18.feature_sources.tsv results/WGS/tables/octopus.chr19.feature_sources.tsv results/WGS/tables/octopus.chr1.feature_sources.tsv results/WGS/tables/octopus.chr20.feature_sources.tsv results/WGS/tables/octopus.chr21.feature_sources.tsv results/WGS/tables/octopus.chr22.feature_sources.tsv results/WGS/tables/octopus.chr2.feature_sources.tsv results/WGS/tables/octopus.chr3.feature_sources.tsv results/WGS/tables/octopus.chr4.feature_sources.tsv results/WGS/tables/octopus.chr5.feature_sources.tsv results/WGS/tables/octopus.chr6.feature_sources.tsv results/WGS/tables/octopus.chr7.feature_sources.tsv results/WGS/tables/octopus.chr8.feature_sources.tsv results/WGS/tables/octopus.chr9.feature_sources.tsv --out results/WGS/analysis/figures
```
- finished: 2026-12-06 14:31:54, duration 0 min 9 s, exit status 0

## run_all.sh (sim)

- date: 2026-12-06 14:31:54 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: b770725

Tool versions:

```
python: Python 3.11.17
capf: capf 2.0.0.dev0
numpy: 2.4.6
pandas: 3.0.6
scipy: 1.17.1
sklearn: 1.9.1
lightgbm: 4.7.0
pysam: 0.24.1
matplotlib: 3.11.2
samtools: samtools 1.24 Using htslib 1.24 
bcftools/htslib: bcftools 1.24 Using htslib 1.24 
gatk: The Genome Analysis Toolkit (GATK) v4.6.2.0
freebayes: version:  v1.3.10
octopus: not found
rtg: Product: RTG Tools 3.13
conda env: capf
```
- exact environment: `results/environment.capf.lock.yml`

### Stage: sim

```bash
capf simulate --config config/simulation.yaml --jobs 6 --out results/simulation
```
- finished: 2026-12-06 15:12:57, duration 40 min 54 s, exit status 0
- note: stage sim finished
- note: run_all.sh finished; failed stages: none

## Transferência refeita (features por par de callers)

- date: 2026-12-06 16:19:31 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: eae4e2e
- commit do código: eae4e2e
- note: a versão anterior usava a interseção das features dos 4 callers em todos os pares; o VCF WGS do Octopus não tem VAF/FS/SOR/bias, o que reduzia todos os pares; agora o conjunto é decidido por par

```bash
capf transfer --tables results/HG001/chr20/tables/gatk.tsv.gz results/HG001/chr20/tables/freebayes.tsv.gz results/HG001/chr20/tables/bcftools.tsv.gz results/HG001/chr20/tables/octopus.tsv.gz --test-chroms 20:32000001- --feature-sets harmonized evidence_vcf agnostic_vcf agnostic_vcf_rank evidence agnostic agnostic_rank --config config/default.yaml --out results/analysis_HG001_chr20_r2/transfer
```
- note: stats_v2 concluído (5/12, 16:44): contrastes com p por aproximação normal ao EP bootstrap e Holm por métrica (44 testes). ICs idênticos aos de stats/. Não significativos após Holm: GATK reads, percentis e remoção das pontuações e LGB vs RF/LR; percentis no FreeBayes e no Octopus.
- finished: 2026-12-06 16:37:43, duration 18 min 12 s, exit status 0

```bash
capf transfer --tables 'results/WGS/tables/gatk.chr*.tsv.gz' 'results/WGS/tables/freebayes.chr*.tsv.gz' 'results/WGS/tables/bcftools.chr*.tsv.gz' 'results/WGS/tables/octopus.chr*.tsv.gz' --config config/wgs.yaml --out results/WGS/analysis/transfer --feature-sets harmonized evidence_vcf agnostic_vcf agnostic_vcf_rank
```
- finished: 2026-12-06 20:06:33, duration 208 min 50 s, exit status 0

```bash
capf figures --eval results/WGS/analysis/eval --transfer results/WGS/analysis/transfer --sources results/WGS/tables/bcftools.chr10.feature_sources.tsv results/WGS/tables/bcftools.chr11.feature_sources.tsv results/WGS/tables/bcftools.chr12.feature_sources.tsv results/WGS/tables/bcftools.chr13.feature_sources.tsv results/WGS/tables/bcftools.chr14.feature_sources.tsv results/WGS/tables/bcftools.chr15.feature_sources.tsv results/WGS/tables/bcftools.chr16.feature_sources.tsv results/WGS/tables/bcftools.chr17.feature_sources.tsv results/WGS/tables/bcftools.chr18.feature_sources.tsv results/WGS/tables/bcftools.chr19.feature_sources.tsv results/WGS/tables/bcftools.chr1.feature_sources.tsv results/WGS/tables/bcftools.chr20.feature_sources.tsv results/WGS/tables/bcftools.chr21.feature_sources.tsv results/WGS/tables/bcftools.chr22.feature_sources.tsv results/WGS/tables/bcftools.chr2.feature_sources.tsv results/WGS/tables/bcftools.chr3.feature_sources.tsv results/WGS/tables/bcftools.chr4.feature_sources.tsv results/WGS/tables/bcftools.chr5.feature_sources.tsv results/WGS/tables/bcftools.chr6.feature_sources.tsv results/WGS/tables/bcftools.chr7.feature_sources.tsv results/WGS/tables/bcftools.chr8.feature_sources.tsv results/WGS/tables/bcftools.chr9.feature_sources.tsv results/WGS/tables/freebayes.chr10.feature_sources.tsv results/WGS/tables/freebayes.chr11.feature_sources.tsv results/WGS/tables/freebayes.chr12.feature_sources.tsv results/WGS/tables/freebayes.chr13.feature_sources.tsv results/WGS/tables/freebayes.chr14.feature_sources.tsv results/WGS/tables/freebayes.chr15.feature_sources.tsv results/WGS/tables/freebayes.chr16.feature_sources.tsv results/WGS/tables/freebayes.chr17.feature_sources.tsv results/WGS/tables/freebayes.chr18.feature_sources.tsv results/WGS/tables/freebayes.chr19.feature_sources.tsv results/WGS/tables/freebayes.chr1.feature_sources.tsv results/WGS/tables/freebayes.chr20.feature_sources.tsv results/WGS/tables/freebayes.chr21.feature_sources.tsv results/WGS/tables/freebayes.chr22.feature_sources.tsv results/WGS/tables/freebayes.chr2.feature_sources.tsv results/WGS/tables/freebayes.chr3.feature_sources.tsv results/WGS/tables/freebayes.chr4.feature_sources.tsv results/WGS/tables/freebayes.chr5.feature_sources.tsv results/WGS/tables/freebayes.chr6.feature_sources.tsv results/WGS/tables/freebayes.chr7.feature_sources.tsv results/WGS/tables/freebayes.chr8.feature_sources.tsv results/WGS/tables/freebayes.chr9.feature_sources.tsv results/WGS/tables/gatk.chr10.feature_sources.tsv results/WGS/tables/gatk.chr11.feature_sources.tsv results/WGS/tables/gatk.chr12.feature_sources.tsv results/WGS/tables/gatk.chr13.feature_sources.tsv results/WGS/tables/gatk.chr14.feature_sources.tsv results/WGS/tables/gatk.chr15.feature_sources.tsv results/WGS/tables/gatk.chr16.feature_sources.tsv results/WGS/tables/gatk.chr17.feature_sources.tsv results/WGS/tables/gatk.chr18.feature_sources.tsv results/WGS/tables/gatk.chr19.feature_sources.tsv results/WGS/tables/gatk.chr1.feature_sources.tsv results/WGS/tables/gatk.chr20.feature_sources.tsv results/WGS/tables/gatk.chr21.feature_sources.tsv results/WGS/tables/gatk.chr22.feature_sources.tsv results/WGS/tables/gatk.chr2.feature_sources.tsv results/WGS/tables/gatk.chr3.feature_sources.tsv results/WGS/tables/gatk.chr4.feature_sources.tsv results/WGS/tables/gatk.chr5.feature_sources.tsv results/WGS/tables/gatk.chr6.feature_sources.tsv results/WGS/tables/gatk.chr7.feature_sources.tsv results/WGS/tables/gatk.chr8.feature_sources.tsv results/WGS/tables/gatk.chr9.feature_sources.tsv results/WGS/tables/octopus.chr10.feature_sources.tsv results/WGS/tables/octopus.chr11.feature_sources.tsv results/WGS/tables/octopus.chr12.feature_sources.tsv results/WGS/tables/octopus.chr13.feature_sources.tsv results/WGS/tables/octopus.chr14.feature_sources.tsv results/WGS/tables/octopus.chr15.feature_sources.tsv results/WGS/tables/octopus.chr16.feature_sources.tsv results/WGS/tables/octopus.chr17.feature_sources.tsv results/WGS/tables/octopus.chr18.feature_sources.tsv results/WGS/tables/octopus.chr19.feature_sources.tsv results/WGS/tables/octopus.chr1.feature_sources.tsv results/WGS/tables/octopus.chr20.feature_sources.tsv results/WGS/tables/octopus.chr21.feature_sources.tsv results/WGS/tables/octopus.chr22.feature_sources.tsv results/WGS/tables/octopus.chr2.feature_sources.tsv results/WGS/tables/octopus.chr3.feature_sources.tsv results/WGS/tables/octopus.chr4.feature_sources.tsv results/WGS/tables/octopus.chr5.feature_sources.tsv results/WGS/tables/octopus.chr6.feature_sources.tsv results/WGS/tables/octopus.chr7.feature_sources.tsv results/WGS/tables/octopus.chr8.feature_sources.tsv results/WGS/tables/octopus.chr9.feature_sources.tsv --out results/WGS/analysis/figures
```
- finished: 2026-12-06 20:06:44, duration 0 min 11 s, exit status 0

## Verificações de robustez

- date: 2026-12-07 08:19:15 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: c6d1575
- commit do código: c6d1575
- note: chr20 foi usado no desenvolvimento; métricas WGS recalculadas só em chr21-22. FP_CA (alelo certo, genótipo errado) reavaliadas como verdadeiras. Sem re-treino: mesmas predições e limiares.
- file: `results/WGS/provenance_vcf_headers.txt`  size: 4.0K  md5: `09a34ac928c112c325a7d87147aa3570`  modified: 2026-12-07

```bash
capf reassess --eval results/WGS/analysis/eval --regions 21 22 --config config/wgs.yaml --tables 'results/WGS/tables/*.chr2[12].tsv.gz' --out results/WGS/analysis/reassess_chr21_22
```
- finished: 2026-12-07 08:37:25, duration 18 min 10 s, exit status 0

```bash
capf reassess --eval results/WGS/analysis/eval --fp-ca positive --config config/wgs.yaml --tables 'results/WGS/tables/*.chr2[0-2].tsv.gz' --out results/WGS/analysis/reassess_fpca_positive
```
- finished: 2026-12-07 09:09:27, duration 32 min 2 s, exit status 0

```bash
capf reassess --eval results/analysis_HG001_chr20_r2/eval --fp-ca positive --config config/default.yaml --tables 'results/HG001/chr20/tables/*.tsv.gz' --out results/analysis_HG001_chr20_r2/reassess_fpca_positive
```
- finished: 2026-12-07 12:13:26, duration 183 min 59 s, exit status 0

## Re-treino com convenções alternativas para FP_CA

- date: 2026-12-07 15:18:07 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: 73fb757
- commit do código: 73fb757
- VCF genómico GATK: HaplotypeCaller 4.2.0.0
- note: FP_CA = alelo certo, genótipo errado (vcfeval). positive: contadas como verdadeiras no treino e no teste; exclude: removidas de ambos. Só LGB; conjuntos reduzidos. A convenção principal (negative) é a da avaliação original.

```bash
capf evaluate --tables results/HG001/chr20/tables/gatk.tsv.gz results/HG001/chr20/tables/freebayes.tsv.gz results/HG001/chr20/tables/bcftools.tsv.gz results/HG001/chr20/tables/octopus.tsv.gz --feature-sets native agnostic_vcf agnostic --models LGB --fp-ca positive --config config/default.yaml --out results/analysis_HG001_chr20_r2/eval_fpca_positive
```
- finished: 2026-12-07 15:36:40, duration 18 min 33 s, exit status 0

```bash
capf evaluate --tables 'results/WGS/tables/gatk.chr*.tsv.gz' 'results/WGS/tables/freebayes.chr*.tsv.gz' 'results/WGS/tables/bcftools.chr*.tsv.gz' 'results/WGS/tables/octopus.chr*.tsv.gz' --feature-sets native agnostic_vcf_rank --models LGB --fp-ca positive --config config/wgs.yaml --out results/WGS/analysis/eval_fpca_positive
```
- finished: 2026-12-07 15:53:26, duration 16 min 46 s, exit status 0

```bash
capf evaluate --tables results/HG001/chr20/tables/gatk.tsv.gz results/HG001/chr20/tables/freebayes.tsv.gz results/HG001/chr20/tables/bcftools.tsv.gz results/HG001/chr20/tables/octopus.tsv.gz --feature-sets native agnostic_vcf agnostic --models LGB --fp-ca exclude --config config/default.yaml --out results/analysis_HG001_chr20_r2/eval_fpca_exclude
```
- finished: 2026-12-07 16:12:10, duration 18 min 44 s, exit status 0

```bash
capf evaluate --tables 'results/WGS/tables/gatk.chr*.tsv.gz' 'results/WGS/tables/freebayes.chr*.tsv.gz' 'results/WGS/tables/bcftools.chr*.tsv.gz' 'results/WGS/tables/octopus.chr*.tsv.gz' --feature-sets native agnostic_vcf_rank --models LGB --fp-ca exclude --config config/wgs.yaml --out results/WGS/analysis/eval_fpca_exclude
```
- finished: 2026-12-07 16:28:22, duration 16 min 12 s, exit status 0

## Validação externa refeita com estratificações GIAB

- date: 2026-12-08 09:03:49 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: f1275db
- commit do código: f1275db
- note: as tabelas HG002/HG005 não tinham as colunas STRAT_ (4) e capf external descartava-as sem aviso; tabelas anotadas e validação externa refeita

```bash
capf annotate-strat --tables results/HG002/chr20/tables/gatk.tsv.gz results/HG002/chr20/tables/freebayes.tsv.gz results/HG002/chr20/tables/bcftools.tsv.gz results/HG002/chr20/tables/octopus.tsv.gz
```
- finished: 2026-12-08 09:03:51, duration 0 min 2 s, exit status 2

## Bloco A: limiares conformal, recalibração sem labels, curva de aprendizagem, importância

- date: 2026-12-08 09:19:42 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: c94c7d2
- commit do código: c94c7d2

```bash
capf evaluate --tables results/HG001/chr20/tables/gatk.tsv.gz results/HG001/chr20/tables/freebayes.tsv.gz results/HG001/chr20/tables/bcftools.tsv.gz results/HG001/chr20/tables/octopus.tsv.gz --feature-sets native agnostic --models LGB --threshold-source conformal --config config/default.yaml --out results/extra/conformal_chr20
```
- finished: 2026-12-08 09:31:59, duration 12 min 17 s, exit status 0

```bash
capf evaluate --tables 'results/WGS/tables/gatk.chr*.tsv.gz' 'results/WGS/tables/freebayes.chr*.tsv.gz' 'results/WGS/tables/bcftools.chr*.tsv.gz' 'results/WGS/tables/octopus.chr*.tsv.gz' --feature-sets native agnostic_vcf_rank --models LGB --threshold-source conformal --config config/wgs.yaml --out results/extra/conformal_wgs
```
- finished: 2026-12-08 09:44:20, duration 12 min 21 s, exit status 0

```bash
capf external --train results/HG001/chr20/tables/gatk.tsv.gz results/HG001/chr20/tables/freebayes.tsv.gz results/HG001/chr20/tables/bcftools.tsv.gz results/HG001/chr20/tables/octopus.tsv.gz --test results/HG002/chr20/tables/gatk.tsv.gz results/HG002/chr20/tables/freebayes.tsv.gz results/HG002/chr20/tables/bcftools.tsv.gz results/HG002/chr20/tables/octopus.tsv.gz --models LGB --feature-sets native agnostic_vcf agnostic agnostic_rank --thresholds inner_cv quantile conformal --config config/default.yaml --out results/extra/external_thresholds_HG002
```
- finished: 2026-12-08 09:44:38, duration 0 min 18 s, exit status 1

## Anotação STRAT de HG002/HG005 e validação externa refeita

- date: 2026-12-08 10:00:31 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: c94c7d2
- note: a primeira tentativa (09:03) correu annotate-strat sem --strat (lista vazia); refeito com caminhos explícitos

```bash
capf annotate-strat --tables results/HG002/chr20/tables/gatk.tsv.gz results/HG002/chr20/tables/freebayes.tsv.gz results/HG002/chr20/tables/bcftools.tsv.gz results/HG002/chr20/tables/octopus.tsv.gz --strat LOWMAP=/home/ceaul/postfilter/data/strat/GRCh38_lowmappabilityall.bed.gz --strat SEGDUP=/home/ceaul/postfilter/data/strat/GRCh38_segdups.bed.gz --strat HOMOPOL=/home/ceaul/postfilter/data/strat/GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5.bed.gz --strat TANDEM=/home/ceaul/postfilter/data/strat/GRCh38_AllTandemRepeats.bed.gz
```
- finished: 2026-12-08 10:02:09, duration 1 min 37 s, exit status 0

```bash
capf external --train results/HG001/chr20/tables/gatk.tsv.gz results/HG001/chr20/tables/freebayes.tsv.gz results/HG001/chr20/tables/bcftools.tsv.gz results/HG001/chr20/tables/octopus.tsv.gz --test results/HG002/chr20/tables/gatk.tsv.gz results/HG002/chr20/tables/freebayes.tsv.gz results/HG002/chr20/tables/bcftools.tsv.gz results/HG002/chr20/tables/octopus.tsv.gz --feature-sets native agnostic_vcf agnostic_vcf_rank agnostic agnostic_rank --config config/default.yaml --out results/analysis_external_HG002
```
- finished: 2026-12-08 10:32:38, duration 30 min 29 s, exit status 0

```bash
capf external --train results/HG001/chr20/tables/gatk.tsv.gz results/HG001/chr20/tables/freebayes.tsv.gz results/HG001/chr20/tables/bcftools.tsv.gz results/HG001/chr20/tables/octopus.tsv.gz --test results/HG002/chr20/tables/gatk.tsv.gz results/HG002/chr20/tables/freebayes.tsv.gz results/HG002/chr20/tables/bcftools.tsv.gz results/HG002/chr20/tables/octopus.tsv.gz --models LGB --feature-sets native agnostic_vcf agnostic agnostic_rank --thresholds inner_cv quantile conformal --config config/default.yaml --out results/extra/external_thresholds_HG002
```
- finished: 2026-12-08 10:35:39, duration 3 min 1 s, exit status 0

```bash
capf annotate-strat --tables results/HG005/chr20/tables/gatk.tsv.gz results/HG005/chr20/tables/freebayes.tsv.gz results/HG005/chr20/tables/bcftools.tsv.gz results/HG005/chr20/tables/octopus.tsv.gz --strat LOWMAP=/home/ceaul/postfilter/data/strat/GRCh38_lowmappabilityall.bed.gz --strat SEGDUP=/home/ceaul/postfilter/data/strat/GRCh38_segdups.bed.gz --strat HOMOPOL=/home/ceaul/postfilter/data/strat/GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5.bed.gz --strat TANDEM=/home/ceaul/postfilter/data/strat/GRCh38_AllTandemRepeats.bed.gz
```
- finished: 2026-12-08 10:37:10, duration 1 min 31 s, exit status 0

```bash
capf external --train results/HG001/chr20/tables/gatk.tsv.gz results/HG001/chr20/tables/freebayes.tsv.gz results/HG001/chr20/tables/bcftools.tsv.gz results/HG001/chr20/tables/octopus.tsv.gz --test results/HG005/chr20/tables/gatk.tsv.gz results/HG005/chr20/tables/freebayes.tsv.gz results/HG005/chr20/tables/bcftools.tsv.gz results/HG005/chr20/tables/octopus.tsv.gz --feature-sets native agnostic_vcf agnostic_vcf_rank agnostic agnostic_rank --config config/default.yaml --out results/analysis_external_HG005
```
- finished: 2026-12-08 11:07:59, duration 30 min 49 s, exit status 0

```bash
capf external --train results/HG001/chr20/tables/gatk.tsv.gz results/HG001/chr20/tables/freebayes.tsv.gz results/HG001/chr20/tables/bcftools.tsv.gz results/HG001/chr20/tables/octopus.tsv.gz --test results/HG005/chr20/tables/gatk.tsv.gz results/HG005/chr20/tables/freebayes.tsv.gz results/HG005/chr20/tables/bcftools.tsv.gz results/HG005/chr20/tables/octopus.tsv.gz --models LGB --feature-sets native agnostic_vcf agnostic agnostic_rank --thresholds inner_cv quantile conformal --config config/default.yaml --out results/extra/external_thresholds_HG005
```
- finished: 2026-12-08 11:10:57, duration 2 min 58 s, exit status 0
- note: validação externa refeita terminada

## Bloco A (continuação): curva de aprendizagem e importância

- date: 2026-12-08 12:35:16 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: c94c7d2
- note: a sessão blocoA fechou às 09:44: run() deixava set -e ativo e a falha (esperada) da validação externa sem STRAT_ terminou a shell; corrigido

```bash
capf learning-curve --tables results/HG001/chr20/tables/gatk.tsv.gz results/HG001/chr20/tables/freebayes.tsv.gz results/HG001/chr20/tables/bcftools.tsv.gz results/HG001/chr20/tables/octopus.tsv.gz --feature-sets native agnostic --models LGB --config config/default.yaml --out results/extra/learning_chr20
```
- finished: 2026-12-08 12:42:47, duration 7 min 31 s, exit status 0

```bash
capf importance --tables results/HG001/chr20/tables/gatk.tsv.gz results/HG001/chr20/tables/freebayes.tsv.gz results/HG001/chr20/tables/bcftools.tsv.gz results/HG001/chr20/tables/octopus.tsv.gz --feature-sets agnostic agnostic_rank --model LGB --config config/default.yaml --out results/extra/importance_chr20
```
- finished: 2026-12-08 12:53:43, duration 10 min 56 s, exit status 0
- note: Bloco A terminado

## Bloco B — preparação (viabilidade das ferramentas)

- date: 2026-12-08 14:46:51 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: db785ad

```bash
curl -sSfL -o /home/ceaul/postfilter/data/vqsr/hapmap_3.3.hg38.vcf.gz https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/hapmap_3.3.hg38.vcf.gz
```
- finished: 2026-12-08 14:46:53, duration 0 min 2 s, exit status 0

```bash
curl -sSfL -o /home/ceaul/postfilter/data/vqsr/hapmap_3.3.hg38.vcf.gz.tbi https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/hapmap_3.3.hg38.vcf.gz.tbi
```
- finished: 2026-12-08 14:46:54, duration 0 min 1 s, exit status 0
- file: `/home/ceaul/postfilter/data/vqsr/hapmap_3.3.hg38.vcf.gz`  size: 60M  md5: `d05ac6b9a247a21ce0030c7494194da9`  modified: 2026-12-08

```bash
curl -sSfL -o /home/ceaul/postfilter/data/vqsr/1000G_omni2.5.hg38.vcf.gz https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/1000G_omni2.5.hg38.vcf.gz
```
- finished: 2026-12-08 14:46:57, duration 0 min 3 s, exit status 0

```bash
curl -sSfL -o /home/ceaul/postfilter/data/vqsr/1000G_omni2.5.hg38.vcf.gz.tbi https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/1000G_omni2.5.hg38.vcf.gz.tbi
```
- finished: 2026-12-08 14:46:57, duration 0 min 0 s, exit status 0
- file: `/home/ceaul/postfilter/data/vqsr/1000G_omni2.5.hg38.vcf.gz`  size: 51M  md5: `345b811a791f6704996b8bca4c8a16d9`  modified: 2026-12-08

```bash
curl -sSfL -o /home/ceaul/postfilter/data/vqsr/1000G_phase1.snps.high_confidence.hg38.vcf.gz https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/1000G_phase1.snps.high_confidence.hg38.vcf.gz
```
- finished: 2026-12-08 14:47:40, duration 0 min 43 s, exit status 0

```bash
curl -sSfL -o /home/ceaul/postfilter/data/vqsr/1000G_phase1.snps.high_confidence.hg38.vcf.gz.tbi https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/1000G_phase1.snps.high_confidence.hg38.vcf.gz.tbi
```
- finished: 2026-12-08 14:47:41, duration 0 min 1 s, exit status 0
- file: `/home/ceaul/postfilter/data/vqsr/1000G_phase1.snps.high_confidence.hg38.vcf.gz`  size: 1.8G  md5: `b2979b47800b59b41920bf5432c4b2a0`  modified: 2026-12-08

```bash
curl -sSfL -o /home/ceaul/postfilter/data/vqsr/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz
```
- finished: 2026-12-08 14:47:45, duration 0 min 1 s, exit status 0

```bash
curl -sSfL -o /home/ceaul/postfilter/data/vqsr/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz.tbi https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz.tbi
```
- finished: 2026-12-08 14:47:46, duration 0 min 1 s, exit status 0
- file: `/home/ceaul/postfilter/data/vqsr/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz`  size: 20M  md5: `2e02696032dcfe95ff0324f4a13508e3`  modified: 2026-12-08

```bash
curl -sSfL -o /home/ceaul/postfilter/data/vqsr/Axiom_Exome_Plus.genotypes.all_populations.poly.hg38.vcf.gz https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Axiom_Exome_Plus.genotypes.all_populations.poly.hg38.vcf.gz
```
- finished: 2026-12-08 14:47:47, duration 0 min 1 s, exit status 0

```bash
curl -sSfL -o /home/ceaul/postfilter/data/vqsr/Axiom_Exome_Plus.genotypes.all_populations.poly.hg38.vcf.gz.tbi https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Axiom_Exome_Plus.genotypes.all_populations.poly.hg38.vcf.gz.tbi
```
- finished: 2026-12-08 14:47:48, duration 0 min 1 s, exit status 0
- file: `/home/ceaul/postfilter/data/vqsr/Axiom_Exome_Plus.genotypes.all_populations.poly.hg38.vcf.gz`  size: 3.0M  md5: `caf24e75a9ab3d70ab5474e19ad30ddc`  modified: 2026-12-08

contig names (first 3):
```
reference: chr1 chr2 chr3
hapmap:    chr1 chr2 chr3
WGS gatk:  
WGS gatk header contigs: 2580
reference contigs: 195
```

```bash
gatk CNNScoreVariants -V 'results/HG001/chr20/norm/gatk.vcf.gz' -R '/home/ceaul/postfilter/data/ref/GRCh38.fa' -L 'chr20:10000001-11000000' -O 'results/blocoB_setup/cnn1d.vcf.gz' > 'results/blocoB_setup/cnn1d.log' 2>&1
```
- finished: 2026-12-08 14:47:50, duration 0 min 2 s, exit status 2

## Bloco B — preparação (viabilidade das ferramentas)

- date: 2026-12-08 14:53:35 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: 8591473
- file: `/home/ceaul/postfilter/data/vqsr/hapmap_3.3.hg38.vcf.gz`  size: 60M  md5: `d05ac6b9a247a21ce0030c7494194da9`  modified: 2026-12-08
- file: `/home/ceaul/postfilter/data/vqsr/1000G_omni2.5.hg38.vcf.gz`  size: 51M  md5: `345b811a791f6704996b8bca4c8a16d9`  modified: 2026-12-08
- file: `/home/ceaul/postfilter/data/vqsr/1000G_phase1.snps.high_confidence.hg38.vcf.gz`  size: 1.8G  md5: `b2979b47800b59b41920bf5432c4b2a0`  modified: 2026-12-08
- file: `/home/ceaul/postfilter/data/vqsr/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz`  size: 20M  md5: `2e02696032dcfe95ff0324f4a13508e3`  modified: 2026-12-08
- file: `/home/ceaul/postfilter/data/vqsr/Axiom_Exome_Plus.genotypes.all_populations.poly.hg38.vcf.gz`  size: 3.0M  md5: `caf24e75a9ab3d70ab5474e19ad30ddc`  modified: 2026-12-08

contig names (first 3):
```
reference: chr1 chr2 chr3
hapmap:    chr1 chr2 chr3
WGS gatk:  
WGS gatk header contigs: 2580
reference contigs: 195
```

```bash
gatk NVScoreVariants -V 'results/HG001/chr20/norm/gatk.vcf.gz' -R '/home/ceaul/postfilter/data/ref/GRCh38.fa' -L 'chr20:10000001-11000000' -O 'results/blocoB_setup/nv1d.vcf.gz' > 'results/blocoB_setup/nv1d.log' 2>&1
```
- finished: 2026-12-08 14:53:41, duration 0 min 2 s, exit status 1

```bash
gatk NVScoreVariants -V 'results/HG001/chr20/norm/gatk.vcf.gz' -R '/home/ceaul/postfilter/data/ref/GRCh38.fa' -I 'results/HG001/chr20/bam/HG001.chr20.bam' --tensor-type read_tensor -L 'chr20:10000001-11000000' -O 'results/blocoB_setup/nv2d.vcf.gz' > 'results/blocoB_setup/nv2d.log' 2>&1
```
- finished: 2026-12-08 14:53:43, duration 0 min 2 s, exit status 1

nv1d (last lines):
```
***********************************************************************

A USER ERROR has occurred: -L is not a recognized option

***********************************************************************
Set the system property GATK_STACKTRACE_ON_USER_EXCEPTION (--java-options '-DGATK_STACKTRACE_ON_USER_EXCEPTION=true') to print the stack trace.
```

nv2d (last lines):
```
***********************************************************************

A USER ERROR has occurred: -L is not a recognized option

***********************************************************************
Set the system property GATK_STACKTRACE_ON_USER_EXCEPTION (--java-options '-DGATK_STACKTRACE_ON_USER_EXCEPTION=true') to print the stack trace.
```

```bash
mamba create -y -q -n clair3 -c conda-forge -c bioconda clair3-illumina
```
- finished: 2026-12-08 14:55:22, duration 1 min 38 s, exit status 0
- clair3 version: Clair3 v2.0.6
- clair3 Illumina model: /home/ceaul/miniforge3/envs/clair3/bin/models/ilmn

```bash
conda run --no-capture-output -n clair3 run_clair3.sh --bam_fn=results/HG001/chr20/bam/HG001.chr20.bam --ref_fn=/home/ceaul/postfilter/data/ref/GRCh38.fa --threads=8 --platform=ilmn --model_path=/home/ceaul/miniforge3/envs/clair3/bin/models/ilmn --output=results/blocoB_setup/clair3_test --bed_fn=results/blocoB_setup/test.bed
```
- finished: 2026-12-08 15:10:39, duration 15 min 12 s, exit status 0
- clair3 test calls: 1562

```bash
mamba create -y -q -n deepvariant -c conda-forge -c bioconda deepvariant
```
- finished: 2026-12-08 15:12:35, duration 1 min 55 s, exit status 0
- deepvariant scripts: dv_call_variants.py dv_make_examples.py dv_postprocess_variants.py
- note: Bloco B preparação terminada

## Bloco B — preparação 2 (ambiente Python do GATK, modelo DeepVariant)

- date: 2026-12-08 15:35:17 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: 74c4a81

```bash
curl -sSfL -o /home/ceaul/postfilter/data/tools/gatk-4.6.2.0.zip https://github.com/broadinstitute/gatk/releases/download/4.6.2.0/gatk-4.6.2.0.zip
```
- finished: 2026-12-08 15:35:43, duration 0 min 25 s, exit status 0

```bash
unzip -o -q /home/ceaul/postfilter/data/tools/gatk-4.6.2.0.zip gatk-4.6.2.0/gatkcondaenv.yml gatk-4.6.2.0/gatkPythonPackageArchive.zip -d /home/ceaul/postfilter/data/tools
```
- finished: 2026-12-08 15:35:43, duration 0 min 0 s, exit status 0

```bash
cd '/home/ceaul/postfilter/data/tools/gatk-4.6.2.0' && mamba env create -q -n gatk -f gatkcondaenv.yml
```
- finished: 2026-12-08 15:38:45, duration 3 min 2 s, exit status 0
- gatk python env: ERROR conda.cli.main_run:execute(148): `conda run python -c import scorevariants, torch; print(\"scorevariants ok, torch\", torch.__version__)` failed. (See above for error)

```bash
PATH='/home/ceaul/miniforge3/envs/gatk/bin':$PATH gatk NVScoreVariants -V 'results/blocoB_setup/test.vcf.gz' -R '/home/ceaul/postfilter/data/ref/GRCh38.fa' -O 'results/blocoB_setup/nv1d.vcf.gz' > 'results/blocoB_setup/nv1d.log' 2>&1
```
- finished: 2026-12-08 15:40:10, duration 1 min 15 s, exit status 0

```bash
PATH='/home/ceaul/miniforge3/envs/gatk/bin':$PATH gatk NVScoreVariants -V 'results/blocoB_setup/test.vcf.gz' -R '/home/ceaul/postfilter/data/ref/GRCh38.fa' -I results/HG001/chr20/bam/HG001.chr20.bam --tensor-type read_tensor -O 'results/blocoB_setup/nv2d.vcf.gz' > 'results/blocoB_setup/nv2d.log' 2>&1
```
- finished: 2026-12-08 15:41:42, duration 1 min 32 s, exit status 0

nv1d:
```
Runtime.totalMemory()=113246208
Tool returned:
0
CNN_1D=3.448
```

nv2d:
```
Runtime.totalMemory()=104857600
Tool returned:
0
CNN_2D=8.845
```

```bash
python - 1.10.0 /home/ceaul/postfilter/data/deepvariant/1.10.0/wgs
```
- finished: 2026-12-08 15:41:47, duration 0 min 5 s, exit status 0
- deepvariant model files: 5 in /home/ceaul/postfilter/data/deepvariant/1.10.0/wgs

dv_make_examples.py --help (first lines):
```
/home/ceaul/miniforge3/envs/deepvariant/bin/python: can't open file '/home/ceaul/miniforge3/envs/deepvariant/BINARYSUB/make_examples.zip': [Errno 2] No such file or directory
usage: dv_make_examples.py [--cores CORES] --sample SAMPLE --ref REF --reads
                           READS [--regions REGIONS] --logdir LOGDIR
                           --examples EXAMPLES [--gvcf GVCF] [-h]
dv_make_examples.py: error: the following arguments are required: --sample, --ref, --reads, --logdir, --examples
ERROR conda.cli.main_run:execute(148): `conda run dv_make_examples.py --help` failed. (See above for error)
Baseline DeepVariant arguments


Wrapper arguments
usage: dv_make_examples.py [--cores CORES] --sample SAMPLE --ref REF --reads
                           READS [--regions REGIONS] --logdir LOGDIR
                           --examples EXAMPLES [--gvcf GVCF] [-h]

DeepVariant make_examples wrapper

options:
  --cores CORES
  --sample SAMPLE      Sample name
  --ref REF            Reference genome
  --reads READS        Input BAM file
  --regions REGIONS    Genomic region to process
  --logdir LOGDIR
  --examples EXAMPLES  Output directory for examples
  --gvcf GVCF          Output directory for gvcf files. Generates output files
```

```bash
conda run --no-capture-output -n deepvariant dv_make_examples.py --cores 8 --ref /home/ceaul/postfilter/data/ref/GRCh38.fa --reads results/HG001/chr20/bam/HG001.chr20.bam --sample HG001 --regions chr20:10000001-11000000 --examples results/blocoB_setup/dv_test/examples --logdir results/blocoB_setup/dv_test/logs
```
- finished: 2026-12-08 15:41:52, duration 0 min 2 s, exit status 255

```bash
conda run --no-capture-output -n deepvariant dv_call_variants.py --cores 8 --sample HG001 --examples results/blocoB_setup/dv_test/examples --model /home/ceaul/postfilter/data/deepvariant/1.10.0/wgs --outfile results/blocoB_setup/dv_test/calls.tfrecord.gz
```
- finished: 2026-12-08 15:41:54, duration 0 min 2 s, exit status 2

```bash
conda run --no-capture-output -n deepvariant dv_postprocess_variants.py --ref /home/ceaul/postfilter/data/ref/GRCh38.fa --infile results/blocoB_setup/dv_test/calls.tfrecord.gz --outfile results/blocoB_setup/dv_test/HG001.test.vcf.gz
```
- finished: 2026-12-08 15:41:56, duration 0 min 2 s, exit status 2
- deepvariant test calls: 0
- note: Bloco B preparação 2 terminada

## Bloco B — VQSR no genoma completo (GATK, HG001)

- date: 2026-12-08 16:36:25 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: e7d9400
- note: Recursos de treino do VQSR: HapMap 3.3, Omni 2.5, 1000G fase 1 (SNPs); Mills e Axiom Exome Plus (indels). Não usam os labels GIAB. HapMap e Omni incluem genótipos de NA12878, como no uso habitual do VQSR.

```bash
set -o pipefail; bcftools view -t 'chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr20,chr21,chr22' '/home/ceaul/postfilter/data/wgs/NA12878.wgs.gatk.vcf.gz' -Ou | bcftools reheader --fai '/home/ceaul/postfilter/data/ref/GRCh38.fa.fai' | bcftools view -Oz -o 'results/blocoB/vqsr/input.vcf.gz' && tabix -f -p vcf 'results/blocoB/vqsr/input.vcf.gz'
```
- finished: 2026-12-08 16:36:54, duration 0 min 29 s, exit status 0

```bash
gatk --java-options -Xmx10g VariantRecalibrator -R /home/ceaul/postfilter/data/ref/GRCh38.fa -V results/blocoB/vqsr/input.vcf.gz -mode SNP --resource:hapmap,known=false,training=true,truth=true,prior=15 /home/ceaul/postfilter/data/vqsr/hapmap_3.3.hg38.vcf.gz --resource:omni,known=false,training=true,truth=true,prior=12 /home/ceaul/postfilter/data/vqsr/1000G_omni2.5.hg38.vcf.gz --resource:1000G,known=false,training=true,truth=false,prior=10 /home/ceaul/postfilter/data/vqsr/1000G_phase1.snps.high_confidence.hg38.vcf.gz -an QD -an MQ -an MQRankSum -an ReadPosRankSum -an FS -an SOR -an DP -tranche 100.0 -tranche 99.9 -tranche 99.0 -tranche 90.0 -O results/blocoB/vqsr/snp.recal --tranches-file results/blocoB/vqsr/snp.tranches
```
- finished: 2026-12-08 17:01:13, duration 24 min 19 s, exit status 0

```bash
gatk --java-options -Xmx10g VariantRecalibrator -R /home/ceaul/postfilter/data/ref/GRCh38.fa -V results/blocoB/vqsr/input.vcf.gz -mode INDEL --resource:mills,known=false,training=true,truth=true,prior=12 /home/ceaul/postfilter/data/vqsr/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz --resource:axiomPoly,known=false,training=true,truth=false,prior=10 /home/ceaul/postfilter/data/vqsr/Axiom_Exome_Plus.genotypes.all_populations.poly.hg38.vcf.gz -an QD -an DP -an FS -an SOR -an ReadPosRankSum -an MQRankSum --max-gaussians 4 -tranche 100.0 -tranche 99.9 -tranche 99.0 -tranche 90.0 -O results/blocoB/vqsr/indel.recal --tranches-file results/blocoB/vqsr/indel.tranches
```
- finished: 2026-12-08 17:02:48, duration 1 min 35 s, exit status 0

```bash
gatk --java-options -Xmx8g ApplyVQSR -R /home/ceaul/postfilter/data/ref/GRCh38.fa -V results/blocoB/vqsr/input.vcf.gz -mode SNP --recal-file results/blocoB/vqsr/snp.recal --tranches-file results/blocoB/vqsr/snp.tranches --truth-sensitivity-filter-level 99.7 -O results/blocoB/vqsr/snp_applied.vcf.gz
```
- finished: 2026-12-08 17:04:11, duration 1 min 23 s, exit status 0

```bash
gatk --java-options -Xmx8g ApplyVQSR -R /home/ceaul/postfilter/data/ref/GRCh38.fa -V results/blocoB/vqsr/snp_applied.vcf.gz -mode INDEL --recal-file results/blocoB/vqsr/indel.recal --tranches-file results/blocoB/vqsr/indel.tranches --truth-sensitivity-filter-level 99.0 -O results/blocoB/vqsr/vqsr.vcf.gz
```
- finished: 2026-12-08 17:05:30, duration 1 min 19 s, exit status 0

```bash
set -o pipefail; bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s 'results/blocoB/vqsr/vqsr.vcf.gz' -Oz -o 'results/blocoB/vqsr/vqsr.norm.vcf.gz'
```
- finished: 2026-12-08 17:06:18, duration 0 min 48 s, exit status 0

```bash
capf annotate-score --vcf results/blocoB/vqsr/vqsr.norm.vcf.gz --tags VQSLOD --tables results/WGS/tables/gatk.chr10.tsv.gz results/WGS/tables/gatk.chr11.tsv.gz results/WGS/tables/gatk.chr12.tsv.gz results/WGS/tables/gatk.chr13.tsv.gz results/WGS/tables/gatk.chr14.tsv.gz results/WGS/tables/gatk.chr15.tsv.gz results/WGS/tables/gatk.chr16.tsv.gz results/WGS/tables/gatk.chr17.tsv.gz results/WGS/tables/gatk.chr18.tsv.gz results/WGS/tables/gatk.chr19.tsv.gz results/WGS/tables/gatk.chr1.tsv.gz results/WGS/tables/gatk.chr20.tsv.gz results/WGS/tables/gatk.chr21.tsv.gz results/WGS/tables/gatk.chr22.tsv.gz results/WGS/tables/gatk.chr2.tsv.gz results/WGS/tables/gatk.chr3.tsv.gz results/WGS/tables/gatk.chr4.tsv.gz results/WGS/tables/gatk.chr5.tsv.gz results/WGS/tables/gatk.chr6.tsv.gz results/WGS/tables/gatk.chr7.tsv.gz results/WGS/tables/gatk.chr8.tsv.gz results/WGS/tables/gatk.chr9.tsv.gz
```
- finished: 2026-12-08 17:15:19, duration 9 min 1 s, exit status 0

## Bloco B — NVScoreVariants (CNN 1D e 2D), chr20 GATK

- date: 2026-12-08 17:15:19 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: e7d9400

```bash
PATH='/home/ceaul/miniforge3/envs/gatk/bin':$PATH gatk NVScoreVariants -V 'results/HG001/chr20/norm/gatk.vcf.gz' -R '/home/ceaul/postfilter/data/ref/GRCh38.fa'  -O 'results/blocoB/nv/HG001/1d.vcf.gz' > 'results/blocoB/nv/HG001/1d.log' 2>&1
```
- finished: 2026-12-08 17:20:16, duration 4 min 57 s, exit status 0

```bash
PATH='/home/ceaul/miniforge3/envs/gatk/bin':$PATH gatk NVScoreVariants -V 'results/HG001/chr20/norm/gatk.vcf.gz' -R '/home/ceaul/postfilter/data/ref/GRCh38.fa' -I results/HG001/chr20/bam/HG001.chr20.bam --tensor-type read_tensor -O 'results/blocoB/nv/HG001/2d.vcf.gz' > 'results/blocoB/nv/HG001/2d.log' 2>&1
```
- finished: 2026-12-08 18:37:18, duration 77 min 2 s, exit status 0

```bash
capf annotate-score --vcf results/blocoB/nv/HG001/1d.vcf.gz --tags CNN_1D --tables results/HG001/chr20/tables/gatk.tsv.gz
```
- finished: 2026-12-08 18:37:37, duration 0 min 19 s, exit status 0

```bash
capf annotate-score --vcf results/blocoB/nv/HG001/2d.vcf.gz --tags CNN_2D --tables results/HG001/chr20/tables/gatk.tsv.gz
```
- finished: 2026-12-08 18:37:54, duration 0 min 17 s, exit status 0

```bash
PATH='/home/ceaul/miniforge3/envs/gatk/bin':$PATH gatk NVScoreVariants -V 'results/HG002/chr20/norm/gatk.vcf.gz' -R '/home/ceaul/postfilter/data/ref/GRCh38.fa'  -O 'results/blocoB/nv/HG002/1d.vcf.gz' > 'results/blocoB/nv/HG002/1d.log' 2>&1
```
- finished: 2026-12-08 18:42:46, duration 4 min 52 s, exit status 0

```bash
PATH='/home/ceaul/miniforge3/envs/gatk/bin':$PATH gatk NVScoreVariants -V 'results/HG002/chr20/norm/gatk.vcf.gz' -R '/home/ceaul/postfilter/data/ref/GRCh38.fa' -I results/HG002/chr20/bam/HG002.chr20.bam --tensor-type read_tensor -O 'results/blocoB/nv/HG002/2d.vcf.gz' > 'results/blocoB/nv/HG002/2d.log' 2>&1
```
- finished: 2026-12-08 20:01:37, duration 78 min 51 s, exit status 0

```bash
capf annotate-score --vcf results/blocoB/nv/HG002/1d.vcf.gz --tags CNN_1D --tables results/HG002/chr20/tables/gatk.tsv.gz
```
- finished: 2026-12-08 20:01:56, duration 0 min 19 s, exit status 0

```bash
capf annotate-score --vcf results/blocoB/nv/HG002/2d.vcf.gz --tags CNN_2D --tables results/HG002/chr20/tables/gatk.tsv.gz
```
- finished: 2026-12-08 20:02:15, duration 0 min 19 s, exit status 0

```bash
PATH='/home/ceaul/miniforge3/envs/gatk/bin':$PATH gatk NVScoreVariants -V 'results/HG005/chr20/norm/gatk.vcf.gz' -R '/home/ceaul/postfilter/data/ref/GRCh38.fa'  -O 'results/blocoB/nv/HG005/1d.vcf.gz' > 'results/blocoB/nv/HG005/1d.log' 2>&1
```
- finished: 2026-12-08 20:07:08, duration 4 min 53 s, exit status 0

```bash
PATH='/home/ceaul/miniforge3/envs/gatk/bin':$PATH gatk NVScoreVariants -V 'results/HG005/chr20/norm/gatk.vcf.gz' -R '/home/ceaul/postfilter/data/ref/GRCh38.fa' -I results/HG005/chr20/bam/HG005.chr20.bam --tensor-type read_tensor -O 'results/blocoB/nv/HG005/2d.vcf.gz' > 'results/blocoB/nv/HG005/2d.log' 2>&1
```
- finished: 2026-12-08 21:38:56, duration 91 min 48 s, exit status 0

```bash
capf annotate-score --vcf results/blocoB/nv/HG005/1d.vcf.gz --tags CNN_1D --tables results/HG005/chr20/tables/gatk.tsv.gz
```
- finished: 2026-12-08 21:39:15, duration 0 min 19 s, exit status 0

```bash
capf annotate-score --vcf results/blocoB/nv/HG005/2d.vcf.gz --tags CNN_2D --tables results/HG005/chr20/tables/gatk.tsv.gz
```
- finished: 2026-12-08 21:39:32, duration 0 min 17 s, exit status 0

## Bloco B — Clair3 e DeepVariant (chr20)

- date: 2026-12-08 21:39:32 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: e7d9400

```bash
workflow/run_sample.sh config/samples.tsv HG001
```

## run_sample.sh — HG001, chr20

- date: 2026-12-08 21:39:32 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: e7d9400
- sample: HG001
- region: chr20
- subsampling fraction / seed: 0.16 / 42
- threads: 8
- callers: deepvariant clair3
- remote file: `https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/NA12878/NIST_NA12878_HG001_HiSeq_300x/NHGRI_Illumina300X_novoalign_bams/HG001.GRCh38_full_plus_hs38d1_analysis_set_minus_alts.300x.bam`
- file: `/home/ceaul/postfilter/data/ref/GRCh38.fa`  size: 3.0G  md5: `a6da8681616c05eb542f1d91606a7b2f`  modified: 2014-01-11
- file: `/home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz`  size: 121M  md5: `ec61d76ad725d808e3a9e1c8acec402a`  modified: 2021-09-20
- file: `/home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.bed`  size: 15M  md5: `e1ea90c830f981d29a46043eb618e7bf`  modified: 2021-09-20

Tool versions:

```
python: Python 3.11.17
capf: capf 2.0.0.dev0
numpy: 2.4.6
pandas: 3.0.6
scipy: 1.17.1
sklearn: 1.9.1
lightgbm: 4.7.0
pysam: 0.24.1
matplotlib: 3.11.2
samtools: samtools 1.24 Using htslib 1.24 
bcftools/htslib: bcftools 1.24 Using htslib 1.24 
gatk: The Genome Analysis Toolkit (GATK) v4.6.2.0
freebayes: version:  v1.3.10
octopus: octopus version 0.7.4
rtg: Product: RTG Tools 3.13
conda env: capf
```
- exact environment: `results/environment.capf.lock.yml`

### 1. Regional, downsampled BAM
- note: BAM already present, not regenerated
- mapped reads in chr20: 19290813
- file: `results/HG001/chr20/bam/HG001.chr20.bam`  size: 1.9G  md5: `83c9132f505d109ede3abe0a71662125`  modified: 2026-10-20

### 2. Variant calling (raw, unfiltered)

```bash
/home/ceaul/.local/bin/udocker run -v /home/ceaul/postfilter/capf:/work -v /home/ceaul/postfilter/data/ref:/ref dv /opt/deepvariant/bin/run_deepvariant --model_type=WGS --ref=/ref/GRCh38.fa --reads=/work/results/HG001/chr20/bam/HG001.chr20.bam --regions=chr20 --num_shards=8 --output_vcf=/work/results/HG001/chr20/calls/deepvariant.vcf.gz --intermediate_results_dir=/work/results/HG001/chr20/calls/dv_tmp
```
- finished: 2026-12-08 22:12:26, duration 32 min 28 s, exit status 0
- deepvariant raw records: 160888

```bash
conda run --no-capture-output -n clair3 run_clair3.sh --bam_fn=results/HG001/chr20/bam/HG001.chr20.bam --ref_fn=/home/ceaul/postfilter/data/ref/GRCh38.fa --threads=8 --platform=ilmn --model_path=/home/ceaul/miniforge3/envs/clair3/bin/models/ilmn --output=results/HG001/chr20/calls/clair3_out --ctg_name=chr20
```
- finished: 2026-12-08 22:58:57, duration 46 min 28 s, exit status 0
- clair3 raw records: 111068

### 3. Normalisation

```bash
set -o pipefail; bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s 'results/HG001/chr20/calls/deepvariant.vcf.gz' -Ou | bcftools sort -Oz -o 'results/HG001/chr20/norm/deepvariant.vcf.gz'
```
- finished: 2026-12-08 22:58:59, duration 0 min 1 s, exit status 0

```bash
tabix -f -p vcf results/HG001/chr20/norm/deepvariant.vcf.gz
```
- finished: 2026-12-08 22:58:59, duration 0 min 0 s, exit status 0
- deepvariant normalised records: 162822

```bash
set -o pipefail; bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s 'results/HG001/chr20/calls/clair3.vcf.gz' -Ou | bcftools sort -Oz -o 'results/HG001/chr20/norm/clair3.vcf.gz'
```
- finished: 2026-12-08 22:59:00, duration 0 min 1 s, exit status 0

```bash
tabix -f -p vcf results/HG001/chr20/norm/clair3.vcf.gz
```
- finished: 2026-12-08 22:59:00, duration 0 min 0 s, exit status 0
- clair3 normalised records: 111824

### 4. Labelling with vcfeval
- benchmark bases in chr20: 56000154

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG001/chr20/norm/deepvariant.vcf.gz -e results/HG001/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 8 -o results/HG001/chr20/vcfeval/deepvariant.genotype
```
- finished: 2026-12-08 22:59:49, duration 0 min 49 s, exit status 0

vcfeval summary, deepvariant, genotype match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
    4.000              78573          78948        447        576     0.9944       0.9927     0.9935
     None              78581          78956        466        568     0.9941       0.9928     0.9935
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG001/chr20/norm/deepvariant.vcf.gz -e results/HG001/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 8 --squash-ploidy -o results/HG001/chr20/vcfeval/deepvariant.allele
```
- finished: 2026-12-08 23:00:38, duration 0 min 49 s, exit status 0

vcfeval summary, deepvariant, allele match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
    2.000              78806          78814        608        343     0.9923       0.9957     0.9940
     None              78806          78814        608        343     0.9923       0.9957     0.9940
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG001/chr20/norm/clair3.vcf.gz -e results/HG001/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 8 -o results/HG001/chr20/vcfeval/clair3.genotype
```
- finished: 2026-12-08 23:01:26, duration 0 min 48 s, exit status 0

vcfeval summary, clair3, genotype match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
    0.000              77772          77948        608       1377     0.9923       0.9826     0.9874
     None              77772          77948        608       1377     0.9923       0.9826     0.9874
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG001/chr20/norm/clair3.vcf.gz -e results/HG001/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 8 --squash-ploidy -o results/HG001/chr20/vcfeval/clair3.allele
```
- finished: 2026-12-08 23:02:21, duration 0 min 55 s, exit status 0

vcfeval summary, clair3, allele match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
    0.000              78075          78076        480       1074     0.9939       0.9864     0.9901
     None              78075          78076        480       1074     0.9939       0.9864     0.9901
```

### 5. Feature tables
- file: `/home/ceaul/postfilter/data/strat/GRCh38_lowmappabilityall.bed.gz`  size: 4.3M  md5: `8a78766bb99abf1d25a5b307d49a0324`  modified: 2025-04-24
- file: `/home/ceaul/postfilter/data/strat/GRCh38_segdups.bed.gz`  size: 64K  md5: `72ec3f7db18ef9318c64b1df271703fe`  modified: 2025-04-24
- file: `/home/ceaul/postfilter/data/strat/GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5.bed.gz`  size: 24M  md5: `e4ff8193cf3a1f87b3f75b11d1bfc6d7`  modified: 2025-04-24
- file: `/home/ceaul/postfilter/data/strat/GRCh38_AllTandemRepeats.bed.gz`  size: 8.9M  md5: `d27d2b4e43e46a724da4934333cf0367`  modified: 2025-04-24

```bash
capf build-table --calls results/HG001/chr20/vcfeval/deepvariant.genotype/calls.vcf.gz --baseline results/HG001/chr20/vcfeval/deepvariant.genotype/baseline.vcf.gz --caller deepvariant --sample-name HG001 --reference /home/ceaul/postfilter/data/ref/GRCh38.fa --bam results/HG001/chr20/bam/HG001.chr20.bam --strat LOWMAP=/home/ceaul/postfilter/data/strat/GRCh38_lowmappabilityall.bed.gz --strat SEGDUP=/home/ceaul/postfilter/data/strat/GRCh38_segdups.bed.gz --strat HOMOPOL=/home/ceaul/postfilter/data/strat/GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5.bed.gz --strat TANDEM=/home/ceaul/postfilter/data/strat/GRCh38_AllTandemRepeats.bed.gz --out results/HG001/chr20/tables/deepvariant.tsv.gz
```
- finished: 2026-12-08 23:15:20, duration 12 min 59 s, exit status 0
- deepvariant labelled records (TP+FP): 79422

```bash
capf build-table --calls results/HG001/chr20/vcfeval/clair3.genotype/calls.vcf.gz --baseline results/HG001/chr20/vcfeval/clair3.genotype/baseline.vcf.gz --caller clair3 --sample-name HG001 --reference /home/ceaul/postfilter/data/ref/GRCh38.fa --bam results/HG001/chr20/bam/HG001.chr20.bam --strat LOWMAP=/home/ceaul/postfilter/data/strat/GRCh38_lowmappabilityall.bed.gz --strat SEGDUP=/home/ceaul/postfilter/data/strat/GRCh38_segdups.bed.gz --strat HOMOPOL=/home/ceaul/postfilter/data/strat/GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5.bed.gz --strat TANDEM=/home/ceaul/postfilter/data/strat/GRCh38_AllTandemRepeats.bed.gz --out results/HG001/chr20/tables/clair3.tsv.gz
```
- finished: 2026-12-08 23:27:46, duration 12 min 26 s, exit status 0
- clair3 labelled records (TP+FP): 78556
- note: run_sample.sh finished for HG001
- finished: 2026-12-08 23:27:47, duration 108 min 15 s, exit status 0

```bash
workflow/run_sample.sh config/samples.tsv HG002
```

## run_sample.sh — HG002, chr20

- date: 2026-12-08 23:27:47 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: e7d9400
- sample: HG002
- region: chr20
- subsampling fraction / seed: 0.16 / 42
- threads: 8
- callers: deepvariant clair3
- remote file: `https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/NIST_HiSeq_HG002_Homogeneity-10953946/NHGRI_Illumina300X_AJtrio_novoalign_bams/HG002.GRCh38.300x.bam`
- file: `/home/ceaul/postfilter/data/ref/GRCh38.fa`  size: 3.0G  md5: `a6da8681616c05eb542f1d91606a7b2f`  modified: 2014-01-11
- file: `/home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz`  size: 150M  md5: `dc750b3807d4af1f7ffec852e9c2f771`  modified: 2020-12-07
- file: `/home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed`  size: 11M  md5: `97265e922a97c69a0391cf3f92a89b8b`  modified: 2020-12-04

Tool versions:

```
python: Python 3.11.17
capf: capf 2.0.0.dev0
numpy: 2.4.6
pandas: 3.0.6
scipy: 1.17.1
sklearn: 1.9.1
lightgbm: 4.7.0
pysam: 0.24.1
matplotlib: 3.11.2
samtools: samtools 1.24 Using htslib 1.24 
bcftools/htslib: bcftools 1.24 Using htslib 1.24 
gatk: The Genome Analysis Toolkit (GATK) v4.6.2.0
freebayes: version:  v1.3.10
octopus: octopus version 0.7.4
rtg: Product: RTG Tools 3.13
conda env: capf
```
- exact environment: `results/environment.capf.lock.yml`

### 1. Regional, downsampled BAM
- note: BAM already present, not regenerated
- mapped reads in chr20: 19693099
- file: `results/HG002/chr20/bam/HG002.chr20.bam`  size: 1.9G  md5: `50d6bb97f0711d69046505f144a688b1`  modified: 2026-12-04

### 2. Variant calling (raw, unfiltered)

```bash
/home/ceaul/.local/bin/udocker run -v /home/ceaul/postfilter/capf:/work -v /home/ceaul/postfilter/data/ref:/ref dv /opt/deepvariant/bin/run_deepvariant --model_type=WGS --ref=/ref/GRCh38.fa --reads=/work/results/HG002/chr20/bam/HG002.chr20.bam --regions=chr20 --num_shards=8 --output_vcf=/work/results/HG002/chr20/calls/deepvariant.vcf.gz --intermediate_results_dir=/work/results/HG002/chr20/calls/dv_tmp
```
- finished: 2026-12-09 00:04:02, duration 35 min 44 s, exit status 0
- deepvariant raw records: 161863

```bash
conda run --no-capture-output -n clair3 run_clair3.sh --bam_fn=results/HG002/chr20/bam/HG002.chr20.bam --ref_fn=/home/ceaul/postfilter/data/ref/GRCh38.fa --threads=8 --platform=ilmn --model_path=/home/ceaul/miniforge3/envs/clair3/bin/models/ilmn --output=results/HG002/chr20/calls/clair3_out --ctg_name=chr20
```
- finished: 2026-12-09 00:51:23, duration 47 min 18 s, exit status 0
- clair3 raw records: 112178

### 3. Normalisation

```bash
set -o pipefail; bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s 'results/HG002/chr20/calls/deepvariant.vcf.gz' -Ou | bcftools sort -Oz -o 'results/HG002/chr20/norm/deepvariant.vcf.gz'
```
- finished: 2026-12-09 00:51:24, duration 0 min 1 s, exit status 0

```bash
tabix -f -p vcf results/HG002/chr20/norm/deepvariant.vcf.gz
```
- finished: 2026-12-09 00:51:24, duration 0 min 0 s, exit status 0
- deepvariant normalised records: 163889

```bash
set -o pipefail; bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s 'results/HG002/chr20/calls/clair3.vcf.gz' -Ou | bcftools sort -Oz -o 'results/HG002/chr20/norm/clair3.vcf.gz'
```
- finished: 2026-12-09 00:51:25, duration 0 min 0 s, exit status 0

```bash
tabix -f -p vcf results/HG002/chr20/norm/clair3.vcf.gz
```
- finished: 2026-12-09 00:51:26, duration 0 min 1 s, exit status 0
- clair3 normalised records: 112940

### 4. Labelling with vcfeval
- benchmark bases in chr20: 56916239

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG002/chr20/norm/deepvariant.vcf.gz -e results/HG002/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 8 -o results/HG002/chr20/vcfeval/deepvariant.genotype
```
- finished: 2026-12-09 00:52:42, duration 1 min 16 s, exit status 0

vcfeval summary, deepvariant, genotype match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
    2.000              81975          82492        523        614     0.9937       0.9926     0.9931
     None              81975          82492        523        614     0.9937       0.9926     0.9931
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG002/chr20/norm/deepvariant.vcf.gz -e results/HG002/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 8 --squash-ploidy -o results/HG002/chr20/vcfeval/deepvariant.allele
```
- finished: 2026-12-09 00:53:48, duration 1 min 6 s, exit status 0

vcfeval summary, deepvariant, allele match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
    2.000              82230          82245        770        359     0.9907       0.9957     0.9932
     None              82230          82245        770        359     0.9907       0.9957     0.9932
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG002/chr20/norm/clair3.vcf.gz -e results/HG002/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 8 -o results/HG002/chr20/vcfeval/clair3.genotype
```
- finished: 2026-12-09 00:54:44, duration 0 min 56 s, exit status 0

vcfeval summary, clair3, genotype match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
    0.000              80881          81095        696       1708     0.9915       0.9793     0.9854
     None              80881          81095        696       1708     0.9915       0.9793     0.9854
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG002/chr20/norm/clair3.vcf.gz -e results/HG002/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 8 --squash-ploidy -o results/HG002/chr20/vcfeval/clair3.allele
```
- finished: 2026-12-09 00:55:43, duration 0 min 59 s, exit status 0

vcfeval summary, clair3, allele match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
    0.000              81273          81275        516       1316     0.9937       0.9841     0.9889
     None              81273          81275        516       1316     0.9937       0.9841     0.9889
```

### 5. Feature tables
- file: `/home/ceaul/postfilter/data/strat/GRCh38_lowmappabilityall.bed.gz`  size: 4.3M  md5: `8a78766bb99abf1d25a5b307d49a0324`  modified: 2025-04-24
- file: `/home/ceaul/postfilter/data/strat/GRCh38_segdups.bed.gz`  size: 64K  md5: `72ec3f7db18ef9318c64b1df271703fe`  modified: 2025-04-24
- file: `/home/ceaul/postfilter/data/strat/GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5.bed.gz`  size: 24M  md5: `e4ff8193cf3a1f87b3f75b11d1bfc6d7`  modified: 2025-04-24
- file: `/home/ceaul/postfilter/data/strat/GRCh38_AllTandemRepeats.bed.gz`  size: 8.9M  md5: `d27d2b4e43e46a724da4934333cf0367`  modified: 2025-04-24

```bash
capf build-table --calls results/HG002/chr20/vcfeval/deepvariant.genotype/calls.vcf.gz --baseline results/HG002/chr20/vcfeval/deepvariant.genotype/baseline.vcf.gz --caller deepvariant --sample-name HG002 --reference /home/ceaul/postfilter/data/ref/GRCh38.fa --bam results/HG002/chr20/bam/HG002.chr20.bam --strat LOWMAP=/home/ceaul/postfilter/data/strat/GRCh38_lowmappabilityall.bed.gz --strat SEGDUP=/home/ceaul/postfilter/data/strat/GRCh38_segdups.bed.gz --strat HOMOPOL=/home/ceaul/postfilter/data/strat/GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5.bed.gz --strat TANDEM=/home/ceaul/postfilter/data/strat/GRCh38_AllTandemRepeats.bed.gz --out results/HG002/chr20/tables/deepvariant.tsv.gz
```
- finished: 2026-12-09 01:09:04, duration 13 min 21 s, exit status 0
- deepvariant labelled records (TP+FP): 83015

```bash
capf build-table --calls results/HG002/chr20/vcfeval/clair3.genotype/calls.vcf.gz --baseline results/HG002/chr20/vcfeval/clair3.genotype/baseline.vcf.gz --caller clair3 --sample-name HG002 --reference /home/ceaul/postfilter/data/ref/GRCh38.fa --bam results/HG002/chr20/bam/HG002.chr20.bam --strat LOWMAP=/home/ceaul/postfilter/data/strat/GRCh38_lowmappabilityall.bed.gz --strat SEGDUP=/home/ceaul/postfilter/data/strat/GRCh38_segdups.bed.gz --strat HOMOPOL=/home/ceaul/postfilter/data/strat/GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5.bed.gz --strat TANDEM=/home/ceaul/postfilter/data/strat/GRCh38_AllTandemRepeats.bed.gz --out results/HG002/chr20/tables/clair3.tsv.gz
```
- finished: 2026-12-09 01:21:36, duration 12 min 32 s, exit status 0
- clair3 labelled records (TP+FP): 81791
- note: run_sample.sh finished for HG002
- finished: 2026-12-09 01:21:37, duration 113 min 50 s, exit status 0

## Bloco B — análise

- date: 2026-12-09 01:21:37 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: e7d9400

```bash
capf evaluate --tables 'results/WGS/tables/gatk.chr*.tsv.gz' --feature-sets native agnostic_vcf_rank --models LGB --threshold-source conformal --config config/wgs.yaml --out results/extra/blocoB/wgs_gatk_vqsr
```
- finished: 2026-12-09 01:24:52, duration 3 min 15 s, exit status 0

```bash
capf evaluate --tables results/HG001/chr20/tables/gatk.tsv.gz --feature-sets native agnostic agnostic_rank --models LGB --threshold-source conformal --config config/default.yaml --out results/extra/blocoB/chr20_gatk_cnn
```
- finished: 2026-12-09 01:30:18, duration 5 min 26 s, exit status 0

```bash
capf external --train results/HG001/chr20/tables/gatk.tsv.gz --test results/HG002/chr20/tables/gatk.tsv.gz --models LGB --feature-sets native agnostic agnostic_rank --thresholds inner_cv quantile conformal --config config/default.yaml --out results/extra/blocoB/external_gatk_cnn_HG002
```
- finished: 2026-12-09 01:31:01, duration 0 min 43 s, exit status 0

```bash
capf external --train results/HG001/chr20/tables/gatk.tsv.gz --test results/HG005/chr20/tables/gatk.tsv.gz --models LGB --feature-sets native agnostic agnostic_rank --thresholds inner_cv quantile conformal --config config/default.yaml --out results/extra/blocoB/external_gatk_cnn_HG005
```
- finished: 2026-12-09 01:31:42, duration 0 min 41 s, exit status 0

```bash
capf evaluate --tables results/HG001/chr20/tables/clair3.tsv.gz results/HG001/chr20/tables/deepvariant.tsv.gz --feature-sets native agnostic agnostic_rank evidence --models LGB --threshold-source conformal --config config/default.yaml --out results/extra/blocoB/chr20_dl_within
```
- finished: 2026-12-09 01:40:52, duration 9 min 10 s, exit status 0

```bash
capf transfer --tables results/HG001/chr20/tables/gatk.tsv.gz results/HG001/chr20/tables/freebayes.tsv.gz results/HG001/chr20/tables/bcftools.tsv.gz results/HG001/chr20/tables/octopus.tsv.gz results/HG001/chr20/tables/clair3.tsv.gz results/HG001/chr20/tables/deepvariant.tsv.gz --test-chroms 20:32000001- --feature-sets agnostic agnostic_rank evidence --models LGB --sources gatk+freebayes+bcftools+octopus --config config/default.yaml --out results/extra/blocoB/transfer_unseen
```
- finished: 2026-12-09 01:41:31, duration 0 min 39 s, exit status 0

```bash
capf external --train results/HG001/chr20/tables/clair3.tsv.gz --test results/HG002/chr20/tables/clair3.tsv.gz --models LGB --feature-sets native agnostic agnostic_rank evidence --thresholds inner_cv quantile conformal --config config/default.yaml --out results/extra/blocoB/external_clair3_HG002
```
- finished: 2026-12-09 01:42:15, duration 0 min 44 s, exit status 0

```bash
capf external --train results/HG001/chr20/tables/deepvariant.tsv.gz --test results/HG002/chr20/tables/deepvariant.tsv.gz --models LGB --feature-sets native agnostic agnostic_rank evidence --thresholds inner_cv quantile conformal --config config/default.yaml --out results/extra/blocoB/external_deepvariant_HG002
```
- finished: 2026-12-09 01:42:57, duration 0 min 42 s, exit status 0
- note: Bloco B terminado

## Bloco B — NVScoreVariants 1D no genoma completo (GATK, HG001)

- date: 2026-12-09 09:31:30 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: e7d9400 (uncommitted changes)

```bash
PATH='/home/ceaul/miniforge3/envs/gatk/bin':$PATH gatk NVScoreVariants -V 'results/blocoB/vqsr/input.vcf.gz' -R '/home/ceaul/postfilter/data/ref/GRCh38.fa' -O 'results/blocoB/nv/WGS/1d.vcf.gz' > 'results/blocoB/nv/WGS/1d.log' 2>&1
```
- finished: 2026-12-09 11:26:34, duration 115 min 4 s, exit status 0

```bash
set -o pipefail; bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s 'results/blocoB/nv/WGS/1d.vcf.gz' -Oz -o 'results/blocoB/nv/WGS/1d.norm.vcf.gz'
```
- finished: 2026-12-09 11:27:17, duration 0 min 43 s, exit status 0

```bash
capf annotate-score --vcf results/blocoB/nv/WGS/1d.norm.vcf.gz --tags CNN_1D --tables results/WGS/tables/gatk.chr10.tsv.gz results/WGS/tables/gatk.chr11.tsv.gz results/WGS/tables/gatk.chr12.tsv.gz results/WGS/tables/gatk.chr13.tsv.gz results/WGS/tables/gatk.chr14.tsv.gz results/WGS/tables/gatk.chr15.tsv.gz results/WGS/tables/gatk.chr16.tsv.gz results/WGS/tables/gatk.chr17.tsv.gz results/WGS/tables/gatk.chr18.tsv.gz results/WGS/tables/gatk.chr19.tsv.gz results/WGS/tables/gatk.chr1.tsv.gz results/WGS/tables/gatk.chr20.tsv.gz results/WGS/tables/gatk.chr21.tsv.gz results/WGS/tables/gatk.chr22.tsv.gz results/WGS/tables/gatk.chr2.tsv.gz results/WGS/tables/gatk.chr3.tsv.gz results/WGS/tables/gatk.chr4.tsv.gz results/WGS/tables/gatk.chr5.tsv.gz results/WGS/tables/gatk.chr6.tsv.gz results/WGS/tables/gatk.chr7.tsv.gz results/WGS/tables/gatk.chr8.tsv.gz results/WGS/tables/gatk.chr9.tsv.gz
```
- finished: 2026-12-09 11:36:11, duration 8 min 54 s, exit status 0

## Bloco B — análise

- date: 2026-12-09 11:36:11 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: e7d9400 (uncommitted changes)

```bash
capf evaluate --tables 'results/WGS/tables/gatk.chr*.tsv.gz' --feature-sets native agnostic_vcf_rank --models LGB --threshold-source conformal --config config/wgs.yaml --out results/extra/blocoB/wgs_gatk_vqsr
```
- finished: 2026-12-09 11:39:59, duration 3 min 48 s, exit status 0

```bash
capf evaluate --tables results/HG001/chr20/tables/gatk.tsv.gz --feature-sets native agnostic agnostic_rank --models LGB --threshold-source conformal --config config/default.yaml --out results/extra/blocoB/chr20_gatk_cnn
```
- finished: 2026-12-09 11:45:28, duration 5 min 29 s, exit status 0

```bash
capf external --train results/HG001/chr20/tables/gatk.tsv.gz --test results/HG002/chr20/tables/gatk.tsv.gz --models LGB --feature-sets native agnostic agnostic_rank --thresholds inner_cv quantile conformal --config config/default.yaml --out results/extra/blocoB/external_gatk_cnn_HG002
```
- finished: 2026-12-09 11:46:10, duration 0 min 42 s, exit status 0

```bash
capf external --train results/HG001/chr20/tables/gatk.tsv.gz --test results/HG005/chr20/tables/gatk.tsv.gz --models LGB --feature-sets native agnostic agnostic_rank --thresholds inner_cv quantile conformal --config config/default.yaml --out results/extra/blocoB/external_gatk_cnn_HG005
```
- finished: 2026-12-09 11:46:52, duration 0 min 42 s, exit status 0

```bash
capf evaluate --tables results/HG001/chr20/tables/clair3.tsv.gz results/HG001/chr20/tables/deepvariant.tsv.gz --feature-sets native agnostic agnostic_rank evidence --models LGB --threshold-source conformal --config config/default.yaml --out results/extra/blocoB/chr20_dl_within
```
- finished: 2026-12-09 11:56:22, duration 9 min 30 s, exit status 0

```bash
capf transfer --tables results/HG001/chr20/tables/gatk.tsv.gz results/HG001/chr20/tables/freebayes.tsv.gz results/HG001/chr20/tables/bcftools.tsv.gz results/HG001/chr20/tables/octopus.tsv.gz results/HG001/chr20/tables/clair3.tsv.gz results/HG001/chr20/tables/deepvariant.tsv.gz --test-chroms 20:32000001- --feature-sets agnostic agnostic_rank evidence --models LGB --sources gatk+freebayes+bcftools+octopus --config config/default.yaml --out results/extra/blocoB/transfer_unseen
```
- finished: 2026-12-09 11:57:08, duration 0 min 46 s, exit status 0

```bash
capf external --train results/HG001/chr20/tables/clair3.tsv.gz --test results/HG002/chr20/tables/clair3.tsv.gz --models LGB --feature-sets native agnostic agnostic_rank evidence --thresholds inner_cv quantile conformal --config config/default.yaml --out results/extra/blocoB/external_clair3_HG002
```
- finished: 2026-12-09 11:58:11, duration 1 min 3 s, exit status 0

```bash
capf external --train results/HG001/chr20/tables/deepvariant.tsv.gz --test results/HG002/chr20/tables/deepvariant.tsv.gz --models LGB --feature-sets native agnostic agnostic_rank evidence --thresholds inner_cv quantile conformal --config config/default.yaml --out results/extra/blocoB/external_deepvariant_HG002
```
- finished: 2026-12-09 11:58:58, duration 0 min 47 s, exit status 0
- note: Bloco B terminado

## Bloco B — comparação com FP_CA excluídas (justa para VQSR e CNN)

- date: 2026-12-09 12:02:27 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: 452f71a

```bash
capf evaluate --tables 'results/WGS/tables/gatk.chr*.tsv.gz' --feature-sets native agnostic_vcf_rank --models LGB --threshold-source conformal --fp-ca exclude --config config/wgs.yaml --out results/extra/blocoB/wgs_gatk_vqsr_fpca_exclude
```
- finished: 2026-12-09 12:06:14, duration 3 min 47 s, exit status 0

```bash
capf evaluate --tables results/HG001/chr20/tables/gatk.tsv.gz --feature-sets native agnostic agnostic_rank --models LGB --threshold-source conformal --fp-ca exclude --config config/default.yaml --out results/extra/blocoB/chr20_gatk_cnn_fpca_exclude
```
- finished: 2026-12-09 12:11:46, duration 5 min 32 s, exit status 0

```bash
capf external --train results/HG001/chr20/tables/gatk.tsv.gz --test results/HG002/chr20/tables/gatk.tsv.gz --models LGB --feature-sets native agnostic agnostic_rank --thresholds inner_cv quantile --fp-ca exclude --config config/default.yaml --out results/extra/blocoB/external_gatk_cnn_HG002_fpca_exclude
```
- finished: 2026-12-09 12:12:43, duration 0 min 57 s, exit status 0

```bash
capf external --train results/HG001/chr20/tables/gatk.tsv.gz --test results/HG005/chr20/tables/gatk.tsv.gz --models LGB --feature-sets native agnostic agnostic_rank --thresholds inner_cv quantile --fp-ca exclude --config config/default.yaml --out results/extra/blocoB/external_gatk_cnn_HG005_fpca_exclude
```
- finished: 2026-12-09 12:13:25, duration 0 min 42 s, exit status 0
- note: Bloco B FP_CA terminado

## Bloco C — robustez à cobertura (HG002 chr20 subamostrado)

- date: 2026-12-09 12:19:11 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: 966123c
- file: `config/samples_depth.tsv`  size: 4.0K  md5: `fa648b204c761408a90c06acc573755b`  modified: 2026-12-09
- HG002 mean depth chr20:30-31Mb: 46.0

```bash
workflow/run_sample.sh config/samples_depth.tsv HG002_30x
```

## run_sample.sh — HG002_30x, chr20

- date: 2026-12-09 12:19:12 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: 966123c
- sample: HG002_30x
- region: chr20
- subsampling fraction / seed: 0.667 / 7
- threads: 8
- callers: gatk freebayes bcftools octopus
- file: `results/HG002/chr20/bam/HG002.chr20.bam`  size: 1.9G  md5: `50d6bb97f0711d69046505f144a688b1`  modified: 2026-12-04
- file: `/home/ceaul/postfilter/data/ref/GRCh38.fa`  size: 3.0G  md5: `a6da8681616c05eb542f1d91606a7b2f`  modified: 2014-01-11
- file: `/home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz`  size: 150M  md5: `dc750b3807d4af1f7ffec852e9c2f771`  modified: 2020-12-07
- file: `/home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed`  size: 11M  md5: `97265e922a97c69a0391cf3f92a89b8b`  modified: 2020-12-04

Tool versions:

```
python: Python 3.11.17
capf: capf 2.0.0.dev0
numpy: 2.4.6
pandas: 3.0.6
scipy: 1.17.1
sklearn: 1.9.1
lightgbm: 4.7.0
pysam: 0.24.1
matplotlib: 3.11.2
samtools: samtools 1.24 Using htslib 1.24 
bcftools/htslib: bcftools 1.24 Using htslib 1.24 
gatk: The Genome Analysis Toolkit (GATK) v4.6.2.0
freebayes: version:  v1.3.10
octopus: octopus version 0.7.4
rtg: Product: RTG Tools 3.13
conda env: capf
```
- exact environment: `results/environment.capf.lock.yml`

### 1. Regional, downsampled BAM

```bash
samtools view -@ 8 -b -s 7.667 -o results/HG002_30x/chr20/bam/HG002_30x.chr20.bam results/HG002/chr20/bam/HG002.chr20.bam chr20
```
- finished: 2026-12-09 12:20:06, duration 0 min 28 s, exit status 0

```bash
samtools index results/HG002_30x/chr20/bam/HG002_30x.chr20.bam
```
- finished: 2026-12-09 12:20:15, duration 0 min 9 s, exit status 0
- mapped reads in chr20: 13136611
- file: `results/HG002_30x/chr20/bam/HG002_30x.chr20.bam`  size: 1.3G  md5: `ed1aa85a65ba7daa8b6bf7126faac69a`  modified: 2026-12-09

### 2. Variant calling (raw, unfiltered)

```bash
gatk --java-options -Xmx8g HaplotypeCaller -R /home/ceaul/postfilter/data/ref/GRCh38.fa -I results/HG002_30x/chr20/bam/HG002_30x.chr20.bam -L chr20 -A StrandBiasBySample --native-pair-hmm-threads 8 -O results/HG002_30x/chr20/calls/gatk.vcf.gz
```
- finished: 2026-12-09 12:44:22, duration 24 min 4 s, exit status 0
- gatk raw records: 126249

```bash
set -o pipefail; freebayes -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -r 'chr20' 'results/HG002_30x/chr20/bam/HG002_30x.chr20.bam' | bgzip -c > 'results/HG002_30x/chr20/calls/freebayes.vcf.gz'
```
- finished: 2026-12-09 12:56:36, duration 12 min 14 s, exit status 0
- freebayes raw records: 397500

```bash
set -o pipefail; bcftools mpileup -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -r 'chr20' -a AD,ADF,ADR,DP,SP --threads 8 -Ou 'results/HG002_30x/chr20/bam/HG002_30x.chr20.bam' | bcftools call -mv -Oz -o 'results/HG002_30x/chr20/calls/bcftools.vcf.gz'
```
- finished: 2026-12-09 13:03:56, duration 7 min 17 s, exit status 0
- bcftools raw records: 123025

```bash
conda run --no-capture-output -n octopus octopus -R /home/ceaul/postfilter/data/ref/GRCh38.fa -I results/HG002_30x/chr20/bam/HG002_30x.chr20.bam -T chr20 --threads 8 -o results/HG002_30x/chr20/calls/octopus.vcf.gz
```
- finished: 2026-12-09 14:23:15, duration 79 min 19 s, exit status 0
- octopus raw records: 122016

### 3. Normalisation

```bash
set -o pipefail; bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s 'results/HG002_30x/chr20/calls/gatk.vcf.gz' -Ou | bcftools sort -Oz -o 'results/HG002_30x/chr20/norm/gatk.vcf.gz'
```
- finished: 2026-12-09 14:23:17, duration 0 min 2 s, exit status 0

```bash
tabix -f -p vcf results/HG002_30x/chr20/norm/gatk.vcf.gz
```
- finished: 2026-12-09 14:23:17, duration 0 min 0 s, exit status 0
- gatk normalised records: 127973

```bash
set -o pipefail; bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s 'results/HG002_30x/chr20/calls/freebayes.vcf.gz' -Ou | bcftools sort -Oz -o 'results/HG002_30x/chr20/norm/freebayes.vcf.gz'
```
- finished: 2026-12-09 14:23:26, duration 0 min 9 s, exit status 0

```bash
tabix -f -p vcf results/HG002_30x/chr20/norm/freebayes.vcf.gz
```
- finished: 2026-12-09 14:23:27, duration 0 min 1 s, exit status 0
- freebayes normalised records: 417916

```bash
set -o pipefail; bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s 'results/HG002_30x/chr20/calls/bcftools.vcf.gz' -Ou | bcftools sort -Oz -o 'results/HG002_30x/chr20/norm/bcftools.vcf.gz'
```
- finished: 2026-12-09 14:23:31, duration 0 min 2 s, exit status 0

```bash
tabix -f -p vcf results/HG002_30x/chr20/norm/bcftools.vcf.gz
```
- finished: 2026-12-09 14:23:31, duration 0 min 0 s, exit status 0
- bcftools normalised records: 124588

```bash
set -o pipefail; bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s 'results/HG002_30x/chr20/calls/octopus.vcf.gz' -Ou | bcftools sort -Oz -o 'results/HG002_30x/chr20/norm/octopus.vcf.gz'
```
- finished: 2026-12-09 14:23:32, duration 0 min 0 s, exit status 0

```bash
tabix -f -p vcf results/HG002_30x/chr20/norm/octopus.vcf.gz
```
- finished: 2026-12-09 14:23:32, duration 0 min 0 s, exit status 0
- octopus normalised records: 124721

### 4. Labelling with vcfeval
- benchmark bases in chr20: 56916239

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG002_30x/chr20/norm/gatk.vcf.gz -e results/HG002_30x/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 8 -o results/HG002_30x/chr20/vcfeval/gatk.genotype
```
- finished: 2026-12-09 14:24:34, duration 1 min 1 s, exit status 0

vcfeval summary, gatk, genotype match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
    5.000              81673          82124       1076        916     0.9871       0.9889     0.9880
     None              81684          82135       1095        905     0.9868       0.9890     0.9879
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG002_30x/chr20/norm/gatk.vcf.gz -e results/HG002_30x/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 8 --squash-ploidy -o results/HG002_30x/chr20/vcfeval/gatk.allele
```
- finished: 2026-12-09 14:25:30, duration 0 min 56 s, exit status 0

vcfeval summary, gatk, allele match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
    0.000              82028          82029       1201        561     0.9856       0.9932     0.9894
     None              82028          82029       1201        561     0.9856       0.9932     0.9894
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG002_30x/chr20/norm/freebayes.vcf.gz -e results/HG002_30x/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 8 -o results/HG002_30x/chr20/vcfeval/freebayes.genotype
```
- finished: 2026-12-09 14:26:35, duration 1 min 5 s, exit status 0

vcfeval summary, freebayes, genotype match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
     None              81232          80222       4239       1357     0.9498       0.9836     0.9664
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG002_30x/chr20/norm/freebayes.vcf.gz -e results/HG002_30x/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 8 --squash-ploidy -o results/HG002_30x/chr20/vcfeval/freebayes.allele
```
- finished: 2026-12-09 14:27:39, duration 1 min 4 s, exit status 0

vcfeval summary, freebayes, allele match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
     None              82137          80491       3969        452     0.9530       0.9945     0.9733
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG002_30x/chr20/norm/bcftools.vcf.gz -e results/HG002_30x/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 8 -o results/HG002_30x/chr20/vcfeval/bcftools.genotype
```
- finished: 2026-12-09 14:28:58, duration 1 min 19 s, exit status 0

vcfeval summary, bcftools, genotype match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
     None              81337          81797       1549       1252     0.9814       0.9848     0.9831
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG002_30x/chr20/norm/bcftools.vcf.gz -e results/HG002_30x/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 8 --squash-ploidy -o results/HG002_30x/chr20/vcfeval/bcftools.allele
```
- finished: 2026-12-09 14:30:14, duration 1 min 16 s, exit status 0

vcfeval summary, bcftools, allele match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
     None              81953          81963       1383        636     0.9834       0.9923     0.9878
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG002_30x/chr20/norm/octopus.vcf.gz -e results/HG002_30x/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 8 -o results/HG002_30x/chr20/vcfeval/octopus.genotype
```
- finished: 2026-12-09 14:31:09, duration 0 min 55 s, exit status 0

vcfeval summary, octopus, genotype match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
    7.000              81790          82488        941        799     0.9887       0.9903     0.9895
     None              81861          82569       1232        728     0.9853       0.9912     0.9882
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG002_30x/chr20/norm/octopus.vcf.gz -e results/HG002_30x/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 8 --squash-ploidy -o results/HG002_30x/chr20/vcfeval/octopus.allele
```
- finished: 2026-12-09 14:32:08, duration 0 min 59 s, exit status 0

vcfeval summary, octopus, allele match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
    3.000              82137          82349       1204        452     0.9856       0.9945     0.9900
     None              82164          82376       1425        425     0.9830       0.9949     0.9889
```

### 5. Feature tables
- file: `/home/ceaul/postfilter/data/strat/GRCh38_lowmappabilityall.bed.gz`  size: 4.3M  md5: `8a78766bb99abf1d25a5b307d49a0324`  modified: 2025-04-24
- file: `/home/ceaul/postfilter/data/strat/GRCh38_segdups.bed.gz`  size: 64K  md5: `72ec3f7db18ef9318c64b1df271703fe`  modified: 2025-04-24
- file: `/home/ceaul/postfilter/data/strat/GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5.bed.gz`  size: 24M  md5: `e4ff8193cf3a1f87b3f75b11d1bfc6d7`  modified: 2025-04-24
- file: `/home/ceaul/postfilter/data/strat/GRCh38_AllTandemRepeats.bed.gz`  size: 8.9M  md5: `d27d2b4e43e46a724da4934333cf0367`  modified: 2025-04-24

```bash
capf build-table --calls results/HG002_30x/chr20/vcfeval/gatk.genotype/calls.vcf.gz --baseline results/HG002_30x/chr20/vcfeval/gatk.genotype/baseline.vcf.gz --caller gatk --sample-name HG002_30x --reference /home/ceaul/postfilter/data/ref/GRCh38.fa --bam results/HG002_30x/chr20/bam/HG002_30x.chr20.bam --strat LOWMAP=/home/ceaul/postfilter/data/strat/GRCh38_lowmappabilityall.bed.gz --strat SEGDUP=/home/ceaul/postfilter/data/strat/GRCh38_segdups.bed.gz --strat HOMOPOL=/home/ceaul/postfilter/data/strat/GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5.bed.gz --strat TANDEM=/home/ceaul/postfilter/data/strat/GRCh38_AllTandemRepeats.bed.gz --out results/HG002_30x/chr20/tables/gatk.tsv.gz
```
- finished: 2026-12-09 14:45:36, duration 13 min 27 s, exit status 0
- gatk labelled records (TP+FP): 83230

```bash
capf build-table --calls results/HG002_30x/chr20/vcfeval/freebayes.genotype/calls.vcf.gz --baseline results/HG002_30x/chr20/vcfeval/freebayes.genotype/baseline.vcf.gz --caller freebayes --sample-name HG002_30x --reference /home/ceaul/postfilter/data/ref/GRCh38.fa --bam results/HG002_30x/chr20/bam/HG002_30x.chr20.bam --strat LOWMAP=/home/ceaul/postfilter/data/strat/GRCh38_lowmappabilityall.bed.gz --strat SEGDUP=/home/ceaul/postfilter/data/strat/GRCh38_segdups.bed.gz --strat HOMOPOL=/home/ceaul/postfilter/data/strat/GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5.bed.gz --strat TANDEM=/home/ceaul/postfilter/data/strat/GRCh38_AllTandemRepeats.bed.gz --out results/HG002_30x/chr20/tables/freebayes.tsv.gz
```
- finished: 2026-12-09 14:59:44, duration 14 min 8 s, exit status 0
- freebayes labelled records (TP+FP): 84461

```bash
capf build-table --calls results/HG002_30x/chr20/vcfeval/bcftools.genotype/calls.vcf.gz --baseline results/HG002_30x/chr20/vcfeval/bcftools.genotype/baseline.vcf.gz --caller bcftools --sample-name HG002_30x --reference /home/ceaul/postfilter/data/ref/GRCh38.fa --bam results/HG002_30x/chr20/bam/HG002_30x.chr20.bam --strat LOWMAP=/home/ceaul/postfilter/data/strat/GRCh38_lowmappabilityall.bed.gz --strat SEGDUP=/home/ceaul/postfilter/data/strat/GRCh38_segdups.bed.gz --strat HOMOPOL=/home/ceaul/postfilter/data/strat/GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5.bed.gz --strat TANDEM=/home/ceaul/postfilter/data/strat/GRCh38_AllTandemRepeats.bed.gz --out results/HG002_30x/chr20/tables/bcftools.tsv.gz
```
- finished: 2026-12-09 15:13:11, duration 13 min 26 s, exit status 0
- bcftools labelled records (TP+FP): 83346

```bash
capf build-table --calls results/HG002_30x/chr20/vcfeval/octopus.genotype/calls.vcf.gz --baseline results/HG002_30x/chr20/vcfeval/octopus.genotype/baseline.vcf.gz --caller octopus --sample-name HG002_30x --reference /home/ceaul/postfilter/data/ref/GRCh38.fa --bam results/HG002_30x/chr20/bam/HG002_30x.chr20.bam --strat LOWMAP=/home/ceaul/postfilter/data/strat/GRCh38_lowmappabilityall.bed.gz --strat SEGDUP=/home/ceaul/postfilter/data/strat/GRCh38_segdups.bed.gz --strat HOMOPOL=/home/ceaul/postfilter/data/strat/GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5.bed.gz --strat TANDEM=/home/ceaul/postfilter/data/strat/GRCh38_AllTandemRepeats.bed.gz --out results/HG002_30x/chr20/tables/octopus.tsv.gz
```
- finished: 2026-12-09 15:25:32, duration 12 min 21 s, exit status 0
- octopus labelled records (TP+FP): 83801
- note: run_sample.sh finished for HG002_30x
- finished: 2026-12-09 15:25:32, duration 186 min 21 s, exit status 0
- HG002_30x mean depth chr20:30-31Mb: 30.6

```bash
capf external --train results/HG001/chr20/tables/gatk.tsv.gz results/HG001/chr20/tables/freebayes.tsv.gz results/HG001/chr20/tables/bcftools.tsv.gz results/HG001/chr20/tables/octopus.tsv.gz --test results/HG002_30x/chr20/tables/gatk.tsv.gz results/HG002_30x/chr20/tables/freebayes.tsv.gz results/HG002_30x/chr20/tables/bcftools.tsv.gz results/HG002_30x/chr20/tables/octopus.tsv.gz --models LGB --feature-sets native agnostic_vcf agnostic agnostic_rank evidence --thresholds inner_cv quantile conformal --config config/default.yaml --out results/extra/blocoC/external_HG002_30x
```
- finished: 2026-12-09 15:29:22, duration 3 min 50 s, exit status 0

```bash
workflow/run_sample.sh config/samples_depth.tsv HG002_15x
```

## run_sample.sh — HG002_15x, chr20

- date: 2026-12-09 15:29:22 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: 966123c
- sample: HG002_15x
- region: chr20
- subsampling fraction / seed: 0.333 / 7
- threads: 8
- callers: gatk freebayes bcftools octopus
- file: `results/HG002/chr20/bam/HG002.chr20.bam`  size: 1.9G  md5: `50d6bb97f0711d69046505f144a688b1`  modified: 2026-12-04
- file: `/home/ceaul/postfilter/data/ref/GRCh38.fa`  size: 3.0G  md5: `a6da8681616c05eb542f1d91606a7b2f`  modified: 2014-01-11
- file: `/home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz`  size: 150M  md5: `dc750b3807d4af1f7ffec852e9c2f771`  modified: 2020-12-07
- file: `/home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed`  size: 11M  md5: `97265e922a97c69a0391cf3f92a89b8b`  modified: 2020-12-04

Tool versions:

```
python: Python 3.11.17
capf: capf 2.0.0.dev0
numpy: 2.4.6
pandas: 3.0.6
scipy: 1.17.1
sklearn: 1.9.1
lightgbm: 4.7.0
pysam: 0.24.1
matplotlib: 3.11.2
samtools: samtools 1.24 Using htslib 1.24 
bcftools/htslib: bcftools 1.24 Using htslib 1.24 
gatk: The Genome Analysis Toolkit (GATK) v4.6.2.0
freebayes: version:  v1.3.10
octopus: octopus version 0.7.4
rtg: Product: RTG Tools 3.13
conda env: capf
```
- exact environment: `results/environment.capf.lock.yml`

### 1. Regional, downsampled BAM

```bash
samtools view -@ 8 -b -s 7.333 -o results/HG002_15x/chr20/bam/HG002_15x.chr20.bam results/HG002/chr20/bam/HG002.chr20.bam chr20
```
- finished: 2026-12-09 15:30:04, duration 0 min 16 s, exit status 0

```bash
samtools index results/HG002_15x/chr20/bam/HG002_15x.chr20.bam
```
- finished: 2026-12-09 15:30:09, duration 0 min 5 s, exit status 0
- mapped reads in chr20: 6559052
- file: `results/HG002_15x/chr20/bam/HG002_15x.chr20.bam`  size: 663M  md5: `cbd963d9f91186bdd585d0b286d5f9e3`  modified: 2026-12-09

### 2. Variant calling (raw, unfiltered)

```bash
gatk --java-options -Xmx8g HaplotypeCaller -R /home/ceaul/postfilter/data/ref/GRCh38.fa -I results/HG002_15x/chr20/bam/HG002_15x.chr20.bam -L chr20 -A StrandBiasBySample --native-pair-hmm-threads 8 -O results/HG002_15x/chr20/calls/gatk.vcf.gz
```
- finished: 2026-12-09 15:49:39, duration 19 min 28 s, exit status 0
- gatk raw records: 119264

```bash
set -o pipefail; freebayes -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -r 'chr20' 'results/HG002_15x/chr20/bam/HG002_15x.chr20.bam' | bgzip -c > 'results/HG002_15x/chr20/calls/freebayes.vcf.gz'
```
- finished: 2026-12-09 15:55:26, duration 5 min 46 s, exit status 0
- freebayes raw records: 231769

```bash
set -o pipefail; bcftools mpileup -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -r 'chr20' -a AD,ADF,ADR,DP,SP --threads 8 -Ou 'results/HG002_15x/chr20/bam/HG002_15x.chr20.bam' | bcftools call -mv -Oz -o 'results/HG002_15x/chr20/calls/bcftools.vcf.gz'
```
- finished: 2026-12-09 15:59:58, duration 4 min 30 s, exit status 0
- bcftools raw records: 117536

```bash
conda run --no-capture-output -n octopus octopus -R /home/ceaul/postfilter/data/ref/GRCh38.fa -I results/HG002_15x/chr20/bam/HG002_15x.chr20.bam -T chr20 --threads 8 -o results/HG002_15x/chr20/calls/octopus.vcf.gz
```
- finished: 2026-12-09 16:47:36, duration 47 min 38 s, exit status 0
- octopus raw records: 116303

### 3. Normalisation

```bash
set -o pipefail; bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s 'results/HG002_15x/chr20/calls/gatk.vcf.gz' -Ou | bcftools sort -Oz -o 'results/HG002_15x/chr20/norm/gatk.vcf.gz'
```
- finished: 2026-12-09 16:47:37, duration 0 min 1 s, exit status 0

```bash
tabix -f -p vcf results/HG002_15x/chr20/norm/gatk.vcf.gz
```
- finished: 2026-12-09 16:47:38, duration 0 min 1 s, exit status 0
- gatk normalised records: 120471

```bash
set -o pipefail; bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s 'results/HG002_15x/chr20/calls/freebayes.vcf.gz' -Ou | bcftools sort -Oz -o 'results/HG002_15x/chr20/norm/freebayes.vcf.gz'
```
- finished: 2026-12-09 16:47:43, duration 0 min 5 s, exit status 0

```bash
tabix -f -p vcf results/HG002_15x/chr20/norm/freebayes.vcf.gz
```
- finished: 2026-12-09 16:47:43, duration 0 min 0 s, exit status 0
- freebayes normalised records: 237408

```bash
set -o pipefail; bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s 'results/HG002_15x/chr20/calls/bcftools.vcf.gz' -Ou | bcftools sort -Oz -o 'results/HG002_15x/chr20/norm/bcftools.vcf.gz'
```
- finished: 2026-12-09 16:47:46, duration 0 min 1 s, exit status 0

```bash
tabix -f -p vcf results/HG002_15x/chr20/norm/bcftools.vcf.gz
```
- finished: 2026-12-09 16:47:46, duration 0 min 0 s, exit status 0
- bcftools normalised records: 118858

```bash
set -o pipefail; bcftools norm -f '/home/ceaul/postfilter/data/ref/GRCh38.fa' -m -any --check-ref s 'results/HG002_15x/chr20/calls/octopus.vcf.gz' -Ou | bcftools sort -Oz -o 'results/HG002_15x/chr20/norm/octopus.vcf.gz'
```
- finished: 2026-12-09 16:47:47, duration 0 min 0 s, exit status 0

```bash
tabix -f -p vcf results/HG002_15x/chr20/norm/octopus.vcf.gz
```
- finished: 2026-12-09 16:47:47, duration 0 min 0 s, exit status 0
- octopus normalised records: 118454

### 4. Labelling with vcfeval
- benchmark bases in chr20: 56916239

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG002_15x/chr20/norm/gatk.vcf.gz -e results/HG002_15x/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 8 -o results/HG002_15x/chr20/vcfeval/gatk.genotype
```
- finished: 2026-12-09 16:48:50, duration 1 min 2 s, exit status 0

vcfeval summary, gatk, genotype match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
    1.000              79958          80290       1172       2631     0.9856       0.9681     0.9768
     None              79961          80293       1184       2628     0.9855       0.9682     0.9767
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG002_15x/chr20/norm/gatk.vcf.gz -e results/HG002_15x/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 8 --squash-ploidy -o results/HG002_15x/chr20/vcfeval/gatk.allele
```
- finished: 2026-12-09 16:50:08, duration 1 min 18 s, exit status 0

vcfeval summary, gatk, allele match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
    0.000              80558          80558        919       2031     0.9887       0.9754     0.9820
     None              80558          80558        919       2031     0.9887       0.9754     0.9820
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG002_15x/chr20/norm/freebayes.vcf.gz -e results/HG002_15x/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 8 -o results/HG002_15x/chr20/vcfeval/freebayes.genotype
```
- finished: 2026-12-09 16:51:28, duration 1 min 20 s, exit status 0

vcfeval summary, freebayes, genotype match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
     None              79911          78794       8239       2678     0.9053       0.9676     0.9354
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG002_15x/chr20/norm/freebayes.vcf.gz -e results/HG002_15x/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 8 --squash-ploidy -o results/HG002_15x/chr20/vcfeval/freebayes.allele
```
- finished: 2026-12-09 16:52:27, duration 0 min 59 s, exit status 0

vcfeval summary, freebayes, allele match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
     None              81126          79505       7527       1463     0.9135       0.9823     0.9467
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG002_15x/chr20/norm/bcftools.vcf.gz -e results/HG002_15x/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 8 -o results/HG002_15x/chr20/vcfeval/bcftools.genotype
```
- finished: 2026-12-09 16:53:27, duration 1 min 0 s, exit status 0

vcfeval summary, bcftools, genotype match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
     None              79531          79903       1755       3058     0.9785       0.9630     0.9707
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG002_15x/chr20/norm/bcftools.vcf.gz -e results/HG002_15x/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 8 --squash-ploidy -o results/HG002_15x/chr20/vcfeval/bcftools.allele
```
- finished: 2026-12-09 16:54:25, duration 0 min 58 s, exit status 0

vcfeval summary, bcftools, allele match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
     None              80372          80378       1280       2217     0.9843       0.9732     0.9787
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG002_15x/chr20/norm/octopus.vcf.gz -e results/HG002_15x/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 8 -o results/HG002_15x/chr20/vcfeval/octopus.genotype
```
- finished: 2026-12-09 16:55:27, duration 1 min 2 s, exit status 0

vcfeval summary, octopus, genotype match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
    4.000              80057          80656       1009       2532     0.9876       0.9693     0.9784
     None              80226          80831       1363       2363     0.9834       0.9714     0.9774
```

```bash
rtg vcfeval -b /home/ceaul/postfilter/data/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c results/HG002_15x/chr20/norm/octopus.vcf.gz -e results/HG002_15x/chr20/vcfeval/benchmark.chr20.bed -t /home/ceaul/postfilter/data/ref/GRCh38.sdf --all-records --output-mode=annotate --threads 8 --squash-ploidy -o results/HG002_15x/chr20/vcfeval/octopus.allele
```
- finished: 2026-12-09 16:56:28, duration 1 min 1 s, exit status 0

vcfeval summary, octopus, allele match (unfiltered calls):

```
Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
----------------------------------------------------------------------------------------------------
    2.000              80687          80873       1004       1902     0.9877       0.9770     0.9823
     None              80761          80948       1246       1828     0.9848       0.9779     0.9813
```

### 5. Feature tables
- file: `/home/ceaul/postfilter/data/strat/GRCh38_lowmappabilityall.bed.gz`  size: 4.3M  md5: `8a78766bb99abf1d25a5b307d49a0324`  modified: 2025-04-24
- file: `/home/ceaul/postfilter/data/strat/GRCh38_segdups.bed.gz`  size: 64K  md5: `72ec3f7db18ef9318c64b1df271703fe`  modified: 2025-04-24
- file: `/home/ceaul/postfilter/data/strat/GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5.bed.gz`  size: 24M  md5: `e4ff8193cf3a1f87b3f75b11d1bfc6d7`  modified: 2025-04-24
- file: `/home/ceaul/postfilter/data/strat/GRCh38_AllTandemRepeats.bed.gz`  size: 8.9M  md5: `d27d2b4e43e46a724da4934333cf0367`  modified: 2025-04-24

```bash
capf build-table --calls results/HG002_15x/chr20/vcfeval/gatk.genotype/calls.vcf.gz --baseline results/HG002_15x/chr20/vcfeval/gatk.genotype/baseline.vcf.gz --caller gatk --sample-name HG002_15x --reference /home/ceaul/postfilter/data/ref/GRCh38.fa --bam results/HG002_15x/chr20/bam/HG002_15x.chr20.bam --strat LOWMAP=/home/ceaul/postfilter/data/strat/GRCh38_lowmappabilityall.bed.gz --strat SEGDUP=/home/ceaul/postfilter/data/strat/GRCh38_segdups.bed.gz --strat HOMOPOL=/home/ceaul/postfilter/data/strat/GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5.bed.gz --strat TANDEM=/home/ceaul/postfilter/data/strat/GRCh38_AllTandemRepeats.bed.gz --out results/HG002_15x/chr20/tables/gatk.tsv.gz
```
- finished: 2026-12-09 17:10:31, duration 14 min 3 s, exit status 0
- gatk labelled records (TP+FP): 81477

```bash
capf build-table --calls results/HG002_15x/chr20/vcfeval/freebayes.genotype/calls.vcf.gz --baseline results/HG002_15x/chr20/vcfeval/freebayes.genotype/baseline.vcf.gz --caller freebayes --sample-name HG002_15x --reference /home/ceaul/postfilter/data/ref/GRCh38.fa --bam results/HG002_15x/chr20/bam/HG002_15x.chr20.bam --strat LOWMAP=/home/ceaul/postfilter/data/strat/GRCh38_lowmappabilityall.bed.gz --strat SEGDUP=/home/ceaul/postfilter/data/strat/GRCh38_segdups.bed.gz --strat HOMOPOL=/home/ceaul/postfilter/data/strat/GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5.bed.gz --strat TANDEM=/home/ceaul/postfilter/data/strat/GRCh38_AllTandemRepeats.bed.gz --out results/HG002_15x/chr20/tables/freebayes.tsv.gz
```
- finished: 2026-12-09 17:25:39, duration 15 min 8 s, exit status 0
- freebayes labelled records (TP+FP): 87033

```bash
capf build-table --calls results/HG002_15x/chr20/vcfeval/bcftools.genotype/calls.vcf.gz --baseline results/HG002_15x/chr20/vcfeval/bcftools.genotype/baseline.vcf.gz --caller bcftools --sample-name HG002_15x --reference /home/ceaul/postfilter/data/ref/GRCh38.fa --bam results/HG002_15x/chr20/bam/HG002_15x.chr20.bam --strat LOWMAP=/home/ceaul/postfilter/data/strat/GRCh38_lowmappabilityall.bed.gz --strat SEGDUP=/home/ceaul/postfilter/data/strat/GRCh38_segdups.bed.gz --strat HOMOPOL=/home/ceaul/postfilter/data/strat/GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5.bed.gz --strat TANDEM=/home/ceaul/postfilter/data/strat/GRCh38_AllTandemRepeats.bed.gz --out results/HG002_15x/chr20/tables/bcftools.tsv.gz
```
- finished: 2026-12-09 17:39:34, duration 13 min 54 s, exit status 0
- bcftools labelled records (TP+FP): 81658

```bash
capf build-table --calls results/HG002_15x/chr20/vcfeval/octopus.genotype/calls.vcf.gz --baseline results/HG002_15x/chr20/vcfeval/octopus.genotype/baseline.vcf.gz --caller octopus --sample-name HG002_15x --reference /home/ceaul/postfilter/data/ref/GRCh38.fa --bam results/HG002_15x/chr20/bam/HG002_15x.chr20.bam --strat LOWMAP=/home/ceaul/postfilter/data/strat/GRCh38_lowmappabilityall.bed.gz --strat SEGDUP=/home/ceaul/postfilter/data/strat/GRCh38_segdups.bed.gz --strat HOMOPOL=/home/ceaul/postfilter/data/strat/GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5.bed.gz --strat TANDEM=/home/ceaul/postfilter/data/strat/GRCh38_AllTandemRepeats.bed.gz --out results/HG002_15x/chr20/tables/octopus.tsv.gz
```
- finished: 2026-12-09 17:50:40, duration 11 min 6 s, exit status 0
- octopus labelled records (TP+FP): 82194
- note: run_sample.sh finished for HG002_15x
- finished: 2026-12-09 17:50:41, duration 141 min 19 s, exit status 0
- HG002_15x mean depth chr20:30-31Mb: 15.3

```bash
capf external --train results/HG001/chr20/tables/gatk.tsv.gz results/HG001/chr20/tables/freebayes.tsv.gz results/HG001/chr20/tables/bcftools.tsv.gz results/HG001/chr20/tables/octopus.tsv.gz --test results/HG002_15x/chr20/tables/gatk.tsv.gz results/HG002_15x/chr20/tables/freebayes.tsv.gz results/HG002_15x/chr20/tables/bcftools.tsv.gz results/HG002_15x/chr20/tables/octopus.tsv.gz --models LGB --feature-sets native agnostic_vcf agnostic agnostic_rank evidence --thresholds inner_cv quantile conformal --config config/default.yaml --out results/extra/blocoC/external_HG002_15x
```
- finished: 2026-12-09 17:54:51, duration 4 min 10 s, exit status 0
- note: Bloco C terminado

## Validação leave-one-individual-out (chr20; HG001, HG002, HG005)

- date: 2026-12-09 17:57:47 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: e6c4b81

```bash
capf external --train results/HG002/chr20/tables/gatk.tsv.gz results/HG005/chr20/tables/gatk.tsv.gz results/HG002/chr20/tables/freebayes.tsv.gz results/HG005/chr20/tables/freebayes.tsv.gz results/HG002/chr20/tables/bcftools.tsv.gz results/HG005/chr20/tables/bcftools.tsv.gz results/HG002/chr20/tables/octopus.tsv.gz results/HG005/chr20/tables/octopus.tsv.gz --test results/HG001/chr20/tables/gatk.tsv.gz results/HG001/chr20/tables/freebayes.tsv.gz results/HG001/chr20/tables/bcftools.tsv.gz results/HG001/chr20/tables/octopus.tsv.gz --models LGB --feature-sets native agnostic_vcf agnostic agnostic_rank evidence --thresholds inner_cv quantile conformal --config config/default.yaml --out results/extra/loio/heldout_HG001
```
- finished: 2026-12-09 17:58:59, duration 1 min 12 s, exit status 1

```bash
capf external --train results/HG001/chr20/tables/gatk.tsv.gz results/HG005/chr20/tables/gatk.tsv.gz results/HG001/chr20/tables/freebayes.tsv.gz results/HG005/chr20/tables/freebayes.tsv.gz results/HG001/chr20/tables/bcftools.tsv.gz results/HG005/chr20/tables/bcftools.tsv.gz results/HG001/chr20/tables/octopus.tsv.gz results/HG005/chr20/tables/octopus.tsv.gz --test results/HG002/chr20/tables/gatk.tsv.gz results/HG002/chr20/tables/freebayes.tsv.gz results/HG002/chr20/tables/bcftools.tsv.gz results/HG002/chr20/tables/octopus.tsv.gz --models LGB --feature-sets native agnostic_vcf agnostic agnostic_rank evidence --thresholds inner_cv quantile conformal --config config/default.yaml --out results/extra/loio/heldout_HG002
```
- finished: 2026-12-09 18:04:25, duration 5 min 26 s, exit status 0

```bash
capf external --train results/HG001/chr20/tables/gatk.tsv.gz results/HG002/chr20/tables/gatk.tsv.gz results/HG001/chr20/tables/freebayes.tsv.gz results/HG002/chr20/tables/freebayes.tsv.gz results/HG001/chr20/tables/bcftools.tsv.gz results/HG002/chr20/tables/bcftools.tsv.gz results/HG001/chr20/tables/octopus.tsv.gz results/HG002/chr20/tables/octopus.tsv.gz --test results/HG005/chr20/tables/gatk.tsv.gz results/HG005/chr20/tables/freebayes.tsv.gz results/HG005/chr20/tables/bcftools.tsv.gz results/HG005/chr20/tables/octopus.tsv.gz --models LGB --feature-sets native agnostic_vcf agnostic agnostic_rank evidence --thresholds inner_cv quantile conformal --config config/default.yaml --out results/extra/loio/heldout_HG005
```
- finished: 2026-12-09 18:09:37, duration 5 min 12 s, exit status 0

## VQSR PASS como regra fixa (genoma completo, GATK)

- date: 2026-12-09 18:09:37 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: e6c4b81

```bash
capf annotate-score --vcf results/blocoB/vqsr/vqsr.norm.vcf.gz --filter-pass --name VQSR_PASS --tables results/WGS/tables/gatk.chr10.tsv.gz results/WGS/tables/gatk.chr11.tsv.gz results/WGS/tables/gatk.chr12.tsv.gz results/WGS/tables/gatk.chr13.tsv.gz results/WGS/tables/gatk.chr14.tsv.gz results/WGS/tables/gatk.chr15.tsv.gz results/WGS/tables/gatk.chr16.tsv.gz results/WGS/tables/gatk.chr17.tsv.gz results/WGS/tables/gatk.chr18.tsv.gz results/WGS/tables/gatk.chr19.tsv.gz results/WGS/tables/gatk.chr1.tsv.gz results/WGS/tables/gatk.chr20.tsv.gz results/WGS/tables/gatk.chr21.tsv.gz results/WGS/tables/gatk.chr22.tsv.gz results/WGS/tables/gatk.chr2.tsv.gz results/WGS/tables/gatk.chr3.tsv.gz results/WGS/tables/gatk.chr4.tsv.gz results/WGS/tables/gatk.chr5.tsv.gz results/WGS/tables/gatk.chr6.tsv.gz results/WGS/tables/gatk.chr7.tsv.gz results/WGS/tables/gatk.chr8.tsv.gz results/WGS/tables/gatk.chr9.tsv.gz
```
- finished: 2026-12-09 18:18:55, duration 9 min 18 s, exit status 0

```bash
capf evaluate --tables 'results/WGS/tables/gatk.chr*.tsv.gz' --feature-sets native agnostic_vcf_rank --models LGB --threshold-source conformal --fp-ca negative --config config/wgs.yaml --out results/extra/blocoB/wgs_gatk_vqsr_pass_fpca_negative
```
- finished: 2026-12-09 18:23:15, duration 4 min 20 s, exit status 0

```bash
capf evaluate --tables 'results/WGS/tables/gatk.chr*.tsv.gz' --feature-sets native agnostic_vcf_rank --models LGB --threshold-source conformal --fp-ca exclude --config config/wgs.yaml --out results/extra/blocoB/wgs_gatk_vqsr_pass_fpca_exclude
```
- finished: 2026-12-09 18:27:37, duration 4 min 22 s, exit status 0
- note: LOIO e VQSR PASS terminados

```bash
capf external --train results/HG002/chr20/tables/gatk.tsv.gz results/HG002/chr20/tables/freebayes.tsv.gz results/HG002/chr20/tables/bcftools.tsv.gz results/HG002/chr20/tables/octopus.tsv.gz results/HG005/chr20/tables/gatk.tsv.gz results/HG005/chr20/tables/freebayes.tsv.gz results/HG005/chr20/tables/bcftools.tsv.gz results/HG005/chr20/tables/octopus.tsv.gz --test results/HG001/chr20/tables/gatk.tsv.gz results/HG001/chr20/tables/freebayes.tsv.gz results/HG001/chr20/tables/bcftools.tsv.gz results/HG001/chr20/tables/octopus.tsv.gz --models LGB --feature-sets native agnostic_vcf agnostic agnostic_rank evidence --thresholds inner_cv quantile conformal --config config/default.yaml --out results/extra/loio/heldout_HG001
```
- finished: 2026-12-10 07:47:08, duration 6 min 21 s, exit status 0

## Repository clean-up before publication

- date: 2026-12-10 13:04:07 WET
- host: CHU04  user: ceaul
- working directory: /home/ceaul/postfilter/capf
- capf repository commit: 8307e8e (uncommitted changes)
- note: renamed: ARTEFACT_AP -> FALSE_CALL_AP; workflow scripts and result folders blocoB/blocoC -> comparison/depth/tool_tests; run_analysis.sh removed
