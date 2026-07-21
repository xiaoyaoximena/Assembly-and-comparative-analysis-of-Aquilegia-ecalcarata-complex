# Assembly-and-comparative-analysis-of-Aquilegia-ecalcarata-complex
This repository contains a collection of scripts and a detailed workflow used for the assembly, annotation, and comparative analysis of five complete mitochondrial genomes from the Aquilegia ecalcarata complex. 



#===================================================================
# Aquilegia ecalcarata Mitogenome Analysis Pipeline
#===================================================================

SAMPLES="AecaA AecaB Akan Ayab Ayan"

# =================================================================
# 1. Assembly
# =================================================================
PMAT autoMito -i ${sample}_hifi.fasta -o ${sample}_hifi_assembly -g 300m -t hifi
himt assemble -i Ayan_clr.fasta -d CLR -o Ayan_clr_assembly
oatk -k 1001 -c 250 -o Ayab_oatk_assembly Ayab.ccs.fasta

# =================================================================
# 2. Annotation (online tools)
# Geseq: https://chlorobox.mpimp-golm.mpg.de/geseq.html
# PMGA: http://47.96.249.172:16084/index.html

# =================================================================
# 3. Repeat Element Analysis
# 
# Simple Sequence Repeats: MISA (https://webblast.ipk-gatersleben.de/misa/)
# Format the output as ssr_data.txt
# Visualization
Rscript Plot_ssr.R ssr_data.txt ssr.png

# Direct repeats and palindromic repeats: vmatch
for sample in ${SAMPLES}; do
    mkvtree -db ${sample}_Mitochondrial_Genome.fasta -dna -pl -lcp -suf -tis -ois -bwt -bck -sti1 -v -indexname ${sample}_db
    vmatch -l 30 -h 3 -f -p ${sample}_db > ${sample}.vmatch.txt
done
# Parse vmatch.txt output and generate Circos visualization
circos -conf ${sample}.vmatch.circos.conf -debug_group timer

# Input file format specifications for .vmatch.circos.conf
# Karyotype file (.karyotype.txt): 7 columns, defines chromosome framework for the circos plot
# col1: Chromosome unique identifier (chr ID)
# col2: Placeholder (-)
# col3: Chromosome display name (Chromosome)
# col4: Chromosome class/color group (e.g., MT for mitochondria)
# col5: Chromosome start position (0)
# col6: Chromosome end position/total length (618154 bp)
# col7: Chromosome color (RGB value like 135,206,235 or color name)
# Example: chr - Chromosome MT 0 618154 135,206,235

# Position file (.bed): 3 columns, records genomic coordinates of each repeat
# col1: Chromosome name (Chromosome)
# col2: Repeat start position (162939)
# col3: Repeat end position (162971)
# Example: Chromosome 162939 162971

# Link file (.links.txt): 6 columns, records repeat pairings for connection display
# col1: Chromosome of the first repeat (Chromosome)
# col2: Start position of the first repeat (167414)
# col3: End position of the first repeat (172622)
# col4: Chromosome of the second repeat (Chromosome)
# col5: Start position of the second repeat (415487)
# col6: End position of the second repeat (420695)
# Example: Chromosome 167414 172622 Chromosome 415487 420695

# =================================================================
# 4. Codon Usage Analysis
# =================================================================
for sample in ${SAMPLES}; do
    codonw -nomen -silent -enc -gc -gc3s -cai -fop -cbi -all_indices ${sample}_cds.fa ${sample}
done

python merge_codon_usage.py ${SAMPLES}_cds.blk > ${SAMPLES}_cds.merge.txt
Rscript codon_usage_comparison.R ${SAMPLES} ${SAMPLES}_cds.merge.txt

# =================================================================
# 5. RNA Editing Site Analysis (online tool)
# PREPACT: http://www.prepact.de/prepact-main.php
# Parse results to RNA_editing_site.txt for visualization
Rscript RNA_editing_plot.R RNA_editing_site.txt RNA_editing_site.png

# =================================================================
# 6. Phylogenetic Analysis
# =================================================================
for sample in ${SAMPLES}; do
    mafft --auto --preservecase ${sample}_pep.fa > ${sample}_mafft_aln.fa
    trimal -in ${sample}_mafft_aln.fa -out ${sample}_mafft_aln_gt.fa -automated1 -backtrans ${sample}_cds.fa -ignorestopcodon
done

cat ${sample}_cds.fa > shared_PCGs_aln_gt.fa
python concatenate_species.py shared_PCGs_aln_gt.fa shared_PCGs_aln_gt_tree.fa --simple

## NJ: run locally with MEGA
# ML
iqtree -s shared_PCGs_aln_gt_tree.fa -p partition.nex -st CODON -m MFP+MERGE -B 1000 -alrt 1000 -T AUTO
# partition.nex defines the positional range for each gene
# Per-codon-position tree inference
iqtree -s pos1.fa -m MFP -B 1000 -alrt 1000 -T AUTO --prefix pos1
iqtree -s pos2.fa -m MFP -B 1000 -alrt 1000 -T AUTO --prefix pos2
iqtree -s pos3.fa -m MFP -B 1000 -alrt 1000 -T AUTO --prefix pos3
# AU test
iqtree -s shared_PCGs_aln_gt_tree.fa -z AU.tree -n 0 -zb 10000 -zw -au -nt AUTO -pre AU
# AU.tree: manually specified tree topologies
## BI
python make_mrbayes_nexus.py shared_PCGs_aln_gt_tree.fa mrbayes.nex
mb mrbayes.nex

# =================================================================
# 7. Synteny Analysis
# =================================================================
for sample in ${SAMPLES}; do
    makeblastdb -in ${sample}_Mitochondrial_Genome.fasta -dbtype nucl -parse_seqids -out ${sample}_db
done

pairs="AecaA-Akan AecaB-AecaA Ayan-AecaB Ayab-Ayan"
for pair in ${pairs}; do
    query=$(echo ${pair} | cut -d'-' -f1)
    target=$(echo ${pair} | cut -d'-' -f2)
    blastn -query ${query}_Mitochondrial_Genome.fasta -db ${target}_db -outfmt 6 -evalue 1e-5 -perc_identity 70 -max_target_seqs 5 -out ${query}_vs_${target}.blastn
    awk '$4 > 1000' ${query}_vs_${target}.blastn > ${query}_vs_${target}.1000.blastn
done

LINKVIEW2 -k karyotype.txt --style simple --bezier alignments.txt -n
# LINKVIEW2 karyotype file (karyotype.txt): defines chromosome scaffolds, one per line
# Format: seq_name:start:end (colon-separated) Example: Akan_Chromosome:1:618203
# LINKVIEW2 alignment file (alignments.txt): LINKVIEW2 format, 6 columns (seq1, start1, end1, seq2, start2, end2), with optional 7th column for line color and opacity, records syntenic blocks between two sequences

# =================================================================
# 8. MTPT Analysis
# =================================================================
for sample in ${SAMPLES}; do
    makeblastdb -in ${sample}_Mitochondrial_Genome.fasta -dbtype nucl -out ${sample}_mt_db
    blastn -db ${sample}_mt_db -query ${sample}_Chloroplast_Genome.fasta -outfmt 6 -evalue 1e-5 -perc_identity 70 > ${sample}_mt_cp_links.txt
    awk 'BEGIN{OFS="\t"} {print $1, $7, $8, $2, $9, $10}' ${sample}_mt_cp_links.txt > ${sample}.links.txt
    circos -conf ${sample}_mt_cp.conf -debug_group timer
done

