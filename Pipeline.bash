#!/bin/bash
#===================================================================
# Aquilegia ecalcarata Mitogenome Analysis Pipeline
#===================================================================

SAMPLES="AecaA AecaB Akan Ayab Ayan"

# =================================================================
# 1. Assembly
# =================================================================
# PMAT autoMito -i ${sample}_hifi.fasta -o ${sample}_hifi_assembly -g 300m -t hifi
# himt assemble -i Ayan_clr.fasta -d CLR -o Ayan_clr_assembly

# =================================================================
# 2. Annotation (online tools)
# Geseq: https://chlorobox.mpimp-golm.mpg.de/geseq.html
# PMGA: http://47.96.249.172:16084/index.html

# =================================================================
# 3. Repeat Element Analysis
# MISA: https://webblast.ipk-gatersleben.de/misa/

for sample in ${SAMPLES}; do
    mkvtree -db ${sample}_Mitochondrial_Genome.fasta -dna -pl -lcp -suf -tis -ois -bwt -bck -sti1 -v -indexname ${sample}_db
    vmatch -l 30 -h 3 -f -p ${sample}_db > ${sample}.vmatch.txt
done

# =================================================================
# 4. Codon Usage Analysis
# =================================================================
for sample in ${SAMPLES}; do
    codonw -nomen -silent -enc -gc -gc3s -cai -fop -cbi -all_indices ${sample}_cds.fa ${sample}
done

# =================================================================
# 5. RNA Editing Site Analysis (online tool)
# PREPACT: http://www.prepact.de/prepact-main.php

# =================================================================
# 6. Phylogenetic Analysis
# =================================================================
for sample in ${SAMPLES}; do
    mafft --auto --preservecase ${sample}_pep.fa > ${sample}_mafft_aln.fa
    trimal -in ${sample}_mafft_aln.fa -out ${sample}_mafft_aln_gt.fa -automated1 -backtrans ${sample}_cds.fa -ignorestopcodon
done

cat ${sample}_cds.fa > shared_PCGs_aln_gt.fa
python concatenate_species.py shared_PCGs_aln_gt.fa shared_PCGs_aln_gt_tree.fa --simple

# NJ: run locally with MEGA
# ML
iqtree -s shared_PCGs_aln_gt_tree.fa -p partition.nex -st CODON -m MFP+MERGE -B 1000 -alrt 1000 -T AUTO
# BI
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

# =================================================================
# 8. MTPT Analysis
# =================================================================
for sample in ${SAMPLES}; do
    makeblastdb -in ${sample}_Mitochondrial_Genome.fasta -dbtype nucl -out ${sample}_mt_db
    blastn -db ${sample}_mt_db -query ${sample}_Chloroplast_Genome.fasta -outfmt 6 -evalue 1e-5 -perc_identity 70 > ${sample}_mt_cp_links.txt
    awk 'BEGIN{OFS="\t"} {print $1, $7, $8, $2, $9, $10}' ${sample}_mt_cp_links.txt > ${sample}.links.txt
    # circos -conf ${sample}.conf -debug_group timer
done