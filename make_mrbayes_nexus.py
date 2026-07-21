#!/usr/bin/env python
"""
Generate MrBayes NEXUS file with codon model
Usage: python make_mrbayes_nexus.py <input.fa> <output.nex> [prefix]
"""

import sys
import re
from Bio import SeqIO

def clean_sequence(seq):
    """Remove all non-ACGT-? characters from sequence"""
    seq = str(seq).upper()
    seq = re.sub(r'[^ACGT\-?]', '', seq)
    return seq

def make_nexus(fasta_file, output_nex, prefix="mb_run"):
    # Read sequences
    records = list(SeqIO.parse(fasta_file, "fasta"))
    if not records:
        print("Error: No sequences found in " + fasta_file)
        sys.exit(1)

    # Clean sequences
    cleaned_records = []
    seq_len = None
    for rec in records:
        clean_seq = clean_sequence(rec.seq)
        if seq_len is None:
            seq_len = len(clean_seq)
        elif len(clean_seq) != seq_len:
            print("Warning: " + rec.id + " has different length")
            if len(clean_seq) < seq_len:
                clean_seq = clean_seq + "?" * (seq_len - len(clean_seq))
            else:
                clean_seq = clean_seq[:seq_len]
        cleaned_records.append((rec.id, clean_seq))

    with open(output_nex, 'w') as f:
        # DATA block
        f.write("#NEXUS\n\n")
        f.write("Begin DATA;\n")
        f.write("  Dimensions NTAX=" + str(len(records)) + " NCHAR=" + str(seq_len) + ";\n")
        f.write("  Format datatype=DNA missing=? gap=-;\n")
        f.write("  Matrix\n")

        for name, seq in cleaned_records:
            clean_name = re.sub(r'[^a-zA-Z0-9_]', '_', name)
            if len(clean_name) > 30:
                clean_name = clean_name[:30]
            f.write("    " + clean_name.ljust(30) + " " + seq + "\n")

        f.write("  ;\n")
        f.write("End;\n\n")

        # MrBayes block - Codon model
        # Note: nucmodel=codon uses 61 sense codons as states.
        # Do NOT set statefreqpr manually (expects 61 params, not 4).
        # Do NOT set nst (irrelevant for codon model).
        f.write("begin mrbayes;\n")
        f.write("  set autoclose=yes nowarn=yes;\n")
        f.write("\n")
        f.write("  lset nucmodel=codon;\n")
        f.write("\n")
        f.write("  prset shapepr=exp(1.0);\n")
        f.write("  prset pinvarpr=uniform(0,1);\n")
        f.write("\n")
        f.write("  mcmcp ngen=2000000 samplefreq=1000 printfreq=1000 nruns=2 nchains=4 temp=0.2;\n")
        f.write("  mcmcp savebrlens=yes filename=" + prefix + ";\n")
        f.write("  mcmc;\n")
        f.write("\n")
        f.write("  sump burnin=25;\n")
        f.write("  sumt burnin=25 contype=allcompat;\n")
        f.write("  quit;\n")
        f.write("end;\n")

    print("=" * 60)
    print("Done: " + output_nex)
    print("  Taxa: " + str(len(records)))
    print("  Sites: " + str(seq_len) + " bp")
    print("  Model: Codon (nucmodel=codon)")
    print("  MrBayes prefix: " + prefix)
    print("=" * 60)

if __name__ == "__main__":
    if len(sys.argv) < 3:
        print("Usage: python make_mrbayes_nexus.py <input.fa> <output.nex> [prefix]")
        print("")
        print("Example:")
        print("  python make_mrbayes_nexus.py data.fa analysis.nex")
        print("  python make_mrbayes_nexus.py data.fa analysis.nex my_run")
        sys.exit(1)

    fasta_file = sys.argv[1]
    output_nex = sys.argv[2]
    prefix = sys.argv[3] if len(sys.argv) > 3 else "mb_run"

    make_nexus(fasta_file, output_nex, prefix)
