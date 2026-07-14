#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Concatenate gene sequences by species
Join all gene sequences of the same species into a single sequence
"""

import sys
import re
from collections import defaultdict


def parse_fasta_by_species(input_file):
    """
    Parse FASTA file and group sequences by species (extract species name after '_')
    Returns: {species: [(gene_name, sequence), ...]}
    """
    species_dict = defaultdict(list)

    current_gene = None
    current_species = None
    current_seq_lines = []

    with open(input_file, 'r', encoding='utf-8') as f:
        for line in f:
            line = line.rstrip('\n')

            if line.startswith('>'):
                # Save previous sequence
                if current_species is not None:
                    full_seq = ''.join(current_seq_lines)
                    species_dict[current_species].append((current_gene, full_seq))

                # Parse header: >atp1_AecaA -> gene:atp1, species:AecaA
                header_content = line[1:]
                if '_' in header_content:
                    parts = header_content.split('_', 1)
                    current_gene = parts[0]
                    current_species = parts[1]
                else:
                    current_gene = header_content
                    current_species = "unknown"

                current_seq_lines = []
            else:
                current_seq_lines.append(line)

        # Save last sequence
        if current_species is not None:
            full_seq = ''.join(current_seq_lines)
            species_dict[current_species].append((current_gene, full_seq))

    return species_dict


def concatenate_by_species(species_dict, gene_order=None):
    """
    Concatenate sequences by species
    gene_order: specify gene concatenation order, None uses input order
    """
    concatenated = {}

    for species, gene_list in species_dict.items():
        if gene_order:
            # Sort by specified order
            gene_dict = {g: s for g, s in gene_list}
            sorted_genes = []
            for g in gene_order:
                if g in gene_dict:
                    sorted_genes.append((g, gene_dict[g]))
            # Add unspecified genes
            for g, s in gene_list:
                if g not in gene_order:
                    sorted_genes.append((g, s))
            gene_list = sorted_genes

        # Concatenate all sequences
        all_seq = ''.join([seq for gene, seq in gene_list])
        concatenated[species] = {
            'sequence': all_seq,
            'genes': [g for g, s in gene_list],
            'length': len(all_seq)
        }

    return concatenated


def write_output(concatenated, output_file, header_format="default"):
    """
    Write output file
    header_format:
        - "default": >species_gene1_gene2_...
        - "simple": >species
    """
    with open(output_file, 'w', encoding='utf-8') as f:
        for species in sorted(concatenated.keys()):
            data = concatenated[species]
            genes_str = '_'.join(data['genes'])

            if header_format == "simple":
                header = f">{species}"
            else:
                header = f">{species}_{genes_str}"

            f.write(f"{header}\n")
            # 80 characters per line (standard FASTA format)
            seq = data['sequence']
            for i in range(0, len(seq), 80):
                f.write(f"{seq[i:i+80]}\n")

    # Statistics
    print(f"\nOutput file: {output_file}")
    print(f"Number of species: {len(concatenated)}")
    for species in sorted(concatenated.keys()):
        data = concatenated[species]
        print(f"  {species}: {len(data['genes'])} genes, total length {data['length']} bp")
        print(f"    Gene order: {' -> '.join(data['genes'])}")


def main():
    if len(sys.argv) < 2:
        print("Usage: python concatenate_species.py <input_file> [output_file] [options]")
        print("Examples:")
        print("  python concatenate_species.py input.fa output.fa")
        print("  python concatenate_species.py input.fa output.fa --simple")
        print("  python concatenate_species.py input.fa output.fa --order atp1,atp4,ccmB")
        sys.exit(1)

    input_file = sys.argv[1]
    output_file = sys.argv[2] if len(sys.argv) > 2 else "concatenated.fa"

    # Parse options
    header_format = "default"
    gene_order = None

    for i, arg in enumerate(sys.argv):
        if arg == "--simple":
            header_format = "simple"
        elif arg.startswith("--order"):
            # --order atp1,atp4,ccmB
            order_str = sys.argv[i+1] if i+1 < len(sys.argv) else ""
            gene_order = order_str.split(',') if order_str else None

    try:
        print(f"Parsing file: {input_file}")
        species_dict = parse_fasta_by_species(input_file)

        print(f"\nFound {len(species_dict)} species:")
        for species in sorted(species_dict.keys()):
            genes = [g for g, s in species_dict[species]]
            print(f"  {species}: {genes}")

        # Concatenate sequences
        concatenated = concatenate_by_species(species_dict, gene_order)

        # Write output
        write_output(concatenated, output_file, header_format)
        print("\nDone!")

    except FileNotFoundError:
        print(f"Error: File not found '{input_file}'")
        sys.exit(1)
    except Exception as e:
        print(f"Error: {e}")
        import traceback
        traceback.print_exc()
        sys.exit(1)


if __name__ == "__main__":
    main()