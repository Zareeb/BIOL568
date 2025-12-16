# Name: Zareeb Lorenzana
# GitHub: Zareeb
# Date: 12/15/2025
# Description: BIOL 568 Project

import re

##################################################
# Standard codon table
standard_code = {
     "UUU": "F", "UUC": "F", "UUA": "L", "UUG": "L", "UCU": "S",
     "UCC": "S", "UCA": "S", "UCG": "S", "UAU": "Y", "UAC": "Y",
     "UAA": "*", "UAG": "*", "UGA": "*", "UGU": "C", "UGC": "C",
     "UGG": "W", "CUU": "L", "CUC": "L", "CUA": "L", "CUG": "L",
     "CCU": "P", "CCC": "P", "CCA": "P", "CCG": "P", "CAU": "H",
     "CAC": "H", "CAA": "Q", "CAG": "Q", "CGU": "R", "CGC": "R",
     "CGA": "R", "CGG": "R", "AUU": "I", "AUC": "I", "AUA": "I",
     "AUG": "M", "ACU": "T", "ACC": "T", "ACA": "T", "ACG": "T",
     "AAU": "N", "AAC": "N", "AAA": "K", "AAG": "K", "AGU": "S",
     "AGC": "S", "AGA": "R", "AGG": "R", "GUU": "V", "GUC": "V",
     "GUA": "V", "GUG": "V", "GCU": "A", "GCC": "A", "GCA": "A",
     "GCG": "A", "GAU": "D", "GAC": "D", "GAA": "E", "GAG": "E",
     "GGU": "G", "GGC": "G", "GGA": "G", "GGG": "G"}

# Hydrophobicity scales
hscale = {
    "R":-4.5,   "K":-3.9,   "N":-3.5,   "D":-3.5,
    "Q":-3.5,   "E":-3.5,   "H":-3.2,   "P":-1.6,
    "Y":-1.3,   "W":-0.9,   "S":-0.8,   "T":-0.7,
    "G":-0.4,   "A":1.8,    "M":1.9,    "C":2.5,
    "F":2.8,    "L":3.8,    "V":4.2,    "I":4.5
    }
##################################################

def dna2prot(f1: str, f2: str = "translated_fasta.txt") -> dict:
    """Reads a FASTA file format, translates sequences to protein, and then writes to file and stores in `prot_dict` for 
    downstream use

    Args:
        f1 (str): Path to input FASTA file
        f2 (str, optional): Path to save file. Defaults to "translated_fasta.txt".

    Returns:
        dict: A protein dictionary containing key-value pairs of sequence_id and sequence
    """
    
    def _read_data(f1):
        with open(f1) as f:
            data = f.read()
    
        dna_dict = {}

        re_match = re.findall(r">(.[^\n]*)\n([^>]*)", data, flags=re.MULTILINE)
        
        for i in re_match:
            sequence_id = i[0]
            dna_sequence = i[1]
            dna_dict[sequence_id] = re.sub("\n", "", dna_sequence)
            
        return dna_dict
        
    try:
        dna_dict = _read_data(f1)
    except FileNotFoundError:
        raise Exception(f"FASTA file not found.")
        
    prot_dict = {}
    
    # Translation loop
    for sequence_id, sequence in dna_dict.items():
        sequence = sequence.replace("T", "U")
        codons = []
        
        for i in range(0, len(sequence), 3):
            if len(sequence[i:i+3]) % 3 == 0:
                codons.append(sequence[i:i+3])
                
        protein = ""
        
        for codon in codons:
            try:
                aa = standard_code[codon]
            except KeyError:
                aa = "?"
            
            protein += aa
        
        prot_dict[sequence_id] = protein
        
    # Terminal output    
    for sequence_id, sequence in prot_dict.items():
        print(f">{sequence_id}\n{sequence}")
            
    # File out    
    print("\nWriting to file")    
    with open(f2, 'w') as f:
        for sequence_id, sequence in prot_dict.items():
            f.write(f">{sequence_id}\n{sequence}\n")
    print("Writing done.")
        
    return prot_dict

def aa_counts(prot_dict: dict, f2: str = "aatable.txt"):
    """Generates a list of tuples containing amino acid counts for each sequence

    Args:
        prot_dict (dict):  A protein dictionary containing sequence id and sequences
        f2 (str, optional): Path. Defaults to "aatable.txt".

    Returns:
        dict: A dictionary with sequence_id key and a list of of tuples containing amino acid counts values
    """
    counts_dict = {}
    amino_acid_list = []

    for keys in hscale.keys():
        amino_acid_list.append(keys)
    
    amino_acid_list.sort()
    
    for sequence_id, sequence in prot_dict.items():
        list_of_tuples = []
        for aa in amino_acid_list:
            list_of_tuples.append((aa, sequence.count(aa)))
        
        counts_dict[sequence_id] = list_of_tuples
    
    headers = amino_acid_list.copy()
    headers.append('Total')
    headers.insert(0, 'AminoAcid')
    
    # Terminal output
    for i in headers:
        print(i+'\t', end='')
    print()
    
    for sequence_id, values in counts_dict.items():
        total = 0
        print(f"{sequence_id}\t", end='')
        for tup in values:
            print(f"{tup[1]}\t", end='')
            total += tup[1]
        print(total, end='')            
        print()
    
    # File out
    print("\nWriting to file")
    with open(f2, 'w') as f:
        for i in headers:
            f.write(f"{i}\t")
        f.write('\n')   
        for sequence_id, values in counts_dict.items():
            total = 0
            f.write(f"{sequence_id}\t")
            for tup in values:
                f.write(f"{tup[1]}\t")
                total += tup[1]
            f.write(str(total) + '\n')            
    print("Writing done.")
                
    return counts_dict
            
def motif_finder(prot_dict: dict, motif: str, f2: str ="motifs.txt") -> dict:
    """Scans a protein sequence for a specific motif.

    Args:
        prot_dict (dict): A dictionary with key-value pair of sequence name and 
        protein sequence
        motif (str): Motif to search
        f2 (str, optional): Path. Defaults to "motifs.txt".

    Returns:
        dict: A dictionary with key-value pair of sequence name and list of sequences 
        matching the motif
    """
    motif_dict = {}
    for sequence_id, protein_sequence in prot_dict.items():
        
        motif_dict[sequence_id] = re.findall(motif, protein_sequence)
    
    headers = f"SeqName\tMotif\tHits"
    
    # Terminal output
    print(f"{headers}")
    for sequence_id, protein_sequence in motif_dict.items():
        print(f"{sequence_id}\t{motif}\t{len(protein_sequence)}")
    
    # File out
    print("\nWriting to file")
    with open(f2, 'w') as f:
        f.write(headers + '\n')
        for sequence_id, protein_sequence in motif_dict.items():
            f.write(f"{sequence_id}\t{motif}\t{len(protein_sequence)}\n")
    print("Writing done.")
    
    return motif_dict

def hydrophobicity_analysis(prot_dict: dict, window:int = 5, f2:str = "hydro.txt") -> dict:
    """Analyzes hydrophobicity of a given amino acid sequence by calculating average 
    hydrophobicity of a window of size n

    Args:
        prot_dict (dict): A protein dictionary containing sequence id and sequences
        window (int, optional): Window size. Defaults to 5.
        f2 (str, optional): Path. Defaults to "hydro.txt".

    Returns:
        dict: A dictionary containing sequence ids as keys and list of average hydrophobicity 
        scores for each sequence
    """
    hscores_dict = {}
    
    for sequence_id, protein_sequence in prot_dict.items():
        hscores = [] # Block-scoped list for tracking scores
        j = window 
        
        for i in range(0, len(protein_sequence) - window + 1):
            window_score = 0 # Resets scores
            
            for aa in protein_sequence[i:j]:
                if aa in hscale.keys():
                    window_score += hscale[aa]
                else:
                    window_score =+ 0
            
            j += 1
            hscores.append(round(window_score/window, 2))
            
        hscores_dict[sequence_id] = hscores
    
    headers = f"SeqName\tScores"
    # Terminal output
    print(headers)
    for seq_id, seq_scores in hscores_dict.items():
        print(f"{seq_id}\t{seq_scores}")

    # File out
    print("\nWriting to file")
    with open(f2, 'w') as f:
        f.write(headers + '\n')
        for seq_id, seq_scores in hscores_dict.items():
            f.write(f"{seq_id}\t{seq_scores}\n")
    print("Writing done.")
    
    return hscores_dict

      
def main():
    # Function 1
    print(f"\n{'-'*20}Function 1{'-'*20}\n")
    f1 = "fasta_aa_version.txt"
    prot_dict = dna2prot(f1)
    
    # Function 2
    print(f"\n{'-'*20}Function 2{'-'*20}\n")
    aa_counts(prot_dict)
    
    # Function 3
    print(f"\n{'-'*20}Function 3{'-'*20}\n")
    motif = r"M[A-Z]+"
    motif_finder(prot_dict, motif)
    
    # Function 4
    print(f"\n{'-'*20}Function 4{'-'*20}\n")
    window = 5
    hydrophobicity_analysis(prot_dict, window)


if __name__=='__main__':
    main()
