# Name: Zareeb Lorenzana
# GitHub: Zareeb
# Date: 12/10/2025
# Description: BIOL 568 Project

import re

hscale = {
    "R":-4.5,   "K":-3.9,   "N":-3.5,   "D":-3.5,
    "Q":-3.5,   "E":-3.5,   "H":-3.2,   "P":-1.6,
    "Y":-1.3,   "W":-0.9,   "S":-0.8,   "T":-0.7,
    "G":-0.4,   "A":1.8,    "M":1.9,    "C":2.5,
    "F":2.8,    "L":3.8,    "V":4.2,    "I":4.5
    }

prot_dict = {
    "seq1": "FMYHMLNHC",
    "seq2": "HACCFG",
    "seq3": "VSMTGDY",
    "seq4": "PYEPIA*ENRS"
}

def motif_finder(prot_dict: dict, motif: str, f2: str ="motifs.txt") -> dict:
    """Scans a protein sequence for a specific motif

    Args:
        prot_dict (dict): A dictionary with key-value pair of sequence name and 
        protein sequence
        motif (str): Motif to search
        f2 (str, optional): _description_. Defaults to "motifs.txt".

    Returns:
        dict: A dictionary with key-value pair of sequence name and list of sequences 
        matching the motif
    """
    motif_dict = {}
    for sequence_id, protein_sequence in prot_dict.items():
        
        motif_dict[sequence_id] = re.findall(motif, protein_sequence)
    
    # Terminal output
    print(f"{'SeqName':<15}{'Motif':<15}{'Hits'}")
    for sequence_id, protein_sequence in motif_dict.items():
        print(f"{sequence_id:<15}{motif:<15}{len(protein_sequence)}")
    
    # File out
    print("Writing to file")
    with open(f2, 'w') as f:
        headers = f"{'SeqName'}\t{'Motif'}\t{'Hits'}\n"
        f.write(headers)
        for sequence_id, protein_sequence in motif_dict.items():
            f.write(f"{sequence_id}\t{motif}\t{len(protein_sequence)}\n")
    print("Writing done.")

    return motif_dict

def hydrophobicity_analysis(prot_dict: dict, window:int = 5, f2:str = "hydro.txt") -> dict:
    """Analyzes hydrophobicity of a given amino acid sequence by calculating average hydrophobicity of a window of size n

    Args:
        prot_dict (dict): A protein dictionary containing sequence id and sequences
        window (int, optional): Window size. Defaults to 5.
        f2 (str, optional): Path. Defaults to "hydro.txt".

    Returns:
        dict: A dictionary containing sequence ids as keys and list of average hydrophobicity scores for each sequence
    """
    hscores_dict = {}
    
    for sequence_id, protein_sequence in prot_dict.items():
        hscores = [] # Block-scoped list for tracking scores
        prot = ""
        start = 0
        end = window
        
        for i in range(0, len(protein_sequence)):
            prot = protein_sequence[start:end]
            window_score = 0
            
            if len(prot) % window == 0:
                for aa in prot:
                    try:
                        window_score += hscale[aa]
                    except KeyError:
                        window_score += 0
                hscores.append(round(window_score/window, 2))
            else:
                break
            
            # Counter
            start += 1
            end += 1
            
        hscores_dict[sequence_id] = hscores
    
    with open(f2, 'w') as f:
        f.write(f"SeqName\tScores\n")
        for seq_id, seq_scores in hscores_dict.items():
            f.write(f"{seq_id}\t{seq_scores}\n")
    
        
    return hscores_dict
        
def dna2prot(f1,f2):
    pass

def aa_counts(prot_dict, f2="aatable.txt"):
    pass
      
def main(): 
    # Function 1: dna2prot
    f1 = "fasta_aa_version.txt"
    f2 = "dna.txt"
    # prot_dict = dna2prot(f1, f2)
    
    # Function 2:
    f2 = "aatable.txt"
    fxn2 = aa_counts(prot_dict)
    print(fxn2)
    
    # Function 3
    motif = r"[A-Z]+"
    motifs = motif_finder(prot_dict, motif)
    print("\nFunction 3\n")
    print("SeqName\tSequences")
    for sequence_id, motif_match in motifs.items():
        print(f"{sequence_id}\t{motif_match}")
        
    # Function 4
    print("\nFunction 4\n")
    window = 5
    hydrophobicity_scores = hydrophobicity_analysis(prot_dict, window)
    print(f"SeqName\tScores")
    for seq_id, seq_scores in hydrophobicity_scores.items():
        print(f"{seq_id}\t{seq_scores}")
    

if __name__=='__main__':
    main()