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
    "seq1": "PYEPIA*ENRMIPSSLSVE*GFECGTDAYHSSS",
    "seq2": "PMNPLLRRTV*SLAH*A*SEGSNVELMLIIPH",
    "seq3": "",
    "seq4": "R*GMISISSTFEPSLYA**ARDHTVLLSNGFIG",
    "seq5": "DEE**ASVPHSNPHSTLNELGIIRFS*AMGS*",
    "seq6": "MRNDKHQFHIRTLTLRLMS*GSYGSPKQWVHR"
}

def motif_finder(prot_dict, motif, f2="motifs.txt"):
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


if __name__=='__main__':
    # Function 3
    motif = r"[A-Z]+\*"
    motifs = motif_finder(prot_dict, motif)
    print("\nFunction 3\n")
    print("SeqName\tSequences")
    for sequence_id, motif_match in motifs.items():
        print(f"{sequence_id}\t{motif_match}")
        
        