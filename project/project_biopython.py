# Name: Zareeb Lorenzana
# GitHub: Zareeb
# Date: 12/15/2025
# Description: Biopython

from Bio import SeqIO
from Bio.Seq import Seq
from Bio import Entrez
import re
import os

def ParseFastaFile(path: str = "ls_orchid.fasta"):
    seq_dict = {}
    for seq_record in SeqIO.parse(path, "fasta"):
        # Finds the first result that matches the pattern
        key = re.search("[0-9]+", seq_record.id)
        seq_dict[key.group()] = seq_record.seq
    
    return seq_dict

def ParseGenbankFile(path: str = "ls_orchid.gbk"):
    seq_dict_gbk = {}
    seq_list = []
    for seq_record in SeqIO.parse(path, "genbank"):
        key = seq_record.name
        seq_list = [seq_record.description, seq_record.seq]
        seq_dict_gbk[key] = seq_list
    
    return seq_dict_gbk

def TranscribeTranslate(frame = None):
    # Handling default mutable arguments
    translated_sequence = []
    if frame is None:
        frame = []
        
    for seq in frame:
        translated_sequence.append(seq.translate(table="Standard"))
        
    return translated_sequence

def FetchGenbankFile(gi: str = "2765571"):
    Entrez.email = "zlorenzana2276@sdsu.edu"
    filename = f"{gi}.txt"
    if not os.path.isfile(filename):
        with Entrez.efetch(db="nucleotide",id=gi,rettype="gb", retmode="text") as net_handle:
            with open(filename, "w") as out_handle:
                out_handle.write(net_handle.read())
            print("File saved")
    
    return 1

# Function 1
print(f"\n{'-'*20}Function 1{'-'*20}\n")
print("\nParsing FASTA file.\n")
seq_dict = ParseFastaFile()
print("Completed")


# Function 2
print("\nParsing GenBank file.\n")
print(f"\n{'-'*20}Function 2{'-'*20}\n")
seq_dict = ParseFastaFile()
seq_dict_gbk = ParseGenbankFile()
print("Completed")

# Function 3
print(f"\n{'-'*20}Function 3{'-'*20}\n")
print("Translating frames.\n")
frame = []
for seq_id, sequence in seq_dict.items():
    frame.append(sequence)
    
translated_sequences = TranscribeTranslate(frame)
print("Completed")

# Function 4
print(f"\n{'-'*20}Function 4{'-'*20}\n")
gi_number = "2765164"
print("Downloading...")
FetchGenbankFile(gi_number)
