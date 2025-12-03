# Name: Zareeb Lorenzana
# GitHub: Zareeb
# Date: 12/02/2025
# Description: Python lab 6 Dictionaries

import re
import pytest

class Sequence:
    def __init__(self, sequence, file_name: str = "output.txt"):
        self.sequence = sequence
        self.file_name = file_name
    
    @property
    def file_name(self) -> str:
        return self._file_name
    
    @file_name.setter
    def file_name(self, file_name: str):
        self._file_name = file_name
        
    @property
    def length(self) -> int:
        """Returns length of the sequence"""
        return len(self._sequence)

    @property
    def sequence(self) -> str:
        """Returns the validated sequence"""
        return self._sequence
    
    @sequence.setter
    def sequence(self, sequence):
        """Temporarily stores cleaned sequence then validates the sequence for standard DNA bases via regex. Assigns validated sequence to self otherwise raises a ValueError if sequence entered isn't valid."""
        dna_pattern = "^[ATGC]+$"
        rna_pattern = "^[AUGC]+$"

        validated_sequence = re.sub(r"\s+", "", sequence.upper())
        
        if not (re.fullmatch(dna_pattern, validated_sequence) or re.fullmatch(rna_pattern, validated_sequence)):
            raise ValueError(f"Invalid entry.")
        
        self._sequence = validated_sequence
        
    def translate(self):
        
        if 'U' in self.sequence:
            return True
        else:
            return False
            
    def fractionGC(self) -> float:
        """Takes in a string parameter. Calls count_bases to count bases and calculates the ratio of G and C bases by dividing total count by sequence length.

        Returns:
            float: GC content
        """
        a_count, t_count, g_count, c_count = self.count_bases()
        
        # Calculates GC content
        if self.length == 0:
            return 0.0
        else:
            gc_content = (g_count + c_count) / self.length

        return gc_content

    def count_bases(self):
        """Uses string methods, which operate without Python overhead cost, to count individual bases. Ignores non-standard bases.

        Returns:
            tuple: Tuple of bases a, t, g, c, and u
        """
        counts_dictionary = {"A": 0, "T": 0, "G": 0, "C": 0, "U": 0}
        for base in self.sequence:
            if base in counts_dictionary.keys():
                counts_dictionary[base] += 1
        
        # Alternatively, the following which operates under C runtime
        a = self.sequence.count("A")
        t = self.sequence.count("T")
        g = self.sequence.count("G")
        c = self.sequence.count("C")
        u = self.sequence.count("U")
        
    
        return counts_dictionary
    
    def get_codons(self, size: int = 3):
        """Iterates through a valid sequence and returns a list of codons of n lengths"""
        codons = []
        for i in range(0, len(self.sequence), size):
            if len(self.sequence[i:i + size]) % size == 0:
                codons.append(self.sequence[i:i + size])
            
        return codons

class TranslationTables:
    
    def __init__(self):
        pass
    
    
    def standard_RNA_codon_table(self):
        self.standard_codon_table = {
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
                    "GGU": "G", "GGC": "G", "GGA": "G", "GGG": "G"
                    }

        return self.standard_codon_table


def codon_parser(sequence: str, length: int = 3) -> list:
    """Iterates through a valid sequence and returns a list of codons of n lengths"""
    codons = []
    for i in range(0, len(sequence), length):
        if len(sequence[i:i+length]) % length == 0:
            codons.append(sequence[i:i+length])
            
    return codons


def rna2protein(rna_seq: str = "") -> str:
    codons = codon_parser(rna_seq)
    standard_translation = standard_RNA_codon_table()
    protein = ""
    
    for codon in codons:
        protein += standard_translation[codon]
        
    return protein


def dna2protein(dna_seq: str = "") -> str:
    rna_seq = re.sub(r"\s+", "", dna_seq.upper().replace("T", "U"))
    
    return rna2protein(rna_seq)


def reverse_complement():
    pass


def find_orf():
    """Genereates reading frames and finds ORF"""


if __name__=='__main__':
    # Initialize variables
    dna1 = "\n AgGctgTtgC \t\n"
    dna2 = "\n ATGCaaaGAGacTGAgCC \n\t\n"
    dna3 = "GACCTTTAC"
    dna4 = "GATCCTGGCTCAGGACGAACGCTGGCGGCGTGCTTAACACATGCAAGTCGAGCGGTAAGGCCCTTCGGGGTACACGAGCGGCGAACGGG" \
    "TGAGTAACACGTGGGTGATCTGGGGCCCCATCTA"
    rna1 = "GCGAGGGUCUGA"
    
    query = dna1
    path = "Lab06.txt"
    size = 3 # Default is 3
    
    # Instantiating
    seq = Sequence(query)
    
    # Methods
    print(seq.sequence)
    base_counts = seq.count_bases()
    for base, count in base_counts.items():
        print(f"{base}\t{count}")
        
    seq.fractionGC