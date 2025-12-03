# Name: Zareeb Lorenzana
# GitHub: Zareeb
# Date: 12/02/2025
# Description: Python lab 6 Dictionaries

import re
import pytest

class Sequence:
    def __init__(self, sequence: str = "", file_name: str = "output.txt"):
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
        """
        Setter method.
        
        Cleans and validates the sequence via regex pattern matching. Assigns validated sequence to self otherwise raises a ValueError if sequence entered isn't valid.
        
        Args:
            sequence (string): Sequence query, can be RNA, DNA, or contain nonstandard bases
        """
        
        pattern = "^[ATGCU]+$"
        validated_sequence = re.sub(r"\s+", "", sequence.upper())
        
        if not re.fullmatch(pattern, validated_sequence):
            raise ValueError(f"Invalid entry.")
        
        self._sequence = validated_sequence
    
    def fractionGC(self) -> float:
        """
        Takes in a string parameter. Calls count_bases to count bases and calculates the ratio of G and C bases by dividing total count by sequence length.

        Returns:
            gc_content (float): GC content
        """
        
        counts = self.count_bases()
        g_count = counts["G"]
        c_count = counts["C"]
        
        # Calculates GC content
        if self.length == 0:
            return 0.0
        else:
            gc_content = (g_count + c_count) / self.length

        return gc_content

    def count_bases(self):
        """Counts bases by iterating thrrough the sequence and uses the individual base as a dictionary key to assign the count value. Ignores non-standard bases.

        Returns:
            counts_dictionary (dict): A dictionary of bases and their counts
        """
        # Counts only standard bases for DNA or RNA
        counts_dictionary = {base: 0 for base in "ATGCU"}
        
        for base in self.sequence:
            if base in counts_dictionary.keys():
                counts_dictionary[base] += 1
        
        return counts_dictionary
    
    def get_codons(self) -> list:
        """
        Iterates through a valid sequence and returns a list of codons
        
        Returns:
            codons (list): A list of codons
        """
        
        size = 3
        codons = []
        for i in range(0, len(self.sequence), size):
            if len(self.sequence[i:i + size]) % size == 0:
                codons.append(self.sequence[i:i + size])
            
        return codons
    
    def translate(self):
        # Instantiate table
        table = TranslationTables()
        codons = self.get_codons()
        protein = ""
        
        for codon in codons:
            protein += table.get_codon_table()[codon]

            
        return protein
        

class TranslationTables:
    standard_codon_table = {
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
    
    def __init__(self):
        self._codon_table = TranslationTables.standard_codon_table
        
    def get_codon_table(self):

        return self._codon_table
    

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
    
    query = rna1
    path = "Lab06.txt"
    size = 3 # Default is 3
    
    # Instantiating classes
    seq = Sequence(query)
    
    # Methods
    base_counts = seq.count_bases()
    print(seq.translate())
        