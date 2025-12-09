# Name: Zareeb Lorenzana
# GitHub: Zareeb
# Date: 12/08/2025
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
        Setter method, calls `self.validate_sequence` to clean and validate sequence before storing internally.
        
        Args:
            sequence (string): Sequence query, can be RNA, DNA, and/or contain nonstandard bases or whitespace
        """
        
        self._sequence = self.validate_sequence(sequence)
    
    @staticmethod
    def validate_sequence(sequence: str) -> str:
        """Cleans and validates sequence via regex pattern matching. Raises a ValueError

        Args:
            sequence (str): Sequence query, can be RNA, DNA, and/or contain nonstandard bases or whitespace

        Raises:
            ValueError: Throws an exception if the sequence contains invalid characters or fails validation. Characters that can throw a ValueError are those outside of the set of the regular expression `[A_Z]` which includes symbolic characters, non-Latin alphabet, and Latin alphabets outside of standard Unicode.

        Returns:
            str: The validated sequence stripped of any whitespace and casing changed to upper
        """
        
        sequence = sequence.upper()
        
        if 'T' in sequence and 'U' in sequence:
            raise ValueError(f"U and T found in sequence.")
        
        pattern = r"^[A-Z]+$"
        validated_sequence = re.sub(r"\s+", "", sequence)

        if not re.fullmatch(pattern, validated_sequence):
            raise ValueError(f"Invalid entry.")
        
        return validated_sequence
        
    def fractionGC(self) -> float:
        """
        Calls `self.count_bases()` to count bases and calculates the ratio of G and C bases by dividing total count by sequence length.

        Returns:
            gc_content (float): The GC content of a sequence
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
        
        counts_dictionary = {base: 0 for base in "ATGCU"}
        
        for base in self.sequence:
            if base in counts_dictionary.keys():
                counts_dictionary[base] += 1
        
        return counts_dictionary

    @staticmethod
    def is_rna(sequence: str = ""):
        """Checks if sequence is RNA (or DNA) by checking if 'U' is present (or 'T' is absent)

        Args:
            sequence (str, optional): DNA or RNA. Defaults to "".

        Returns:
            bool: Returns True(1) or False(0) whether sequence is an RNA
        """
        
        rna = 0
        if 'U' in sequence:
            rna = 1
        else:
            rna = 0
        
        return rna
    
    def get_codons(self, sequence_type: bool = None, sequence: str = None) -> list:
        """Iterates through a valid sequence and returns a list of codons

        Args:
            sequence_type (bool, optional): Determines sequence type by checking `self.is_rna()` and replaces "T" with "U" as needed. Defaults to None.
            sequence (str, optional): Determines whether or not to use `self.sequence` or an optional sequence argument. Defaults to None.

        Returns:
            list: The list of codons
        """
        
        if sequence is None:
            sequence = self.sequence
            
        if sequence_type is None:
            sequence_type = self.is_rna()
            
        if not sequence_type:
            sequence = sequence.replace("T", "U")
        
        size = 3
        codons = []
        for i in range(0, len(sequence), size):
            if len(sequence[i:i + size]) % size == 0:
                codons.append(sequence[i:i + size])
        
        return codons
    
    def reverse_complement(self, sequence_type: bool = None, sequence: str = None) -> str:
        """Finds the reverse complement of the sequence.
        
        Determines sequence type. If sequence is RNA, creates a dictionary map with Uracil, otherwise, creates a dictionary map for Thymine by invoking the `maketrans()` method of `str` class and passing the base pairing rules appropriate for the sequence type.

        The reverse complement is constructed by calling the `translate` string method on the sequence and passing the complement dictionary mapped earlier then reversing the sequence by slicing.
    
        Args:
            sequence_type (bool, optional): Determines sequence type by checking `self.is_rna()` which determines the complement dictionary used. Defaults to None.
            
            sequence (str, optional): Determines whether to use `self.sequence` or an optional sequence argument. Defaults to None.

        Returns:
            str: Reverse complement of the sequence in 5' -> 3' direction
        """
        if sequence is None:
            sequence = self.sequence
            
        if sequence_type is None:
            sequence_type=self.is_rna()
        
        if sequence_type:
            complement_dictionary = str.maketrans("AUGC", "UACG")
        
        else:
            complement_dictionary = str.maketrans("ATGC", "TACG")
            
        complement = self.sequence.translate(complement_dictionary)
        reverse_complement = complement[::-1]
        
        return reverse_complement
   
    def translate(self, stop_at_stop: bool = True, frames = None) -> str:
        """Translates a nucleotide sequence into a protein sequence using a translation table (currently only the standard table).
        
        Iterates through codons list and checks the standard table dictionary for the codon key then appending the amino acid value to a protein string. Unknown codons are translated as '?'. Stop codons are handled according to the `stop_at_stop` flag.

        Args:
            stop_at_stop (bool, optional): If `True`, translation stops at a stop codon regardless of position. If a stop codon were found in the first position it would just output '*'. Defaults to `True`.
            
            frames (list, optional): Contains a list of codons. If value is `None` populates the codons list via `self.get_codons()` otherwise assigns the value of `frames` to `codons`.

        Returns:
            str: The translated protein sequence.
        """
        # Instantiate table
        standard_table = TranslationTables().get_codon_table()
        protein = ""
        
        if frames is None:
            codons = self.get_codons()
        
        else:
            codons = frames
            
        for codon in codons:
            try:
                aa = standard_table[codon]

            except KeyError:
                aa = "?"
            
            if aa != "*":
                protein += aa
                
            else:
                protein += aa
                
                if stop_at_stop:
                    return protein
                
            
        return protein
        
    def translated_reading_frames(self):
        """Translates the sequence reading frames. Retrieves codons via slicing and stores it in a dictionary. 
        
        Example structure of `frames`: {"F1": ['GAA', 'CCU', '...'git] }
        
        Uses the `frames` dictionary to populate the `translated_frame` dictionary by translating each value for each key to its corresponding amino acid.

        Returns:
            dict: A dictionary containing the translated sequence with keys F1, F2, F3, and R1, R2, and R3 representing the foward and reverse reading frames.
        """
        
        # Assigns sequences
        forward_sequence = self.sequence
        reverse_sequence = self.reverse_complement()
        
        # Stores codons for each reading frame in a dictionary
        frames = {}
        
        for i in range(3):
            frames[f"F{i+1}"] = self.get_codons(sequence=forward_sequence[i:])
        
        for i in range(3):
            frames[f"R{i+1}"] = self.get_codons(sequence=reverse_sequence[i:]) 
        
        # Translates each reading frame
        translated_frames = {}
        
        for i in range(3):
            translated_frames[f"F{i+1}"] = self.translate(stop_at_stop=False, frames=frames[f"F{i+1}"])
            
        for i in range(3):
            translated_frames[f"R{i+1}"] = self.translate(stop_at_stop=False, frames=frames[f"R{i+1}"])
        
        return translated_frames

    def find_orf(self):
        """Detect the first open reading frame(ORF) in each translated reading frame.
        
        For each of the six reading frames, the method constructs the corresponding amino acid sequence via `self.translated_reading_frames()` and searches for the first ORF pattern, `M..*`. The ORF begins at the first 'M' encountered and terminates at the next '*' stop symbol. Ambiguous residues are allowed and do not terminate scanning

        Returns:
            dict: A mapping from frame lables (F1, F2, F3, R1, R2, R3) to the first ORF found in that frame. If no ORF is found, returns an empty string
        """
        translated_reading_frames = self.translated_reading_frames()
        open_reading_frames = {}
        
        for frame in translated_reading_frames:
            current_sequence = "".join(translated_reading_frames[frame])
            match = re.search(r"M[A-Z?]+\*", current_sequence)

            try:
                open_reading_frames[frame] = match.group()
                
            except AttributeError:
                open_reading_frames[frame] = ""

        return open_reading_frames
 
class TranslationTables:
    """Represents the various translation tables used to translate protein. Currently only the standard codon table is implemented

    Returns:
        dict: A dictionary containing codon-amino acid key-value pairs.
    """
    STANDARD_CODON_TABLE = {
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
    
    @classmethod
    def get_codon_table(cls):

        return cls.STANDARD_CODON_TABLE


if __name__=='__main__':
    
    # Initialize variables
    dna1 = "\n AgGctgTtgC \t\n"
    dna2 = "\n ATGCaaa\n \t GAGacTGAgCC \n\t\n"
    dna3 = "GAC TTC CCA GAT TAC CAG GGC ATG"
    dna4 = "GCAATGCTTCAGGCC"
    dna5 = "GATCCTGGATGCTCAGGACGAACGCTGGCGGCGTGCTTAACACATGCAAGTCGAGCGGTAAGGCCCTTCGGGGTACACGAGCGGCGAACGGG" \
    "TGAGTAACACGTGGGTGATCTGGGGCCCCATCTA"
    # ORF in all reading frames
    dna6 = "CCCTATGAACCCATTGCTTAGGAGAACCGTATGATCCCTAGCTCATTAAGCGTAGAGTGAGGGTTCGAATGTGGAACTGATGCTTATCATTCCTCATCT"
    rna1 = "GCGAGGGUCZNLUGA"
    rna2 = "AAUUGCCACACCUUGGCGUGGGCAUUACGGGUUACG"
    rna3 = "GGC AUG CCG GCU GAC GGA ZAR GGG UUU UUU UCC UAA UGU UGC CUG"
    rna4 = "GCAAUGCUUCAGGCC"
    rna5 = ""
    dna_rna = "atg\nuc\t" # Raises a ValueError; U and T in sequence
    
    # Adjust values here
    query = dna6
    path = "Lab06.txt" # Default 'output.txt'
    
    # Instantiating Sequence class; requires 1 argument
    seq = Sequence(query)
    
    # Class methods
    print(f"\nSequence characteristics:\n")
    base_counts = seq.count_bases()
    for i in base_counts.keys():
        print(f"{i}\t{base_counts[i]}")
    
    gc_fraction = seq.fractionGC()
    print(f"\nGC fraction: {gc_fraction}\n")  
    
    print(f"Codons:")
    codons = seq.get_codons()
    for codon in codons:
        print(codon)
    
    print(f"\nSequence: {seq.sequence}")
    print(f"Translation: {seq.translate()}")
    print(f"Translation: {seq.translate(stop_at_stop=False)}\n")
    
    reverse_complement = seq.reverse_complement()
    
    print(f"Reverse complement: {reverse_complement}")
    print(f"Translation: {seq.translate(re)}")
    print(f"Translation: {seq.translate(stop_at_stop=False)}\n")

    print("Six reading frame translation: ")
    translated_reading_frames = seq.translated_reading_frames()
    for frame in translated_reading_frames:
        print(f"{frame}:\t{translated_reading_frames[frame]}")
        
    print("\nOpen reading frames: ")
    open_reading_frames = seq.find_orf()
    for key, val in open_reading_frames.items():
        print(f"{key}:\t{val}")
    
    # Testing...
    seq.sequence = "\t \n gaT\t \n ta c\ra\t\t\n"
    
    with pytest.raises(ValueError):
        seq.sequence = "AUT"

    assert seq.sequence == "GATTACA"
    assert seq.count_bases() == {
                                "A":3,
                                "T":2,
                                "G":1,
                                "C":1,
                                "U":0
                                }
    assert seq.fractionGC() == pytest.approx(2/7)
    assert seq.reverse_complement() == "TGTAATC"
    assert seq.get_codons() == ["GAU", "UAC"]
    assert seq.translate() == "DY"
    seq.sequence = "GGCAUGCCGGCUGACGGAzarGGGUUUUUUUCCUAAUGUUGCCUG"
    assert seq.translate() == "GMPADG?GFFS*"
    assert seq.translate(stop_at_stop=False) == "GMPADG?GFFS*CCL"
    assert seq.translated_reading_frames() == {
                                'F1': 'GMPADG?GFFS*CCL', 
                                'F2': 'ACRLT??GFFPNVA', 
                                'F3': 'HAG*R??VFFLMLP', 
                                'R1': 'LASFGFFP?SVCRLA', 
                                'R2': 'WLLLVFF??PSAGL', 
                                'R3': 'GFFWFFS??RLPAC'
                                }
    assert seq.find_orf() == {
                                'F1': 'MPADG?GFFS*', 
                                'F2': '', 
                                'F3': '', 
                                'R1': '', 
                                'R2': '', 
                                'R3': ''
                                }
    
    