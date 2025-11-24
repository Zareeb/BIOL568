# Name: Zareeb Lorenzana
# GitHub: Zareeb
# Date: 11/20/2025
# Description: Python lab 5 Functions

import re


class Sequence:
    def __init__(self, sequence, file_name:  str = "output.txt"):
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
        pattern = "[ATGC]+"
        validate_sequence = sequence.strip().upper().replace("U", "T")
        
        if not re.fullmatch(pattern, validate_sequence):
            raise ValueError(f"Invalid entry.")
        
        self._sequence = validate_sequence

    def fractionGC(self) -> float:
        """Takes in a string parameter. Calls count_DNA_bases to count bases and calculates the ratio of G and C bases by dividing total count by sequence length.

        Returns:
            float: GC content
        """
        a_count, t_count, g_count, c_count = self.count_DNA_bases()
        
        # Calculates GC content
        if self.length == 0:
            return 0.0
        else:
            gc_content = (g_count + c_count) / self.length

        return gc_content

    def count_DNA_bases(self):
        """Use string methods, which operate without Python overhead cost, to count individual bases.

        Returns:
            tuple: Tuple of bases a, t, g, and c
        """
        
        a = self.sequence.count("A")
        t = self.sequence.count("T")
        g = self.sequence.count("G")
        c = self.sequence.count("C")
        
        return a,t,g,c
    
    def codon_list(self, size):
        """Iterates through a valid sequence and returns a list of codons of n lengths"""
        codons = []
        for i in range(0, len(self.sequence) - len(self.sequence) % size, size):
            if len(self.sequence[i:i+size]) >= size:
                codons.append(self.sequence[i:i+size])

        return codons
    
    def print_to_file(self, data):
        """Checks data type and writes sequence analysis results to file and outputs results to console.

        Args:
            data (float): writes and prints GC output value
            data (tuple): expected to contain counts for bases A, T, G, and C (in that order).
            data (list): writes and prints a list of codons of size n

        Raises:
            TypeError: raises type error if data is currently unsupported
        """
        with open(self.file_name, 'a') as f:
            
            if isinstance(data, tuple):
                pattern  = "ATGC"
                for i in range(0, 4):
                    f.write(f"{pattern[i]}\t{data[i]}\n")
                    print(f"{pattern[i]}\t{data[i]}")
                    
            elif isinstance(data, (float, list)):
                f.write(f"{data}\n")
                print(f"{data}")
                
            else:
                raise TypeError(f"Currently unsupported data type.")


if __name__ == "__main__":
    # Initialize variables
    nasty_dna = "\n AgGctgTtgC \t\n"
    test_seq1 = "GACCTTTAC"
    test_seq2 = "GATCCTGGCTCAGGACGAACGCTGGCGGCGTGCTTAACACATGCAAGTCGAGCGGTAAGGCCCTTCGGGGTACACGAGCGGCGAACGGG" \
    "TGAGTAACACGTGGGTGATCTGGGGCCCCATCTA"
    
    # Initialize arguments
    query = test_seq2
    path = "Lab05.txt"
    size = 3
    
    # Instantiating
    seq = Sequence(query, path)
    
    # Part 1
    print(f"-"*20,"Part 1", "-"*20)
    seq.print_to_file(seq.fractionGC())
    
    # Part 2
    print(f"-"*20,"Part 2", "-"*20)
    seq.print_to_file(seq.count_DNA_bases())
    
    # Part 3
    print(f"-"*20,"Part 3", "-"*20)
    seq.print_to_file(seq.codon_list(size))
    
    # Testing properties
    seq.sequence = test_seq1 # Tests sequence setter, which runs sequence analysis on new sequence
    seq.file_name = "Test.txt" # Tests file_name setter, should output analysis results to a new file
    seq.print_to_file(seq.fractionGC())
    seq.print_to_file(seq.count_DNA_bases())
    seq.print_to_file(seq.codon_list(size))