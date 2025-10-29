# Name: Zareeb Lorenzana
# Github: Zareeb
# Date: 10/29/2025
# Description: Python lab 2 conditionals

#== PART 1 ==
def conditionals(x, y) -> str:
    """Returns a comparison between x and y"""
    return f"x > y" if x > y else ("y > x" if y > x else "x = y")
    

#== PART 2 ==
def seq_length(seq: str) -> int:
    """Compares if sequence > 0. Returns full sequence and length"""
    return f"sequence: {seq}\nlength:{len(seq)}" if len(seq) > 0 else "Too short"
    

#== PART 3 ==
def seq_match(seq1: str) -> str:
    """Compares a query sequence to a subject sequence and checks if both are match."""
    if seq1.upper() == "GAATC" or seq1.upper() == "CTTAAG":
        return f"Match found"
    else:
        return f"Match not found"
    

#== PART 4 ==
def simple_mrna(mrna_seq: str, match: str) -> str:
    """Compares first 3 elements of the string to a start codon, AUG."""
    if mrna_seq[0:3].upper() == match.upper():
        return f"Protein sequence found for {mrna_seq}"

    else:
        return f"Protein sequence not found"


print("Part 1:")
num1 = 0
num2 = 1
print(conditionals(num1, num2))

print("Part 2:")
sequence ="GATTACA"
print(seq_length(sequence))

print("Part 3:")
seq1 = "ACACACAC"
print(seq_match(seq1))

print("Part 4:")
mrna_sequence = "AUGUUACGCGUAAUAUGCUUAUCUAGCUCAUGCGGGUCGACGUU"
match = "AUG"
print(simple_mrna(mrna_sequence, match))

