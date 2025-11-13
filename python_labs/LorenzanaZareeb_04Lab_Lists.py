# Name: Zareeb Lorenzana
# GitHub: Zareeb
# Date: 11/12/2025
# Description: Python lab 4 - Lists

import random as r

def codon_parser(sequence: str, length: int) -> list:
    """Iterates through a valid sequence and returns a list of codons of n lengths"""
    codons = []
    for i in range(0, len(sequence) - len(sequence) % length, length):
        if len(sequence[i:i+length]) >= length:
            codons.append(sequence[i:i+length])

    return codons


def randomizer(names: list, path: str):
    """Shuffles names on the list n times and prints to file shuffled names separated by a comma"""
    with open(path, 'a') as f:
        for i in range(20):
            j = 0
            r.shuffle(names)
            while j < len(names) - 1:
                f.write(f"{names[j]}, ")
                j += 1
            f.write(f"{names[j]}\n")


def sequence_info(sequences: list, path: str):
    # Count all bases
    for sequence in sequences:
        sequence = sequence.strip().upper().replace("U","T")
        a_count = sequence.count("A")
        t_count = sequence.count("T")
        g_count = sequence.count("G")
        c_count = sequence.count("C")
        gc_count = (g_count + c_count)/len(sequence)*100

        with open(path, 'a') as f:
            f.write(f"Sequence = \"{sequence}\"\t{gc_count}%\n")
            f.write(f"A\t{a_count}\n")
            f.write(f"T\t{t_count}\n")
            f.write(f"G\t{g_count}\n")
            f.write(f"C\t{c_count}\n")


if __name__ =="__main__":
    print("\n########## PART 1 ##########\n")
    
    sequence = "AUGGGAAGAC"

    print(codon_parser(sequence, 3))
    print(codon_parser(sequence, 4))
    print(codon_parser(sequence, 5))
    print(codon_parser(sequence, 6))
    print(codon_parser(sequence, 7))
    
    students=['Jane', 'Klaus','Julia','Moon Unit', 'Frantz', 'Seamus']
    students_path = 'select_students.txt'
    randomizer(students, students_path)

    list_of_sequences = ["AAUGGAGACU","AGCGCCCC","GCUAAAAAAU"]
    sequence_info_path = 'gc_output.txt'
    sequence_info(list_of_sequences, sequence_info_path)