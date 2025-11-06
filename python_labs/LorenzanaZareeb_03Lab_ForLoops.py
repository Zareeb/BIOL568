# Name: Zareeb Lorenzana
# GitHub: Zareeb
# Date: 11/05/2025
# Description: Python lab 3 for loops

import random as r


def base_count(sequence: str, G_count=0, C_count=0, A_count=0, T_count=0) -> str:
    """Takes in one parameter of string type, cleans sequence as needed, then counts the individual bases as well as calculates GC content"""
   
    # Cleans sequence
    cleaned_sequence = sequence_cleaner(sequence)
    sequence_length = len(cleaned_sequence)

    for base in cleaned_sequence:
        if base == "G":
            G_count += 1
        elif base == "C":
            C_count += 1
        elif base == "A":
            A_count += 1
        elif base == "T":
            T_count += 1

    # Calculates GC content
    GC_content = (G_count + C_count) / sequence_length * 100

    return f"A\t{A_count}\nT\t{T_count}\nG\t{G_count}\nC\t{C_count}\nGC%\t{GC_content}%\nLength\t{sequence_length}"

def sequence_cleaner(sequence: str) -> str:
    """Cleans the sequence and removes non-standard nucleic acid characters by checking against a list of bases then appending the base to a new string."""

    sequence = sequence.upper()
    cleaned_sequence = ""
    for i in sequence:
        if i in "ATGC":
            cleaned_sequence += i

    return cleaned_sequence

def name_randomizer(n: list) -> list:
    """Uses random.shuffle to shuffle names then appends 10 random names to a new list"""
    
    a = []
    # Preserves original list
    shuffled_names = n.copy()
    r.shuffle(shuffled_names)

    for i in range(10):
        # Generates a random number between 0 and n-1 which corrects for zero-based indexing.
        a.append(shuffled_names[r.randint(0, len(shuffled_names) - 1)])

    return a

def print_to_file(file_name, data): 
    """Prints to file. Uses duck typing separate f-string return statement from iterables"""
    try:
        with open(file_name, 'a') as f:
            f.write(data + '\n')
    
    except TypeError:
        with open(file_name, 'a') as f:
            for i in data:
                f.write(i + '\n')

def read_from_file(file_name):
    """Reads from file. Catches exception if file does not exist"""
    try:
        with open(file_name, 'r') as file:
            print(file.read())
    
    except FileNotFoundError:
        print(f"File not found.")


if __name__ == "__main__":
    nasty_dna = "\n AgGctgTtgC \t\n"

    test_dna = "GATCCTGGCTCAGGACGAACGCTGGCGGCGTGCTTAACACATGCAAGTCGAGCGGTAAGGCCCTTCGGGGTACACGAGCGGCGAACGGGTGAGTAACACG" \
               "TGGGTGATCTGGGGCCCCATCTA"

    names = ["Spock", "Gandalf", "Worf", "Doc Brown", "Alan Grant",
             "Captain Kirk", "Khan", "Glorfindel", 'Tara', 'Merkel',
             'Bob', 'Dwight', 'Chrysanthemum', 'Tiny Tim', 'Boba Fett',
             'Lando', 'Sgt. Rock', 'Beyonce']
    
    print("="*100)

    print(base_count(nasty_dna))
    print(base_count(test_dna))

    random_names = name_randomizer(names)
    
    print("Unshuffled names:")
    for i in names:
        print(i)

    print("Shuffled names:")
    for i in random_names:
        print(i)
    
    print("="*100)
    
    path_to_file = "LorenzanaZareeb03Lab.txt"
    print("\n\nWriting data to file...")
    print_to_file(path_to_file, base_count(test_dna))
    print_to_file(path_to_file, names)
    print_to_file(path_to_file, random_names)
    print("Writing done.\n\n")
    read_from_file(path_to_file)
