def hydrophibicity(seq_str, window):
    protein_sequence = seq_str
    window_size = window
    i = 0
    j = window_size - 1
    sum_value = 0
    score_array = []
    length_of_sequence = len(protein_sequence)
    hydropathicity_values = {
        "A": 1.800,
        "R": -4.500,
        "N": -3.500,
        "D": -3.500,
        "C": 2.500,
        "Q": -3.500,
        "E": -3.500,
        "G": -0.400,
        "H": -3.200,
        "I": 4.500,
        "L": 3.800,
        "K": -3.900,
        "M": 1.900,
        "F": 2.800,
        "P": -1.600,
        "S": -0.800,
        "T": -0.700,
        "W": -0.900,
        "Y": -1.300,
        "V": 4.200
    }

    while i <= (length_of_sequence - window_size):
        j += 1
        # print(protein_sequence[i:j])

        for aa in protein_sequence[i:j]:
            sum_value += hydropathicity_values[aa]

        score_array.append(sum_value / window_size)

        sum_value = 0
        i += 1

    score_min = min(score_array)
    score_min_index = score_array.index(score_min)
    score_min_sequence = protein_sequence[score_min_index:score_min_index + window_size]

    score_max = max(score_array)
    score_max_index = score_array.index(score_max)
    score_max_sequence = protein_sequence[score_max_index:score_max_index + window_size]

    print("Min = ", min(score_array), "at position = ", score_min_index + 1, "with sequence = ", score_min_sequence)
    print("Max = ", max(score_array), "at position = ", score_max_index + 1, "with sequence = ", score_max_sequence)

sequence1 = """
MESGLLRPAPVSEVIVLHYNYTGKLRGARYQPGAGLRADAAVCLAVCAFIVLENLAVLLV
LGRHPRFHAPMFLLLGSLTLSDLLAGAAYATNILLSGPLTLRLSPALWFAREGGVFVALA
ASVLSLLAIALERHLTMARRGPAPAASRARTLAMAVAAWGLSLLLGLLPALGWNCLGRLE
ACSTVLPLYAKAYVLFCVLAFLGILAAICALYARIYCQVRANARRLRAGPGSRRATSSSR
SRHTPRSLALLRTLSVVLLAFVACWGPLFLLLLLDVACPARACPVLLQADPFLGLAMANS
LLNPIIYTFTNRDLRHALLRLLCCGRGPCNQDSSNSLQRSPSAVGPSGGGLRRCLPPTLD
RSSSPSEHSCPQRDGMDTSCSTGSPGAATANRTLVPDATD
"""


hydrophibicity(sequence1.replace('\n', ''), 9)

