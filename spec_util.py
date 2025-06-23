carbon_counts = {
    'A': 3,  # Ala
    'R': 6,  # Arg
    'N': 4,  # Asn
    'D': 4,  # Asp
    'C': 3,  # Cys
    'E': 5,  # Glu
    'Q': 5,  # Gln
    'G': 2,  # Gly
    'H': 6,  # His
    'I': 6,  # Ile
    'L': 6,  # Leu
    'K': 6,  # Lys
    'M': 5,  # Met
    'F': 9,  # Phe
    'P': 5,  # Pro
    'S': 3,  # Ser
    'T': 4,  # Thr
    'W': 11,  # Trp
    'Y': 9,  # Tyr
    'V': 5,  # Val
    'X': 6,
}


def count_carbons(sequence: str) -> int:
    total_carbons = 0
    for aa in sequence.upper():
        if aa in carbon_counts:
            total_carbons += carbon_counts[aa]
        else:
            raise ValueError(f"Unknown amino acid: {aa}")
    return total_carbons
