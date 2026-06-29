import itertools
iupac_codes = {
    'R': ['A', 'G'],
    'Y': ['C', 'T'],
    'S': ['G', 'C'],
    'W': ['A', 'T'],
    'K': ['G', 'T'],
    'M': ['A', 'C'],
    'B': ['C', 'G', 'T'],
    'D': ['A', 'G', 'T'],
    'H': ['A', 'C', 'T'],
    'V': ['A', 'C', 'G'],
    'N': ['A', 'T', 'G', 'C']
}
def expand_iupac(dna):
    '''Make a list of all possible sequences from one with degenerate nucleotides'''
    options = [iupac_codes.get(base, [base]) for base in str(dna)]
    all_combinations = list(itertools.product(*options))
    return ["".join(variant) for variant in all_combinations]