import copy

AMINOACIDS = {
    "A": {"aa3": "ALA", "resname": "Alanine"},
    "C": {"aa3": "CYS"},
    "D": {"aa3": "ASP"},
    "E": {"aa3": "GLU"},
    "F": {"aa3": "PHE"},
    "G": {"aa3": "GLY"},
    "H": {"aa3": "HIS"},
    "I": {"aa3": "ILE"},
    "K": {"aa3": "LYS"},
    "L": {"aa3": "LEU"},
    "M": {"aa3": "MET"},
    "N": {"aa3": "ASN"},
    "P": {"aa3": "PRO"},
    "Q": {"aa3": "GLU"},
    "R": {"aa3": "ARG"},
    "S": {"aa3": "SER"},
    "T": {"aa3": "THR"},
    "V": {"aa3": "VAL"},
    "W": {"aa3": "TRP"},
    "Y": {"aa3": "TYR"},
}

AMINOACIDS_STR = "ACDEFGHIKLMNPQRSTVWY"

CYANO = {
    "target_loc": "C",
    "target_aas": "M"
}
CHYMO = {
    "target_loc": "C",
    "target_aas": "FWY"
}
TRYP = {
    "target_loc": "C",
    "target_aas": "RK"
}
NASP = {
    "target_loc": "N",
    "target_aas": "D"  # DE
}
CARBOXY = {
    "target_loc": "C-T",
    "target_aas": "_"
}
NTERMSEQ = {
    "target_loc": "N-T",
    "target_aas": "_"
}
SUBMAX = {
    "target_loc": "C",
    "target_aas": "R"
}
STAPHV8 = {
    "target_loc": "C",
    "target_aas": "E"  # DE
}
PEPSIN = {
    "target_loc": "N",
    "target_aas": "LFWY"
}
ENDOLYSC = {
    "target_loc": "C",
    "target_aas": "K"
}

SEQ_TYPES_DICT = {
    "CARBOXY": CARBOXY,
    "NTERMSEQ": NTERMSEQ,
    "CYANO": CYANO,
    "CHYMO": CHYMO,
    "PEPSIN": PEPSIN,
    "TRYP": TRYP,
    "SUBMAX": SUBMAX,
    "ENDOLYSC": ENDOLYSC,
    "NASP": NASP,
    "STAPHV8": STAPHV8,
}

def get_matching_indexes(s: str, toMatch: str, idx_offset: int = 0):
    tMLength = len(toMatch)
    matchIndexes = []
    match, i = 0, 0
    
    while str.find(s, toMatch, i) > -1:
        match = str.find(s, toMatch, i)
        matchIndexes.append(match + idx_offset)
        i = match + tMLength  # Next loop, start seaching from after this instance of toMatch in the string.

    return matchIndexes

def list_cleavage(seq: str, cleavage_type: dict, n_aa: int | None = None) -> list:
    if n_aa is not None and n_aa > len(seq):
        raise ValueError(f"The n_aa given from the config, {n_aa} cannot be larger than the sequence length, {len(seq)}")
    
    indices = []
    target_side = cleavage_type["target_loc"]
    for target_aa, in cleavage_type["target_aas"]:
        if target_side == "C-T":
            if n_aa == None: n_aa = 1
            return seq[-n_aa:]
            # indices.append(len(poly)-1)
        elif target_side == "N-T":
            if n_aa == None: n_aa = 1
            return seq[:n_aa]
        else:
            indices.extend(get_matching_indexes(seq, target_aa, idx_offset = int(target_side == "C")))

    indices.sort()
    # print(indices)
    seq_subs = [seq[i:j] for i, j in zip([0] + indices, indices + [None])]
    
    return seq_subs

def complement_aa_string(a:str) -> str:
    """
    Returns the complement of the string, treating the string as a set of characters 
    that is a subset of the universal set containing all possible 20 amino acids.
    """
    if a == "_":
        return ""

    return "".join(set(AMINOACIDS_STR) - set(a))

def interpret_aa_strings(a: str):
    """
    Returns the interpretation of a string representing possible amino acids, treating "_"
    as a wild card and "-" as a signal of a complement of what comes after.
    """
    if a == "_":
        return AMINOACIDS_STR

    if a.find("-") == -1:
        return a
    elif a.find("-") == 0:
        return complement_aa_string(a[1:])
    else:
        raise ValueError(f"Cannot interpret aa_string: {a}. '-' must come at the start of the string.")

def shorten_aa_strings(a: str):
    """
    Returns the shortened version of a string representing possible amino acids, where if the given 
    string is longer than 10 characters, the notation using "_" or "-" is used.
    """
    if len(a) < 1:
        return ""
    
    if a.find("_") > -1:
        if a.find("_") > 0:
            raise ValueError(f"Cannot have '_' other than at the first index of the string.")
        raise Warning("It looks like the string you are inputting is already shortened with '_'")
        
    elif a.find("-") > -1:
        if a.find("-") > 0:
            raise ValueError(f"Cannot have '-' other than at the first index of the string.")
        raise Warning("It looks like the string you are inputting is already shortened with '-'")
    
    if len(a) > 10:
        return "_" if set(a) == set(AMINOACIDS_STR) else "-" + complement_aa_string(a)

    return a

def intersect_aa_strings(a: str, b: str) -> str:
    """
    Returns the intersection of two strings, treating characters as elements in a set.
    Treats "_" as a wildcard character that can match any character in the other string.

    Parameters:
    a (str): The first string.
    b (str): The second string.

    Returns:
    str: A string containing the intersection of the two input strings.
    """
    a_expanded = interpret_aa_strings(a)
    b_expanded = interpret_aa_strings(b)
    post_operation = "".join(set(a_expanded) & set(b_expanded))
    return shorten_aa_strings(post_operation)

def difference_aa_strings(a: str, b: str):
    """
    Returns the difference of two strings, a - b, treating characters as elements in a set.
    Treats "_" as a wildcard character that can match any character in the other string.

    Parameters:
    a (str): The first string.
    b (str): The second string.

    Returns:
    str: A string containing the difference of the two input strings.
    """
    a_expanded = interpret_aa_strings(a)
    b_expanded = interpret_aa_strings(b)
    post_operation = "".join(set(a_expanded) - set(b_expanded))
    return shorten_aa_strings(post_operation)

def remove_duplicate_seq(seqs):
    # Remove duplicate sequences from new_possible_arrs.
    seqs_wo_duplicates = []
    for seq in seqs:
        if str(seq) not in [str(f_seq) for f_seq in seqs_wo_duplicates]:
            seqs_wo_duplicates.append(seq)

    return seqs_wo_duplicates

def count_aas_from_aa_info(aa_info, aas: str):
    sum = 0
    for aa in aas:
        if aa in "DENQWC":
            return "_"
        sum += aa_info[aa]

    return sum

def count_aas_from_seq(seq, aas: str):
    sum = 0
    for aa in seq:
        if set(interpret_aa_strings(aa)).issubset(set(aas)):
            sum += 1
            
    return sum

def aa_is_resolved(aa: str):
    return (str.isalpha(aa) and len(aa) < 2)

def seq_is_resolved(seq: list):
    return all(aa_is_resolved(aa) for aa in seq)

def num_resolved(seq: list):
    return sum(aa_is_resolved(aa) for aa in seq)

def count_placeable_in_seq(seq, s: str, unresolved: bool = False, return_idx: bool = False):
    sum = 0
    idx = []
    for i, aa in enumerate(seq):
        if aa_is_resolved(aa) and unresolved: continue
        if s in set(interpret_aa_strings(aa)):
            sum += 1
            idx.append(i)

    if return_idx:
        return sum, idx
    else:
        return sum

def get_aa_count_unresolved(seq, aa_count):
    aa_count_unresolved = copy.copy(aa_count)
    for aa in seq:
        if aa_is_resolved(aa):  # If resolved, add aa_count
            aa_count_unresolved[aa] += -1

    return aa_count_unresolved

