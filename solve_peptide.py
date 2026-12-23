import itertools
import random
import copy
from io import StringIO
from itertools import permutations

RESET = "\033[0m"
def tf(*args: int) -> str:
    return f"\033[{';'.join(map(str, args))}m"

def format_aa(aa: str):
    if aa_is_resolved(aa):
        return f"{tf(32)}{aa}{RESET}"
    elif "-" in aa:
        return f"{tf(31)}{aa}{RESET}"
    elif len(aa) > 1:
        return f"{tf(33)}{aa}{RESET}"
    return aa

def format_seq(seq: list):
    return [format_aa(aa) for aa in seq]

def format_seqs(seqs: list):
    return [format_seq(seq) for seq in seqs]

def print_seqs(seqs, color=True, base_indent = 0, one_line = False, indent=True, outer_brackets = True, outer_brackets_sep = False, end = "\n", return_str = False):
    # Construct elements.
    output = StringIO()
    seqs_formatted = format_seqs(seqs) if color == True else seqs
    base_prefix = "\t" * base_indent
    row_indent = "\t" if indent else ""
    
    print(f"{base_prefix}", end="", file=output)
    if outer_brackets: print(f"[", end="\n" if outer_brackets_sep else "", file=output)
    strings = [f"[{', '.join(seq)}]" for seq in seqs_formatted]
    if outer_brackets and outer_brackets_sep: print(f"{base_prefix}{row_indent}", end="", file=output)
    if one_line:
        print(f"{', '.join(strings)}", end="", file=output)
        if (outer_brackets_sep): print("", file=output)
    else:
        print(f", \n{base_prefix}{row_indent}".join(strings), end="", file=output)
        if (outer_brackets_sep): print("", file=output)
    if outer_brackets and outer_brackets_sep: print(f"{base_prefix}", end="", file=output)
    if outer_brackets:
        print(f"]", end=end, file=output)
    else:
        if not outer_brackets_sep: print("", end=end, file=output)

    result = output.getvalue()
    if return_str:
        return result

    print(result, end="")

def print_seq(seq, color = True, end = "\n", return_str = False):
    if return_str:
        return print_seqs([seq], color, 0, True, False, False, False, end=end, return_str=True)
    else:
        print_seqs([seq], color, 0, True, False, False, False, end=end, return_str=False)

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

def get_numerical_prefix(string: str, substring: str):
    idx = string.find(substring)
    if idx > 0:  # if the substring is found after the first index, look for a numerical prefix.
        if string[idx - 1].isnumeric():  # Check character immediately before. 
            pref = string[idx - 1]  # Get prefix and move backwards until hit non-numerical character or the beginning of string.
            i = idx - 2
            while (i > -1):
                if not string[i].isnumeric():
                    break
                pref = string[i] + pref
                i -= 1

            return int(pref)
        else:
            return 1  # If no prefix.

    elif idx == 0:  # If the substring is at the beginning of string, it does not have a numerical prefix. Hence, set to 1.
        return 1
    else:  # If substring not found in string, then set to 0
        return 0

def construct_aa_count_dict(ah: str, n: int, ah_ammonium: int, UV_trp: bool, ellman_cys: bool):
    # First of all, check if the letters in ah are valid amino acids
    for c in ah:
        if not c.isnumeric():
            if c not in AMINOACIDS_STR:
                raise ValueError(f"Unknown amino acid or letter specified in 'ah': {c}")
            if c in "NQ":
                raise ValueError(f"'ah' cannot contain N or Q since these amino acids are deaminated during acid hydrolysis.")
            if c in "WC":
                raise ValueError(f"'ah' cannot contain W or C since these amino acids are destroyed during acid hydrolysis.")

    aff = "DNEQWC"  # Amino acids affected by acid hydrolysis D, N, E, Q, W, C.
    unaff = complement_aa_string(aff)  # Amino acids unaffected by acid hydrolysis.

    aa_count = {}
    cumu_n = 0
    for aa in unaff:
        aa_count[aa] = get_numerical_prefix(ah, aa)
        cumu_n += get_numerical_prefix(ah, aa)

    # Deal with amino acids D, N, E, Q.
    ah_D = get_numerical_prefix(ah, "D")
    ah_E = get_numerical_prefix(ah, "E")
    cumu_n += ah_D
    cumu_n += ah_E
    if (ah_D + ah_E) < ah_ammonium:
        raise ValueError(f"ah_ammonium cannot be greater than the number of D and E in 'ah'.")

    aa_count["DENQ_comb"] = []
    for i in range(ah_ammonium + 1):  # Let i be the number of N and ah_ammonium - i be the number of Q.
        if i > ah_D or (ah_ammonium - i) > ah_E:
            continue           
        aa_count["DENQ_comb"].append({
            "D": ah_D - i,
            "E": ah_E - (ah_ammonium - i),
            "N": i,
            "Q": (ah_ammonium - i)
        })    

    # Assign W and C based on UV and Ellman's reagent information. Also try to estimate based on "n" and the number of aminoacids observed so far.
    # First check cumu_n. If it is greater than n, it is a problem. If equal, then both UV_trp and ellman_cys must be FALSE.
    # If one less than n, then only one of the two must be TRUE.
    if cumu_n > n:
        raise ValueError("The number of aminoacids in 'ah' exceeds n, the sequence length, even before taking into account " \
        "W and C that are destroyed in acid hydrolysis.")
    elif cumu_n == n:
        if UV_trp == True or ellman_cys == True:
            raise ValueError("The number of aminoacids in 'ah' equals n, but either UV_trp or ellman_cys is TRUE, " \
            "which would make the number of aminoacids exceed the sequence length.")
    elif cumu_n == n - 1:
        if (UV_trp + ellman_cys) > 1:
            raise ValueError("The number of aminoacids in 'ah' equals n - 1, but BOTH UV_trp AND ellman_cys are TRUE, " \
            "which would make the number of aminoacids exceed the sequence length.")

    if cumu_n < n:
        if (UV_trp + ellman_cys) < 1:
            raise ValueError("The number of aminoacids in 'ah' is less than n, but BOTH UV_trp AND ellman_cys are FALSE, " \
            "which would make the number of aminoacids less than the sequence length.")

    n_WC = n - cumu_n
    aa_count["WC_comb"] = []
    for i in range(n_WC + 1):  # Let i be the number of W and n_WC - i be the number of C
        if (i > 0 and UV_trp == False) or (n_WC - i and ellman_cys == False):
            continue
        aa_count["WC_comb"].append({
            "W": i,
            "C": n_WC - i
        })

    # Multiply the two combinations to create DENQWC_comb
    aa_count["DENQWC_comb"] = []
    for combination in itertools.product(aa_count["DENQ_comb"], aa_count["WC_comb"]):
        aa_count["DENQWC_comb"].append(combination[0] | combination[1])

    return aa_count

def construct_aa_count_comb(aa_count):
    aa_count_comb = []
    aff = "DNEQWC"  # Amino acids affected by acid hydrolysis D, N, E, Q, W, C.
    unaff = complement_aa_string(aff)  # Amino acids unaffected by acid hydrolysis.
    for combination in aa_count["DENQWC_comb"]:
        aa_count_comb.append({k: aa_count[k] for k in unaff} | combination)

    return aa_count_comb

def update_possible_arrs(possible_arrs: list, n: int, seq_entry: dict, aa_info: dict, verbose: bool = True):
    if seq_entry == None:
        return possible_arrs
        
    seq_type = seq_entry["seq_type"]

    # seq_entry with type CARBOXY and NTERMSEQ are treated differently since they contain a "amino_acids" key rather than cleavage.
    if seq_type in [CARBOXY, NTERMSEQ]:
        seq_aas = seq_entry["amino_acids"]
        if seq_aas == "" or seq_aas == "_":
            return possible_arrs

        if len(seq_aas) > n:
            raise ValueError("The sequence information from CARBOXY or NTERMSEQ is longer than the actual sequence length.")

        new_possible_arrs = copy.deepcopy(possible_arrs)
        if seq_type == CARBOXY:
            for new_possible_arr in new_possible_arrs:
                for i, aa in enumerate(seq_aas):
                    idx = n - len(seq_aas) + i
                    new_possible_arr[idx] = intersect_aa_strings(new_possible_arr[idx], aa) if intersect_aa_strings(new_possible_arr[idx], aa) != "" else new_possible_arrs.remove(new_possible_arr)
        elif seq_type == NTERMSEQ:
            for new_possible_arr in new_possible_arrs:
                for i, aa in enumerate(seq_aas):
                    new_possible_arr[i] = intersect_aa_strings(new_possible_arr[i], aa) if intersect_aa_strings(new_possible_arr[i], aa) != "" else new_possible_arrs.remove(new_possible_arr)

        return new_possible_arrs
    
    target_loc = seq_type["target_loc"]
    target_aas = seq_type["target_aas"]
    cleavage = seq_entry["cleavage"]

    # I want to brachout with all of the possible arrangements of the segments.
    # Then, further branching will occur based on the partial sequence information.
    new_possible_arrs = []
    for possible_arr in possible_arrs:
        if verbose: print("Considering sequence: ", print_seq(possible_arr, end="", return_str=True))
        possible_arr_branches = []

        arr_segs = [list(p) for p in permutations(cleavage)]
        # For each arr_seg, combine information with possible_arr and append it to possible_arr_branches.
        for arr_seg in arr_segs:
            if verbose: print("\tConsidering cleavage pattern: ", arr_seg)
            partial_placements_unresolved = []  # This is a list of lists of segments. dim1 = segment; dim2 = possible configurations of that segment.

            invalid_arr_seg = False
            # Here, we analyze each segment in arr_seg.
            for seg, (length, partial) in enumerate(arr_seg):
                # This is the possible placements of the partial sequence in this segment.
                partial_placements = [
                    ["_"] * i + list(partial) + ["_"] * (length - i - len(partial))
                    for i in range(length - len(partial) + 1)
                ] if len(partial) > 0 else [["_"] * length]
                if verbose:
                    if seg != len(arr_seg) - 1:
                        print("\t\tPossibile placements of the partial sequence: ", partial_placements)
                    else:
                        print("\t\tPossibile placements of the partial sequence: ", partial_placements, "× {'w/ terminal placement', 'w/o terminal placement'}")

                if target_loc == "C":
                    # If this is the not the last segment in arr_seg]; For each partial placements, try to replace last aa with target aa.
                    if seg != len(arr_seg) - 1:
                        for placement in partial_placements:
                            if len(placement) < 1: continue
                            if intersect_aa_strings(placement[-1], target_aas) != "":
                                placement[-1] = intersect_aa_strings(placement[-1], target_aas)
                            else:
                                if verbose: print(f"\t\t\t{tf(31)}Removing posibility, {placement}. Tried to place one of '{target_aas}' to the end of the segment, but found '{placement[-1]}'.{RESET}")
                                partial_placements.remove(placement)
            
                    else:
                        # If this is the last segment, we don't know if the last amino acid is target aa or not.
                        # Thus, we need to branch-out for each possible partial placement of the last segment.
                        # partial_placements already contains the possibilities if target aa is not placed, so just combine the possibilities if target aa is placed to it.
                        # We can use the same logic as above to place target aa at the end of the last segment if it is not placed.
                        partial_placements_w_M = copy.deepcopy(partial_placements)
                        for placement in partial_placements_w_M:
                            if len(placement) < 1: continue
                            if intersect_aa_strings(placement[-1], target_aas) != "":
                                placement[-1] = intersect_aa_strings(placement[-1], target_aas)
                            else:
                                if verbose: print(f"\t\t\t{tf(31)}Considered the placement of '{target_aas}' at the end of the segement but found 'but found '{placement[-1]}'. "
                                                  f"Removing posibility, {placement} with terminal placement.{RESET}")
                                partial_placements_w_M.remove(placement)
                        
                        partial_placements = partial_placements + partial_placements_w_M

                    for placement in partial_placements:  # We can rule out target_aas where cleavage did not happen.
                        if len(placement) < 1: continue
                        for i in range(len(placement) - 1):
                            if difference_aa_strings(placement[i], target_aas) != "":
                                placement[i] = difference_aa_strings(placement[i], target_aas)
                            else:
                                if verbose: print(f"\t\t\t{tf(31)}Removing posibility, {placement} due to contradiction to cleavage pattern.{RESET}")
                                partial_placements.remove(placement)
                                continue
                
                elif target_loc == "N":
                    if seg != 0:
                        for placement in partial_placements:
                            if len(placement) < 1: continue
                            if intersect_aa_strings(placement[0], target_aas) != "":
                                placement[0] = intersect_aa_strings(placement[0], target_aas)
                            else:
                                if verbose: print(f"\t\t\t{tf(31)}Removing posibility, {placement}. Tried to place one of '{target_aas}' to the start of the segment, but found '{placement[0]}.{RESET}")
                                partial_placements.remove(placement)
                    else:
                        partial_placements_w_M = copy.deepcopy(partial_placements)
                        for placement in partial_placements_w_M:
                            if len(placement) < 1: continue
                            if intersect_aa_strings(placement[0], target_aas) != "":
                                placement[0] = intersect_aa_strings(placement[0], target_aas)
                            else:
                                if verbose: print(f"\t\t\t{tf(31)}Removing posibility, {placement}. Tried to place one of '{target_aas}' to the start of the segment, but found '{placement[0]}.{RESET}")
                                partial_placements_w_M.remove(placement)
                        partial_placements = partial_placements + partial_placements_w_M

                    for placement in partial_placements:  # We can rule out target_aas where cleavage did not happen.
                        if len(placement) < 1: continue
                        for i in range(len(placement) - 1):
                            if difference_aa_strings(placement[i + 1], target_aas) != "":
                                placement[i + 1] = difference_aa_strings(placement[i + 1], target_aas)
                            else:
                                if verbose: print(f"\t\t\t{tf(31)}Removing posibility, {placement} due to contradiction to cleavage pattern.{RESET}")
                                partial_placements.remove(placement)
                                continue

                else:
                    raise ValueError(f"Unsuported cleavage_loc given: '{target_loc}'")

                # Remove duplicate placements in partial placements, possibly from considering w/ and w/o end-of-seg placement.
                partial_placements = remove_duplicate_seq(partial_placements)

                # If there are no valid possibilities in the partial_placements, then there is no point in looking
                # further into this possibility of arr_segs.
                if len(partial_placements) < 1:
                    invalid_arr_seg = True
                    if verbose: print(f"\t\t\t{tf(31)}No surviving possibilities. Hence, skipping to next arr_seg.{RESET}")
                    break
                partial_placements_unresolved.append(partial_placements)

            if invalid_arr_seg == True:
                if verbose: print(f"\t\t\t{tf(31)}Arr_seg is invalid. Skipping this cleavage pattern.{RESET}")
                continue
            # Here, resolve partial_placements_unresolved into a list of all possible combinations of partial placements -> possible_arr_branches.
            if verbose: print("\t\tPossible partial placements combined:", partial_placements_unresolved)
            
            for combination in itertools.product(*partial_placements_unresolved):
                possible_arr_branch = []
                for segment in combination:
                    possible_arr_branch.extend(segment)
                possible_arr_branches.append(possible_arr_branch)

            # Here, we intersect the possible_arr_branches with the possible_arr, removing any possible_arr_branches that create collisions.
            possible_arr_branches_intersected = []
            for possible_arr_branch in possible_arr_branches:
                if verbose: print(f"\t\tConsidering the combination: ", print_seq(possible_arr_branch, end="", return_str=True))
                possible_arr_branch = [intersect_aa_strings(a, b) for a, b in zip(possible_arr_branch, possible_arr)]
                if "" not in possible_arr_branch:  # If there is an impossible placement, remove it from possible_arr_branches.
                    if verbose: print(f"\t\t\t{tf(32)}Successful merge.{RESET} After merge: ", print_seq(possible_arr_branch, end="", return_str=True))
                    possible_arr_branches_intersected.append(possible_arr_branch)
                else:
                    if verbose: print(f"\t\t\t{tf(31)}Eliminating the combination, due to collision.{RESET} After merge: ", print_seq(possible_arr_branch, end="", return_str=True))
            possible_arr_branches = possible_arr_branches_intersected

            # Remove any sequences that do not have the correct number of "target_aa"s.
            if intersect_aa_strings(target_aas, "DENQWC") == "":  # If target_aas does not contain DENQWC, do a simple test.
                possible_arr_branches = [arr for arr in possible_arr_branches if count_aas_from_seq(arr, target_aas) == count_aas_from_aa_info(aa_info, target_aas)]
            elif set(target_aas) == set("DE"):
                possible_arr_branches = [arr for arr in possible_arr_branches if count_aas_from_seq(arr, "DE") == max([possibility["D"] + possibility["E"] for possibility in aa_info["DENQWC_comb"]])]  # Maximum possible D + E in sequence.
            elif "W" in set(target_aas):
                diff_W = difference_aa_strings(target_aas, "W")
                if intersect_aa_strings(diff_W, "DENQWC") == "":  # If W is the only problematic aa
                    max_W = max([possibility["W"] for possibility in aa_info["DENQWC_comb"]])
                    possible_arr_branches = [arr for arr in possible_arr_branches if count_aas_from_seq(arr, target_aas) <= count_aas_from_aa_info(aa_info, diff_W) + max_W]

            else:
                possible_arr_branches = [arr for arr in possible_arr_branches if count_aas_from_seq(arr, "D") <= max([possibility["D"] for possibility in aa_info["DENQWC_comb"]])]  # Maximum possible D in sequence.
                possible_arr_branches = [arr for arr in possible_arr_branches if count_aas_from_seq(arr, "E") <= max([possibility["E"] for possibility in aa_info["DENQWC_comb"]])]  # Maximum possible E in sequence.

        # Remove duplicate sequences in the branches.
        possible_arr_branches = remove_duplicate_seq(possible_arr_branches)
        if verbose: print("Branches for this sequence: ", print_seq(possible_arr, end="", return_str=True), " --> ")
        if verbose: print_seqs(possible_arr_branches, True, 1, False, False, True, False)
        new_possible_arrs.extend(possible_arr_branches)

    # Remove duplicate sequences from new_possible_arrs.
    final_possible_arrs = remove_duplicate_seq(new_possible_arrs)

    return copy.deepcopy(final_possible_arrs)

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

def resolve_possible_arrs_with_aa_info(possible_arrs: list, n: int, aa_info: dict, verbose: bool = True):
    possible_arrs_finalized = []
    aa_count_comb = construct_aa_count_comb(aa_info)

    for possible_arr in possible_arrs:
        for aa_count in copy.copy(aa_count_comb):
            possible_arr_copy = copy.copy(possible_arr)
            num_resolved_before, num_resolved_after = num_resolved(possible_arr_copy), num_resolved(possible_arr_copy) + 1
            invalid = False

            # Iterate until no more animo acids are resolved.
            while num_resolved_before < num_resolved_after:
                num_resolved_before = num_resolved(possible_arr_copy)
                if verbose: print("Considering sequence: ", print_seq(possible_arr_copy, end="", return_str=True), "with counts:", aa_count)
                invalid = False
                for aa in AMINOACIDS_STR:
                    if count_placeable_in_seq(possible_arr_copy, aa) < aa_count[aa]:
                        invalid = True
                        if verbose: print(f"\tUnable to place amino acid {aa}. Eliminating this possibility.")
                if invalid:
                    break

                # Look at the count of unresolved aa.
                aa_count_unresolved = get_aa_count_unresolved(possible_arr_copy, aa_count)
                
                # Count the number of amino acids, make sure positive numbers.
                if not all(aa_count_unresolved[aa] > -1 for aa in AMINOACIDS_STR):
                    invalid = True
                    if verbose: print(f"\tInvalid amino acid count for {aa}. Eliminating this possibility.")
                if invalid:
                    break

                # Eliminate possibilities based on aminoacids currently on hold.
                aas_elim = "".join([k for k in AMINOACIDS_STR if aa_count_unresolved[k] < 1])
                if verbose: print(f"\tAmino acids to eliminate according to amino acid counts: {tf(31)}{aas_elim}{RESET}")
                for i, aa in enumerate(possible_arr_copy):
                    if not aa_is_resolved(aa):
                        possible_arr_copy[i] = difference_aa_strings(possible_arr_copy[i], aas_elim)
                if verbose: print("\tAfter elim: ", print_seq(possible_arr_copy, end="", return_str=True))

                # If count_placeable_in_seq is 1, the place it there.
                aa_count_unresolved = get_aa_count_unresolved(possible_arr_copy, aa_count)

                # Count the number of amino acids, make sure positive numbers.
                if not all(aa_count_unresolved[aa] > -1 for aa in AMINOACIDS_STR):
                    invalid = True
                if invalid:
                    if verbose: print("\tInvalid aa count. skipping.")
                    break
                
                for aa in AMINOACIDS_STR:
                    c, idx = count_placeable_in_seq(possible_arr_copy, aa, True, True)
                    if c == 1:
                        possible_arr_copy[idx[0]] = aa

                num_resolved_after = num_resolved(possible_arr_copy)

            if invalid: continue
            possible_arrs_finalized.append(possible_arr_copy)

    possible_arrs_finalized = remove_duplicate_seq(possible_arrs_finalized)
    return possible_arrs_finalized

def print_header_for_seq(seq_type_str: str):
    print(f"{tf(1, 4)}---Applying {seq_type_str} information---{RESET}")

def print_footer_for_seq(seq_type_str: str, possible_arrs: list):
    print(f"possible_arrs after {seq_type_str}: ", end="")
    print(print_seqs(possible_arrs, end="", return_str=True))
    print()

def solve_possible_arrs(n: int, seq_info: dict, aa_info: dict, least_branches = False, verbose: bool = True):
    possible_arrs = [["_" for i in range(n)]]
    seq_type_strs = [seq_type_str for seq_type_str in list(SEQ_TYPES_DICT.keys()) if seq_info.get(seq_type_str) is not None]
    if least_branches:
        if "CARBOXY" in seq_type_strs:
            if verbose: print_header_for_seq("CARBOXY")
            possible_arrs = update_possible_arrs(possible_arrs, n, seq_info.get("CARBOXY"), aa_info, verbose=verbose)
            if verbose: print_footer_for_seq("CARBOXY", possible_arrs)
            seq_type_strs.remove("CARBOXY")
        if "NTERMSEQ" in seq_type_strs:
            if verbose: print_header_for_seq("NTERMSEQ")
            possible_arrs = update_possible_arrs(possible_arrs, n, seq_info.get("NTERMSEQ"), aa_info, verbose=verbose)
            if verbose: print_footer_for_seq("NTERMSEQ", possible_arrs)
            seq_type_strs.remove("NTERMSEQ")
        while len(seq_type_strs) > 0:
            # Find the sequencing method that produces the least branches
            n_branches = []
            for seq_type_str in seq_type_strs:
                n_branch = len(update_possible_arrs(possible_arrs, n, seq_info.get(seq_type_str), aa_info, verbose=False))
                n_branches.append(n_branch)

            seq_type_str_min = seq_type_strs[n_branches.index(min(n_branches))]
            if verbose: print_header_for_seq(seq_type_str_min)
            possible_arrs = update_possible_arrs(possible_arrs, n, seq_info.get(seq_type_str_min), aa_info, verbose=verbose)
            if verbose: print_footer_for_seq(seq_type_str_min, possible_arrs)
            seq_type_strs.remove(seq_type_str_min)
    else:
        for seq_type_str in seq_type_strs:
            if verbose and seq_info.get(seq_type_str) == None: print(f"{tf(1)}{seq_type_str} information not given.{RESET}"); continue
            if verbose: print_header_for_seq(seq_type_str)
            possible_arrs = update_possible_arrs(possible_arrs, n, seq_info.get(seq_type_str), aa_info, verbose=verbose)
            if verbose: print_footer_for_seq(seq_type_str, possible_arrs)

    if verbose: print(f"{tf(1, 4)}---Resolving with amino acid count information---{RESET}")
    possible_arrs = resolve_possible_arrs_with_aa_info(possible_arrs, n, aa_info, verbose=verbose)
    if verbose: print(f"possible_arrs after aa_info: ", end="")
    if verbose: print(print_seqs(possible_arrs, end="", return_str=True))
    return possible_arrs

