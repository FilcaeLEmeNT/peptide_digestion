import itertools

import amino_acid_logic as aa_logic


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
            if c not in aa_logic.AMINOACIDS_STR:
                raise ValueError(f"Unknown amino acid or letter specified in 'ah': {c}")
            if c in "NQ":
                raise ValueError(f"'ah' cannot contain N or Q since these amino acids are deaminated during acid hydrolysis.")
            if c in "WC":
                raise ValueError(f"'ah' cannot contain W or C since these amino acids are destroyed during acid hydrolysis.")

    aff = "DNEQWC"  # Amino acids affected by acid hydrolysis D, N, E, Q, W, C.
    unaff = aa_logic.complement_aa_string(aff)  # Amino acids unaffected by acid hydrolysis.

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
    unaff = aa_logic.complement_aa_string(aff)  # Amino acids unaffected by acid hydrolysis.
    for combination in aa_count["DENQWC_comb"]:
        aa_count_comb.append({k: aa_count[k] for k in unaff} | combination)

    return aa_count_comb