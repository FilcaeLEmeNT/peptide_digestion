import copy
import itertools
from itertools import permutations

import amino_acid_logic as aa_logic 
from acid_hydrolysis import construct_aa_count_comb
from print_helper import print_seq, print_seqs, print_header_for_seq, print_footer_for_seq, tf, RESET

def update_possible_arrs(possible_arrs: list, n: int, seq_entry: dict, aa_info: dict, verbose: bool = True):
    if seq_entry == None:
        return possible_arrs
        
    seq_type = seq_entry["seq_type"]

    # seq_entry with type CARBOXY and NTERMSEQ are treated differently since they contain a "amino_acids" key rather than cleavage.
    if seq_type in [aa_logic.CARBOXY, aa_logic.NTERMSEQ]:
        seq_aas = seq_entry["amino_acids"]
        if seq_aas == "" or seq_aas == "_":
            return possible_arrs

        if len(seq_aas) > n:
            raise ValueError("The sequence information from CARBOXY or NTERMSEQ is longer than the actual sequence length.")

        new_possible_arrs = copy.deepcopy(possible_arrs)
        if seq_type == aa_logic.CARBOXY:
            for new_possible_arr in new_possible_arrs:
                for i, aa in enumerate(seq_aas):
                    idx = n - len(seq_aas) + i
                    new_possible_arr[idx] = aa_logic.intersect_aa_strings(new_possible_arr[idx], aa) if aa_logic.intersect_aa_strings(new_possible_arr[idx], aa) != "" else new_possible_arrs.remove(new_possible_arr)
        elif seq_type == aa_logic.NTERMSEQ:
            for new_possible_arr in new_possible_arrs:
                for i, aa in enumerate(seq_aas):
                    new_possible_arr[i] = aa_logic.intersect_aa_strings(new_possible_arr[i], aa) if aa_logic.intersect_aa_strings(new_possible_arr[i], aa) != "" else new_possible_arrs.remove(new_possible_arr)

        return new_possible_arrs
    
    target_loc = seq_type["target_loc"]
    target_aas = seq_type["target_aas"]
    cleavage = seq_entry["cleavage"]

    # Ensure n matches the cleavage lengths and if not, give a warning.
    cl_len_sum = sum([cl[0] for cl in cleavage])
    if not cl_len_sum == n:
        print(f"{tf(31)}WARNING: The sum of cleavage lengths, {cl_len_sum} does not match the given 'n' value, {n}.{RESET}")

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
            left_idx = 0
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

                # Merge placements in partial placement with the possible_arr segment first before considering cleavage info.
                partial_placements_intersected = []
                for placement in partial_placements:
                    if verbose: print(f"\t\tMerging the partial sequence segment: ", print_seq(placement, end="", return_str=True))
                    placement = [aa_logic.intersect_aa_strings(a, b) for a, b in zip(placement, possible_arr[left_idx:left_idx + length])]
                    if "" not in placement:  # If there is an impossible placement, remove it from possible_arr_branches.
                        if verbose: print(f"\t\t\t{tf(32)}Successful merge.{RESET} After merge: ", print_seq(placement, end="", return_str=True))
                        partial_placements_intersected.append(placement)
                    else:
                        if verbose: print(f"\t\t\t{tf(31)}Eliminating the placement, due to collision.{RESET} After merge: ", print_seq(placement, end="", return_str=True))
                partial_placements = partial_placements_intersected

                if target_loc == "C":
                    # If this is the not the last segment in arr_seg]; For each partial placements, try to replace last aa with target aa.
                    if seg != len(arr_seg) - 1:
                        for placement in partial_placements:
                            if len(placement) < 1: continue
                            if aa_logic.intersect_aa_strings(placement[-1], target_aas) != "":
                                placement[-1] = aa_logic.intersect_aa_strings(placement[-1], target_aas)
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
                            if aa_logic.intersect_aa_strings(placement[-1], target_aas) != "":
                                placement[-1] = aa_logic.intersect_aa_strings(placement[-1], target_aas)
                            else:
                                if verbose: print(f"\t\t\t{tf(31)}Considered the placement of '{target_aas}' at the end of the segement but found 'but found '{placement[-1]}'. "
                                                  f"Removing posibility, {placement} with terminal placement.{RESET}")
                                partial_placements_w_M.remove(placement)
                        
                        partial_placements = partial_placements + partial_placements_w_M

                    for placement in partial_placements:  # We can rule out target_aas where cleavage did not happen.
                        if len(placement) < 1: continue
                        for i in range(len(placement) - 1):
                            if aa_logic.difference_aa_strings(placement[i], target_aas) != "":
                                placement[i] = aa_logic.difference_aa_strings(placement[i], target_aas)
                            else:
                                if verbose: print(f"\t\t\t{tf(31)}Removing posibility, {placement} due to contradiction to cleavage pattern.{RESET}")
                                partial_placements.remove(placement)
                                break
                
                elif target_loc == "N":
                    if seg != 0:
                        for placement in partial_placements:
                            if len(placement) < 1: continue
                            if aa_logic.intersect_aa_strings(placement[0], target_aas) != "":
                                placement[0] = aa_logic.intersect_aa_strings(placement[0], target_aas)
                            else:
                                if verbose: print(f"\t\t\t{tf(31)}Removing posibility, {placement}. Tried to place one of '{target_aas}' to the start of the segment, but found '{placement[0]}.{RESET}")
                                partial_placements.remove(placement)
                    else:
                        partial_placements_w_M = copy.deepcopy(partial_placements)
                        for placement in partial_placements_w_M:
                            if len(placement) < 1: continue
                            if aa_logic.intersect_aa_strings(placement[0], target_aas) != "":
                                placement[0] = aa_logic.intersect_aa_strings(placement[0], target_aas)
                            else:
                                if verbose: print(f"\t\t\t{tf(31)}Removing posibility, {placement}. Tried to place one of '{target_aas}' to the start of the segment, but found '{placement[0]}.{RESET}")
                                partial_placements_w_M.remove(placement)
                        partial_placements = partial_placements + partial_placements_w_M

                    for placement in partial_placements:  # We can rule out target_aas where cleavage did not happen.
                        if len(placement) < 1: continue
                        for i in range(len(placement) - 1):
                            if aa_logic.difference_aa_strings(placement[i + 1], target_aas) != "":
                                placement[i + 1] = aa_logic.difference_aa_strings(placement[i + 1], target_aas)
                            else:
                                if verbose: print(f"\t\t\t{tf(31)}Removing posibility, {placement} due to contradiction to cleavage pattern.{RESET}")
                                partial_placements.remove(placement)
                                break

                else:
                    raise ValueError(f"Unsuported cleavage_loc given: '{target_loc}'")

                # Remove duplicate placements in partial placements, possibly from considering w/ and w/o end-of-seg placement.
                partial_placements = aa_logic.remove_duplicate_seq(partial_placements)

                # If there are no valid possibilities in the partial_placements, then there is no point in looking
                # further into this possibility of arr_segs.
                if len(partial_placements) < 1:
                    invalid_arr_seg = True
                    if verbose: print(f"\t\t\t{tf(31)}No surviving possibilities. Hence, skipping to next arr_seg.{RESET}")
                    break
                partial_placements_unresolved.append(partial_placements)

                left_idx += length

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
            # possible_arr_branches_intersected = []
            # for possible_arr_branch in possible_arr_branches:
            #     if verbose: print(f"\t\tConsidering the combination: ", print_seq(possible_arr_branch, end="", return_str=True))
            #     possible_arr_branch = [intersect_aa_strings(a, b) for a, b in zip(possible_arr_branch, possible_arr)]
            #     if "" not in possible_arr_branch:  # If there is an impossible placement, remove it from possible_arr_branches.
            #         if verbose: print(f"\t\t\t{tf(32)}Successful merge.{RESET} After merge: ", print_seq(possible_arr_branch, end="", return_str=True))
            #         possible_arr_branches_intersected.append(possible_arr_branch)
            #     else:
            #         if verbose: print(f"\t\t\t{tf(31)}Eliminating the combination, due to collision.{RESET} After merge: ", print_seq(possible_arr_branch, end="", return_str=True))
            # possible_arr_branches = possible_arr_branches_intersected

            # Remove any sequences that do not have the correct number of "target_aa"s.
            if aa_logic.intersect_aa_strings(target_aas, "DENQWC") == "":  # If target_aas does not contain DENQWC, do a simple test.
                possible_arr_branches = [arr for arr in possible_arr_branches if aa_logic.count_aas_from_seq(arr, target_aas) == aa_logic.count_aas_from_aa_info(aa_info, target_aas)]
            elif set(target_aas) == set("DE"):
                possible_arr_branches = [arr for arr in possible_arr_branches if aa_logic.count_aas_from_seq(arr, "DE") == max([possibility["D"] + possibility["E"] for possibility in aa_info["DENQWC_comb"]])]  # Maximum possible D + E in sequence.
            elif "W" in set(target_aas):
                diff_W = aa_logic.difference_aa_strings(target_aas, "W")
                if aa_logic.intersect_aa_strings(diff_W, "DENQWC") == "":  # If W is the only problematic aa
                    max_W = max([possibility["W"] for possibility in aa_info["DENQWC_comb"]])
                    possible_arr_branches = [arr for arr in possible_arr_branches if aa_logic.count_aas_from_seq(arr, target_aas) <= aa_logic.count_aas_from_aa_info(aa_info, diff_W) + max_W]

            else:
                possible_arr_branches = [arr for arr in possible_arr_branches if aa_logic.count_aas_from_seq(arr, "D") <= max([possibility["D"] for possibility in aa_info["DENQWC_comb"]])]  # Maximum possible D in sequence.
                possible_arr_branches = [arr for arr in possible_arr_branches if aa_logic.count_aas_from_seq(arr, "E") <= max([possibility["E"] for possibility in aa_info["DENQWC_comb"]])]  # Maximum possible E in sequence.

        # Remove duplicate sequences in the branches.
        possible_arr_branches = aa_logic.remove_duplicate_seq(possible_arr_branches)
        if verbose: print("Branches for this sequence: ", print_seq(possible_arr, end="", return_str=True), " --> ")
        if verbose: print_seqs(possible_arr_branches, True, 1, False, False, True, False)
        new_possible_arrs.extend(possible_arr_branches)

    # Remove duplicate sequences from new_possible_arrs.
    final_possible_arrs = aa_logic.remove_duplicate_seq(new_possible_arrs)

    return final_possible_arrs

def resolve_possible_arrs_with_aa_info(possible_arrs: list, n: int, aa_info: dict, verbose: bool = True):
    possible_arrs_finalized = []
    aa_count_comb = construct_aa_count_comb(aa_info)

    for possible_arr in possible_arrs:
        for aa_count in copy.copy(aa_count_comb):
            possible_arr_copy = copy.copy(possible_arr)
            num_resolved_before, num_resolved_after = aa_logic.num_resolved(possible_arr_copy), aa_logic.num_resolved(possible_arr_copy) + 1
            invalid = False

            # Iterate until no more animo acids are resolved.
            while num_resolved_before < num_resolved_after:
                num_resolved_before = aa_logic.num_resolved(possible_arr_copy)
                if verbose: print("Considering sequence: ", print_seq(possible_arr_copy, end="", return_str=True), "with counts:", aa_count)
                invalid = False
                for aa in aa_logic.AMINOACIDS_STR:
                    if aa_logic.count_placeable_in_seq(possible_arr_copy, aa) < aa_count[aa]:
                        invalid = True
                        if verbose: print(f"\tUnable to place amino acid {aa}. Eliminating this possibility.")
                if invalid:
                    break

                # Look at the count of unresolved aa.
                aa_count_unresolved = aa_logic.get_aa_count_unresolved(possible_arr_copy, aa_count)
                
                # Count the number of amino acids, make sure positive numbers.
                if not all(aa_count_unresolved[aa] > -1 for aa in aa_logic.AMINOACIDS_STR):
                    invalid = True
                    if verbose: print(f"\tInvalid amino acid count for {aa}. Eliminating this possibility.")
                if invalid:
                    break

                # Eliminate possibilities based on aminoacids currently on hold.
                aas_elim = "".join([k for k in aa_logic.AMINOACIDS_STR if aa_count_unresolved[k] < 1])
                if verbose: print(f"\tAmino acids to eliminate according to amino acid counts: {tf(31)}{aas_elim}{RESET}")
                for i, aa in enumerate(possible_arr_copy):
                    if not aa_logic.aa_is_resolved(aa):
                        possible_arr_copy[i] = aa_logic.difference_aa_strings(possible_arr_copy[i], aas_elim)
                if verbose: print("\tAfter elim: ", print_seq(possible_arr_copy, end="", return_str=True))

                # If count_placeable_in_seq is 1, the place it there.
                aa_count_unresolved = aa_logic.get_aa_count_unresolved(possible_arr_copy, aa_count)

                # Count the number of amino acids, make sure positive numbers.
                if not all(aa_count_unresolved[aa] > -1 for aa in aa_logic.AMINOACIDS_STR):
                    invalid = True
                if invalid:
                    if verbose: print("\tInvalid aa count. skipping.")
                    break
                
                for aa in aa_logic.AMINOACIDS_STR:
                    c, idx = aa_logic.count_placeable_in_seq(possible_arr_copy, aa, True, True)
                    if c == 1:
                        possible_arr_copy[idx[0]] = aa

                num_resolved_after = aa_logic.num_resolved(possible_arr_copy)

            if invalid: continue
            possible_arrs_finalized.append(possible_arr_copy)

    possible_arrs_finalized = aa_logic.remove_duplicate_seq(possible_arrs_finalized)
    return possible_arrs_finalized

def solve_possible_arrs(n: int, seq_info: dict, aa_info: dict, least_branches = False, verbose: bool = True):
    possible_arrs = [["_" for i in range(n)]]
    seq_type_strs = [seq_type_str for seq_type_str in list(aa_logic.SEQ_TYPES_DICT.keys()) if seq_info.get(seq_type_str) is not None]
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