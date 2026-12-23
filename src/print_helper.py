from io import StringIO

from amino_acid_logic import aa_is_resolved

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
    elif len(aa) == 0:
        return f"{tf(31)}X{RESET}"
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

def print_header_for_seq(seq_type_str: str):
    print(f"{tf(1, 4)}---Applying {seq_type_str} information---{RESET}")

def print_footer_for_seq(seq_type_str: str, possible_arrs: list):
    print(f"possible_arrs after {seq_type_str}: ", end="")
    print(print_seqs(possible_arrs, end="", return_str=True))
    print()