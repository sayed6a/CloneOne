from sequence_utils import reverse_complement,find_motif
from enzyme_data import TYPE_IIS

def validate_overhangs(left,right):
    left=left.upper();right=right.upper();warnings=[]
    if len(left)!=4 or len(right)!=4:warnings.append("Overhangs should be 4 nt.")
    if any(b not in "ACGT" for b in left+right):warnings.append("Overhangs must contain A/C/G/T only.")
    if left==right:warnings.append("Left and right overhangs are identical.")
    if reverse_complement(left)==right:warnings.append("Left and right overhangs are reverse complements.")
    return warnings

def internal_sites(seq,enzyme):
    return find_motif(seq,TYPE_IIS[enzyme]["site"],False)
