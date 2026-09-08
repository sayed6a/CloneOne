from sequence_utils import reverse_complement,find_motif
from enzyme_data import TYPE_IIS

def validate_overhangs(left,right):
    left=left.upper();right=right.upper();warnings=[]
    if len(left)!=4 or len(right)!=4:warnings.append("Overhangs should be 4 nt.")
    if any(b not in "ACGT" for b in left+right):warnings.append("Overhangs must contain A/C/G/T only.")
    if any(x==reverse_complement(x) for x in (left,right)): warnings.append("Palindromic overhangs can self-ligate.")
    if left==right:warnings.append("Left and right overhangs are identical.")
    if reverse_complement(left)==right:warnings.append("Left and right overhangs are reverse complements.")
    return warnings

def internal_sites(seq,enzyme):
    from restriction_tools import restriction_sites
    return [i+1 for i in restriction_sites(seq,enzyme,False)]
