"""Nearest-neighbour thermodynamics for RNA and DNA.

Every structure CloneOne folds, and every melting temperature it computes
from first principles, is scored from these tables. A stack of two base
pairs, a hairpin of a given size, a bulge, an internal loop, a mismatch at
the end of a helix and an unpaired base hanging off one each carry an
enthalpy and an entropy, and the free energy at a temperature follows from
them: ΔG = ΔH − TΔS.

**Where the numbers come from.** The RNA set is the Turner nearest-neighbour
model — the Watson–Crick stacks of Xia et al. (*Biochemistry* 37:14719,
1998), the loop and mismatch terms of Mathews et al. (*J Mol Biol*
288:911, 1999) and the parameters gathered in the NNDB (Turner & Mathews,
*Nucleic Acids Res* 38:D280, 2010). The DNA set is SantaLucia & Hicks
(*Annu Rev Biophys Biomol Struct* 33:415, 2004).

The tables themselves are taken from **seqfold** 0.7.18, which encodes that
model in a form that can be read and checked, and which is published under
the MIT licence:

    MIT License. Copyright (c) 2019 Lattice Automation.
    Permission is hereby granted, free of charge, to any person obtaining a
    copy of this software and associated documentation files (the
    "Software"), to deal in the Software without restriction, including
    without limitation the rights to use, copy, modify, merge, publish,
    distribute, sublicense, and/or sell copies of the Software, and to
    permit persons to whom the Software is furnished to do so, subject to
    the following conditions: the above copyright notice and this
    permission notice shall be included in all copies or substantial
    portions of the Software. THE SOFTWARE IS PROVIDED "AS IS", WITHOUT
    WARRANTY OF ANY KIND.

The folding code that uses them is CloneOne's own.

**What this set does not hold**, and what that costs. The seqfold tables are
the stacks and the loop rows. Two things named here as missing were added
afterwards, from the papers themselves, and are no longer missing: the
measured lookup table of unstable triloops and stable tetraloops and hexaloops
(``RNA_SPECIAL_HAIRPINS``, below), and flush coaxial stacking, which
``cloneone.services.rna_structure`` implements. What remains:

- coaxial stacking where the two helices are parted by a single mismatch
  needs tables of its own, which are not in these papers, so a junction of
  that shape is scored without the stack;
- the 2×2 internal loop is scored by the general row rather than its own
  measured table;
- a multibranch loop is scored by the linear approximation
  a + b·(unpaired) + c·(branches), not by the logarithmic form.

``docs/SCIENTIFIC_LIMITS.md`` is where an audit should look for what this
model does not do, and ``cloneone.services.rna_structure`` records how the
folding is checked against mfold 3.0's published values.

A structure from this model is a hypothesis about a molecule, and the tool
that shows it says so.
"""

from __future__ import annotations

import math

from cloneone.core.contracts import EvidenceKind, EvidenceRecord
from cloneone.services.method_sources import MethodProvenance

# The gas constant in kcal/(mol·K): the tables are in kcal and cal.
GAS_CONSTANT = 1.9872e-3
CELSIUS = 273.15


# -- RNA ------------------------------------------------------------------

RNA_COMPLEMENT = {
    "A": "U",
    "U": "A",
    "G": "C",
    "C": "G",
    "N": "N",
}

# A multibranch loop, by Turner's own approximation rather than the one the
# tables were encoded with: ΔG°37 initiation = a + c·(branching helices),
# with a = 9.3 and c = −0.9 kcal/mol, and no term for the unpaired bases —
# their asymmetry cannot be carried through a dynamic programme, so it is
# neglected (Mathews et al., *PNAS* 101:7287–7292, 2004).
#
# Read as (offset, per branch, per unpaired base, closed with none unpaired).
RNA_MULTIBRANCH = (9.3, -0.9, 0.0, 0.0)

# Watson–Crick and wobble stacks (ΔH kcal/mol, ΔS cal/mol·K)
RNA_STACKS = {
    "AA/UU": (-6.8, -19.0),
    "AC/UG": (-11.4, -29.7),
    "AG/UC": (-10.5, -27.1),
    "AU/UA": (-9.4, -26.8),
    "CA/GU": (-10.4, -26.8),
    "CC/GG": (-13.4, -32.6),
    "CG/GC": (-10.6, -26.4),
    "CU/GA": (-10.5, -27.1),
    "GA/CU": (-12.4, -32.2),
    "GC/CG": (-14.9, -37.1),
    "GG/CC": (-13.4, -32.6),
    "GU/CA": (-11.4, -29.7),
    "UA/AU": (-7.7, -20.6),
    "UC/AG": (-12.4, -32.2),
    "UG/AC": (-10.4, -26.8),
    "UU/AA": (-6.8, -19.0),
}

# Mismatches inside an internal loop
RNA_INTERNAL_MISMATCH = {
    "AA/AA": (0.0, 0.0),
    "AA/AC": (0.0, 0.0),
    "AA/AG": (0.0, 0.0),
    "AA/AU": (0.0, 0.0),
    "AA/CA": (0.0, 0.0),
    "AA/CC": (0.0, 0.0),
    "AA/CG": (0.0, 0.0),
    "AA/CU": (0.0, 0.0),
    "AA/GA": (0.0, 0.0),
    "AA/GC": (0.0, 0.0),
    "AA/GG": (0.0, 0.0),
    "AA/GU": (0.0, 0.0),
    "AA/UA": (0.0, 0.0),
    "AA/UC": (0.0, 0.0),
    "AA/UG": (0.0, 0.0),
    "AC/AA": (0.0, 0.0),
    "AC/AC": (0.0, 0.0),
    "AC/AG": (0.0, 0.0),
    "AC/AU": (0.0, 0.0),
    "AC/CA": (0.0, 0.0),
    "AC/CC": (0.0, 0.0),
    "AC/CG": (0.0, 0.0),
    "AC/CU": (0.0, 0.0),
    "AC/GA": (0.0, 0.0),
    "AC/GC": (0.0, 0.0),
    "AC/GG": (0.0, 0.0),
    "AC/GU": (0.0, 0.0),
    "AC/UA": (0.0, 0.0),
    "AC/UC": (0.0, 0.0),
    "AC/UU": (0.0, 0.0),
    "AG/AA": (0.0, 0.0),
    "AG/AC": (0.0, 0.0),
    "AG/AG": (0.0, 0.0),
    "AG/AU": (0.0, 0.0),
    "AG/CA": (0.0, 0.0),
    "AG/CC": (0.0, 0.0),
    "AG/CG": (0.0, 0.0),
    "AG/CU": (0.0, 0.0),
    "AG/GA": (0.0, 0.0),
    "AG/GC": (0.0, 0.0),
    "AG/GG": (0.0, 0.0),
    "AG/GU": (0.0, 0.0),
    "AG/UA": (0.0, 0.0),
    "AG/UG": (0.0, 0.0),
    "AG/UU": (-3.2, -8.4),
    "AU/AA": (0.0, 0.0),
    "AU/AC": (0.0, 0.0),
    "AU/AG": (0.0, 0.0),
    "AU/AU": (0.0, 0.0),
    "AU/CA": (0.0, 0.0),
    "AU/CC": (0.0, 0.0),
    "AU/CG": (0.0, 0.0),
    "AU/CU": (0.0, 0.0),
    "AU/GA": (0.0, 0.0),
    "AU/GC": (0.0, 0.0),
    "AU/GG": (0.0, 0.0),
    "AU/GU": (0.0, 0.0),
    "AU/UC": (0.0, 0.0),
    "AU/UG": (-8.8, -23.9),
    "AU/UU": (0.0, 0.0),
    "CA/AA": (0.0, 0.0),
    "CA/AC": (0.0, 0.0),
    "CA/AG": (0.0, 0.0),
    "CA/AU": (0.0, 0.0),
    "CA/CA": (0.0, 0.0),
    "CA/CC": (0.0, 0.0),
    "CA/CG": (0.0, 0.0),
    "CA/CU": (0.0, 0.0),
    "CA/GA": (0.0, 0.0),
    "CA/GC": (0.0, 0.0),
    "CA/GG": (0.0, 0.0),
    "CA/UA": (0.0, 0.0),
    "CA/UC": (0.0, 0.0),
    "CA/UG": (0.0, 0.0),
    "CA/UU": (0.0, 0.0),
    "CC/AA": (0.0, 0.0),
    "CC/AC": (0.0, 0.0),
    "CC/AG": (0.0, 0.0),
    "CC/AU": (0.0, 0.0),
    "CC/CA": (0.0, 0.0),
    "CC/CC": (0.0, 0.0),
    "CC/CG": (0.0, 0.0),
    "CC/CU": (0.0, 0.0),
    "CC/GA": (0.0, 0.0),
    "CC/GC": (0.0, 0.0),
    "CC/GU": (0.0, 0.0),
    "CC/UA": (0.0, 0.0),
    "CC/UC": (0.0, 0.0),
    "CC/UG": (0.0, 0.0),
    "CC/UU": (0.0, 0.0),
    "CG/AA": (0.0, 0.0),
    "CG/AC": (0.0, 0.0),
    "CG/AG": (0.0, 0.0),
    "CG/AU": (0.0, 0.0),
    "CG/CA": (0.0, 0.0),
    "CG/CC": (0.0, 0.0),
    "CG/CG": (0.0, 0.0),
    "CG/CU": (0.0, 0.0),
    "CG/GA": (0.0, 0.0),
    "CG/GG": (0.0, 0.0),
    "CG/GU": (-5.6, -13.5),
    "CG/UA": (0.0, 0.0),
    "CG/UC": (0.0, 0.0),
    "CG/UG": (0.0, 0.0),
    "CG/UU": (0.0, 0.0),
    "CU/AA": (0.0, 0.0),
    "CU/AC": (0.0, 0.0),
    "CU/AG": (0.0, 0.0),
    "CU/AU": (0.0, 0.0),
    "CU/CA": (0.0, 0.0),
    "CU/CC": (0.0, 0.0),
    "CU/CG": (0.0, 0.0),
    "CU/CU": (0.0, 0.0),
    "CU/GC": (0.0, 0.0),
    "CU/GG": (-12.1, -32.2),
    "CU/GU": (0.0, 0.0),
    "CU/UA": (0.0, 0.0),
    "CU/UC": (0.0, 0.0),
    "CU/UG": (0.0, 0.0),
    "CU/UU": (0.0, 0.0),
    "GA/AA": (0.0, 0.0),
    "GA/AC": (0.0, 0.0),
    "GA/AG": (0.0, 0.0),
    "GA/AU": (0.0, 0.0),
    "GA/CA": (0.0, 0.0),
    "GA/CC": (0.0, 0.0),
    "GA/CG": (0.0, 0.0),
    "GA/GA": (0.0, 0.0),
    "GA/GC": (0.0, 0.0),
    "GA/GG": (0.0, 0.0),
    "GA/GU": (0.0, 0.0),
    "GA/UA": (0.0, 0.0),
    "GA/UC": (0.0, 0.0),
    "GA/UG": (0.0, 0.0),
    "GA/UU": (-12.8, -37.1),
    "GC/AA": (0.0, 0.0),
    "GC/AC": (0.0, 0.0),
    "GC/AG": (0.0, 0.0),
    "GC/AU": (0.0, 0.0),
    "GC/CA": (0.0, 0.0),
    "GC/CC": (0.0, 0.0),
    "GC/CU": (0.0, 0.0),
    "GC/GA": (0.0, 0.0),
    "GC/GC": (0.0, 0.0),
    "GC/GG": (0.0, 0.0),
    "GC/GU": (0.0, 0.0),
    "GC/UA": (0.0, 0.0),
    "GC/UC": (0.0, 0.0),
    "GC/UG": (-12.6, -32.6),
    "GC/UU": (0.0, 0.0),
    "GG/AA": (0.0, 0.0),
    "GG/AC": (0.0, 0.0),
    "GG/AG": (0.0, 0.0),
    "GG/AU": (0.0, 0.0),
    "GG/CA": (0.0, 0.0),
    "GG/CG": (0.0, 0.0),
    "GG/CU": (-8.3, -21.9),
    "GG/GA": (0.0, 0.0),
    "GG/GC": (0.0, 0.0),
    "GG/GG": (0.0, 0.0),
    "GG/GU": (0.0, 0.0),
    "GG/UA": (0.0, 0.0),
    "GG/UC": (-12.1, -32.2),
    "GG/UG": (0.0, 0.0),
    "GG/UU": (-13.5, -41.9),
    "GU/AA": (0.0, 0.0),
    "GU/AC": (0.0, 0.0),
    "GU/AG": (0.0, 0.0),
    "GU/AU": (0.0, 0.0),
    "GU/CC": (0.0, 0.0),
    "GU/CG": (-12.6, -32.6),
    "GU/CU": (0.0, 0.0),
    "GU/GA": (0.0, 0.0),
    "GU/GC": (0.0, 0.0),
    "GU/GG": (0.0, 0.0),
    "GU/GU": (0.0, 0.0),
    "GU/UA": (-8.8, -23.9),
    "GU/UC": (0.0, 0.0),
    "GU/UG": (-14.6, -51.3),
    "GU/UU": (0.0, 0.0),
    "UA/AA": (0.0, 0.0),
    "UA/AC": (0.0, 0.0),
    "UA/AG": (0.0, 0.0),
    "UA/CA": (0.0, 0.0),
    "UA/CC": (0.0, 0.0),
    "UA/CG": (0.0, 0.0),
    "UA/CU": (0.0, 0.0),
    "UA/GA": (0.0, 0.0),
    "UA/GC": (0.0, 0.0),
    "UA/GG": (0.0, 0.0),
    "UA/GU": (-7.0, -19.3),
    "UA/UA": (0.0, 0.0),
    "UA/UC": (0.0, 0.0),
    "UA/UG": (0.0, 0.0),
    "UA/UU": (0.0, 0.0),
    "UC/AA": (0.0, 0.0),
    "UC/AC": (0.0, 0.0),
    "UC/AU": (0.0, 0.0),
    "UC/CA": (0.0, 0.0),
    "UC/CC": (0.0, 0.0),
    "UC/CG": (0.0, 0.0),
    "UC/CU": (0.0, 0.0),
    "UC/GA": (0.0, 0.0),
    "UC/GC": (0.0, 0.0),
    "UC/GG": (-8.3, -21.9),
    "UC/GU": (0.0, 0.0),
    "UC/UA": (0.0, 0.0),
    "UC/UC": (0.0, 0.0),
    "UC/UG": (0.0, 0.0),
    "UC/UU": (0.0, 0.0),
    "UG/AA": (0.0, 0.0),
    "UG/AG": (0.0, 0.0),
    "UG/AU": (-7.0, -19.3),
    "UG/CA": (0.0, 0.0),
    "UG/CC": (0.0, 0.0),
    "UG/CG": (0.0, 0.0),
    "UG/CU": (0.0, 0.0),
    "UG/GA": (0.0, 0.0),
    "UG/GC": (-5.6, -13.5),
    "UG/GG": (0.0, 0.0),
    "UG/GU": (-9.3, -31.0),
    "UG/UA": (0.0, 0.0),
    "UG/UC": (0.0, 0.0),
    "UG/UG": (0.0, 0.0),
    "UG/UU": (0.0, 0.0),
    "UU/AC": (0.0, 0.0),
    "UU/AG": (-12.8, -37.1),
    "UU/AU": (0.0, 0.0),
    "UU/CA": (0.0, 0.0),
    "UU/CC": (0.0, 0.0),
    "UU/CG": (0.0, 0.0),
    "UU/CU": (0.0, 0.0),
    "UU/GA": (-3.2, -8.4),
    "UU/GC": (0.0, 0.0),
    "UU/GG": (-13.5, -41.9),
    "UU/GU": (0.0, 0.0),
    "UU/UA": (0.0, 0.0),
    "UU/UC": (0.0, 0.0),
    "UU/UG": (0.0, 0.0),
    "UU/UU": (0.0, 0.0),
}

# Mismatches at the end of a helix
RNA_TERMINAL_MISMATCH = {
    "AA/AA": (0.0, 0.0),
    "AA/AC": (0.0, 0.0),
    "AA/AG": (0.0, 0.0),
    "AA/AU": (0.0, 0.0),
    "AA/CA": (0.0, 0.0),
    "AA/CC": (0.0, 0.0),
    "AA/CG": (0.0, 0.0),
    "AA/CU": (0.0, 0.0),
    "AA/GA": (0.0, 0.0),
    "AA/GC": (0.0, 0.0),
    "AA/GG": (0.0, 0.0),
    "AA/GU": (0.0, 0.0),
    "AA/UA": (-3.9, -10.0),
    "AA/UC": (2.0, 9.7),
    "AA/UG": (-3.5, -8.7),
    "AA/UU": (2.0, 9.7),
    "AC/AA": (0.0, 0.0),
    "AC/AC": (0.0, 0.0),
    "AC/AG": (0.0, 0.0),
    "AC/AU": (0.0, 0.0),
    "AC/CA": (0.0, 0.0),
    "AC/CC": (0.0, 0.0),
    "AC/CG": (0.0, 0.0),
    "AC/CU": (0.0, 0.0),
    "AC/GA": (0.0, 0.0),
    "AC/GC": (0.0, 0.0),
    "AC/GG": (0.0, 0.0),
    "AC/GU": (0.0, 0.0),
    "AC/UA": (-2.3, -5.5),
    "AC/UC": (6.0, 21.6),
    "AC/UG": (-2.3, -5.5),
    "AC/UU": (-0.3, 1.3),
    "AG/AA": (0.0, 0.0),
    "AG/AC": (0.0, 0.0),
    "AG/AG": (0.0, 0.0),
    "AG/AU": (0.0, 0.0),
    "AG/CA": (0.0, 0.0),
    "AG/CC": (0.0, 0.0),
    "AG/CG": (0.0, 0.0),
    "AG/CU": (0.0, 0.0),
    "AG/GA": (0.0, 0.0),
    "AG/GC": (0.0, 0.0),
    "AG/GG": (0.0, 0.0),
    "AG/GU": (0.0, 0.0),
    "AG/UA": (-3.1, -7.4),
    "AG/UC": (2.0, 9.7),
    "AG/UG": (-3.5, -8.7),
    "AG/UU": (2.0, 9.7),
    "AU/AA": (0.0, 0.0),
    "AU/AC": (0.0, 0.0),
    "AU/AG": (0.0, 0.0),
    "AU/AU": (0.0, 0.0),
    "AU/CA": (0.0, 0.0),
    "AU/CC": (0.0, 0.0),
    "AU/CG": (0.0, 0.0),
    "AU/CU": (0.0, 0.0),
    "AU/GA": (0.0, 0.0),
    "AU/GC": (0.0, 0.0),
    "AU/GG": (0.0, 0.0),
    "AU/GU": (0.0, 0.0),
    "AU/UA": (-2.3, -5.5),
    "AU/UC": (4.6, 17.4),
    "AU/UG": (-2.3, -5.5),
    "AU/UU": (-1.7, -2.9),
    "CA/AA": (0.0, 0.0),
    "CA/AC": (0.0, 0.0),
    "CA/AG": (0.0, 0.0),
    "CA/AU": (0.0, 0.0),
    "CA/CA": (0.0, 0.0),
    "CA/CC": (0.0, 0.0),
    "CA/CG": (0.0, 0.0),
    "CA/CU": (0.0, 0.0),
    "CA/GA": (-9.1, -24.5),
    "CA/GC": (-5.6, -13.2),
    "CA/GG": (-5.6, -13.5),
    "CA/GU": (-5.6, -13.2),
    "CA/UA": (0.0, 0.0),
    "CA/UC": (0.0, 0.0),
    "CA/UG": (0.0, 0.0),
    "CA/UU": (0.0, 0.0),
    "CC/AA": (0.0, 0.0),
    "CC/AC": (0.0, 0.0),
    "CC/AG": (0.0, 0.0),
    "CC/AU": (0.0, 0.0),
    "CC/CA": (0.0, 0.0),
    "CC/CC": (0.0, 0.0),
    "CC/CG": (0.0, 0.0),
    "CC/CU": (0.0, 0.0),
    "CC/GA": (-5.7, -15.2),
    "CC/GC": (-3.4, -7.4),
    "CC/GG": (-5.7, -15.2),
    "CC/GU": (-2.7, -6.1),
    "CC/UA": (0.0, 0.0),
    "CC/UC": (0.0, 0.0),
    "CC/UG": (0.0, 0.0),
    "CC/UU": (0.0, 0.0),
    "CG/AA": (0.0, 0.0),
    "CG/AC": (0.0, 0.0),
    "CG/AG": (0.0, 0.0),
    "CG/AU": (0.0, 0.0),
    "CG/CA": (0.0, 0.0),
    "CG/CC": (0.0, 0.0),
    "CG/CG": (0.0, 0.0),
    "CG/CU": (0.0, 0.0),
    "CG/GA": (-8.2, -21.9),
    "CG/GC": (-5.6, -13.2),
    "CG/GG": (-9.2, -24.5),
    "CG/GU": (-5.6, -13.2),
    "CG/UA": (0.0, 0.0),
    "CG/UC": (0.0, 0.0),
    "CG/UG": (0.0, 0.0),
    "CG/UU": (0.0, 0.0),
    "CU/AA": (0.0, 0.0),
    "CU/AC": (0.0, 0.0),
    "CU/AG": (0.0, 0.0),
    "CU/AU": (0.0, 0.0),
    "CU/CA": (0.0, 0.0),
    "CU/CC": (0.0, 0.0),
    "CU/CG": (0.0, 0.0),
    "CU/CU": (0.0, 0.0),
    "CU/GA": (-5.7, -15.2),
    "CU/GC": (-5.3, -12.6),
    "CU/GG": (-5.7, -15.2),
    "CU/GU": (-8.6, -23.9),
    "CU/UA": (0.0, 0.0),
    "CU/UC": (0.0, 0.0),
    "CU/UG": (0.0, 0.0),
    "CU/UU": (0.0, 0.0),
    "GA/AA": (0.0, 0.0),
    "GA/AC": (0.0, 0.0),
    "GA/AG": (0.0, 0.0),
    "GA/AU": (0.0, 0.0),
    "GA/CA": (-5.2, -13.2),
    "GA/CC": (-4.0, -8.1),
    "GA/CG": (-5.6, -13.9),
    "GA/CU": (-4.0, -8.1),
    "GA/GA": (0.0, 0.0),
    "GA/GC": (0.0, 0.0),
    "GA/GG": (0.0, 0.0),
    "GA/GU": (0.0, 0.0),
    "GA/UA": (-3.4, -10.0),
    "GA/UC": (2.0, 9.7),
    "GA/UG": (-3.5, -8.7),
    "GA/UU": (2.0, 9.7),
    "GC/AA": (0.0, 0.0),
    "GC/AC": (0.0, 0.0),
    "GC/AG": (0.0, 0.0),
    "GC/AU": (0.0, 0.0),
    "GC/CA": (-7.2, -19.7),
    "GC/CC": (0.5, 3.9),
    "GC/CG": (-7.2, -19.7),
    "GC/CU": (-4.2, -11.9),
    "GC/GA": (0.0, 0.0),
    "GC/GC": (0.0, 0.0),
    "GC/GG": (0.0, 0.0),
    "GC/GU": (0.0, 0.0),
    "GC/UA": (-2.3, -5.5),
    "GC/UC": (6.0, 21.6),
    "GC/UG": (-2.3, -5.5),
    "GC/UU": (-0.3, 1.3),
    "GG/AA": (0.0, 0.0),
    "GG/AC": (0.0, 0.0),
    "GG/AG": (0.0, 0.0),
    "GG/AU": (0.0, 0.0),
    "GG/CA": (-7.1, -17.7),
    "GG/CC": (-4.0, -8.1),
    "GG/CG": (-6.2, -15.5),
    "GG/CU": (-4.0, -8.1),
    "GG/GA": (0.0, 0.0),
    "GG/GC": (0.0, 0.0),
    "GG/GG": (0.0, 0.0),
    "GG/GU": (0.0, 0.0),
    "GG/UA": (-0.6, 0.0),
    "GG/UC": (2.0, 9.7),
    "GG/UG": (-3.5, -8.7),
    "GG/UU": (2.0, 9.7),
    "GU/AA": (0.0, 0.0),
    "GU/AC": (0.0, 0.0),
    "GU/AG": (0.0, 0.0),
    "GU/AU": (0.0, 0.0),
    "GU/CA": (-7.2, -19.7),
    "GU/CC": (-0.3, 2.3),
    "GU/CG": (-7.2, -19.7),
    "GU/CU": (-5.0, -13.9),
    "GU/GA": (0.0, 0.0),
    "GU/GC": (0.0, 0.0),
    "GU/GG": (0.0, 0.0),
    "GU/GU": (0.0, 0.0),
    "GU/UA": (-2.3, -5.5),
    "GU/UC": (4.6, 17.4),
    "GU/UG": (-2.3, -5.5),
    "GU/UU": (1.6, 7.1),
    "UA/AA": (-4.0, -9.7),
    "UA/AC": (-6.3, -17.7),
    "UA/AG": (-8.9, -25.1),
    "UA/AU": (-6.3, -17.7),
    "UA/CA": (0.0, 0.0),
    "UA/CC": (0.0, 0.0),
    "UA/CG": (0.0, 0.0),
    "UA/CU": (0.0, 0.0),
    "UA/GA": (-4.8, -12.3),
    "UA/GC": (-6.3, -17.7),
    "UA/GG": (-8.9, -25.1),
    "UA/GU": (-6.3, -17.7),
    "UA/UA": (0.0, 0.0),
    "UA/UC": (0.0, 0.0),
    "UA/UG": (0.0, 0.0),
    "UA/UU": (0.0, 0.0),
    "UC/AA": (-4.3, -11.6),
    "UC/AC": (-5.1, -14.5),
    "UC/AG": (-4.3, -11.6),
    "UC/AU": (-1.8, -4.2),
    "UC/CA": (0.0, 0.0),
    "UC/CC": (0.0, 0.0),
    "UC/CG": (0.0, 0.0),
    "UC/CU": (0.0, 0.0),
    "UC/GA": (-4.3, -11.6),
    "UC/GC": (-5.1, -14.5),
    "UC/GG": (-4.3, -11.6),
    "UC/GU": (-1.8, -4.2),
    "UC/UA": (0.0, 0.0),
    "UC/UC": (0.0, 0.0),
    "UC/UG": (0.0, 0.0),
    "UC/UU": (0.0, 0.0),
    "UG/AA": (-3.8, -8.7),
    "UG/AC": (-6.3, -17.7),
    "UG/AG": (-8.9, -24.8),
    "UG/AU": (-6.3, -17.7),
    "UG/CA": (0.0, 0.0),
    "UG/CC": (0.0, 0.0),
    "UG/CG": (0.0, 0.0),
    "UG/CU": (0.0, 0.0),
    "UG/GA": (3.1, 11.6),
    "UG/GC": (-6.3, -17.7),
    "UG/GG": (-1.5, -2.3),
    "UG/GU": (-6.3, -17.7),
    "UG/UA": (0.0, 0.0),
    "UG/UC": (0.0, 0.0),
    "UG/UG": (0.0, 0.0),
    "UG/UU": (0.0, 0.0),
    "UU/AA": (-4.3, -11.6),
    "UU/AC": (-1.4, -2.6),
    "UU/AG": (-4.3, -11.6),
    "UU/AU": (1.4, 6.1),
    "UU/CA": (0.0, 0.0),
    "UU/CC": (0.0, 0.0),
    "UU/CG": (0.0, 0.0),
    "UU/CU": (0.0, 0.0),
    "UU/GA": (-4.3, -11.6),
    "UU/GC": (-1.4, -2.6),
    "UU/GG": (-4.3, -11.6),
    "UU/GU": (1.4, 6.1),
    "UU/UA": (0.0, 0.0),
    "UU/UC": (0.0, 0.0),
    "UU/UG": (0.0, 0.0),
    "UU/UU": (0.0, 0.0),
}

# An unpaired base hanging off the end of a helix
RNA_DANGLING = {
    "AA/A.": (0.0, 0.0),
    "AC/A.": (0.0, 0.0),
    "AG/A.": (0.0, 0.0),
    "AU/A.": (0.0, 0.0),
    "AA/C.": (0.0, 0.0),
    "AC/C.": (0.0, 0.0),
    "AG/C.": (0.0, 0.0),
    "AU/C.": (0.0, 0.0),
    "AA/G.": (0.0, 0.0),
    "AC/G.": (0.0, 0.0),
    "AG/G.": (0.0, 0.0),
    "AU/G.": (0.0, 0.0),
    "AA/U.": (-4.9, -13.2),
    "AC/U.": (-0.9, -1.3),
    "AG/U.": (-5.5, -15.2),
    "AU/U.": (-2.3, -5.5),
    "CA/A.": (0.0, 0.0),
    "CC/A.": (0.0, 0.0),
    "CG/A.": (0.0, 0.0),
    "CU/A.": (0.0, 0.0),
    "CA/C.": (0.0, 0.0),
    "CC/C.": (0.0, 0.0),
    "CG/C.": (0.0, 0.0),
    "CU/C.": (0.0, 0.0),
    "CA/G.": (-9.0, -23.5),
    "CC/G.": (-4.1, -10.6),
    "CG/G.": (-8.6, -22.2),
    "CU/G.": (-7.5, -20.3),
    "CA/U.": (0.0, 0.0),
    "CC/U.": (0.0, 0.0),
    "CG/U.": (0.0, 0.0),
    "CU/U.": (0.0, 0.0),
    "GA/A.": (0.0, 0.0),
    "GC/A.": (0.0, 0.0),
    "GG/A.": (0.0, 0.0),
    "GU/A.": (0.0, 0.0),
    "GA/C.": (-7.4, -20.3),
    "GC/C.": (-2.8, -7.7),
    "GG/C.": (-6.4, -16.4),
    "GU/C.": (-3.6, -9.7),
    "GA/G.": (0.0, 0.0),
    "GC/G.": (0.0, 0.0),
    "GG/G.": (0.0, 0.0),
    "GU/G.": (0.0, 0.0),
    "GA/U.": (-4.9, -13.2),
    "GC/U.": (-0.9, -1.3),
    "GG/U.": (-5.5, -15.2),
    "GU/U.": (-2.3, -5.5),
    "UA/A.": (-5.7, -16.1),
    "UC/A.": (-0.7, -1.9),
    "UG/A.": (-5.8, -16.4),
    "UU/A.": (-2.2, -6.8),
    "UA/C.": (0.0, 0.0),
    "UC/C.": (0.0, 0.0),
    "UG/C.": (0.0, 0.0),
    "UU/C.": (0.0, 0.0),
    "UA/G.": (-5.7, -16.1),
    "UC/G.": (-0.7, -1.9),
    "UG/G.": (-5.8, -16.4),
    "UU/G.": (-2.2, -6.8),
    "UA/U.": (0.0, 0.0),
    "UC/U.": (0.0, 0.0),
    "UG/U.": (0.0, 0.0),
    "UU/U.": (0.0, 0.0),
    "A./AA": (0.0, 0.0),
    "A./AC": (0.0, 0.0),
    "A./AG": (0.0, 0.0),
    "A./AU": (0.0, 0.0),
    "A./CA": (0.0, 0.0),
    "A./CC": (0.0, 0.0),
    "A./CG": (0.0, 0.0),
    "A./CU": (0.0, 0.0),
    "A./GA": (0.0, 0.0),
    "A./GC": (0.0, 0.0),
    "A./GG": (0.0, 0.0),
    "A./GU": (0.0, 0.0),
    "A./UA": (-0.5, -0.6),
    "A./UC": (6.9, 22.6),
    "A./UG": (0.6, 2.6),
    "A./UU": (0.6, 2.6),
    "C./AA": (0.0, 0.0),
    "C./AC": (0.0, 0.0),
    "C./AG": (0.0, 0.0),
    "C./AU": (0.0, 0.0),
    "C./CA": (0.0, 0.0),
    "C./CC": (0.0, 0.0),
    "C./CG": (0.0, 0.0),
    "C./CU": (0.0, 0.0),
    "C./GA": (-1.6, -4.5),
    "C./GC": (0.7, 3.2),
    "C./GG": (-4.6, -14.8),
    "C./GU": (-0.4, -1.3),
    "C./UA": (0.0, 0.0),
    "C./UC": (0.0, 0.0),
    "C./UG": (0.0, 0.0),
    "C./UU": (0.0, 0.0),
    "G./AA": (0.0, 0.0),
    "G./AC": (0.0, 0.0),
    "G./AG": (0.0, 0.0),
    "G./AU": (0.0, 0.0),
    "G./CA": (-2.4, -6.1),
    "G./CC": (3.3, 11.6),
    "G./CG": (0.8, 3.2),
    "G./CU": (-1.4, -4.2),
    "G./GA": (0.0, 0.0),
    "G./GC": (0.0, 0.0),
    "G./GG": (0.0, 0.0),
    "G./GU": (0.0, 0.0),
    "G./UA": (-0.5, -0.6),
    "G./UC": (6.9, 22.6),
    "G./UG": (0.6, 2.6),
    "G./UU": (0.6, 2.6),
    "U./AA": (1.6, 6.1),
    "U./AC": (2.2, 8.1),
    "U./AG": (0.7, 3.5),
    "U./AU": (3.1, 10.6),
    "U./CA": (0.0, 0.0),
    "U./CC": (0.0, 0.0),
    "U./CG": (0.0, 0.0),
    "U./CU": (0.0, 0.0),
    "U./GA": (1.6, 6.1),
    "U./GC": (2.2, 8.1),
    "U./GG": (0.7, 3.5),
    "U./GU": (3.1, 10.6),
    "U./UA": (0.0, 0.0),
    "U./UC": (0.0, 0.0),
    "U./UG": (0.0, 0.0),
    "U./UU": (0.0, 0.0),
}

# Hairpin loop initiation, by the number of unpaired bases
RNA_HAIRPIN = {
    1: (0.0, 0.0),
    2: (0.0, 0.0),
    3: (1.3, -13.2),
    4: (4.8, -2.6),
    5: (3.6, -6.8),
    6: (-2.9, -26.8),
    7: (1.3, -15.2),
    8: (-2.9, -27.1),
    9: (5.0, -4.5),
    10: (5.0, -4.8),
    11: (5.0, -5.2),
    12: (5.0, -5.5),
    13: (5.0, -5.8),
    14: (5.0, -6.1),
    15: (5.0, -6.1),
    16: (5.0, -6.4),
    17: (5.0, -6.8),
    18: (5.0, -6.8),
    19: (5.0, -7.1),
    20: (5.0, -7.1),
    21: (5.0, -7.4),
    22: (5.0, -7.4),
    23: (5.0, -7.7),
    24: (5.0, -7.7),
    25: (5.0, -8.1),
    26: (5.0, -8.1),
    27: (5.0, -8.1),
    28: (5.0, -8.4),
    29: (5.0, -8.4),
    30: (5.0, -8.7),
}

# Bulge loop initiation
RNA_BULGE = {
    1: (10.6, 21.9),
    2: (7.1, 13.9),
    3: (7.1, 12.6),
    4: (7.1, 11.3),
    5: (7.1, 10.0),
    6: (7.1, 8.7),
    7: (7.1, 8.1),
    8: (7.1, 7.7),
    9: (7.1, 7.4),
    10: (7.1, 7.1),
    11: (7.1, 6.8),
    12: (7.1, 6.4),
    13: (7.1, 6.1),
    14: (7.1, 5.8),
    15: (7.1, 5.5),
    16: (7.1, 5.5),
    17: (7.1, 5.2),
    18: (7.1, 5.2),
    19: (7.1, 4.8),
    20: (7.1, 4.5),
    21: (7.1, 4.5),
    22: (7.1, 4.2),
    23: (7.1, 4.2),
    24: (7.1, 4.2),
    25: (7.1, 3.9),
    26: (7.1, 3.9),
    27: (7.1, 3.5),
    28: (7.1, 3.5),
    29: (7.1, 3.5),
    30: (7.1, 3.2),
}

# Internal loop initiation
RNA_INTERNAL = {
    1: (0.0, 0.0),
    2: (0.0, 0.0),
    3: (0.0, 0.0),
    4: (-7.2, -26.8),
    5: (-6.8, -28.4),
    6: (-1.3, -10.6),
    7: (-1.3, -11.0),
    8: (-1.3, -11.6),
    9: (-1.3, -11.9),
    10: (-1.3, -12.3),
    11: (-1.3, -12.6),
    12: (-1.3, -12.9),
    13: (-1.3, -13.2),
    14: (-1.3, -13.5),
    15: (-1.3, -13.5),
    16: (-1.3, -13.9),
    17: (-1.3, -14.2),
    18: (-1.3, -14.2),
    19: (-1.3, -14.5),
    20: (-1.3, -14.8),
    21: (-1.3, -14.8),
    22: (-1.3, -15.2),
    23: (-1.3, -15.2),
    24: (-1.3, -15.5),
    25: (-1.3, -15.5),
    26: (-1.3, -15.5),
    27: (-1.3, -15.8),
    28: (-1.3, -15.8),
    29: (-1.3, -16.1),
    30: (-1.3, -16.1),
}


# -- DNA ------------------------------------------------------------------

DNA_COMPLEMENT = {
    "A": "T",
    "T": "A",
    "G": "C",
    "C": "G",
    "N": "N",
}

DNA_MULTIBRANCH = (2.6, 0.2, 0.2, 2.0)

# SantaLucia & Hicks (2004) nearest-neighbour stacks
DNA_STACKS = {
    "init": (0.2, -5.7),
    "init_G/C": (0.0, 0.0),
    "init_A/T": (2.2, 6.9),
    "sym": (0, -1.4),
    "AA/TT": (-7.6, -21.3),
    "AT/TA": (-7.2, -20.4),
    "TA/AT": (-7.2, -21.3),
    "CA/GT": (-8.5, -22.7),
    "GT/CA": (-8.4, -22.4),
    "CT/GA": (-7.8, -21.0),
    "GA/CT": (-8.2, -22.2),
    "CG/GC": (-10.6, -27.2),
    "GC/CG": (-9.8, -24.4),
    "GG/CC": (-8.0, -19.9),
}

DNA_INTERNAL_MISMATCH = {
    "AG/TT": (1.0, 0.9),
    "AT/TG": (-2.5, -8.3),
    "CG/GT": (-4.1, -11.7),
    "CT/GG": (-2.8, -8.0),
    "GG/CT": (3.3, 10.4),
    "GG/TT": (5.8, 16.3),
    "GT/CG": (-4.4, -12.3),
    "GT/TG": (4.1, 9.5),
    "TG/AT": (-0.1, -1.7),
    "TG/GT": (-1.4, -6.2),
    "TT/AG": (-1.3, -5.3),
    "AA/TG": (-0.6, -2.3),
    "AG/TA": (-0.7, -2.3),
    "CA/GG": (-0.7, -2.3),
    "CG/GA": (-4.0, -13.2),
    "GA/CG": (-0.6, -1.0),
    "GG/CA": (0.5, 3.2),
    "TA/AG": (0.7, 0.7),
    "TG/AA": (3.0, 7.4),
    "AC/TT": (0.7, 0.2),
    "AT/TC": (-1.2, -6.2),
    "CC/GT": (-0.8, -4.5),
    "CT/GC": (-1.5, -6.1),
    "GC/CT": (2.3, 5.4),
    "GT/CC": (5.2, 13.5),
    "TC/AT": (1.2, 0.7),
    "TT/AC": (1.0, 0.7),
    "AA/TC": (2.3, 4.6),
    "AC/TA": (5.3, 14.6),
    "CA/GC": (1.9, 3.7),
    "CC/GA": (0.6, -0.6),
    "GA/CC": (5.2, 14.2),
    "GC/CA": (-0.7, -3.8),
    "TA/AC": (3.4, 8.0),
    "TC/AA": (7.6, 20.2),
    "AA/TA": (1.2, 1.7),
    "CA/GA": (-0.9, -4.2),
    "GA/CA": (-2.9, -9.8),
    "TA/AA": (4.7, 12.9),
    "AC/TC": (0.0, -4.4),
    "CC/GC": (-1.5, -7.2),
    "GC/CC": (3.6, 8.9),
    "TC/AC": (6.1, 16.4),
    "AG/TG": (-3.1, -9.5),
    "CG/GG": (-4.9, -15.3),
    "GG/CG": (-6.0, -15.8),
    "TG/AG": (1.6, 3.6),
    "AT/TT": (-2.7, -10.8),
    "CT/GT": (-5.0, -15.8),
    "GT/CT": (-2.2, -8.4),
    "TT/AT": (0.2, -1.5),
}

DNA_TERMINAL_MISMATCH = {
    "AA/TA": (-3.1, -7.8),
    "TA/AA": (-2.5, -6.3),
    "CA/GA": (-4.3, -10.7),
    "GA/CA": (-8.0, -22.5),
    "AC/TC": (-0.1, 0.5),
    "TC/AC": (-0.7, -1.3),
    "CC/GC": (-2.1, -5.1),
    "GC/CC": (-3.9, -10.6),
    "AG/TG": (-1.1, -2.1),
    "TG/AG": (-1.1, -2.7),
    "CG/GG": (-3.8, -9.5),
    "GG/CG": (-0.7, -19.2),
    "AT/TT": (-2.4, -6.5),
    "TT/AT": (-3.2, -8.9),
    "CT/GT": (-6.1, -16.9),
    "GT/CT": (-7.4, -21.2),
    "AA/TC": (-1.6, -4.0),
    "AC/TA": (-1.8, -3.8),
    "CA/GC": (-2.6, -5.9),
    "CC/GA": (-2.7, -6.0),
    "GA/CC": (-5.0, -13.8),
    "GC/CA": (-3.2, -7.1),
    "TA/AC": (-2.3, -5.9),
    "TC/AA": (-2.7, -7.0),
    "AC/TT": (-0.9, -1.7),
    "AT/TC": (-2.3, -6.3),
    "CC/GT": (-3.2, -8.0),
    "CT/GC": (-3.9, -10.6),
    "GC/CT": (-4.9, -13.5),
    "GT/CC": (-3.0, -7.8),
    "TC/AT": (-2.5, -6.3),
    "TT/AC": (-0.7, -1.2),
    "AA/TG": (-1.9, -4.4),
    "AG/TA": (-2.5, -5.9),
    "CA/GG": (-3.9, -9.6),
    "CG/GA": (-6.0, -15.5),
    "GA/CG": (-4.3, -11.1),
    "GG/CA": (-4.6, -11.4),
    "TA/AG": (-2.0, -4.7),
    "TG/AA": (-2.4, -5.8),
    "AG/TT": (-3.2, -8.7),
    "AT/TG": (-3.5, -9.4),
    "CG/GT": (-3.8, -9.0),
    "CT/GG": (-6.6, -18.7),
    "GG/CT": (-5.7, -15.9),
    "GT/CG": (-5.9, -16.1),
    "TG/AT": (-3.9, -10.5),
    "TT/AG": (-3.6, -9.8),
}

DNA_DANGLING = {
    "AA/.T": (0.2, 2.3),
    "AC/.G": (-6.3, -17.1),
    "AG/.C": (-3.7, -10.0),
    "AT/.A": (-2.9, -7.6),
    "CA/.T": (0.6, 3.3),
    "CC/.G": (-4.4, -12.6),
    "CG/.C": (-4.0, -11.9),
    "CT/.A": (-4.1, -13.0),
    "GA/.T": (-1.1, -1.6),
    "GC/.G": (-5.1, -14.0),
    "GG/.C": (-3.9, -10.9),
    "GT/.A": (-4.2, -15.0),
    "TA/.T": (-6.9, -20.0),
    "TC/.G": (-4.0, -10.9),
    "TG/.C": (-4.9, -13.8),
    "TT/.A": (-0.2, -0.5),
    ".A/AT": (-0.7, -0.8),
    ".C/AG": (-2.1, -3.9),
    ".G/AC": (-5.9, -16.5),
    ".T/AA": (-0.5, -1.1),
    ".A/CT": (4.4, 14.9),
    ".C/CG": (-0.2, -0.1),
    ".G/CC": (-2.6, -7.4),
    ".T/CA": (4.7, 14.2),
    ".A/GT": (-1.6, -3.6),
    ".C/GG": (-3.9, -11.2),
    ".G/GC": (-3.2, -10.4),
    ".T/GA": (-4.1, -13.1),
    ".A/TT": (2.9, 10.4),
    ".C/TG": (-4.4, -13.1),
    ".G/TC": (-5.2, -15.0),
    ".T/TA": (-3.8, -12.6),
}

# Known small loops with measured stability
DNA_TRI_TETRA_LOOPS = {
    "AGAAT": (-1.5, 0.0),
    "AGCAT": (-1.5, 0.0),
    "AGGAT": (-1.5, 0.0),
    "AGTAT": (-1.5, 0.0),
    "CGAAG": (-2.0, 0.0),
    "CGCAG": (-2.0, 0.0),
    "CGGAG": (-2.0, 0.0),
    "CGTAG": (-2.0, 0.0),
    "GGAAC": (-2.0, 0.0),
    "GGCAC": (-2.0, 0.0),
    "GGGAC": (-2.0, 0.0),
    "GGTAC": (-2.0, 0.0),
    "TGAAA": (-1.5, 0.0),
    "TGCAA": (-1.5, 0.0),
    "TGGAA": (-1.5, 0.0),
    "TGTAA": (-1.5, 0.0),
    "AAAAAT": (0.5, 0.6),
    "AAAACT": (0.7, -1.6),
    "AAACAT": (1.0, -1.6),
    "ACTTGT": (0.0, -4.2),
    "AGAAAT": (-1.1, -1.6),
    "AGAGAT": (-1.1, -1.6),
    "AGATAT": (-1.5, -1.6),
    "AGCAAT": (-1.6, -1.6),
    "AGCGAT": (-1.1, -1.6),
    "AGCTTT": (0.2, -1.6),
    "AGGAAT": (-1.1, -1.6),
    "AGGGAT": (-1.1, -1.6),
    "AGGGGT": (0.5, -0.6),
    "AGTAAT": (-1.6, -1.6),
    "AGTGAT": (-1.1, -1.6),
    "AGTTCT": (0.8, -1.6),
    "ATTCGT": (-0.2, -1.6),
    "ATTTGT": (0.0, -1.6),
    "ATTTTT": (-0.5, -1.6),
    "CAAAAG": (0.5, 1.3),
    "CAAACG": (0.7, 0.0),
    "CAACAG": (1.0, 0.0),
    "CAACCG": (0.0, 0.0),
    "CCTTGG": (0.0, -2.6),
    "CGAAAG": (-1.1, 0.0),
    "CGAGAG": (-1.1, 0.0),
    "CGATAG": (-1.5, 0.0),
    "CGCAAG": (-1.6, 0.0),
    "CGCGAG": (-1.1, 0.0),
    "CGCTTG": (0.2, 0.0),
    "CGGAAG": (-1.1, 0.0),
    "CGGGAG": (-1.0, 0.0),
    "CGGGGG": (0.5, 1.0),
    "CGTAAG": (-1.6, 0.0),
    "CGTGAG": (-1.1, 0.0),
    "CGTTCG": (0.8, 0.0),
    "CTTCGG": (-0.2, 0.0),
    "CTTTGG": (0.0, 0.0),
    "CTTTTG": (-0.5, 0.0),
    "GAAAAC": (0.5, 3.2),
    "GAAACC": (0.7, 0.0),
    "GAACAC": (1.0, 0.0),
    "GCTTGC": (0.0, -2.6),
    "GGAAAC": (-1.1, 0.0),
    "GGAGAC": (-1.1, 0.0),
    "GGATAC": (-1.6, 0.0),
    "GGCAAC": (-1.6, 0.0),
    "GGCGAC": (-1.1, 0.0),
    "GGCTTC": (0.2, 0.0),
    "GGGAAC": (-1.1, 0.0),
    "GGGGAC": (-1.1, 0.0),
    "GGGGGC": (0.5, 1.0),
    "GGTAAC": (-1.6, 0.0),
    "GGTGAC": (-1.1, 0.0),
    "GGTTCC": (0.8, 0.0),
    "GTTCGC": (-0.2, 0.0),
    "GTTTGC": (0.0, 0.0),
    "GTTTTC": (-0.5, 0.0),
    "GAAAAT": (0.5, 3.2),
    "GAAACT": (1.0, 0.0),
    "GAACAT": (1.0, 0.0),
    "GCTTGT": (0.0, -1.6),
    "GGAAAT": (-1.1, 0.0),
    "GGAGAT": (-1.1, 0.0),
    "GGATAT": (-1.6, 0.0),
    "GGCAAT": (-1.6, 0.0),
    "GGCGAT": (-1.1, 0.0),
    "GGCTTT": (-0.1, 0.0),
    "GGGAAT": (-1.1, 0.0),
    "GGGGAT": (-1.1, 0.0),
    "GGGGGT": (0.5, 1.0),
    "GGTAAT": (-1.6, 0.0),
    "GGTGAT": (-1.1, 0.0),
    "GTATAT": (-0.5, 0.0),
    "GTTCGT": (-0.4, 0.0),
    "GTTTGT": (-0.4, 0.0),
    "GTTTTT": (-0.5, 0.0),
    "TAAAAA": (0.5, -0.3),
    "TAAACA": (0.7, -1.6),
    "TAACAA": (1.0, -1.6),
    "TCTTGA": (0.0, -4.2),
    "TGAAAA": (-1.1, -1.6),
    "TGAGAA": (-1.1, -1.6),
    "TGATAA": (-1.6, -1.6),
    "TGCAAA": (-1.6, -1.6),
    "TGCGAA": (-1.1, -1.6),
    "TGCTTA": (0.2, -1.6),
    "TGGAAA": (-1.1, -1.6),
    "TGGGAA": (-1.1, -1.6),
    "TGGGGA": (0.5, -0.6),
    "TGTAAA": (-1.6, -1.6),
    "TGTGAA": (-1.1, -1.6),
    "TGTTCA": (0.8, -1.6),
    "TTTCGA": (-0.2, -1.6),
    "TTTTGA": (0.0, -1.6),
    "TTTTTA": (-0.5, -1.6),
    "TAAAAG": (0.5, 1.6),
    "TAAACG": (1.0, -1.6),
    "TAACAG": (1.0, -1.6),
    "TCTTGG": (0.0, -3.2),
    "TGAAAG": (-1.0, -1.6),
    "TGAGAG": (-1.0, -1.6),
    "TGATAG": (-1.5, -1.6),
    "TGCAAG": (-1.5, -1.6),
    "TGCGAG": (-1.0, -1.6),
    "TGCTTG": (-0.1, -1.6),
    "TGGAAG": (-1.0, -1.6),
    "TGGGAG": (-1.0, -1.6),
    "TGGGGG": (0.5, -0.6),
    "TGTAAG": (-1.5, -1.6),
    "TGTGAG": (-1.0, -1.6),
    "TTTCGG": (-0.4, -1.6),
    "TTTTAG": (-1.0, -1.6),
    "TTTTGG": (-0.4, -1.6),
    "TTTTTG": (-0.5, -1.6),
}

# Hairpin loop initiation
DNA_HAIRPIN = {
    1: (0, 0.0),
    2: (0, 0.0),
    3: (0, -11.3),
    4: (0, -11.3),
    5: (0, -10.6),
    6: (0, -12.9),
    7: (0, -13.5),
    8: (0, -13.9),
    9: (0, -14.5),
    10: (0, -14.8),
    11: (0, -15.5),
    12: (0, -16.1),
    13: (0, -16.1),
    14: (0, -16.4),
    15: (0, -16.8),
    16: (0, -17.1),
    17: (0, -17.4),
    18: (0, -17.7),
    19: (0, -18.1),
    20: (0, -18.4),
    21: (0, -18.7),
    22: (0, -18.7),
    23: (0, -19.0),
    24: (0, -19.3),
    25: (0, -19.7),
    26: (0, -19.7),
    27: (0, -19.7),
    28: (0, -20.0),
    29: (0, -20.0),
    30: (0, -20.3),
}

# Bulge loop initiation
DNA_BULGE = {
    1: (0, -12.9),
    2: (0, -9.4),
    3: (0, -10.0),
    4: (0, -10.3),
    5: (0, -10.6),
    6: (0, -11.3),
    7: (0, -11.9),
    8: (0, -12.6),
    9: (0, -13.2),
    10: (0, -13.9),
    11: (0, -14.2),
    12: (0, -14.5),
    13: (0, -14.8),
    14: (0, -15.5),
    15: (0, -15.8),
    16: (0, -16.1),
    17: (0, -16.4),
    18: (0, -16.8),
    19: (0, -16.8),
    20: (0, -17.1),
    21: (0, -17.4),
    22: (0, -17.4),
    23: (0, -17.7),
    24: (0, -17.7),
    25: (0, -18.1),
    26: (0, -18.1),
    27: (0, -18.4),
    28: (0, -18.7),
    29: (0, -18.7),
    30: (0, -19.0),
}

# Internal loop initiation
DNA_INTERNAL = {
    1: (0, 0),
    2: (0, 0),
    3: (0, -10.3),
    4: (0, -11.6),
    5: (0, -12.9),
    6: (0, -14.2),
    7: (0, -14.8),
    8: (0, -15.5),
    9: (0, -15.8),
    10: (0, -15.8),
    11: (0, -16.1),
    12: (0, -16.8),
    13: (0, -16.4),
    14: (0, -17.4),
    15: (0, -17.7),
    16: (0, -18.1),
    17: (0, -18.4),
    18: (0, -18.7),
    19: (0, -18.7),
    20: (0, -19.0),
    21: (0, -19.0),
    22: (0, -19.3),
    23: (0, -19.7),
    24: (0, -20.0),
    25: (0, -20.3),
    26: (0, -20.3),
    27: (0, -20.6),
    28: (0, -21.0),
    29: (0, -21.0),
    30: (0, -21.3),
}


# -- the model ---------------------------------------------------------------


class EnergyModel:
    """One molecule's tables, and the energies that follow from them."""

    def __init__(self, molecule: str):
        self.molecule = "rna" if str(molecule).lower() == "rna" else "dna"
        rna = self.molecule == "rna"
        self.complement = RNA_COMPLEMENT if rna else DNA_COMPLEMENT
        self.stacks = _both_ways(RNA_STACKS if rna else DNA_STACKS)
        self.internal_mismatch = _both_ways(RNA_INTERNAL_MISMATCH if rna else DNA_INTERNAL_MISMATCH)
        self.terminal_mismatch = _both_ways(RNA_TERMINAL_MISMATCH if rna else DNA_TERMINAL_MISMATCH)
        self.dangling = _both_ways(RNA_DANGLING if rna else DNA_DANGLING)
        self.hairpin = RNA_HAIRPIN if rna else DNA_HAIRPIN
        self.bulge = RNA_BULGE if rna else DNA_BULGE
        self.internal = RNA_INTERNAL if rna else DNA_INTERNAL
        self.multibranch = RNA_MULTIBRANCH if rna else DNA_MULTIBRANCH
        self.known_loops = {} if rna else DNA_TRI_TETRA_LOOPS

    def pairs(self, first: str, second: str) -> bool:
        """Whether these two bases pair, wobble pairs included for RNA."""

        pair = f"{first}{second}"
        if self.complement.get(first) == second:
            return True
        return self.molecule == "rna" and pair in ("GU", "UG")


def _both_ways(table: dict) -> dict:
    """A stack read from either end is the same stack."""

    filled = dict(table)
    for key, value in table.items():
        filled.setdefault(key[::-1], value)
    return filled


def free_energy(enthalpy: float, entropy: float, temperature_c: float = 37.0) -> float:
    """ΔG = ΔH − TΔS, with ΔH in kcal/mol and ΔS in cal/(mol·K)."""

    return enthalpy - (temperature_c + CELSIUS) * (entropy / 1000.0)


def jacobson_stockmayer(
    length: int, known_length: int, known_dg: float, temperature_c: float = 37.0
) -> float:
    """A loop longer than the table: ΔG(n) = ΔG(known) + 1.75·RT·ln(n/known).

    Jacobson & Stockmayer, *J Chem Phys* 18:1600 (1950), as used for nucleic
    acid loops by SantaLucia & Hicks (2004).
    """

    kelvin = temperature_c + CELSIUS
    return known_dg + 1.75 * GAS_CONSTANT * kelvin * math.log(length / known_length)


def loop_free_energy(table: dict, length: int, temperature_c: float = 37.0) -> float:
    """The initiation cost of a loop of this many unpaired bases."""

    if length in table:
        enthalpy, entropy = table[length]
        return free_energy(enthalpy, entropy, temperature_c)
    largest = max(table)
    enthalpy, entropy = table[largest]
    return jacobson_stockmayer(
        length, largest, free_energy(enthalpy, entropy, temperature_c), temperature_c
    )


# -- a duplex of two strands ------------------------------------------------

# Helix initiation, SantaLucia & Hicks (2004): what it costs to start a
# duplex, by the pair at each end. (ΔH kcal/mol, ΔS cal/mol·K)
INITIATION = {"gc": (0.1, -2.8), "at": (2.3, 4.1)}
# A self-complementary strand pairs with a copy of itself, and pays for the
# symmetry it loses.
SYMMETRY_ENTROPY = -1.4


class Duplex:
    """Two strands annealed, and what it takes to pull them apart."""

    def __init__(
        self,
        first: str,
        second: str,
        enthalpy: float,
        entropy: float,
        temperature_c: float,
        melting_c: float,
        self_complementary: bool,
    ):
        self.first = first
        self.second = second
        self.enthalpy = round(enthalpy, 2)
        self.entropy = round(entropy, 2)
        self.temperature_c = temperature_c
        self.free_energy = round(free_energy(enthalpy, entropy, temperature_c), 2)
        self.melting_c = round(melting_c, 2)
        self.self_complementary = self_complementary

    def __repr__(self) -> str:  # pragma: no cover - for the console
        return f"<Duplex {self.first} ΔG {self.free_energy} Tm {self.melting_c}>"


def model_bases(molecule: str = "dna") -> str:
    """The bases this model has stacks for: no ambiguity codes."""

    return "ACGU" if molecule == "rna" else "ACGT"


def reverse_complement(sequence: str, molecule: str = "dna") -> str:
    table = RNA_COMPLEMENT if molecule == "rna" else DNA_COMPLEMENT
    return "".join(table.get(base, "N") for base in reversed(sequence.upper()))


def sodium_equivalent(sodium_mm: float, magnesium_mm: float = 0.0, dntp_mm: float = 0.0) -> float:
    """Magnesium counted as sodium (SantaLucia & Hicks 2004, eq. 1).

    Free magnesium is what is left after the dNTPs have taken theirs.
    """

    free_magnesium = max(float(magnesium_mm) - float(dntp_mm), 0.0)
    return (
        float(sodium_mm) + 120.0 * math.sqrt(free_magnesium) if free_magnesium else float(sodium_mm)
    )


def duplex(
    sequence: str,
    partner: str | None = None,
    *,
    molecule: str = "dna",
    temperature_c: float = 37.0,
    sodium_mm: float = 50.0,
    magnesium_mm: float = 0.0,
    dntp_mm: float = 0.0,
    strand_nm: float = 250.0,
) -> Duplex:
    """The thermodynamics of two strands annealed along their whole length.

    The second strand defaults to the first one's reverse complement. Both
    strands must pair at every position: this is the nearest-neighbour model
    for a perfect duplex, and a mismatched one is refused rather than
    approximated.
    """

    molecule = "rna" if str(molecule).lower() == "rna" else "dna"
    first = "".join(str(sequence or "").split()).upper()
    first = first.replace("T", "U") if molecule == "rna" else first.replace("U", "T")
    if len(first) < 2:
        raise ValueError("A duplex needs at least two base pairs.")
    # Say what is actually wrong. An ambiguity code has no stack in the
    # tables, and the reverse complement of one is N, so without this the
    # refusal below reports that R does not pair with N -- true, and no
    # help at all in finding the R.
    unresolved = sorted(set(first) - set(model_bases(molecule)))
    if unresolved:
        raise ValueError(
            "The nearest-neighbour model needs an unambiguous sequence; "
            f"this one carries {', '.join(unresolved)}. "
            "No measured stack exists for an ambiguity code."
        )
    model = EnergyModel(molecule)
    second = (partner or reverse_complement(first, molecule)).upper()
    second = second.replace("T", "U") if molecule == "rna" else second.replace("U", "T")
    if len(second) != len(first):
        raise ValueError("The two strands are of different lengths.")
    for top, bottom in zip(first, reversed(second), strict=True):
        if not model.pairs(top, bottom):
            raise ValueError(
                f"{top} does not pair with {bottom}: this model is for a perfect duplex."
            )

    enthalpy = entropy = 0.0
    bottom = second[::-1]  # written 3'→5' under the first strand
    for index in range(len(first) - 1):
        key = f"{first[index]}{first[index + 1]}/{bottom[index]}{bottom[index + 1]}"
        found = model.stacks.get(key)
        if found is None:
            raise ValueError(f"No nearest-neighbour value for the stack {key}.")
        enthalpy += found[0]
        entropy += found[1]
    for end in (0, len(first) - 1):
        which = "gc" if first[end] in "GC" else "at"
        enthalpy += INITIATION[which][0]
        entropy += INITIATION[which][1]
    self_complementary = first == reverse_complement(first, molecule)
    if self_complementary:
        entropy += SYMMETRY_ENTROPY

    # Salt: each phosphate is screened by the sodium around it.
    salt = sodium_equivalent(sodium_mm, magnesium_mm, dntp_mm) / 1000.0
    salted = entropy + 0.368 * (len(first) - 1) * math.log(salt) if salt > 0 else entropy
    strand = max(float(strand_nm), 1e-6) * 1e-9
    divisor = strand if self_complementary else strand / 4.0
    melting = (enthalpy * 1000.0) / (salted + GAS_CONSTANT * 1000.0 * math.log(divisor)) - CELSIUS
    return Duplex(
        first=first,
        second=second,
        enthalpy=enthalpy,
        entropy=salted,
        temperature_c=temperature_c,
        melting_c=melting,
        self_complementary=self_complementary,
    )


def melting_temperature(sequence: str, **settings) -> float:
    """The nearest-neighbour melting temperature of a perfect duplex, in °C."""

    return duplex(sequence, **settings).melting_c


# -- hairpins that do not follow the rule -----------------------------------
#
# Turner's lookup table of unstable triloops and stable tetraloops and
# hexaloops. Where a hairpin's closing pair and loop appear here, the
# tabulated loop energy is used instead of the one the general equation
# gives, because these loops were measured rather than fitted.
#
#   ΔG°37: Mathews et al., *PNAS* 101:7287–7292 (2004), Table 2.
#   ΔH°:   Lu, Turner & Mathews, *Nucleic Acids Res* 34:4912–4924 (2006),
#          Table 2.
#
# Both tables are transcribed from the papers themselves. Two sequences do
# not line up between them — the 2004 table lists ACAGUUCU where the 2006
# table lists ACAGUGUU, and the 2006 table alone carries CUUUGG — so the
# two unmatched enthalpies are left out rather than guessed at, and
# ACAGUUCU carries no enthalpy: its measured 37 °C value is used at every
# temperature, which is noted where it is applied.
RNA_SPECIAL_HAIRPINS: dict[str, tuple[float, float | None]] = {
    # sequence: (ΔG°37 kcal/mol, ΔH° kcal/mol or None)
    "CAACG": (6.8, 23.7),
    "GUUAC": (6.9, 10.8),
    "CAACGG": (5.5, 6.9),
    "CCAAGG": (3.3, -10.3),
    "CCACGG": (3.7, -3.3),
    "CCCAGG": (3.4, -8.9),
    "CCGAGG": (3.5, -6.6),
    "CCGCGG": (3.6, -7.5),
    "CCUAGG": (3.7, -3.5),
    "CCUCGG": (2.5, -13.9),
    "CUAAGG": (3.6, -7.6),
    "CUACGG": (2.8, -10.7),
    "CUCAGG": (3.7, -6.6),
    "CUCCGG": (2.7, -12.9),
    "CUGCGG": (2.8, -10.7),
    "CUUAGG": (3.5, -6.2),
    "CUUCGG": (3.7, -15.3),
    "ACAGUACU": (2.8, -16.8),
    "ACAGUGCU": (2.9, -12.8),
    "ACAGUGAU": (3.6, -11.4),
    "ACAGUUCU": (1.8, None),
}

# The rest of Turner's hairpin equation (Mathews et al. 2004, Table 1), in
# kcal/mol at 37 °C.
HAIRPIN_UU_GA_BONUS = -0.9  # a UU or GA first mismatch, but not AG
HAIRPIN_GG_BONUS = -0.8  # a GG first mismatch
HAIRPIN_GU_CLOSURE_BONUS = -2.2  # a 5′ closing G with two Gs before it
HAIRPIN_C3_PENALTY = 1.5  # a loop of three C
HAIRPIN_POLY_C_SLOPE = 0.3  # a longer all-C loop: 0.3n + 1.6
HAIRPIN_POLY_C_INTERCEPT = 1.6
# An A·U or G·U pair at the end of a helix costs this much.
TERMINAL_AU_GU_PENALTY = 0.5


def special_hairpin(sequence: str, temperature_c: float = 37.0) -> float | None:
    """The measured loop energy for this hairpin, where there is one.

    ``sequence`` is the closing pair with the loop between it. An entry
    without a measured enthalpy keeps its 37 °C value at every temperature,
    because nothing published says how it changes.
    """

    found = RNA_SPECIAL_HAIRPINS.get(str(sequence).upper())
    if found is None:
        return None
    dg37, dh = found
    if dh is None:
        return dg37
    entropy = (dh - dg37) / (37.0 + CELSIUS) * 1000.0
    return free_energy(dh, entropy, temperature_c)


# -- internal loops, by Turner's own approximation --------------------------
#
# ΔG°37 from Lu, Turner & Mathews (*Nucleic Acids Res* 34:4912–4924, 2006),
# Table 6 — their update of Mathews et al. (2004), Table 3 — and the
# matching enthalpies from Table 5 of the same paper. Both transcribed
# from the papers.
#
#   ΔG(loop) = initiation(n)
#            + asymmetry × |n₁ − n₂|
#            + 0.7 for each closing pair that is A·U or G·U
#            + the bonus the first non-canonical pair earns at each end
#
# A 1×1 loop takes the initiation for n = 2. A 2×2 loop has a measured
# table of its own (Mathews 2004, Table 6; Lu 2006, Table 4) which CloneOne
# does not carry, so it is scored by the "others" row — stated where it is
# used, because a tandem G·A pair is far more stable than that row says.

# (ΔG°37, ΔH°) in kcal/mol, by the number of unpaired bases in the loop.
INTERNAL_INITIATION = {
    2: (0.5, -10.5),
    3: (1.7, 0.3),
    4: (1.1, -7.2),
    5: (2.0, -6.8),
    6: (2.0, -1.3),
}
# Beyond six: ΔG = 2.0 + 1.08·ln(n/6), with the enthalpy held at n = 6.
INTERNAL_LARGE_SLOPE = 1.08
INTERNAL_AU_GU = (0.7, 5.0)
INTERNAL_ASYMMETRY = (0.6, 3.2)

# The first non-canonical pair of the loop, by the kind of loop and what
# that pair is. R is a purine and Y a pyrimidine, naming the 5′ base of the
# closing pair; "RU/YU" is a U·U mismatch on a purine-pyrimidine closure.
INTERNAL_FIRST_PAIR: dict[str, dict[str, tuple[float, float]]] = {
    "1x1": {"GG": (-2.6, -7.9), "RU/YU": (-0.4, -3.4)},
    "1x2": {
        "RA/YG": (0.0, 0.0),
        "YA/RG": (-1.2, -5.8),
        "RG/YA": (-1.2, -5.8),
        "YG/RA": (-1.2, -5.8),
        "GG": (-1.2, -5.8),
        "UU": (-0.8, -10.1),
    },
    "1xn": {},
    "2x3": {
        "RA/YG": (0.0, 0.0),
        "YA/RG": (-0.5, -5.7),
        "RG/YA": (-1.2, -10.9),
        "YG/RA": (-1.1, -8.6),
        "GG": (-0.7, -9.0),
        "UU": (-0.4, -6.4),
    },
    "other": {
        "RA/YG": (-0.8, -3.4),
        "YA/RG": (-0.8, -3.4),
        "RG/YA": (-1.0, -7.6),
        "YG/RA": (-1.0, -7.6),
        "GG": (-1.0, 2.8),
        "UU": (-0.6, -5.8),
    },
}
PURINES = "AG"


def term_free_energy(dg37: float, enthalpy: float, temperature_c: float = 37.0) -> float:
    """A term published as ΔG°37 and ΔH°, at another temperature."""

    if temperature_c == 37.0:
        return dg37
    entropy = (enthalpy - dg37) / (37.0 + CELSIUS) * 1000.0
    return free_energy(enthalpy, entropy, temperature_c)


def internal_loop_kind(left: int, right: int) -> str:
    """Which row of Turner's table this loop belongs to."""

    small, large = sorted((int(left), int(right)))
    if (small, large) == (1, 1):
        return "1x1"
    if (small, large) == (1, 2):
        return "1x2"
    if small == 1:
        return "1xn"
    if (small, large) == (2, 3):
        return "2x3"
    return "other"


def internal_first_pair(kind: str, closing_base: str, mismatch5: str, mismatch3: str):
    """The bonus the first non-canonical pair of a loop earns, or None."""

    table = INTERNAL_FIRST_PAIR.get(kind, {})
    if not table:
        return None
    purine = closing_base in PURINES
    pair = f"{mismatch5}{mismatch3}"
    if pair == "GG":
        return table.get("GG")
    if pair == "UU":
        return table.get("RU/YU") if kind == "1x1" and purine else table.get("UU")
    if pair == "AG":
        return table.get("RA/YG" if purine else "YA/RG")
    if pair == "GA":
        return table.get("RG/YA" if purine else "YG/RA")
    return None


def internal_initiation(length: int, temperature_c: float = 37.0) -> float:
    """What it costs to open an internal loop of this many unpaired bases."""

    if length in INTERNAL_INITIATION:
        return term_free_energy(*INTERNAL_INITIATION[length], temperature_c)
    dg37, enthalpy = INTERNAL_INITIATION[6]
    return term_free_energy(
        dg37 + INTERNAL_LARGE_SLOPE * math.log(length / 6.0), enthalpy, temperature_c
    )


# -- what this module can say about its own method --------------------------
#
# The sourcing above is thorough and stops at this file: a caller gets a
# float. This carries the same statements as data so a result built on
# them can show where they came from.
PROVENANCE = MethodProvenance(
    evidence=(
        EvidenceRecord(
            kind=EvidenceKind.DIRECT_CALCULATION,
            statement=(
                "Enthalpy, entropy, free energy and melting temperature were "
                "computed from the sequence with the nearest-neighbour model."
            ),
            method=(
                "Nearest-neighbour stacks, helix initiation and the symmetry "
                "correction, with the sodium-equivalent salt correction"
            ),
            source_id="santalucia_hicks_2004",
            limitations=(
                "The parameters describe a perfect Watson-Crick duplex in a "
                "two-state transition. A melting temperature is a property of "
                "the model and the stated salt and strand concentration, not a "
                "measurement of the oligo in the reaction it will be used in."
            ),
        ),
        EvidenceRecord(
            kind=EvidenceKind.DIRECT_CALCULATION,
            statement=(
                "RNA loop, mismatch and dangling-end terms were taken from the "
                "Turner nearest-neighbour model."
            ),
            method="Turner nearest-neighbour parameters",
            source_id="nndb_2010",
            limitations=(
                "Measured tables cover the motifs the papers measured; a motif "
                "outside them is scored by a general equation instead."
            ),
        ),
    ),
    source_ids=(
        "santalucia_hicks_2004",
        "xia_1998",
        "mathews_1999",
        "mathews_2004",
        "lu_2006",
        "nndb_2010",
        "seqfold_0_7_18",
    ),
)
