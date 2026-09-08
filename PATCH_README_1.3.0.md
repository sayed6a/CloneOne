# CloneOne 1.3.0 RNA Expression Workflow Revision

This update keeps RNA Expression Cloning as a separate user-facing workflow while reusing validated CDS cloning engines internally.

Key changes:
- remove standalone RNA Sequence Analysis from Basic Tools;
- route RNA-aware ORF/Translate warnings directly to RNA Expression Cloning;
- resolve RNA versus genomic DNA orientation before cassette preparation;
- treat promoter/MCS/generic terminator primarily as vector architecture;
- preserve RNA-specific processing context only when required;
- finalize the RNA cassette first, then expose Proceed to Cloning Strategy inside the same RNA window;
- reuse restriction, Gibson, Golden Gate and homology/recombination backends without redirecting to CDS Expression Cloning;
- validate final cassette presence/orientation and export the final RNA expression construct.
