#ifndef PDPPARAMETERS_H
#define PDPPARAMETERS_H
#include <string>
class PDPParameters {
public:

    // Highest representative-atom array index reached for the structure
    // currently being processed (effectively ca.size()-1). Used by
    // Segment::operator< to offset chain IDs (chainid * maxIndex) so
    // segments always sort by chain first, then by position within it.
    static int maxIndex ;

    // Cap on a domain's "size" term when computing the expected max_contacts
    // normalization (Cut.cpp's single/double-cut scoring, ClusterDomains.cpp's
    // merge scoring) -- keeps the empirical size^(1.x/3) scaling formulas
    // from being evaluated at unrealistically large sizes.
    // Tunable via --max-size; see Main.cpp's --helpfull.
    static int MAXSIZE;
    // The current structure's residue count. Despite the name, this is not
    // a fixed ceiling -- it's reset per run via setMAXLEN(numResidues) in
    // Main.cpp before each cut, and sizes the distance matrix (+5 padding)
    // in GetDistanceMatrix.cpp.
    static int MAXLEN ;
    static int MIN_DOMAIN_LENGTH; // ShortSegmentRemover: a domain whose total length is below this is discarded as too small to be a real domain. Tunable via --min-domain-length.

    // Minimum residues a candidate cut site must clear from a segment's own
    // from/to boundary before Cut::cut() will even consider it (both single-
    // and double-cut paths). ENDSEND is the looser of the two, meant for the
    // true N/C-terminus of a single-chain input -- the only case the
    // original single-chain-only PDP algorithm was ever validated against.
    // For multi-chain input, ENDSEND never applies (see Cut.cpp) -- every
    // chain boundary uses the stricter ENDS, regardless of where that chain
    // sits in the concatenated residue array.
    // Tunable via --ends-margin / --endsend-margin; see Main.cpp's --helpfull.
    static int ENDS;
    static int ENDSEND;

    // Empirical size-scaling constants used in the expected-contact-count
    // normalization formulas (pow(size,1.x/3)+RG-style terms), one pair for
    // the de-novo single/double-cut scoring in Cut.cpp (RG, TD) and one pair
    // for the domain-merge scoring in ClusterDomains.cpp (RG1, TD1).
    // Tunable via --rg / --rg1 / --td / --td1; see Main.cpp's --helpfull.
    static float RG1;
    static float RG;
    static float TD1;
    static float TD;

    // Bias added to a double-cut candidate's normalized score before
    // comparing it against the best single-cut score (Cut.cpp) -- a double
    // cut has to beat the best single cut by more than this margin to win,
    // not just match it. Tunable via --double-cut-bias.
    static float DBL;

    // Tunable via --cut-off-value / --cut-off-value1 / --cut-off-value2 /
    // --cut-off-value1s / --cut-off-value1m; see Main.cpp's --helpfull for
    // the mapping to the original PDP's -CUT/-CUT1/-CUT2/-CUT1S/-CUT1M flags.
    static float CUT_OFF_VALUE; /* decide to cut */
    static float CUT_OFF_VALUE1; /* decide to combine */
    static float CUT_OFF_VALUE2; /* decide to double cut */
    static float CUT_OFF_VALUE1S; /* decide to combine small domains */
    static float CUT_OFF_VALUE1M; /* decide to combine medium domains */

    static int MIN_CHAIN_LENGTH; // Structure.cpp: a subchain with this many residues or fewer is excluded entirely (too short to be a real chain). Tunable via --min-chain-length.
    static int MIN_STRUCT_SIZE; // Main.cpp: below this many C-alpha atoms, the whole structure is too small to attempt cutting at all. Tunable via --min-struct-size.
    static std::string INPUT_FILETYPE; // "pdb" or "pdbx", set once per run; selects auth_seq_id-based vs label_seq_id-based residue numbering throughout Structure.cpp/DomainWriter.cpp.

    static bool VERBOSE; // -vv: print internal computation detail.
    static bool SINGLE_CHAIN_MODE; // --single-chain: ClusterDomains::cluster() refuses to merge domains whose residues come from different chains.
    // --use-auth / --use-label (default false = label for .cif input,
    // auth for .pdb input, since that format has no label numbering at
    // all). One consistent switch for every place the scheme choice
    // matters: --chain's interpretation of the ids it's given, the
    // convenience "from"/"to" JSON fields, and the .pml resi selections.
    // DomainWriter.cpp's JSON always reports both label_seq_id and
    // auth_seq_id explicitly (when both exist) regardless of this flag.
    // Never affects which residues get cut into which domain -- that's
    // decided purely from 0-based array positions, before either
    // numbering scheme enters the picture.
    static bool USE_AUTH_PRIMARY;


  void setMAXLEN(int maxlen);
};

#endif /* PDPPARAMETERS_H */
